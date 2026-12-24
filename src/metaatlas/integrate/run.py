"""Running an integration (tasks M6.1–M6.3, M6.5): harmonised cell types, the donor × modality
table, concordance between modalities, and plug-ins.

    from metaatlas.integrate import Integrations, load
    run = Integrations(catalog).run(load("imaging-vs-snrna.yaml"))
    run["folder"]

A run folder (`<store>/integrations/<name>/<run id>/`) holds:

| File | Contents |
|---|---|
| `integration.yaml`, `run.json` | the spec; provenance (release, catalogue hash, versions) |
| `hierarchy.csv`, `mappings.csv` | the atlas hierarchy (with CL terms and paths) and the label mappings |
| `labels.csv` | every (source, label) found, the node it maps to, objects, and why a label is unmapped (for a deconvolution result: its type columns, in spot-equivalents) |
| `datasets.csv` | every dataset of the release, its integration modality, used or why not |
| `proportions.csv` | long: donor, modality, depth, node, count, total, proportion, resolved |
| `features.csv` | long: donor, modality, node, feature, n_cells, mean |
| `missingness.csv` | per donor and modality: present, or why not |
| `donor_table.csv` / `.parquet` | one row per donor: group, then per modality its status, objects, datasets, and per node count and proportion (and feature means) at the table's depth |
| `concordance.csv` | per modality pair and node: CCC, Pearson r, Bland–Altman bias, limits, test |
| `rna_protein.csv`, `rna_protein_summary.csv` | RNA against protein per gene, donor and node; per gene and node: Pearson r of the logs (with CI), Spearman ρ, log–log slope, and the slope within donor groups corrected for sampling noise (E1.7) |
| `plugins/<name>/` | each plug-in's output |
| `report.md` | the summary |

**Spot modalities** (`deconvolution:` in the spec, E2.5): a Visium dataset's types come from a
stored deconvolution result. A donor's count of a node is the sum, over its spots, of the
node's proportion (spot-equivalents, `weight: spots`) or of the estimated cells
(`weight: total`, abundance results); its proportion is that over the donor's total. Unmapped
type columns are left out, each spot renormalised over the mapped ones, and listed in
`labels.csv`. A dataset without the named result is not used, with the reason.

Missing is never 0: a donor without a modality has NA for every value of that modality, and
its row in `missingness.csv` says why. A donor measured in a modality without any cell of a type
has count 0 and proportion 0. Unmapped objects (labels mapped to nothing, or not in the
mapping table) are left out of the totals and listed in `labels.csv`.
"""
from __future__ import annotations

import datetime
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .. import __version__
from ..engine.plan import environment, new_run_id
from ..experiments.select import select
from ..experiments.spec import ExperimentSpec
from ..objects import ObjectStore
from ..stats.multiple import hierarchical
from . import plugins as _plugins
from .concordance import concordance
from .hierarchy import UNMAPPED, apply, resolve
from .spec import IntegrationSpec

READ = ["dataset_id", "cell_type", "cell_type_source"]


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


class TypedObjects(ObjectStore):
    """The ingested object tables, with the cell types of some datasets taken from a cell-typing
    pipeline's tables (`typing:`). Rows, features and counts are the ingested ones'."""

    def __init__(self, root, typed: dict[str, str]):
        super().__init__(root)
        self.typed = {d: ObjectStore(self.root.parent / "pipelines" / ref / "objects") for d, ref in typed.items()}

    def problem(self, dataset) -> str | None:
        if dataset not in self.typed:
            return None
        ref, made = self.typed[dataset].root.parent.name, self.typed[dataset].meta(dataset)
        if made is None:
            return f"not typed by {ref} (metaatlas pipeline run)"
        if made.get("typed_from") is None:
            return f"{ref} is not a cell-typing pipeline"
        if made["typed_from"] != self.meta(dataset)["ingest_key"]:
            return f"ingested again after {ref} typed it"
        return None

    def read(self, dataset, dictionary=False):
        return self.typed[dataset].read(dataset, dictionary) if dataset in self.typed else super().read(dataset, dictionary)


class Integrations:
    def __init__(self, catalog):
        self.catalog = catalog
        self.root = Path(catalog.store_dir) / "integrations"
        self.store = ObjectStore.of(catalog)

    # ---- selection ----------------------------------------------------------------------

    def datasets(self, spec: IntegrationSpec) -> pd.DataFrame:
        """Every dataset of the release with its integration modality and why it is not used."""
        to_mod = {m: name for name, mods in spec.modalities.items() for m in mods}
        self.store = TypedObjects(self.store.root, {
            d["id"]: spec.typing[to_mod[d["modality"]]] for d in self.catalog.records("dataset", release=spec.release)
            if to_mod.get(d["modality"]) in spec.typing})
        ex = ExperimentSpec(name=spec.name, release=spec.release, source={"objects": "ingested"},
                            select=spec.select.model_copy(update={"modality": sorted(to_mod)}),
                            design={"outcomes": [{"composition": {}}]})
        ds = select(self.catalog, ex).datasets.copy()
        if ds.empty:
            return ds.assign(modality_group=pd.Series(dtype=object))
        ds["modality_group"] = ds["modality"].map(to_mod)
        files = {}
        for f in self.catalog.records("file", release=spec.release):
            files.setdefault(f["dataset"], set()).add((f["path"], f["sha256"]))
        for i, r in ds[ds["selected"]].iterrows():
            meta = self.store.meta(r["id"])
            why = None
            dec = spec.deconvolution.get(r["modality_group"])
            if meta is None:
                why = "no object table (run metaatlas objects ingest)"
            elif dec is not None and self._deconv().meta(r["id"], dec.result) is None:
                why = f"no deconvolution {dec.result} (metaatlas deconvolution import)"
            elif self.store.problem(r["id"]):
                why = self.store.problem(r["id"])
            elif not {(s["path"], s["sha256"]) for s in meta["sources"]} <= files.get(r["id"], set()):
                why = "its object table was read from files that differ from the release"
            if why:
                ds.loc[i, "selected"] = False
                ds.loc[i, "reasons"] = why
        return ds

    # ---- the tables ---------------------------------------------------------------------

    def tables(self, spec: IntegrationSpec) -> dict:
        h, maps, href = resolve(spec.hierarchy, self.catalog)
        depth = spec.depth or max(h.depth(n) for n in h.nodes)
        if depth > max(h.depth(n) for n in h.nodes):
            raise ValueError(f"depth {depth} is deeper than the hierarchy ({max(h.depth(n) for n in h.nodes)})")
        ds = self.datasets(spec)
        donors = ds[ds["group"].notna()].groupby("donor")["group"].first() if len(ds) else pd.Series(dtype=object)
        used = ds[ds["selected"]] if len(ds) else ds
        feats = spec.features
        counts, labels, fvals = [], [], []
        mapped_nodes = set()
        frames = {}
        for _, r in used.iterrows():
            dec = spec.deconvolution.get(r["modality_group"])
            if dec is not None:                       # a spot modality: types from deconvolution (E2.5)
                c, rep = self._deconvolved(r["id"], dec, h)
                rep.insert(0, "dataset", r["id"])
                rep.insert(1, "modality", r["modality_group"])
                labels.append(rep)
                frames[r["id"]] = (r["donor"], r["modality_group"])
                mapped_nodes |= set(c.index)
                counts.append(pd.DataFrame({"donor": r["donor"], "modality": r["modality_group"], "dataset": r["id"],
                                            "node": c.index, "count": c.to_numpy()}))
                continue
            frame = self.store.read(r["id"])
            cols = READ + [f.name for f in feats if f.modality == r["modality_group"] and f.name in frame.columns]
            frame, rep = apply(frame[list(dict.fromkeys(cols))], maps, h)
            rep.insert(0, "dataset", r["id"])
            rep.insert(1, "modality", r["modality_group"])
            labels.append(rep)
            frames[r["id"]] = (r["donor"], r["modality_group"])
            ok = frame[frame["atlas_type"] != UNMAPPED]
            mapped_nodes |= set(ok["atlas_type"].unique())
            c = ok.groupby("atlas_type").size()
            counts.append(pd.DataFrame({"donor": r["donor"], "modality": r["modality_group"], "dataset": r["id"],
                                        "node": c.index, "count": c.to_numpy()}))
            for f in feats:
                if f.modality != r["modality_group"] or f.name not in ok.columns:
                    continue
                g = ok.dropna(subset=[f.name]).groupby("atlas_type")[f.name].agg(["count", "sum"])
                fvals.append(pd.DataFrame({"donor": r["donor"], "modality": r["modality_group"], "feature": f.name,
                                           "leaf": g.index, "n": g["count"].to_numpy(), "sum": g["sum"].to_numpy()}))
        counts = pd.concat(counts, ignore_index=True) if counts else \
            pd.DataFrame(columns=["donor", "modality", "dataset", "node", "count"])
        labels = pd.concat(labels, ignore_index=True) if labels else \
            pd.DataFrame(columns=["dataset", "modality", "source", "label", "atlas_type", "mapped", "reason", "objects"])
        miss = self._missingness(spec, ds, donors, counts)
        present = miss[miss["status"] == "present"][["donor", "modality"]]
        long = self._proportions(h, counts, present, mapped_nodes)
        ftab = self._features(h, depth, feats, fvals, present)
        wide = self._wide(spec, h, depth, donors, miss, long, ftab, ds)
        return {"hierarchy": h, "hierarchy_ref": href, "mappings": maps, "depth": depth, "datasets": ds, "labels": labels,
                "proportions": long, "features": ftab, "missingness": miss, "donor_table": wide,
                "frames": frames, "donors": donors}

    def _deconv(self):
        from ..deconvolution import DeconvolutionStore
        return DeconvolutionStore.of(self.catalog)

    def _deconvolved(self, dataset, dec, h):
        """(per node: spot-equivalents or estimated cells, label report) of one dataset."""
        from ..deconvolution import spot_nodes
        store = self._deconv()
        nodes, rep = spot_nodes(store, dataset, dec.result, h, dec.mapping)
        x = nodes.drop(columns="barcode")
        if dec.weight == "total":
            meta = store.meta(dataset, dec.result)
            if meta["kind"] != "abundances":
                raise ValueError(f"{dataset}: weight 'total' needs an abundance result; {dec.result} gives proportions")
            raw = store.values(dataset, dec.result).set_index("barcode")
            mapped = [c for c in rep.loc[rep["mapped"], "label"]]
            x = x.mul(raw.loc[nodes["barcode"], mapped].sum(1).to_numpy(), axis=0)
        return x.sum(0), rep

    def _missingness(self, spec, ds, donors, counts):
        rows = []
        for d in donors.index:
            mine = ds[ds["donor"] == d]
            for mod in spec.modalities:
                part = mine[mine["modality_group"] == mod]
                n_used = int(part["selected"].sum())
                n_obj = int(round(float(counts.loc[(counts["donor"] == d) & (counts["modality"] == mod), "count"].sum())))
                if part.empty:
                    status, why = "missing", "no dataset of this modality"
                elif n_used == 0:
                    status = "excluded"
                    why = "; ".join(sorted(set("; ".join(part["reasons"]).split("; ")) - {""}))
                elif n_obj == 0:
                    status, why = "empty", "no object maps to the hierarchy"
                else:
                    status, why = "present", ""
                rows.append({"donor": d, "group": donors[d], "modality": mod, "status": status, "reason": why,
                             "datasets": len(part), "datasets_used": n_used, "objects": n_obj})
        return pd.DataFrame(rows, columns=["donor", "group", "modality", "status", "reason", "datasets",
                                           "datasets_used", "objects"])

    def _grid(self, h, depth, mapped_nodes):
        """The nodes reported at a depth: the nodes at that depth, shallower leaves, and shallower
        inner nodes that objects are mapped to directly ("unresolved")."""
        out = []
        for n in h.nodes:
            d = h.depth(n)
            if d == depth or (d < depth and (not h.children(n) or n in mapped_nodes)):
                out.append(n)
        return out

    def _proportions(self, h, counts, present, mapped_nodes):
        top = max(h.depth(n) for n in h.nodes)
        leaf = counts.groupby(["donor", "modality", "node"])["count"].sum().reset_index()
        rows = []
        for depth in range(1, top + 1):
            grid = self._grid(h, depth, mapped_nodes)
            x = leaf.assign(node=leaf["node"].map(lambda n, d=depth: h.at_depth(n, d)))
            x = x.groupby(["donor", "modality", "node"])["count"].sum()
            idx = pd.MultiIndex.from_tuples([(d, m, n) for d, m in present.itertuples(index=False) for n in grid],
                                            names=["donor", "modality", "node"])
            x = x.reindex(idx, fill_value=0).reset_index(name="count")
            x["depth"] = depth
            x["resolved"] = [h.depth(n) == depth or not h.children(n) for n in x["node"]]
            rows.append(x)
        long = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
            columns=["donor", "modality", "node", "count", "depth", "resolved"])
        cnt = long["count"].astype(float)
        long["count"] = cnt.astype("int64") if np.all(cnt == np.round(cnt)) else cnt   # spot-equivalents
        long["total"] = long.groupby(["donor", "modality", "depth"])["count"].transform("sum")
        long["proportion"] = long["count"] / long["total"].where(long["total"] > 0)
        return long[["donor", "modality", "depth", "node", "resolved", "count", "total", "proportion"]] \
            .sort_values(["donor", "modality", "depth", "node"]).reset_index(drop=True)

    def _features(self, h, depth, feats, fvals, present):
        cols = ["donor", "modality", "feature", "node", "n_cells", "mean"]
        if not fvals:
            return pd.DataFrame(columns=cols)
        v = pd.concat(fvals, ignore_index=True)
        v["node"] = v["leaf"].map(lambda n: h.at_depth(n, depth))
        g = v.groupby(["donor", "modality", "feature", "node"])[["n", "sum"]].sum().reset_index()
        g = g.merge(present, on=["donor", "modality"])
        g["mean"] = g["sum"] / g["n"].where(g["n"] > 0)
        out = g.rename(columns={"n": "n_cells"})[cols]
        keep = []
        for f in feats:
            part = out[(out["feature"] == f.name) & (out["modality"] == f.modality)]
            keep.append(part[part["node"].isin(f.types)] if f.types else part)
        return pd.concat(keep, ignore_index=True).sort_values(cols[:4]).reset_index(drop=True)

    def _wide(self, spec, h, depth, donors, miss, long, ftab, ds):
        t = pd.DataFrame({"donor": donors.index, "group": donors.to_numpy()}).set_index("donor")
        at = long[long["depth"] == depth]
        for mod in spec.modalities:
            m = miss[miss["modality"] == mod].set_index("donor")
            t[f"{mod}:status"] = m["status"]
            t[f"{mod}:datasets"] = m["datasets_used"].where(m["status"] == "present")
            t[f"{mod}:objects"] = m["objects"].where(m["status"] == "present")
            part = at[at["modality"] == mod]
            for node in sorted(part["node"].unique(), key=lambda n: (h.path(n), n)):
                p = part[part["node"] == node].set_index("donor")
                t[f"{mod}:{node}:count"] = p["count"].reindex(t.index)
                t[f"{mod}:{node}:proportion"] = p["proportion"].reindex(t.index)
            for f in [f for f in spec.features if f.modality == mod]:
                fp = ftab[(ftab["modality"] == mod) & (ftab["feature"] == f.name)]
                for node in sorted(fp["node"].unique()):
                    x = fp[fp["node"] == node].set_index("donor")
                    t[f"{mod}:{node}:{f.name}:mean"] = x["mean"].reindex(t.index)
                    # a present donor without cells of the node has 0 cells, and no mean
                    n = x["n_cells"].reindex(t.index)
                    t[f"{mod}:{node}:{f.name}:n_cells"] = n.where(t[f"{mod}:status"] != "present", n.fillna(0))
        return t.reset_index()

    # ---- run ----------------------------------------------------------------------------

    def run(self, spec: IntegrationSpec) -> dict:
        release = self.catalog.release(spec.release)
        run_id = new_run_id()
        folder = self.root / spec.name / run_id
        folder.mkdir(parents=True)
        started = _now()
        (folder / "integration.yaml").write_text(yaml.safe_dump(spec.model_dump(mode="json"), sort_keys=False,
                                                                allow_unicode=True), encoding="utf-8", newline="\n")
        t = self.tables(spec)
        h, depth = t["hierarchy"], t["depth"]
        h.table().to_csv(folder / "hierarchy.csv", index=False)
        t["mappings"].to_csv(folder / "mappings.csv", index=False)
        t["labels"].to_csv(folder / "labels.csv", index=False)
        t["datasets"].to_csv(folder / "datasets.csv", index=False)
        t["proportions"].to_csv(folder / "proportions.csv", index=False)
        t["features"].to_csv(folder / "features.csv", index=False)
        t["missingness"].to_csv(folder / "missingness.csv", index=False)
        wide = t["donor_table"]
        wide.to_csv(folder / "donor_table.csv", index=False)
        try:
            wide.to_parquet(folder / "donor_table.parquet", index=False)
        except (ImportError, ValueError):
            pass
        conc = []
        for a, b in spec.concordance.pairs:
            c = concordance(t["proportions"], a, b, spec.concordance.scale, 1 - spec.concordance.alpha)
            if len(c):     # bias tests, hierarchically along the tree
                q, tested, rej = hierarchical(c["p"].to_numpy(), list(zip(c["depth"], c["node"], strict=True)),
                                              _tree_parent(h, c), spec.concordance.alpha)
                c["q_hierarchical"], c["tested"], c["bias_significant"] = q, tested, rej
            conc.append(c)
        conc = pd.concat(conc, ignore_index=True) if conc else pd.DataFrame()
        conc.to_csv(folder / "concordance.csv", index=False)
        rp_long, rp_sum = [], []
        if spec.rna_protein:
            from .rna_protein import compute as rna_protein
            for pair in spec.rna_protein:
                lg, sm = rna_protein(self.store, t, pair, pair.min_cells)
                rp_long.append(lg)
                rp_sum.append(sm)
            pd.concat(rp_long, ignore_index=True).to_csv(folder / "rna_protein.csv", index=False)
            pd.concat(rp_sum, ignore_index=True).to_csv(folder / "rna_protein_summary.csv", index=False)
        rp_sum = pd.concat(rp_sum, ignore_index=True) if rp_sum else pd.DataFrame()
        niche_info = None
        if spec.niches is not None:
            niche_info = self._niches(spec, t, folder)
            wide = t["donor_table"]
            wide.to_csv(folder / "donor_table.csv", index=False)
            try:
                wide.to_parquet(folder / "donor_table.parquet", index=False)
            except (ImportError, ValueError):
                pass
        adj_info = self._adjacent(spec, t, folder) if spec.adjacent is not None else None
        plug = {}
        for p in spec.plugins:
            out = folder / "plugins" / p.name
            out.mkdir(parents=True, exist_ok=True)
            ctx = _plugins.PluginContext(wide, t["proportions"], t["missingness"], h, depth,
                                         self._objects_fn(t, spec), out)
            plugin = _plugins.get(p.name)
            try:
                plug[p.name] = {"version": plugin.version, **plugin.run(ctx, p.options)}
            except Exception as e:   # a plug-in's failure is reported, and the core results kept
                plug[p.name] = {"version": getattr(plugin, "version", "?"), "error": f"{type(e).__name__}: {e}"}
        miss = t["missingness"]
        unmapped = t["labels"][~t["labels"]["mapped"].astype(bool) | (t["labels"]["atlas_type"] == UNMAPPED)]
        record = {"integration": spec.name, "run_id": run_id, "spec_hash": spec.hash(), "release": spec.release,
                  "catalogue_hash": release.catalogue_hash, "depth": depth,
                  "donors": int(len(wide)), "datasets_used": int(t["datasets"]["selected"].sum()) if len(t["datasets"]) else 0,
                  "present": miss[miss["status"] == "present"].groupby("modality").size().to_dict(),
                  "unmapped_objects": int(unmapped["objects"].sum()) if len(unmapped) else 0,
                  "hierarchy": t.get("hierarchy_ref") or "inline",
                  "hierarchy_issues": h.issues, "known_biases": spec.concordance.known_biases,
                  "modality_notes": _modality_notes(t, self._panel_families(spec, t)), "plugins": plug,
                  "rna_protein": int(len(rp_sum)), **({"niches": niche_info} if niche_info else {}),
                  **({"adjacent": adj_info} if adj_info else {}),
                  "environment": environment(), "metaatlas": __version__, "started": started, "finished": _now(),
                  "folder": str(folder)}
        (folder / "report.md").write_text(_report(record, t, conc, rp_sum), encoding="utf-8", newline="\n")
        (folder / "run.json").write_text(json.dumps(record, indent=1, default=str) + "\n", encoding="utf-8", newline="\n")
        return record

    def _adjacent(self, spec, t, folder) -> dict:
        """E3.11: each used spot dataset with an adjacent section, registered (or through its
        given transform) and compared spot by spot within the study's distance limits.
        Writes adjacent_pairs.csv, adjacent_types.csv and adjacent_spots.csv."""
        from ..deconvolution import spot_nodes
        from . import adjacent as A
        from .neighbourhoods import dataset_cells
        from .spots import at_depth
        a = spec.adjacent
        dec = spec.deconvolution[a.modality]
        h, depth = t["hierarchy"], t["depth"]
        recs = {r["id"]: r for r in self.catalog.records("dataset", release=spec.release)}
        ds = t["datasets"]
        used = ds[ds["selected"] & (ds["modality_group"] == a.modality)] if len(ds) else ds
        pairs, types, spots = [], [], []
        for _, r in used.iterrows():
            rec = recs.get(r["id"], {})
            adj = rec.get("adjacent")
            if not adj:
                continue
            dist = rec.get("adjacent_distance_um")
            st = A.status(dist, a.flag_um, a.refuse_um)
            row = {"dataset": r["id"], "adjacent": adj, "donor": r["donor"], "distance_um": dist, "status": st,
                   "transform": "", "score": np.nan, "uncertainty_um": np.nan, "rotation_deg": np.nan,
                   "scale": np.nan, "spots": 0, "edge_spots": 0, "spots_compared": 0, "mae": np.nan,
                   "dominant_agreement": np.nan, "dominant_chance": np.nan, "matrix": "", "note": ""}
            pairs.append(row)
            if st == "refused":
                row["note"] = f"sections {dist:g} µm apart, beyond refuse_um {a.refuse_um:g}" if dist is not None \
                    else "no distance between the sections"
                continue
            if self.store.meta(adj) is None:
                row["status"], row["note"] = "refused", f"{adj} has no object table (run metaatlas objects ingest)"
                continue
            o = self.store.read(r["id"])
            pos = pd.DataFrame({"barcode": o["spots: barcode"].astype(str).to_numpy(),
                                "x": o["centroid_x_um"].to_numpy(float),
                                "y": o["centroid_y_um"].to_numpy(float)}).drop_duplicates("barcode").set_index("barcode")
            nodes, _ = spot_nodes(self._deconv(), r["id"], dec.result, h, dec.mapping)
            props, _ = at_depth(nodes, h, depth)
            bc = nodes["barcode"].astype(str).to_numpy()
            keep = pd.Index(bc).isin(pos.index)
            bc, props = bc[keep], props.loc[keep].reset_index(drop=True)
            sxy = pos.loc[bc, ["x", "y"]].to_numpy(float)
            cells = dataset_cells(self.store.read(adj), (h, t["mappings"]), depth)
            cxy = cells[["x", "y"]].to_numpy(float)
            dens = A.Density(cxy, a.raster_um, a.sigma_um)
            field = None
            given = rec.get("adjacent_affine")
            if given is not None and a.use_transform:
                M = np.asarray(given, float)[:2]
                row["transform"] = "given"
            else:
                geo = (self.store.meta(r["id"]).get("napari") or {}).get("visium") or {}
                im = (geo.get("images") or {}).get("hires") or (geo.get("images") or {}).get("lowres")
                if not im or not Path(im["path"]).exists():
                    row["status"], row["note"] = "refused", "no transform and no H&E image to register with"
                    continue
                m = 6 * a.sigma_um
                g = A.Grid(sxy[:, 0].min() - m, sxy[:, 0].max() + m, sxy[:, 1].min() - m, sxy[:, 1].max() + m,
                           a.raster_um)
                he = A.he_darkness(im["path"], float(im["um_per_px"]), g, a.sigma_um)
                reg = A.register(he, g, dens, max_rotation_deg=a.max_rotation_deg)
                M = reg["matrix"]
                row.update(transform="registered", score=reg["score"], uncertainty_um=reg["uncertainty_um"],
                           rotation_deg=reg["rotation_deg"], scale=reg["scale"])
                if a.non_rigid:
                    field = A.non_rigid(he, g, dens, M)
                    row["transform"] = "registered+non-rigid"
                if reg["score"] < a.min_score and st == "ok":
                    row["status"] = "flagged"
                    row["note"] = f"registration score {reg['score']:.2f} below min_score {a.min_score:g}"
            if st == "flagged" and not row["note"]:
                row["note"] = f"sections {dist:g} µm apart, beyond flag_um {a.flag_um:g}"
            row["matrix"] = json.dumps(np.round(np.asarray(M, float), 8).tolist())
            def fwd(xy, M=M, field=field):
                return A.apply(M, xy) + (field(xy) if field is not None else 0.0)
            cv = A.to_visium(M, field)(cxy)
            ok = cells["type"].astype(str) != "(unmapped)"
            counts = A.spot_counts(sxy, cv[ok.to_numpy()], cells.loc[ok, "type"].astype(str).to_numpy(),
                                   list(props.columns), dens, fwd)
            compared = (counts["coverage"].to_numpy() >= a.min_coverage) & (counts["cells"].to_numpy() >= a.min_cells)
            tab, summ = A.compare(props, counts, compared)
            Q = summ.pop("_Q")
            row.update(spots=int(len(sxy)), edge_spots=int((counts["coverage"].to_numpy() < a.min_coverage).sum()),
                       **summ)
            tab.insert(0, "dataset", r["id"])
            tab.insert(1, "status", row["status"])
            types.append(tab)
            sp = pd.DataFrame({"dataset": r["id"], "barcode": bc, "x": sxy[:, 0], "y": sxy[:, 1],
                               "coverage": counts["coverage"].to_numpy(), "cells": counts["cells"].to_numpy(),
                               "compared": compared})
            for j, ty in enumerate(props.columns):
                sp[f"deconvolution:{ty}"] = props[ty].to_numpy()
                sp[f"adjacent:{ty}"] = Q[:, j]
            spots.append(sp)
        pt = pd.DataFrame(pairs, columns=["dataset", "adjacent", "donor", "distance_um", "status", "transform", "score",
                                          "uncertainty_um", "rotation_deg", "scale", "spots", "edge_spots",
                                          "spots_compared", "mae", "dominant_agreement", "dominant_chance", "matrix",
                                          "note"])
        pt.to_csv(folder / "adjacent_pairs.csv", index=False)
        (pd.concat(types, ignore_index=True) if types else
         pd.DataFrame(columns=["dataset", "status", "type", "spots", "ccc", "r", "mae", "mean_deconvolution",
                               "mean_adjacent"])).to_csv(folder / "adjacent_types.csv", index=False)
        (pd.concat(spots, ignore_index=True) if spots else
         pd.DataFrame(columns=["dataset", "barcode", "x", "y", "coverage", "cells", "compared"])).to_csv(
            folder / "adjacent_spots.csv", index=False)
        return {"modality": a.modality, "limits": a.limits(), "pairs": int(len(pt)),
                "status": pt["status"].value_counts().to_dict() if len(pt) else {},
                "transforms": pt["transform"].value_counts().to_dict() if len(pt) else {}}

    def _windows_of(self, spec, t, ds, mod, depth, wspec, sspec, factors=None, programmes=()):
        """One dataset's windows: its spots for a spot modality (E3.2), else windows of its cells.
        With `programmes` (E3.3), spots carry their scores as `p:<name>` (NA without counts)."""
        from . import niches as N
        from . import spots as SP
        if mod in spec.deconvolution:
            w, rep = SP.spot_windows(self._deconv(), self.store, ds, spec.deconvolution[mod], t["hierarchy"], depth,
                                     sspec, factors)
            if programmes and len(w):
                w = self._programme_scores(w, ds, programmes)
            return w, rep
        return N.dataset_windows(self.store.read(ds), wspec, (t["hierarchy"], t["mappings"]), depth), None

    def _programme_scores(self, w, ds, refs):
        from ..expression import ExpressionStore
        from .programmes import ProgrammeRegistry, dataset_scores
        es = ExpressionStore.of(self.catalog)
        reg = ProgrammeRegistry.of(self.catalog)
        progs = [reg.get(r) for r in refs]
        w = w.copy()
        if not es.has(ds):
            for p in progs:
                w[f"p:{p.name}"] = np.nan
            return w
        o = self.store.read(ds)
        row_of = pd.Series(np.arange(len(o)), index=o["spots: barcode"].astype(str).to_numpy())
        row_of = row_of[~row_of.index.duplicated()]
        rows = row_of.reindex(w["barcode"].astype(str)).to_numpy()
        ok = ~pd.isna(rows)
        sc = dataset_scores(es, ds, progs, rows[ok].astype(int))
        for p in progs:
            col = np.full(len(w), np.nan)
            col[ok] = sc[p.name].to_numpy()
            w[f"p:{p.name}"] = col
        return w

    def windows(self, spec: IntegrationSpec, modalities=None, window=None, spots=None, depth=None) -> dict:
        """{modality: windows of every used dataset} (with dataset and donor columns), to define
        niches from (`niches.define`): cell windows for cell-resolved modalities, spots for spot
        modalities. Settings as the integration's `niches:` (window, spots, depth)."""
        from . import spots as SP
        from .neighbourhoods import WindowSpec
        ns = spec.niches
        t = self.tables(spec)
        wspec = WindowSpec(**(window if window is not None else (ns.window if ns else {})))
        sspec = SP.SpotSpec(**(spots if spots is not None else (ns.spots if ns else {})))
        depth = depth or (ns.depth if ns and ns.depth else t["depth"])
        out = {}
        for ds, (donor, mod) in sorted(t["frames"].items()):
            if modalities and mod not in modalities:
                continue
            w, _ = self._windows_of(spec, t, ds, mod, depth, wspec, sspec,
                                    programmes=(ns.programmes if ns else ()))
            if len(w):
                out.setdefault(mod, []).append(w.assign(dataset=ds, donor=donor))
        return {m: pd.concat(v, ignore_index=True) for m, v in out.items()}

    def _niches(self, spec, t, folder) -> dict:
        """E3.6: windows of each used dataset, assigned the definition's niches; abundance per
        donor × modality (`niches.csv`), niche columns in the donor table, and concordance."""
        from . import niches as N
        from . import spots as SP
        from .neighbourhoods import WindowSpec
        ns = spec.niches
        d = N.NicheRegistry.of(self.catalog).get(ns.definition)
        wspec = WindowSpec(**ns.window)
        sspec = SP.SpotSpec(**ns.spots)
        depth = ns.depth or t["depth"]
        mods = ns.modalities or list(spec.modalities)
        spot_mods = [m for m in mods if m in spec.deconvolution]
        # E3.5: the bias factors of each spot modality against a cell-resolved one
        factors, fac_tables = {}, []
        if isinstance(ns.correction, dict):                 # given factors
            for m in spot_mods:
                factors[m] = {str(k): float(v) for k, v in ns.correction.items()}
                fac_tables.append(pd.DataFrame({"type": list(factors[m]), "factor": list(factors[m].values()),
                                                "applied": True, "modality": m, "against": "(given)", "depth": depth}))
        elif ns.correction:
            if ns.correction in spec.deconvolution or ns.correction not in spec.modalities:
                raise ValueError(f"niches.correction {ns.correction!r}: a cell-resolved modality of this integration")
            for m in spot_mods:
                by_donor = {}
                for ds, (donor, mod) in sorted(t["frames"].items()):
                    if mod == m:
                        w, _ = self._windows_of(spec, t, ds, mod, depth, wspec, sspec)
                        x = w[[c for c in w.columns if c.startswith("n:")]].div(w["cells"], axis=0)
                        x.columns = [c[2:] for c in x.columns]
                        by_donor[donor] = pd.concat([by_donor[donor], x]) if donor in by_donor else x
                ft = SP.bias_factors(by_donor, t["proportions"], ns.correction, depth)
                factors[m] = dict(zip(ft["type"], ft["factor"], strict=True))
                fac_tables.append(ft.assign(modality=m, against=ns.correction, depth=depth))
        if fac_tables:
            pd.concat(fac_tables, ignore_index=True).to_csv(folder / "niche_bias_factors.csv", index=False)
        per_window, spot_reports = [], []
        for ds, (donor, mod) in sorted(t["frames"].items()):
            if mod not in mods:
                continue
            if mod in spot_mods:
                variants = [(mod, None)] + ([(f"{mod}:corrected", factors[mod])] if mod in factors else [])
                for label, fac in variants:
                    w, rep = self._windows_of(spec, t, ds, mod, depth, wspec, sspec, fac, programmes=d.programmes)
                    spot_reports.append({**rep, "modality": label})
                    if not w.empty:     # corrected spots are centred like the uncorrected ones
                        a = N.assign(d, w, mod, rule=ns.rule)
                        per_window.append(a.assign(dataset=ds, donor=donor, modality=label))
                continue
            w, _ = self._windows_of(spec, t, ds, mod, depth, wspec, sspec)
            if w.empty:
                continue
            a = N.assign(d, w, mod, rule=ns.rule)
            per_window.append(a.assign(dataset=ds, donor=donor, modality=mod))
        aw = pd.concat(per_window, ignore_index=True) if per_window else pd.DataFrame(
            columns=["dataset", "donor", "modality", "window", "niche", "cells"])
        mods = mods + [f"{m}:corrected" for m in factors]
        keep = [c for c in ("dataset", "donor", "modality", "window", "barcode", "slab", "x", "y", "thickness_um",
                            "covered", "cells", "niche", "confidence", "fit_p", "equivalent_group", "rule",
                            "definition") if c in aw.columns] + [c for c in aw.columns if str(c).startswith("p:")]
        aw[keep].to_csv(folder / "niche_windows.csv", index=False)
        ab = N.abundance(aw, d)
        ab.to_csv(folder / "niches.csv", index=False)
        wide = t["donor_table"].set_index("donor")
        for mod in mods:
            part = ab[ab["modality"] == mod]
            for n in d.names:
                p = part[part["niche"] == n].set_index("donor")
                wide[f"{mod}:niche:{n}:windows"] = p["windows"].reindex(wide.index)
                wide[f"{mod}:niche:{n}:proportion"] = p["proportion"].reindex(wide.index)
        t["donor_table"] = wide.reset_index()
        conc = []
        pairs = list(ns.pairs if ns.pairs is not None else spec.concordance.pairs)
        pairs += [(f"{a}:corrected", b) for a, b in pairs if a in factors] + \
                 [(a, f"{b}:corrected") for a, b in pairs if b in factors]
        for a, b in pairs:
            if a in mods and b in mods:
                conc.append(N.concordance(ab, a, b, spec.concordance.scale, 1 - spec.concordance.alpha))
        conc = pd.concat(conc, ignore_index=True) if conc else pd.DataFrame()
        conc.to_csv(folder / "niche_concordance.csv", index=False)
        return {"definition": d.ref, "window": wspec.record(), "depth": depth, "modalities": mods,
                "windows": int(len(aw)), "unassigned": int((aw["niche"] == N.UNASSIGNED).sum()) if len(aw) else 0,
                "rule": ns.rule or ("likelihood" if d.weights else "centroid"),
                **({"spots": {"settings": sspec.record(), "datasets": spot_reports}} if spot_reports else {}),
                **({"correction": {"against": ns.correction if isinstance(ns.correction, str) else "(given)",
                                   "factors": factors,
                                   "supported": {m: sorted(ft.loc[ft["supported"].astype(bool), "type"])
                                                 for m, ft in zip(factors, fac_tables, strict=True)
                                                 if "supported" in ft.columns}}} if factors else {})}

    def _panel_families(self, spec, t) -> list[str]:
        ds = t["datasets"]
        used = set(ds.loc[ds["selected"], "id"]) if len(ds) else set()
        fam = {p["id"]: p.get("family") for p in self.catalog.records("panel", release=spec.release)}
        return sorted({fam.get(d.get("panel")) for d in self.catalog.records("dataset", release=spec.release)
                       if d["id"] in used and d.get("panel")} - {None})

    def _objects_fn(self, t, spec):
        def objects(modality):
            for ds, (donor, mod) in sorted(t["frames"].items()):
                if mod == modality:
                    frame, _ = apply(self.store.read(ds), t["mappings"], t["hierarchy"])
                    yield ds, donor, frame
        return objects

    def runs(self, name=None) -> list[dict]:
        if not self.root.exists():
            return []
        out = []
        for d in sorted(self.root.iterdir()):
            if name and d.name != name:
                continue
            for r in sorted(d.iterdir()):
                if (r / "run.json").exists():
                    out.append(json.loads((r / "run.json").read_text(encoding="utf-8")))
        return out


def _tree_parent(h, c):
    """For hierarchical testing: a (depth, node) row's parent is its ancestor's row one level up
    (for a leaf or unresolved node carried down, the same node one level up)."""
    keys = set(zip(c["depth"], c["node"], strict=True))
    out = {}
    for d, n in keys:
        par = (d - 1, h.at_depth(n, d - 1)) if d > 1 else None
        out[(d, n)] = par if par in keys else None
    return out


def _fmt(x, nd=3):
    return "NA" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{nd}f}"


def _modality_notes(t, families=()) -> list[str]:
    """Known biases of the modalities used, stated with the results without being asked (E1.7)."""
    ds = t["datasets"]
    used = ds[ds["selected"]] if len(ds) else ds
    cat_mods = set(used["modality"]) if len(used) else set()
    notes = []
    if "xenium" in cat_mods:
        notes.append("Xenium measures only its panel's genes: cell types are as good as the panel's markers, "
                     "and a gene off a dataset's panel is missing, never 0.")
        notes.append("Xenium segmentation assigns some transcripts of neighbouring cells to a cell (spill-over); "
                     "rare types next to abundant ones can look like mixtures.")
        if {"3d-cytometry"} & cat_mods:
            notes.append("Xenium sections are about 5–10 µm thick; 3D cytometry volumes are usually about 50 µm. "
                         "Cells cut by the section are under-counted in Xenium, more so for large cells.")
        if len(families) > 1:
            notes.append("Xenium datasets use several panel families (" + ", ".join(families)
                         + "): the family is a batch (`panel.family` in experiments); compare genes only where "
                           "both panels hold them.")
    return notes


def _report(record, t, conc, rp_sum=None) -> str:
    miss = t["missingness"]
    lines = [f"# Integration {record['integration']} ({record['run_id']})", "",
             f"Release {record['release']}; {record['donors']} donors; table depth {record['depth']}.", "",
             "## Donors per modality", "", "| Modality | present | missing | excluded | empty |", "|---|---|---|---|---|"]
    for mod, part in miss.groupby("modality"):
        s = part["status"].value_counts()
        lines.append(f"| {mod} | {s.get('present', 0)} | {s.get('missing', 0)} | {s.get('excluded', 0)} | {s.get('empty', 0)} |")
    lab = t["labels"]
    un = lab[lab["atlas_type"] == UNMAPPED].groupby(["modality", "source", "label", "reason"])["objects"].sum()
    lines += ["", "## Unmapped labels", ""]
    if len(un):
        lines += ["| Modality | Source | Label | Why | Objects |", "|---|---|---|---|---|"]
        lines += [f"| {m} | {s} | {lb} | {r} | {n} |" for (m, s, lb, r), n in un.items()]
    else:
        lines.append("None.")
    if record["hierarchy_issues"]:
        lines += ["", "## Hierarchy notes", ""] + [f"- {i}" for i in record["hierarchy_issues"]]
    if len(conc):
        lines += ["", "## Concordance", "", "| Pair | Depth | Node | Donors | CCC (95% CI) | r | Bias (95% CI) | Limits of agreement |",
                  "|---|---|---|---|---|---|---|---|"]
        for r in conc.itertuples():
            lines.append(f"| {r.a} vs {r.b} | {r.depth} | {r.node} | {r.n_donors} | {_fmt(r.ccc)} ({_fmt(r.ccc_low)}, "
                         f"{_fmt(r.ccc_high)}) | {_fmt(r.pearson_r)} | {_fmt(r.bias, 4)} ({_fmt(r.bias_low, 4)}, "
                         f"{_fmt(r.bias_high, 4)}) | {_fmt(r.loa_low, 4)} to {_fmt(r.loa_high, 4)} |")
        lines += ["", "Bias is the mean of the second modality minus the first, on the "
                  f"{conc['scale'].iloc[0]} scale."]
    if rp_sum is not None and len(rp_sum):
        lines += ["", "## RNA against protein (donor level)", "",
                  "| RNA | Protein | Gene | Node | Donors | Pearson r of logs (95% CI) | Spearman ρ | log–log slope (95% CI) | Adjusted slope (95% CI) |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for r in rp_sum.itertuples():
            if pd.isna(r.pearson_log):
                lines.append(f"| {r.rna} | {r.protein} | {r.gene} | {r.node} | {r.donors} | {r.note} | | | |")
                continue
            lines.append(f"| {r.rna} | {r.protein} | {r.gene} | {r.node} | {r.donors} | {_fmt(r.pearson_log)} "
                         f"({_fmt(r.pearson_low)}, {_fmt(r.pearson_high)}) | {_fmt(r.spearman)} | {_fmt(r.slope_log)} "
                         f"({_fmt(r.slope_low)}, {_fmt(r.slope_high)}) | "
                         + (f"{_fmt(r.adjusted_slope)} ({_fmt(r.adjusted_low)}, {_fmt(r.adjusted_high)}) |"
                            if pd.notna(r.adjusted_slope) else "not estimated |"))
        lines += ["", "RNA and protein come from different sections and cells: this is an association across donors, "
                  "not a per-cell comparison. The adjusted slope compares donors within their groups, leaves the gene out "
                  "of its own RNA library, and is corrected for the sampling noise of the protein means."]
    notes = list(record.get("modality_notes") or []) + list(record["known_biases"] or [])
    if notes:
        lines += ["", "## Known biases", ""] + [f"- {b}" for b in notes]
    if record["plugins"]:
        lines += ["", "## Plug-ins", ""] + [f"- {k}: {json.dumps(v, default=str)}" for k, v in record["plugins"].items()]
    return "\n".join(lines) + "\n"
