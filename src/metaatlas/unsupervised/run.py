"""Running an analysis (E4.0): select the cells, normalise, reduce, integrate, cluster, check the
quality, fit the trajectories, and write a versioned run folder.

    from metaatlas.unsupervised import Analyses, load
    a = Analyses(catalog)
    ref = a.register(load("kidney-states.yaml"))         # "kidney-states@1"
    run = a.run(ref)                                      # {"folder", "run_id", ...}

`<store>/analyses/<name>/v<N>.json` holds each spec version; a run writes
`<store>/analyses/<name>/runs/<run_id>/`:

| File | Contents |
|---|---|
| `analysis.yaml` | the spec |
| `cells.parquet` | every cell: dataset, row, donor, cohort, its label, batch keys (`(none)` for a dataset without the key), a cluster per resolution; `domain` and `transferred` when asked |
| `embedding.npz` | `pca`, `integrated` (cells × dims), the genes and the PCA loadings |
| `markers.csv` | per cluster at the chosen resolution: the markers |
| `quality.json` | per resolution: clusters, stability; iLISI / cLISI and silhouettes before and after integration; flagged clusters |
| `states.csv` | each state's cells (one bool column per state) |
| `trajectory_<name>.parquet` | per cell in scope: pseudotime (0–1), per-lineage pseudotime and weights, the main lineage |
| `trajectory_<name>.json` | the lineages, start and end clusters, curves, settings |
| `domains.parquet`, `domains.json` | with `domains`: per spot, each domain's probability and any gradients; the fit |
| `transfer.parquet`, `transfer.json` | with `transfer`: per query cell, the transferred label, confidence, novelty and status; the reference, the counts, the reference's leave-one-donor-out accuracy |
| `run.json` | provenance: spec hash, release, datasets with their object tables' hashes, software, seed, timings |

The same spec, release and seed give identical results (VV-UNS-10).
"""
from __future__ import annotations

import datetime
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

from . import methods as M
from .spec import BATCH_COLUMNS, AnalysisSpec
from .states import CellState, StateRegistry, members

NO_LEVEL = "(none)"         # a batch key's level for datasets that do not have it


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def _versions():
    from importlib import metadata
    out = {"python": platform.python_version(), "numpy": np.__version__}
    for p in ("metaatlas", "harmonypy", "leidenalg", "igraph", "vtea-core", "scipy", "scvi-tools"):
        try:
            out[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            out[p] = None
    return out


class Analyses:
    def __init__(self, catalog):
        self.catalog = catalog
        if not catalog.store_dir:
            raise ValueError("this catalogue has no store folder")
        self.root = Path(catalog.store_dir) / "analyses"

    # ---- records ---------------------------------------------------------------------------

    def versions(self, name) -> list[int]:
        d = self.root / name
        return sorted(int(p.stem[1:]) for p in d.glob("v*.json")) if d.exists() else []

    def register(self, spec: AnalysisSpec) -> str:
        """The spec as a version of its name: the same content keeps its version."""
        for v in self.versions(spec.name):
            if self.get(f"{spec.name}@{v}").hash() == spec.hash():
                return f"{spec.name}@{v}"
        v = (self.versions(spec.name) or [0])[-1] + 1
        (self.root / spec.name).mkdir(parents=True, exist_ok=True)
        (self.root / spec.name / f"v{v}.json").write_text(json.dumps(spec.model_dump(mode="json"), indent=1) + "\n",
                                                          encoding="utf-8")
        return f"{spec.name}@{v}"

    def get(self, ref) -> AnalysisSpec:
        name, _, v = str(ref).partition("@")
        vs = self.versions(name)
        if not vs:
            raise ValueError(f"no analysis {name!r}")
        v = int(v) if v else vs[-1]
        return AnalysisSpec.model_validate(json.loads((self.root / name / f"v{v}.json").read_text(encoding="utf-8")))

    def runs(self, name) -> list[dict]:
        d = self.root / name / "runs"
        out = []
        for rj in sorted(d.glob("*/run.json")) if d.exists() else []:
            r = json.loads(rj.read_text(encoding="utf-8"))
            out.append({k: r[k] for k in ("analysis", "version", "run_id", "release", "cells", "finished")})
        return out

    def folder(self, name, run_id) -> Path:
        p = self.root / name / "runs" / run_id
        if not (p / "run.json").exists():
            raise ValueError(f"no run {run_id!r} of analysis {name!r}")
        return p

    # ---- data ------------------------------------------------------------------------------

    def _hashes(self, ostore, d) -> dict:
        """A dataset's content hashes: its object table, and its counts in the expression store."""
        out = {"id": d, "objects": (ostore.meta(d) or {}).get("sha256")}
        from ..expression import ExpressionStore
        es = ExpressionStore.of(self.catalog)
        if es.has(d):
            out["counts"] = es.digest(d)
        return out

    def datasets(self, spec: AnalysisSpec) -> pd.DataFrame:
        from ..experiments.select import select
        from ..experiments.spec import ExperimentSpec
        from ..expression import ExpressionStore
        ex = ExperimentSpec(name=spec.name, release=spec.release, source={"objects": "ingested"},
                            select=spec.select, design={"outcomes": [{"composition": {}}]})
        from ..objects import ObjectStore
        from .features import space_of
        ds = select(self.catalog, ex).datasets.copy()
        mods = self.catalog.datasets(release=spec.release).set_index("id")["modality"]
        ds["modality"] = ds["id"].map(mods)
        chosen = ds[ds["selected"]]
        kind = space_of(chosen["modality"].dropna(), spec.features.space) if len(chosen) else "rna"
        if kind == "imaging":
            have, why = set(ObjectStore.of(self.catalog).datasets()), "no object table (metaatlas objects ingest)"
        else:
            es = ExpressionStore.of(self.catalog)
            have, why = {d for d in chosen["id"] if es.has(d)}, "no counts in the expression store (metaatlas objects ingest)"
        for i, r in chosen.iterrows():
            if r["id"] not in have:
                ds.loc[i, "selected"] = False
                ds.loc[i, "reasons"] = why
        return ds

    def _table(self, spec, view, d, r, n, labels) -> pd.DataFrame:
        labels, sources = labels
        t = pd.DataFrame({"dataset": d, "row": np.arange(n), "donor": r["donor"], "cohort": r.get("group"),
                          "label": labels[:n], "label_source": sources[:n]})
        for key in sorted(set(spec.integrate.batch) | set(spec.quality.keys)
                          | ({spec.features.scale_by} - {"none"})):
            colname = BATCH_COLUMNS.get(key, key)
            v = view.at[d, colname] if colname in view.columns else (d if colname == "id" else None)
            # a technology without the key (snRNA-seq has no panel family): a level of its own
            t[key] = NO_LEVEL if v is None or (isinstance(v, float) and np.isnan(v)) or v == "" else v
        return t

    @staticmethod
    def _labels(o):
        """The cells' labels and their sources (the object table's cell_type and cell_type_source)."""
        def col(c):
            return o[c].astype(object).where(o[c].notna(), None).to_numpy() if c in o.columns \
                else np.full(len(o), None, dtype=object)
        return col("cell_type"), col("cell_type_source")

    def space(self, spec, ds):
        """The feature space (features.py) and the cells' table."""
        from . import features as F
        chosen = ds[ds["selected"]].sort_values("id")
        if chosen.empty:
            raise ValueError("no dataset is selected (see the reasons in datasets())")
        kind = F.space_of(chosen["modality"], spec.features.space)
        if kind == "imaging":
            return self._imaging(spec, chosen)
        X, genes, cells = self._cells(spec, ds)
        norm = spec.features.normalise
        norm = ("area" if kind == "xenium" else "cp10k") if norm == "auto" else norm
        cells["total_counts"] = np.asarray(X.sum(1)).ravel()
        keep = np.ones(len(cells), bool)
        if spec.features.min_counts:
            keep = np.asarray(X.sum(1)).ravel() >= spec.features.min_counts
        settings = {"normalise": norm, "min_counts": spec.features.min_counts, "cells_left_out": int((~keep).sum())}
        if norm == "area":
            from ..objects import ObjectStore
            ost = ObjectStore.of(self.catalog)
            area = np.concatenate([ost.read(d)["area_um2"].to_numpy(float)[: int((cells["dataset"] == d).sum())]
                                   for d in chosen["id"]])
            L = F.log_per_area(X, area)
            settings["unit"] = f"counts per {F.AREA_UNIT:g} µm²"
        else:
            L = M.log_cp10k(X)
        raw = sp.csr_matrix(X)[keep] if spec.integrate.method == "scvi" else None
        if not keep.all():
            L, cells = L[keep], cells[keep].reset_index(drop=True)
        return F.Space(kind, list(genes), L.tocsr(), [], settings, raw), cells

    def _imaging(self, spec, chosen):
        from ..objects import ObjectStore
        from . import features as F
        ost = ObjectStore.of(self.catalog)
        view = self.catalog.datasets(release=spec.release).set_index("id")
        tables, dicts, cells = [], {}, []
        for _, r in chosen.iterrows():
            d = r["id"]
            o = ost.read(d)
            tables.append(o)
            dicts[d] = ost.read(d, dictionary=True)
            cells.append(self._table(spec, view, d, r, len(o), self._labels(o)))
        cells = pd.concat(cells, ignore_index=True)
        allowed = None
        if spec.features.comparability == "records":
            from .comparability import accepted
            key = spec.features.scale_by if spec.features.scale_by != "none" else "site"
            levels = set(cells[key].astype(str)) if key in cells.columns else \
                {str(view.at[d, key]) for d in chosen["id"]} if key in view.columns else set()
            allowed = {m for m, lv in accepted(self.catalog, key).items() if levels <= lv}
        return F.imaging_space(tables, dicts, cells, spec.features, allowed), cells

    def _cells(self, spec, ds):
        """Counts (cells × shared genes), the genes, and the cells' table."""
        from ..expression import GENE_TYPE, ExpressionStore
        from ..objects import ObjectStore
        es, ostore = ExpressionStore.of(self.catalog), ObjectStore.of(self.catalog)
        view = self.catalog.datasets(release=spec.release).set_index("id")
        chosen = ds[ds["selected"]].sort_values("id")
        if chosen.empty:
            raise ValueError("no dataset is selected (see the reasons in datasets())")
        gene_sets, mats, cells = [], [], []
        for _, r in chosen.iterrows():
            f = es.features(r["id"])
            gene_sets.append([n for n, t in zip(f["name"], f["type"], strict=True) if t == GENE_TYPE])
        shared = [g for g in gene_sets[0] if all(g in set(s) for s in gene_sets[1:])]
        if spec.features.genes:
            missing = [g for g in spec.features.genes if g not in set(shared)]
            if missing:
                raise ValueError(f"genes not measured in every dataset: {missing[:10]}")
        for _, r in chosen.iterrows():
            d = r["id"]
            f = es.features(d)
            col = {n: j for j, (n, t) in enumerate(zip(f["name"], f["type"], strict=True)) if t == GENE_TYPE}
            m = es.matrix(d).tocsr()
            mats.append(m[:, [col[g] for g in shared]])
            cells.append(self._table(spec, view, d, r, m.shape[0], self._labels(ostore.read(d))))
        X = sp.vstack(mats).tocsr()
        return X, shared, pd.concat(cells, ignore_index=True)

    def _project(self, spec, full, space_s, cells_s, clusters_s, chosen, P, H, loadings, hv, trajs, states):
        """Every cell from the sketch's results (sketch.py)."""
        from . import sketch as SK
        space, cells, sk = full
        cells = cells.copy()
        mask = np.zeros(len(cells), bool)
        mask[sk] = True
        scale = (not space.dense) and spec.reduce.scale
        mu, sd = SK.scaling(space_s.values[:, hv])
        zmean = space_s.matrix(hv, scale=spec.reduce.scale).mean(0)
        P_all = SK.project_scores(space.values[:, hv], mu, sd, zmean, loadings, scale=scale)
        P_all[sk] = P
        keys = list(spec.integrate.batch) if spec.integrate.method != "none" else []
        H_all = P_all + SK.batch_shift(P, H, cells_s[keys], cells[keys])
        H_all[sk] = H
        nn = SK.neighbours(H, H_all, spec.sketch.k)
        clusters = {}
        for res, lab_s in clusters_s.items():
            lab, conf = SK.vote(lab_s, nn)
            lab[sk], conf[sk] = lab_s, 1.0
            clusters[res] = lab
            cells[f"cluster@{res:g}"] = lab
            if res == chosen:
                cells["projection_confidence"] = conf
        cells["cluster"] = clusters[chosen]
        cells["sketched"] = mask
        nodes, _ = self._nodes(spec, cells)
        annot = self._annotations(cells)
        member = {n: members(s, cells["label"].to_numpy(), space.feature, clusters, chosen, states, nodes, annot)
                  for n, s in states.items()}
        out = {name: (SK.project_trajectory(table, nn, cells, mask), {**info, "projected": True})
               for name, (table, info) in trajs.items()}
        info = {"cells": int(len(sk)), "of": int(len(cells)), "floor": spec.sketch.floor, "k": spec.sketch.k,
                "median_confidence": float(np.median(cells["projection_confidence"][~mask]))
                if (~mask).any() else 1.0}
        return space, cells, clusters, member, out, P_all, H_all, info

    def _nodes(self, spec, cells):
        """For `node` states: node -> the cells under it (E4.15), and the hierarchy's ref."""
        if spec.hierarchy is None:
            return None, None
        from ..integrate.hierarchy import node_members, resolve
        h, maps, href = resolve(spec.hierarchy, self.catalog)
        from .annotations import cell_labels
        lab, src = cells["label"].to_numpy(dtype=object), cells["label_source"].to_numpy(dtype=object)
        extra = cell_labels(self.catalog, spec.annotations, cells) if spec.annotations else []
        return (lambda node: node_members(h, maps, lab, src, node, extra)), href

    def _annotations(self, cells):
        """source -> label per cell, from the annotation store (E4.5), read once per source."""
        from .annotations import cell_labels
        memo = {}

        def get(source):
            if source not in memo:
                memo[source] = cell_labels(self.catalog, [source], cells)[0][1]
            return memo[source]
        return get

    def _states(self, spec):
        reg = StateRegistry.of(self.catalog)
        out = {}
        for name, d in spec.states.items():
            out[name] = reg.get(d) if isinstance(d, str) else CellState(name=name, definition=d)
        return out

    # ---- run -------------------------------------------------------------------------------

    def run(self, spec_or_ref) -> dict:
        spec = self.get(spec_or_ref) if isinstance(spec_or_ref, str) else spec_or_ref
        ref = self.register(spec)
        timings, t0 = {}, time.perf_counter()

        def lap(name):
            nonlocal t0
            timings[name] = round(time.perf_counter() - t0, 3)
            t0 = time.perf_counter()
        ds = self.datasets(spec)
        space, cells = self.space(spec, ds)
        genes = space.names
        lap("read")
        full = None
        if spec.sketch is not None and len(cells) > spec.sketch.cells:
            from . import sketch as SK
            from .features import Space
            sk = SK.sketch_indices(cells["dataset"].astype(str).to_numpy(), spec.sketch.cells, spec.seed,
                                   spec.sketch.floor)
            full = (space, cells, sk)
            space = Space(space.kind, space.names, space.values[sk], space.excluded, space.settings,
                          None if space.counts is None else space.counts[sk])
            cells = cells.iloc[sk].reset_index(drop=True)
            lap("sketch")
        batch_all = cells["dataset"].astype(str)
        if spec.features.genes and space.kind != "imaging":
            hv = np.array(sorted(genes.index(g) for g in spec.features.genes))
        else:
            hv = space.variable(None, batch_all, spec.features.hvg)
        P, loadings, ve = M.pca(space.matrix(hv, scale=spec.reduce.scale), spec.reduce.pcs)
        lap("reduce")
        bkeys = cells[spec.integrate.batch].astype(str) if spec.integrate.batch else pd.DataFrame(index=cells.index)
        if spec.integrate.method == "scvi":
            if space.counts is None:
                raise ValueError("scVI integrates counts: RNA or Xenium analyses only")
            H = M.scvi(space.counts[:, hv], bkeys, spec.integrate.latent, spec.integrate.epochs, spec.seed,
                       spec.compute.device)
        else:
            H = M.harmony(P, bkeys, seed=spec.seed) if spec.integrate.method == "harmony" else P.copy()
        lap("integrate")
        cl, st = spec.cluster, spec.cluster.stability
        edges = M.graph_edges(M.knn(H, cl.k)) if cl.method == "leiden" else None
        clusters, quality_res = {}, []
        for res in cl.settings():
            if cl.method == "leiden":
                lab = M.leiden(edges, len(H), res, spec.seed)
                extra = {}
                stab = M.stability(H, lab, cells["donor"].to_numpy(), res, cl.k, st.seeds, st.leave_donors_out,
                                   st.repeats, spec.seed)
            else:
                arg = (cl.n[0], cl.n[-1]) if cl.method == "auto" else res

                def fit(Q, sd, arg=arg):
                    return M.partition(Q, cl.method, arg, sd)[0]
                lab, extra = M.partition(H, cl.method, arg, spec.seed)
                stab = M.stability_of(H, lab, cells["donor"].to_numpy(), fit, st.seeds, st.leave_donors_out,
                                      st.repeats, spec.seed)
            clusters[res] = lab
            quality_res.append({"resolution": res, "clusters": int(lab.max() + 1), **stab, **extra})
            cells[f"cluster@{res:g}"] = lab
        if spec.cluster.choose is not None:
            chosen = spec.cluster.choose
        else:
            def score(q):
                return np.nanmean([x for x in (q["ari_seeds"], q["ari_leave_donors_out"]) if x is not None] or [0])
            best = max(score(q) for q in quality_res)
            chosen = min(q["resolution"] for q in quality_res if score(q) >= best - 0.02)
        lab = clusters[chosen]
        cells["cluster"] = lab
        lap("cluster")
        mk = space.markers(lab)
        qk = spec.quality.k
        quality = {"resolutions": quality_res, "chosen": chosen, "integration": {}, "flags": []}
        for key in spec.integrate.batch:
            if cells[key].nunique() > 1:
                quality["integration"][key] = {"ilisi_before": float(M.lisi(P, cells[key], qk).mean()),
                                               "ilisi_after": float(M.lisi(H, cells[key], qk).mean()),
                                               "kbet_before": M.kbet(P, cells[key], seed=spec.seed),
                                               "kbet_after": M.kbet(H, cells[key], seed=spec.seed),
                                               "levels": int(cells[key].nunique())}
        known = cells["label"].notna()
        if known.sum() > 10 and cells.loc[known, "label"].nunique() > 1:
            q = M.label_conservation(P[known.to_numpy()], H[known.to_numpy()], cells.loc[known, "label"], qk,
                                     seed=spec.seed)
            quality["over_corrected"] = q.pop("over_corrected")
            quality["labels"] = q
        dom = M.dominated(lab, cells[[k for k in spec.quality.keys if k in cells.columns]], spec.quality.dominated)
        quality["flags"] = dom[dom["flagged"]].to_dict("records")
        quality["dominated"] = dom.to_dict("records")
        lap("quality")
        domain_info = None
        if spec.domains is not None:
            domain_info = self._domains(spec, H, cells)
            lap("domains")
        transfer_info = None
        if spec.transfer is not None:
            transfer_info = self._transfer(spec, H, cells, ds)
            lap("transfer")
        # states and trajectories
        states = self._states(spec)
        nodes, href = self._nodes(spec, cells)
        annot = self._annotations(cells)
        member = {n: members(s, cells["label"].to_numpy(), space.feature, clusters, chosen, states, nodes, annot)
                  for n, s in states.items()}
        trajs = {}
        for tr in spec.trajectories:
            trajs[tr.name] = self._trajectory(tr, space, cells, member, spec.seed,
                                              spec.integrate.batch if spec.integrate.method != "none" else [])
        lap("trajectories")
        sketch_info = None
        if full is not None:
            space, cells, clusters, member, trajs, P, H, sketch_info = self._project(
                spec, full, space, cells, clusters, chosen, P, H, loadings, hv, trajs, states)
            lab = clusters[chosen]
            lap("project")
        # write
        run_id = f"{datetime.datetime.now(datetime.timezone.utc):%Y%m%dT%H%M%S}-{spec.hash()[:8]}"
        folder = self.root / spec.name / "runs" / run_id
        n = 1
        while folder.exists():
            n += 1
            folder = self.root / spec.name / "runs" / f"{run_id}-{n}"
        run_id = folder.name
        folder.mkdir(parents=True)
        (folder / "analysis.yaml").write_text(yaml.safe_dump(spec.model_dump(mode="json"), sort_keys=False,
                                                             allow_unicode=True), encoding="utf-8")
        cells.to_parquet(folder / "cells.parquet", index=False)
        np.savez_compressed(folder / "embedding.npz", pca=P, integrated=H, loadings=loadings, variance=ve,
                            genes=np.array(genes, dtype=object)[hv].astype(str))
        mk.to_csv(folder / "markers.csv", index=False)
        pd.DataFrame(member).to_csv(folder / "states.csv", index=False)
        (folder / "quality.json").write_text(json.dumps(quality, indent=1, default=float) + "\n", encoding="utf-8")
        if domain_info is not None:
            table, info = domain_info
            table.to_parquet(folder / "domains.parquet", index=False)
            (folder / "domains.json").write_text(json.dumps(info, indent=1, default=float) + "\n", encoding="utf-8")
        if transfer_info is not None:
            table, info = transfer_info
            table.to_parquet(folder / "transfer.parquet", index=False)
            (folder / "transfer.json").write_text(json.dumps(info, indent=1, default=float) + "\n", encoding="utf-8")
        tr_summary = {}
        for name, (table, info) in trajs.items():
            table.to_parquet(folder / f"trajectory_{name}.parquet", index=False)
            (folder / f"trajectory_{name}.json").write_text(json.dumps(info, indent=1, default=float) + "\n",
                                                           encoding="utf-8")
            tr_summary[name] = {k: info[k] for k in ("cells", "lineages", "start", "ends")}
        from ..objects import ObjectStore
        ostore = ObjectStore.of(self.catalog)
        used = ds[ds["selected"]].sort_values("id")
        record = {"analysis": spec.name, "version": int(ref.split("@")[1]), "ref": ref, "run_id": run_id,
                  "spec_hash": spec.hash(), "release": spec.release, "seed": spec.seed,
                  "datasets": [self._hashes(ostore, d) for d in used["id"]],
                  "excluded": ds[~ds["selected"]][["id", "reasons"]].to_dict("records"),
                  "space": space.kind, "feature_settings": space.settings, "features_excluded": space.excluded,
                  "cells": int(len(cells)), "genes": len(genes), "hvg": int(len(hv)), "chosen_resolution": chosen,
                  "clusters": int(lab.max() + 1), "trajectories": tr_summary,
                  "domains": None if domain_info is None else {k: domain_info[1][k] for k in
                                                               ("n", "smoothing", "converged", "iterations")},
                  "transfer": None if transfer_info is None else {k: transfer_info[1][k] for k in
                                                                  ("reference_cells", "query_cells", "status")},
                  "sketch": sketch_info,
                  "hierarchy": href if href else ("inline" if spec.hierarchy is not None else None),
                  "timings_s": timings,
                  "software": _versions(), "finished": _now()}
        (folder / "run.json").write_text(json.dumps(record, indent=1, default=float) + "\n", encoding="utf-8")
        return {**record, "folder": str(folder)}

    def _domains(self, spec, H, cells):
        """Spatial domains (E4.7) over the integrated embedding and the spots' positions. Adds
        `domain` to the cells' table; returns (per spot table, settings and fit)."""
        from ..objects import ObjectStore
        from . import domains as D
        dm = spec.domains
        ost = ObjectStore.of(self.catalog)
        xy = np.full((len(cells), 2), np.nan)
        for d, idx in cells.groupby("dataset").indices.items():
            o = ost.read(d)
            rows = cells["row"].to_numpy()[idx]
            xy[idx] = o[["centroid_x_um", "centroid_y_um"]].to_numpy(float)[rows]
        if np.isnan(xy).any():
            bad = sorted(set(cells.loc[np.isnan(xy).any(1), "dataset"]))
            raise ValueError(f"domains need positions; none for some cells of {bad[:5]}")
        W = D.section_weights(xy, cells["dataset"].to_numpy(), dm.radius_um)
        Y = H[:, : min(dm.dims, H.shape[1])]
        depth = None
        if dm.depth == "regress" and "total_counts" in cells:
            tot = cells["total_counts"].to_numpy(float)
            Y = D.regress_depth(Y, tot)
            depth = tot / max(float(np.median(tot)), 1e-12)
        r = D.fit(Y, W, dm.n, dm.smoothing, spec.seed, dm.iterations, depth=depth)
        q = r["q"]
        cells["domain"] = q.argmax(1)
        table = pd.DataFrame({"dataset": cells["dataset"].to_numpy(), "row": cells["row"].to_numpy(),
                              "donor": cells["donor"].to_numpy(), "x_um": xy[:, 0], "y_um": xy[:, 1],
                              "domain": q.argmax(1), "p_max": q.max(1)})
        for k in range(dm.n):
            table[f"p_{k}"] = q[:, k]
        grads = {}
        for g in dm.gradients:
            table[f"gradient:{g.label}"], grads[g.label] = D.gradient(Y, q, W, g.start, g.end, g.steps)
        deg = np.asarray(W.sum(1)).ravel()
        info = {**dm.model_dump(), "dims_used": int(Y.shape[1]), "weights": r["pi"].tolist(), "means": r["mu"].tolist(),
                "variances": r["var"].tolist(), "technical_variance": r["t"].tolist(), "log_likelihood": r["log_likelihood"],
                "objective": r["objective"], "start": r["start"], "iterations": r["iterations"],
                "converged": r["converged"], "neighbours_mean": float(deg.mean()) if len(deg) else 0.0,
                "spots_without_neighbours": int((deg == 0).sum()), "gradients": grads}
        return table, info

    def _transfer(self, spec, H, cells, ds):
        """Label transfer (E4.8) from the reference cells to the query cells. Adds `transferred` to
        the cells' table; returns (per query cell table, summary)."""
        from . import transfer as TR
        tf = spec.transfer
        modality = ds.set_index("id")["modality"]

        def pick(c):
            m = np.ones(len(cells), bool)
            if c.modality:
                m &= cells["dataset"].map(modality).isin(c.modality).to_numpy()
            if c.datasets:
                m &= cells["dataset"].isin(c.datasets).to_numpy()
            return m
        ref, query = pick(tf.reference), pick(tf.query)
        lab = cells["label"].to_numpy(dtype=object)
        labelled = np.array([v is not None and v == v and str(v) != "" for v in lab]) \
            & ~np.isin(lab.astype(str), tf.exclude_labels)
        ref &= labelled & ~query
        if not ref.any() or not query.any():
            raise ValueError(f"transfer: {int(ref.sum())} labelled reference cells and {int(query.sum())} query "
                             "cells; both are needed (and a cell is never both)")
        sup = TR.support(cells["cluster"].to_numpy(), ref)
        out, classes = TR.transfer(H[ref], lab[ref], H[query], tf.k, tf.min_confidence,
                                   cells.loc[query, "cluster"].map(sup).to_numpy(), tf.min_support)
        q = cells[query]
        table = pd.concat([q[["dataset", "row", "donor"]].reset_index(drop=True),
                           pd.Series(q["label"].to_numpy(dtype=object), name="own_label"), out], axis=1)
        cells["transferred"] = None
        cells.loc[query, "transferred"] = out["label"].to_numpy(dtype=object)
        info = {**tf.model_dump(), "classes": classes, "reference_cells": int(ref.sum()),
                "query_cells": int(query.sum()),
                "reference_labels": pd.Series(lab[ref].astype(str)).value_counts().sort_index().to_dict(),
                "status": out["status"].value_counts().to_dict(),
                "support": {str(c): float(v) for c, v in sup.items()},
                "labels": out["label"].dropna().value_counts().sort_index().to_dict()}
        own = table["own_label"]
        has = own.notna().to_numpy() & (own.astype(str) != "").to_numpy()
        if has.any():          # the query's own labels, where it has them: a cross-tabulation, not a truth
            ct = pd.crosstab(own[has].astype(str), table.loc[has, "best"].astype(str))
            info["own_labels"] = {r: {c: int(v) for c, v in row.items() if v} for r, row in ct.iterrows()}
        if tf.cross_validate:
            info["leave_donor_out"] = TR.leave_donor_out(H[ref], lab[ref], cells["donor"].to_numpy()[ref], tf.k)
        return table, info

    def _trajectory(self, tr, space, cells, member, seed, batch=()):
        """Re-embed the scope's cells (their own variable genes, PCA, the same integration), take
        diffusion components, cluster them (k-means), and fit Slingshot from the cluster richest in
        the start state (or diffusion pseudotime from the start state's most extreme cell)."""
        from ..integrate.niches import kmeans
        scope = member[tr.scope]
        idx = np.flatnonzero(scope)
        if len(idx) < 3 * tr.clusters:
            raise ValueError(f"trajectory {tr.name!r}: only {len(idx)} cells in scope {tr.scope!r}")
        sc = cells.iloc[idx]
        if tr.features:
            missing = [g for g in tr.features if g not in space.names]
            if missing:
                raise ValueError(f"trajectory {tr.name!r}: features not in the analysis: {missing}")
            hv = np.array(sorted(space.names.index(g) for g in tr.features))
        else:
            hv = space.variable(idx, sc["dataset"].astype(str), tr.hvg)
        P, _, _ = M.pca(space.matrix(hv, idx), min(tr.pcs, len(hv) - 1))
        H = M.harmony(P, sc[list(batch)].astype(str), seed=seed) if batch else P
        dc, lam = M.diffusion_map(H, 15, max(tr.dcs, 3) + 2)
        Y = dc[:, : tr.dcs]
        _, lab, _ = kmeans(Y, tr.clusters, seed=seed)
        lab = lab.astype(int)
        share = {}
        for s in [tr.start, *tr.ends]:
            m = member[s][idx]
            if not m.any():
                raise ValueError(f"trajectory {tr.name!r}: no cell in scope is in state {s!r}")
            share[s] = np.array([m[lab == c].mean() if (lab == c).any() else 0.0 for c in range(tr.clusters)])
        start = int(np.argmax(share[tr.start]))
        ends = []
        for e in tr.ends:
            order = [int(c) for c in np.argsort(-share[e]) if c != start and c not in ends]
            ends.append(order[0])
        out = pd.DataFrame({"dataset": sc["dataset"].to_numpy(), "row": sc["row"].to_numpy(),
                            "donor": sc["donor"].to_numpy(), "cluster": lab})
        if tr.method == "dpt":
            st = member[tr.start][idx]
            cand = np.flatnonzero(st)
            # the start-state cell furthest on the start's side: the marker rule also picks some cells
            # at the far end (noise), and the furthest cell in any direction can be one of those
            other = Y[~st].mean(0) if (~st).any() else np.median(Y, 0)
            towards = Y[cand].mean(0) - other
            root = int(cand[np.argmax((Y[cand] - other) @ towards)])
            t = M.dpt(dc, lam, root)
            out["pseudotime"] = t
            out["lineage"] = 1
            info = {"method": "dpt", "root": int(root), "lineages": 1, "start": tr.start, "ends": list(tr.ends),
                    "cells": int(len(idx)), "eigenvalues": lam.tolist()}
            return out, info
        traj, inside = M.declared_trajectory(Y, lab, start, ends)
        pt, weights = np.full((len(idx), traj.n_lineages), np.nan), np.zeros((len(idx), traj.n_lineages))
        pt[inside], weights[inside] = traj.pseudotime, traj.weights
        main = np.zeros(len(idx), int)                          # 0: on no lineage
        main[inside] = traj.main_lineage()
        end_of = {int(lin[-1]): j + 1 for j, lin in enumerate(traj.lineages)}
        keep = sorted({end_of[c] - 1 for c in ends if c in end_of}) or list(range(traj.n_lineages))
        scale = np.nanmax(np.where(np.isfinite(pt[:, keep]), pt[:, keep], np.nan))
        avg = M.declared_pseudotime(pt, weights, keep)
        out["pseudotime"] = avg / scale if scale and np.isfinite(scale) else avg
        out["lineage"] = main
        for j in range(traj.n_lineages):
            out[f"pseudotime_{j + 1}"] = pt[:, j] / scale if scale else pt[:, j]
            out[f"weight_{j + 1}"] = weights[:, j]
        info = {"method": "slingshot", "lineages": traj.n_lineages, "start": tr.start, "ends": list(tr.ends),
                "start_cluster": start, "end_clusters": {e: c for e, c in zip(tr.ends, ends, strict=True)},
                "lineage_of_end": {e: end_of.get(c) for e, c in zip(tr.ends, ends, strict=True)},
                "declared_lineages": [j + 1 for j in keep],
                "side_branches": sorted({int(c) for c in lab[~inside]}),
                "cells_without_pseudotime": int((~np.isfinite(avg)).sum()),
                "tree": traj.to_dict(), "cells": int(len(idx)), "scale": float(scale) if scale else None,
                "eigenvalues": lam.tolist(), "state_share": {s: v.tolist() for s, v in share.items()}}
        return out, info
