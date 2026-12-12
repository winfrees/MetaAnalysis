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
| `cells.parquet` | every cell: dataset, row, donor, cohort, its label, batch keys, a cluster per resolution |
| `embedding.npz` | `pca`, `integrated` (cells × dims), the genes and the PCA loadings |
| `markers.csv` | per cluster at the chosen resolution: the markers |
| `quality.json` | per resolution: clusters, stability; iLISI / cLISI and silhouettes before and after integration; flagged clusters |
| `states.csv` | each state's cells (one bool column per state) |
| `trajectory_<name>.parquet` | per cell in scope: pseudotime (0–1), per-lineage pseudotime and weights, the main lineage |
| `trajectory_<name>.json` | the lineages, start and end clusters, curves, settings |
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


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def _versions():
    from importlib import metadata
    out = {"python": platform.python_version(), "numpy": np.__version__}
    for p in ("metaatlas", "harmonypy", "leidenalg", "igraph", "vtea-core", "scipy"):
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

    def datasets(self, spec: AnalysisSpec) -> pd.DataFrame:
        from ..experiments.select import select
        from ..experiments.spec import ExperimentSpec
        from ..expression import ExpressionStore
        ex = ExperimentSpec(name=spec.name, release=spec.release, source={"objects": "ingested"},
                            select=spec.select, design={"outcomes": [{"composition": {}}]})
        ds = select(self.catalog, ex).datasets.copy()
        es = ExpressionStore.of(self.catalog)
        for i, r in ds[ds["selected"]].iterrows():
            if not es.has(r["id"]):
                ds.loc[i, "selected"] = False
                ds.loc[i, "reasons"] = "no counts in the expression store (metaatlas objects ingest)"
        return ds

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
            o = ostore.read(d)
            lab = o["cell_type"].astype(object).where(o["cell_type"].notna(), None).to_numpy() \
                if "cell_type" in o.columns else np.full(len(o), None, dtype=object)
            t = pd.DataFrame({"dataset": d, "row": np.arange(m.shape[0]), "donor": r["donor"],
                              "cohort": r.get("group"), "label": lab[: m.shape[0]]})
            for key in sorted(set(spec.integrate.batch) | set(spec.quality.keys)):
                colname = BATCH_COLUMNS.get(key, key)
                t[key] = view.at[d, colname] if colname in view.columns else (d if colname == "id" else None)
            cells.append(t)
        X = sp.vstack(mats).tocsr()
        return X, shared, pd.concat(cells, ignore_index=True)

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
        X, genes, cells = self._cells(spec, ds)
        lap("read")
        L = M.log_cp10k(X)
        batch_all = cells["dataset"].astype(str)
        if spec.features.genes:
            hv = np.array(sorted(genes.index(g) for g in spec.features.genes))
        else:
            hv = M.hvg(L, batch_all, spec.features.hvg)
        P, loadings, ve = M.pca(M.scale(L[:, hv]), spec.reduce.pcs)
        lap("reduce")
        bkeys = cells[spec.integrate.batch].astype(str) if spec.integrate.batch else pd.DataFrame(index=cells.index)
        H = M.harmony(P, bkeys, seed=spec.seed) if spec.integrate.method == "harmony" else P.copy()
        lap("integrate")
        edges = M.graph_edges(M.knn(H, spec.cluster.k))
        clusters, quality_res = {}, []
        for res in spec.cluster.resolution:
            lab = M.leiden(edges, len(H), res, spec.seed)
            stab = M.stability(H, lab, cells["donor"].to_numpy(), res, spec.cluster.k, spec.cluster.stability.seeds,
                               spec.cluster.stability.leave_donors_out, spec.cluster.stability.repeats, spec.seed)
            clusters[res] = lab
            quality_res.append({"resolution": res, "clusters": int(lab.max() + 1), **stab})
            cells[f"cluster@{res:g}"] = lab
        if spec.cluster.choose is not None:
            if spec.cluster.choose not in clusters:
                raise ValueError(f"cluster.choose {spec.cluster.choose} is not one of the resolutions")
            chosen = spec.cluster.choose
        else:
            def score(q):
                return np.nanmean([x for x in (q["ari_seeds"], q["ari_leave_donors_out"]) if x is not None] or [0])
            best = max(score(q) for q in quality_res)
            chosen = min(q["resolution"] for q in quality_res if score(q) >= best - 0.02)
        lab = clusters[chosen]
        cells["cluster"] = lab
        lap("cluster")
        mk = M.markers(L, lab, genes)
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
        # states and trajectories
        states = self._states(spec)
        hv_idx = {g: j for j, g in enumerate(genes)}

        def expression(g):
            if g not in hv_idx:
                return np.full(len(cells), np.nan)
            return np.asarray(L[:, hv_idx[g]].todense()).ravel()
        member = {n: members(s, cells["label"].to_numpy(), expression, clusters, chosen, states)
                  for n, s in states.items()}
        trajs = {}
        for tr in spec.trajectories:
            trajs[tr.name] = self._trajectory(tr, L, cells, member, spec.seed,
                                              spec.integrate.batch if spec.integrate.method == "harmony" else [])
        lap("trajectories")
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
                  "datasets": [{"id": d, "objects": (ostore.meta(d) or {}).get("sha256")} for d in used["id"]],
                  "excluded": ds[~ds["selected"]][["id", "reasons"]].to_dict("records"),
                  "cells": int(len(cells)), "genes": len(genes), "hvg": int(len(hv)), "chosen_resolution": chosen,
                  "clusters": int(lab.max() + 1), "trajectories": tr_summary, "timings_s": timings,
                  "software": _versions(), "finished": _now()}
        (folder / "run.json").write_text(json.dumps(record, indent=1, default=float) + "\n", encoding="utf-8")
        return {**record, "folder": str(folder)}

    def _trajectory(self, tr, L, cells, member, seed, batch=()):
        """Re-embed the scope's cells (their own variable genes, PCA, the same integration), take
        diffusion components, cluster them (k-means), and fit Slingshot from the cluster richest in
        the start state (or diffusion pseudotime from the start state's most extreme cell)."""
        from ..integrate.niches import kmeans
        scope = member[tr.scope]
        idx = np.flatnonzero(scope)
        if len(idx) < 3 * tr.clusters:
            raise ValueError(f"trajectory {tr.name!r}: only {len(idx)} cells in scope {tr.scope!r}")
        Ls = L[idx]
        sc = cells.iloc[idx]
        hv = M.hvg(Ls, sc["dataset"].astype(str), tr.hvg)
        P, _, _ = M.pca(M.scale(Ls[:, hv]), min(tr.pcs, len(hv) - 1))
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
            centre = np.median(Y, 0)
            cand = np.flatnonzero(st)
            root = int(cand[np.argmax(((Y[cand] - centre) ** 2).sum(1))])
            t = M.dpt(dc, lam, root)
            out["pseudotime"] = t
            out["lineage"] = 1
            info = {"method": "dpt", "root": int(root), "lineages": 1, "start": tr.start, "ends": list(tr.ends),
                    "cells": int(len(idx)), "eigenvalues": lam.tolist()}
            return out, info
        traj = M.trajectory(Y, lab, start, ends)
        pt = traj.pseudotime
        end_of = {int(lin[-1]): j + 1 for j, lin in enumerate(traj.lineages)}
        keep = sorted({end_of[c] - 1 for c in ends if c in end_of}) or list(range(traj.n_lineages))
        scale = np.nanmax(np.where(np.isfinite(pt[:, keep]), pt[:, keep], np.nan))
        avg = M.declared_pseudotime(pt, traj.weights, keep)
        out["pseudotime"] = avg / scale if scale and np.isfinite(scale) else avg
        out["lineage"] = traj.main_lineage()
        for j in range(traj.n_lineages):
            out[f"pseudotime_{j + 1}"] = pt[:, j] / scale if scale else pt[:, j]
            out[f"weight_{j + 1}"] = traj.weights[:, j]
        info = {"method": "slingshot", "lineages": traj.n_lineages, "start": tr.start, "ends": list(tr.ends),
                "start_cluster": start, "end_clusters": {e: c for e, c in zip(tr.ends, ends, strict=True)},
                "lineage_of_end": {e: end_of.get(c) for e, c in zip(tr.ends, ends, strict=True)},
                "declared_lineages": [j + 1 for j in keep],
                "tree": traj.to_dict(), "cells": int(len(idx)), "scale": float(scale) if scale else None,
                "eigenvalues": lam.tolist(), "state_share": {s: v.tolist() for s, v in share.items()}}
        return out, info
