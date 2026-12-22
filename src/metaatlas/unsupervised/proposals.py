"""New hierarchy nodes from clusters (E4.16; plan §2F).

An atlas-level cluster can be proposed as a new node under an existing one. `evidence` builds
its evidence pack from an analysis run:

- **stability**: the resolution's agreement across seeds and with donors left out;
- **not batch- or donor-driven**: the largest share of its cells from one donor, dataset or batch
  key level (the quality report's rule, §2C), and how many donors it is found in;
- **markers**: the genes most raised against its siblings (the parent's other cells), each
  tested at donor level (per donor, the mean log CP10k in the cluster against the siblings; a
  paired t-test over the donors with both; Benjamini–Hochberg q);
- **distinct from its siblings**: its silhouette against them in the integrated embedding;
- **where it is found**: donors, datasets, technologies, and its share of the parent's cells per
  donor.

`candidates` screens every cluster of a run: a cluster is **eligible** when it is stable, not
dominated by one level of any key, found in enough donors, distinct (silhouette and at least one
donor-level marker) and a part of its parent rather than the parent itself (under half of the
parent's cells).

`propose` registers a proposal (curation.ProposalRegistry, kind `node`) with its evidence and its
cluster labels as an annotation source (E4.5). `accept` records the review (a reviewer who is
not the author) and makes a **new hierarchy version** with the node and the mapping of the
cluster's label to it; the node takes the Cell Ontology term given, or the one whose label
matches its name, or is marked an atlas term.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

KIND = "node"
DEFAULTS = {"stability": 0.8, "dominated": 0.5, "donors": 3, "min_cells": 5, "silhouette": 0.1,
            "marker_log2": 1.0, "marker_q": 0.05, "markers": 10, "part": 0.5}


def _run(folder):
    f = Path(folder)
    r = json.loads((f / "run.json").read_text(encoding="utf-8"))
    q = json.loads((f / "quality.json").read_text(encoding="utf-8"))
    return f, r, q


def _parent_of(cells, h, maps) -> np.ndarray:
    """Each cell's atlas node from its own label (None where unmapped)."""
    table = {(str(s), str(lab)): to for s, lab, to in zip(maps["source"], maps["label"], maps["to"], strict=True)
             if to is not None}
    return np.array([table.get((str(s), str(lab))) for s, lab in zip(cells["label_source"], cells["label"],
                                                                      strict=True)], dtype=object)


def _expression(catalog, cells, genes):
    """log1p CP10k of `genes` for `cells` (dataset, row), from the expression store; None if a
    dataset has no counts (imaging runs)."""
    import scipy.sparse as sp

    from ..expression import GENE_TYPE, ExpressionStore
    es = ExpressionStore.of(catalog)
    out = np.full((len(cells), len(genes)), np.nan)
    pos = {g: j for j, g in enumerate(genes)}
    for ds, idx in cells.groupby("dataset").indices.items():
        if not es.has(ds):
            return None
        f = es.features(ds)
        gcols = [j for j, t in enumerate(f["type"]) if t == GENE_TYPE]
        names = [f["name"].iloc[j] for j in gcols]
        m = sp.csr_matrix(es.matrix(ds))[:, gcols]
        rows = cells["row"].to_numpy()[idx]
        lib = np.asarray(m.sum(1)).ravel()[rows]
        have = [(pos[g], k) for k, g in enumerate(names) if g in pos]
        sub = m[rows][:, [k for _, k in have]].toarray()
        with np.errstate(divide="ignore", invalid="ignore"):
            out[np.ix_(idx, [j for j, _ in have])] = np.log1p(sub / np.maximum(lib, 1)[:, None] * 1e4)
    return out


def _markers(catalog, cells, inside, sib, genes, lim) -> pd.DataFrame:
    from scipy import stats

    from ..stats.multiple import bh
    a, b = cells[inside].reset_index(drop=True), cells[sib].reset_index(drop=True)
    rng = np.random.default_rng(0)
    if len(b) > 20000:
        b = b.iloc[np.sort(rng.choice(len(b), 20000, replace=False))].reset_index(drop=True)
    ea, eb = _expression(catalog, a, genes), _expression(catalog, b, genes)
    if ea is None or eb is None:
        return pd.DataFrame(columns=["gene", "log2_fold", "donors", "t", "p", "q"])
    lf = (np.nanmean(np.expm1(ea), 0) + 1e-9) / (np.nanmean(np.expm1(eb), 0) + 1e-9)
    top = np.argsort(-np.log2(lf))[: lim["markers"]]
    da, db = a["donor"].to_numpy(), b["donor"].to_numpy()
    donors = sorted(d for d in set(da) & set(db) if (da == d).sum() >= lim["min_cells"])
    rows = []
    for j in top:
        x = np.array([np.nanmean(ea[da == d, j]) for d in donors])
        y = np.array([np.nanmean(eb[db == d, j]) for d in donors])
        if len(donors) >= 3 and np.std(x - y) > 0:
            t, p = stats.ttest_rel(x, y)
        else:
            t, p = np.nan, np.nan
        rows.append({"gene": genes[j], "log2_fold": float(np.log2(lf[j])), "donors": len(donors),
                     "t": float(t), "p": float(p)})
    out = pd.DataFrame(rows)
    ok = out["p"].notna()
    out["q"] = np.nan
    if ok.any():
        out.loc[ok, "q"] = bh(out.loc[ok, "p"].to_numpy())
    return out


def evidence(catalog, run_folder, cluster, hierarchy, resolution=None, parent=None, limits=None) -> dict:
    """The evidence pack for proposing `cluster` (at `resolution`, default the run's chosen one)
    as a node under `parent` (default: the node most of its cells' labels map to), through
    `hierarchy` (a registered `name@version`)."""
    from ..integrate.hierarchy import HierarchyRegistry
    from .methods import silhouette
    lim = {**DEFAULTS, **(limits or {})}
    f, r, q = _run(run_folder)
    res = float(q["chosen"] if resolution is None else resolution)
    cells = pd.read_parquet(f / "cells.parquet")
    col = f"cluster@{res:g}"
    lab = cells[col].to_numpy()
    inside = lab == cluster
    if not inside.any():
        raise ValueError(f"run {r['run_id']} has no cluster {cluster} at resolution {res:g}")
    rec = HierarchyRegistry.of(catalog).get(hierarchy)
    h, maps = rec.hierarchy(), rec.mapping_table()
    node = _parent_of(cells, h, maps)
    comp = pd.Series(node[inside]).fillna("(unmapped)").value_counts(normalize=True)
    if parent is None:
        mapped = comp.drop("(unmapped)", errors="ignore")
        if mapped.empty:
            raise ValueError("no cell of the cluster has a label that maps to the hierarchy: name the parent")
        parent = mapped.index[0]
    from ..integrate.hierarchy import descendants
    under = descendants(h, parent)
    in_parent = np.array([n in under for n in node])
    sib = in_parent & ~inside
    # donors, batches
    spec = (f / "analysis.yaml")
    import yaml
    sp_ = yaml.safe_load(spec.read_text(encoding="utf-8")) if spec.exists() else {}
    keys = [k for k in ["donor", "dataset", *((sp_.get("integrate") or {}).get("batch") or []),
                        *((sp_.get("quality") or {}).get("keys") or [])] if k in cells.columns]
    keys = list(dict.fromkeys(keys))
    dom = []
    for k in keys:
        if cells[k].nunique() < 2:
            continue
        vc = cells.loc[inside, k].astype(str).value_counts(normalize=True)
        dom.append({"key": k, "level": vc.index[0], "share": float(vc.iloc[0]),
                    "flagged": bool(vc.iloc[0] > lim["dominated"])})
    per_donor = cells[inside].groupby("donor").size()
    donors_with = int((per_donor >= lim["min_cells"]).sum())
    parent_n = cells[in_parent | inside].groupby("donor").size()
    share = (per_donor.reindex(parent_n.index, fill_value=0) / parent_n).astype(float)
    mods = catalog.datasets().set_index("id")["modality"].to_dict()
    techs = sorted({mods.get(d, "?") for d in cells.loc[inside, "dataset"]})
    # stability
    rr = [x for x in q["resolutions"] if float(x["resolution"]) == res]
    stab = {"ari_seeds": rr[0].get("ari_seeds") if rr else None,
            "ari_leave_donors_out": rr[0].get("ari_leave_donors_out") if rr else None}
    # separation from the siblings
    emb = np.load(f / "embedding.npz", allow_pickle=True) if (f / "embedding.npz").exists() else None
    sil = np.nan
    if emb is not None and sib.sum() >= 3 and "integrated" in emb:
        H = emb["integrated"]
        sel = inside | sib
        sil = float(silhouette(H[sel], inside[sel].astype(int)))
    genes = [str(g) for g in emb["genes"]] if emb is not None and "genes" in emb else []
    mk = _markers(catalog, cells, inside, sib, genes, lim) if genes and sib.sum() >= 3 else \
        pd.DataFrame(columns=["gene", "log2_fold", "donors", "t", "p", "q"])
    strong = mk[(mk["log2_fold"] >= lim["marker_log2"]) & (mk["q"] < lim["marker_q"])] if len(mk) else mk
    part = float(inside.sum() / max((in_parent | inside).sum(), 1))
    checks = {
        "stable": bool(stab["ari_seeds"] is not None and stab["ari_seeds"] >= lim["stability"]
                       and stab["ari_leave_donors_out"] is not None and stab["ari_leave_donors_out"] >= lim["stability"]),
        "not_dominated": not any(d["flagged"] for d in dom),
        "donors": donors_with >= lim["donors"],
        "distinct": bool(np.isfinite(sil) and sil >= lim["silhouette"] and len(strong) > 0),
        "part_of_parent": part < lim["part"],
    }
    return {"run": r.get("ref"), "run_id": r["run_id"], "resolution": res, "cluster": int(cluster),
            "hierarchy": rec.ref, "parent": parent, "cells": int(inside.sum()),
            "labels": {str(k): float(v) for k, v in comp.items()}, "stability": stab, "dominance": dom,
            "donors": donors_with, "datasets": int(cells.loc[inside, "dataset"].nunique()), "technologies": techs,
            "share_of_parent": {"overall": part, "median_per_donor": float(share.median()) if len(share) else np.nan,
                                "donors_with_any": int((share > 0).sum()), "donors_in_parent": int(len(share))},
            "silhouette_vs_siblings": sil, "markers": mk.to_dict("records"),
            "checks": checks, "eligible": all(checks.values()), "limits": lim}


def candidates(catalog, run_folder, hierarchy, resolution=None, limits=None) -> pd.DataFrame:
    """Every cluster of a run with its checks and whether it is eligible to be proposed."""
    f, _, q = _run(run_folder)
    res = float(q["chosen"] if resolution is None else resolution)
    cl = sorted(set(pd.read_parquet(f / "cells.parquet", columns=[f"cluster@{res:g}"])[f"cluster@{res:g}"].tolist()))
    rows = []
    for c in cl:
        try:
            e = evidence(catalog, f, c, hierarchy, res, limits=limits)
        except ValueError as err:
            rows.append({"cluster": c, "eligible": False, "note": str(err)})
            continue
        rows.append({"cluster": c, "parent": e["parent"], "cells": e["cells"], "donors": e["donors"],
                     "silhouette": e["silhouette_vs_siblings"],
                     "top_marker": e["markers"][0]["gene"] if e["markers"] else None,
                     "max_share": max((d["share"] for d in e["dominance"]), default=np.nan),
                     **e["checks"], "eligible": e["eligible"], "note": ""})
    return pd.DataFrame(rows)


def suggest_cl(name, ontologies=None) -> str | None:
    """A Cell Ontology term whose label matches the name (case and plural aside), or None."""
    from ..ontology import Ontologies
    onto = ontologies or Ontologies()
    terms = onto.terms("CL") or {}
    want = {name.strip().lower(), name.strip().lower().rstrip("s"), name.strip().lower() + " cell"}
    for tid, t in terms.items():
        if not getattr(t, "obsolete", False) and t.label and t.label.lower() in want:
            return tid
    return None


def propose(catalog, run_folder, cluster, name, author, hierarchy, parent=None, cl=None, resolution=None,
            description="", limits=None):
    """Register a node proposal with its evidence (and the cluster's labels as an annotation
    source). Returns the proposal."""
    from ..curation import ProposalRegistry
    from ..integrate.hierarchy import ATLAS_TERM, HierarchyRegistry
    from .annotations import from_run
    ev = evidence(catalog, run_folder, cluster, hierarchy, resolution, parent, limits)
    rec = HierarchyRegistry.of(catalog).get(hierarchy)
    if name in {n["name"] for n in rec.nodes}:
        raise ValueError(f"{rec.ref} already has a node {name!r}")
    source = from_run(catalog, run_folder, ev["resolution"])
    term = cl or suggest_cl(name) or ATLAS_TERM
    content = {"name": name, "parent": ev["parent"], "cl": term, "description": description,
               "hierarchy": rec.ref, "source": source, "label": str(int(cluster))}
    return ProposalRegistry.of(catalog).propose(KIND, content, ev, author)


def accept(catalog, proposal_id, reviewer, note=""):
    """Accept a node proposal: the review (the reviewer must not be its author), then a new
    hierarchy version with the node and its cluster's mapping. Returns (proposal, new record)."""
    from ..curation import ProposalRegistry
    from ..integrate.hierarchy import HierarchyRegistry
    reg = ProposalRegistry.of(catalog)
    p = reg.decide(proposal_id, "accepted", reviewer, note, kind=KIND)
    c = p.content
    new = HierarchyRegistry.of(catalog).add_node(
        c["hierarchy"], {"name": c["name"], "cl": c["cl"], "parent": c["parent"], "description": c["description"]},
        [{"source": c["source"], "label": c["label"], "to": c["name"], "reason": f"node proposal {p.id}"}],
        change={"proposal": p.id, "author": p.author, "reviewer": reviewer})
    p = reg.set_outcome(p, {"hierarchy": new.ref})
    return p, new


def reject(catalog, proposal_id, reviewer, note=""):
    from ..curation import ProposalRegistry
    return ProposalRegistry.of(catalog).decide(proposal_id, "rejected", reviewer, note, kind=KIND)
