"""RNA–protein cluster correspondence (E4.9, plan §2D-2): which imaging (protein) cluster is which
RNA cluster, from up to three independent links.

    from metaatlas.unsupervised.correspondence import correspond
    table, summary = correspond(catalog, protein_run_folder, rna_run_folder)

**The links**, each a score per (protein cluster, RNA cluster) pair:
1. **Markers.** Each imaging marker with an HGNC target that the RNA run also measures: the
   protein cluster's mean of the marker (the imaging space's scaled value) and the RNA cluster's
   mean log CP10k of the gene. Each is z-scored across its run's clusters; the score is the
   Pearson correlation of the two clusters' profiles over the shared targets (−1 to 1).
2. **Labels.** Each cluster's composition of cell labels (through `mapping`, a {label: node}
   table, e.g. the integration's hierarchy at one depth; by default the labels as they are).
   The score is the cosine similarity of the two compositions (0 to 1). Only where both runs'
   cells carry labels.
3. **Same cells.** Post-Xenium IF (E1.12's format): an imaging object table with a column
   `xenium cell`, the Xenium cell id it was measured in, on a dataset of the same region as the
   Xenium dataset. For the linked cells, the score is the share of the protein cluster's cells
   in the RNA cluster, corrected for chance: (P(r | p) − P(r)) / (1 − P(r)), where P(r) is the
   RNA cluster's share of all linked cells (0 when the links are random, 1 when every cell is in
   r; floored at 0). A protein type split into several clusters still scores each of them
   fully. This is the strongest link: the same cells, not similar ones.

**The match.** Each protein cluster's match is the RNA cluster with the best mean of its
available link scores (markers rescaled to 0–1). Its **confidence** is that mean's margin over
the second best. A cluster whose links name different RNA clusters is flagged: `disagree`
lists them.

**What is written** (`<store>/analyses/correspondence/<protein run>--<rna run>/`): `pairs.csv`
(every pair and link score), `matches.csv` (per protein cluster: the match, the confidence, each
link's own best, the flag) and `summary.json` (the runs, the targets used, the linked cells).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

LINK_COLUMN = "xenium cell"
LINKS = ("markers", "labels", "cells")


def _z(M: pd.DataFrame) -> pd.DataFrame:
    sd = M.std(axis=0, ddof=0).replace(0, np.nan)
    return (M - M.mean(axis=0)) / sd


def marker_link(protein: pd.DataFrame, rna: pd.DataFrame) -> pd.DataFrame:
    """Protein clusters × targets and RNA clusters × genes (cluster means): the Pearson
    correlation of the z-scored profiles over the shared targets."""
    shared = [g for g in protein.columns if g in rna.columns]
    if len(shared) < 2:
        raise ValueError(f"markers: {len(shared)} shared target(s); at least 2 are needed")
    zp, zr = _z(protein[shared]).fillna(0.0), _z(rna[shared]).fillna(0.0)
    out = pd.DataFrame(index=protein.index, columns=rna.index, dtype=float)
    for p, a in zp.iterrows():
        for r, b in zr.iterrows():
            out.at[p, r] = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else 0.0
    return out


def composition(clusters, labels) -> pd.DataFrame:
    """Clusters × labels: each cluster's share of each label (unlabelled cells left out)."""
    s = pd.DataFrame({"c": np.asarray(clusters), "l": np.asarray(labels, dtype=object)})
    s = s[s["l"].notna() & (s["l"].astype(str) != "")]
    return pd.crosstab(s["c"], s["l"].astype(str), normalize="index")


def label_link(protein: pd.DataFrame, rna: pd.DataFrame) -> pd.DataFrame:
    """Cosine similarity of the clusters' label compositions."""
    labels = sorted(set(protein.columns) | set(rna.columns))
    P = protein.reindex(columns=labels, fill_value=0.0).to_numpy(float)
    R = rna.reindex(columns=labels, fill_value=0.0).to_numpy(float)
    nP, nR = np.linalg.norm(P, axis=1, keepdims=True), np.linalg.norm(R, axis=1, keepdims=True)
    S = (P / np.where(nP > 0, nP, 1)) @ (R / np.where(nR > 0, nR, 1)).T
    return pd.DataFrame(S, index=protein.index, columns=rna.index)


def cell_link(protein_clusters, rna_clusters) -> tuple[pd.DataFrame, pd.DataFrame]:
    """For linked cells: per pair, the share of the protein cluster's cells in the RNA cluster,
    corrected for chance, (P(r | p) − P(r)) / (1 − P(r)), floored at 0; and the counts."""
    ct = pd.crosstab(np.asarray(protein_clusters), np.asarray(rna_clusters))
    rows = ct.div(ct.sum(axis=1), axis=0)
    prior = ct.sum(axis=0) / ct.to_numpy().sum()
    score = (rows - prior) / (1 - prior).where(prior < 1, np.nan)
    return score.clip(lower=0).fillna(0.0), ct


def combine(links: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Every pair with each link's score and their mean (markers rescaled to 0–1), and per
    protein cluster the match, its confidence, each link's best and whether they disagree."""
    links = {k: v for k, v in links.items() if v is not None}
    if not links:
        raise ValueError("no link")
    p_idx = sorted(set().union(*[set(v.index) for v in links.values()]))
    r_idx = sorted(set().union(*[set(v.columns) for v in links.values()]))
    pairs = pd.MultiIndex.from_product([p_idx, r_idx], names=["protein_cluster", "rna_cluster"]).to_frame(index=False)
    scaled = []
    for k, v in links.items():
        rows = v.index
        v = v.reindex(index=p_idx, columns=r_idx)
        if k == "cells":                 # no linked cell in an RNA cluster: 0, not unknown
            v.loc[v.index.isin(rows)] = v.loc[v.index.isin(rows)].fillna(0.0)
        pairs[k] = v.to_numpy(float).ravel()
        scaled.append((v + 1) / 2 if k == "markers" else v)
    pairs["score"] = np.nanmean(np.stack([s.to_numpy(float).ravel() for s in scaled]), axis=0)
    rows = []
    for p, g in pairs.groupby("protein_cluster"):
        g = g.sort_values("score", ascending=False)
        best = {k: (int(g.loc[g[k].idxmax(), "rna_cluster"]) if g[k].notna().any() else None) for k in links}
        named = {v for v in best.values() if v is not None}
        second = float(g["score"].iloc[1]) if len(g) > 1 else 0.0
        rows.append({"protein_cluster": int(p), "match": int(g["rna_cluster"].iloc[0]),
                     "score": float(g["score"].iloc[0]), "confidence": float(g["score"].iloc[0]) - second,
                     **{f"best_{k}": best[k] for k in links},
                     "disagree": len(named) > 1})
    return pairs, pd.DataFrame(rows)


def _run(folder):
    import yaml

    from .spec import AnalysisSpec
    folder = Path(folder)
    spec = AnalysisSpec.model_validate(yaml.safe_load((folder / "analysis.yaml").read_text(encoding="utf-8")))
    cells = pd.read_parquet(folder / "cells.parquet")
    run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    return spec, cells, run


def _means(space, sc, cells, features, rename=None) -> pd.DataFrame:
    """Cluster means of the run's feature values (its own space), for these features."""
    keep = [f for f in features if f in space._index]
    if not keep:
        return pd.DataFrame(index=sorted(cells["cluster"].unique()))
    pos = pd.MultiIndex.from_frame(sc[["dataset", "row"]]).get_indexer(
        pd.MultiIndex.from_frame(cells[["dataset", "row"]]))
    if (pos < 0).any():
        raise ValueError("the run's cells are not in its space (was the data re-ingested?)")
    X = np.column_stack([space.feature(f)[pos] for f in keep])
    names = [(rename or {}).get(f, f) for f in keep]
    return pd.DataFrame(X, columns=names).T.groupby(level=0).mean().T.groupby(cells["cluster"].to_numpy()).mean()


def _targets(catalog, datasets, markers) -> dict:
    """{marker: the approved symbol of its HGNC target} from the object store's data
    dictionaries (the marker's own name where the bundled HGNC terms lack the ID)."""
    from ..objects import ObjectStore
    from ..ontology import Ontologies
    ost = ObjectStore.of(catalog)
    terms = Ontologies().terms("HGNC") or {}
    symbol = {t.id: t.label for t in terms.values()}
    out = {}
    for d in datasets:
        dic = ost.read(d, dictionary=True)
        for m, t in zip(dic["marker"], dic["target_hgnc"], strict=True):
            if m in markers and isinstance(t, str) and t:
                out.setdefault(m, symbol.get(t, m))
    return out


def _linked_cells(catalog, release, p_cells, r_cells, link_column=LINK_COLUMN):
    """(protein cluster, RNA cluster) of the objects that name a Xenium cell of the same region
    in the RNA run."""
    from ..objects import ObjectStore
    ost = ObjectStore.of(catalog)
    view = catalog.datasets(release=release).set_index("id")
    region, modality = view["region"].to_dict(), view["modality"].to_dict()
    r_by = {}
    for d in r_cells["dataset"].unique():
        if modality.get(d) != "xenium":
            continue
        o = ost.read(d)
        idc = next((c for c in o.columns if c == "cells: cell_id" or c.endswith(": cell_id")), None)
        if idc is None:
            continue
        sub = r_cells[r_cells["dataset"] == d]
        r_by.setdefault(region.get(d), {}).update(
            {(str(o[idc].iat[r])): int(c) for r, c in zip(sub["row"], sub["cluster"], strict=True)})
    pc, rc, used = [], [], {}
    for d in p_cells["dataset"].unique():
        o = ost.read(d)
        col = next((c for c in o.columns if c == link_column or c.endswith(f": {link_column}")), None)
        if col is None or region.get(d) not in r_by:
            continue
        look = r_by[region.get(d)]
        sub = p_cells[p_cells["dataset"] == d]
        ids = o[col].astype(str).to_numpy()[sub["row"].to_numpy()]
        hit = [look.get(i) for i in ids]
        ok = np.array([h is not None for h in hit])
        pc.extend(sub["cluster"].to_numpy()[ok].tolist())
        rc.extend([h for h in hit if h is not None])
        used[d] = {"objects": int(len(sub)), "linked": int(ok.sum())}
    return np.array(pc, int), np.array(rc, int), used


def correspond(catalog, protein_folder, rna_folder, mapping=None, link_column=LINK_COLUMN,
               write=True) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """The correspondence of a protein run's clusters with an RNA run's (see the module)."""
    from .run import Analyses
    p_spec, p_cells, p_run = _run(protein_folder)
    r_spec, r_cells, r_run = _run(rna_folder)
    if p_run.get("space") != "imaging":
        raise ValueError(f"{protein_folder}: not an imaging run (space {p_run.get('space')!r})")
    if r_run.get("space") not in ("rna", "xenium"):
        raise ValueError(f"{rna_folder}: not an RNA run (space {r_run.get('space')!r})")
    links, info = {}, {}
    # 1. markers, by HGNC target
    a = Analyses(catalog)
    p_ds = a.datasets(p_spec)
    p_space, p_sc = a.space(p_spec, p_ds)
    tg = _targets(catalog, p_ds.loc[p_ds["selected"], "id"], set(p_space.names))
    pm = _means(p_space, p_sc, p_cells, list(tg), tg)
    r_space, r_sc = a.space(r_spec, a.datasets(r_spec))
    rm = _means(r_space, r_sc, r_cells, sorted(set(tg.values())))
    shared = [g for g in pm.columns if g in rm.columns]
    info["targets"] = shared
    links["markers"] = marker_link(pm, rm) if len(shared) >= 2 else None
    # 2. labels
    mp = dict(mapping or {})

    def lab(cells):
        v = cells["label"].astype(object)
        return v.map(lambda x: mp.get(x, x) if x is not None and x == x else None)
    pl, rl = lab(p_cells), lab(r_cells)
    if pl.notna().any() and rl.notna().any():
        links["labels"] = label_link(composition(p_cells["cluster"], pl), composition(r_cells["cluster"], rl))
    info["labelled"] = {"protein": float(pl.notna().mean()), "rna": float(rl.notna().mean())}
    # 3. the same cells
    pc, rc, used = _linked_cells(catalog, r_spec.release, p_cells, r_cells, link_column)
    info["linked"] = used
    info["linked_cells"] = int(len(pc))
    if len(pc):
        links["cells"], ct = cell_link(pc, rc)
        info["linked_counts"] = {str(p): {str(r): int(v) for r, v in row.items() if v} for p, row in ct.iterrows()}
    pairs, matches = combine(links)
    info.update({"protein_run": p_run["run_id"], "protein_analysis": p_run["ref"], "rna_run": r_run["run_id"],
                 "rna_analysis": r_run["ref"], "links": [k for k in LINKS if links.get(k) is not None],
                 "disagree": int(matches["disagree"].sum())})
    if write and catalog.store_dir:
        out = Path(catalog.store_dir) / "analyses" / "correspondence" / f"{p_run['run_id']}--{r_run['run_id']}"
        out.mkdir(parents=True, exist_ok=True)
        pairs.to_csv(out / "pairs.csv", index=False)
        matches.to_csv(out / "matches.csv", index=False)
        (out / "summary.json").write_text(json.dumps(info, indent=1, default=float) + "\n", encoding="utf-8")
        info["folder"] = str(out)
    return pairs, matches, info
