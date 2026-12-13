"""The synthetic atlas, tier S3: the same donors as snRNA-seq count matrices (VV_PLAN §2, M6.4).

`add(folder)` takes a folder written by `atlas.generate` and gives each of its `snrnaseq`
datasets an AnnData file (`manifest/data/<dataset>.h5ad`, listed in `files.csv` with format
`anndata`). The nuclei are drawn from the donor's true proportions (`truth/donors.csv`), with
the known biases of the modality:

- **dissociation**: each type is recovered with a relative efficiency (`EFFICIENCY`; podocytes
  are fragile, macrophages survive well), so a donor's expected proportion of type t is
  p_t w_t / Σ p w;
- **subtypes**: PT nuclei are labelled `PT-S1` or `PT-S3`, endothelial nuclei `EC-GC` or `EC-PTC`
  (several labels for one atlas type);
- **coarse labels**: a share of immune nuclei (`IMMUNE_COARSE`) is labelled only `Immune` (the
  annotation cannot tell macrophages from T cells), which maps to the parent node;
- **artefacts**: `Doublet` (mapped to nothing, with a reason) and `Unknown` (no mapping at all).

`truth/omics.csv` gives, per donor and hierarchy node, the expected proportion in snRNA-seq and
in imaging (the true proportion), over the nuclei that map to the hierarchy. `HIERARCHY` and
`MAPPINGS` are the atlas hierarchy and label mappings a curator would write for this atlas.

Objects come from their own random stream, so tiers S1 and S2 are unchanged. HDF5 files are not
byte-identical across operating systems; the truth files are.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd

from .atlas import CELL_TYPES

EFFICIENCY = {"PT": 1.0, "Podocyte": 0.45, "Endothelial": 0.8, "Macrophage": 1.3, "T cell": 0.9, "Fibroblast": 1.1}
SUBTYPES = {"PT": (("PT-S1", 0.6), ("PT-S3", 0.4)), "Endothelial": (("EC-GC", 0.3), ("EC-PTC", 0.7)),
            "Podocyte": (("POD", 1.0),), "Macrophage": (("MAC", 1.0),), "T cell": (("T", 1.0),),
            "Fibroblast": (("FIB", 1.0),)}
IMMUNE_COARSE = 0.25           # share of macrophage and T cell nuclei labelled only "Immune"
DOUBLETS, UNKNOWN = 0.03, 0.01
NUCLEI = (1500, 3000)
GENES = {"LRP2": "PT", "NPHS1": "Podocyte", "PECAM1": "Endothelial", "CD68": "Macrophage", "CD3E": "T cell",
         "COL1A1": "Fibroblast", "PTPRC": ("Macrophage", "T cell"), "ACTB": None, "GAPDH": None, "MALAT1": None}
SOURCE = "anndata:cell_type"
EMBED_TYPES = list(CELL_TYPES) + ["(doublet)", "(unknown)"]   # the planted embedding's clusters (E2.1)
IMAGING_SOURCE = "ibif-napari phenotype"

HIERARCHY = [
    {"name": "Cell", "cl": "CL:0000000"},
    {"name": "Epithelial", "cl": "CL:0000066", "parent": "Cell"},
    {"name": "PT", "cl": CELL_TYPES["PT"], "parent": "Epithelial"},
    {"name": "Podocyte", "cl": CELL_TYPES["Podocyte"], "parent": "Epithelial"},
    {"name": "Endothelial", "cl": CELL_TYPES["Endothelial"], "parent": "Cell"},
    {"name": "Immune", "cl": "CL:0000738", "parent": "Cell"},
    {"name": "Macrophage", "cl": CELL_TYPES["Macrophage"], "parent": "Immune"},
    {"name": "T cell", "cl": CELL_TYPES["T cell"], "parent": "Immune"},
    {"name": "Fibroblast", "cl": CELL_TYPES["Fibroblast"], "parent": "Cell"},
]
MAPPINGS = (
    [{"source": IMAGING_SOURCE, "label": t, "to": t} for t in CELL_TYPES]
    + [{"source": SOURCE, "label": lab, "to": t} for t, subs in SUBTYPES.items() for lab, _ in subs]
    + [{"source": SOURCE, "label": "Immune", "to": "Immune"},
       {"source": SOURCE, "label": "Doublet", "to": None, "reason": "technical artefact (two nuclei)"}]
)
TYPES = list(CELL_TYPES)
PARENT = {n["name"]: n.get("parent") for n in HIERARCHY}


def _path(node):
    out = [node]
    while PARENT[out[-1]] is not None:
        out.append(PARENT[out[-1]])
    return out[::-1]


def expected(p: dict[str, float]) -> dict[str, dict[str, float]]:
    """A donor's expected proportions per node at every depth, for snRNA-seq and imaging,
    from its true proportions (an independent calculation for VV-INT-03 and 04)."""
    w = np.array([p[t] * EFFICIENCY[t] for t in TYPES])
    q = dict(zip(TYPES, w / w.sum(), strict=True))
    # snRNA-seq at the leaves: a share of immune nuclei is resolved only to "Immune"
    leaf_sn = {t: q[t] * ((1 - IMMUNE_COARSE) if PARENT[t] == "Immune" else 1.0) for t in TYPES}
    leaf_sn["Immune"] = IMMUNE_COARSE * (q["Macrophage"] + q["T cell"])
    leaf_im = dict(p)
    out = {"snrnaseq": {}, "imaging": {}}
    for mod, leaf in (("snrnaseq", leaf_sn), ("imaging", leaf_im)):
        for node, v in leaf.items():
            path = _path(node)
            for depth in range(1, 4):
                at = path[min(depth, len(path) - 1)]
                out[mod][(depth, at)] = out[mod].get((depth, at), 0.0) + v
    return out


def add(folder, seed: int | None = None) -> dict:
    """Write tier S3 into an S1 folder. Returns a summary (also in truth/omics.json)."""
    import anndata
    import scipy.sparse as sp
    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    info = pd.read_json(truth / "atlas.json", typ="series")
    seed = int(info["spec"]["seed"]) if seed is None else seed
    rng = np.random.default_rng([seed, 3])
    donors = pd.read_csv(truth / "donors.csv").set_index("donor")
    ds = pd.read_csv(truth / "datasets.csv")
    sn = ds[ds["modality"] == "snrnaseq"].sort_values("dataset")
    genes = list(GENES)
    files, rows, n_nuclei = [], [], 0
    for _, d in sn.iterrows():
        p = {t: float(donors.loc[d["donor"], t]) for t in TYPES}
        w = np.array([p[t] * EFFICIENCY[t] for t in TYPES])
        n = int(rng.integers(NUCLEI[0], NUCLEI[1] + 1))
        n_art = rng.multinomial(n, [DOUBLETS, UNKNOWN, 1 - DOUBLETS - UNKNOWN])
        counts = rng.multinomial(n_art[2], w / w.sum())
        labels, true_type = [], []
        for t, c in zip(TYPES, counts, strict=True):
            subs = SUBTYPES[t]
            names = rng.choice([s[0] for s in subs], size=c, p=[s[1] for s in subs])
            if PARENT[t] == "Immune":
                names = np.where(rng.random(c) < IMMUNE_COARSE, "Immune", names)
            labels += list(names)
            true_type += [t] * c
        labels += ["Doublet"] * n_art[0] + ["Unknown"] * n_art[1]
        true_type += ["(doublet)"] * n_art[0] + ["(unknown)"] * n_art[1]
        order = rng.permutation(n)
        labels = np.array(labels, dtype=object)[order]
        true_type = np.array(true_type, dtype=object)[order]
        # counts: a few marker genes per type plus housekeeping genes
        lib = rng.lognormal(np.log(2500), 0.4, n)
        rate = np.full((n, len(genes)), 0.2)
        for j, g in enumerate(genes):
            want = GENES[g]
            if want is None:
                rate[:, j] = 20.0
                continue
            want = (want,) if isinstance(want, str) else want
            rate[np.isin(true_type, want), j] = 8.0
        X = rng.poisson(rate * (lib / 2500)[:, None]).astype(np.float32)
        # embeddings and a doublet score (E2.1), from a separate random stream so the counts
        # and labels above are unchanged: a known centre per true type, Gaussian spread
        erng = np.random.default_rng([seed, 31, len(rows)])
        centre = {t: (6.0 * np.cos(2 * np.pi * i / len(EMBED_TYPES)), 6.0 * np.sin(2 * np.pi * i / len(EMBED_TYPES)))
                  for i, t in enumerate(EMBED_TYPES)}
        cxy = np.array([centre[t] for t in true_type], float)
        umap = (cxy + erng.normal(0, 0.8, (n, 2))).astype(np.float32)
        pca = np.column_stack([cxy * 2.0, np.zeros((n, 1))]) + erng.normal(0, 1.0, (n, 3))
        doublet_score = np.where(true_type == "(doublet)", erng.beta(8, 2, n), erng.beta(1.5, 12, n))
        obs = pd.DataFrame({"cell_type": pd.Categorical(labels), "total_counts": X.sum(1),
                            "n_genes_by_counts": (X > 0).sum(1).astype(np.int64),
                            "doublet_score": doublet_score.astype(np.float32)},
                           index=[f"{d['dataset']}-{i + 1}" for i in range(n)])
        adata = anndata.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=genes))
        adata.obsm["X_umap"] = umap
        adata.obsm["X_pca"] = pca.astype(np.float32)
        name = f"data/{d['dataset']}.h5ad"
        adata.write_h5ad(man / name)
        files.append((d["dataset"], name, "table", "anndata"))
        n_nuclei += n
        rows.append({"dataset": d["dataset"], "donor": d["donor"], "nuclei": n, "doublets": int(n_art[0]),
                     "unknown": int(n_art[1]), **{f"n:{lab}": int((labels == lab).sum()) for lab in sorted(set(labels))}})
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    exp_rows = []
    for donor, r in donors.iterrows():
        e = expected({t: float(r[t]) for t in TYPES})
        for (depth, node), v in sorted(e["snrnaseq"].items()):
            exp_rows.append((donor, r["cohort"], depth, node, v, e["imaging"].get((depth, node), 0.0)))
    pd.DataFrame(exp_rows, columns=["donor", "cohort", "depth", "node", "snrnaseq", "imaging"]).to_csv(
        truth / "omics.csv", index=False, lineterminator="\n", float_format="%.10g")
    pd.DataFrame(rows).fillna(0).to_csv(truth / "omics_datasets.csv", index=False, lineterminator="\n")
    summary = {"seed": seed, "datasets": len(files), "nuclei": n_nuclei, "efficiency": EFFICIENCY,
               "immune_coarse": IMMUNE_COARSE, "doublets": DOUBLETS, "unknown": UNKNOWN,
               "hierarchy": HIERARCHY, "mappings": MAPPINGS}
    import json
    (truth / "omics.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
                                      newline="\n")
    return summary
