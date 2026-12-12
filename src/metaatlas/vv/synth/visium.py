"""The synthetic atlas, tier S3b: Visium sections for the synthetic donors (extension E2, E2.7).

`add(folder)` gives every Visium dataset of S1 a Space Ranger output folder
(`manifest/data/visium/<dataset>/`), with the truth.

**The tissue.** A section of `FIELD_UM` square (smaller in quick mode) laid out in the niche
tier's planted niches (`vv.synth.niches.layout`): Voronoi patches, each a niche with a known
composition, cells uniform at the 2D density. The donor's niche proportions are the niche
tier's (`truth/niche_donors.csv`) when it was written first, else drawn the same way (from
their cohort's, Dirichlet concentration 60).

**The array.** Visium's lattice: 55 µm spots, 100 µm apart (rows 100·√3/2 µm apart, every
other row shifted by half a spacing), over the tissue and a `MARGIN_UM` border.
`array_row` is the row, `array_col` = 2 × the spot's index in its row (+ 1 on odd rows), as
on a Visium slide. A spot is under tissue when its centre is. A spot's true composition is the
cells within 27.5 µm of its centre.

**The image.** A full-resolution image of `MPP` µm per pixel (so `spot_diameter_fullres` =
55 / `MPP`), with the tissue `OFFSET_UM` from its corner; only its downsampled hires (2,000 px)
and lowres (600 px) versions are written, as Space Ranger does. The synthetic H&E is the
tissue in pink with every cell's nucleus as a purple dot at its position.

**Counts.** A spot's expected count of a gene is the sum, over its cells, of the cell type's
mean (the Xenium tier's model, `xenium._means`), times a capture efficiency (`CAPTURE`) and
the spot's library factor (log-normal, SD 0.2, kept in the truth); negative binomial
(dispersion 10). **Planted:** `HAVCR1` is ×3 in PT cells of the injury niche in AKI donors.
Clusters (`graphclust`) are each spot's majority niche.

**Deconvolution tables** (for the import of E2.5, written now): per spot under tissue with
cells, the true proportions (`perfect`) and a noisy table with a known per-type bias
(`BIAS`, then renormalised, with Dirichlet noise), in `manifest/data/visium-deconvolution/`.

**A matched scRNA-seq reference** (for E2.10's reference building and E2.5's pipelines):
`REF_DONORS` donors with a Visium section also get a scRNA-seq dataset
(`<specimen>-<region>-scrnaseq`, an AnnData file), whose cells are drawn from that section's
cells, with the same gene model (each cell's counts NB around its type's mean ×
`REF_CAPTURE`). Labels are tier S3's (PT-S1 / PT-S3, EC-GC / EC-PTC, POD, MAC, T, FIB, and
`Immune` for a share of immune cells), so S3's mappings apply; no planted effect. Written only
when anndata is installed.

**A matched snRNA-seq reference** (VV-VIZ-10; only with `add(..., nuclear=NUCLEAR)`): the same
donors also get `<specimen>-<region>-snrnaseq-matched`, an snRNA-seq dataset of other cells of
the same section. Each cell's mean counts are its type's whole-cell means × the type's nuclear
share (`NUCLEAR`). The planted bias is that share; truth is in `truth/visium_nuclear.json`.

Truth: `truth/visium.json` (the parameters), `truth/visium.csv` (per dataset),
`truth/visium/<dataset>.spots.csv` (per spot: barcode, array and pixel positions, the
position in the tissue in µm, cells per type, majority niche, purity, library factor),
`truth/visium/<dataset>.cells.csv` (the section's cells: x, y in the tissue frame, niche, type;
for adjacent sections, `vv.synth.adjacent`).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import niches as sn
from .xenium import DISPERSION, MARKERS, _ensembl, _means, _nb, _symbols

TYPES = sn.TYPES
FIELD_UM, QUICK_FIELD_UM = 1000.0, 600.0
MARGIN_UM = 150.0
OFFSET_UM = 350.0                  # the tissue's corner from the full-resolution image's (0, 0)
MPP = 0.5                          # µm per full-resolution pixel
SPOT_UM, SPACING_UM = 55.0, 100.0
HIRES_PX, LOWRES_PX = 2000, 600
CAPTURE = 0.3
LIBRARY_SD = 0.2
GENES, QUICK_GENES = 2000, 400
PLANTED = {"gene": "HAVCR1", "cell_type": "PT", "niche": "injury", "cohort": "AKI", "fold": 3.0}
BIAS = {"Podocyte": 0.5, "Macrophage": 1.3}      # the noisy deconvolution's per-type bias
NOISE_CONCENTRATION = 50.0
REF_DONORS, REF_CELLS, QUICK_REF_CELLS = 6, 1500, 600
REF_CAPTURE = 1.0
# VV-VIZ-10: each type's nuclear RNA as a share of its whole-cell RNA (written with `nuclear=`)
NUCLEAR = {"PT": 0.4, "Podocyte": 1.0, "Endothelial": 0.8, "Macrophage": 0.6, "T cell": 1.0, "Fibroblast": 0.9}


def genes(quick=False):
    return list(MARKERS) + _symbols((QUICK_GENES if quick else GENES) - len(MARKERS))


def lattice(x0, x1, y0, y1):
    """Visium's spots over a rectangle: (x, y, array_row, array_col)."""
    dy = SPACING_UM * np.sqrt(3) / 2
    out = []
    for i, y in enumerate(np.arange(y0, y1 + 1e-9, dy)):
        start = x0 + (SPACING_UM / 2 if i % 2 else 0.0)
        for j, x in enumerate(np.arange(start, x1 + 1e-9, SPACING_UM)):
            out.append((x, y, i, 2 * j + (i % 2)))
    return np.array(out, float)


def _image(cells, field, scalef):
    """The synthetic H&E at one resolution (an RGB array)."""
    from PIL import Image, ImageDraw
    full = (field + 2 * OFFSET_UM) / MPP
    w = h = int(round(full * scalef))
    img = Image.new("RGB", (w, h), (246, 243, 246))
    d = ImageDraw.Draw(img)
    um_px = MPP / scalef
    t0, t1 = OFFSET_UM / um_px, (OFFSET_UM + field) / um_px
    d.rectangle([t0, t0, t1, t1], fill=(234, 178, 205))
    r = max(4.0 / um_px, 0.6)
    shade = {t: (int(90 + 12 * i), int(40 + 6 * i), int(120 + 5 * i)) for i, t in enumerate(TYPES)}
    for x, y, t in zip(cells["x"].to_numpy(), cells["y"].to_numpy(), cells["type"].to_numpy(), strict=True):
        cx, cy = (x + OFFSET_UM) / um_px, (y + OFFSET_UM) / um_px
        d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=shade[t])
    return img


# E3.3 (VV-NBH-12), only with add(programme=PROGRAMME): half the healthy-cortex patches become a
# niche of the same composition whose PT cells express an injury programme
PROGRAMME = {"from": "healthy cortex", "niche": "injured cortex", "share": 0.5, "cell_type": "PT",
             "n_genes": 20, "base": 1.0, "fold": 4.0, "name": "pt-injury"}


def programme_genes(gl, programme=PROGRAMME) -> list[str]:
    """The planted programme's genes: the first non-marker genes of the gene list."""
    return [g for g in gl if g not in MARKERS][:programme["n_genes"]]


def add(folder, seed=None, quick=None, programme=None, nuclear=None) -> dict:
    """Write tier S3b into an S1 folder: Space Ranger outputs, file rows, deconvolution tables
    and truth. With `programme` (e.g. `PROGRAMME`), a niche that differs from another only in a
    gene programme (E3.3): written to `truth/visium_programme.json`."""
    from scipy.spatial import cKDTree

    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    info = json.loads((truth / "atlas.json").read_text(encoding="utf-8"))
    seed = int(info["spec"]["seed"]) if seed is None else seed
    donors = pd.read_csv(truth / "donors.csv").set_index("donor")
    if quick is None:
        quick = len(donors) <= 25
    field = QUICK_FIELD_UM if quick else FIELD_UM
    rng = np.random.default_rng([seed, 10])
    gl = genes(quick)
    mu = _means(rng, gl)
    hj = gl.index(PLANTED["gene"])
    pg = [gl.index(g) for g in programme_genes(gl, programme)] if programme else []
    if programme:
        mu[TYPES.index(programme["cell_type"]), pg] = programme["base"]
        prng = np.random.default_rng([seed, 10, 3])
    ds_truth = pd.read_csv(truth / "datasets.csv")
    vis = ds_truth[ds_truth["modality"] == "visium"].sort_values("dataset")
    nd = truth / "niche_donors.csv"
    known = (pd.read_csv(nd).drop_duplicates(["donor", "niche"]).pivot(index="donor", columns="niche",
                                                                      values="donor_proportion")
             if nd.exists() else None)
    names = list(sn.NICHES)
    cluster_names = names + ([programme["niche"]] if programme else [])
    (truth / "visium").mkdir(parents=True, exist_ok=True)
    (man / "data" / "visium-deconvolution").mkdir(parents=True, exist_ok=True)
    spots_xy = lattice(-MARGIN_UM, field + MARGIN_UM, -MARGIN_UM, field + MARGIN_UM)
    full = (field + 2 * OFFSET_UM) / MPP
    scalef = {"hires": HIRES_PX / full, "lowres": LOWRES_PX / full}
    files, rows, sections = [], [], []
    for k, r in enumerate(vis.itertuples()):
        did, donor, cohort = r.dataset, r.donor, r.cohort
        if known is not None and donor in known.index:
            props = {n: float(known.loc[donor, n]) for n in names}
        else:
            planted = sn.cohort_proportions(cohort)
            props = dict(zip(names, rng.dirichlet([planted[n] * sn.CONCENTRATION for n in names]), strict=True))
        cells = sn.layout(rng, field, props)
        if programme:      # patches of its own over the field; in those marked, `from` becomes the new niche
            seeds = prng.uniform(0, field, (max(4, prng.poisson((field / sn.SEED_SPACING_UM) ** 2)), 2))
            marked = prng.random(len(seeds)) < programme["share"]
            _, near = cKDTree(seeds).query(cells[["x", "y"]].to_numpy())
            hit = (cells["niche"] == programme["from"]).to_numpy() & marked[near]
            cells.loc[hit, "niche"] = programme["niche"]
        sections.append((r, cells))
        cells.to_csv(truth / "visium" / f"{did}.cells.csv", index=False, lineterminator="\n", float_format="%.4f")
        tree = cKDTree(cells[["x", "y"]].to_numpy())
        found = tree.query_ball_point(spots_xy[:, :2], SPOT_UM / 2)
        ti = {t: i for i, t in enumerate(TYPES)}
        ctype = cells["type"].map(ti).to_numpy()
        cniche = cells["niche"].to_numpy()
        n_spots = len(spots_xy)
        comp = np.zeros((n_spots, len(TYPES)), int)
        maj, pure = [], []
        for s, idx in enumerate(found):
            idx = np.asarray(idx, int)
            if len(idx):
                np.add.at(comp[s], ctype[idx], 1)
                vc = pd.Series(cniche[idx]).value_counts()
                maj.append(vc.index[0])
                pure.append(len(vc) == 1)
            else:
                _, near = tree.query(spots_xy[s, :2])
                maj.append(cniche[near])
                pure.append(False)
        in_tissue = ((spots_xy[:, 0] >= 0) & (spots_xy[:, 0] <= field) & (spots_xy[:, 1] >= 0)
                     & (spots_xy[:, 1] <= field)).astype(int)
        lib = rng.lognormal(0.0, LIBRARY_SD, n_spots)
        # expected counts: the sum of the cells' means; the planted gene in PT of the injury niche (AKI)
        cell_mu = mu[ctype].copy()
        if cohort == PLANTED["cohort"]:
            hit = (cells["type"].to_numpy() == PLANTED["cell_type"]) & (cniche == PLANTED["niche"])
            cell_mu[hit, hj] *= PLANTED["fold"]
        if programme:
            hit = (cells["type"].to_numpy() == programme["cell_type"]) & (cniche == programme["niche"])
            cell_mu[np.ix_(hit, pg)] *= programme["fold"]
        spot_mu = np.zeros((n_spots, len(gl)))
        for s, idx in enumerate(found):
            if len(idx):
                spot_mu[s] = cell_mu[np.asarray(idx, int)].sum(0)
        spot_mu *= CAPTURE * lib[:, None]
        counts = _nb(rng, spot_mu)
        barcodes = np.array([f"{_barcode(k, s)}-1" for s in range(n_spots)])
        layout = "sr2" if k % 2 == 0 else "sr1"          # both position file versions
        root = man / "data" / "visium" / did
        pos = write_outs(root, spots_xy, in_tissue, counts, barcodes, gl, cells, field, scalef, layout,
                         [cluster_names.index(m) + 1 for m in maj])
        under = in_tissue == 1
        # truth per spot, and the deconvolution tables
        t = pos.assign(x_um=spots_xy[:, 0], y_um=spots_xy[:, 1], cells=comp.sum(1), niche=maj, pure=pure,
                       library_factor=lib)
        for j, ty in enumerate(TYPES):
            t[f"n:{ty}"] = comp[:, j]
        t.to_csv(truth / "visium" / f"{did}.spots.csv", index=False, lineterminator="\n", float_format="%.6f")
        ok = under & (comp.sum(1) > 0)
        p = comp[ok] / comp[ok].sum(1, keepdims=True)
        pd.DataFrame(p, columns=TYPES).assign(barcode=barcodes[ok])[["barcode", *TYPES]].to_csv(
            man / "data" / "visium-deconvolution" / f"{did}.perfect.csv", index=False, lineterminator="\n",
            float_format="%.6f")
        b = p * np.array([BIAS.get(ty, 1.0) for ty in TYPES])
        b = b / b.sum(1, keepdims=True)
        noisy = np.vstack([rng.dirichlet(NOISE_CONCENTRATION * np.clip(x, 1e-3, None)) for x in b]) if len(b) else b
        pd.DataFrame(noisy, columns=TYPES).assign(barcode=barcodes[ok])[["barcode", *TYPES]].to_csv(
            man / "data" / "visium-deconvolution" / f"{did}.noisy.csv", index=False, lineterminator="\n",
            float_format="%.6f")
        files.append((did, f"data/visium/{did}", "omics", "visium"))
        rows.append({"dataset": did, "donor": donor, "cohort": cohort, "layout": layout, "spots": n_spots,
                     "in_tissue": int(under.sum()), "cells": int(len(cells)), "field_um": field})
    ref = _reference(man, truth, sections, gl, mu, seed, quick, nuclear)
    files += ref["files"]
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    pd.DataFrame(rows, columns=["dataset", "donor", "cohort", "layout", "spots", "in_tissue", "cells",
                                "field_um"]).to_csv(truth / "visium.csv", index=False, lineterminator="\n")
    summary = {"seed": seed, "datasets": len(rows), "field_um": field, "margin_um": MARGIN_UM, "offset_um": OFFSET_UM,
               "microns_per_pixel": MPP, "spot_um": SPOT_UM, "spacing_um": SPACING_UM, "scalefactors": scalef,
               "capture": CAPTURE, "library_sd": LIBRARY_SD, "dispersion": DISPERSION, "genes": len(gl),
               "planted": PLANTED, "deconvolution_bias": BIAS, "noise_concentration": NOISE_CONCENTRATION,
               "niche_proportions": "niche tier" if known is not None else "drawn",
               "reference": {k: v for k, v in ref.items() if k != "files"}}
    (truth / "visium.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    if programme:
        (truth / "visium_programme.json").write_text(json.dumps({**programme, "genes": programme_genes(gl, programme)},
                                                                indent=1) + "\n", encoding="utf-8")
    return summary


def write_outs(root, spots_xy, in_tissue, counts, barcodes, gl, cells, field, scalef, layout, clusters) -> pd.DataFrame:
    """Write a Space Ranger `outs/` folder: positions (Space Ranger 2's file for layout `sr2`,
    1.x's for `sr1`), scale factors, the H&E images, the matrix of the spots under tissue and
    their graph-based clusters. Returns the positions table."""
    root = Path(root)
    (root / "spatial").mkdir(parents=True, exist_ok=True)
    px_col = (spots_xy[:, 0] + OFFSET_UM) / MPP
    px_row = (spots_xy[:, 1] + OFFSET_UM) / MPP
    pos = pd.DataFrame({"barcode": barcodes, "in_tissue": in_tissue, "array_row": spots_xy[:, 2].astype(int),
                        "array_col": spots_xy[:, 3].astype(int), "pxl_row_in_fullres": np.round(px_row, 3),
                        "pxl_col_in_fullres": np.round(px_col, 3)})
    if layout == "sr2":
        pos.to_csv(root / "spatial" / "tissue_positions.csv", index=False, lineterminator="\n")
    else:
        pos.to_csv(root / "spatial" / "tissue_positions_list.csv", index=False, header=False, lineterminator="\n")
    sf = {"spot_diameter_fullres": SPOT_UM / MPP, "fiducial_diameter_fullres": 1.6 * SPOT_UM / MPP,
          "tissue_hires_scalef": scalef["hires"], "tissue_lowres_scalef": scalef["lowres"]}
    (root / "spatial" / "scalefactors_json.json").write_text(json.dumps(sf, indent=1), encoding="utf-8")
    for res, f in scalef.items():
        _image(cells, field, f).save(root / "spatial" / f"tissue_{res}_image.png", optimize=True)
    under = np.asarray(in_tissue) == 1
    _write_h5(root / "filtered_feature_bc_matrix.h5", counts[under], barcodes[under], gl)
    cl = root / "analysis" / "clustering" / "gene_expression_graphclust"
    cl.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"Barcode": barcodes[under], "Cluster": np.asarray(clusters)[under]}).to_csv(
        cl / "clusters.csv", index=False, lineterminator="\n")
    return pos


def _reference(man, truth, sections, gl, mu, seed, quick, nuclear=None) -> dict:
    """The matched scRNA-seq reference datasets (see the module's description)."""
    try:
        import anndata
    except ImportError:
        return {"datasets": [], "files": [], "note": "anndata is not installed: no reference written"}
    import scipy.sparse as sp

    from .omics import IMMUNE_COARSE, SUBTYPES
    rng = np.random.default_rng([seed, 12])
    n_cells = QUICK_REF_CELLS if quick else REF_CELLS
    chosen, seen = [], set()
    for r, cells in sections:                   # one section per donor, the first REF_DONORS donors
        if r.donor not in seen and len(chosen) < REF_DONORS:
            seen.add(r.donor)
            chosen.append((r, cells))
    dsv = pd.read_csv(man / "datasets.csv", dtype=str, keep_default_na=False)
    new_rows, files, out = [], [], []
    nrng = np.random.default_rng([seed, 12, 1])     # its own stream: the scRNA-seq sets are unchanged

    def write(did, types, share, r, g=rng):
        ti = np.array([TYPES.index(t) for t in types])
        lib = g.lognormal(0.0, LIBRARY_SD, len(types))
        X = _nb(g, mu[ti] * share[ti, None] * REF_CAPTURE * lib[:, None]).astype(np.float32)
        labels = []
        for t in types:
            subs = SUBTYPES[t]
            lab = subs[g.choice(len(subs), p=[w for _, w in subs])][0]
            if t in ("Macrophage", "T cell") and g.random() < IMMUNE_COARSE:
                lab = "Immune"
            labels.append(lab)
        obs = pd.DataFrame({"cell_type": pd.Categorical(labels), "true_type": types, "total_counts": X.sum(1),
                            "n_genes_by_counts": (X > 0).sum(1).astype(np.int64)},
                           index=[f"{did}-{i + 1}" for i in range(len(types))])
        a = anndata.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=gl))
        name = f"data/{did}.h5ad"
        a.write_h5ad(man / name)
        files.append((did, name, "table", "anndata"))
        out.append({"dataset": did, "donor": r.donor, "cells": len(types),
                    **{f"n:{t}": int((types == t).sum()) for t in TYPES}})
    for r, cells in chosen:
        base = dsv[dsv["id"] == r.dataset].iloc[0].to_dict()
        did = r.dataset[: -len("-visium")] + "-scrnaseq"
        new_rows.append({**base, "id": did, "modality": "scrnaseq", "qc": "passed"})
        pick = rng.choice(len(cells), size=min(n_cells, len(cells)), replace=False)
        write(did, cells["type"].to_numpy()[pick], np.ones(len(TYPES)), r)
        if nuclear:                         # other cells of the section, as nuclei
            sid = r.dataset[: -len("-visium")] + "-snrnaseq-matched"
            new_rows.append({**base, "id": sid, "modality": "snrnaseq", "qc": "passed"})
            pick = nrng.choice(len(cells), size=min(n_cells, len(cells)), replace=False)
            write(sid, cells["type"].to_numpy()[pick], np.array([nuclear[t] for t in TYPES]), r, nrng)
    if new_rows:
        pd.concat([dsv, pd.DataFrame(new_rows)], ignore_index=True)[list(dsv.columns)].to_csv(
            man / "datasets.csv", index=False, lineterminator="\n")
    pd.DataFrame(out).to_csv(truth / "visium_reference.csv", index=False, lineterminator="\n")
    if nuclear:
        (truth / "visium_nuclear.json").write_text(json.dumps(
            {"nuclear": nuclear, "datasets": [o["dataset"] for o in out if o["dataset"].endswith("-matched")]},
            indent=1) + "\n", encoding="utf-8")
    return {"datasets": [o["dataset"] for o in out], "files": files, "cells_per_dataset": n_cells,
            "capture": REF_CAPTURE}


def _barcode(k, s):
    """A Visium-like 16-letter barcode, unique per dataset and spot."""
    letters = "ACGT"
    v = k * 100_000 + s
    return "".join(letters[(v >> (2 * i)) & 3] for i in range(16))


def _write_h5(path, counts, barcodes, genes):
    """Space Ranger's filtered_feature_bc_matrix.h5 (features × barcodes, CSC)."""
    import h5py
    import scipy.sparse as sp
    m = sp.csc_matrix(np.asarray(counts, np.int64).T)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
        g.create_dataset("data", data=m.data.astype(np.int32))
        g.create_dataset("indices", data=m.indices.astype(np.int64))
        g.create_dataset("indptr", data=m.indptr.astype(np.int64))
        g.create_dataset("shape", data=np.array(m.shape, dtype=np.int32))
        fg = g.create_group("features")
        fg.create_dataset("id", data=np.array([_ensembl(x) for x in genes], dtype="S"))
        fg.create_dataset("name", data=np.array(genes, dtype="S"))
        fg.create_dataset("feature_type", data=np.array(["Gene Expression"] * len(genes), dtype="S"))
        fg.create_dataset("genome", data=np.array(["GRCh38"] * len(genes), dtype="S"))
