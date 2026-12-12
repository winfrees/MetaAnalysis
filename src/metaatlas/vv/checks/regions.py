"""VV-VIZ-12: the region summary view (E2): a gene or a deconvolved proportion per annotated
region (UBERON) and donor, on tier S3b, against an independent reading of the `.h5` matrices
(h5py) and of the deconvolution tables."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import Context, Result
from .visium import _deconv_import, setup


def _h5_pooled(path, gene, barcodes):
    """The gene's counts and the library (all gene-expression counts), summed over `barcodes`."""
    import h5py
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        names = [x.decode() for x in g["features"]["name"][:]]
        ftype = [x.decode() for x in g["features"]["feature_type"][:]] if "feature_type" in g["features"] \
            else ["Gene Expression"] * len(names)
        bcs = np.array([x.decode() for x in g["barcodes"][:]])
        data, idx, ptr = g["data"][:], g["indices"][:], g["indptr"][:]
    j = names.index(gene)
    is_gene = np.array([t == "Gene Expression" for t in ftype])
    want = set(barcodes)
    num = den = 0.0
    for b in np.flatnonzero([x in want for x in bcs]):
        lo, hi = ptr[b], ptr[b + 1]
        rows, vals = idx[lo:hi], data[lo:hi].astype(float)
        den += vals[is_gene[rows]].sum()
        num += vals[rows == j].sum()
    return num, den


def viz12_regions(ctx: Context) -> Result:
    from ...gui import plotspec
    from ...ontology import Ontologies
    from ...service import ServiceError
    res = Result()
    folder, cat, ds, svc = setup(ctx)
    _deconv_import(ctx, "perfect")
    view = cat.datasets(release="r1")
    meta = view.set_index("id")
    gene = "HAVCR1"
    cohorts = sorted({c for cs in view["cohorts"] for c in cs})
    r = svc.region_summary({"release": "r1", "modality": ["visium"], "gene": gene, "cohorts": cohorts})
    got = pd.DataFrame(r["rows"]).set_index(["region", "donor"])
    want = {}
    for d in ds:
        t = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        num, den = _h5_pooled(folder / "manifest" / "data" / "visium" / d / "filtered_feature_bc_matrix.h5", gene,
                              t.loc[t["in_tissue"] == 1, "barcode"].astype(str))
        k = (meta.at[d, "region.uberon"], meta.at[d, "donor"])
        a = want.setdefault(k, [0.0, 0.0, 0])
        a[0] += num
        a[1] += den
        a[2] += 1
    w = pd.Series({k: np.log1p(a[0] / a[1] * 1e4) for k, a in want.items()})
    same_keys = set(got.index) == set(w.index)
    diff = float(np.max(np.abs(got["value"].reindex(w.index).to_numpy() - w.to_numpy()))) if same_keys else np.inf
    res.add("a gene's value per region and donor is log1p CP10k pooled over the donor's spots there "
            "(independent: h5py), one row per region × donor",
            same_keys and diff <= 1e-9
            and all(got.at[k, "datasets"] == a[2] for k, a in want.items()),
            f"{len(got)} rows ({len(w)} region × donor pairs, {len(ds)} sections); max |Δ| {diff:.1e}")
    onto = Ontologies()
    groups = {row["donor"]: next((c for c in cohorts if c in row["cohorts"]), None) for _, row in view.iterrows()}
    ok_lab = all(row["region_label"] == (onto.label("UBERON", reg) or reg) and row["group"] == groups[donor]
                 for (reg, donor), row in got.iterrows())
    res.add("each row carries its region's UBERON label and the donor's cohort", ok_lab,
            "; ".join(sorted({f"{reg} = {lab}" for reg, lab in zip(got.index.get_level_values(0), got["region_label"],
                                                                     strict=True)})))
    # proportions: the mean over the spots of the donor's sections in the region
    p = svc.region_summary({"release": "r1", "modality": ["visium"], "result": "synthetic@perfect", "type": "PT"})
    gp = pd.DataFrame(p["rows"]).set_index(["region", "donor"])["value"]
    acc = {}
    for d in ds:
        tab = pd.read_csv(folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.perfect.csv")
        x = tab.drop(columns="barcode").to_numpy(float)
        ok = x.sum(1) > 0
        pt = x[ok, list(tab.columns[1:]).index("PT")] / x[ok].sum(1)
        k = (meta.at[d, "region.uberon"], meta.at[d, "donor"])
        a = acc.setdefault(k, [0.0, 0])
        a[0] += pt.sum()
        a[1] += len(pt)
    wp = pd.Series({k: a[0] / a[1] for k, a in acc.items()})
    dp = float(np.max(np.abs(gp.reindex(wp.index).to_numpy() - wp.to_numpy()))) if set(gp.index) == set(wp.index) \
        else np.inf
    res.add("a deconvolved type's value is its mean proportion over the donor's spots in the region (independent: "
            "the tables)", dp <= 1e-9, f"{len(gp)} rows; max |Δ| {dp:.1e}")
    # datasets without the gene or the result are named, never 0
    mixed = svc.region_summary({"release": "r1", "modality": ["visium", "snrnaseq"], "gene": gene})
    n_sn = int((view["modality"] == "snrnaseq").sum())
    ok_missing = (len(mixed["rows"]) == len(got) and any("left out" in x for x in mixed["notes"])
                  and str(n_sn) in " ".join(mixed["notes"]))
    try:
        svc.region_summary({"release": "r1", "modality": ["visium"], "gene": "NOT-A-GENE"})
        refused = False
    except ServiceError:
        refused = True
    res.add("datasets that do not measure the gene (or lack the result) are left out and named, never 0; a gene "
            "measured nowhere is refused", ok_missing and refused,
            f"with {n_sn} snRNA-seq datasets (no counts here): {len(mixed['rows'])} rows; notes: "
            f"{mixed['notes'][0][:80] if mixed['notes'] else 'none'}…; unmeasured gene refused: {refused}")
    probs = plotspec.problems(r["spec"]) + plotspec.problems(p["spec"])
    import inspect

    from ...service import contract
    n_cases = inspect.getsource(contract.cases).count('("region_summary"')
    res.add("the view is a valid plot specification (one point per donor, selectable), and the endpoint has "
            "contract cases (run by VV-GUI-04)",
            not probs and (r["spec"].get("usermeta") or {}).get("select", {}).get("field") == "donor" and n_cases >= 2,
            f"problems: {probs or 'none'}; {n_cases} contract cases")
    res.metrics.update(rows=len(got), max_diff_gene=diff, max_diff_prop=dp)
    return res


CHECKS = {"viz12_regions": viz12_regions}
