"""RNA against protein for the same gene, at donor level (extension E1, task E1.7).

For a pair of integration modalities, one with counts in the expression store (Xenium,
snRNA-seq) and one with protein intensities (imaging), and for each gene that both measure:
- **RNA:** per donor and atlas type (at the integration's depth), the pseudobulk counts per
  million of the gene, over the donor's cells of that type. A donor whose datasets do not
  measure the gene has no value (decision D17). It is not 0.

  The library is the sum over the genes **every** RNA dataset measures. Otherwise a 5K
  section's library, with thousands more genes, would make its CPM incomparable with a v1
  section's.
- **Protein:** the cell-weighted mean of the imaging feature for that gene, over the donor's
  cells of that type. By default this is the column `<objects>: <gene> mean` (marker names
  are approved HGNC symbols unless the channel says otherwise).

The two are on different scales, so they are compared by association, not agreement:
- the Pearson r of the logs, with a Fisher interval;
- the Spearman ρ;
- the log–log slope by least squares, with its interval;
- the **adjusted slope** (`adjusted_slope`), the one to read as "how many times more RNA goes
  with how many times more protein".

The plain slope is not a fair estimate of that, for three reasons that the adjusted one removes:
- **The gene is in its own library.** A gene that is a tenth of the type's counts raises its own
  denominator, so its CPM rises less than its RNA. The adjusted slope uses the log of the gene's
  counts over the *other* shared genes' counts.
- **Donor groups.** A group can change one side only (another gene of the type goes up, or the
  protein does), which is not agreement between donors. Both sides are taken within the donors'
  groups (their cohorts).
- **Noise in the protein mean.** It is a mean over sampled cells, and noise in the predictor
  pulls a slope towards 0. The slope and its interval are divided by the `reliability`: the share
  of the donors' variance within groups that is not cell-sampling variance. Below 0.5 the
  donors differ too little to tell, and no adjusted slope is given.

Donors measured in only one modality are counted, not used.

**What this is not:** RNA and protein come from different sections and different cells, so
this says whether donors with more of a gene's RNA in a type also have more of its protein.
A per-cell comparison needs the same cells. That is a post-Xenium stain registered to the
Xenium cells (E1.12).
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from ..expression import ExpressionStore
from .hierarchy import UNMAPPED, apply

COLS = ["rna", "protein", "gene", "node", "donor", "rna_cpm", "rna_cells", "protein_mean", "protein_cells",
        "protein_feature"]
SUMMARY = ["rna", "protein", "gene", "node", "donors", "donors_rna_only", "donors_protein_only", "pearson_log",
           "pearson_low", "pearson_high", "spearman", "slope_log", "slope_low", "slope_high", "p",
           "adjusted_slope", "adjusted_low", "adjusted_high", "reliability", "note"]
MIN_RELIABILITY = 0.5


def _protein_column(columns, gene, template):
    if template:
        c = template.format(gene=gene)
        return c if c in columns else None
    pat = re.compile(rf"^[^:]+: {re.escape(gene)} mean$")
    found = sorted(c for c in columns if pat.match(c))
    pref = [c for c in found if c.startswith("cells:")] or found
    return pref[0] if pref else None


def adjusted_slope(protein, protein_var, rna_ratio, groups) -> dict:
    """The slope of log RNA on log protein over donors, within groups and corrected for the
    protein means' sampling noise (see the module's text). `protein`: the donors' mean
    intensities; `protein_var`: those means' sampling variances; `rna_ratio`: the gene's counts
    over the other genes'. Returns {} where it cannot be estimated."""
    x, y = np.log(np.asarray(protein, float)), np.log(np.asarray(rna_ratio, float))
    noise = float(np.mean(np.asarray(protein_var, float) / np.asarray(protein, float) ** 2))   # of the log mean
    g = pd.factorize(pd.Series(groups).fillna("(none)").astype(str))[0]
    X = np.eye(g.max() + 1)[g]
    x, y = (v - X @ np.linalg.lstsq(X, v, rcond=None)[0] for v in (x, y))
    df = len(x) - X.shape[1] - 1
    sxx = float(x @ x)
    if df < 2 or sxx <= 0 or not np.isfinite(noise) or not np.isfinite(y).all():
        return {}
    rel = 1 - noise / (sxx / (df + 1))
    out = {"reliability": rel}
    if rel < MIN_RELIABILITY:
        return out
    b = float(x @ y) / sxx
    half = stats.t.ppf(0.975, df) * np.sqrt(((y - b * x) ** 2).sum() / df / sxx)
    return {**out, "adjusted_slope": b / rel, "adjusted_low": (b - half) / rel, "adjusted_high": (b + half) / rel}


def compute(catalog_store, t, pair, min_cells=20):
    """`t`: the integration tables (frames, mappings, hierarchy, depth). `pair`: the spec's
    RnaProtein entry. Returns (per-donor rows, summary rows)."""
    es = ExpressionStore(Path(catalog_store.root).parent / "expression")
    h, depth, maps = t["hierarchy"], t["depth"], t["mappings"]
    rna_ds = [(ds, d) for ds, (d, mod) in sorted(t["frames"].items()) if mod == pair.rna]
    prot_ds = [(ds, d) for ds, (d, mod) in sorted(t["frames"].items()) if mod == pair.protein]
    # which genes: the requested ones, or every gene with a protein column measured in some RNA dataset
    rna_genes = set().union(*[es.measured(ds) for ds, _ in rna_ds if es.has(ds)]) if rna_ds else set()
    prot_frames = {ds: (d, apply(catalog_store.read(ds), maps, h)[0]) for ds, d in prot_ds}
    prot_cols = set().union(*[set(f.columns) for _, f in prot_frames.values()]) if prot_frames else set()
    if pair.genes:
        genes = list(pair.genes)
    else:
        genes = sorted(g for g in rna_genes if _protein_column(prot_cols, g, pair.protein_feature))
    # RNA: pseudobulk per donor × node
    cells = []
    for ds, d in rna_ds:
        if not es.has(ds):
            continue
        frame, _ = apply(catalog_store.read(ds), maps, h)
        node = frame["atlas_type"].map(lambda x: h.at_depth(x, depth) if x != UNMAPPED else None)
        ok = node.notna().to_numpy()
        cells.append(pd.DataFrame({"dataset_id": ds, "row": np.arange(len(frame))[ok], "unit": d,
                                   "cell_type": node[ok].to_numpy()}))
    rna = pd.DataFrame(columns=["unit", "cell_type", "gene", "counts", "n_cells", "library_size", "rna_cpm",
                                "rna_ratio"])
    with_counts = [ds for ds, _ in rna_ds if es.has(ds)]
    shared = set.intersection(*[es.measured(ds) for ds in with_counts]) if with_counts else set()
    if cells and genes and shared:
        cells = pd.concat(cells, ignore_index=True)
        if pair.types:
            cells = cells[cells["cell_type"].isin(pair.types)]
        pb = es.pseudobulk(cells, genes=sorted(set(genes) | shared))
        lib = pb[pb["gene"].isin(shared)].groupby(["unit", "cell_type"])["counts"].sum().rename("shared_library")
        rna = pb[pb["gene"].isin(genes)].merge(lib.reset_index(), on=["unit", "cell_type"], how="left")
        rna["rna_cpm"] = rna["counts"] / rna["shared_library"] * 1e6
        # over the other shared genes: a gene off the shared set is not in the library to begin with
        rna["rna_ratio"] = rna["counts"] / (rna["shared_library"] - rna["counts"].where(rna["gene"].isin(shared), 0))
    # protein: cell-weighted mean per donor × node
    prot = []
    for d, frame in prot_frames.values():
        node = frame["atlas_type"].map(lambda x: h.at_depth(x, depth) if x != UNMAPPED else None)
        for g in genes:
            col = _protein_column(frame.columns, g, pair.protein_feature)
            if col is None:
                continue
            part = pd.DataFrame({"node": node, "v": pd.to_numeric(frame[col], errors="coerce")}).dropna()
            if pair.types:
                part = part[part["node"].isin(pair.types)]
            agg = part.assign(v2=part["v"] ** 2).groupby("node").agg(
                sum=("v", "sum"), sum2=("v2", "sum"), count=("v", "count")).reset_index()
            prot.append(agg.assign(donor=d, gene=g, feature=col))
    prot = pd.concat(prot, ignore_index=True) if prot else pd.DataFrame(columns=["node", "sum", "sum2", "count",
                                                                                 "donor", "gene", "feature"])
    prot = (prot.groupby(["donor", "gene", "node"]).agg(s=("sum", "sum"), s2=("sum2", "sum"),
                                                        protein_cells=("count", "sum"),
                                                        protein_feature=("feature", "first")).reset_index())
    prot["protein_mean"] = prot["s"] / prot["protein_cells"]
    n = prot["protein_cells"].astype(float)
    prot["protein_var"] = (prot["s2"] / n - prot["protein_mean"] ** 2).clip(lower=0) / (n - 1).where(n > 1)
    r = rna.rename(columns={"unit": "donor", "cell_type": "node", "n_cells": "rna_cells"})
    long = r[["donor", "node", "gene", "rna_cpm", "rna_cells", "rna_ratio"]].merge(
        prot[["donor", "node", "gene", "protein_mean", "protein_cells", "protein_feature", "protein_var"]],
        on=["donor", "node", "gene"], how="outer")
    long.insert(0, "protein", pair.protein)
    long.insert(0, "rna", pair.rna)
    long = long[[*COLS, "rna_ratio", "protein_var"]].sort_values(["gene", "node", "donor"]).reset_index(drop=True)
    summary = []
    groups = dict(t.get("donors", {}))
    for (g, n), part in long.groupby(["gene", "node"], sort=True):
        ok_r = part["rna_cpm"].notna() & (part["rna_cells"].fillna(0) >= min_cells)
        ok_p = part["protein_mean"].notna() & (part["protein_cells"].fillna(0) >= min_cells)
        both = part[ok_r & ok_p & (part["rna_cpm"] > 0) & (part["protein_mean"] > 0)]
        row = {"rna": pair.rna, "protein": pair.protein, "gene": g, "node": n, "donors": len(both),
               "donors_rna_only": int((ok_r & ~ok_p).sum()), "donors_protein_only": int((ok_p & ~ok_r).sum()),
               "note": ""}
        if len(both) >= 4:
            x, y = np.log(both["protein_mean"].to_numpy()), np.log(both["rna_cpm"].to_numpy())
            pr = stats.pearsonr(x, y)
            z, se = np.arctanh(np.clip(pr.statistic, -0.999999, 0.999999)), 1 / np.sqrt(len(both) - 3)
            fit = stats.linregress(x, y)
            q = stats.t.ppf(0.975, len(both) - 2)
            row.update(pearson_log=float(pr.statistic), pearson_low=float(np.tanh(z - 1.96 * se)),
                       pearson_high=float(np.tanh(z + 1.96 * se)), spearman=float(stats.spearmanr(x, y).statistic),
                       slope_log=float(fit.slope), slope_low=float(fit.slope - q * fit.stderr),
                       slope_high=float(fit.slope + q * fit.stderr), p=float(pr.pvalue))
            row.update(adjusted_slope(both["protein_mean"], both["protein_var"], both["rna_ratio"],
                                      both["donor"].map(groups)))
        else:
            row["note"] = f"{len(both)} donor(s) with both (at least {min_cells} cells each); 4 needed"
        summary.append(row)
    return long[COLS], pd.DataFrame(summary, columns=SUMMARY)
