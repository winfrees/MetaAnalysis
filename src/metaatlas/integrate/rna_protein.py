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
- the log–log slope by least squares, with its interval.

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
           "pearson_low", "pearson_high", "spearman", "slope_log", "slope_low", "slope_high", "p", "note"]


def _protein_column(columns, gene, template):
    if template:
        c = template.format(gene=gene)
        return c if c in columns else None
    pat = re.compile(rf"^[^:]+: {re.escape(gene)} mean$")
    found = sorted(c for c in columns if pat.match(c))
    pref = [c for c in found if c.startswith("cells:")] or found
    return pref[0] if pref else None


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
    rna = pd.DataFrame(columns=["unit", "cell_type", "gene", "counts", "n_cells", "library_size", "rna_cpm"])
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
            agg = part.groupby("node")["v"].agg(["sum", "count"]).reset_index()
            prot.append(agg.assign(donor=d, gene=g, feature=col))
    prot = pd.concat(prot, ignore_index=True) if prot else pd.DataFrame(columns=["node", "sum", "count", "donor",
                                                                                 "gene", "feature"])
    prot = (prot.groupby(["donor", "gene", "node"]).agg(s=("sum", "sum"), protein_cells=("count", "sum"),
                                                        protein_feature=("feature", "first")).reset_index())
    prot["protein_mean"] = prot["s"] / prot["protein_cells"]
    r = rna.rename(columns={"unit": "donor", "cell_type": "node", "n_cells": "rna_cells"})
    long = r[["donor", "node", "gene", "rna_cpm", "rna_cells"]].merge(
        prot[["donor", "node", "gene", "protein_mean", "protein_cells", "protein_feature"]],
        on=["donor", "node", "gene"], how="outer")
    long.insert(0, "protein", pair.protein)
    long.insert(0, "rna", pair.rna)
    long = long[COLS].sort_values(["gene", "node", "donor"]).reset_index(drop=True)
    summary = []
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
        else:
            row["note"] = f"{len(both)} donor(s) with both (at least {min_cells} cells each); 4 needed"
        summary.append(row)
    return long, pd.DataFrame(summary, columns=SUMMARY)
