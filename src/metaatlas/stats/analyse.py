"""Fit the models of an experiment run (M5): `analyse(run_folder)` → `stats/` in the run folder.

For every variant, outcome and contrast:
- composition outcomes: each model in `design.models.composition`;
- feature outcomes: the feature model, per cell type;
- spatial outcomes: the unit-level z model;
- expression outcomes: the pseudobulk model (`design.models.pseudobulk`: voom or nb-ql), per
  cell type and gene (E1.6);
- niche outcomes: the composition models over niche counts per unit (E3.7), each row citing the
  niche definition (`name@version`).

Tests are adjusted for multiple testing within each family (one outcome, model, variant and
contrast, across cell types or features). Writes:
- `results.csv`: one tidy row per test;
- `agreement.csv`: the composition models side by side;
- `influence.csv`: leave-one-unit-out changes;
- `warnings.json`;
- `report.md` and `report.html`.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from ..experiments.spec import ExperimentSpec
from . import composition, features, linear, multiple, pseudobulk
from .agreement import agreement
from .design import build


def _warn_small(design, a, b, unit):
    n = design.n_per_group(a, b)
    return [f"group {g} has {k} {unit}(s) in the model; at least 3 are needed for a comparison"
            for g, k in n.items() if k < 3]


def analyse(folder, spec: ExperimentSpec | None = None, models=None) -> dict:
    folder = Path(folder)
    spec = spec or ExperimentSpec(**yaml.safe_load((folder / "experiment.yaml").read_text(encoding="utf-8")))
    m = spec.design.models
    comp_models = list(models or m.composition)
    design_df = pd.read_csv(folder / "design.csv")
    datasets = pd.read_csv(folder / "datasets.csv")
    out_dir = folder / "stats"
    out_dir.mkdir(exist_ok=True)
    groups = list(spec.select.cohorts)
    results, influences, warns = [], [], []
    for variant in sorted(p.name for p in folder.iterdir() if p.is_dir() and p.name != "stats"):
        vdir = folder / variant
        for i, (kind, o) in enumerate(spec.design.parsed_outcomes()):
            for a, b in spec.design.contrasts:
                design = build(design_df, groups, spec.design.covariates, spec.design.batch, reference=b)
                base = {"variant": variant, "outcome": i, "kind": kind, "contrast": f"{a} vs {b}",
                        f"n_{a}": design.n_per_group(a)[a], f"n_{b}": design.n_per_group(b)[b],
                        "n_units": len(design.units)}
                small = _warn_small(design, a, b, spec.design.unit)
                notes = design.notes + small
                if kind in ("composition", "niche", "clusters"):
                    fname = {"composition": "composition.csv", "niche": "niches.csv", "clusters": "clusters.csv"}[kind]
                    c = pd.read_csv(vdir / fname)
                    c = c[c["outcome"] == i]
                    if kind == "niche":
                        base["definition"] = str(c["definition"].iloc[0]) if len(c) else ""
                    if kind == "clusters":
                        base["definition"] = str(c["analysis_run"].iloc[0]) if len(c) else ""
                    c = c.pivot(index="unit", columns="cell_type", values="count").fillna(0)
                    for model in comp_models:
                        kw = {}
                        if model == "propeller":
                            kw = {"transform": m.transform, "moderate": m.moderate}
                        if model == "bayesian":
                            kw = {k: v for k, v in m.bayesian.items() if k in ("warmup", "samples", "chains",
                                                                                 "reference", "fdr", "seed")}
                        try:
                            r = composition.fit(model, c, design, a, b, **kw)
                        except (ValueError, ImportError, np.linalg.LinAlgError) as e:
                            warns.append({**base, "model": model, "warning": str(e)})
                            continue
                        if model != "bayesian":
                            r["q"] = multiple.adjust(r["p"].to_numpy(), m.multiple_testing)
                        for _, row in r.iterrows():
                            results.append({**base, **row.to_dict(), "feature": "",
                                            "warnings": "; ".join(x for x in [row.get("warnings", "")] + notes if x)})
                        if model == "propeller":
                            props = c.reindex(design.units)
                            y = np.log(((props + 0.5).div(props.sum(1) + 0.5 * props.shape[1], axis=0))
                                       .pipe(lambda p: p / (1 - p)))
                            inf = linear.influence(y.to_numpy(), design.X.to_numpy(), design.contrast(a, b))
                            for ui, unit in enumerate(design.units):
                                for ti, t in enumerate(c.columns):
                                    influences.append({**base, "model": model, "unit": unit, "cell_type": t,
                                                       "change": inf[ui, ti]})
                elif kind == "feature":
                    f = pd.read_csv(vdir / "features.csv")
                    f = f[f["outcome"] == i]
                    df = pd.read_csv(vdir / "dataset_features.csv") if (vdir / "dataset_features.csv").exists() else None
                    if df is not None:
                        df = df[df["outcome"] == i].merge(datasets[["id", "donor"]], left_on="unit", right_on="id")
                        df = df.rename(columns={"unit": "dataset"})
                    by = "cell_type" if "cell_type" in f.columns and f["cell_type"].notna().any() else None
                    rows = []
                    for ct, part in (f.groupby("cell_type") if by else [("", f)]):
                        dpart = df[df["cell_type"] == ct] if (df is not None and by) else df
                        choice = m.feature if m.feature != "auto" else (
                            features.choose(dpart) if spec.design.unit == "donor" else "donor-mean")
                        try:
                            if choice == "mixed":
                                r = features.mixed(dpart[["dataset", "donor", "mean"]], design, a, b)
                            else:
                                r = features.donor_mean(part.set_index("unit")["mean"], design, a, b)
                        except (ValueError, np.linalg.LinAlgError) as e:
                            warns.append({**base, "model": choice, "cell_type": ct, "warning": str(e)})
                            continue
                        rows.append({**base, "cell_type": ct, "feature": o.name, **r,
                                     "fold_change": float(np.exp(r["estimate"])), "scale": "log fold change"})
                    if rows:
                        q = multiple.adjust([r["p"] for r in rows], m.multiple_testing)
                        for r, qq in zip(rows, q, strict=True):
                            r["q"] = qq
                            r["warnings"] = "; ".join(x for x in [r.get("warnings", "")] + notes if x)
                        results.extend(rows)
                elif kind == "expression":
                    path = vdir / "pseudobulk.csv"
                    pb = pd.read_csv(path) if path.exists() else pd.DataFrame()
                    pb = pb[pb["outcome"] == i] if len(pb) else pb
                    if pb.empty:
                        warns.append({**base, "model": f"pseudobulk-{m.pseudobulk}",
                                      "warning": "no counts for this outcome (no dataset in the expression store)"})
                        continue
                    pb = pb.assign(unit=pb["unit"].astype(str), cell_type=pb["cell_type"].astype(str))
                    try:
                        r = pseudobulk.fit(pb, design, a, b, method=m.pseudobulk, genes=o.genes,
                                           min_cells=o.min_cells, min_count=o.min_count, normalize=o.normalize)
                    except (ValueError, np.linalg.LinAlgError) as e:
                        warns.append({**base, "model": f"pseudobulk-{m.pseudobulk}", "warning": str(e)})
                        continue
                    if "p" not in r:
                        r["p"] = np.nan
                    tested = r["p"].notna().to_numpy()
                    r["q"] = np.nan
                    if tested.any():
                        r.loc[tested, "q"] = multiple.adjust(r.loc[tested, "p"].to_numpy(), m.multiple_testing)
                    for _, row in r.iterrows():
                        d = {k: v for k, v in row.to_dict().items() if not (isinstance(v, float) and np.isnan(v))
                             or k in ("p", "q")}
                        d["warnings"] = "; ".join(x for x in [d.get("warnings", "")] + notes if x)
                        results.append({**base, **d})
                elif kind == "progression":
                    pg = pd.read_csv(vdir / "progression.csv") if (vdir / "progression.csv").exists() \
                        else pd.DataFrame(columns=["outcome", "unit", "measure", "value"])
                    pg = pg[pg["outcome"] == i]
                    rows_pg = []
                    for measure in sorted(pg["measure"].unique(), key=lambda x: (x != "mean pseudotime", x)):
                        y = pg[pg["measure"] == measure].set_index("unit")["value"].reindex(design.units)
                        ok = y.notna().to_numpy()
                        row = {**base, "cell_type": "", "feature": f"{measure} ({o.trajectory})",
                               "model": "progression (unit-level OLS)", "scale": "difference in means",
                               "n_units": int(ok.sum()), "definition": str(pg["analysis_run"].iloc[0])}
                        try:
                            if ok.sum() <= design.X.shape[1]:
                                raise ValueError(f"{int(ok.sum())} unit(s) with cells for {measure}")
                            fit = linear.ols(y.to_numpy()[ok], design.X.to_numpy()[ok])
                            row.update({k: float(v[0]) for k, v in fit.contrast(design.contrast(a, b)).items()})
                        except (ValueError, np.linalg.LinAlgError) as e:
                            warns.append({**base, "model": "progression", "feature": measure, "warning": str(e)})
                            row["p"] = np.nan
                        row["warnings"] = "; ".join(notes)
                        rows_pg.append(row)
                    p_pg = np.array([r.get("p", np.nan) for r in rows_pg], float)
                    q_pg = np.full(len(p_pg), np.nan)
                    if np.isfinite(p_pg).any():
                        q_pg[np.isfinite(p_pg)] = multiple.adjust(p_pg[np.isfinite(p_pg)], m.multiple_testing)
                    for r, q in zip(rows_pg, q_pg, strict=True):
                        results.append({**r, "q": q})
                elif kind == "along_pseudotime":
                    from ..experiments.aggregate import pseudotime_slopes
                    path = vdir / "along_pseudotime.csv"
                    at = pd.read_csv(path) if path.exists() else pd.DataFrame(
                        columns=["outcome", "unit", "bin", "centre", "gene", "count", "library", "cells"])
                    at = at[at["outcome"] == i].assign(unit=lambda d: d["unit"].astype(str))
                    sl = pseudotime_slopes(at, o.min_cells, o.min_bins)
                    where = f"{o.trajectory}" + (f", lineage to {o.lineage}" if o.lineage else "")
                    rows_ap = []
                    for gene, part in sl.groupby("gene"):
                        y = part.set_index("unit")["slope"].reindex(design.units)
                        ok = y.notna().to_numpy()
                        row = {**base, "cell_type": "", "gene": gene, "feature": f"{gene} along {where}",
                               "model": "along pseudotime (unit slopes, OLS)",
                               "scale": "difference in slope of log2 CPM per unit pseudotime", "n_units": int(ok.sum())}
                        try:
                            if ok.sum() <= design.X.shape[1]:
                                raise ValueError(f"{int(ok.sum())} unit(s) with a slope for {gene}")
                            fit = linear.ols(y.to_numpy()[ok], design.X.to_numpy()[ok])
                            row.update({k: float(v[0]) for k, v in fit.contrast(design.contrast(a, b)).items()})
                        except (ValueError, np.linalg.LinAlgError) as e:
                            row["p"] = np.nan
                            row["warnings"] = str(e)
                        row["warnings"] = "; ".join(x for x in [row.get("warnings", "")] + notes if x)
                        rows_ap.append(row)
                    if not rows_ap:
                        warns.append({**base, "model": "along pseudotime", "warning": "no unit has enough bins"})
                    p_ap = np.array([r.get("p", np.nan) for r in rows_ap], float)
                    q_ap = np.full(len(p_ap), np.nan)
                    if np.isfinite(p_ap).any():
                        q_ap[np.isfinite(p_ap)] = multiple.adjust(p_ap[np.isfinite(p_ap)], m.multiple_testing)
                    for r, q in zip(rows_ap, q_ap, strict=True):
                        results.append({**r, "q": q})
                elif kind == "autocorrelation":
                    ac = pd.read_csv(vdir / "autocorrelation.csv") if (vdir / "autocorrelation.csv").exists() \
                        else pd.DataFrame(columns=["outcome", "unit", "gene", "I"])
                    ac = ac[ac["outcome"] == i]
                    rows_ac = []
                    for gene in o.genes:
                        y = ac[ac["gene"] == gene].set_index("unit")["I"].reindex(design.units)
                        ok = y.notna().to_numpy()
                        row = {**base, "cell_type": "", "gene": gene, "feature": f"Moran's I of {gene} "
                               f"(spots within {o.radius_um:g} µm)", "model": "spatial autocorrelation",
                               "scale": "difference in mean Moran's I", "n_units": int(ok.sum())}
                        try:
                            if ok.sum() <= design.X.shape[1]:
                                raise ValueError(f"{int(ok.sum())} unit(s) with spots for {gene}")
                            fit = linear.ols(y.to_numpy()[ok], design.X.to_numpy()[ok])
                            row.update({k: float(v[0]) for k, v in fit.contrast(design.contrast(a, b)).items()})
                        except (ValueError, np.linalg.LinAlgError) as e:
                            warns.append({**base, "model": "spatial autocorrelation", "gene": gene, "warning": str(e)})
                            row["p"] = np.nan
                        row["warnings"] = "; ".join(notes)
                        rows_ac.append(row)
                    p_ac = np.array([r.get("p", np.nan) for r in rows_ac], float)
                    q_ac = np.full(len(p_ac), np.nan)
                    if np.isfinite(p_ac).any():
                        q_ac[np.isfinite(p_ac)] = multiple.adjust(p_ac[np.isfinite(p_ac)], m.multiple_testing)
                    for r, q in zip(rows_ac, q_ac, strict=True):
                        results.append({**r, "q": q})
                else:
                    s = pd.read_csv(vdir / "spatial.csv")
                    s = s[s["outcome"] == i].set_index("unit")["z"].reindex(design.units)
                    ok = s.notna().to_numpy()
                    fit = linear.ols(s.to_numpy()[ok], design.X.to_numpy()[ok])
                    r = {k: float(v[0]) for k, v in fit.contrast(design.contrast(a, b)).items()}
                    results.append({**base, "cell_type": f"{o.from_} → {o.to}", "feature": f"enrichment within {o.radius_um} µm",
                                    "model": "spatial z", **r, "q": r["p"], "scale": "difference in mean z",
                                    "warnings": "; ".join(notes)})
    res = pd.DataFrame(results)
    res.to_csv(out_dir / "results.csv", index=False)
    agree = agreement(res, m.alpha) if len(res) else pd.DataFrame()
    agree.to_csv(out_dir / "agreement.csv", index=False)
    pd.DataFrame(influences).to_csv(out_dir / "influence.csv", index=False)
    (out_dir / "warnings.json").write_text(json.dumps(warns, indent=1, default=str) + "\n", encoding="utf-8", newline="\n")
    from .report import write
    rel = datasets.loc[datasets["selected"].astype(bool), "source_release"].dropna() \
        if "source_release" in datasets.columns and "selected" in datasets.columns else pd.Series(dtype=object)
    write(out_dir, spec, res, agree, data_releases=rel.value_counts().sort_index().to_dict())
    return {"folder": str(out_dir), "tests": len(res), "warnings": len(warns),
            "flagged_disagreements": int(agree["flagged"].sum()) if len(agree) else 0}
