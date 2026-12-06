"""The statistics report (task M5.6): `stats/report.md` and a self-contained `stats/report.html`.

Every number in it is a row of `results.csv`, which names the variant, outcome, contrast, cell
type and model; the units behind each estimate are in the run's `design.csv` and the
per-dataset tables. With matplotlib installed, the HTML has a forest plot per outcome and
contrast (estimates with 95% intervals, by cell type and model).

Expression outcomes (E1.6) can have thousands of genes. Their plot shows the 30 tests with the
smallest p-values, and their tables the first 50 (`results.csv` has all of them).
"""
from __future__ import annotations

import base64
import html
import io
import json

import numpy as np
import pandas as pd


def _forest(part: pd.DataFrame, title: str):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    part = part[np.isfinite(part["estimate"])]
    if part.empty:
        return None
    labels = sorted(part["cell_type"].astype(str).unique())
    models = sorted(part["model"].unique())
    fig, ax = plt.subplots(figsize=(6.4, 0.45 * len(labels) * len(models) + 1.2))
    y, ticks, names = 0, [], []
    palette = ["#2b6cb0", "#c05621", "#2f855a", "#6b46c1"]
    for lab in labels:
        for mi, mod in enumerate(models):
            r = part[(part["cell_type"].astype(str) == lab) & (part["model"] == mod)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.errorbar(r["estimate"], y, xerr=[[r["estimate"] - r["ci_low"]], [r["ci_high"] - r["estimate"]]],
                        fmt="o", color=palette[mi % len(palette)], capsize=2, label=mod if lab == labels[0] else None)
            ticks.append(y)
            names.append(f"{lab}" if len(models) == 1 else f"{lab} ({mod})")
            y -= 1
        y -= 0.5
    ax.axvline(0, color="#888", lw=0.8)
    ax.set_yticks(ticks, names, fontsize=8)
    ax.set_title(title, fontsize=10)
    if len(models) > 1:
        ax.legend(fontsize=7, loc="best")
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110)
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


COLS = ["variant", "outcome", "contrast", "cell_type", "feature", "model", "estimate", "ci_low", "ci_high",
        "p", "q", "inclusion_probability", "credible", "warnings"]


TOP_PLOT, TOP_TABLE = 30, 50


def _shown(part: pd.DataFrame, n: int) -> tuple[pd.DataFrame, str]:
    """Expression outcomes: the n smallest p-values, labelled cell type · gene."""
    if "kind" not in part.columns or not (part["kind"] == "expression").any():
        return part, ""
    ex = part[part["kind"] == "expression"]
    top = ex.assign(_p=ex["p"].fillna(np.inf)).nsmallest(n, "_p").drop(columns="_p")
    top = top.assign(cell_type=top["cell_type"].astype(str) + " · " + top["feature"].astype(str))
    note = f"{len(top)} of {len(ex)} expression tests shown (smallest p); all are in results.csv" if len(ex) > n else ""
    return pd.concat([part[part["kind"] != "expression"], top]), note


def write(out_dir, spec, res: pd.DataFrame, agree: pd.DataFrame, data_releases=None):
    cols = [c for c in COLS if c in res.columns]
    md = [f"# {spec.name}: statistics", "", f"Release `{spec.release}`; groups {', '.join(spec.select.cohorts)}; "
          f"unit: {spec.design.unit}; models: composition {', '.join(spec.design.models.composition)}, "
          f"feature {spec.design.models.feature}; pseudobulk {spec.design.models.pseudobulk}; multiple testing {spec.design.models.multiple_testing} within each "
          "outcome, model and contrast.", ""]
    if data_releases:
        md[2] += " Atlas data releases of the datasets used: " + ", ".join(
            f"{k} ({v} dataset{'s' if v != 1 else ''})" for k, v in data_releases.items()) + "."
    if len(res):
        shown = pd.concat([_shown(part, TOP_TABLE)[0] for _, part in res.groupby(["variant", "outcome", "contrast"], sort=True)])
        if len(shown) < len(res):
            md += [f"Expression outcomes: the {TOP_TABLE} smallest p-values of each are shown; results.csv has all "
                   f"{len(res)} tests.", ""]
        md.append(shown[cols].to_markdown(index=False, floatfmt=".4g") if _has_tabulate() else shown[cols].to_csv(index=False))
    if len(agree):
        md += ["", "## Model agreement", "", f"{int(agree['flagged'].sum())} of {len(agree)} cell type × contrast "
               "comparisons flagged (the models disagree on direction or significance)."]
    (out_dir / "report.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    e = html.escape
    parts = [f"<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport content='width=device-width,"
             f"initial-scale=1'><title>{e(spec.name)} statistics</title><style>"
             ":root{--bg:#fff;--fg:#1d1f23;--line:#d9dce1}@media (prefers-color-scheme:dark){:root{--bg:#111316;--fg:#e6e8eb;"
             "--line:#2d3138}}body{background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,sans-serif;max-width:1100px;"
             "margin:auto;padding:24px 16px}table{border-collapse:collapse;font-size:13px}td,th{border-bottom:1px solid "
             "var(--line);padding:4px 6px;text-align:left}.wrap{overflow-x:auto}img{max-width:100%;background:#fff}"
             f"</style></head><body><h1>{e(spec.name)}: statistics</h1><p>{e(md[2])}</p>"]
    if len(res):
        for (variant, outcome, contrast), part in res.groupby(["variant", "outcome", "contrast"], sort=True):
            title = f"{variant} · outcome {outcome} · {contrast}"
            parts.append(f"<h2>{e(title)}</h2>")
            img = _forest(_shown(part, TOP_PLOT)[0], title)
            if img:
                parts.append(f"<img alt='forest plot: {e(title)}' src='data:image/png;base64,{img}'>")
            part, note = _shown(part, TOP_TABLE)
            if note:
                parts.append(f"<p>{e(note)}</p>")
            parts.append(f"<div class=wrap>{part[[c for c in cols if c in part.columns]].to_html(index=False, border=0, float_format=lambda x: f'{x:.4g}')}</div>")
    if len(agree):
        parts.append(f"<h2>Model agreement</h2><div class=wrap>{agree.to_html(index=False, border=0, float_format=lambda x: f'{x:.4g}')}</div>")
    parts.append(f"<h2>Settings</h2><pre>{e(json.dumps(spec.design.models.model_dump(), indent=1))}</pre></body></html>")
    (out_dir / "report.html").write_text("".join(parts), encoding="utf-8", newline="\n")


def _has_tabulate():
    try:
        import tabulate  # noqa: F401
        return True
    except ImportError:
        return False
