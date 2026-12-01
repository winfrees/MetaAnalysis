"""Which datasets and units an experiment uses, their groups, and batch confounding (M4.2).

Every dataset of the release is listed with the reasons it is not used, if any. A selected
donor must be in exactly one of the selected cohorts, which are the experiment's groups.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from ..catalog.query import evaluate
from ..ontology import Ontologies
from .spec import ExperimentSpec


@dataclass
class Selection:
    datasets: pd.DataFrame      # every dataset: id, donor, specimen, region_id, unit, group, selected, reasons
    design: pd.DataFrame        # one row per unit: unit, donor, group, covariates, batch keys, n_datasets
    confounding: pd.DataFrame   # per batch variable: Cramér's V with the group, flagged

    @property
    def selected(self):
        return self.datasets[self.datasets["selected"]]


def _unit_of(row, unit):
    if unit == "donor":
        return row["donor"]
    if unit == "specimen":
        return row["specimen"]
    if unit == "region":
        return row["region"] if isinstance(row.get("region"), str) and row["region"] else f"{row['specimen']}:whole"
    return row["id"]


def select(catalog, spec: ExperimentSpec, ontologies: Ontologies | None = None) -> Selection:
    onto = ontologies or Ontologies()
    release = spec.release
    view = catalog.datasets(release=release)
    sel = spec.select
    groups = list(sel.cohorts)
    if not len(view):
        empty = pd.DataFrame(columns=["id", "donor", "unit", "group", "selected", "reasons"])
        return Selection(empty, pd.DataFrame(), pd.DataFrame())
    where = evaluate(view, sel.where) if sel.where else pd.Series(True, index=view.index)
    rows = []
    for i, r in view.iterrows():
        reasons = []
        if sel.datasets and r["id"] not in sel.datasets:
            reasons.append("not in the experiment's dataset list")
        if sel.modality and r["modality"] not in sel.modality:
            reasons.append(f"modality {r['modality']}")
        if sel.qc and r.get("qc") not in sel.qc:
            reasons.append(f"QC {r.get('qc')}")
        if sel.region:
            term = r.get("region.uberon")
            if not isinstance(term, str):
                reasons.append("no region")
            elif not any(onto.within("UBERON", term, want) for want in sel.region):
                reasons.append(f"region {term} is not within {', '.join(sel.region)}")
        if not bool(where.loc[i]):
            reasons.append("does not match where")
        member = [g for g in groups if g in (r["cohorts"] or [])]
        if not member:
            reasons.append("donor in none of the selected cohorts")
        elif len(member) > 1:
            reasons.append(f"donor in several selected cohorts ({', '.join(member)})")
        rows.append({"id": r["id"], "donor": r["donor"], "specimen": r["specimen"],
                     "region": r.get("region") if isinstance(r.get("region"), str) else None,
                     "uberon": r.get("region.uberon") if isinstance(r.get("region.uberon"), str) else None,
                     "modality": r["modality"], "qc": r.get("qc"),
                     "source_release": r.get("source_release") if isinstance(r.get("source_release"), str) else None,
                     "group": member[0] if len(member) == 1 else None,
                     "selected": not reasons, "reasons": "; ".join(reasons)})
    ds = pd.DataFrame(rows)
    ds["unit"] = [_unit_of(r, spec.design.unit) for _, r in ds.iterrows()]
    design = _design(catalog, spec, view, ds[ds["selected"]])
    return Selection(ds, design, confounding(design, spec.design.batch, spec.design.confounding_limit))


def _column(view, name):
    for c in (name, f"donor.{name}", f"donor.cov.{name}" if not name.startswith("cov.") else None):
        if c and c in view.columns:
            return c
    raise ValueError(f"no donor or dataset column {name!r} for a covariate or batch key")


def _design(catalog, spec, view, chosen):
    cols = ["unit", "donor", "group", "n_datasets"]
    if chosen.empty:
        return pd.DataFrame(columns=cols + spec.design.covariates + spec.design.batch)
    v = view.set_index("id").loc[chosen["id"]]
    out = []
    for unit, part in chosen.groupby("unit", sort=True):
        vv = v.loc[part["id"]]
        row = {"unit": unit, "donor": part["donor"].iloc[0], "group": part["group"].iloc[0],
               "n_datasets": len(part)}
        for name in spec.design.covariates + spec.design.batch:
            col = _column(view, name)
            values = vv[col].dropna().astype(str)
            # a unit takes the most common value of its datasets (one value for donor columns)
            row[name] = values.value_counts().sort_index().idxmax() if len(values) else None
        out.append(row)
    return pd.DataFrame(out, columns=cols + spec.design.covariates + spec.design.batch)


def cramers_v(a, b) -> float:
    """Cramér's V between two categorical variables (0 = independent, 1 = one determines the other)."""
    table = pd.crosstab(pd.Series(a, dtype=str), pd.Series(b, dtype=str)).to_numpy(float)
    n = table.sum()
    r, c = table.shape
    if n == 0 or min(r, c) < 2:
        return 0.0
    expected = table.sum(1, keepdims=True) * table.sum(0, keepdims=True) / n
    chi2 = float(((table - expected) ** 2 / expected).sum())
    return float(np.sqrt(chi2 / (n * (min(r, c) - 1))))


def confounding(design: pd.DataFrame, batch: list[str], limit: float) -> pd.DataFrame:
    rows = []
    for b in batch:
        d = design.dropna(subset=["group", b])
        v = cramers_v(d["group"], d[b]) if len(d) else 0.0
        table = pd.crosstab(d["group"], d[b]) if len(d) else pd.DataFrame()
        rows.append({"batch": b, "cramers_v": round(v, 4), "flagged": v >= limit, "limit": limit,
                     "table": table.to_dict()})
    return pd.DataFrame(rows, columns=["batch", "cramers_v", "flagged", "limit", "table"])
