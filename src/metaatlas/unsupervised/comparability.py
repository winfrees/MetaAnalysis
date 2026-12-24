"""Marker comparability records (E4.17; plan §2F).

A record says that an imaging marker, by HGNC target, is comparable across a set of sites (or
another batch key: panels, staining runs, years), after a stated normalisation. A curator proposes
it with its evidence; an **adjudicator**, a different person, accepts or rejects it
(curation.ProposalRegistry, kind `marker`). With `features.comparability: records`, an imaging
analysis pools only markers with an accepted record covering its datasets' levels; the others are
left out and listed with the reason (analyse them per panel).

The evidence (`evidence`), on the feature space's own normalisation (arcsinh, then each level
scaled from its median to its 99th percentile, as `features.imaging_space` does):

- the **distributions** per level (quantiles);
- the **cell-type-specific levels**: per level, the mean scaled value of each cell type (from the
  objects' labels), and how they agree between levels: the lowest Pearson correlation of the type
  profiles over pairs of levels, and the largest difference of a type's level between two levels;
- **bridging samples** or controls stained at several levels, where given (`bridges`: a frame of
  sample, level, value), with their spread between levels;
- a **suggestion**: comparable when the type profiles agree (r ≥ `min_r`), else not. The
  adjudicator decides.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

KIND = "marker"
MIN_R = 0.8


def _values(catalog, datasets, marker, key="site", stat="mean", cofactor=150.0):
    """Per object: dataset, level of `key`, label, the marker's scaled value."""
    from ..objects import ObjectStore
    from .features import imaging_columns, robust_scale
    ost = ObjectStore.of(catalog)
    view = catalog.datasets().set_index("id")
    dicts = {d: ost.read(d, dictionary=True) for d in datasets}
    cols, _ = imaging_columns(dicts, stat)
    if marker not in cols:
        raise ValueError(f"{marker!r} is not measured (with an HGNC target) in every dataset")
    parts = []
    for d in datasets:
        o = ost.read(d)
        from .run import BATCH_COLUMNS
        col = BATCH_COLUMNS.get(key, key)
        if col not in view.columns:
            raise ValueError(f"datasets have no {key!r} ({col})")
        lev = view.at[d, col]
        parts.append(pd.DataFrame({"dataset": d, "level": str(lev),
                                   "label": o["cell_type"].astype(str).to_numpy() if "cell_type" in o.columns else "",
                                   "raw": o[cols[marker][d]].to_numpy(float).mean(1)}))
    t = pd.concat(parts, ignore_index=True)
    y = np.arcsinh(t["raw"].to_numpy() / cofactor)
    t["value"] = robust_scale(y[:, None], t["level"].to_numpy())[:, 0]
    return t


def evidence(catalog, datasets, marker, key="site", stat="mean", cofactor=150.0, bridges=None,
             min_r=MIN_R) -> dict:
    t = _values(catalog, datasets, marker, key, stat, cofactor)
    levels = sorted(t["level"].unique())
    q = t.groupby("level")["value"].quantile([0.05, 0.25, 0.5, 0.75, 0.95]).unstack()
    prof = t.groupby(["label", "level"])["value"].mean().unstack()
    prof = prof.dropna()
    rs, diffs = [], []
    for i, a in enumerate(levels):
        for b in levels[i + 1:]:
            if a in prof and b in prof and len(prof) >= 3 and prof[a].std() > 0 and prof[b].std() > 0:
                rs.append({"a": a, "b": b, "r": float(np.corrcoef(prof[a], prof[b])[0, 1])})
                diffs.append(float((prof[a] - prof[b]).abs().max()))
    min_rv = min((r["r"] for r in rs), default=np.nan)
    br = None
    if bridges is not None and len(bridges):
        b = pd.DataFrame(bridges)
        sd = b.groupby("sample")["value"].std(ddof=1)
        br = {"samples": int(b["sample"].nunique()), "mean_sd_between_levels": float(sd.mean())}
    return {"marker": marker, "key": key, "levels": levels, "datasets": list(datasets), "objects": int(len(t)),
            "normalisation": {"stat": stat, "cofactor": cofactor, "scale": f"per {key}: median to 99th percentile"},
            "distributions": {lv: {f"q{int(k * 100)}": float(v) for k, v in q.loc[lv].items()} for lv in levels},
            "type_levels": {lab: {lv: float(prof.at[lab, lv]) for lv in prof.columns} for lab in prof.index},
            "type_agreement": rs, "min_r": min_rv, "max_type_difference": max(diffs, default=np.nan),
            "bridges": br, "suggested": bool(np.isfinite(min_rv) and min_rv >= min_r), "threshold_r": min_r}


def propose(catalog, datasets, marker, author, key="site", stat="mean", cofactor=150.0, bridges=None):
    """A comparability proposal for `marker` across the datasets' levels of `key`, with evidence."""
    from ..curation import ProposalRegistry
    from ..ontology import Ontologies
    ev = evidence(catalog, datasets, marker, key, stat, cofactor, bridges)
    content = {"marker": marker, "target_hgnc": Ontologies().gene_symbol(marker), "key": key,
               "levels": ev["levels"], "normalisation": ev["normalisation"]}
    return ProposalRegistry.of(catalog).propose(KIND, content, ev, author)


def adjudicate(catalog, proposal_id, decision, adjudicator, note=""):
    from ..curation import ProposalRegistry
    return ProposalRegistry.of(catalog).decide(proposal_id, decision, adjudicator, note, kind=KIND)


def accepted(catalog, key="site") -> dict[str, set[str]]:
    """marker -> the levels of `key` its accepted records cover."""
    from ..curation import ProposalRegistry
    out: dict[str, set[str]] = {}
    for p in ProposalRegistry.of(catalog).list(KIND, "accepted"):
        if p.content.get("key") == key:
            out.setdefault(p.content["marker"], set()).update(p.content["levels"])
    return out


def status(catalog, key="site") -> pd.DataFrame:
    """Every marker record: marker, levels, status, author, adjudicator, suggested."""
    from ..curation import ProposalRegistry
    rows = []
    for p in ProposalRegistry.of(catalog).list(KIND):
        if p.content.get("key") != key:
            continue
        rows.append({"id": p.id, "marker": p.content["marker"], "levels": ", ".join(p.content["levels"]),
                     "status": p.status, "author": p.author,
                     "adjudicator": (p.decision or {}).get("reviewer"), "suggested": p.evidence.get("suggested"),
                     "min_r": p.evidence.get("min_r")})
    return pd.DataFrame(rows)
