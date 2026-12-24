"""Plot specifications (task M7.0, decision D1): every GUI plot is built as data first.

A plot specification is a subset of Vega-Lite v5 (JSON). The desktop app draws it with
matplotlib (`metaatlas.gui.mplrender`); the web app will hand the same JSON to Vega-Lite.
`validate` checks that a specification stays inside the subset both can draw:

- top level: `data.values` (rows), `mark` + `encoding`, or `layer` (each with its own mark
  and encoding, sharing the data unless a layer has its own `data.values`), `title`, `width`,
  `height`;
- marks: point, circle, bar, rect, rule, tick, line, text, image (an image with its corners
  at x, y and x2, y2 in data units, from the `url` channel: a `data:image/png;base64,` URL);
- channels: x, y, x2, y2, color, size, shape, tooltip, text, opacity, url; each a `field` (with
  `type` quantitative / nominal / ordinal, optional `title`, `sort`, `scale`) or a `value`
  (or `datum` for a constant position, e.g. a reference line);
- `usermeta.select`: which field of a clicked row says what was clicked (e.g. the donor),
  and its kind; the GUI uses it for drill-down (VV-GUI-02).

The builders below make the plots of the GUI sections: coverage grid, covariate balance,
forest plot, composition bars, volcano, strip plot, concordance and Bland–Altman, the
spatial view of a dataset's cells (E1.8) and the Visium spot map over its image (E2.4).
"""
from __future__ import annotations

import math
from copy import deepcopy

SCHEMA = "https://vega.github.io/schema/vega-lite/v5.json"
MARKS = {"point", "circle", "bar", "rect", "rule", "tick", "line", "text", "image"}
CHANNELS = {"x", "y", "x2", "y2", "color", "size", "shape", "tooltip", "text", "opacity", "url"}
TYPES = {"quantitative", "nominal", "ordinal"}
TOP = {"$schema", "data", "mark", "encoding", "layer", "title", "width", "height", "usermeta", "description"}
STATE_COLORS = {"present": "#3b7dd8", "qc-failed": "#e0a030", "missing": "#e6e6e6"}
GROUP_COLORS = ["#3b7dd8", "#d8603b", "#3ba55c", "#9b59b6", "#e0a030", "#16a2b8", "#7f7f7f", "#c0392b"]


class SpecError(ValueError):
    pass


def _mark_type(m):
    return m if isinstance(m, str) else (m or {}).get("type")


def problems(spec: dict) -> list[str]:
    """Why a specification is outside the subset (empty: it is valid)."""
    out = []
    if not isinstance(spec, dict):
        return ["a specification is a JSON object"]
    extra = set(spec) - TOP
    if extra:
        out.append(f"unknown top-level keys: {sorted(extra)}")
    data = spec.get("data", {})
    rows = data.get("values") if isinstance(data, dict) else None
    if not isinstance(rows, list) or not all(isinstance(r, dict) for r in rows):
        out.append("data.values must be a list of objects")
        rows = []
    fields = set().union(*(r.keys() for r in rows)) if rows else set()
    layers = spec.get("layer") or [spec]
    if "layer" in spec and ("mark" in spec or "encoding" in spec):
        out.append("use either mark/encoding or layer, not both")
    top_fields = fields
    for i, layer in enumerate(layers):
        where = f"layer {i}: " if "layer" in spec else ""
        fields = top_fields
        if layer is not spec and "data" in layer:
            lrows = (layer.get("data") or {}).get("values")
            if not isinstance(lrows, list) or not all(isinstance(r, dict) for r in lrows):
                out.append(f"{where}data.values must be a list of objects")
                lrows = []
            fields = set().union(*(r.keys() for r in lrows)) if lrows else set()
        extra_l = set(layer) - {"mark", "encoding", "data"} if layer is not spec else set()
        if extra_l:
            out.append(f"{where}unknown keys {sorted(extra_l)}")
        mt = _mark_type(layer.get("mark"))
        if mt not in MARKS:
            out.append(f"{where}mark {mt!r} is not one of {sorted(MARKS)}")
        enc = layer.get("encoding") or {}
        bad = set(enc) - CHANNELS
        if bad:
            out.append(f"{where}unknown channels {sorted(bad)}")
        for ch, e in enc.items():
            for item in (e if ch == "tooltip" and isinstance(e, list) else [e]):
                if not isinstance(item, dict):
                    out.append(f"{where}{ch}: a channel is an object")
                    continue
                if "field" in item:
                    if fields and item["field"] not in fields:
                        out.append(f"{where}{ch}: field {item['field']!r} is not in the data")
                    if ch not in ("tooltip", "text", "x2", "y2", "url") and item.get("type") not in TYPES:
                        out.append(f"{where}{ch}: type must be one of {sorted(TYPES)}")
                elif not ({"value", "datum"} & set(item)):
                    out.append(f"{where}{ch}: needs field, value or datum")
        if mt in ("point", "circle", "bar", "rect", "tick", "line", "text") and not ({"x", "y"} & set(enc)):
            out.append(f"{where}{mt} needs x or y")
        if mt == "image" and not {"x", "y", "x2", "y2", "url"} <= set(enc):
            out.append(f"{where}image needs x, y, x2, y2 and url")
    sel = (spec.get("usermeta") or {}).get("select")
    if sel is not None:
        if not isinstance(sel, dict) or "field" not in sel:
            out.append("usermeta.select needs a field")
        elif rows and sel["field"] not in top_fields:
            out.append(f"usermeta.select: field {sel['field']!r} is not in the data")
    spots = (spec.get("usermeta") or {}).get("spots")
    if spots is not None and not (isinstance(spots, dict) and isinstance(spots.get("diameter"), (int, float))
                                  and spots["diameter"] > 0):
        out.append("usermeta.spots needs a positive diameter")
    return out


def validate(spec: dict) -> dict:
    p = problems(spec)
    if p:
        raise SpecError("; ".join(p))
    return spec


def _clean(v):
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        return None
    if hasattr(v, "item") and not isinstance(v, (str, bytes)):
        try:
            return _clean(v.item())
        except (ValueError, AttributeError):
            return v
    return v


def rows_of(data) -> list[dict]:
    """Rows from a list of dicts or a DataFrame, as plain JSON values."""
    if hasattr(data, "to_dict"):
        data = data.to_dict(orient="records")
    return [{str(k): _clean(v) for k, v in r.items()} for r in (data or [])]


def spec(rows, title="", select=None, meta=None, **body) -> dict:
    s = {"$schema": SCHEMA, "title": title, "data": {"values": rows_of(rows)}, **deepcopy(body)}
    if select or meta:
        s["usermeta"] = {**({"select": select} if select else {}), **(meta or {})}
    return validate(s)


def q(field, title=None, **kw):
    return {"field": field, "type": "quantitative", **({"title": title} if title else {}), **kw}


def n(field, title=None, **kw):
    return {"field": field, "type": "nominal", **({"title": title} if title else {}), **kw}


# ---- builders -----------------------------------------------------------------------------


def coverage_grid(rows) -> dict:
    """Donor × modality: present, QC failed or missing (atlas browser)."""
    states = list(STATE_COLORS)
    return spec(rows, "Coverage: donors × modalities", select={"field": "donor", "kind": "donor"},
                mark={"type": "rect"},
                encoding={"x": n("modality", "Modality"), "y": n("donor", "Donor"),
                          "color": n("state", "State", scale={"domain": states, "range": [STATE_COLORS[s] for s in states]}),
                          "tooltip": [{"field": "donor"}, {"field": "modality"}, {"field": "datasets"}, {"field": "passed"}]})


def balance_bars(balance: dict, covariate: str) -> dict:
    """Counts of one categorical covariate per cohort (cohort builder)."""
    rows = [{"cohort": c, "level": k, "donors": v} for c, b in balance.items() for k, v in (b.get(covariate) or {}).items()]
    return spec(rows, f"Balance: {covariate.replace('_', ' ')}", mark={"type": "bar"},
                encoding={"x": n("level", covariate.replace("_", " ")), "y": q("donors", "Donors"),
                          "color": n("cohort", "Cohort", scale={"range": GROUP_COLORS}),
                          "tooltip": [{"field": "cohort"}, {"field": "level"}, {"field": "donors"}]})


def forest(rows, label="cell_type", title="Effects", estimate="estimate", low="ci_low", high="ci_high",
           xtitle="Estimate (95% CI)", select="cell_type") -> dict:
    """Estimates with intervals, one row per label; a reference line at 0."""
    rows = rows_of(rows)
    return spec(rows, title, select={"field": select, "kind": "cell_type"},
                layer=[{"mark": {"type": "rule"}, "encoding": {"x": q(low, xtitle), "x2": {"field": high},
                                                                 "y": n(label, label.replace("_", " "))}},
                       {"mark": {"type": "point", "filled": True},
                        "encoding": {"x": q(estimate, xtitle), "y": n(label),
                                     "color": n("significant", "Significant",
                                                scale={"domain": [True, False], "range": ["#d8603b", "#3b7dd8"]})
                                     if rows and "significant" in rows[0] else {"value": "#3b7dd8"},
                                     "tooltip": [{"field": label}, {"field": estimate}, {"field": low}, {"field": high}]
                                     + ([{"field": "q"}] if rows and "q" in rows[0] else [])}},
                       {"mark": {"type": "rule", "strokeDash": [4, 4]}, "encoding": {"x": {"datum": 0}}}])


def composition_bars(rows, title="Composition per donor") -> dict:
    """Stacked proportions per unit (donor), coloured by cell type (results)."""
    return spec(rows, title, select={"field": "unit", "kind": "donor"}, mark={"type": "bar"},
                encoding={"x": n("unit", "Donor"), "y": q("proportion", "Proportion", scale={"domain": [0, 1]}),
                          "color": n("cell_type", "Cell type", scale={"range": GROUP_COLORS}),
                          "tooltip": [{"field": "unit"}, {"field": "cell_type"}, {"field": "count"}, {"field": "proportion"}]})


def volcano(rows, title="Volcano") -> dict:
    """Estimate against −log10 p (results)."""
    rows = rows_of(rows)
    for r in rows:
        p = r.get("p")
        r["neg_log10_p"] = -math.log10(p) if isinstance(p, (int, float)) and p and p > 0 else None
    return spec(rows, title, select={"field": "cell_type", "kind": "cell_type"}, mark={"type": "point", "filled": True},
                encoding={"x": q("estimate", "Estimate"), "y": q("neg_log10_p", "−log10 p"),
                          "color": n("model", "Model", scale={"range": GROUP_COLORS}),
                          "tooltip": [{"field": "cell_type"}, {"field": "feature"}, {"field": "model"}, {"field": "p"}, {"field": "q"}]})


def strip(rows, value="mean", group="group", color=None, title="Donor values") -> dict:
    """One point per donor, by group; coloured by a covariate (results)."""
    enc = {"x": n(group, group.replace("_", " ")), "y": q(value, value.replace("_", " ")),
           "tooltip": [{"field": "unit"}, {"field": group}, {"field": value}]}
    if color:
        enc["color"] = n(color, color.replace("_", " "), scale={"range": GROUP_COLORS})
    return spec(rows, title, select={"field": "unit", "kind": "donor"}, mark={"type": "point", "filled": True}, encoding=enc)


def region_summary(rows, label="value", title="By region") -> dict:
    """One point per donor and region (UBERON), coloured by group."""
    enc = {"x": n("region_label", "region"), "y": q("value", label),
           "color": n("group", "group", scale={"range": GROUP_COLORS}),
           "tooltip": [{"field": "donor"}, {"field": "region"}, {"field": "group"}, {"field": "datasets"},
                       {"field": "units"}, {"field": "value"}]}
    return spec(rows, title, select={"field": "donor", "kind": "donor"}, mark={"type": "point", "filled": True},
                encoding=enc)


def concordance(rows, a, b, node, title=None) -> dict:
    """Donor proportions in two modalities, with the identity line (integration)."""
    rows = rows_of(rows)
    hi = max([max(r.get(a) or 0, r.get(b) or 0) for r in rows] + [0.0])
    return spec(rows, title or f"{node}: {a} vs {b}", select={"field": "donor", "kind": "donor"},
                layer=[{"mark": {"type": "point", "filled": True},
                        "encoding": {"x": q(a, a), "y": q(b, b), "tooltip": [{"field": "donor"}, {"field": a}, {"field": b}]}},
                       {"data": {"values": [{"ref": 0.0}, {"ref": hi}]}, "mark": {"type": "line", "strokeDash": [4, 4]},
                        "encoding": {"x": q("ref"), "y": q("ref")}}])


def bland_altman(rows, a, b, bias, low, high, node) -> dict:
    """Mean against difference, with bias and limits of agreement (integration)."""
    rows = rows_of(rows)
    for r in rows:
        if r.get(a) is not None and r.get(b) is not None:
            r["mean_ab"] = (r[a] + r[b]) / 2
            r["diff_ba"] = r[b] - r[a]
    rows = [r for r in rows if "mean_ab" in r]
    return spec(rows, f"{node}: Bland–Altman ({b} − {a})", select={"field": "donor", "kind": "donor"},
                layer=[{"mark": {"type": "point", "filled": True},
                        "encoding": {"x": q("mean_ab", "Mean of the two"), "y": q("diff_ba", f"{b} − {a}"),
                                     "tooltip": [{"field": "donor"}, {"field": "diff_ba"}]}},
                       {"mark": {"type": "rule"}, "encoding": {"y": {"datum": bias}}},
                       {"mark": {"type": "rule", "strokeDash": [4, 4]}, "encoding": {"y": {"datum": low}}},
                       {"mark": {"type": "rule", "strokeDash": [4, 4]}, "encoding": {"y": {"datum": high}}}])


def spatial(rows, kind="nominal", label="cell type", title="Cells") -> dict:
    """Cells (or bins of cells) at their positions in µm, coloured by a category or a value."""
    color = (q("value", label) if kind == "quantitative" else n("value", label))
    tooltip = [q("x", "x (µm)"), q("y", "y (µm)"), {**color}] + ([q("cells", "cells")] if rows and "cells" in rows[0]
                                                                  else [])
    return spec(rows, title, mark={"type": "circle", "size": 8}, width=420, height=420,
                encoding={"x": q("x", "x (µm)"), "y": q("y", "y (µm)", scale={"reverse": True}), "color": color,
                          "tooltip": tooltip})


def spot_map(rows, diameter, kind="nominal", label="cluster", image=None, title="Spots") -> dict:
    """Visium spots at their positions in µm, drawn at their true diameter, over the tissue image
    (E2.4). `image` is {"url", "extent_um": [x0, x1, y0, y1]} (from `/datasets/{id}/image`)."""
    color = q("value", label) if kind == "quantitative" else n("value", label)
    rows = rows_of(rows)
    pad = float(diameter)                                   # the view: the spots and a spot's width around them
    xs = [r["x"] for r in rows if r.get("x") is not None] or [0.0]
    ys = [r["y"] for r in rows if r.get("y") is not None] or [0.0]
    pos = {"x": q("x", "x (µm)", scale={"domain": [min(xs) - pad, max(xs) + pad]}),
           "y": q("y", "y (µm)", scale={"domain": [min(ys) - pad, max(ys) + pad], "reverse": True})}
    spots = {"mark": {"type": "circle", "opacity": 0.8},
             "encoding": {**pos, "color": color, "tooltip": [n("barcode"), q("x", "x (µm)"), q("y", "y (µm)"), {**color}]}}
    layers = [spots]
    if image:
        x0, x1, y0, y1 = image["extent_um"]
        layers.insert(0, {"data": {"values": [{"url": image["url"], "x0": x0, "x1": x1, "y0": y0, "y1": y1}]},
                          "mark": {"type": "image", "aspect": False},
                          "encoding": {"x": q("x0", "x (µm)"), "x2": {"field": "x1"},
                                       "y": q("y0", "y (µm)", scale={"reverse": True}), "y2": {"field": "y1"},
                                       "url": {"field": "url"}}})
    return spec(rows, title, select={"field": "barcode", "kind": "spot"}, width=480, height=480,
                meta={"spots": {"diameter": float(diameter)}, "aspect": "equal"}, layer=layers)


def embedding(rows, kind="nominal", label="cell type", basis="UMAP", title="Embedding") -> dict:
    """Cells (or bins of cells) in an embedding's first two dimensions (E2.1)."""
    color = q("value", label) if kind == "quantitative" else n("value", label)
    tooltip = [{**color}] + ([q("cells", "cells")] if rows and "cells" in rows[0] else [])
    sel = {"field": "ix", "kind": "bin"} if rows and "ix" in rows[0] else None
    return spec(rows, title, select=sel, mark={"type": "circle", "size": 6}, width=420, height=420,
                encoding={"x": q("x", f"{basis} 1"), "y": q("y", f"{basis} 2"), "color": color, "tooltip": tooltip})


def dotplot(rows, title="Dot plot") -> dict:
    """Genes × types: dot size = fraction of cells detecting the gene, colour = scaled mean (E2.2)."""
    return spec(rows, title, select={"field": "type", "kind": "cell_type"}, mark={"type": "circle"},
                encoding={"x": n("gene", "gene"), "y": n("type", "type"),
                          "size": q("fraction", "fraction detected", scale={"domain": [0, 1]}),
                          "color": q("scaled", "mean (scaled)"),
                          "tooltip": [n("gene"), n("type"), q("fraction"), q("mean", "mean log1p CP10k"),
                                      q("cells")]})


def heatmap(rows, column="type", value="scaled", title="Heat map") -> dict:
    """Genes × types (or donors): a coloured cell per pair (E2.2)."""
    return spec(rows, title, mark={"type": "rect"},
                encoding={"x": n(column, column), "y": n("gene", "gene"), "color": q(value, value),
                          "tooltip": [n("gene"), n(column), q(value)]})


def moran_bars(rows, title="Spatial autocorrelation") -> dict:
    """Moran's I per gene, highest first, with its expectation as a rule (E2.6); a bar selects
    its gene (drill-down to the spot map coloured by that gene)."""
    rows = sorted(rows_of(rows), key=lambda r: -(r.get("I") if r.get("I") is not None else -9))
    order = [r["gene"] for r in rows]
    exp = rows[0]["expected"] if rows else 0.0
    return spec(rows, title, select={"field": "gene", "kind": "gene"},
                layer=[{"mark": {"type": "bar"},
                        "encoding": {"x": q("I", "Moran's I"), "y": n("gene", "gene", sort=order),
                                     "color": q("z", "z", scale={"scheme": "blues"}),
                                     "tooltip": [n("gene"), q("I"), q("z"), q("p")]}},
                       {"mark": {"type": "rule", "strokeDash": [4, 4]}, "encoding": {"x": {"datum": exp}}}])


def enrichment_matrix(rows, title="Neighbourhood enrichment") -> dict:
    """From-type × to-type enrichment z between deconvolved types (E2.6); a cell selects its
    pair."""
    return spec(rows, title, select={"field": "pair", "kind": "pair"}, mark={"type": "rect"},
                encoding={"x": n("to", "to (neighbours)"), "y": n("from", "from"),
                          "color": q("z", "z", scale={"scheme": "redblue", "reverse": True, "domainMid": 0}),
                          "tooltip": [n("from"), n("to"), q("observed"), q("expected"), q("z")]})


def niche_composition(rows, title="Niche composition") -> dict:
    """Niches × types: each niche's mean composition (E3.8)."""
    return spec(rows, title, select={"field": "niche", "kind": "niche"}, mark={"type": "rect"},
                encoding={"x": n("type", "cell type"), "y": n("niche", "niche"),
                          "color": q("proportion", "mean proportion", scale={"domain": [0, 1]}),
                          "tooltip": [n("niche"), n("type"), q("proportion")]})


def niche_abundance(rows, niches=(), title="Niches per donor") -> dict:
    """Stacked niche proportions per donor (E3.8); a bar selects its donor (drill-down to the
    donor's datasets and their niche maps)."""
    enc_color = n("niche", "niche", scale={"domain": list(niches), "range": (GROUP_COLORS * 4)[:len(niches)]} if niches else
                  {"range": GROUP_COLORS})
    return spec(rows, title, select={"field": "donor", "kind": "donor"}, mark={"type": "bar"},
                encoding={"x": n("donor", "Donor"), "y": q("proportion", "Proportion of windows", scale={"domain": [0, 1]}),
                          "color": enc_color,
                          "tooltip": [n("donor"), n("niche"), q("proportion"), q("windows"), q("total")]})


def violin(v: dict, gene: str, tests=()) -> dict:
    """A gene per type × group: the cells' quartiles as boxes (rule min–max, bar q1–q3, tick at
    the median) and one dot per donor (its mean) on top: donors are the replicates (E2.2)."""
    boxes = [{**b, "where": f"{b['type']} · {b['group']}"} for b in v["boxes"]]
    donors = [{**d, "where": f"{d['type']} · {d['group']}"} for d in v["donors"]]
    title = f"{gene}: cells (boxes) and donor means (dots)"
    if tests:
        title += "\npseudobulk, donors as replicates: " + "; ".join(
            f"{t['type']}: log FC {t['estimate']:.2f}, p {t['p']:.2g}" if t.get("estimate") is not None
            and t.get("p") is not None else f"{t['type']}: not tested" for t in tests)
    y = "log1p CP10k"
    return spec([], title, select={"field": "donor", "kind": "donor"}, width=520, height=320, layer=[
        {"data": {"values": boxes}, "mark": {"type": "rule"},
         "encoding": {"x": n("where", "type · cohort"), "y": q("min", y), "y2": {"field": "max"}}},
        {"data": {"values": boxes}, "mark": {"type": "tick"},
         "encoding": {"x": n("where", "type · cohort"), "y": q("q1", y), "color": n("group", "cohort")}},
        {"data": {"values": boxes}, "mark": {"type": "tick"},
         "encoding": {"x": n("where", "type · cohort"), "y": q("q3", y), "color": n("group", "cohort")}},
        {"data": {"values": boxes}, "mark": {"type": "tick", "thickness": 3},
         "encoding": {"x": n("where", "type · cohort"), "y": q("median", y), "color": n("group", "cohort")}},
        {"data": {"values": donors}, "mark": {"type": "point", "filled": True},
         "encoding": {"x": n("where", "type · cohort"), "y": q("mean", y), "color": n("group", "cohort"),
                      "tooltip": [n("donor"), q("mean"), q("cells")]}}])


def histogram(d: dict) -> dict:
    """One QC metric's histogram, with the median ± 3 MAD bounds as rules (E2.3)."""
    rows = [{"mid": (h["from"] + h["to"]) / 2, "cells": h["cells"]} for h in d["histogram"]]
    return spec(rows, f"{d['metric']}: {d['outside_3mad']} of {d['cells']} cells outside median ± 3 MAD",
                width=380, height=220, layer=[
                    {"mark": {"type": "bar"}, "encoding": {"x": q("mid", d["metric"]), "y": q("cells", "cells")}},
                    {"data": {"values": [{"v": d["low"]}, {"v": d["high"]}]}, "mark": {"type": "rule", "strokeDash": [4, 4]},
                     "encoding": {"x": q("v")}}])


# ---- unsupervised analyses (E4.12) ----------------------------------------------------------


def stability(rows, title="Cluster stability") -> dict:
    """ARI per resolution, across Leiden seeds and with donors left out (one line and points per
    kind); a point selects its resolution."""
    rows = rows_of(rows)
    enc = {"x": q("resolution", "resolution"), "y": q("ari", "ARI", scale={"domain": [0, 1]}),
           "color": n("kind", "stability", scale={"range": GROUP_COLORS})}
    return spec(rows, title, select={"field": "resolution", "kind": "resolution"},
                layer=[{"mark": {"type": "line"}, "encoding": enc},
                       {"mark": {"type": "point", "filled": True},
                        "encoding": {**enc, "tooltip": [q("resolution"), n("kind"), q("ari"), q("clusters")]}}])


def markers(rows, title="Cluster markers") -> dict:
    """Clusters × marker genes, coloured by log2 fold change; a cell selects its cluster."""
    return spec(rows, title, select={"field": "cluster", "kind": "cluster"}, mark={"type": "rect"},
                encoding={"x": n("gene", "gene"), "y": n("cluster", "cluster"),
                          "color": q("log2_fold", "log2 fold", scale={"scheme": "redblue", "reverse": True,
                                                                     "domainMid": 0}),
                          "tooltip": [n("cluster"), n("gene"), q("log2_fold"), q("fraction_in")]})


def progression(rows, trajectory="", title=None) -> dict:
    """One point per donor: its mean pseudotime, by cohort (the donor, not the cell, is the unit);
    a point selects its donor."""
    return spec(rows, title or f"Mean pseudotime per donor ({trajectory})", select={"field": "donor", "kind": "donor"},
                mark={"type": "point", "filled": True},
                encoding={"x": n("cohort", "cohort"), "y": q("pseudotime", "mean pseudotime"),
                          "color": n("cohort", "cohort", scale={"range": GROUP_COLORS}),
                          "tooltip": [n("donor"), n("cohort"), q("pseudotime"), q("cells")]})


def along_pseudotime(rows, gene, trajectory="", title=None) -> dict:
    """A gene along pseudotime: one line per cohort (the mean of its donors per bin) over one
    point per donor and bin; a point selects its donor."""
    rows = rows_of(rows)
    donors = [r for r in rows if r.get("kind") == "donor"]
    means = [r for r in rows if r.get("kind") == "cohort"]
    color = n("cohort", "cohort", scale={"range": GROUP_COLORS})
    return spec(donors, title or f"{gene} along pseudotime ({trajectory})", select={"field": "donor", "kind": "donor"},
                layer=[{"mark": {"type": "point", "opacity": 0.35},
                        "encoding": {"x": q("pseudotime", "pseudotime (bin centre)"),
                                     "y": q("value", f"{gene}, mean log1p CP10k"), "color": color,
                                     "tooltip": [n("donor"), n("cohort"), q("pseudotime"), q("value"), q("cells")]}},
                       {"data": {"values": means}, "mark": {"type": "line", "strokeWidth": 2},
                        "encoding": {"x": q("pseudotime"), "y": q("value"), "color": color}}])


def correspondence(rows, title="Cluster correspondence") -> dict:
    """Protein clusters × RNA clusters, coloured by the combined link score (E4.9/E4.12)."""
    links = [k for k in ("markers", "labels", "cells") if rows and k in rows[0]]
    return spec(rows, title, mark="rect", width=360, height=300,
                encoding={"x": n("rna_cluster", "RNA cluster", sort=None),
                          "y": n("protein_cluster", "protein cluster", sort=None),
                          "color": q("score", "score", scale={"domain": [0, 1]}),
                          "tooltip": [n("protein_cluster", "protein"), n("rna_cluster", "RNA"),
                                      q("score", "score", format=".2f"),
                                      *[q(k, k, format=".2f") for k in links]]})
