"""Draw a plot specification (`plotspec`) with matplotlib, without Qt (task M7.0).

    fig = matplotlib.figure.Figure()
    drawn = draw(spec, fig)
    drawn.row(artist, index)        # the data row of a clicked mark (for drill-down)

The Qt widget (`metaatlas.gui.plotview`) wraps this; exports (SVG / PNG / PDF) and the
screenshot generator use it directly. Bars that share a category and have a colour field are
stacked, as in Vega-Lite. An image mark is drawn from its `data:` URL at its extent; with
`usermeta.spots` the circles are ellipses of that diameter in data units (true size).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .plotspec import GROUP_COLORS, validate

CMAP = "viridis"


@dataclass
class Drawn:
    ax: object
    hits: list = field(default_factory=list)       # (artist, rows aligned with the artist's items)
    select: dict | None = None

    def row(self, artist, index):
        for a, rows in self.hits:
            if a is artist and 0 <= index < len(rows):
                return rows[index]
        return None


def _enc_list(layer):
    return layer.get("encoding") or {}


def _categories(rows_list, enc_list, ch):
    """The order of a nominal axis: its `sort` list, else the order of first appearance."""
    order = []
    for rows, enc in zip(rows_list, enc_list, strict=True):
        e = enc.get(ch)
        if not e or "field" not in e or e.get("type") == "quantitative":
            continue
        if isinstance(e.get("sort"), list):
            for v in e["sort"]:
                if v not in order:
                    order.append(v)
        for r in rows:
            v = r.get(e["field"])
            if v is not None and v not in order:
                order.append(v)
    return order


def _title(enc_list, ch):
    for enc in enc_list:
        e = enc.get(ch)
        if e and "field" in e:
            return e.get("title", e["field"])
    return ""


# Vega colour schemes used by plotspec, as matplotlib colormaps
SCHEMES = {"blues": "Blues", "redblue": "RdBu", "viridis": "viridis", "greys": "Greys"}


class _Colors:
    def __init__(self, e, rows):
        self.e = e or {}
        self.field = self.e.get("field")
        self.const = self.e.get("value", "#3b7dd8")
        scale = self.e.get("scale") or {}
        self.quant = self.e.get("type") == "quantitative"
        if self.field and not self.quant:
            dom = scale.get("domain") or []
            for r in rows:
                v = r.get(self.field)
                if v not in dom:
                    dom = [*dom, v]
            rng = scale.get("range") or GROUP_COLORS
            if not scale.get("range") and len(dom) > len(GROUP_COLORS):     # many categories: tab20
                import matplotlib
                rng = [matplotlib.colors.to_hex(c) for c in matplotlib.colormaps["tab20"].colors]
            self.map = {v: rng[i % len(rng)] for i, v in enumerate(dom)}
        elif self.field:
            import matplotlib
            vals = np.array([r.get(self.field) for r in rows], dtype=float)
            lo, hi = (np.nanmin(vals), np.nanmax(vals)) if np.isfinite(vals).any() else (0.0, 1.0)
            mid = scale.get("domainMid")
            if mid is not None:                       # diverging: symmetric about the midpoint
                m = max(abs(lo - mid), abs(hi - mid)) or 1.0
                lo, hi = mid - m, mid + m
            self.norm = matplotlib.colors.Normalize(lo, hi if hi > lo else lo + 1)
            name = SCHEMES.get(scale.get("scheme"), CMAP)
            self.cmap = matplotlib.colormaps[name + ("_r" if scale.get("reverse") else "")]

    def of(self, r):
        if not self.field:
            return self.const
        v = r.get(self.field)
        if self.quant:
            return self.cmap(self.norm(v)) if v is not None else "#cccccc"
        return self.map.get(v, "#cccccc")

    def legend(self):
        if self.field and not self.quant:
            return [(str(k), c) for k, c in self.map.items()]
        return []


def image_array(url: str):
    """The pixels of a `data:image/...;base64,` URL (an RGB(A) array)."""
    import base64
    import io

    from PIL import Image
    if not url.startswith("data:") or ";base64," not in url:
        raise ValueError("an image mark's url must be a data: URL with base64 content")
    with Image.open(io.BytesIO(base64.b64decode(url.split(";base64,", 1)[1]))) as im:
        return np.asarray(im.convert("RGB"))


def draw(spec: dict, fig) -> Drawn:
    validate(spec)
    fig.clear()
    ax = fig.add_subplot(111)
    top = spec.get("data", {}).get("values", [])
    layers = spec.get("layer") or [spec]
    rows_list = [(lay.get("data") or {}).get("values", top) if lay is not spec else top for lay in layers]
    enc_list = [_enc_list(lay) for lay in layers]
    xcats = _categories(rows_list, enc_list, "x")
    ycats = _categories(rows_list, enc_list, "y")
    meta = spec.get("usermeta") or {}
    drawn = Drawn(ax, select=meta.get("select"))
    true_size = (meta.get("spots") or {}).get("diameter")
    legend = {}
    quant_colors = None

    def pos(e, r, cats):
        if e is None:
            return None
        if "datum" in e:
            return e["datum"]
        v = r.get(e["field"])
        if e.get("type") in ("nominal", "ordinal"):
            return cats.index(v) if v in cats else None
        return v

    for layer, rows, enc in zip(layers, rows_list, enc_list, strict=True):
        mark = layer.get("mark")
        mt = mark if isinstance(mark, str) else mark.get("type")
        mopt = {} if isinstance(mark, str) else mark
        dash = (0, tuple(mopt["strokeDash"])) if mopt.get("strokeDash") else "solid"
        ex, ey = enc.get("x"), enc.get("y")
        colors = _Colors(enc.get("color"), rows)
        if colors.field and colors.quant:
            quant_colors = colors
        for k, c in colors.legend():
            legend.setdefault(k, c)
        if mt in ("point", "circle", "tick", "text", "line"):
            pts = [(pos(ex, r, xcats) if ex else 0, pos(ey, r, ycats) if ey else 0, r) for r in rows]
            pts = [p for p in pts if p[0] is not None and p[1] is not None]
            if not pts:
                continue
            xs, ys = np.array([p[0] for p in pts], float), np.array([p[1] for p in pts], float)
            prow = [p[2] for p in pts]
            if mt == "line":       # as Vega-Lite: a nominal colour field draws one line per value
                field = colors.field if colors.field and not colors.quant else None
                keys = sorted({str(r.get(field)) for r in prow}) if field else [None]
                for key in keys:
                    m = np.array([field is None or str(r.get(field)) == key for r in prow])
                    order = np.argsort(xs[m])
                    first = prow[int(np.flatnonzero(m)[0])]
                    ax.plot(xs[m][order], ys[m][order], color=colors.of(first) if colors.field else colors.const,
                            linestyle=dash, linewidth=mopt.get("strokeWidth", 1))
                continue
            if mt == "text":
                tf = (enc.get("text") or {}).get("field")
                for x, y, r in pts:
                    ax.annotate(str(r.get(tf, "")), (x, y), fontsize=8)
                continue
            # a tick across a nominal x axis is horizontal (a box's quartiles), else vertical
            marker = ("_" if ex and ex.get("type") in ("nominal", "ordinal") else "|") if mt == "tick" else "o"
            es_ = enc.get("size")
            if es_ and es_.get("field") and mt != "tick":       # dot size from a value (e.g. a dot plot's fraction)
                sv = np.array([r.get(es_["field"]) if r.get(es_["field"]) is not None else np.nan for r in prow], float)
                dom = (es_.get("scale") or {}).get("domain") or [np.nanmin(sv), np.nanmax(sv)]
                span = (dom[1] - dom[0]) or 1.0
                sizes = 8 + 180 * np.clip((np.nan_to_num(sv, nan=dom[0]) - dom[0]) / span, 0, 1)
            else:
                sizes = mopt.get("size", 36) if mt != "tick" else (60 * mopt.get("thickness", 1) + 140)
            if true_size and mt == "circle":                  # spots at their true diameter, in data units
                from matplotlib.collections import EllipseCollection
                art = EllipseCollection(true_size, true_size, 0.0, units="xy", offsets=np.column_stack([xs, ys]),
                                        offset_transform=ax.transData, facecolors=[colors.of(r) for r in prow],
                                        alpha=mopt.get("opacity"), edgecolors="none", picker=True, zorder=3)
                ax.add_collection(art)
                ax.update_datalim(np.column_stack([np.r_[xs - true_size / 2, xs + true_size / 2],
                                                   np.r_[ys - true_size / 2, ys + true_size / 2]]))
                ax.autoscale_view()
                drawn.hits.append((art, prow))
                continue
            art = ax.scatter(xs, ys, c=[colors.of(r) for r in prow], s=sizes, marker=marker,
                             linewidths=mopt.get("thickness", 1.5) if mt == "tick" else None,
                             picker=True, pickradius=5, zorder=3, edgecolors="none" if mt != "tick" else None)
            drawn.hits.append((art, prow))
        elif mt == "bar":
            vertical = not (ey and ey.get("type") in ("nominal", "ordinal") and ex and ex.get("type") == "quantitative")
            cat_e, val_e, cats = (ex, ey, xcats) if vertical else (ey, ex, ycats)
            base = {}
            for r in rows:
                c = pos(cat_e, r, cats)
                v = r.get(val_e["field"]) if val_e and "field" in val_e else None
                if c is None or v is None:
                    continue
                b0 = base.get(c, 0.0) if colors.field else 0.0
                if vertical:
                    art = ax.bar(c, v, bottom=b0, color=colors.of(r), width=0.8, picker=True)
                else:
                    art = ax.barh(c, v, left=b0, color=colors.of(r), height=0.8, picker=True)
                base[c] = b0 + v
                drawn.hits.append((art.patches[0], [r]))
        elif mt == "rect":
            from matplotlib.collections import PatchCollection
            from matplotlib.patches import Rectangle
            patches, prow, fc = [], [], []
            for r in rows:
                x, y = pos(ex, r, xcats), pos(ey, r, ycats)
                if x is None or y is None:
                    continue
                patches.append(Rectangle((x - 0.5, y - 0.5), 1, 1))
                prow.append(r)
                fc.append(colors.of(r))
            if patches:
                coll = PatchCollection(patches, facecolors=fc, edgecolors="white", linewidths=0.5, picker=True)
                ax.add_collection(coll)
                drawn.hits.append((coll, prow))
                ax.set_xlim(-0.5, max(len(xcats), 1) - 0.5)
                ax.set_ylim(max(len(ycats), 1) - 0.5, -0.5)
        elif mt == "image":
            for r in rows:
                x0, x1 = r.get(ex["field"]), r.get(enc["x2"]["field"])
                y0, y1 = r.get(ey["field"]), r.get(enc["y2"]["field"])
                # row 0 of the image at y0: upper origin, with the extent's top at y0
                ax.imshow(image_array(r.get(enc["url"]["field"])), extent=(x0, x1, y1, y0), origin="upper",
                          zorder=1, interpolation="antialiased")
        elif mt == "rule":
            ex2, ey2 = enc.get("x2"), enc.get("y2")
            col = colors.const
            if ex and "datum" in ex and not ey:
                ax.axvline(ex["datum"], color="#888888", linestyle=dash, linewidth=1)
            elif ey and "datum" in ey and not ex:
                ax.axhline(ey["datum"], color="#888888", linestyle=dash, linewidth=1)
            elif ex2 and ey:
                for r in rows:
                    y, x1, x2 = pos(ey, r, ycats), r.get(ex.get("field")), r.get(ex2.get("field"))
                    if None not in (y, x1, x2):
                        ax.plot([x1, x2], [y, y], color=col, linestyle=dash, linewidth=1.2, zorder=2)
            elif ey2 and ex:
                for r in rows:
                    x, y1, y2 = pos(ex, r, xcats), r.get(ey.get("field")), r.get(ey2.get("field"))
                    if None not in (x, y1, y2):
                        ax.plot([x, x], [y1, y2], color=col, linestyle=dash, linewidth=1.2, zorder=2)
    if xcats:
        ax.set_xticks(range(len(xcats)), [str(c) for c in xcats], rotation=45 if len(xcats) > 4 else 0,
                      ha="right" if len(xcats) > 4 else "center", fontsize=8)
    if ycats:
        ax.set_yticks(range(len(ycats)), [str(c) for c in ycats], fontsize=8)
        if not any((lay.get("mark") if isinstance(lay.get("mark"), str) else lay.get("mark", {}).get("type")) == "rect"
                   for lay in layers):
            ax.set_ylim(len(ycats) - 0.5, -0.5)
    ax.set_xlabel(_title(enc_list, "x"))
    ax.set_ylabel(_title(enc_list, "y"))
    if spec.get("title"):
        ax.set_title(spec["title"], fontsize=10)
    if legend:
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(color=c, label=k) for k, c in legend.items()], fontsize=7, loc="upper left",
                  bbox_to_anchor=(1.01, 1.0), borderaxespad=0, frameon=False, title=_title(enc_list, "color") or None,
                  title_fontsize=7)
    if quant_colors is not None:                           # a colour scale for a value (e.g. a gene's counts)
        import matplotlib
        sm = matplotlib.cm.ScalarMappable(norm=quant_colors.norm, cmap=quant_colors.cmap)
        cb = fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.02)
        cb.set_label(quant_colors.e.get("title") or quant_colors.field, fontsize=7)
        cb.ax.tick_params(labelsize=7)
    for sc in ("x", "y"):
        quant = [enc.get(sc) for enc in enc_list if enc.get(sc) and enc.get(sc).get("type") == "quantitative"]
        e = next((x for x in quant if (x.get("scale") or {}).get("domain")), quant[0] if quant else None)
        if e and (e.get("scale") or {}).get("domain"):
            getattr(ax, f"set_{sc}lim")(*e["scale"]["domain"])
        if any((x.get("scale") or {}).get("reverse") for x in quant):        # image coordinates: y grows downwards
            lo, hi = sorted(getattr(ax, f"get_{sc}lim")())
            getattr(ax, f"set_{sc}lim")(hi, lo)
    if meta.get("aspect") == "equal":
        ax.set_aspect("equal", adjustable="box")
    fig.tight_layout()
    return drawn


def save(spec: dict, path, size=(7, 4.5), dpi=150):
    """Write a specification as SVG, PNG or PDF (by the file's suffix)."""
    from matplotlib.figure import Figure
    fig = Figure(figsize=size)
    draw(spec, fig)
    fig.savefig(path, dpi=dpi)
    return path
