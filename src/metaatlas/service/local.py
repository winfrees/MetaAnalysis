"""`LocalService`: the service interface in-process, on a catalogue and its store (M7.0).

Long tasks (running an experiment or an integration) are jobs: `start_*` returns a job id at
once and the work runs in a thread with its own catalogue connection; `job(id)` reports its
state and result. A REST server uses the same jobs.
"""
from __future__ import annotations

import json
import threading
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from .. import __version__
from ..catalog import Catalog, CatalogError
from ..ontology import Ontologies
from . import API_VERSION, ServiceError, endpoint, jsonable

DATASET_COLUMNS = ["id", "donor", "specimen", "region", "region.uberon", "modality", "qc", "batch.site",
                   "batch.run", "donor.sex", "donor.age_band", "donor.diagnosis", "cohorts"]


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _read_csv(path) -> list[dict]:
    p = Path(path)
    if not (p.exists() and p.stat().st_size):
        return []
    try:
        return jsonable(pd.read_csv(p))
    except pd.errors.EmptyDataError:        # an empty table written as a bare newline
        return []


class LocalService:
    """The atlas service on a catalogue (a store folder or a database URL with a store folder)."""

    def __init__(self, catalog: Catalog):
        self.catalog = catalog
        self._jobs: dict[str, dict] = {}
        self._lock = threading.Lock()
        self._onto = Ontologies()

    @classmethod
    def open(cls, store, store_dir=None) -> LocalService:
        return cls(Catalog.open(store, store_dir=store_dir))

    def close(self):
        self.catalog.close()

    # ---- general ------------------------------------------------------------------------

    @endpoint("GET", "/info", "shell")
    def info(self) -> dict:
        """The service: versions, atlases, releases and record counts."""
        return jsonable({"api": API_VERSION, "metaatlas": __version__, "atlases": self.catalog.atlases(),
                         "releases": self.releases(), "counts": self.catalog.counts()})

    @endpoint("GET", "/releases", "shell")
    def releases(self) -> list[dict]:
        """Frozen releases, newest last."""
        out = []
        for r in self.catalog.releases():
            out.append({"tag": r.tag, "atlas": r.atlas, "frozen_at": r.frozen_at.isoformat() if r.frozen_at else None,
                        "note": r.note, "catalogue_hash": r.catalogue_hash})
        return jsonable(out)

    def _release(self, release):
        if release:
            try:
                self.catalog.release(release)
            except CatalogError as e:
                raise ServiceError(str(e), 404) from e
        return release or None

    # ---- atlas --------------------------------------------------------------------------

    @endpoint("GET", "/tree", "atlas")
    def tree(self, release: str | None = None) -> dict:
        """Atlas, cohorts, donors, specimens, regions and datasets, for the atlas browser."""
        rel = self._release(release)
        view = self.catalog.datasets(release=rel)
        ds = view.reindex(columns=DATASET_COLUMNS) if len(view) else pd.DataFrame(columns=DATASET_COLUMNS)
        return jsonable({
            "release": rel,
            "atlases": self.catalog.atlases(),
            "cohorts": [{k: c.get(k) for k in ("id", "name", "description", "query")} | {
                "donors": self.catalog.cohort_donors(c["id"], release=rel)} for c in self.catalog.records("cohort", release=rel)],
            "donors": [{k: d.get(k) for k in ("id", "site", "sex", "age_band", "diagnosis", "cohorts")}
                       for d in self.catalog.records("donor", release=rel)],
            "specimens": [{k: s.get(k) for k in ("id", "donor", "type", "preservation")}
                          for s in self.catalog.records("specimen", release=rel)],
            "regions": [{k: r.get(k) for k in ("id", "specimen", "uberon")} | {
                "label": self._onto.label("UBERON", r.get("uberon"))} for r in self.catalog.records("region", release=rel)],
            "datasets": ds,
        })

    @endpoint("GET", "/coverage", "atlas")
    def coverage(self, release: str | None = None) -> list[dict]:
        """Donor × modality: datasets, how many passed QC, and the state (present, qc-failed, missing)."""
        rel = self._release(release)
        view = self.catalog.datasets(release=rel)
        donors = [d["id"] for d in self.catalog.records("donor", release=rel)]
        mods = sorted(view["modality"].dropna().unique()) if len(view) else []
        rows = []
        for d in donors:
            mine = view[view["donor"] == d] if len(view) else view
            for m in mods:
                part = mine[mine["modality"] == m]
                n, ok = len(part), int((part["qc"] == "passed").sum()) if len(part) else 0
                state = "missing" if n == 0 else ("present" if ok else "qc-failed")
                rows.append({"donor": d, "modality": m, "datasets": n, "passed": ok, "state": state})
        return rows

    # ---- cohorts ------------------------------------------------------------------------

    @endpoint("GET", "/cohorts", "cohorts")
    def cohorts(self, release: str | None = None) -> list[dict]:
        """Cohorts with their definition (static list and/or query) and size."""
        rel = self._release(release)
        out = []
        for c in self.catalog.records("cohort", release=rel):
            members = self.catalog.cohort_donors(c["id"], release=rel)
            out.append({"id": c["id"], "name": c.get("name"), "description": c.get("description"),
                        "query": c.get("query"), "static": c.get("donors") or [], "size": len(members)})
        return jsonable(out)

    @endpoint("POST", "/cohorts/preview", "cohorts")
    def cohort_preview(self, body: dict) -> dict:
        """A cohort being built: its members and their covariate balance.

        body: {query?: "donor query", donors?: [ids], release?}. Members are the union."""
        from ..catalog.query import QueryError, evaluate
        rel = self._release(body.get("release"))
        donors = self.catalog.table("donor", release=rel)
        members = set(body.get("donors") or [])
        unknown = sorted(members - set(donors["id"])) if len(donors) else sorted(members)
        if body.get("query"):
            try:
                members |= set(donors.loc[evaluate(donors, body["query"]), "id"])
            except QueryError as e:
                raise ServiceError(f"query: {e}") from e
        sub = donors[donors["id"].isin(members)] if len(donors) else donors
        return jsonable({"donors": sorted(sub["id"]) if len(sub) else [], "unknown": unknown,
                         "size": len(sub), "balance": _balance(sub)})

    @endpoint("GET", "/cohorts/balance", "cohorts")
    def cohort_balance(self, cohort: list[str], release: str | None = None) -> dict:
        """Covariate balance of existing cohorts side by side (sex, age band, site, numeric covariates)."""
        rel = self._release(release)
        donors = self.catalog.table("donor", release=rel)
        out = {}
        for c in cohort:
            try:
                ids = self.catalog.cohort_donors(c, release=rel)
            except CatalogError as e:
                raise ServiceError(str(e), 404) from e
            out[c] = _balance(donors[donors["id"].isin(ids)]) | {"size": len(ids)}
        return jsonable(out)

    # ---- datasets -----------------------------------------------------------------------

    @endpoint("GET", "/datasets", "datasets")
    def datasets(self, where: str | None = None, cohort: list[str] | None = None, release: str | None = None) -> list[dict]:
        """Datasets with their donor, specimen, region, modality, QC and site; filtered by a query and cohorts."""
        from ..catalog.query import QueryError
        rel = self._release(release)
        try:
            view = self.catalog.datasets(where=where, cohorts=cohort or None, release=rel)
        except QueryError as e:
            raise ServiceError(f"where: {e}") from e
        return jsonable(view.reindex(columns=DATASET_COLUMNS)) if len(view) else []

    @endpoint("GET", "/datasets/{dataset}", "datasets")
    def dataset(self, dataset: str, release: str | None = None) -> dict:
        """One dataset: its record, donor, specimen, region, files, channels, object table and results."""
        rel = self._release(release)
        view = self.catalog.datasets(release=rel)
        row = view[view["id"] == dataset] if len(view) else view
        if row.empty:
            raise ServiceError(f"no dataset {dataset!r}", 404)
        r = row.iloc[0].to_dict()
        reagents = {x["id"]: x for x in self.catalog.records("reagent", release=rel)}
        channels = []
        for ch in sorted((c for c in self.catalog.records("channel", release=rel) if c["dataset"] == dataset),
                         key=lambda c: int(c.get("index") or 0)):
            rg = reagents.get(ch.get("reagent")) or {}
            channels.append({k: ch.get(k) for k in ("index", "name", "reagent", "target_hgnc", "fluorophore")} | {
                "rrid": rg.get("rrid"), "clone": rg.get("clone"), "reagent_name": rg.get("name")})
        files = [{k: f.get(k) for k in ("path", "role", "format", "sha256", "size")}
                 for f in self.catalog.records("file", release=rel) if f["dataset"] == dataset]
        obj = None
        if self.catalog.store_dir:
            from ..objects import ObjectStore
            meta = ObjectStore.of(self.catalog).meta(dataset)
            if meta:
                obj = {k: meta.get(k) for k in ("adapter", "rows", "features", "written", "notes", "napari", "labels")}
        record = {k: v for k, v in r.items() if not k.startswith("_")}
        return jsonable({"id": dataset, "record": record, "channels": channels, "files": files, "objects": obj,
                         "results": self._results_for(dataset)})

    @endpoint("GET", "/datasets/{dataset}/objects", "datasets")
    def dataset_objects(self, dataset: str, limit: int = 200) -> dict:
        """A dataset's object table: cell type counts, its columns and the first rows."""
        from ..io import AdapterError
        from ..objects import ObjectStore
        if not self.catalog.store_dir:
            raise ServiceError("this catalogue has no store folder for object tables")
        try:
            t = ObjectStore.of(self.catalog).read(dataset)
        except AdapterError as e:
            raise ServiceError(str(e), 404) from e
        types = t["cell_type"].fillna("(none)").value_counts().rename_axis("cell_type").reset_index(name="objects") \
            if "cell_type" in t.columns else pd.DataFrame(columns=["cell_type", "objects"])
        return jsonable({"rows": len(t), "columns": list(t.columns), "cell_types": types,
                         "head": t.head(max(0, min(int(limit), 5000)))})

    # ---- Xenium and other count data (E1.8) -------------------------------------------------

    def _xenium_bundle(self, dataset, release=None):
        from ..catalog.manifest import uri_to_path
        rel = self._release(release)
        f = next((f for f in self.catalog.records("file", release=rel)
                  if f["dataset"] == dataset and f.get("format") == "xenium"), None)
        if f is None:
            if not any(d["id"] == dataset for d in self.catalog.records("dataset", release=rel)):
                raise ServiceError(f"no dataset {dataset!r}", 404)
            raise ServiceError(f"{dataset} has no Xenium bundle: QC is shown for Xenium datasets", 404)
        return uri_to_path(f["uri"]), f

    @endpoint("GET", "/datasets/{dataset}/qc", "datasets")
    def dataset_qc(self, dataset: str, release: str | None = None) -> dict:
        """A dataset's QC. Xenium: the metrics, their limits, passed or failed with the reasons, and the bundle summary. Single-cell: each QC column's histogram, median and cells outside median ± 3 MAD."""
        from ..io import AdapterError
        from ..io.xenium import DEFAULT_LIMITS, qc
        rel = self._release(release)
        if not any(f["dataset"] == dataset and f.get("format") == "xenium"
                   for f in self.catalog.records("file", release=rel)):
            return self._cell_qc(dataset, rel)
        path, f = self._xenium_bundle(dataset, release)
        try:
            q = qc(path)
        except (AdapterError, OSError) as e:
            raise ServiceError(f"{dataset}: the bundle cannot be read ({e})", 404) from e
        limit_of = {"cells": "min_cells", "median_transcripts_per_cell": "min_median_transcripts_per_cell",
                    "negative_control_probe_rate": "max_negative_control_probe_rate",
                    "negative_control_codeword_rate": "max_negative_control_codeword_rate",
                    "median_gene_fdr": "max_median_gene_fdr", "assigned_fraction": "min_assigned_fraction",
                    "high_quality_fraction": "min_high_quality_fraction"}
        rows = []
        for k, v in q["metrics"].items():
            lim = limit_of.get(k)
            bound = q["limits"].get(lim, DEFAULT_LIMITS.get(lim)) if lim else None
            ok = None
            if lim and v is not None and v == v:
                ok = v >= bound if lim.startswith("min_") else v <= bound
            rows.append({"metric": k, "value": v, "limit": (">= " if lim and lim.startswith("min_") else "<= ")
                         + str(bound) if lim else "", "passed": ok})
        return jsonable({"dataset": dataset, "qc": q["qc"], "reasons": q["reasons"], "metrics": rows,
                         "layout": q.get("layout"), "software": q.get("software"),
                         "pixel_size_um": q.get("pixel_size_um"), "summary": f.get("xenium")})

    def _cell_qc(self, dataset, rel):
        """QC of a single-cell dataset: each QC column's histogram, median and cells outside
        median ± 3 MAD (E2.3)."""
        from .. import views
        from ..gui import plotspec
        if not any(d["id"] == dataset for d in self.catalog.records("dataset", release=rel)):
            raise ServiceError(f"no dataset {dataset!r}", 404)
        t = self._objects(dataset)
        dist = views.qc_distributions(t)
        if not dist:
            raise ServiceError(f"{dataset} has no QC columns (Xenium bundles or single-cell QC metrics)", 404)
        return jsonable({"dataset": dataset, "kind": "cells", "qc": None, "reasons": [], "distributions": dist,
                         "metrics": [{"metric": d["metric"], "value": d["median"],
                                      "limit": f"median; {d['outside_3mad']} cells outside 3 MAD", "passed": None}
                                     for d in dist],
                         "specs": {d["metric"]: plotspec.histogram(d) for d in dist}})

    def _expression(self):
        from ..expression import ExpressionStore
        if not self.catalog.store_dir:
            raise ServiceError("this catalogue has no store folder")
        return ExpressionStore.of(self.catalog)

    @endpoint("GET", "/datasets/{dataset}/genes", "datasets")
    def dataset_genes(self, dataset: str, q: str | None = None, limit: int = 50) -> dict:
        """The genes a dataset measures (from the expression store), those starting with `q` first, then containing it."""
        es = self._expression()
        if not es.has(dataset):
            raise ServiceError(f"{dataset} has no counts in the expression store", 404)
        genes = sorted(es.measured(dataset))
        if q:
            ql = q.lower()
            genes = [g for g in genes if g.lower().startswith(ql)] + [g for g in genes if ql in g.lower()
                                                                     and not g.lower().startswith(ql)]
        return {"dataset": dataset, "total": len(es.measured(dataset)), "genes": genes[:max(1, min(int(limit), 1000))]}

    def _objects(self, dataset):
        from ..io import AdapterError
        from ..objects import ObjectStore
        if not self.catalog.store_dir:
            raise ServiceError("this catalogue has no store folder for object tables")
        try:
            return ObjectStore.of(self.catalog).read(dataset)
        except AdapterError as e:
            raise ServiceError(str(e), 404) from e

    def _colour(self, dataset, t, color):
        """(values, kind, label) per object for `color`: an object table column, or `gene:<symbol>`
        (counts from the expression store, never 0 for a gene off the dataset's panel), or
        `deconv:<method>@<reference>:<type>` (a spot's deconvolved proportion; `:dominant`
        for its largest type; spots without a row have none, E2.5)."""
        import numpy as np
        if color.startswith("deconv:"):
            return self._deconv_colour(dataset, t, color)
        if color.startswith("gene:"):
            gene = color[5:]
            es = self._expression()
            if not es.has(dataset):
                raise ServiceError(f"{dataset} has no counts in the expression store", 404)
            if gene not in es.measured(dataset):
                raise ServiceError(f"{dataset} does not measure {gene!r} (not on its panel)", 404)
            if len(es.cell_ids(dataset)) != len(t):
                raise ServiceError(f"{dataset}: the object table and the expression store disagree on the cells; "
                                   "ingest it again", 409)
            return es.genes(dataset, [gene])[gene].to_numpy(float), "quantitative", f"{gene} counts"
        if color not in t.columns:
            raise ServiceError(f"{dataset}: the object table has no column {color!r}", 404)
        col = t[color]
        if col.dtype.kind in "biuf":
            return col.to_numpy(float), "quantitative", color
        return np.asarray(col.fillna("(none)").astype(str)), "nominal", color

    def _deconv_colour(self, dataset, t, color):
        import numpy as np

        from ..deconvolution import DeconvolutionError, DeconvolutionStore
        k, _, col = color[len("deconv:"):].rpartition(":")
        if not k or not col:
            raise ServiceError(f"{color!r}: deconv:<method>@<reference>:<type or dominant>")
        try:
            p = DeconvolutionStore.of(self.catalog).proportions(dataset, k).set_index("barcode")
        except DeconvolutionError as e:
            raise ServiceError(str(e), 404) from e
        bc = (t["spots: barcode"] if "spots: barcode" in t.columns else t["object_id"]).astype(str)
        if col == "dominant":
            dom = p.idxmax(axis=1)
            return np.asarray([dom.get(b, "(no row)") for b in bc], dtype=object), "nominal", f"{k}: dominant type"
        if col not in p.columns:
            raise ServiceError(f"{dataset}: {k} has no type {col!r} (it has {', '.join(p.columns)})", 404)
        return p[col].reindex(bc).to_numpy(float), "quantitative", f"{k}: {col} proportion"

    @endpoint("GET", "/datasets/{dataset}/spatial", "datasets")
    def dataset_spatial(self, dataset: str, color: str = "cell_type", max_points: int = 20000,
                        bins: int = 120) -> dict:
        """Cells at their positions (µm), coloured by an object table column (default the cell type) or by a gene's counts (`gene:LRP2`). Above `max_points` cells the cells are binned on a square grid: each bin gives its cells and the mean value (or the most common type). Includes the plot specification."""
        from .. import views
        from ..gui import plotspec
        t = self._objects(dataset)
        if not {"centroid_x_um", "centroid_y_um"} <= set(t.columns) or t["centroid_x_um"].isna().all():
            raise ServiceError(f"{dataset}: the object table has no positions", 404)
        v, kind, label = self._colour(dataset, t, color)
        rows, mode, _ = views.points_or_bins(t["centroid_x_um"], t["centroid_y_um"], v, kind, max_points, bins)
        if mode != "points":
            mode += " µm"
        spec = plotspec.spatial(rows, kind, label, f"{dataset}: {label}" + ("" if mode == "points" else f" ({mode})"))
        return jsonable({"dataset": dataset, "color": color, "kind": kind, "mode": mode, "cells": int(len(t)),
                         "rows": rows, "spec": spec})

    # ---- Visium (E2.4) ----------------------------------------------------------------------

    def _visium(self, dataset):
        """The Visium geometry kept with a dataset's object table (`io.visium.geometry`)."""
        from ..objects import ObjectStore
        if not self.catalog.store_dir:
            raise ServiceError("this catalogue has no store folder for object tables")
        meta = ObjectStore.of(self.catalog).meta(dataset)
        if not meta:
            if not any(d["id"] == dataset for d in self.catalog.records("dataset")):
                raise ServiceError(f"no dataset {dataset!r}", 404)
            raise ServiceError(f"{dataset} has no object table: ingest it first", 404)
        nap = meta.get("napari")
        geo = nap.get("visium") if isinstance(nap, dict) else None
        if not geo:
            raise ServiceError(f"{dataset} is not a Visium dataset (no spot geometry)", 404)
        return geo

    @endpoint("GET", "/datasets/{dataset}/image", "datasets")
    def dataset_image(self, dataset: str, res: str = "lowres", x0: float | None = None, x1: float | None = None,
                      y0: float | None = None, y1: float | None = None, max_px: int = 2048) -> dict:
        """A Visium dataset's tissue image (`lowres` or `hires`) as a PNG `data:` URL, with its extent in µm. A tile: `x0`–`x1`, `y0`–`y1` in µm crop it; it is downsampled to at most `max_px` pixels a side."""
        import base64
        import io

        from PIL import Image
        geo = self._visium(dataset)
        im = (geo.get("images") or {}).get(res)
        if not im:
            raise ServiceError(f"{dataset} has no {res!r} image (it has {sorted(geo.get('images') or {})})", 404)
        u = float(im["um_per_px"])
        W, H = int(im["width"]), int(im["height"])
        # pixel i has its centre at i·u, so it covers (i - ½)·u to (i + ½)·u
        box = [0 if x0 is None else x0 / u + 0.5, 0 if y0 is None else y0 / u + 0.5,
               W if x1 is None else x1 / u + 0.5, H if y1 is None else y1 / u + 0.5]
        px = [int(max(0, min(W, round(box[0])))), int(max(0, min(H, round(box[1])))),
              int(max(0, min(W, round(box[2])))), int(max(0, min(H, round(box[3]))))]
        if px[2] <= px[0] or px[3] <= px[1]:
            raise ServiceError(f"{dataset}: the tile is outside the image (0–{W * u:.0f} × 0–{H * u:.0f} µm)", 400)
        try:
            with Image.open(im["path"]) as img:
                tile = img.convert("RGB").crop(tuple(px))
        except OSError as e:
            raise ServiceError(f"{dataset}: the image cannot be read ({e})", 404) from e
        side = max(16, min(int(max_px), 8192))
        if max(tile.size) > side:
            f = side / max(tile.size)
            tile = tile.resize((max(1, round(tile.size[0] * f)), max(1, round(tile.size[1] * f))), Image.LANCZOS)
        buf = io.BytesIO()
        tile.save(buf, format="PNG", optimize=True)
        extent = [(px[0] - 0.5) * u, (px[2] - 0.5) * u, (px[1] - 0.5) * u, (px[3] - 0.5) * u]
        return jsonable({"dataset": dataset, "res": res, "url": "data:image/png;base64,"
                         + base64.b64encode(buf.getvalue()).decode("ascii"), "extent_um": extent,
                         "width": tile.size[0], "height": tile.size[1],
                         "um_per_px": (extent[1] - extent[0]) / tile.size[0], "source_um_per_px": u})

    @endpoint("GET", "/datasets/{dataset}/spots", "datasets")
    def dataset_spots(self, dataset: str, color: str = "cell_type", res: str = "lowres") -> dict:
        """A Visium dataset's spot map: every spot at its centre (µm) with its true diameter, coloured by an object table column (default the Space Ranger cluster), a gene's counts (`gene:HAVCR1`) or a deconvolved proportion (`deconv:rctd@atlas-snrna@1:PT`, or `:dominant`), with the method named, over its tissue image (`res` lowres or hires; `none` for no image). Includes the plot specification."""
        from ..gui import plotspec
        geo = self._visium(dataset)
        t = self._objects(dataset)
        v, kind, label = self._colour(dataset, t, color)
        if color == "cell_type":
            label = "cluster"                                # Visium clusters are tissue domains, not cell types
        bc = t["spots: barcode"] if "spots: barcode" in t.columns else t["object_id"]
        rows = [{"barcode": b, "x": x, "y": y, "value": val} for b, x, y, val in
                zip(bc.astype(str), t["centroid_x_um"].astype(float), t["centroid_y_um"].astype(float),
                    v, strict=True)]
        image = None if res in ("", "none") else self.dataset_image(dataset, res)
        diam = float(geo["spot_diameter_um"])
        spec = plotspec.spot_map(rows, diam, kind, label, image, f"{dataset}: {label}")
        from ..deconvolution import DeconvolutionStore
        decs = [{"key": m["key"], "method": m["method"], "reference": m["reference"], "kind": m["kind"],
                 "types": m["types"]} for m in DeconvolutionStore.of(self.catalog).results(dataset)]
        return jsonable({"dataset": dataset, "color": color, "kind": kind, "spots": len(rows),
                         "deconvolutions": decs,
                         "spot_diameter_um": diam, "microns_per_pixel": geo["microns_per_pixel"],
                         "image": None if image is None else {k: image[k] for k in
                                                             ("res", "extent_um", "width", "height", "um_per_px")},
                         "images": {r: {k: im[k] for k in ("scalef", "um_per_px", "width", "height", "extent_um")}
                                    for r, im in (geo.get("images") or {}).items()},
                         "rows": rows, "spec": spec})

    @endpoint("GET", "/datasets/{dataset}/spatial-stats", "datasets")
    def dataset_spatial_stats(self, dataset: str, genes: str | None = None, result: str | None = None,
                              radius_um: float = 150.0, top: int = 25, permutations: int = 200) -> dict:
        """A Visium dataset's spatial statistics (E2.6): Moran's I of genes (`genes`, comma-separated; default every gene, the `top` highest shown) over spots within `radius_um` (150 µm: the six nearest), and, with a deconvolution `result` (method@reference), the neighbourhood enrichment z between its types (spot permutations). Includes the plot specifications."""
        from ..expression import ExpressionStore
        from ..gui import plotspec
        from ..objects import ObjectStore
        from ..stats import spot_spatial as ss
        self._visium(dataset)
        if radius_um <= 0 or top < 1 or permutations < 20:
            raise ServiceError("radius_um > 0, top ≥ 1 and permutations ≥ 20", 400)
        es = ExpressionStore.of(self.catalog)
        if not es.has(dataset):
            raise ServiceError(f"{dataset} has no counts in the expression store", 404)
        want = [g.strip() for g in genes.split(",") if g.strip()] if genes else None
        objs = ObjectStore.of(self.catalog)
        moran = ss.dataset_moran(es, objs, dataset, want, radius_um)
        shown = moran.dropna(subset=["I"]).sort_values("I", ascending=False)
        if want is None:
            shown = shown.head(top)
        from ..deconvolution import DeconvolutionStore
        out = {"dataset": dataset, "radius_um": radius_um, "moran": jsonable(moran),
               "deconvolutions": [m["key"] for m in DeconvolutionStore.of(self.catalog).results(dataset)],
               "unmeasured": [g for g in (want or []) if g not in set(moran.dropna(subset=["I"])["gene"])],
               "specs": {"moran": plotspec.moran_bars(jsonable(shown), f"{dataset}: Moran's I (≤ {radius_um:g} µm)")}}
        if result:
            dst = DeconvolutionStore.of(self.catalog)
            if dst.meta(dataset, result) is None:
                raise ServiceError(f"{dataset} has no deconvolution result {result!r}", 404)
            try:
                e = ss.dataset_enrichment(dst, objs, dataset, result, radius_um, permutations, seed=0)
            except ValueError as err:
                raise ServiceError(str(err), 400) from err
            e["pair"] = e["from"] + " → " + e["to"]
            out["result"] = result
            out["enrichment"] = jsonable(e)
            out["specs"]["enrichment"] = plotspec.enrichment_matrix(jsonable(e), f"{dataset}: enrichment ({result})")
        return jsonable(out)

    # ---- single-cell views (E2) -------------------------------------------------------------

    @endpoint("GET", "/datasets/{dataset}/embedding", "datasets")
    def dataset_embedding(self, dataset: str, basis: str = "umap", color: str = "cell_type", max_points: int = 50000,
                          bins: int = 200) -> dict:
        """A dataset's embedding from its file (UMAP, PCA … the first two dimensions), coloured by an object table column or a gene's counts (`gene:LRP2`). Above `max_points` cells it is binned: each bin gives its cells and mean value or most common label (`/datasets/{dataset}/bin` lists a bin's cells). Includes the plot specification."""
        from .. import views
        from ..gui import plotspec
        es = self._expression()
        if not es.has(dataset):
            raise ServiceError(f"{dataset} has no counts or embeddings in the expression store", 404)
        if basis not in es.embeddings(dataset):
            raise ServiceError(f"{dataset} has no embedding {basis!r} (it has: "
                               f"{', '.join(es.embeddings(dataset)) or 'none'})", 404)
        t = self._objects(dataset)
        e = es.embedding(dataset, basis)
        v, kind, label = self._colour(dataset, t, color)
        rows, mode, _ = views.points_or_bins(e[:, 0], e[:, 1], v, kind, max_points, bins)
        spec = plotspec.embedding(rows, kind, label, basis.upper(), f"{dataset}: {basis.upper()}, {label}"
                                  + ("" if mode == "points" else f" ({mode})"))
        return jsonable({"dataset": dataset, "basis": basis, "bases": es.embeddings(dataset), "color": color,
                         "kind": kind, "mode": mode, "cells": int(len(t)), "rows": rows, "spec": spec})

    @endpoint("GET", "/datasets/{dataset}/bin", "datasets")
    def dataset_bin(self, dataset: str, view: str = "umap", ix: int = 0, iy: int = 0, bins: int = 200,
                    limit: int = 500) -> dict:
        """The cells in one bin of a binned view (`view`: an embedding's name, or `spatial`), with the same grid: their ids, types and positions (at most `limit` listed, all counted)."""
        from .. import views
        t = self._objects(dataset)
        if view == "spatial":
            x, y = t["centroid_x_um"].to_numpy(float), t["centroid_y_um"].to_numpy(float)
        else:
            es = self._expression()
            if not es.has(dataset) or view not in es.embeddings(dataset):
                raise ServiceError(f"{dataset} has no embedding {view!r}", 404)
            e = es.embedding(dataset, view)
            x, y = e[:, 0], e[:, 1]
        idx = views.bin_members(x, y, int(ix), int(iy), int(bins))
        idcol = next((c for c in t.columns if c.endswith(": cell_id") or c.endswith(": obs_name")), None)
        lim = max(1, min(int(limit), 10000))
        rows = [{"row": int(i), "id": str(t[idcol].iat[i]) if idcol else str(int(i)),
                 "cell_type": None if "cell_type" not in t.columns or pd.isna(t["cell_type"].iat[i])
                 else str(t["cell_type"].iat[i]), "x": float(x[i]), "y": float(y[i])} for i in idx[:lim]]
        return jsonable({"dataset": dataset, "view": view, "ix": int(ix), "iy": int(iy), "cells": int(len(idx)),
                         "rows": rows})

    @endpoint("GET", "/genes", "genes")
    def genes(self, q: str, limit: int = 20) -> list[dict]:
        """Gene search: approved HGNC symbols starting with `q` (then containing it), with how many datasets in the store measure each."""
        terms = self._onto.terms("HGNC") or {}
        ql = q.strip().lower()
        if not ql:
            return []
        lab = sorted((t.label, t.id) for t in terms.values() if not t.obsolete)
        hits = [x for x in lab if x[0].lower().startswith(ql)] + [x for x in lab if ql in x[0].lower()
                                                                  and not x[0].lower().startswith(ql)]
        measured = {}
        if self.catalog.store_dir:
            es = self._expression()
            for ds in es.datasets():
                for g in es.measured(ds):
                    measured[g] = measured.get(g, 0) + 1
        # genes the store measures first, then the rest, each in prefix-then-substring order
        hits = sorted(hits, key=lambda x: measured.get(x[0], 0) == 0)[: max(1, min(int(limit), 200))]
        return [{"symbol": s, "hgnc": i, "datasets": measured.get(s, 0)} for s, i in hits]

    def _selection(self, body: dict):
        """Datasets, groups and the type mapping of a views request."""
        from .. import views
        from ..catalog.query import QueryError
        rel = self._release(body.get("release"))
        try:
            view = self.catalog.datasets(where=body.get("where"), cohorts=body.get("cohorts") or None, release=rel)
        except QueryError as e:
            raise ServiceError(f"where: {e}") from e
        if len(view) and body.get("modality"):
            view = view[view["modality"].isin(body["modality"])]
        if body.get("datasets"):
            view = view[view["id"].isin(body["datasets"])] if len(view) else view
        datasets = sorted(view["id"]) if len(view) else []
        groups = None
        if body.get("cohorts"):
            want = list(body["cohorts"])
            groups = {r["donor"]: next((c for c in want if c in r["cohorts"]), None) for _, r in view.iterrows()}
        hierarchy = None
        integ = body.get("integration")
        if integ:
            try:
                hierarchy = views.integration_types(self.catalog.store_dir, integ["name"], integ["run"])
            except KeyError as e:
                raise ServiceError(str(e), 404) from e
        cells, notes = views.select_cells(self.catalog, datasets, body.get("by", "cell_type"), hierarchy,
                                          body.get("depth"), groups)
        if cells.empty:
            raise ServiceError("no cells with counts in this selection", 404)
        types = body.get("types")
        if types:
            cells = cells[cells["type"].isin(types)]
        return cells, notes

    @endpoint("POST", "/dotplot", "genes")
    def dotplot(self, body: dict) -> dict:
        """Dot plot over a selection (`release`, `cohorts`, `modality`, `where`, `datasets`; types from `by`, or atlas types at `depth` of an `integration` {name, run}): per gene × type, the fraction of cells detecting it and its mean log1p CP10k, scaled per gene; cells of datasets that do not measure a gene are left out."""
        from .. import views
        from ..gui import plotspec
        genes = list(body.get("genes") or [])
        if not genes:
            raise ServiceError("give genes")
        cells, notes = self._selection(body)
        vals = views.gene_values(self._expression(), cells, genes)
        dp = views.dotplot(vals)
        return jsonable({"rows": dp, "notes": notes, "cells": int(len(cells)), "spec": plotspec.dotplot(dp)})

    @endpoint("POST", "/heatmap", "genes")
    def heatmap(self, body: dict) -> dict:
        """Heat map over a selection: genes × types (mean log1p CP10k, scaled per gene), or with `type` given, genes × donors (pseudobulk log2 CPM within that type)."""
        from .. import views
        from ..gui import plotspec
        genes = list(body.get("genes") or [])
        if not genes:
            raise ServiceError("give genes")
        cells, notes = self._selection(body)
        es = self._expression()
        if body.get("type"):
            hm = views.heatmap_donors(es, cells, genes, body["type"])
            spec = plotspec.heatmap(hm, "donor", "log2cpm", f"{body['type']}: pseudobulk log2 CPM per donor")
        else:
            hm = views.dotplot(views.gene_values(es, cells, genes))
            spec = plotspec.heatmap(hm, "type", "scaled", "Mean expression per type (scaled per gene)")
        return jsonable({"rows": hm, "notes": notes, "spec": spec})

    @endpoint("POST", "/violin", "genes")
    def violin(self, body: dict) -> dict:
        """A gene's expression (log1p CP10k) per type and cohort over a selection: quartiles of cells, one mean per donor, a sample of cells; with `contrast` [a, b], the pseudobulk test (voom) of the gene per type, donors as replicates."""
        from .. import views
        from ..gui import plotspec
        gene = body.get("gene")
        if not gene:
            raise ServiceError("give a gene")
        if not body.get("cohorts"):
            raise ServiceError("give the cohorts to compare (each donor's group)")
        cells, notes = self._selection(body)
        es = self._expression()
        vals = views.gene_values(es, cells, [gene])
        if vals["value"].notna().sum() == 0:
            raise ServiceError(f"no dataset of this selection measures {gene!r}", 404)
        v = views.violin(vals, int(body.get("max_cells", 2000)), int(body.get("seed", 0)))
        tests = []
        contrast = body.get("contrast")
        if contrast:
            from ..stats import pseudobulk as pbm
            from ..stats.design import build
            a, b = contrast
            for t, part in cells.groupby("type", sort=True):
                pb = es.pseudobulk(part.rename(columns={"donor": "unit", "type": "cell_type"})[
                    ["dataset_id", "row", "unit", "cell_type"]])
                d = part.drop_duplicates("donor")[["donor", "group"]].rename(columns={"donor": "unit"})
                d = d[d["group"].isin([a, b])]
                if d["group"].nunique() < 2:
                    continue
                try:
                    design = build(d, [a, b], reference=b)
                    r = pbm.fit(pb.assign(unit=pb["unit"].astype(str)), design, a, b, genes=[gene],
                                min_cells=int(body.get("min_cells", 10)))
                except (ValueError, np.linalg.LinAlgError) as e:
                    notes.append(f"{t}: {e}")
                    continue
                tests += [{**row, "type": t} for row in jsonable(r)]
        spec = plotspec.violin(v, gene, tests)
        return jsonable({"gene": gene, **v, "tests": tests, "notes": notes, "spec": spec})

    @endpoint("POST", "/region-summary", "genes")
    def region_summary(self, body: dict) -> dict:
        """A gene (log1p CP10k, pooled) or a deconvolved type's mean proportion (`result` method@reference and `type`) per annotated region (UBERON) and donor, over a selection (`release`, `cohorts`, `modality`, `where`, `datasets`); datasets without the gene or the result are named in the notes, never counted as 0."""
        from .. import views
        from ..catalog.query import QueryError
        from ..deconvolution import DeconvolutionStore
        from ..gui import plotspec
        gene, type_, result = body.get("gene"), body.get("type"), body.get("result")
        if not gene and not type_:
            raise ServiceError("give a gene, or a deconvolution result and type")
        rel = self._release(body.get("release"))
        try:
            view = self.catalog.datasets(where=body.get("where"), cohorts=body.get("cohorts") or None, release=rel)
        except QueryError as e:
            raise ServiceError(f"where: {e}") from e
        if len(view) and body.get("modality"):
            view = view[view["modality"].isin(body["modality"])]
        if len(view) and body.get("datasets"):
            view = view[view["id"].isin(body["datasets"])]
        if not len(view):
            raise ServiceError("no datasets in this selection", 404)
        groups = None
        if body.get("cohorts"):
            want = list(body["cohorts"])
            groups = {r["donor"]: next((c for c in want if c in r["cohorts"]), None) for _, r in view.iterrows()}
        labels = {u: self._onto.label("UBERON", u) for u in view["region.uberon"].dropna().unique()}
        try:
            rows, notes = views.region_summary(view, self._expression() if gene else None, gene or None,
                                               DeconvolutionStore.of(self.catalog) if type_ else None, result,
                                               type_ or None, groups, labels)
        except ValueError as e:
            raise ServiceError(str(e)) from e
        if rows.empty:
            raise ServiceError("no dataset of this selection " + (f"measures {gene!r}" if gene else
                                                                   f"has {result!r} with type {type_!r}"), 404)
        label = f"{gene}, log1p CP10k (pooled)" if gene else f"{type_} proportion ({result})"
        summary = (rows.groupby(["region", "region_label"], sort=True)["value"]
                   .agg(donors="count", mean="mean", sd="std").reset_index())
        return jsonable({"gene": gene, "result": result, "type": type_, "rows": rows, "regions": summary,
                         "notes": notes, "spec": plotspec.region_summary(jsonable(rows), label,
                                                                         f"{gene or type_} by region")})

    def _results_for(self, dataset):
        """Experiment runs that used a dataset."""
        out = []
        root = Path(self.catalog.store_dir or ".") / "experiments"
        if not root.exists():
            return out
        for rj in sorted(root.glob("*/*/run.json")):
            dpath = rj.parent / "datasets.csv"
            if not dpath.exists():
                continue
            d = pd.read_csv(dpath)
            hit = d[(d["id"] == dataset) & d["selected"].astype(bool)]
            if len(hit):
                rec = json.loads(rj.read_text(encoding="utf-8"))
                out.append({"experiment": rec["experiment"], "run_id": rec["run_id"], "unit": hit["unit"].iloc[0],
                            "group": hit["group"].iloc[0]})
        return out

    # ---- pipelines ----------------------------------------------------------------------

    @endpoint("GET", "/pipelines", "pipelines")
    def pipelines(self) -> list[dict]:
        """Registered pipelines and versions."""
        return jsonable(self.catalog.pipelines())

    @endpoint("POST", "/pipelines", "pipelines")
    def register_pipeline(self, body: dict) -> dict:
        """Register a pipeline version (body: {spec, note}); the same spec again is not a new version."""
        from pydantic import ValidationError

        from ..pipelines.spec import PipelineSpec
        try:
            spec = PipelineSpec(**(body.get("spec") or {}))
            rec, new = self.catalog.register_pipeline(spec, body.get("note", ""))
        except (ValidationError, ValueError, CatalogError) as e:
            raise ServiceError(str(e)) from e
        return {"ref": f"{rec.name}@{rec.version}", "hash": rec.spec_hash, "new": bool(new)}

    @endpoint("GET", "/pipelines/{ref}", "pipelines")
    def pipeline(self, ref: str) -> dict:
        """One pipeline version: its spec, hash and input contract."""
        try:
            spec = self.catalog.pipeline(ref)
        except (CatalogError, ValueError) as e:
            raise ServiceError(str(e), 404) from e
        return jsonable({"ref": ref, "name": spec.name, "version": spec.version, "hash": spec.hash(),
                         "spec": spec.model_dump(mode="json")})

    @endpoint("GET", "/pipelines/diff", "pipelines")
    def pipeline_diff(self, a: str, b: str) -> list[dict]:
        """What differs between two pipeline versions (path, value in a, value in b)."""
        try:
            return jsonable(self.catalog.pipeline_diff(a, b))
        except (CatalogError, ValueError) as e:
            raise ServiceError(str(e), 404) from e

    # ---- experiments --------------------------------------------------------------------

    def _experiments(self):
        from ..experiments import Experiments
        return Experiments(self.catalog)

    @endpoint("POST", "/experiments/plan", "experiments")
    def experiment_plan(self, body: dict) -> dict:
        """Plan an experiment (body: the spec): datasets used or not and why, design, confounding, warnings, cost."""
        from pydantic import ValidationError

        from ..experiments import ExperimentSpec
        try:
            spec = ExperimentSpec(**body)
            plan = self._experiments().plan(spec)
        except (ValidationError, ValueError, CatalogError) as e:
            raise ServiceError(str(e)) from e
        sel = plan.selection
        return jsonable({"name": spec.name, "spec_hash": spec.hash(), "summary": plan.summary(),
                         "warnings": plan.warnings, "estimate": plan.estimate,
                         "variants": [{"id": v.id, "values": v.values,
                                       "tasks": len(v.plan.tasks) if v.plan else None} for v in plan.variants],
                         "datasets": sel.datasets, "design": sel.design,
                         "confounding": sel.confounding.drop(columns=["table"], errors="ignore")})

    @endpoint("GET", "/experiments", "results")
    def experiments(self, name: str | None = None) -> list[dict]:
        """Experiment runs (newest last): name, run id, release, units, statistics summary."""
        out = []
        for r in self._experiments().runs(name):
            out.append({k: r.get(k) for k in ("experiment", "run_id", "release", "spec_hash", "started", "finished",
                                              "variants", "statistics", "warnings", "folder")})
        return jsonable(out)

    def _run_folder(self, name, run):
        try:
            return self._experiments().folder(name, run)
        except ValueError as e:
            raise ServiceError(str(e), 404) from e

    @endpoint("GET", "/experiments/{name}/runs/{run}", "results")
    def experiment_results(self, name: str, run: str, variant: str = "base") -> dict:
        """A run's tables: design, composition, features, spatial, autocorrelation, statistics, agreement, influence."""
        f = self._run_folder(name, run)
        rec = json.loads((f / "run.json").read_text(encoding="utf-8"))
        v = f / variant
        out = {"run": rec, "design": _read_csv(f / "design.csv"), "datasets": _read_csv(f / "datasets.csv")}
        for t in ("composition", "features", "spatial", "autocorrelation"):
            out[t] = _read_csv(v / f"{t}.csv")
        for t in ("results", "agreement", "influence"):
            out[t] = _read_csv(f / "stats" / f"{t}.csv")
        rp = f / "stats" / "report.md"
        out["report_md"] = rp.read_text(encoding="utf-8") if rp.exists() else None
        return jsonable(out)

    @endpoint("GET", "/experiments/{name}/diff", "results")
    def experiment_diff(self, name: str, a: str, b: str, variant: str = "base") -> dict:
        """What changed between two runs of an experiment: units, proportions, feature means."""
        ex = self._experiments()
        d = ex.diff(self._run_folder(name, a), self._run_folder(name, b), variant)
        return jsonable(d)

    # ---- runs and jobs ------------------------------------------------------------------

    @endpoint("GET", "/runs", "runs")
    def runs(self) -> list[dict]:
        """Pipeline runs (CLI or GUI): id, pipeline, executor, counts of ok / failed / pending."""
        from ..engine import Engine
        out = []
        for r in Engine(self.catalog).runs():
            out.append({k: r.get(k) for k in ("run_id", "pipeline", "pipeline_hash", "executor", "summary", "started",
                                              "finished", "status")} | {"excluded": len(r.get("excluded", []))})
        return jsonable(out)

    @endpoint("GET", "/runs/{run_id}", "runs")
    def run(self, run_id: str) -> dict:
        """One pipeline run: per dataset its state, steps (cached or run), error and log."""
        from ..engine import Engine
        for r in Engine(self.catalog).runs():
            if r["run_id"] == run_id or r["run_id"].startswith(run_id):
                return jsonable(r)
        raise ServiceError(f"no run {run_id!r}", 404)

    @endpoint("POST", "/runs/{run_id}/cancel", "runs")
    def cancel_run(self, run_id: str) -> dict:
        """Ask a running pipeline run to stop before each dataset's next step."""
        from ..engine import Engine
        try:
            Engine(self.catalog).cancel(run_id)
        except (ValueError, FileNotFoundError) as e:
            raise ServiceError(str(e), 404) from e
        return {"run_id": run_id, "cancelled": True}

    @endpoint("POST", "/jobs/experiment", "experiments")
    def start_experiment(self, body: dict) -> dict:
        """Run an experiment in the background (body: the spec, optional "_executor"); returns a job id."""
        from ..experiments import ExperimentSpec
        spec_body = {k: v for k, v in body.items() if not k.startswith("_")}
        try:
            ExperimentSpec(**spec_body)
        except Exception as e:  # noqa: BLE001 - reported to the caller
            raise ServiceError(str(e)) from e

        def work(cat):
            from ..experiments import Experiments
            ex = Experiments(cat)
            plan = ex.plan(ExperimentSpec(**spec_body))
            return ex.run(plan, body.get("_executor"), body.get("_workers"))
        return self._start("experiment", spec_body.get("name"), work)

    @endpoint("POST", "/jobs/integration", "integration")
    def start_integration(self, body: dict) -> dict:
        """Run an integration in the background (body: the spec); returns a job id."""
        from ..integrate import IntegrationSpec
        try:
            IntegrationSpec(**body)
        except Exception as e:  # noqa: BLE001
            raise ServiceError(str(e)) from e

        def work(cat):
            from ..integrate import Integrations
            return Integrations(cat).run(IntegrationSpec(**body))
        return self._start("integration", body.get("name"), work)

    @endpoint("GET", "/jobs", "runs")
    def jobs(self) -> list[dict]:
        """Background jobs of this service: id, kind, name, state, times."""
        with self._lock:
            return [{k: j[k] for k in ("id", "kind", "name", "state", "started", "finished", "error")}
                    for j in self._jobs.values()]

    @endpoint("GET", "/jobs/{job_id}", "runs")
    def job(self, job_id: str) -> dict:
        """A background job: its state (running, done, failed), error and result."""
        with self._lock:
            j = self._jobs.get(job_id)
            if j is None:
                raise ServiceError(f"no job {job_id!r}", 404)
            return jsonable({k: v for k, v in j.items() if k != "thread"})

    def _start(self, kind, name, work):
        jid = uuid.uuid4().hex[:12]
        job = {"id": jid, "kind": kind, "name": name, "state": "running", "started": _now(), "finished": None,
               "error": None, "result": None}

        def target():
            cat = None
            try:
                cat = Catalog.open(self.catalog.url, store_dir=self.catalog.store_dir)
                res = work(cat)
                with self._lock:
                    job.update(state="done", result=jsonable(res), finished=_now())
            except Exception as e:  # noqa: BLE001 - reported in the job
                with self._lock:
                    job.update(state="failed", error=f"{type(e).__name__}: {e}", finished=_now(),
                               result={"traceback": traceback.format_exc()[-4000:]})
            finally:
                if cat is not None:
                    cat.close()
        t = threading.Thread(target=target, name=f"metaatlas-job-{jid}", daemon=True)
        with self._lock:
            self._jobs[jid] = job
        job["thread"] = t
        t.start()
        return {"id": jid, "kind": kind, "name": name, "state": "running"}

    def wait(self, job_id, timeout=None) -> dict:
        """Block until a job ends (in-process only; REST clients poll `job`)."""
        t = self._jobs[job_id].get("thread")
        if t is not None:
            t.join(timeout)
        return self.job(job_id)

    # ---- unsupervised analyses (E4.12) -----------------------------------------------------

    def _analysis(self, name, run):
        from ..unsupervised import Analyses
        if not self.catalog.store_dir:
            raise ServiceError("this catalogue has no store folder")
        try:
            return Analyses(self.catalog).folder(name, run)
        except ValueError as e:
            raise ServiceError(str(e), 404) from e

    @endpoint("GET", "/analyses", "analyses")
    def analyses(self, name: str | None = None) -> list[dict]:
        """Unsupervised analysis runs (E4): analysis, version, run id, release, cells, finished."""
        from ..unsupervised import Analyses
        if not self.catalog.store_dir:
            return []
        a = Analyses(self.catalog)
        names = [name] if name else sorted(p.name for p in a.root.iterdir() if p.is_dir()) if a.root.exists() else []
        return jsonable([r for nm in names for r in a.runs(nm)])

    @endpoint("GET", "/analyses/{name}/runs/{run}", "analyses")
    def analysis_run(self, name: str, run: str, markers: int = 3) -> dict:
        """An analysis run: its record, quality (stability per resolution, batch mixing, label conservation, flagged clusters), cluster sizes, states and trajectories, the top `markers` genes per cluster; with the stability and marker plot specifications."""
        from ..gui import plotspec
        f = self._analysis(name, run)
        rec = json.loads((f / "run.json").read_text(encoding="utf-8"))
        q = json.loads((f / "quality.json").read_text(encoding="utf-8"))
        cells = pd.read_parquet(f / "cells.parquet", columns=["dataset", "donor", "cohort", "cluster"])
        sizes = (cells.groupby("cluster").agg(cells=("dataset", "size"), donors=("donor", "nunique"))
                 .reset_index())
        flagged = {}
        for fl in q.get("flags") or []:
            flagged.setdefault(int(fl["cluster"]), []).append(f"{fl['key']} {fl['level']} ({fl['share']:.0%})")
        sizes["flags"] = [", ".join(flagged.get(int(c), [])) for c in sizes["cluster"]]
        mk = pd.read_csv(f / "markers.csv")
        top = mk.sort_values(["cluster", "log2_fold"], ascending=[True, False]).groupby("cluster").head(max(1, markers))
        genes = list(dict.fromkeys(top["gene"]))
        heat = mk[mk["gene"].isin(genes)][["cluster", "gene", "log2_fold", "fraction_in"]].copy()
        heat["cluster"] = heat["cluster"].astype(str)
        stab = [{"resolution": r["resolution"], "kind": kind, "ari": r[key], "clusters": r["clusters"]}
                for r in q["resolutions"] for kind, key in (("seeds", "ari_seeds"), ("donors left out",
                                                                                     "ari_leave_donors_out"))
                if r.get(key) is not None]
        states = pd.read_csv(f / "states.csv")
        trajs = []
        for t in rec.get("trajectories", {}):
            info = json.loads((f / f"trajectory_{t}.json").read_text(encoding="utf-8"))
            trajs.append({"name": t, "method": info["method"], "start": info["start"], "ends": info["ends"],
                          "lineages": info["lineages"], "cells": info["cells"],
                          "lineage_of_end": info.get("lineage_of_end")})
        spatial = [d for d in sorted(set(cells["dataset"]))
                   if (rec.get("space") in ("xenium", "imaging"))]
        return jsonable({"analysis": name, "run": run, "record": rec, "quality": q, "clusters": sizes,
                         "spatial_datasets": spatial,
                         "markers": top, "states": {c: int(states[c].sum()) for c in states.columns},
                         "trajectories": trajs,
                         "colors": ["cluster", "label", "donor", "cohort", "dataset",
                                    *[c for c in pd.read_parquet(f / "cells.parquet").columns
                                      if c.startswith("cluster@")],
                                    *[f"state:{c}" for c in states.columns],
                                    *[f"pseudotime:{t['name']}" for t in trajs]],
                         "specs": {"stability": plotspec.stability(stab, f"{name}: cluster stability"),
                                   "markers": plotspec.markers(jsonable(heat), f"{name}: markers per cluster")}})

    def _analysis_expression(self, cells, gene, record=None):
        """log1p CP10k of a gene for an analysis' cells, from the expression store; for an imaging
        analysis, arcsinh(mean intensity / the run's cofactor) of the marker, from the object
        tables (NaN where a dataset does not measure it)."""
        es = self._expression()
        out = np.full(len(cells), np.nan)
        imaging = (record or {}).get("space") == "imaging"
        fs = (record or {}).get("feature_settings") or {}
        for d, idx in cells.groupby("dataset").indices.items():
            rows = cells["row"].to_numpy()[idx]
            if imaging:
                cols = (fs.get("columns") or {}).get(gene, {}).get(d)
                if not cols:
                    continue
                names = list(fs["columns"])
                cof = float(fs["cofactor"][names.index(gene)])
                x = self._objects(d)[cols].to_numpy(float).mean(1)
                out[idx] = np.arcsinh(x[rows] / cof)
                continue
            if not es.has(d) or gene not in es.measured(d):
                continue
            x = es.genes(d, [gene])[gene].to_numpy(float)
            lib = es.library_sizes(d)
            out[idx] = np.log1p(x[rows] / np.maximum(lib[rows], 1) * 1e4)
        if np.isnan(out).all():
            raise ServiceError(f"no dataset of the analysis measures {gene!r}", 404)
        return out

    @endpoint("GET", "/analyses/{name}/runs/{run}/embedding", "analyses")
    def analysis_embedding(self, name: str, run: str, color: str = "cluster", space: str = "integrated",
                           max_points: int = 50000, bins: int = 200) -> dict:
        """An analysis run's cells in the first two dimensions of its integrated (or PCA) embedding, coloured by a column (cluster, cluster@<resolution>, label, donor, cohort, dataset, a batch key), `gene:<symbol>` (log1p CP10k), `state:<name>` or `pseudotime:<trajectory>`; binned above `max_points` cells."""
        from .. import views
        from ..gui import plotspec
        f = self._analysis(name, run)
        if space not in ("integrated", "pca"):
            raise ServiceError("space: integrated or pca")
        e = np.load(f / "embedding.npz")[space]
        cells = pd.read_parquet(f / "cells.parquet")
        if color.startswith("gene:"):
            rec = json.loads((f / "run.json").read_text(encoding="utf-8"))
            unit = "arcsinh" if rec.get("space") == "imaging" else "log1p CP10k"
            v, kind, label = self._analysis_expression(cells, color[5:], rec), "quantitative", f"{color[5:]} ({unit})"
        elif color.startswith("state:"):
            st = pd.read_csv(f / "states.csv")
            if color[6:] not in st.columns:
                raise ServiceError(f"no state {color[6:]!r} in this run", 404)
            v, kind, label = np.where(st[color[6:]].to_numpy(), color[6:], "(other)"), "nominal", color[6:]
        elif color.startswith("pseudotime:"):
            tp = f / f"trajectory_{color[11:]}.parquet"
            if not tp.exists():
                raise ServiceError(f"no trajectory {color[11:]!r} in this run", 404)
            t = pd.read_parquet(tp, columns=["dataset", "row", "pseudotime"])
            v = cells[["dataset", "row"]].merge(t, on=["dataset", "row"], how="left")["pseudotime"].to_numpy(float)
            kind, label = "quantitative", f"pseudotime ({color[11:]})"
        elif color in cells.columns:
            col = cells[color]
            v = col.astype(object).where(col.notna(), "(none)").astype(str).to_numpy()
            kind, label = "nominal", color
        else:
            raise ServiceError(f"cannot colour by {color!r}", 404)
        rows, mode, _ = views.points_or_bins(e[:, 0], e[:, 1], v, kind, max_points, bins)
        basis = "Harmony" if space == "integrated" else "PC"
        sp = plotspec.embedding(rows, kind, label, basis, f"{name}: {label}" + ("" if mode == "points" else f" ({mode})"))
        return jsonable({"analysis": name, "run": run, "space": space, "color": color, "kind": kind, "mode": mode,
                         "cells": int(len(cells)), "rows": rows, "spec": sp})

    @endpoint("GET", "/analyses/{name}/runs/{run}/trajectories/{trajectory}", "analyses")
    def analysis_trajectory(self, name: str, run: str, trajectory: str, gene: str | None = None,
                            bins: int = 10) -> dict:
        """A trajectory of a run: per donor its mean pseudotime and cells (by cohort), per lineage its cells; with `gene`, the gene along pseudotime per cohort (the mean over donors per bin) and per donor and bin (log1p CP10k). Plot specifications for both."""
        from ..gui import plotspec
        f = self._analysis(name, run)
        tp = f / f"trajectory_{trajectory}.parquet"
        if not tp.exists():
            raise ServiceError(f"no trajectory {trajectory!r} in run {run}", 404)
        if not 2 <= int(bins) <= 50:
            raise ServiceError("bins: 2 to 50")
        info = json.loads((f / f"trajectory_{trajectory}.json").read_text(encoding="utf-8"))
        t = pd.read_parquet(tp)
        cells = pd.read_parquet(f / "cells.parquet", columns=["dataset", "row", "cohort"])
        t = t.merge(cells, on=["dataset", "row"], how="left")
        ok = t[t["pseudotime"].notna()]
        donors = (ok.groupby(["donor", "cohort"]).agg(pseudotime=("pseudotime", "mean"), cells=("row", "size"))
                  .reset_index())
        lineages = ok.groupby("lineage").size().rename("cells").reset_index()
        out = {"analysis": name, "run": run, "trajectory": trajectory, "method": info["method"],
               "start": info["start"], "ends": info["ends"], "lineage_of_end": info.get("lineage_of_end"),
               "donors": donors, "lineages": lineages,
               "specs": {"progression": plotspec.progression(jsonable(donors), trajectory)}}
        if gene:
            rec = json.loads((f / "run.json").read_text(encoding="utf-8"))
            ok = ok.assign(value=self._analysis_expression(ok[["dataset", "row"]].reset_index(drop=True), gene, rec))
            ok = ok[ok["value"].notna()]
            ok["bin"] = np.minimum((ok["pseudotime"].clip(0, 1) * int(bins)).astype(int), int(bins) - 1)
            per = (ok.groupby(["donor", "cohort", "bin"]).agg(value=("value", "mean"), cells=("row", "size"))
                   .reset_index())
            per["pseudotime"] = (per["bin"] + 0.5) / int(bins)
            coh = per.groupby(["cohort", "bin", "pseudotime"]).agg(value=("value", "mean"),
                                                                   donors=("donor", "nunique")).reset_index()
            rows = [{**r, "kind": "donor"} for r in jsonable(per)] + [{**r, "kind": "cohort"} for r in jsonable(coh)]
            out.update(gene=gene, along=per, cohorts=coh,
                       specs={**out["specs"], "along": plotspec.along_pseudotime(rows, gene, trajectory)})
        return jsonable(out)

    @endpoint("GET", "/analyses/{name}/runs/{run}/map", "analyses")
    def analysis_map(self, name: str, run: str, dataset: str, color: str = "cluster", max_points: int = 50000,
                     bins: int = 200) -> dict:
        """A spatial dataset of a run at the tissue: its cells at their positions, coloured by the run's cluster (or cluster@<resolution>, label), `state:<name>` or `pseudotime:<trajectory>` (E4.12, tissue maps of states)."""
        from .. import views
        from ..gui import plotspec
        f = self._analysis(name, run)
        cells = pd.read_parquet(f / "cells.parquet")
        idx = np.flatnonzero(cells["dataset"].to_numpy() == dataset)
        if not len(idx):
            raise ServiceError(f"{dataset} is not in run {run}", 404)
        t = self._objects(dataset)
        if not {"x", "y"} <= set(t.columns):
            raise ServiceError(f"{dataset} has no cell positions", 404)
        rows = cells["row"].to_numpy()[idx]
        x, y = t["x"].to_numpy(float)[rows], t["y"].to_numpy(float)[rows]
        if color.startswith("state:"):
            st = pd.read_csv(f / "states.csv")
            if color[6:] not in st.columns:
                raise ServiceError(f"no state {color[6:]!r} in this run", 404)
            v, kind, label = np.where(st[color[6:]].to_numpy()[idx], color[6:], "(other)"), "nominal", color[6:]
        elif color.startswith("pseudotime:"):
            tp = f / f"trajectory_{color[11:]}.parquet"
            if not tp.exists():
                raise ServiceError(f"no trajectory {color[11:]!r} in this run", 404)
            tr = pd.read_parquet(tp, columns=["dataset", "row", "pseudotime"])
            sub = cells.iloc[idx][["dataset", "row"]]
            v = sub.merge(tr, on=["dataset", "row"], how="left")["pseudotime"].to_numpy(float)
            kind, label = "quantitative", f"pseudotime ({color[11:]})"
        elif color in cells.columns:
            col = cells[color].iloc[idx]
            v, kind, label = col.astype(object).where(col.notna(), "(none)").astype(str).to_numpy(), "nominal", color
        else:
            raise ServiceError(f"cannot colour by {color!r}", 404)
        pts, mode, _ = views.points_or_bins(x, y, v, kind, max_points, bins)
        sp = plotspec.spatial(pts, kind, label, f"{dataset}: {label}" + ("" if mode == "points" else f" ({mode})"))
        return jsonable({"analysis": name, "run": run, "dataset": dataset, "color": color, "kind": kind,
                         "mode": mode, "cells": int(len(idx)), "rows": pts, "spec": sp})

    @endpoint("GET", "/analyses/correspondence", "analyses")
    def analysis_correspondences(self) -> list[dict]:
        """Stored RNA–protein cluster correspondences (E4.9): protein and RNA runs, links used, disagreements."""
        root = Path(self.catalog.store_dir or ".") / "analyses" / "correspondence"
        out = []
        for d in sorted(root.glob("*/summary.json")) if root.exists() else []:
            s = json.loads(d.read_text(encoding="utf-8"))
            out.append({"id": d.parent.name, "protein": s.get("protein_analysis"), "protein_run": s.get("protein_run"),
                        "rna": s.get("rna_analysis"), "rna_run": s.get("rna_run"), "links": s.get("links"),
                        "linked_cells": s.get("linked_cells"), "disagree": s.get("disagree")})
        return out

    @endpoint("GET", "/analyses/correspondence/{cid}", "analyses")
    def analysis_correspondence(self, cid: str) -> dict:
        """A correspondence: every (protein cluster, RNA cluster) pair with each link's score and their mean, each protein cluster's match with its confidence and whether the links disagree; the heat-map specification (E4.12)."""
        from ..gui import plotspec
        d = Path(self.catalog.store_dir or ".") / "analyses" / "correspondence" / cid
        if "/" in cid or ".." in cid or not (d / "summary.json").exists():
            raise ServiceError(f"no correspondence {cid!r}", 404)
        pairs = pd.read_csv(d / "pairs.csv")
        matches = pd.read_csv(d / "matches.csv")
        s = json.loads((d / "summary.json").read_text(encoding="utf-8"))
        rows = pairs.assign(protein_cluster=pairs["protein_cluster"].astype(str),
                            rna_cluster=pairs["rna_cluster"].astype(str))
        return jsonable({"id": cid, "summary": s, "pairs": pairs, "matches": matches,
                         "spec": plotspec.correspondence(jsonable(rows), f"{s.get('protein_analysis')} ↔ "
                                                                         f"{s.get('rna_analysis')}")})

    # ---- integration --------------------------------------------------------------------

    @endpoint("POST", "/integrations/check", "integration")
    def hierarchy_check(self, body: dict) -> dict:
        """Check a hierarchy and its mappings (body: {nodes, mappings}): the tree, and problems."""
        from ..integrate import Hierarchy, build_mappings
        try:
            h = Hierarchy.build(body.get("nodes") or [])
            m = build_mappings(body.get("mappings") or [], h)
        except Exception as e:  # noqa: BLE001 - pydantic and ValueError: shown to the curator
            return {"ok": False, "error": str(e), "nodes": [], "mappings": [], "issues": []}
        return jsonable({"ok": True, "error": None, "nodes": h.table(), "mappings": m, "issues": h.issues})

    @endpoint("GET", "/integrations/labels", "integration")
    def integration_labels(self, release: str | None = None) -> list[dict]:
        """Every (cell type source, label) in the ingested object tables, with object counts (to map)."""
        rel = self._release(release)
        if not self.catalog.store_dir:
            return []
        from ..objects import ObjectStore
        store = ObjectStore.of(self.catalog)
        ids = set(store.datasets())
        if rel:
            ids &= {d["id"] for d in self.catalog.records("dataset", release=rel)}
        if not ids:
            return []
        con = store.connect()
        try:
            df = con.sql("SELECT coalesce(cell_type_source, '') AS source, coalesce(cell_type, '') AS label, "
                         "count(*) AS objects, count(DISTINCT dataset_id) AS datasets FROM objects "
                         f"WHERE dataset_id IN ({', '.join(_sql_str(i) for i in sorted(ids))}) "
                         "GROUP BY ALL ORDER BY 1, 2").df()
        finally:
            con.close()
        return jsonable(df)

    @endpoint("GET", "/ontology/cl", "integration")
    def cl_lookup(self, q: str, limit: int = 20) -> list[dict]:
        """Cell Ontology terms whose id or label contains the text (for the mapping editor)."""
        terms = self._onto.terms("CL") or {}
        ql = q.strip().lower()
        if not ql:
            return []
        hits = []
        for tid, t in terms.items():
            if getattr(t, "obsolete", False):
                continue
            label = t.label or ""
            if ql in tid.lower() or ql in label.lower():
                hits.append({"id": tid, "label": label, "exact": label.lower() == ql or tid.lower() == ql,
                             "starts": label.lower().startswith(ql)})
        hits.sort(key=lambda h: (not h["exact"], not h["starts"], len(h["label"]), h["id"]))
        return [{"id": h["id"], "label": h["label"]} for h in hits[:max(1, min(int(limit), 200))]]

    @endpoint("GET", "/integrations", "integration")
    def integrations(self, name: str | None = None) -> list[dict]:
        """Integration runs: name, run id, donors, modalities present."""
        from ..integrate import Integrations
        return jsonable([{k: r.get(k) for k in ("integration", "run_id", "release", "depth", "donors", "present",
                                                "unmapped_objects", "folder", "finished")}
                         for r in Integrations(self.catalog).runs(name)])

    @endpoint("GET", "/integrations/{name}/runs/{run}", "integration")
    def integration_results(self, name: str, run: str) -> dict:
        """An integration run's tables: donor table, missingness, labels, proportions, concordance."""
        from ..integrate import Integrations
        runs = [r for r in Integrations(self.catalog).runs(name) if r["run_id"].startswith(run)]
        if len(runs) != 1:
            raise ServiceError(f"run {run!r} of integration {name!r} not found", 404)
        f = Path(runs[0]["folder"])
        out = {"run": runs[0]}
        for t in ("donor_table", "missingness", "labels", "proportions", "concordance", "hierarchy", "features"):
            out[t] = _read_csv(f / f"{t}.csv")
        return jsonable(out)

    @endpoint("GET", "/integrations/{name}/runs/{run}/niches", "integration")
    def integration_niches(self, name: str, run: str, modality: str | None = None, dataset: str | None = None,
                           res: str = "lowres") -> dict:
        """An integration run's niches (E3.8): the definition (niche × type composition), niche abundance per donor (for a `modality`, default the first), niche concordance, the bias factors (E3.5), the datasets with windows, and with `dataset` its niche map (spots over the H&E for Visium, at `res`; window centres otherwise). Includes the plot specifications."""
        from ..gui import plotspec
        from ..integrate import Integrations
        from ..integrate.niches import NicheRegistry
        runs = [r for r in Integrations(self.catalog).runs(name) if r["run_id"].startswith(run)]
        if len(runs) != 1:
            raise ServiceError(f"run {run!r} of integration {name!r} not found", 404)
        rec, f = runs[0], Path(runs[0]["folder"])
        info = rec.get("niches")
        if not info or not (f / "niches.csv").exists():
            raise ServiceError(f"integration {name!r} run {rec['run_id']} has no niches", 404)
        d = NicheRegistry.of(self.catalog).get(info["definition"])
        ab = _read_csv(f / "niches.csv")
        mods = sorted({r["modality"] for r in ab})
        mod = modality or (mods[0] if mods else None)
        if mod not in mods:
            raise ServiceError(f"modality {mod!r}: one of {mods}", 400)
        windows = pd.read_csv(f / "niche_windows.csv")
        per_ds = (windows.groupby(["dataset", "donor", "modality"]).size().rename("windows").reset_index()
                  .to_dict("records"))
        comp = [{"niche": nm, "type": t, "proportion": float(v)} for nm, row in zip(d.names, d.mean_composition,
                                                                                   strict=True)
                for t, v in zip(d.types, row, strict=True)]
        abund = [{"donor": r["donor"], "niche": r["niche"], "proportion": r["proportion"], "windows": r["windows"],
                  "total": r["total"]} for r in ab if r["modality"] == mod and r["proportion"] is not None]
        specs = {"composition": plotspec.niche_composition(comp, f"{d.ref}: composition"),
                 "abundance": plotspec.niche_abundance(abund, d.names, f"{d.ref}: niches per donor ({mod})")}
        out = {"run": {k: rec.get(k) for k in ("integration", "run_id", "release", "folder")}, "niches": info,
               "definition": {"ref": d.ref, "names": d.names, "types": d.types, "k": d.k,
                              "mean_composition": d.mean_composition, "modality_share": d.modality_share},
               "modalities": mods, "modality": mod, "abundance": ab,
               "concordance": _read_csv(f / "niche_concordance.csv"), "factors": _read_csv(f / "niche_bias_factors.csv"),
               "datasets": per_ds}
        if dataset is not None:
            w = windows[windows["dataset"] == dataset]
            if w.empty:
                raise ServiceError(f"dataset {dataset!r} has no windows in this run", 404)
            dmod = modality if modality in set(w["modality"]) else sorted(set(w["modality"]))[0]
            w = w[w["modality"] == dmod]
            cols = [c for c in ("barcode", "window", "x", "y", "niche", "confidence", "cells") if c in w.columns]
            rows = [{**r, "value": r["niche"]} for r in w[cols].to_dict("records")]
            if "barcode" in w.columns and w["barcode"].notna().any():
                geo = self._visium(dataset)
                image = None if res in ("", "none") else self.dataset_image(dataset, res)
                out["map_spec"] = plotspec.spot_map(rows, float(geo["spot_diameter_um"]), "nominal", "niche", image,
                                                    f"{dataset}: niches ({dmod})")
            else:
                out["map_spec"] = plotspec.spatial(rows, "nominal", "niche", f"{dataset}: niches (window centres)")
            out["map"] = {"dataset": dataset, "modality": dmod, "rows": rows}
        out["specs"] = specs
        return jsonable(out)


def _sql_str(s):
    return "'" + str(s).replace("'", "''") + "'"


def _balance(donors: pd.DataFrame) -> dict:
    """Counts per sex, age band and site, and summaries of numeric covariates (cov.*)."""
    out = {}
    if donors is None or donors.empty:
        return {"sex": {}, "age_band": {}, "site": {}, "numeric": {}}
    for col in ("sex", "age_band", "site"):
        out[col] = donors[col].fillna("(unknown)").value_counts().sort_index().to_dict() if col in donors else {}
    num = {}
    for c in donors.columns:
        if c.startswith("cov."):
            x = pd.to_numeric(donors[c], errors="coerce").dropna()
            if len(x):
                num[c[4:]] = {"n": len(x), "mean": float(x.mean()), "sd": float(x.std(ddof=1)) if len(x) > 1 else None,
                              "min": float(x.min()), "max": float(x.max())}
    out["numeric"] = num
    return out
