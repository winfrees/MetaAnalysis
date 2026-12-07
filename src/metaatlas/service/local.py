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
    return jsonable(pd.read_csv(p)) if p.exists() and p.stat().st_size else []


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
        """A Xenium dataset's QC: the metrics, their limits, passed or failed with the reasons, and the bundle summary."""
        from ..io import AdapterError
        from ..io.xenium import DEFAULT_LIMITS, qc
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

    @endpoint("GET", "/datasets/{dataset}/spatial", "datasets")
    def dataset_spatial(self, dataset: str, color: str = "cell_type", max_points: int = 20000,
                        bins: int = 120) -> dict:
        """Cells at their positions (µm), coloured by an object table column (default the cell type) or by a gene's counts (`gene:LRP2`). Above `max_points` cells the cells are binned on a square grid: each bin gives its cells and the mean value (or the most common type). Includes the plot specification."""
        import numpy as np

        from ..gui import plotspec
        from ..io import AdapterError
        from ..objects import ObjectStore
        if not self.catalog.store_dir:
            raise ServiceError("this catalogue has no store folder for object tables")
        try:
            t = ObjectStore.of(self.catalog).read(dataset)
        except AdapterError as e:
            raise ServiceError(str(e), 404) from e
        if not {"centroid_x_um", "centroid_y_um"} <= set(t.columns) or t["centroid_x_um"].isna().all():
            raise ServiceError(f"{dataset}: the object table has no positions", 404)
        x, y = t["centroid_x_um"].to_numpy(float), t["centroid_y_um"].to_numpy(float)
        if color.startswith("gene:"):
            gene = color[5:]
            es = self._expression()
            if not es.has(dataset):
                raise ServiceError(f"{dataset} has no counts in the expression store", 404)
            if gene not in es.measured(dataset):
                raise ServiceError(f"{dataset} does not measure {gene!r} (not on its panel)", 404)
            ids = [str(c) for c in es.cell_ids(dataset)]
            obj_ids = t["cells: cell_id"].astype(str).tolist() if "cells: cell_id" in t.columns else ids
            if obj_ids != ids:
                raise ServiceError(f"{dataset}: the object table and the expression store disagree on the cells; "
                                   "ingest it again", 409)
            v, kind, label = es.genes(dataset, [gene])[gene].to_numpy(float), "quantitative", f"{gene} counts"
        else:
            if color not in t.columns:
                raise ServiceError(f"{dataset}: the object table has no column {color!r}", 404)
            col = t[color]
            if col.dtype.kind in "biuf":
                v, kind = col.to_numpy(float), "quantitative"
            else:
                v, kind = col.fillna("(none)").astype(str).to_numpy(), "nominal"
            label = color
        n = len(t)
        ok = np.isfinite(x) & np.isfinite(y)
        if n <= max(1, int(max_points)):
            rows = [{"x": float(a), "y": float(b), "value": (float(c) if kind == "quantitative" else c)}
                    for a, b, c in zip(x[ok], y[ok], v[ok], strict=True)]
            mode = "points"
        else:
            nb = max(2, min(int(bins), 1000))
            x0, x1, y0, y1 = x[ok].min(), x[ok].max(), y[ok].min(), y[ok].max()
            size = max(x1 - x0, y1 - y0) / nb or 1.0
            ix, iy = np.floor((x[ok] - x0) / size).astype(int), np.floor((y[ok] - y0) / size).astype(int)
            frame = pd.DataFrame({"ix": ix, "iy": iy, "v": v[ok]})
            if kind == "quantitative":
                g = frame.groupby(["ix", "iy"])["v"].agg(["size", "mean"]).reset_index()
                vals = g["mean"].to_numpy(float)
            else:
                g = frame.groupby(["ix", "iy"])["v"].agg(["size", lambda s: s.value_counts().index[0]]).reset_index()
                g.columns = ["ix", "iy", "size", "mode"]
                vals = g["mode"].to_numpy()
            rows = [{"x": float(x0 + (a + 0.5) * size), "y": float(y0 + (b + 0.5) * size), "cells": int(c),
                     "value": (float(val) if kind == "quantitative" else val)}
                    for a, b, c, val in zip(g["ix"], g["iy"], g["size"], vals, strict=True)]
            mode = f"bins of {size:.1f} µm"
        spec = plotspec.spatial(rows, kind, label, f"{dataset}: {label}" + ("" if mode == "points" else f" ({mode})"))
        return jsonable({"dataset": dataset, "color": color, "kind": kind, "mode": mode, "cells": int(n),
                         "rows": rows, "spec": spec})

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
        """A run's tables: design, composition, features, spatial, statistics, agreement, influence."""
        f = self._run_folder(name, run)
        rec = json.loads((f / "run.json").read_text(encoding="utf-8"))
        v = f / variant
        out = {"run": rec, "design": _read_csv(f / "design.csv"), "datasets": _read_csv(f / "datasets.csv")}
        for t in ("composition", "features", "spatial"):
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
