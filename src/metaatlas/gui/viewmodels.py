"""View-models of the GUI sections (task M7.0, decision D1). No Qt here.

Each section's state, actions and plots live in a view-model that talks only to a service
(`LocalService` or `RestService`). The Qt widgets (`metaatlas.gui.sections`) only bind to
view-models: they show what a view-model holds and call its actions. So a web front end
can reuse every view-model unchanged (VV-GUI-04 checks that no view-model imports Qt), and
each GUI action is the corresponding service call (VV-GUI-01).

A view-model tells its views about changes through `subscribe(callback)`; the callback gets
the name of what changed.
"""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import yaml

from . import plotspec as ps


class ViewModel:
    def __init__(self, service):
        self.service = service
        self._subs = []
        self.error: str | None = None

    def subscribe(self, callback):
        self._subs.append(callback)
        return callback

    def changed(self, what: str):
        for cb in list(self._subs):
            cb(what)

    def _try(self, fn, *a, **kw):
        """Run a service call; keep its error for the view instead of raising."""
        from ..service import ServiceError
        try:
            self.error = None
            return fn(*a, **kw)
        except ServiceError as e:
            self.error = str(e)
            self.changed("error")
            return None


# ---- Atlas ---------------------------------------------------------------------------------


class AtlasVM(ViewModel):
    """The atlas browser: Atlas → Cohorts → Donors → Specimens → Regions → Datasets, with
    filters and counts at every node, and the donor × modality coverage grid (M7.2)."""

    def __init__(self, service):
        super().__init__(service)
        self.release = None
        self.data = None
        self.coverage_rows = []
        self.filters = {"text": "", "modality": [], "qc": [], "site": [], "region": ""}
        self.selected = None

    def load(self, release=None):
        self.release = release
        self.data = self._try(self.service.tree, release=release)
        self.coverage_rows = self._try(self.service.coverage, release=release) or []
        self.changed("tree")

    def set_filter(self, **kw):
        bad = set(kw) - set(self.filters)
        if bad:
            raise KeyError(f"unknown filters {sorted(bad)}")
        self.filters.update(kw)
        self.changed("tree")

    def options(self) -> dict:
        ds = (self.data or {}).get("datasets", [])
        return {"modality": sorted({d["modality"] for d in ds if d.get("modality")}),
                "qc": sorted({d["qc"] for d in ds if d.get("qc")}),
                "site": sorted({d["batch.site"] for d in ds if d.get("batch.site")}),
                "release": [r["tag"] for r in (self._try(self.service.releases) or [])]}

    def datasets(self) -> list[dict]:
        """The datasets that pass the filters."""
        f = self.filters
        out = []
        for d in (self.data or {}).get("datasets", []):
            if f["modality"] and d.get("modality") not in f["modality"]:
                continue
            if f["qc"] and d.get("qc") not in f["qc"]:
                continue
            if f["site"] and d.get("batch.site") not in f["site"]:
                continue
            if f["region"] and f["region"] != d.get("region.uberon"):
                continue
            if f["text"]:
                t = f["text"].lower()
                if not any(t in str(d.get(k) or "").lower() for k in ("id", "donor", "specimen", "region", "modality")):
                    continue
            out.append(d)
        return out

    def nodes(self) -> list[dict]:
        """The tree: each node {kind, id, label, count (datasets under it), children}."""
        data = self.data or {}
        ds = self.datasets()
        by_region, by_specimen, by_donor = defaultdict(list), defaultdict(list), defaultdict(list)
        for d in ds:
            by_region[d.get("region") or f"{d['specimen']}:whole"].append(d)
            by_specimen[d["specimen"]].append(d)
            by_donor[d["donor"]].append(d)
        regions = defaultdict(list)
        for r in data.get("regions", []):
            regions[r["specimen"]].append(r)
        specimens = defaultdict(list)
        for s in data.get("specimens", []):
            specimens[s["donor"]].append(s)
        donors = {d["id"]: d for d in data.get("donors", [])}
        filtered = any(bool(v) for v in self.filters.values())

        def ds_node(d):
            return {"kind": "dataset", "id": d["id"], "label": f"{d['id']}  ({d['modality']}, QC {d['qc']})",
                    "count": 1, "children": []}

        def region_node(r):
            items = by_region.get(r["id"], [])
            label = f"{r['id']}  {r.get('label') or r.get('uberon') or ''}".rstrip()
            return {"kind": "region", "id": r["id"], "label": label, "count": len(items),
                    "children": [ds_node(d) for d in items]}

        def specimen_node(s):
            kids = [region_node(r) for r in regions.get(s["id"], [])]
            whole = by_region.get(f"{s['id']}:whole", [])
            kids += [ds_node(d) for d in whole]
            kids = [k for k in kids if k["count"] or not filtered]
            return {"kind": "specimen", "id": s["id"], "label": s["id"], "count": len(by_specimen.get(s["id"], [])),
                    "children": kids}

        def donor_node(did):
            d = donors.get(did, {"id": did})
            kids = [specimen_node(s) for s in specimens.get(did, [])]
            kids = [k for k in kids if k["count"] or not filtered]
            info = ", ".join(str(d[k]) for k in ("sex", "age_band", "site") if d.get(k))
            return {"kind": "donor", "id": did, "label": f"{did}  ({info})" if info else did,
                    "count": len(by_donor.get(did, [])), "children": kids}

        cohorts = []
        for c in data.get("cohorts", []):
            kids = [donor_node(d) for d in c.get("donors", [])]
            kids = [k for k in kids if k["count"] or not filtered]
            cohorts.append({"kind": "cohort", "id": c["id"], "label": f"{c['id']}  {c.get('name') or ''}".rstrip(),
                            "count": sum(k["count"] for k in kids), "children": kids})
        all_donors = [donor_node(d) for d in sorted(donors)]
        all_donors = [k for k in all_donors if k["count"] or not filtered]
        atlas = ", ".join(data.get("atlases", [])) or "Atlas"
        return [{"kind": "atlas", "id": atlas, "label": f"{atlas}" + (f"  (release {self.release})" if self.release else ""),
                 "count": len(ds), "children": [
                     {"kind": "group", "id": "cohorts", "label": "Cohorts", "count": len(ds), "children": cohorts},
                     {"kind": "group", "id": "donors", "label": "All donors", "count": len(ds), "children": all_donors}]}]

    def coverage_spec(self) -> dict:
        rows = self.coverage_rows
        mods = set(self.filters["modality"])
        if mods:
            rows = [r for r in rows if r["modality"] in mods]
        return ps.coverage_grid(rows)

    def select(self, kind, id_):
        self.selected = {"kind": kind, "id": id_}
        self.changed("selected")


# ---- Cohorts -------------------------------------------------------------------------------


class CohortsVM(ViewModel):
    """The cohort builder: existing cohorts, a draft (static list and/or a donor query),
    its members and the covariate balance of cohorts side by side (M7.3)."""

    COVARIATES = ("sex", "age_band", "site")

    def __init__(self, service):
        super().__init__(service)
        self.release = None
        self.cohorts = []
        self.draft = {"id": "", "name": "", "query": "", "donors": []}
        self.preview_result = None
        self.compare = []
        self.balance = {}

    def load(self, release=None):
        self.release = release
        self.cohorts = self._try(self.service.cohorts, release=release) or []
        self.changed("cohorts")

    def set_draft(self, **kw):
        self.draft.update(kw)
        self.changed("draft")

    def preview(self):
        body = {"query": self.draft.get("query") or None, "donors": self.draft.get("donors") or [],
                "release": self.release}
        self.preview_result = self._try(self.service.cohort_preview, body)
        self.changed("preview")
        return self.preview_result

    def set_compare(self, ids):
        self.compare = list(ids)
        self.balance = (self._try(self.service.cohort_balance, cohort=self.compare, release=self.release) or {}) \
            if self.compare else {}
        if self.preview_result and self.draft.get("id"):
            self.balance[f"{self.draft['id']} (draft)"] = self.preview_result["balance"] | {"size": self.preview_result["size"]}
        self.changed("balance")

    def balance_specs(self) -> list[dict]:
        return [ps.balance_bars(self.balance, c) for c in self.COVARIATES] if self.balance else []

    def numeric_table(self) -> list[dict]:
        rows = []
        for c, b in self.balance.items():
            for cov, s in (b.get("numeric") or {}).items():
                rows.append({"cohort": c, "covariate": cov, **s})
        return rows

    def manifest_row(self) -> str:
        """The draft as a row of the manifest's cohorts.csv (cohorts are curated records)."""
        d = self.draft
        if not d.get("id"):
            raise ValueError("the cohort needs an id")
        cells = [d["id"], d.get("name") or "", ";".join(d.get("donors") or []), d.get("query") or ""]
        return ",".join('"' + c.replace('"', '""') + '"' if ("," in c or '"' in c) else c for c in cells)


# ---- Datasets ------------------------------------------------------------------------------


class DatasetsVM(ViewModel):
    """Datasets: a filtered list, and one dataset's metadata, files, channels, object table
    and results; "Open in IBIF napari" (M7.4). For Xenium datasets (E1.8): QC, and the cells
    at their positions coloured by cell type or by a gene. For Visium datasets (E2.4): the
    spots at their true size over the tissue image (`image_res`: lowres, hires or none), and
    their spatial statistics (E2.6)."""

    def __init__(self, service):
        super().__init__(service)
        self.release = None
        self.where = ""
        self.cohorts = []
        self.rows = []
        self.current = None
        self.objects = None
        self.qc = None
        self.spatial = None
        self.embedding = None
        self.genes = []
        self.color = "cell_type"
        self.basis = None
        self.image_res = "lowres"
        self.sstats = None                 # Visium spatial statistics (E2.6)

    COUNT_MODALITIES = ("xenium", "snrnaseq", "scrnaseq", "visium")

    @property
    def is_xenium(self) -> bool:
        return bool(self.current) and (self.current.get("record") or {}).get("modality") == "xenium"

    @property
    def is_visium(self) -> bool:
        return bool(self.current) and (self.current.get("record") or {}).get("modality") == "visium"

    @property
    def is_spatial(self) -> bool:
        """The Spatial view applies: Xenium cells, or Visium spots."""
        return self.is_xenium or self.is_visium

    @property
    def has_counts(self) -> bool:
        return bool(self.current) and (self.current.get("record") or {}).get("modality") in self.COUNT_MODALITIES

    def _quiet(self, fn, *a, **kw):
        """A call whose 'not available' (404) answer is normal: None, without an error shown."""
        from ..service import ServiceError
        try:
            return fn(*a, **kw)
        except ServiceError as e:
            if e.status == 404:
                return None
            self.error = str(e)
            self.changed("error")
            return None

    def load_qc(self):
        self.qc = self._quiet(self.service.dataset_qc, self.current["id"], release=self.release) \
            if self.has_counts else None
        self.changed("qc")
        return self.qc

    def show_embedding(self, basis=None, color=None, max_points=50000):
        """The dataset's embedding (E2.1), coloured by a column or `gene:<symbol>`."""
        if not self.has_counts:
            self.embedding = None
        else:
            self.basis = basis or self.basis or "umap"
            self.color = color or self.color
            self.embedding = self._try(self.service.dataset_embedding, self.current["id"], basis=self.basis,
                                       color=self.color, max_points=max_points) if basis or color else \
                self._quiet(self.service.dataset_embedding, self.current["id"], basis=self.basis, color=self.color,
                            max_points=max_points)
            if self.embedding is None and basis is None and color is None:
                self.basis = None
        self.changed("embedding")
        return self.embedding

    def bin_cells(self, ix, iy, bins=200):
        """The cells behind a clicked bin of the embedding (drill-down)."""
        return self._try(self.service.dataset_bin, self.current["id"], view=self.basis or "umap", ix=ix, iy=iy,
                         bins=bins)

    def find_genes(self, q=""):
        self.genes = (self._try(self.service.dataset_genes, self.current["id"], q=q or None, limit=50) or {}).get(
            "genes", []) if self.has_counts else []
        self.changed("genes")
        return self.genes

    def colour_by(self, color="cell_type", max_points=20000, image_res=None):
        """`color`: an object table column, or `gene:<symbol>`. Visium: the spot map, over the
        image at `image_res` (lowres, hires or none)."""
        if not self.current or not (self.current.get("objects")):
            self.spatial = None
        elif self.is_visium:
            self.color = color
            self.image_res = image_res or self.image_res
            self.spatial = self._try(self.service.dataset_spots, self.current["id"], color=color, res=self.image_res)
        else:
            self.color = color
            self.spatial = self._try(self.service.dataset_spatial, self.current["id"], color=color,
                                     max_points=max_points)
        self.changed("spatial")
        return self.spatial

    def spatial_stats(self, genes=None, result=None, radius_um=150.0):
        """Visium (E2.6): Moran's I of genes (None: every gene, the highest shown) and, with a
        deconvolution `result`, the neighbourhood enrichment between its types."""
        self.sstats = None
        if self.is_visium and self.has_counts:
            g = ",".join(genes) if isinstance(genes, (list, tuple)) else genes
            self.sstats = self._try(self.service.dataset_spatial_stats, self.current["id"], genes=g or None,
                                    result=result or None, radius_um=radius_um)
        self.changed("sstats")
        return self.sstats

    def search(self, where="", cohorts=(), release=None):
        self.where, self.cohorts, self.release = where, list(cohorts), release
        self.rows = self._try(self.service.datasets, where=where or None, cohort=self.cohorts or None,
                              release=release) or []
        self.changed("rows")

    def open(self, dataset):
        self.current = self._try(self.service.dataset, dataset, release=self.release)
        self.objects = self._try(self.service.dataset_objects, dataset, limit=50) if self.current and \
            self.current.get("objects") else None
        self.qc = self.spatial = self.embedding = None
        self.genes = []
        self.color = "cell_type"
        self.basis = None
        self.changed("current")
        if self.has_counts:
            self.load_qc()
            self.show_embedding()
        if self.is_spatial:
            self.colour_by("cell_type")
        return self.current

    def napari_request(self) -> dict:
        """What "Open in IBIF napari" needs: the image files, object labels, voxel size, phenotypes."""
        if not self.current:
            raise ValueError("no dataset is open")
        r = self.current["record"]
        files = self.current["files"]
        obj = self.current.get("objects") or {}
        voxel = [r.get("voxel_z_um"), r.get("voxel_y_um"), r.get("voxel_x_um")]
        return {"dataset": self.current["id"],
                "images": [f["path"] for f in files if f.get("role") in ("raw", "image")],
                "tables": [f["path"] for f in files if f.get("role") == "table"],
                "workspace": (obj.get("napari") or {}).get("workspace") if isinstance(obj.get("napari"), dict) else obj.get("napari"),
                "labels": obj.get("labels") or {}, "voxel_um": voxel,
                "channels": [c["name"] for c in self.current["channels"]],
                "visium": (obj.get("napari") or {}).get("visium") if isinstance(obj.get("napari"), dict) else None}


# ---- Genes (E2) ------------------------------------------------------------------------------


class GenesVM(ViewModel):
    """Genes across datasets (E2.2): a dot plot, a heat map (per type, or per donor within a
    type) and a donor-aware violin with its pseudobulk test, over a selection of datasets;
    types are the datasets' labels or atlas types through an integration run."""

    def __init__(self, service):
        super().__init__(service)
        self.release = None
        self.cohorts = []
        self.modality = ["snrnaseq"]
        self.integration = None          # {"name", "run"} or None
        self.depth = None
        self.types = []
        self.suggestions = []
        self.result = None
        self.kind = None

    def body(self, **extra) -> dict:
        b = {"release": self.release, "modality": self.modality or None, "cohorts": self.cohorts or None}
        if self.integration:
            b.update(integration=self.integration, depth=self.depth)
        if self.types:
            b["types"] = self.types
        return {k: v for k, v in {**b, **extra}.items() if v is not None}

    def search(self, q):
        self.suggestions = [g["symbol"] for g in (self._try(self.service.genes, q, limit=20) or [])] if q else []
        self.changed("suggestions")
        return self.suggestions

    def dotplot(self, genes):
        self.kind = "dotplot"
        self.result = self._try(self.service.dotplot, self.body(genes=list(genes)))
        self.changed("result")
        return self.result

    def heatmap(self, genes, type_=None):
        self.kind = "heatmap"
        self.result = self._try(self.service.heatmap, self.body(genes=list(genes), type=type_ or None))
        self.changed("result")
        return self.result

    def violin(self, gene, contrast=None):
        self.kind = "violin"
        self.result = self._try(self.service.violin, self.body(gene=gene, contrast=list(contrast) if contrast else None))
        self.changed("result")
        return self.result

    def region_summary(self, gene=None, result=None, type_=None):
        """A gene, or a deconvolved type's proportion (`result` method@reference), per region and donor."""
        self.kind = "region summary"
        b = {k: v for k, v in self.body(gene=gene, result=result, type=type_).items() if k not in ("integration", "depth")}
        if type_:
            b.pop("types", None)
        self.result = self._try(self.service.region_summary, b)
        self.changed("result")
        return self.result


# ---- Analyses ------------------------------------------------------------------------------


class AnalysesVM(ViewModel):
    """Unsupervised analysis runs (E4.12): a run's embedding coloured by cluster, donor, batch,
    gene, state or pseudotime; its stability, markers and flagged clusters; a trajectory's
    progression per donor and a gene along pseudotime per cohort with donor points."""

    def __init__(self, service):
        super().__init__(service)
        self.runs = []
        self.current = None          # (name, run)
        self.summary = None
        self.embedding = None
        self.trajectory = None
        self.map = None
        self.pairs = []
        self.match = None

    def load(self):
        self.runs = self._try(self.service.analyses) or []
        self.changed("runs")
        return self.runs

    def open(self, name, run):
        self.current = (name, run)
        self.summary = self._try(self.service.analysis_run, name, run)
        self.changed("summary")
        return self.summary

    def color(self, color="cluster", space="integrated"):
        if not self.current:
            return None
        self.embedding = self._try(self.service.analysis_embedding, *self.current, color=color, space=space)
        self.changed("embedding")
        return self.embedding

    def lineage(self, trajectory, gene=None, bins=10):
        if not self.current:
            return None
        kw = {"bins": bins, **({"gene": gene} if gene else {})}
        self.trajectory = self._try(self.service.analysis_trajectory, *self.current, trajectory, **kw)
        self.changed("trajectory")
        return self.trajectory

    def tissue(self, dataset, color="cluster"):
        """A spatial dataset of the run at the tissue, coloured by cluster, state or pseudotime."""
        if not self.current:
            return None
        self.map = self._try(self.service.analysis_map, *self.current, dataset=dataset, color=color)
        self.changed("map")
        return self.map

    def correspondences(self):
        self.pairs = self._try(self.service.analysis_correspondences) or []
        self.changed("correspondences")
        return self.pairs

    def correspondence(self, cid):
        self.match = self._try(self.service.analysis_correspondence, cid)
        self.changed("correspondence")
        return self.match


# ---- Pipelines -----------------------------------------------------------------------------


class PipelinesVM(ViewModel):
    """The pipeline registry: versions, a version's spec and contract, diffs (M7.5)."""

    def __init__(self, service):
        super().__init__(service)
        self.rows = []
        self.current = None
        self.diff_rows = []

    def load(self):
        self.rows = self._try(self.service.pipelines) or []
        self.changed("rows")

    def open(self, ref):
        self.current = self._try(self.service.pipeline, ref)
        self.changed("current")
        return self.current

    def diff(self, a, b):
        self.diff_rows = self._try(self.service.pipeline_diff, a, b) or []
        self.changed("diff")
        return self.diff_rows

    def import_file(self, path, note="") -> dict | None:
        """Register a pipeline from a spec file (YAML / JSON, protocols inlined) or a bare
        `.vtea.json` protocol (wrapped as a one-step vtea-core pipeline)."""
        import re

        from ..pipelines.spec import INFORMATIONAL_PROTOCOL_KEYS, load
        path = Path(path)
        if path.name.lower().endswith(".vtea.json"):
            protocol = json.loads(path.read_text(encoding="utf-8"))
            for k in INFORMATIONAL_PROTOCOL_KEYS:
                protocol.pop(k, None)
            name = re.sub(r"[^A-Za-z0-9_.\-]", "-", path.name[: -len(".vtea.json")]).strip("-.") or "vtea-protocol"
            from ..pipelines.spec import PipelineSpec
            versions = [int(r["version"]) for r in self.rows if r.get("name") == name]
            spec = {"name": name, "version": max(versions, default=0) + 1, "adapter": "vtea-core",
                    "description": f"Imported from {path.name}",
                    "steps": [{"protocol": protocol, "protocol_file": path.name}]}
            if versions:   # the same protocol again is the latest version, not a new one
                latest = self._try(self.service.pipeline, f"{name}@{max(versions)}")
                if latest and latest["hash"] == PipelineSpec(**spec).hash():
                    spec["version"] = max(versions)
        else:
            spec = load(path).model_dump(mode="json")
        rec = self._try(self.service.register_pipeline, {"spec": spec, "note": note or f"imported from {path.name}"})
        if rec:
            self.load()
        return rec

    def spec_yaml(self) -> str:
        return yaml.safe_dump(self.current["spec"], sort_keys=False, allow_unicode=True) if self.current else ""


# ---- Experiment designer -------------------------------------------------------------------


class DesignerVM(ViewModel):
    """The experiment designer: a step-by-step form whose state is an experiment spec;
    the plan (datasets used or not and why, cost, confounding) before Run (M7.6)."""

    STEPS = ("source", "select", "outcomes", "design", "executor")

    def __init__(self, service):
        super().__init__(service)
        self.spec = {"name": "", "release": "", "source": {"objects": "ingested"},
                     "select": {"cohorts": [], "modality": [], "qc": ["passed"]},
                     "design": {"outcomes": [{"composition": {}}], "contrasts": [], "covariates": [], "batch": []},
                     "executor": {}}
        self.plan = None
        self.job = None

    def set(self, path: str, value):
        """Set a field by a dotted path, e.g. set("select.cohorts", ["REF", "AKI"])."""
        node = self.spec
        keys = path.split(".")
        for k in keys[:-1]:
            node = node.setdefault(k, {})
        node[keys[-1]] = value
        self.plan = None
        self.changed("spec")

    def problems(self) -> list[str]:
        from pydantic import ValidationError

        from ..experiments import ExperimentSpec
        try:
            ExperimentSpec(**self.clean())
            return []
        except ValidationError as e:
            return [f"{'.'.join(str(x) for x in err['loc'])}: {err['msg']}" for err in e.errors()]

    def clean(self) -> dict:
        s = json.loads(json.dumps(self.spec))
        if s.get("source", {}).get("pipeline"):
            s["source"] = {"pipeline": s["source"]["pipeline"]}
        else:
            s["source"] = {"objects": "ingested"}
        return s

    def make_plan(self):
        self.plan = self._try(self.service.experiment_plan, self.clean())
        self.changed("plan")
        return self.plan

    def to_yaml(self) -> str:
        return yaml.safe_dump(self.clean(), sort_keys=False, allow_unicode=True)

    def load_yaml(self, text: str):
        self.spec = yaml.safe_load(text)
        self.plan = None
        self.changed("spec")

    def run(self):
        self.job = self._try(self.service.start_experiment, self.clean())
        self.changed("job")
        return self.job


# ---- Runs ----------------------------------------------------------------------------------


class RunsVM(ViewModel):
    """Pipeline runs and background jobs, with per-dataset progress; cancel (M7.7)."""

    def __init__(self, service):
        super().__init__(service)
        self.runs = []
        self.jobs = []
        self.current = None

    def refresh(self):
        self.runs = self._try(self.service.runs) or []
        self.jobs = self._try(self.service.jobs) or []
        self.changed("runs")

    def open(self, run_id):
        self.current = self._try(self.service.run, run_id)
        self.changed("current")
        return self.current

    def datasets_table(self) -> list[dict]:
        if not self.current:
            return []
        rows = []
        for r in self.current.get("results", []):
            steps = r.get("steps") or []
            rows.append({"dataset": r.get("dataset"), "status": r.get("status"), "steps": len(steps),
                         "cached": sum(1 for s in steps if s.get("cached")), "error": r.get("error") or ""})
        return rows

    def cancel(self, run_id):
        return self._try(self.service.cancel_run, run_id)


# ---- Results -------------------------------------------------------------------------------


MODEL_ORDER = ["propeller", "dirichlet-multinomial", "bayesian", "mixed", "donor-mean", "spatial z"]


class ResultsVM(ViewModel):
    """Results of an experiment run: forest plots per contrast, composition per donor,
    volcano, donor strip plots; every point leads to its donor's datasets (M7.8)."""

    def __init__(self, service):
        super().__init__(service)
        self.experiments = []
        self.data = None
        self.drill = None

    def load(self):
        self.experiments = self._try(self.service.experiments) or []
        self.changed("experiments")

    def open(self, name, run, variant="base"):
        self.data = self._try(self.service.experiment_results, name, run, variant=variant)
        self.changed("data")
        return self.data

    def choices(self) -> dict:
        res = (self.data or {}).get("results") or []
        return {"outcome": sorted({r["outcome"] for r in res}), "contrast": sorted({r["contrast"] for r in res}),
                "model": sorted({r["model"] for r in res}, key=lambda m: (m not in MODEL_ORDER,
                                                                          MODEL_ORDER.index(m) if m in MODEL_ORDER else 0, m)),
                "kind": sorted({r["kind"] for r in res})}

    def tests(self, outcome=None, contrast=None, model=None) -> list[dict]:
        res = (self.data or {}).get("results") or []
        return [r for r in res if (outcome is None or r["outcome"] == outcome) and
                (contrast is None or r["contrast"] == contrast) and (model is None or r["model"] == model)]

    def forest_spec(self, outcome, contrast, model) -> dict:
        rows = []
        for r in self.tests(outcome, contrast, model):
            if r.get("reference") is True:
                continue
            label = r.get("cell_type") or r.get("feature") or "all"
            if r.get("feature") and r.get("cell_type"):
                label = f"{r['cell_type']}"
            sig = (r.get("q") is not None and r["q"] < 0.05) if r.get("credible") is None else bool(r.get("credible"))
            rows.append({"cell_type": label, "estimate": r.get("estimate"), "ci_low": r.get("ci_low"),
                         "ci_high": r.get("ci_high"), "q": r.get("q"), "significant": sig})
        scale = next((r.get("scale") for r in self.tests(outcome, contrast, model) if r.get("scale")), "estimate")
        return ps.forest(rows, title=f"{contrast} · {model} (outcome {outcome})", xtitle=f"{scale} (95% CI)")

    def composition_spec(self, outcome=0) -> dict:
        rows = [r for r in (self.data or {}).get("composition") or [] if r.get("outcome", 0) == outcome]
        return ps.composition_bars(rows)

    def volcano_spec(self, contrast=None) -> dict:
        return ps.volcano([r for r in self.tests(contrast=contrast) if r.get("p") is not None and r.get("reference") is not True])

    def strip_spec(self, outcome, cell_type=None, color=None) -> dict:
        feats = [r for r in (self.data or {}).get("features") or [] if r.get("outcome") == outcome and
                 (cell_type is None or r.get("cell_type") == cell_type)]
        design = {d["unit"]: d for d in (self.data or {}).get("design") or []}
        rows = [{**design.get(r["unit"], {}), **r} for r in feats]
        title = f"{feats[0]['feature']}" + (f" · {cell_type}" if cell_type else "") if feats else "Donor values"
        return ps.strip(rows, value="mean", group="group", color=color, title=title)

    def drill_down(self, row: dict, select: dict | None) -> list[dict]:
        """A clicked point: the datasets behind it (a donor's, or a cell type's tests)."""
        if not select or select.get("field") not in row:
            return []
        value = row[select["field"]]
        if select.get("kind") == "donor":
            used = [d for d in (self.data or {}).get("datasets") or [] if d.get("unit") == value and d.get("selected")]
            self.drill = {"kind": "donor", "id": value, "datasets": used}
        else:
            self.drill = {"kind": select.get("kind"), "id": value,
                          "tests": [r for r in (self.data or {}).get("results") or [] if r.get("cell_type") == value]}
        self.changed("drill")
        return self.drill.get("datasets") or self.drill.get("tests") or []


# ---- Integration ---------------------------------------------------------------------------


class IntegrationVM(ViewModel):
    """The cell type hierarchy and mapping editor (with CL lookup), the donor × modality
    table and concordance plots (M7.9)."""

    def __init__(self, service):
        super().__init__(service)
        self.hierarchy = {"nodes": [], "mappings": []}
        self.check_result = None
        self.labels = []
        self.runs = []
        self.data = None
        self.job = None

    def load(self, release=None):
        self.labels = self._try(self.service.integration_labels, release=release) or []
        self.runs = self._try(self.service.integrations) or []
        self.changed("labels")

    def set_hierarchy(self, h: dict):
        self.hierarchy = {"nodes": list(h.get("nodes") or []), "mappings": list(h.get("mappings") or [])}
        self.check()

    def add_node(self, name, cl, parent=None):
        self.hierarchy["nodes"].append({"name": name, "cl": cl, **({"parent": parent} if parent else {})})
        self.check()

    def remove_node(self, name):
        self.hierarchy["nodes"] = [n for n in self.hierarchy["nodes"] if n["name"] != name]
        self.check()

    def map_label(self, source, label, to, reason=""):
        self.hierarchy["mappings"] = [m for m in self.hierarchy["mappings"]
                                      if not (m["source"] == source and m["label"] == label)]
        m = {"source": source, "label": label, "to": to}
        if to is None:
            m["reason"] = reason or "unmapped"
        self.hierarchy["mappings"].append(m)
        self.check()

    def check(self):
        self.check_result = self._try(self.service.hierarchy_check, self.hierarchy)
        self.changed("hierarchy")
        return self.check_result

    def label_table(self) -> list[dict]:
        """Every label found in the object tables, and where it maps now."""
        maps = {(m["source"], m["label"]): m for m in self.hierarchy["mappings"]}
        out = []
        for r in self.labels:
            m = maps.get((r["source"], r["label"]))
            out.append({**r, "to": (m or {}).get("to"), "status": "unmapped (reason)" if m and m.get("to") is None
                        else ("mapped" if m else "no mapping"), "reason": (m or {}).get("reason", "")})
        return out

    def lookup(self, text, limit=20):
        return self._try(self.service.cl_lookup, text, limit=limit) or []

    def hierarchy_yaml(self) -> str:
        return yaml.safe_dump(self.hierarchy, sort_keys=False, allow_unicode=True)

    def run(self, spec: dict):
        body = {**spec, "hierarchy": self.hierarchy}
        self.job = self._try(self.service.start_integration, body)
        self.changed("job")
        return self.job

    def open(self, name, run):
        self.data = self._try(self.service.integration_results, name, run)
        self.changed("data")
        return self.data

    def nodes_with_concordance(self, depth=None) -> list[dict]:
        rows = (self.data or {}).get("concordance") or []
        return [r for r in rows if depth is None or r["depth"] == depth]

    def concordance_specs(self, node, depth) -> tuple[dict, dict]:
        conc = [r for r in self.nodes_with_concordance(depth) if r["node"] == node]
        if not conc:
            raise ValueError(f"no concordance for {node!r} at depth {depth}")
        c = conc[0]
        a, b = c["a"], c["b"]
        props = [r for r in (self.data or {}).get("proportions") or [] if r["depth"] == depth and r["node"] == node]
        by = defaultdict(dict)
        for r in props:
            by[r["donor"]][r["modality"]] = r["proportion"]
        rows = [{"donor": d, a: v.get(a), b: v.get(b)} for d, v in sorted(by.items())
                if v.get(a) is not None and v.get(b) is not None]
        return (ps.concordance(rows, a, b, node),
                ps.bland_altman(rows, a, b, c["bias"], c["loa_low"], c["loa_high"], node))

    def bias_forest(self, depth) -> dict:
        rows = [{"cell_type": r["node"], "estimate": r["bias"], "ci_low": r["bias_low"], "ci_high": r["bias_high"],
                 "q": r.get("q_hierarchical"), "significant": bool(r.get("bias_significant"))}
                for r in self.nodes_with_concordance(depth)]
        title = f"Bias ({rows and self.nodes_with_concordance(depth)[0]['b']} − {rows and self.nodes_with_concordance(depth)[0]['a']}), depth {depth}"
        return ps.forest(rows, title=title, xtitle="Bias in proportion (95% CI)")

    # -- neighbourhoods (E3.8) --

    def niches(self, name, run, modality=None, dataset=None):
        """A run's neighbourhoods: definition, abundance per donor, concordance, bias factors,
        and (with ``dataset``) the niche map of one section."""
        self.niche_data = self._try(self.service.integration_niches, name, run,
                                    modality=modality, dataset=dataset)
        self.changed("niches")
        return self.niche_data

    def niche_concordance_specs(self, niche, a=None, b=None) -> tuple[dict, dict]:
        """Concordance and Bland–Altman of one niche's abundance between two modalities."""
        d = getattr(self, "niche_data", None) or {}
        conc = [r for r in d.get("concordance") or [] if r["niche"] == niche
                and (a is None or r["a"] == a) and (b is None or r["b"] == b)]
        if not conc:
            raise ValueError(f"no concordance for niche {niche!r}")
        c = conc[0]
        a, b = c["a"], c["b"]
        by = defaultdict(dict)
        for r in d.get("abundance") or []:
            if r["niche"] == niche:
                by[r["donor"]][r["modality"]] = r["proportion"]
        rows = [{"donor": k, a: v[a], b: v[b]} for k, v in sorted(by.items()) if a in v and b in v]
        return (ps.concordance(rows, a, b, niche),
                ps.bland_altman(rows, a, b, c["bias"], c["loa_low"], c["loa_high"], niche))

    def dataset_of(self, donor, modality) -> str | None:
        """The first dataset of a donor in a modality (a picked donor opens its map)."""
        mod = modality.split(":")[0]
        for r in (getattr(self, "niche_data", None) or {}).get("datasets") or []:
            if r["donor"] == donor and r["modality"] == mod:
                return r["dataset"]
        return None


# ---- Export --------------------------------------------------------------------------------


class ExportVM(ViewModel):
    """Exports: figures (SVG / PNG / PDF) from plot specifications, tables (CSV), the run
    report, and a run as an RO-Crate folder (M7.10)."""

    def figure(self, spec: dict, path) -> Path:
        from .mplrender import save
        path = Path(path)
        if path.suffix.lower() not in (".svg", ".png", ".pdf"):
            raise ValueError("figures are .svg, .png or .pdf")
        return Path(save(spec, path))

    def spec_json(self, spec: dict, path) -> Path:
        """The specification itself (Vega-Lite JSON): opens in the Vega editor or the web app."""
        path = Path(path)
        path.write_text(json.dumps(ps.validate(spec), indent=1), encoding="utf-8")
        return path

    def table(self, rows: list[dict], path) -> Path:
        import pandas as pd
        path = Path(path)
        pd.DataFrame(rows).to_csv(path, index=False)
        return path

    def crate(self, run_folder, out) -> Path:
        """Copy an experiment run folder and describe it with ro-crate-metadata.json."""
        import shutil
        src, out = Path(run_folder), Path(out)
        if out.exists():
            raise FileExistsError(f"{out} exists")
        shutil.copytree(src, out)
        rec = json.loads((src / "run.json").read_text(encoding="utf-8")) if (src / "run.json").exists() else {}
        files = sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file())
        graph = [{"@id": "ro-crate-metadata.json", "@type": "CreativeWork", "about": {"@id": "./"},
                  "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"}},
                 {"@id": "./", "@type": "Dataset", "name": f"{rec.get('experiment', src.parent.name)} run {rec.get('run_id', src.name)}",
                  "description": "A metaatlas experiment run: spec, design, aggregates, statistics and provenance.",
                  "datePublished": rec.get("finished"), "hasPart": [{"@id": f} for f in files]}]
        graph += [{"@id": f, "@type": "File", "encodingFormat": _mime(f)} for f in files]
        (out / "ro-crate-metadata.json").write_text(json.dumps({"@context": "https://w3id.org/ro/crate/1.1/context",
                                                                "@graph": graph}, indent=1), encoding="utf-8")
        return out


def _mime(name):
    return {".csv": "text/csv", ".json": "application/json", ".yaml": "application/yaml", ".md": "text/markdown",
            ".html": "text/html", ".png": "image/png", ".svg": "image/svg+xml"}.get(Path(name).suffix.lower(),
                                                                                  "application/octet-stream")
