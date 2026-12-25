"""The analysis spec (E4.0): what an unsupervised analysis selects, how it reduces, integrates,
clusters, and which trajectories it fits between which cell states.

    metaatlas_analysis_version: 1
    name: kidney-states
    release: r1
    select: {cohorts: [REF, AKI, CKD], modality: [snrnaseq]}
    features: {hvg: 2000}
    reduce: {pcs: 30}
    integrate: {method: harmony, batch: [site]}
    cluster: {resolution: [0.2, 0.5, 1.0], k: 15, stability: {seeds: 3, leave_donors_out: 0.2}}
    states:
      PT: {labels: [PT]}
      PT healthy: {rule: "LRP2 > 4 and HAVCR1 < 3"}
      PT repaired: {rule: "PROM1 > 4"}
      PT failed: {rule: "CCL2 > 4"}
    trajectories:
      - {name: pt-repair, scope: PT, start: PT healthy, ends: [PT repaired, PT failed]}
    seed: 0

**Batch keys** (`integrate.batch`): `dataset`, `site`, `run`, `panel_family`, `modality`, or any
column of the catalogue's dataset view. Correcting by a key that is confounded with the donor
(one dataset per donor) also removes donor-level biology, such as a cohort's shift along a
trajectory: prefer keys that vary within donors or groups (site, run).

**States** are named here, inline, or registered (`StateRegistry`, `name@version`); see
`states.py`. A trajectory runs within its `scope` (a state), from the cluster richest in its
`start` state to those richest in its `ends`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from ..experiments.spec import Selection
from ..pipelines.spec import digest

FORMAT_VERSION = 1
BATCH_COLUMNS = {"dataset": "id", "site": "batch.site", "run": "batch.run", "panel_family": "panel.family",
                 "modality": "modality", "donor": "donor"}


class Features(BaseModel):
    """The feature space (E4.1, `features.py`): `space` auto picks it from the datasets' modality."""
    model_config = ConfigDict(extra="forbid")
    space: Literal["auto", "rna", "xenium", "imaging"] = "auto"
    hvg: int = Field(2000, ge=10)
    genes: list[str] = []                 # a fixed gene list instead of the highly variable genes
    # Xenium
    normalise: Literal["auto", "cp10k", "area"] = "auto"     # auto: per cell area for Xenium, CP10k otherwise
    min_counts: int = Field(0, ge=0)      # cells with fewer transcripts are left out
    # imaging
    markers: list[str] = []               # symbols; default: every marker with an HGNC target on every panel
    stat: str = "mean"
    objects: str | None = None            # e.g. "cells"; default: any
    cofactor: float | dict[str, float] = 150.0    # arcsinh cofactor, or per marker ("*": the default)
    morphology: list[Literal["volume_um3", "area_um2"]] = []
    scale_by: str = "site"                # a batch key, or "none"
    comparability: Literal["assume", "records"] = "assume"   # records: pool only markers with an accepted
                                                            # comparability record (E4.17) covering the sites


class Sketch(BaseModel):
    """Run on a stratified sketch of `cells` cells and project the rest (E4.0, `sketch.py`)."""
    model_config = ConfigDict(extra="forbid")
    cells: int = Field(200_000, ge=100)
    floor: int = Field(50, ge=1)          # at least this many cells per dataset (or all it has)
    k: int = Field(15, ge=1, le=100)      # neighbours that project a cell


class Compute(BaseModel):
    """Where the run goes (E4.0): `metaatlas analyses submit` uses it; the results do not depend on it."""
    model_config = ConfigDict(extra="forbid")
    executor: Literal["local", "slurm"] = "local"
    device: Literal["cpu", "gpu"] = "cpu"   # gpu: plug-ins that can use one (scVI); SLURM asks for a GPU


class Reduce(BaseModel):
    model_config = ConfigDict(extra="forbid")
    pcs: int = Field(30, ge=2, le=200)
    # z-score each feature before PCA (single cells); false keeps the log scale, so the
    # well-expressed genes that tell Visium spots' compositions apart outweigh sparse ones
    scale: bool = True


class Integrate(BaseModel):
    """Harmony on the PCA (default); scVI on the counts (E4.2, the `scvi` extra: a latent space
    of `latent` dimensions replaces the PCA, trained for `epochs` (None: scvi-tools' default)
    on the spec's `compute.device`); or none."""
    model_config = ConfigDict(extra="forbid")
    method: Literal["harmony", "scvi", "none"] = "harmony"
    batch: list[str] = ["site"]
    latent: int = Field(10, ge=2, le=100)
    epochs: int | None = Field(None, ge=1)


class Stability(BaseModel):
    model_config = ConfigDict(extra="forbid")
    seeds: int = Field(3, ge=0, le=20)
    leave_donors_out: float = Field(0.2, ge=0, lt=1)
    repeats: int = Field(3, ge=0, le=20)


class Cluster(BaseModel):
    """Leiden over `resolution`; or k-means / Gaussian mixture over `n` clusters, or k-means with k
    chosen by BIC between `n[0]` and `n[-1]` (`auto`), from vtea-core (for imaging)."""
    model_config = ConfigDict(extra="forbid")
    method: Literal["leiden", "kmeans", "gmm", "auto"] = "leiden"
    resolution: list[float] = [0.2, 0.5, 1.0]
    n: list[int] = []
    k: int = Field(15, ge=2, le=200)
    choose: float | None = None           # the setting to report; default: the most stable, then the lowest
    stability: Stability = Stability()

    @field_validator("resolution")
    @classmethod
    def _positive(cls, v):
        if not v or any(x <= 0 for x in v):
            raise ValueError("give at least one resolution, each > 0")
        return sorted(set(v))

    @model_validator(mode="after")
    def _settings(self):
        if self.method != "leiden":
            if not self.n or any(k < 2 for k in self.n):
                raise ValueError(f"cluster.method {self.method}: give n, cluster numbers ≥ 2")
            self.n = sorted(set(self.n))
            if self.method == "auto" and len(self.n) < 2:
                raise ValueError("cluster.method auto: give n as [k_min, k_max]")
        if self.choose is not None and self.choose not in self.settings():
            raise ValueError(f"cluster.choose {self.choose} is not one of the settings {self.settings()}")
        return self

    def settings(self) -> list[float]:
        """The clusterings made: resolutions (Leiden), cluster numbers, or one (auto)."""
        if self.method == "leiden":
            return list(self.resolution)
        if self.method == "auto":
            return [0.0]
        return [float(k) for k in self.n]


class Quality(BaseModel):
    model_config = ConfigDict(extra="forbid")
    k: int = Field(30, ge=5, le=200)
    dominated: float = Field(0.5, gt=0, le=1)     # a cluster with more than this share from one donor or batch
    keys: list[str] = ["donor", "dataset"]


class Trajectory(BaseModel):
    model_config = ConfigDict(extra="forbid")
    name: str = Field(min_length=1, max_length=64, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
    scope: str
    start: str
    ends: list[str] = []
    method: Literal["slingshot", "dpt"] = "slingshot"
    hvg: int = Field(500, ge=10)
    features: list[str] = []                  # fit on these genes / markers instead of the variable ones
    pcs: int = Field(15, ge=2, le=100)
    neighbours: int = Field(15, ge=5, le=1000)   # of the diffusion map's graph; more for sparse, noisy data
    dcs: int = Field(3, ge=1, le=20)          # diffusion components the curves are fitted in
    clusters: int = Field(8, ge=2, le=50)     # k-means clusters in that space, the nodes of the lineage tree


class Gradient(BaseModel):
    """A spatial gradient between two domains (by number, as a run of the same spec numbers them:
    by size, 0 the largest)."""
    model_config = ConfigDict(extra="forbid")
    start: int = Field(ge=0)
    end: int = Field(ge=0)
    name: str | None = Field(None, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$", max_length=64)
    steps: int = Field(2, ge=0, le=20)        # neighbour averages after the projection

    @property
    def label(self) -> str:
        return self.name or f"{self.start}-{self.end}"


class Domains(BaseModel):
    """Spatial domains (E4.7, `domains.py`): a mixture of `n` domains over the first `dims`
    dimensions of the integrated embedding, with a Potts prior of strength `smoothing` (0 = off)
    over neighbours within `radius_um` in the same section. Needs spot or cell positions."""
    model_config = ConfigDict(extra="forbid")
    n: int = Field(ge=2, le=50)
    smoothing: float = Field(3.0, ge=0, le=20)
    dims: int = Field(10, ge=1, le=200)
    radius_um: float = Field(150.0, gt=0)
    iterations: int = Field(200, ge=1, le=10000)
    depth: Literal["regress", "none"] = "regress"     # regress log total counts out of the embedding first
    gradients: list[Gradient] = []

    @model_validator(mode="after")
    def _gradients(self):
        seen = set()
        for g in self.gradients:
            if g.start >= self.n or g.end >= self.n or g.start == g.end:
                raise ValueError(f"gradient {g.label}: start and end are two different domains below n = {self.n}")
            if g.label in seen:
                raise ValueError(f"gradient {g.label!r} twice")
            seen.add(g.label)
        return self


class Cells(BaseModel):
    """Which of the run's cells: by modality and/or dataset (both, when both are given)."""
    model_config = ConfigDict(extra="forbid")
    modality: list[str] = []
    datasets: list[str] = []


class Transfer(BaseModel):
    """Label transfer (E4.8, `transfer.py`): query cells get the labels of their nearest reference
    cells in the integrated embedding, with a confidence; cells in clusters the reference does not
    support (at the run's chosen resolution) are novel."""
    model_config = ConfigDict(extra="forbid")
    reference: Cells
    query: Cells
    k: int = Field(15, ge=1, le=200)
    min_confidence: float = Field(0.5, ge=0, le=1)
    min_support: float = Field(0.1, ge=0, le=1)      # a cluster's reference support below this: novel
    exclude_labels: list[str] = []                    # reference labels left out (unlabelled)
    cross_validate: bool = True                       # the reference labelled from itself, donor by donor

    @model_validator(mode="after")
    def _some(self):
        for name, c in (("reference", self.reference), ("query", self.query)):
            if not c.modality and not c.datasets:
                raise ValueError(f"transfer {name}: give a modality or datasets")
        return self


class AnalysisSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    metaatlas_analysis_version: int = FORMAT_VERSION
    name: str = Field(min_length=1, max_length=128, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
    description: str = ""
    release: str = Field(min_length=1)
    select: Selection
    features: Features = Features()
    reduce: Reduce = Reduce()
    integrate: Integrate = Integrate()
    cluster: Cluster = Cluster()
    quality: Quality = Quality()
    states: dict[str, Any] = {}
    trajectories: list[Trajectory] = []
    domains: Domains | None = None
    transfer: Transfer | None = None
    hierarchy: str | dict | None = None     # for `node` states: a registered hierarchy (name@version) or inline
    annotations: list[str] = []
    sketch: Sketch | None = None
    compute: Compute = Compute()             # more label sources for `node` states (E4.5), e.g. cluster:<analysis>/<run>@0.2
    seed: int = 0

    @model_validator(mode="after")
    def _check(self):
        from .states import CellState
        for name, d in self.states.items():
            if not (isinstance(d, str) and "@" in d):
                s = CellState(name=name, definition=d)      # raises on a bad definition
                if s.kind == "node" and self.hierarchy is None:
                    raise ValueError(f"state {name!r} is a hierarchy node: give the analysis a `hierarchy`")
        if self.sketch is not None and (self.domains is not None or self.transfer is not None):
            raise ValueError("sketch: not with domains or transfer (run those on every spot or cell)")
        if self.sketch is not None and self.integrate.method == "scvi":
            raise ValueError("sketch: not with scVI (project with scvi-tools' own query mapping instead)")
        if isinstance(self.hierarchy, str) and "@" not in self.hierarchy:
            raise ValueError(f"hierarchy {self.hierarchy!r}: name its version (name@version)")
        names = set(self.states)
        seen = set()
        for t in self.trajectories:
            if t.name in seen:
                raise ValueError(f"trajectory {t.name!r} twice")
            seen.add(t.name)
            for s in [t.scope, t.start, *t.ends]:
                if s not in names:
                    raise ValueError(f"trajectory {t.name!r}: state {s!r} is not in states")
        return self

    def hash(self) -> str:
        d = self.model_dump(mode="json")
        d.pop("name")
        d.pop("description")
        if d.get("hierarchy") is None:     # added in E4.15: older specs keep their hash
            d.pop("hierarchy", None)
        if not d.get("annotations"):
            d.pop("annotations", None)
        if d.get("sketch") is None:
            d.pop("sketch", None)
        d.pop("compute", None)             # where it runs does not change the results
        if d.get("integrate", {}).get("method") != "scvi":   # added in E4.2
            d["integrate"].pop("latent", None)
            d["integrate"].pop("epochs", None)
        if d.get("features", {}).get("comparability") == "assume":
            d["features"].pop("comparability", None)
        for tr in d.get("trajectories") or []:       # added later: older specs keep their hash
            if tr.get("neighbours") == 15:
                tr.pop("neighbours")
        return digest(d)


def load(path) -> AnalysisSpec:
    return AnalysisSpec.model_validate(yaml.safe_load(Path(path).read_text(encoding="utf-8")))
