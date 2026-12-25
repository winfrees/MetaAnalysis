"""Comparison experiments (task M4.1, PLAN §5): a pipeline (or ingested object tables) ×
selected cohorts → donor-level summaries, ready for the statistics of M5.

    metaatlas_experiment_version: 1
    name: aki-vs-reference-immune
    release: atlas-2026.11              # a frozen catalogue release (required)
    source: {pipeline: nuclei-cells@3}  # or {objects: ingested}: the tables from `objects ingest`
    select:
      cohorts: [REF, AKI, CKD]          # the groups; each selected donor must be in exactly one
      modality: [3d-cytometry]
      region: [UBERON:0001225]          # this term or any term under it
      qc: [passed]
      where: "donor.sex == 'female'"    # any catalogue condition (see docs/catalog.md)
    design:
      unit: donor                       # donor (default), specimen, region or dataset
      outcomes:
        - composition: {types: [Macrophage, T cell]}       # proportions (all types if omitted)
        - feature: {name: "cells: CD68 mean", by: cell_type}
        - expression: {genes: [HAVCR1], types: [PT]}       # counts (Xenium, snRNA-seq): pseudobulk
        - niche: {definition: kidney-niches@2}             # niche proportions (E3.7)
      contrasts: [[AKI, REF], [CKD, REF]]
      covariates: [sex, age_band]
      batch: [site]
    sweep:                               # optional: pipeline variants
      "steps[1].distance": [2.0, 3.0]
    seed: 20261114

The experiment's hash covers everything but its name and description.
"""
from __future__ import annotations

import copy
import itertools
import json
import re
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from ..pipelines.spec import PipelineSpec, digest

FORMAT_VERSION = 1


class Source(BaseModel):
    model_config = ConfigDict(extra="forbid")
    pipeline: str | None = None
    objects: Literal["ingested"] | None = None

    @model_validator(mode="after")
    def _one(self):
        if (self.pipeline is None) == (self.objects is None):
            raise ValueError("source needs exactly one of pipeline: NAME@VERSION or objects: ingested")
        return self


class Selection(BaseModel):
    model_config = ConfigDict(extra="forbid")
    cohorts: list[str] = Field(min_length=1)
    modality: list[str] = []
    region: list[str] = []
    qc: list[str] = ["passed"]
    where: str | None = None
    datasets: list[str] = []


class Composition(BaseModel):
    model_config = ConfigDict(extra="forbid")
    level: str = "cell_type"
    types: list[str] | None = None            # the types whose proportions are compared (denominator)
    unassigned: Literal["drop", "keep"] = "drop"


class NicheSource(BaseModel):
    """Where an outcome's niches come from (E3.7): an integration run's niche assignment
    (`niche_windows.csv`). Visium spots take their own niche; cells of an imaging section take
    the niche of the nearest window centre (within 1.5 × the windows' spacing)."""

    model_config = ConfigDict(extra="forbid")
    integration: str = Field(min_length=1)
    run: str | None = None                    # default: the integration's latest run with niches
    modality: str | None = None               # e.g. "visium:corrected"; default: each dataset's own
    interior: bool = False                    # only windows whose neighbours all have the same niche


class Feature(BaseModel):
    """An object-table column per unit × cell type (or × niche, `by: niche`, E3.7: niche
    protein profiles)."""
    model_config = ConfigDict(extra="forbid")
    name: str                                 # an object table column, e.g. "cells: CD68 mean"
    by: str | None = "cell_type"
    types: list[str] | None = None
    niches: NicheSource | None = None         # with by: niche

    @model_validator(mode="after")
    def _niches(self):
        if (self.by == "niche") != (self.niches is not None):
            raise ValueError("by: niche needs niches: {integration: ...}, and niches: needs by: niche")
        return self


class Expression(BaseModel):
    """Gene counts summed per unit × cell type (pseudobulk, E1.6), from the expression store.
    `genes` limits the genes reported (default: all); every gene is fitted, for the trend and
    the variance prior. A gene a unit's datasets do not measure is missing, never 0."""

    model_config = ConfigDict(extra="forbid")
    genes: list[str] | None = None
    by: str = "cell_type"
    types: list[str] | None = None
    min_cells: int = Field(10, ge=1)          # units with fewer cells of a type are left out
    min_count: int = Field(10, ge=0)          # a gene needs this many counts in enough units
    normalize: Literal["TMM", "none"] = "TMM"   # library sizes scaled by edgeR's TMM factors
    niches: NicheSource | None = None         # with by: niche (E3.7: niche pseudobulk; min_cells counts spots)

    @model_validator(mode="after")
    def _niches(self):
        if (self.by == "niche") != (self.niches is not None):
            raise ValueError("by: niche needs niches: {integration: ...}, and niches: needs by: niche")
        return self


class Niche(BaseModel):
    """Niche proportions per unit (E3.7): each dataset's windows assigned a registered niche
    definition, counted per unit and compared with the composition models."""

    model_config = ConfigDict(extra="forbid")
    definition: str = Field(min_length=1)       # name@version (name alone: the latest at run time)
    level: str = "cell_type"                    # the object table column that types the cells
    window: dict[str, Any] = {}                 # WindowSpec settings
    rule: Literal["likelihood", "centroid"] | None = None
    niches: list[str] | None = None             # the niches compared (default: all)

    @model_validator(mode="after")
    def _window(self):
        from ..integrate.neighbourhoods import WindowSpec
        WindowSpec(**self.window)
        return self


class Spatial(BaseModel):
    """Neighbourhood enrichment of `to` cells around `from` cells (M5), or, with
    `source: spots`, of deconvolved types between Visium spots (E2.6): `result` names the
    deconvolution result (method@reference) whose proportions are used, `from` and `to` its
    types, and `radius_um` the neighbour distance (spots are 100 µm apart)."""

    model_config = ConfigDict(extra="forbid", populate_by_name=True)
    from_: str = Field(alias="from")
    to: str
    radius_um: float = Field(30.0, gt=0)
    permutations: int = Field(200, ge=20)
    level: str = "cell_type"
    source: Literal["objects", "spots"] = "objects"
    result: str | None = None

    @model_validator(mode="after")
    def _spots(self):
        if self.source == "spots" and not self.result:
            raise ValueError("a spatial outcome over spots names its deconvolution result (method@reference)")
        if self.source == "objects" and self.result:
            raise ValueError("`result` is for spatial outcomes over spots (source: spots)")
        return self


class Autocorrelation(BaseModel):
    """Moran's I of genes over Visium spots (E2.6): per dataset, of log1p counts per 10,000,
    with spots within `radius_um` as neighbours; per unit, the mean over its datasets weighted
    by their spots; compared between groups like a unit-level feature."""

    model_config = ConfigDict(extra="forbid")
    genes: list[str] = Field(min_length=1)
    radius_um: float = Field(150.0, gt=0)      # the six nearest spots on the Visium lattice


class Clusters(BaseModel):
    """Cluster proportions per unit (E4.11): the cells of an unsupervised analysis run (E4),
    counted per unit and cluster and compared with the composition models. `analysis` is a name
    or name@version, `run` a run id (default: that analysis' latest run), `resolution` one of its
    resolutions (default: the chosen one). With `of: domains` (E4.7), a run's spatial domains
    instead: each unit's expected spots per domain (the sum of the spots' probabilities), so an
    uncertain spot counts towards each domain by its probability."""

    model_config = ConfigDict(extra="forbid")
    analysis: str = Field(min_length=1)
    run: str | None = None
    of: Literal["clusters", "domains"] = "clusters"
    resolution: float | None = None
    clusters: list[int] | None = None           # the clusters (or domains) compared (default: all)


class Progression(BaseModel):
    """Progression per unit along a trajectory of an analysis run (E4.11): the mean pseudotime of
    the unit's cells in the trajectory's scope and, for a branching trajectory, the share of its
    cells past the start on each declared end's lineage; compared between groups at the unit
    level (never pooled cells)."""

    model_config = ConfigDict(extra="forbid")
    analysis: str = Field(min_length=1)
    run: str | None = None
    trajectory: str = Field(min_length=1)
    min_cells: int = Field(10, ge=1)            # a unit with fewer cells in scope is left out


class AlongPseudotime(BaseModel):
    """Expression along a trajectory per unit (E4.11): the trajectory's cells (on `lineage`, the
    lineage of that declared end state, when given) binned by pseudotime; per unit and bin a
    pseudobulk of `genes` (all measured genes when left out). Per unit and gene, the slope of log
    CPM over the bins' pseudotime (weighted by cells) is compared between groups: a cohort ×
    pseudotime interaction, with the donor as the unit."""

    model_config = ConfigDict(extra="forbid")
    analysis: str = Field(min_length=1)
    run: str | None = None
    trajectory: str = Field(min_length=1)
    lineage: str | None = None                  # a declared end state (default: every cell in the trajectory)
    genes: list[str] = []
    bins: int = Field(5, ge=2, le=50)
    min_cells: int = Field(10, ge=1)            # a bin of a unit with fewer cells is left out
    min_bins: int = Field(3, ge=2)              # a unit with fewer usable bins has no slope


class Models(BaseModel):
    """Which statistical models M5 fits (decision D4)."""

    model_config = ConfigDict(extra="forbid")
    composition: list[Literal["propeller", "dirichlet-multinomial", "bayesian"]] = ["propeller"]
    feature: Literal["auto", "mixed", "donor-mean"] = "auto"
    pseudobulk: Literal["voom", "nb-ql"] = "voom"   # expression outcomes (E1.6)
    transform: Literal["logit", "asin"] = "logit"
    moderate: bool = False         # limma-style moderation: anticonservative with few types (D15)
    multiple_testing: Literal["bh", "holm", "none"] = "bh"
    alpha: float = Field(0.05, gt=0, lt=1)
    bayesian: dict[str, Any] = {}       # warmup, samples, chains, reference, fdr


OUTCOMES = {"composition": Composition, "feature": Feature, "spatial": Spatial, "expression": Expression,
            "niche": Niche, "autocorrelation": Autocorrelation, "clusters": Clusters, "progression": Progression,
            "along_pseudotime": AlongPseudotime}


class Design(BaseModel):
    model_config = ConfigDict(extra="forbid")
    unit: Literal["donor", "specimen", "region", "dataset"] = "donor"
    outcomes: list[dict[str, Any]] = Field(min_length=1)
    contrasts: list[list[str]] = []
    covariates: list[str] = []
    batch: list[str] = []
    random: list[str] = ["donor"]
    confounding_limit: float = Field(0.5, ge=0, le=1)   # Cramér's V at which batch is flagged
    models: Models = Models()

    @field_validator("outcomes")
    @classmethod
    def _outcomes(cls, v):
        for o in v:
            if len(o) != 1 or next(iter(o)) not in OUTCOMES:
                raise ValueError("each outcome is one of {composition: …}, {feature: …}, {spatial: …}, "
                                 "{expression: …}, {niche: …}, {autocorrelation: …}")
            kind, body = next(iter(o.items()))
            OUTCOMES[kind](**(body or {}))
        return v

    @field_validator("contrasts")
    @classmethod
    def _pairs(cls, v):
        for c in v:
            if len(c) != 2 or c[0] == c[1]:
                raise ValueError(f"a contrast is two different groups, not {c}")
        return v

    def parsed_outcomes(self):
        out = []
        for o in self.outcomes:
            kind, body = next(iter(o.items()))
            out.append((kind, OUTCOMES[kind](**(body or {}))))
        return out


class ExperimentSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    metaatlas_experiment_version: int = FORMAT_VERSION
    name: str = Field(min_length=1, max_length=128, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
    description: str = ""
    release: str = Field(min_length=1)
    source: Source
    select: Selection
    design: Design
    sweep: dict[str, list[Any]] = {}
    seed: int = 0
    executor: dict[str, Any] = {}

    @model_validator(mode="after")
    def _checks(self):
        groups = set(self.select.cohorts)
        for a, b in self.design.contrasts:
            for g in (a, b):
                if g not in groups:
                    raise ValueError(f"contrast group {g!r} is not one of the selected cohorts ({', '.join(sorted(groups))})")
        if self.sweep and self.source.pipeline is None:
            raise ValueError("a sweep varies a pipeline: it needs source: {pipeline: …}")
        for path, values in self.sweep.items():
            parse_path(path)
            if not values:
                raise ValueError(f"sweep {path!r} has no values")
        return self

    def hash(self) -> str:
        d = self.model_dump(mode="json")
        d.pop("name")
        d.pop("description")
        d.pop("executor")           # where it runs does not change results (VV-EXEC-03)
        for o in (d.get("design") or {}).get("outcomes") or []:
            for v in o.values():            # added later: older specs keep their hash
                if isinstance(v, dict) and isinstance(v.get("niches"), dict) and not v["niches"].get("interior"):
                    v["niches"].pop("interior", None)
        return digest(d)


_PATH = re.compile(r"^[A-Za-z_]\w*(?:\[\d+\]|\.[A-Za-z_]\w*)*$")
_TOKEN = re.compile(r"\[(\d+)\]|([A-Za-z_]\w*)")


def parse_path(path: str):
    """`steps[1].settings.min_size` -> ["steps", 1, "settings", "min_size"]."""
    if not _PATH.match(path or ""):
        raise ValueError(f"cannot read the sweep path {path!r} (e.g. steps[1].settings.min_size)")
    return [int(m.group(1)) if m.group(1) else m.group(2) for m in _TOKEN.finditer(path)]


def set_path(d, parts, value):
    """Set a value; a new key may be added (e.g. a Cellpose diameter), a list index must exist."""
    for p in parts[:-1]:
        try:
            d = d[p]
        except (KeyError, IndexError, TypeError):
            raise ValueError(f"the sweep path has no {p!r}") from None
    if isinstance(d, list) and not (isinstance(parts[-1], int) and 0 <= parts[-1] < len(d)):
        raise ValueError(f"sweep index {parts[-1]} is out of range")
    d[parts[-1]] = value


def variants(spec: ExperimentSpec, pipeline: PipelineSpec | None) -> list[tuple[str, dict, PipelineSpec | None]]:
    """(variant id, parameter values, pipeline) for every combination of the sweep. Without a
    sweep there is one variant, `base`. A variant's pipeline is the registered one with the
    values set; its name gets a `--<experiment>-<id>` suffix so its results are kept apart."""
    if not spec.sweep:
        return [("base", {}, pipeline)]
    keys = list(spec.sweep)
    out = []
    for i, combo in enumerate(itertools.product(*(spec.sweep[k] for k in keys))):
        values = dict(zip(keys, combo, strict=True))
        d = copy.deepcopy(pipeline.model_dump(mode="json"))
        for k, v in values.items():
            parts = parse_path(k)
            if parts[0] not in ("steps", "requires", "outputs"):
                raise ValueError(f"a sweep sets steps…, requires… or outputs…, not {k!r}")
            set_path(d, parts, v)
        vid = f"v{i + 1}"
        d["name"] = f"{pipeline.name}--{spec.name}-{vid}"[:128]
        out.append((vid, values, PipelineSpec(**d)))
    return out


def load(path) -> ExperimentSpec:
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    data = json.loads(text) if path.suffix.lower() == ".json" else yaml.safe_load(text)
    if not isinstance(data, dict):
        raise ValueError(f"{path}: an experiment is a mapping")
    return ExperimentSpec(**data)
