"""The integration specification (M6): a YAML file, like an experiment's.

    name: imaging-vs-snrna
    release: r1
    select: {cohorts: [REF, AKI, CKD], qc: [passed]}
    modalities:                       # integration modality -> catalogue modalities
      imaging: [3d-cytometry, multiplex-if]
      snrna: [snrnaseq]
    hierarchy: kidney-hierarchy.yaml  # or inline: {nodes: [...], mappings: [...]}, or a registered
                                      # version: kidney@3 (E4.16; results name it)
    depth: 2                          # the donor table's level (default: the deepest)
    features:
      - {name: "objects: CD68 mean", modality: imaging, types: [Macrophage]}
    concordance:
      pairs: [[imaging, snrna]]
      scale: proportion               # or logit
      known_biases:                   # stated with the results
        - "snRNA-seq: podocytes are lost in dissociation"
    plugins:
      - {name: pca}
    rna_protein:                      # RNA against protein per gene, donor level (E1.7)
      - {rna: xenium, protein: imaging}   # genes: every gene both measure, unless listed
    niches:                           # niche abundance per donor × modality (E3.6)
      definition: kidney-niches@2     # a registered niche definition (name@version)
      modalities: [imaging]           # default: every modality
      depth: 2                        # atlas types at this depth (default: the table's)
      window: {diameter_um: 55, spacing_um: 100, slab: whole}
    deconvolution:                    # spot modalities: types from a deconvolution result (E2.5)
      visium: {result: rctd@atlas-snrna@1, weight: spots}
    typing:                           # cell types from a cell-typing pipeline, not the ingested table's
      imaging: tacit-codex@1
    adjacent:                         # spots against an adjacent section's cells (E3.11)
      modality: visium                # a spot modality (in `deconvolution:`)
      flag_um: 20                     # sections further apart are compared with a warning
      refuse_um: 100                  # further still: not compared spot by spot
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

from ..experiments.spec import Selection
from ..pipelines.spec import digest

FORMAT_VERSION = 1


class FeatureSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    name: str
    modality: str
    types: list[str] | None = None       # atlas nodes (at the table's depth); None: all


class Concordance(BaseModel):
    model_config = ConfigDict(extra="forbid")
    pairs: list[tuple[str, str]] = []
    scale: Literal["proportion", "logit"] = "proportion"
    alpha: float = Field(0.05, gt=0, lt=1)
    known_biases: list[str] = []


class RnaProtein(BaseModel):
    """RNA (a modality with counts) against protein (an imaging modality), per gene, donor
    and atlas type (`integrate.rna_protein`)."""

    model_config = ConfigDict(extra="forbid")
    rna: str
    protein: str
    genes: list[str] | None = None
    types: list[str] | None = None            # atlas nodes at the table's depth; None: all
    protein_feature: str | None = None        # e.g. "cells: {gene} mean"; default: "<objects>: <gene> mean"
    min_cells: int = Field(20, ge=1)          # cells of the type a donor needs in each modality


class Niches(BaseModel):
    """Niche abundance (E3.6): each dataset's windows, assigned a registered definition's niches."""

    model_config = ConfigDict(extra="forbid")
    definition: str = Field(min_length=1)          # name@version (or name: the latest, resolved at run)
    modalities: list[str] | None = None
    depth: int | None = Field(None, ge=1)
    window: dict[str, Any] = {}                    # WindowSpec settings
    rule: Literal["likelihood", "centroid"] | None = None
    pairs: list[tuple[str, str]] | None = None     # concordance pairs (default: concordance.pairs)
    # spot modalities (those with `deconvolution:`): their spots are the windows (E3.2)
    spots: dict[str, Any] = {}                     # SpotSpec settings: cells, smooth, smooth_um
    programmes: list[str] = []                     # gene programmes (name@version) scored on RNA windows (E3.3)
    # E3.5: correct each spot modality's deconvolution bias, reported beside the uncorrected
    # (`<modality>:corrected`). A modality: factors measured by M6 concordance against this
    # cell-resolved modality; or the factors themselves ({type: factor}, e.g. from a larger study)
    correction: str | dict[str, float] | None = None


class Deconvolution(BaseModel):
    """Where a spot modality's cell types come from: a stored deconvolution result
    (`metaatlas.deconvolution`), named `method@reference`."""

    model_config = ConfigDict(extra="forbid")
    result: str = Field(min_length=3, pattern=r"^[^@/\\]+@.+$")
    # spots: each spot counts once (the donor's proportion is the mean over spots);
    # total: each spot weighs its estimated cells (abundance results only, e.g. cell2location)
    weight: Literal["spots", "total"] = "spots"
    mapping: dict[str, str | None] = {}          # type column -> atlas node (None: not a cell type)


class Adjacent(BaseModel):
    """Spots of a spot modality compared with the cells of the adjacent section the catalogue
    links them to (E3.11; `integrate.adjacent`). The limits are the study's: they are recorded
    with every result."""
    model_config = ConfigDict(extra="forbid")
    modality: str
    flag_um: float = Field(20.0, ge=0)            # sections further apart: compared, flagged
    refuse_um: float = Field(100.0, ge=0)         # further apart: not compared spot by spot
    use_transform: bool = True                    # a given adjacent_affine instead of registering
    raster_um: float = Field(10.0, gt=0)
    sigma_um: float = Field(15.0, gt=0)
    max_rotation_deg: float = Field(45.0, ge=0, le=180)
    non_rigid: bool = False
    min_score: float = Field(0.3, ge=-1, le=1)    # a registration scoring less: flagged
    min_coverage: float = Field(0.8, ge=0, le=1)  # spots less covered by the adjacent tissue: edge spots
    min_cells: int = Field(3, ge=1)               # adjacent cells a spot needs to be compared

    @model_validator(mode="after")
    def _limits(self):
        if self.refuse_um < self.flag_um:
            raise ValueError(f"adjacent: refuse_um ({self.refuse_um:g}) is below flag_um ({self.flag_um:g})")
        return self

    def limits(self) -> dict:
        return {"flag_um": self.flag_um, "refuse_um": self.refuse_um, "min_score": self.min_score,
                "min_coverage": self.min_coverage, "min_cells": self.min_cells}


class Plugin(BaseModel):
    model_config = ConfigDict(extra="forbid")
    name: str
    options: dict[str, Any] = {}


class HierarchySpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    nodes: list[dict] = Field(min_length=1)
    mappings: list[dict] = []


class IntegrationSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    metaatlas_integration_version: int = FORMAT_VERSION
    name: str = Field(min_length=1, max_length=128, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
    description: str = ""
    release: str = Field(min_length=1)
    select: Selection
    modalities: dict[str, list[str]] = Field(min_length=1)
    hierarchy: HierarchySpec | str
    depth: int | None = Field(None, ge=1)
    features: list[FeatureSpec] = []
    concordance: Concordance = Concordance()
    plugins: list[Plugin] = []
    rna_protein: list[RnaProtein] = []
    niches: Niches | None = None
    deconvolution: dict[str, Deconvolution] = {}
    typing: dict[str, str] = {}                  # modality -> a cell-typing pipeline (name@version)
    adjacent: Adjacent | None = None

    @model_validator(mode="after")
    def _checks(self):
        seen = {}
        for name, mods in self.modalities.items():
            if not mods:
                raise ValueError(f"modality {name!r} lists no catalogue modalities")
            for m in mods:
                if m in seen:
                    raise ValueError(f"catalogue modality {m!r} is in both {seen[m]!r} and {name!r}")
                seen[m] = name
        for f in self.features:
            if f.modality not in self.modalities:
                raise ValueError(f"feature {f.name!r}: unknown modality {f.modality!r}")
        for a, b in self.concordance.pairs:
            for m in (a, b):
                if m not in self.modalities:
                    raise ValueError(f"concordance pair ({a}, {b}): unknown modality {m!r}")
            if a == b:
                raise ValueError(f"concordance pair ({a}, {b}) compares a modality with itself")
        for rp in self.rna_protein:
            for m in (rp.rna, rp.protein):
                if m not in self.modalities:
                    raise ValueError(f"rna_protein ({rp.rna}, {rp.protein}): unknown modality {m!r}")
        for m in self.deconvolution:
            if m not in self.modalities:
                raise ValueError(f"deconvolution: unknown modality {m!r}")
        for m, ref in self.typing.items():
            if m not in self.modalities:
                raise ValueError(f"typing: unknown modality {m!r}")
            if m in self.deconvolution:
                raise ValueError(f"typing: {m!r} takes its types from a deconvolution")
            if "@" not in ref:
                raise ValueError(f"typing: {ref!r}: name@version of a cell-typing pipeline")
        if self.adjacent is not None and self.adjacent.modality not in self.deconvolution:
            raise ValueError(f"adjacent: {self.adjacent.modality!r} is not a spot modality (in deconvolution:)")
        if self.niches is not None:
            from .neighbourhoods import WindowSpec
            WindowSpec(**self.niches.window)
            for m in (self.niches.modalities or []) + [x for p in (self.niches.pairs or []) for x in p]:
                if m not in self.modalities:
                    raise ValueError(f"niches: unknown modality {m!r}")
        return self

    def hash(self) -> str:
        d = self.model_dump(mode="json")
        d.pop("name")
        if not d.get("rna_protein"):      # added in E1.7: older specs keep their hash
            d.pop("rna_protein", None)
        if d.get("niches") is None:       # added in E3.6
            d.pop("niches", None)
        if not d.get("deconvolution"):    # added in E2.5
            d.pop("deconvolution", None)
        if not d.get("typing"):
            d.pop("typing", None)
        if d.get("adjacent") is None:     # added in E3.11
            d.pop("adjacent", None)
        d.pop("description")
        return digest(d)


def load(path) -> IntegrationSpec:
    path = Path(path)
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError(f"{path}: not a YAML mapping")
    h = raw.get("hierarchy")
    if isinstance(h, str) and h.lower().endswith((".yaml", ".yml")):   # a file, relative to the spec
        hp = (path.parent / h) if not Path(h).is_absolute() else Path(h)
        raw["hierarchy"] = yaml.safe_load(hp.read_text(encoding="utf-8"))
    return IntegrationSpec(**raw)
