"""The catalogue's entities (PLAN §4) as validated models.

One manifest describes one atlas. Every entity except the atlas itself names its parent by ID
(`donor`, `specimen`, `dataset` …), so the hierarchy is

    Atlas > Cohort (membership) > Donor > Specimen > Region > Dataset > File / Channel
                                                              Reagent < Channel
                                                              Panel   < Dataset (gene panels, E1)

Models hold what a curator states. Values the catalogue computes (file sizes, checksums) are
added at import. Anything that could identify a person is rejected (see `phi.py`).
"""
from __future__ import annotations

import re
from typing import Annotated, Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

ID = Annotated[str, Field(min_length=1, max_length=128, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")]
Scalar = str | int | float | bool | None

MODALITIES = (
    "3d-cytometry", "multiplex-if", "codex", "imaging-mass-cytometry", "histology",
    "visium", "xenium", "merfish", "snrnaseq", "scrnaseq", "lmd-proteomics", "other",
)
SEXES = ("female", "male", "other", "unknown")
AGE_BAND = re.compile(r"^(\d{1,2})-(\d{1,2})$|^90\+$")


class Entity(BaseModel):
    model_config = ConfigDict(extra="forbid", str_strip_whitespace=True)
    kind: str = ""  # set per subclass; not a manifest column

    def key(self) -> str:
        return self.id  # type: ignore[attr-defined]

    def parent(self) -> tuple[str, str] | None:
        """(kind, key) of the parent entity, if any."""
        return None

    def data(self) -> dict[str, Any]:
        return self.model_dump(exclude={"kind"}, mode="json")


class Atlas(Entity):
    kind: Literal["atlas"] = "atlas"
    id: ID
    name: str = Field(min_length=1)
    description: str = ""


class Cohort(Entity):
    """A named group of donors: a static list, a query over donors, or both (union)."""

    kind: Literal["cohort"] = "cohort"
    id: ID
    name: str = Field(min_length=1)
    description: str = ""
    donors: list[ID] = []
    query: str | None = None


class Donor(Entity):
    kind: Literal["donor"] = "donor"
    id: ID
    site: str | None = None
    sex: Literal[SEXES] | None = None  # type: ignore[valid-type]
    age_band: str | None = None
    age: int | None = Field(default=None, ge=0, le=89)
    diagnosis: str | None = None
    cohorts: list[ID] = []
    covariates: dict[str, Scalar] = {}

    @field_validator("age_band")
    @classmethod
    def _band(cls, v):
        if v is None:
            return v
        m = AGE_BAND.match(v)
        if not m or (m.group(1) and int(m.group(1)) > int(m.group(2))):
            raise ValueError("age_band must look like '40-49' or '90+'")
        return v


class Specimen(Entity):
    kind: Literal["specimen"] = "specimen"
    id: ID
    donor: ID
    type: Literal["biopsy", "nephrectomy", "resection", "autopsy", "block", "section", "other"]
    preservation: Literal["fresh-frozen", "ffpe", "fixed", "oct", "other"] | None = None
    notes: str = ""

    def parent(self):
        return ("donor", self.donor)


class Region(Entity):
    kind: Literal["region"] = "region"
    id: ID
    specimen: ID
    uberon: str
    defined_by: Literal["whole-specimen", "annotation", "segmentation", "other"] = "whole-specimen"

    def parent(self):
        return ("specimen", self.specimen)


PANEL_FAMILIES = ("xenium-v1", "xenium-prime-5k", "xenium-custom", "other")


class Panel(Entity):
    """A gene panel (extension E1): the genes a targeted spatial transcriptomics assay
    measures, such as a Xenium v1 tissue panel or the Xenium Prime 5K panel.

    `genes_file` (relative to the manifest) lists the genes: 10x's `gene_panel.json`, or a CSV /
    TSV with a `gene` (or `symbol`, `name`) column, or one symbol per line. The import reads it
    and stores the genes, their HGNC identifiers, the add-ons and a checksum. A gene not on a
    dataset's panel is missing (NA) in that dataset, never 0."""

    kind: Literal["panel"] = "panel"
    id: ID
    name: str = Field(min_length=1)
    family: Literal[PANEL_FAMILIES]  # type: ignore[valid-type]
    version: str | None = None
    vendor: str | None = None
    genes_file: str = Field(min_length=1)
    addons_file: str | None = None      # genes added to a predesigned panel, if listed apart


class Dataset(Entity):
    kind: Literal["dataset"] = "dataset"
    id: ID
    specimen: ID
    region: ID | None = None
    modality: Literal[MODALITIES]  # type: ignore[valid-type]
    assay: str | None = None            # OBI or EFO term
    imaging_method: str | None = None   # FBbi term
    instrument: str | None = None
    voxel_z_um: float | None = Field(default=None, gt=0)
    voxel_y_um: float | None = Field(default=None, gt=0)
    voxel_x_um: float | None = Field(default=None, gt=0)
    qc: Literal["pending", "passed", "failed"] = "pending"
    batch: dict[str, Scalar] = {}
    panel: ID | None = None             # gene panel (targeted spatial transcriptomics, E1)
    source_release: str | None = None   # the data release it came from (e.g. an atlas portal's "v21")
    # an adjacent section of the same specimen (E3.11): compared spot by spot after registration
    adjacent: ID | None = None
    adjacent_distance_um: float | None = Field(default=None, ge=0)   # between the two sections
    adjacent_transform: str | None = None   # optional: a JSON affine, this dataset's µm -> the adjacent's
    adjacent_affine: list[list[float]] | None = None   # its 2 × 3 matrix, read at import (versioned)

    def parent(self):
        return ("specimen", self.specimen)

    @model_validator(mode="after")
    def _adjacent(self):
        if self.adjacent is not None:
            if self.adjacent == self.id:
                raise ValueError("a dataset cannot be adjacent to itself")
            if self.adjacent_distance_um is None:
                raise ValueError("an adjacent section needs adjacent_distance_um (the distance between the sections)")
        elif self.adjacent_distance_um is not None or self.adjacent_transform is not None:
            raise ValueError("adjacent_distance_um and adjacent_transform need `adjacent`")
        return self

    def data(self):
        # fields added after M1 are stored only when set, so earlier records keep their hashes
        d = super().data()
        for k in ("panel", "source_release", "adjacent", "adjacent_distance_um", "adjacent_transform",
                  "adjacent_affine"):
            if d.get(k) is None:
                d.pop(k, None)
        return d


FILE_FORMATS = ("ibif-workspace", "ibif-table", "vtea-table", "anndata", "spatialdata", "xenium", "visium",
                "10x-matrix", "h5seurat",
                "table", "image", "other")


class File(Entity):
    """A file (or a folder, such as an IBIF workspace or a SpatialData store) belonging to a
    dataset. `path` is resolved relative to the manifest. `format` says which reader opens it
    (M2); when it is not given, the reader is chosen from the file's name and content."""

    kind: Literal["file"] = "file"
    dataset: ID
    path: str = Field(min_length=1)
    role: Literal["raw", "labels", "table", "workspace", "omics", "other"] = "raw"
    format: Literal[FILE_FORMATS] | None = None  # type: ignore[valid-type]
    sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")  # expected, if known
    size: int | None = None  # computed at import

    def key(self):
        return f"{self.dataset}:{self.path}"

    def parent(self):
        return ("dataset", self.dataset)


class Reagent(Entity):
    """What was applied to the tissue (decision D3)."""

    kind: Literal["reagent"] = "reagent"
    id: ID
    type: Literal["antibody", "stain", "lectin", "probe", "other"]
    name: str = Field(min_length=1)
    rrid: str | None = None
    chebi: str | None = None
    uniprot: str | None = None
    pr: str | None = None
    clone: str | None = None
    host: str | None = None
    isotype: str | None = None
    vendor: str | None = None
    catalog_number: str | None = None
    lot: str | None = None
    conjugate: str | None = None
    conjugate_fpbase: str | None = None
    conjugate_chebi: str | None = None

    @model_validator(mode="after")
    def _needs_identifier(self):
        if self.type == "antibody" and not self.rrid:
            raise ValueError("an antibody needs an RRID (rrid column)")
        return self


class Channel(Entity):
    """One channel of a dataset, linked to the reagent and the target it shows."""

    kind: Literal["channel"] = "channel"
    dataset: ID
    index: int = Field(ge=0)
    name: str = Field(min_length=1)
    reagent: ID | None = None
    target_hgnc: str | None = None
    target_uniprot: str | None = None
    fluorophore: str | None = None
    dilution: str | None = None
    marker: str | None = None  # canonical marker name; defaults to the HGNC symbol

    def key(self):
        return f"{self.dataset}:{self.index}"

    def parent(self):
        return ("dataset", self.dataset)


MODELS: dict[str, type[Entity]] = {
    m.model_fields["kind"].default: m
    for m in (Atlas, Cohort, Donor, Specimen, Region, Panel, Dataset, File, Reagent, Channel)
}
# Import order: parents before children
ORDER = ("atlas", "reagent", "panel", "cohort", "donor", "specimen", "region", "dataset", "file", "channel")
# Manifest columns that hold lists (separated by ';') and prefixes that fill a dict
LIST_FIELDS = {"cohort": {"donors"}, "donor": {"cohorts"}}
DICT_PREFIX = {"donor": ("cov.", "covariates"), "dataset": ("batch.", "batch")}
# Which identifier kind each ontology-valued field holds
TERM_FIELDS = {
    "region": {"uberon": ("UBERON",)},
    "dataset": {"assay": ("OBI", "EFO"), "imaging_method": ("FBbi",)},
    "reagent": {"chebi": ("CHEBI",), "uniprot": ("UniProt",), "pr": ("PR",),
                "conjugate_fpbase": ("FPbase",), "conjugate_chebi": ("CHEBI",), "rrid": ("RRID",)},
    "channel": {"target_hgnc": ("HGNC",), "target_uniprot": ("UniProt",)},
}
