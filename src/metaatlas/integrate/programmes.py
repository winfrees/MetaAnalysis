"""Gene programmes (extension E3, task E3.3's second part): gene sets with weights, kept as
versioned records like niche definitions, and scored per spot (or per Xenium window) as a
feature of the niche definition beside the composition.

**A programme** has a name, genes with weights (default 1), a `source` (`curated`, `found` or
`imported`) and `min_fraction`, the share of its weight a dataset must measure: a programme
with too few of its genes on a panel is **NA** there, never 0 (§2B of the plan).

**The score** of a spot: log1p of the weighted mean, over the programme's measured genes, of
their counts per 10,000 (`scale`). Summing before the log matters: a spot has 0–3 counts of a
typical gene, and a mean of per-gene log1p values was too noisy to separate two niches that
differ only in a 20-gene programme (VV-NBH-12). Scores are comparable within a technology:
the niche definition regresses each modality's scores on the windows' type proportions
(`niches.adjust_for_composition`) before using them.

**Records:** `ProgrammeRegistry` (`<store>/programmes/<name>/v<N>.json`), versions numbered
from 1, identical content not registered twice. A programme file (YAML: name, genes, source)
is read with `Programme.read` and registered with `ProgrammeRegistry.of(catalog).register`.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

SCALE = 1e4


@dataclass
class Programme:
    name: str
    genes: dict[str, float]                 # gene -> weight
    source: str = "curated"                 # curated, found or imported
    min_fraction: float = 0.5               # of the total weight a dataset must measure
    description: str = ""
    version: int | None = None
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        if not self.genes:
            raise ValueError(f"programme {self.name!r} has no genes")
        if any(not np.isfinite(w) or w <= 0 for w in self.genes.values()):
            raise ValueError(f"programme {self.name!r}: weights must be positive")
        if self.source not in ("curated", "found", "imported"):
            raise ValueError(f"programme {self.name!r}: source {self.source!r} (curated, found or imported)")
        if not 0 < self.min_fraction <= 1:
            raise ValueError(f"programme {self.name!r}: min_fraction in (0, 1]")

    @property
    def ref(self):
        return f"{self.name}@{self.version}"

    def content(self) -> dict:
        d = asdict(self)
        d.pop("version")
        return d

    def digest(self) -> str:
        return hashlib.sha256(json.dumps(self.content(), sort_keys=True).encode()).hexdigest()

    def measured_fraction(self, genes) -> float:
        have = set(genes)
        tot = sum(self.genes.values())
        return sum(w for g, w in self.genes.items() if g in have) / tot

    @classmethod
    def read(cls, path) -> Programme:
        """A programme from a YAML or JSON file: name, genes (a list, or gene: weight), source,
        min_fraction, description."""
        import yaml
        raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
        genes = raw.get("genes") or {}
        if isinstance(genes, list):
            genes = {str(g): 1.0 for g in genes}
        return cls(name=str(raw["name"]), genes={str(k): float(v) for k, v in genes.items()},
                   source=raw.get("source", "imported"), min_fraction=float(raw.get("min_fraction", 0.5)),
                   description=raw.get("description", ""))


def scores(counts, genes, programmes, scale=SCALE) -> pd.DataFrame:
    """Rows (spots) × programmes: each row's score, NA for a programme too few of whose genes
    `genes` measures. `counts`: rows × genes (dense or sparse), all the row's genes (the
    library is their sum)."""
    import scipy.sparse as sp
    M = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    lib = np.asarray(M.sum(1)).ravel()
    idx = {g: j for j, g in enumerate(genes)}
    out = {}
    for p in programmes:
        if p.measured_fraction(genes) < p.min_fraction:
            out[p.name] = np.full(M.shape[0], np.nan)
            continue
        cols = [idx[g] for g in p.genes if g in idx]
        w = np.array([p.genes[g] for g in p.genes if g in idx], float)
        x = np.asarray(M[:, cols].todense(), float) @ w / w.sum()
        with np.errstate(divide="ignore", invalid="ignore"):
            out[p.name] = np.log1p(np.where(lib > 0, x / lib * scale, np.nan))
    return pd.DataFrame(out)


def dataset_scores(expression_store, dataset, programmes, rows=None) -> pd.DataFrame:
    """A dataset's programme scores per object row (spots for Visium)."""
    m = expression_store.matrix(dataset).tocsr()
    f = expression_store.features(dataset)
    gene = (f["type"] == "Gene Expression").to_numpy() if "type" in f.columns else np.ones(len(f), bool)
    m = m[:, np.flatnonzero(gene)]
    if rows is not None:
        m = m[np.asarray(rows, int)]
    return scores(m, f["name"].to_numpy()[gene].tolist(), programmes)


class ProgrammeRegistry:
    """Versioned programme records: `<root>/<name>/v<N>.json`."""

    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise ValueError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "programmes")

    def versions(self, name) -> list[int]:
        d = self.root / name
        return sorted(int(p.stem[1:]) for p in d.glob("v*.json")) if d.exists() else []

    def names(self) -> list[str]:
        return sorted(p.name for p in self.root.glob("*") if p.is_dir()) if self.root.exists() else []

    def register(self, p: Programme) -> Programme:
        for v in self.versions(p.name):
            old = self.get(f"{p.name}@{v}")
            if old.digest() == p.digest():
                return old
        v = (self.versions(p.name) or [0])[-1] + 1
        out = Programme(**{**asdict(p), "version": v})
        (self.root / p.name).mkdir(parents=True, exist_ok=True)
        (self.root / p.name / f"v{v}.json").write_text(json.dumps({**out.content(), "version": v}, indent=1) + "\n",
                                                       encoding="utf-8")
        return out

    def get(self, ref) -> Programme:
        name, _, v = str(ref).partition("@")
        vs = self.versions(name)
        if not vs:
            raise ValueError(f"no programme {name!r}")
        v = int(v) if v else vs[-1]
        if v not in vs:
            raise ValueError(f"programme {name!r} has no version {v}")
        raw = json.loads((self.root / name / f"v{v}.json").read_text(encoding="utf-8"))
        return Programme(**raw)
