"""Cell states (E4.15): user-defined, versioned sets of cells that trajectories run between, and
that experiments and Visium references can reuse (plan §2F).

A state is defined by one of:
- `labels`: the cells' labels (the object table's `cell_type`), e.g. `{labels: [PT]}`, or with
  `source`, an annotation source's labels (E4.5): `{labels: ["3"], source: "cluster:a/r1@0.2"}`;
- `clusters`: clusters of the analysis itself, `{clusters: [3, 5], resolution: 0.5}` (the
  analysis' chosen resolution when left out);
- `rule`: a marker rule over log CP10k, `"LRP2 > 4 and HAVCR1 < 3"` (terms `GENE op number`,
  op one of > >= < <=, joined by `and`);
- `node`: an atlas hierarchy node, `{node: Fibroblast}`: the cells whose label (from its
  source) maps to the node or a node under it, through the analysis' `hierarchy` (a registered
  version, `name@version`, or inline nodes and mappings);
- `within`: another state the definition is restricted to, e.g. `{rule: "PROM1 > 4", within: PT}`.

Records: `StateRegistry` (`<store>/states/<name>/v<N>.json`), the same content never twice.
"""
from __future__ import annotations

import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

_TERM = re.compile(r"^\s*([A-Za-z0-9_.\-]+)\s*(>=|<=|>|<)\s*(-?[0-9.]+(?:[eE][-+]?[0-9]+)?)\s*$")
KINDS = ("labels", "clusters", "rule", "node")


def parse_rule(rule: str) -> list[tuple[str, str, float]]:
    terms = []
    for part in re.split(r"\s+and\s+", rule.strip(), flags=re.IGNORECASE):
        m = _TERM.match(part)
        if not m:
            raise ValueError(f"rule term {part!r}: write GENE > number (>, >=, <, <=), joined by 'and'")
        terms.append((m.group(1), m.group(2), float(m.group(3))))
    if not terms:
        raise ValueError("an empty rule")
    return terms


@dataclass
class CellState:
    name: str
    definition: dict
    description: str = ""
    version: int | None = None
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        d = self.definition
        if not isinstance(d, dict):
            raise ValueError(f"state {self.name!r}: a definition is a mapping (labels, clusters, rule or node)")
        kinds = [k for k in KINDS if k in d]
        if len(kinds) != 1:
            raise ValueError(f"state {self.name!r}: give exactly one of {', '.join(KINDS)}")
        extra = set(d) - set(KINDS) - {"within", "resolution", "source"}
        if extra:
            raise ValueError(f"state {self.name!r}: unknown keys {sorted(extra)}")
        if "rule" in d:
            parse_rule(str(d["rule"]))
        elif "labels" in d and not d["labels"]:
            raise ValueError(f"state {self.name!r}: no labels")
        elif "clusters" in d and not d["clusters"]:
            raise ValueError(f"state {self.name!r}: no clusters")
        elif "node" in d and not str(d["node"]).strip():
            raise ValueError(f"state {self.name!r}: no node")

    @property
    def kind(self) -> str:
        return next(k for k in KINDS if k in self.definition)

    @property
    def ref(self):
        return f"{self.name}@{self.version}"

    def content(self) -> dict:
        d = asdict(self)
        d.pop("version")
        return d

    def digest(self) -> str:
        return hashlib.sha256(json.dumps(self.content(), sort_keys=True).encode()).hexdigest()


def members(state: CellState, labels, expression=None, clusters=None, resolution=None, others=None,
            nodes=None, annotations=None) -> np.ndarray:
    """Which cells belong to the state (bool per cell).
    - labels: the cells' labels;
    - expression: a callable gene -> log CP10k per cell (NaN where the gene is not measured);
    - clusters: {resolution: labels per cell} of the analysis, `resolution` its chosen one;
    - others: {name: CellState} for `within`;
    - nodes: a callable node -> bool per cell (the hierarchy's mappings over the cells' labels);
    - annotations: a callable source -> label per cell (None where unlabelled), for `labels` with a
      `source`."""
    d = state.definition
    n = len(labels)
    if "labels" in d:
        lab = labels
        if d.get("source"):
            if annotations is None:
                raise ValueError(f"state {state.name!r}: labels from {d['source']!r} need the annotation store")
            lab = annotations(str(d["source"]))
        m = np.isin(np.asarray(lab, dtype=object), np.array([str(x) for x in d["labels"]], dtype=object))
    elif "clusters" in d:
        if clusters is None:
            raise ValueError(f"state {state.name!r} is defined by clusters: run it within an analysis")
        r = float(d.get("resolution", resolution))
        if r not in clusters:
            raise ValueError(f"state {state.name!r}: the analysis has no clustering at resolution {r:g}")
        m = np.isin(np.asarray(clusters[r]), np.asarray(d["clusters"], int))
    elif "node" in d:
        if nodes is None:
            raise ValueError(f"state {state.name!r} is a hierarchy node: the analysis needs a hierarchy")
        m = np.asarray(nodes(str(d["node"])), bool)
    else:
        if expression is None:
            raise ValueError(f"state {state.name!r} is a marker rule: it needs expression")
        m = np.ones(n, bool)
        for gene, op, v in parse_rule(str(d["rule"])):
            x = np.asarray(expression(gene), float)
            if np.isnan(x).all():
                raise ValueError(f"state {state.name!r}: no dataset measures {gene!r}")
            with np.errstate(invalid="ignore"):
                m &= {">": x > v, ">=": x >= v, "<": x < v, "<=": x <= v}[op]
    if d.get("within"):
        if not others or d["within"] not in others:
            raise ValueError(f"state {state.name!r}: within {d['within']!r}, which is not defined")
        m &= members(others[d["within"]], labels, expression, clusters, resolution, others, nodes, annotations)
    return m


class StateRegistry:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise ValueError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "states")

    def versions(self, name) -> list[int]:
        d = self.root / name
        return sorted(int(p.stem[1:]) for p in d.glob("v*.json")) if d.exists() else []

    def names(self) -> list[str]:
        return sorted(p.name for p in self.root.iterdir() if p.is_dir()) if self.root.exists() else []

    def register(self, s: CellState) -> CellState:
        for v in self.versions(s.name):
            old = self.get(f"{s.name}@{v}")
            if old.digest() == s.digest():
                return old
        v = (self.versions(s.name) or [0])[-1] + 1
        out = CellState(**{**asdict(s), "version": v})
        (self.root / s.name).mkdir(parents=True, exist_ok=True)
        (self.root / s.name / f"v{v}.json").write_text(json.dumps(asdict(out), indent=1, sort_keys=True) + "\n",
                                                        encoding="utf-8")
        return out

    def get(self, ref) -> CellState:
        name, _, v = str(ref).partition("@")
        vs = self.versions(name)
        if not vs:
            raise ValueError(f"no state {name!r}")
        v = int(v) if v else vs[-1]
        if v not in vs:
            raise ValueError(f"no state {name}@{v} (versions {vs})")
        return CellState(**json.loads((self.root / name / f"v{v}.json").read_text(encoding="utf-8")))
