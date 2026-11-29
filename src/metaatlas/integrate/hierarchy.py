"""The atlas cell type hierarchy and label mappings (task M6.1, PLAN §7).

    hierarchy:                       # every node has a Cell Ontology term
      - {name: Cell, cl: CL:0000000}
      - {name: Epithelial, cl: CL:0000066, parent: Cell}
      - {name: PT, cl: CL:0002306, parent: Epithelial}
      ...
    mappings:                        # each source's labels onto the hierarchy
      - {source: "anndata:cell_type", label: PT-S1, to: PT}
      - {source: "anndata:cell_type", label: Doublet, to: null, reason: technical artefact}

A mapping is 1:1, many-to-one (two subtypes onto one atlas type), coarsening (a label onto a
parent node, when the source cannot tell the children apart), or unmapped (`to: null`, with a
reason). A label with no mapping is unmapped too, reported as "no mapping". Objects keep their
original label; the harmonised one is added (`atlas_type`, `atlas_cl`).

`at_depth(node, depth)` gives a node's ancestor at that depth (the root is depth 0; a shallower
node stays itself, as "unresolved" at the deeper level). Proportions at a parent are then the
sums of its children's (requirement VV-INT-04).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field

from ..ontology import Ontologies

UNMAPPED = "(unmapped)"


class Node(BaseModel):
    model_config = ConfigDict(extra="forbid")
    name: str = Field(min_length=1)
    cl: str
    parent: str | None = None
    description: str = ""


class Mapping(BaseModel):
    model_config = ConfigDict(extra="forbid", populate_by_name=True)
    source: str = Field(min_length=1)        # an object table's cell_type_source, e.g. "anndata:cell_type"
    label: str = Field(min_length=1)
    to: str | None                           # an atlas node, or None (unmapped)
    reason: str = ""


@dataclass
class Hierarchy:
    nodes: dict[str, Node]
    issues: list[str] = field(default_factory=list)

    @classmethod
    def build(cls, nodes: list[dict], ontologies: Ontologies | None = None) -> Hierarchy:
        onto = ontologies or Ontologies()
        out, issues = {}, []
        for raw in nodes:
            n = Node(**raw)
            if n.name in out:
                raise ValueError(f"the hierarchy has two nodes called {n.name!r}")
            out[n.name] = n
        roots = [n for n in out.values() if n.parent is None]
        if len(roots) != 1:
            raise ValueError(f"the hierarchy needs exactly one root (found {len(roots)}: {[r.name for r in roots]})")
        for n in out.values():
            if n.parent is not None and n.parent not in out:
                raise ValueError(f"{n.name}: unknown parent {n.parent!r}")
            c = onto.check("CL", n.cl)
            if not c.ok:
                raise ValueError(f"{n.name}: {c.message}")
        h = cls(out, issues)
        for n in out.values():  # cycles
            seen, x = set(), n
            while x.parent is not None:
                if x.name in seen:
                    raise ValueError(f"the hierarchy has a cycle through {n.name!r}")
                seen.add(x.name)
                x = out[x.parent]
        for n in out.values():  # does the CL term sit under the parent's CL term?
            if n.parent is not None and not onto.within("CL", n.cl, out[n.parent].cl):
                issues.append(f"{n.name} ({n.cl}) is not under {n.parent} ({out[n.parent].cl}) in the Cell Ontology")
        return h

    @property
    def root(self) -> str:
        return next(n.name for n in self.nodes.values() if n.parent is None)

    def path(self, name) -> list[str]:
        out = [name]
        while self.nodes[out[-1]].parent is not None:
            out.append(self.nodes[out[-1]].parent)
        return out[::-1]

    def depth(self, name) -> int:
        return len(self.path(name)) - 1

    def children(self, name) -> list[str]:
        return [n.name for n in self.nodes.values() if n.parent == name]

    def leaves(self) -> list[str]:
        return [n for n in self.nodes if not self.children(n)]

    def at_depth(self, name, depth) -> str:
        """The ancestor of `name` at `depth` (a node shallower than that maps to itself)."""
        p = self.path(name)
        return p[min(depth, len(p) - 1)]

    def table(self) -> pd.DataFrame:
        return pd.DataFrame([{"name": n.name, "cl": n.cl, "parent": n.parent, "depth": self.depth(n.name),
                              "path": " > ".join(self.path(n.name))} for n in self.nodes.values()])


def build_mappings(rows: list[dict], hierarchy: Hierarchy) -> pd.DataFrame:
    maps = [Mapping(**r) for r in rows]
    seen = {}
    for m in maps:
        k = (m.source, m.label)
        if k in seen:
            raise ValueError(f"{m.source}: label {m.label!r} is mapped twice")
        seen[k] = m
        if m.to is not None and m.to not in hierarchy.nodes:
            raise ValueError(f"{m.source}: {m.label!r} maps to {m.to!r}, which is not in the hierarchy")
        if m.to is None and not m.reason:
            raise ValueError(f"{m.source}: {m.label!r} is unmapped without a reason")
    return pd.DataFrame([m.model_dump() for m in maps], columns=["source", "label", "to", "reason"])


def apply(frame: pd.DataFrame, mappings: pd.DataFrame, hierarchy: Hierarchy) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Add atlas_type / atlas_cl to an object table. Returns (frame, label report)."""
    src = frame["cell_type_source"].astype(object).where(frame["cell_type_source"].notna(), "")
    lab = frame["cell_type"].astype(object).where(frame["cell_type"].notna(), "")
    key = pd.MultiIndex.from_arrays([src, lab])
    table = mappings.set_index(["source", "label"])
    to = pd.Series(table["to"].reindex(key).to_numpy(), index=frame.index)
    reason = pd.Series(table["reason"].reindex(key).to_numpy(), index=frame.index)
    has_map = pd.Series(key.isin(table.index), index=frame.index)
    out = frame.copy()
    out["atlas_type"] = to.where(to.notna(), UNMAPPED)
    out["atlas_cl"] = out["atlas_type"].map(lambda t: hierarchy.nodes[t].cl if t in hierarchy.nodes else None)
    report = (pd.DataFrame({"source": src, "label": lab, "atlas_type": out["atlas_type"], "mapped": has_map,
                            "reason": reason.where(has_map, "no mapping")})
              .groupby(["source", "label", "atlas_type", "mapped", "reason"], dropna=False).size()
              .reset_index(name="objects"))
    return out, report
