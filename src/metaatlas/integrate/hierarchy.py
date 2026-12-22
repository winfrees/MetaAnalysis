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

from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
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


# ---- the hierarchy as a versioned record (E4.16) --------------------------------------------

ATLAS_TERM = "atlas"      # a node's `cl` when no Cell Ontology term fits (a node from a proposal)


def descendants(h: Hierarchy, name) -> set[str]:
    """The node and everything under it."""
    out, todo = {name}, [name]
    while todo:
        for c in h.children(todo.pop()):
            if c not in out:
                out.add(c)
                todo.append(c)
    return out


def node_members(h: Hierarchy, mappings: pd.DataFrame, labels, sources, node, extra=()) -> np.ndarray:
    """Cells whose label (from its source) maps to `node` or a node under it. `extra`: more
    (sources, labels) per cell, e.g. the clusters a cell is in (E4.5); a cell is in the node when
    any of its labels maps under it."""
    if node not in h.nodes:
        raise ValueError(f"no node {node!r} in the hierarchy")
    under = descendants(h, node)
    m = mappings[mappings["to"].isin(under)]
    keys = set(zip(m["source"].astype(str), m["label"].astype(str), strict=True))

    def clean(v):
        return ["" if x is None or (isinstance(x, float) and np.isnan(x)) else str(x) for x in v]
    out = np.zeros(len(labels), bool)
    for src, lab in [(sources, labels), *extra]:
        out |= np.array([(s, x) in keys for s, x in zip(clean(src), clean(lab), strict=True)], dtype=bool)
    return out


@dataclass
class HierarchyRecord:
    name: str
    version: int
    nodes: list[dict]
    mappings: list[dict]
    note: str = ""
    parent: str | None = None        # the version it was made from
    change: dict = field(default_factory=dict)   # e.g. {"added": "Myofibroblast", "proposal": "ab12…"}

    @property
    def ref(self) -> str:
        return f"{self.name}@{self.version}"

    def hierarchy(self, ontologies=None) -> Hierarchy:
        return build_nodes(self.nodes, ontologies)

    def mapping_table(self) -> pd.DataFrame:
        return build_mappings(self.mappings, self.hierarchy())


def build_nodes(nodes, ontologies=None) -> Hierarchy:
    """Hierarchy.build, letting atlas-term nodes (from accepted proposals) through the CL checks."""
    plain = [n for n in nodes if n.get("cl") != ATLAS_TERM]
    atlas = [n for n in nodes if n.get("cl") == ATLAS_TERM]
    if not atlas:
        return Hierarchy.build(nodes, ontologies)
    h = Hierarchy.build(plain, ontologies) if plain else None
    out = dict(h.nodes) if h else {}
    for raw in atlas:
        n = Node(**raw)
        if n.name in out:
            raise ValueError(f"the hierarchy has two nodes called {n.name!r}")
        out[n.name] = n
    for n in atlas:
        if n["parent"] not in out:
            raise ValueError(f"{n['name']}: unknown parent {n['parent']!r}")
    return Hierarchy(out, (h.issues if h else []) + [f"{n['name']} is an atlas term (no Cell Ontology term)"
                                                      for n in atlas])


def _digest(nodes, mappings) -> str:
    import hashlib
    import json
    return hashlib.sha256(json.dumps({"nodes": nodes, "mappings": mappings}, sort_keys=True).encode()).hexdigest()


class HierarchyRegistry:
    """`<store>/hierarchies/<name>/v<N>.json`. The same nodes and mappings are never stored twice."""

    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise ValueError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "hierarchies")

    def versions(self, name) -> list[int]:
        d = self.root / name
        return sorted(int(p.stem[1:]) for p in d.glob("v*.json")) if d.exists() else []

    def names(self) -> list[str]:
        return sorted(p.name for p in self.root.iterdir() if p.is_dir()) if self.root.exists() else []

    def register(self, name, nodes, mappings=(), note="", parent=None, change=None) -> HierarchyRecord:
        import json
        nodes, mappings = [dict(n) for n in nodes], [dict(m) for m in mappings]
        build_mappings(mappings, build_nodes(nodes))       # valid before it is stored
        dig = _digest(nodes, mappings)
        for v in self.versions(name):
            old = self.get(f"{name}@{v}")
            if _digest(old.nodes, old.mappings) == dig:
                return old
        v = (self.versions(name) or [0])[-1] + 1
        rec = HierarchyRecord(name=name, version=v, nodes=nodes, mappings=mappings, note=note, parent=parent,
                              change=change or {})
        (self.root / name).mkdir(parents=True, exist_ok=True)
        (self.root / name / f"v{v}.json").write_text(json.dumps({**asdict(rec), "digest": dig}, indent=1,
                                                                sort_keys=True) + "\n", encoding="utf-8")
        return rec

    def get(self, ref) -> HierarchyRecord:
        import json
        name, _, v = str(ref).partition("@")
        vs = self.versions(name)
        if not vs:
            raise KeyError(f"no hierarchy {name!r}")
        v = int(v) if v else vs[-1]
        if v not in vs:
            raise KeyError(f"no hierarchy {name}@{v} (versions {vs})")
        d = json.loads((self.root / name / f"v{v}.json").read_text(encoding="utf-8"))
        d.pop("digest", None)
        return HierarchyRecord(**d)

    def add_node(self, ref, node: dict, mappings=(), change=None) -> HierarchyRecord:
        """A new version of `ref` with `node` added and `mappings` added (replacing the same source
        and label)."""
        old = self.get(ref)
        if node["name"] in {n["name"] for n in old.nodes}:
            raise ValueError(f"{old.ref} already has a node {node['name']!r}")
        new = {(m["source"], m["label"]) for m in mappings}
        maps = [m for m in old.mappings if (m["source"], m["label"]) not in new] + [dict(m) for m in mappings]
        return self.register(old.name, old.nodes + [dict(node)], maps, parent=old.ref,
                             change={"added": node["name"], **(change or {})})


def resolve(hierarchy, catalog=None) -> tuple[Hierarchy, pd.DataFrame, str | None]:
    """A spec's hierarchy: inline ({nodes, mappings} or an object with them) or a registry ref
    `name@version`. Returns (hierarchy, mappings, the ref or None)."""
    if isinstance(hierarchy, str):
        if catalog is None:
            raise ValueError(f"hierarchy {hierarchy!r} is a registered record: a catalogue is needed")
        rec = HierarchyRegistry.of(catalog).get(hierarchy)
        if "@" not in hierarchy:
            raise ValueError(f"name the hierarchy's version ({rec.ref})")
        return rec.hierarchy(), rec.mapping_table(), rec.ref
    nodes = hierarchy["nodes"] if isinstance(hierarchy, dict) else hierarchy.nodes
    maps = hierarchy.get("mappings", []) if isinstance(hierarchy, dict) else hierarchy.mappings
    h = build_nodes(nodes)
    return h, build_mappings(maps, h), None
