"""Deconvolution references (extension E2, task E2.10): built from the catalogue's single-cell
datasets, registered as versioned artefacts that deconvolution pipelines name.

    name: atlas-snrna                  # registered as atlas-snrna@1, @2, …
    release: r1
    select: {modality: [snrnaseq], qc: [passed]}    # cohorts: default every cohort
    hierarchy: kidney-hierarchy.yaml   # or inline {nodes, mappings}: the integration's
    depth: null                        # the hierarchy level of the types (default: the deepest)
    min_cells: 50                      # a type needs this many cells …
    min_donors: 3                      # … from this many donors, else it is coarsened
    max_cells_per_type: 2000           # cells kept per type in cells.h5ad (sampled, seeded)
    seed: 0

**Types.** Each cell's label is mapped onto the hierarchy with the integration's mappings,
then taken to `depth`.
- Unmapped cells are left out and counted.
- Cells mapped only to an inner node shallower than `depth` ("unresolved", e.g. a nucleus
  labelled `Immune`) are left out of the signatures and counted.
- **Coarsening:** a type with fewer than `min_cells` cells, or with cells from fewer than
  `min_donors` donors, is merged with its siblings into their parent. The parent replaces all
  of them, so the types stay a cut of the tree. This repeats until every type passes, or a
  type reaches the root. The report lists every merge and why.

**Genes.** Every gene the reference datasets measure in common. A deconvolution uses the genes
measured both in the reference and in the spots.

**Signatures.** For each type, the mean count per cell (`signatures.parquet`, genes × types).
Each dataset is first scaled so its median library size is the reference's. The scaling is per
dataset, not per cell, so a type with more RNA per cell keeps its larger signature.
Deconvolution then estimates proportions of cells, not of RNA.

**What is written** (`<store>/references/<name>@<version>/`):

| File | Contents |
|---|---|
| `reference.json` | the spec, its hash, the types with cells and donors, coverage of the hierarchy's leaves, the merges, unresolved and unmapped cells, the source datasets |
| `signatures.parquet` | genes × types: mean counts per cell (datasets scaled to one median library size) |
| `cells/` | the sampled cells: `matrix.mtx.gz` (genes × cells), `genes.tsv`, `obs.csv` (cell, type, donor, dataset), for R tools (RCTD, ENIGMA) |
| `cells.h5ad` | the same cells as AnnData (cells × genes, `obs` as `obs.csv`), for Python tools (cell2location); when anndata is installed |

**Trajectory states (E4.7b, plan §2B).** `states` splits one type's cells by an analysis'
trajectory (E4), so a deconvolution gives each spot its fraction of each state, such as early or
late injured PT:

    states:
      analysis: s5-rna                 # an analysis (E4) of single-cell data in the reference
      run: 20261212T081058-a92fea8e    # its run (default: the latest)
      trajectory: pt                   # one of the run's trajectories
      type: PT                         # the reference type whose cells it splits
      bins: 4                          # equal bins of pseudotime (0–1)
      branch: 0.5                      # past this pseudotime, each bin is split by lineage

A cell of the type in the trajectory gets the state `<type> <trajectory> <bin>/<bins>`; past
`branch`, `… (<end>)` after the declared end of its lineage (the declared lineage with the
largest weight). Cells of the type outside the trajectory (not in the run, or out of its scope)
stay the type. A state with fewer than `min_cells` cells or `min_donors` donors is merged with
the previous bin of its lineage (or the next, for the first), and the merge reported. The
record's `states` lists each state with its cells, bin, lineage and mean pseudotime, so a
spot's mean pseudotime is its states' fractions times their mean pseudotime
(`deconvolution.spot_states`). A deconvolution step against this reference maps each state to
its type, so type-level results are unchanged in kind.

Versions are immutable: building a spec whose content (spec and sources) matches an existing
version returns that version; anything else gets the next number.
"""
from __future__ import annotations

import datetime
import gzip
import io
import json
import shutil
import uuid
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from pydantic import BaseModel, ConfigDict, Field

from .pipelines.spec import digest

FORMAT_VERSION = 1


class ReferenceError(ValueError):
    pass


class StateSplit(BaseModel):
    model_config = ConfigDict(extra="forbid")
    analysis: str = Field(min_length=1)
    run: str | None = None
    trajectory: str = Field(min_length=1)
    type: str = Field(min_length=1)
    bins: int = Field(4, ge=1, le=20)
    branch: float = Field(0.5, ge=0, le=1)


class ReferenceSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    metaatlas_reference_version: int = FORMAT_VERSION
    name: str = Field(min_length=1, max_length=128, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
    description: str = ""
    release: str = Field(min_length=1)
    select: dict[str, Any] = {}
    hierarchy: dict[str, Any]
    depth: int | None = Field(None, ge=1)
    min_cells: int = Field(50, ge=1)
    min_donors: int = Field(3, ge=1)
    max_cells_per_type: int = Field(2000, ge=1)
    states: StateSplit | None = None
    seed: int = 0

    def hash(self) -> str:
        d = self.model_dump(mode="json")
        d.pop("name")
        d.pop("description")
        return digest(d)


def load(path) -> ReferenceSpec:
    path = Path(path)
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ReferenceError(f"{path}: not a YAML mapping")
    h = raw.get("hierarchy")
    if isinstance(h, str):
        hp = (path.parent / h) if not Path(h).is_absolute() else Path(h)
        raw["hierarchy"] = yaml.safe_load(hp.read_text(encoding="utf-8"))
    return ReferenceSpec(**raw)


class ReferenceRegistry:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise ReferenceError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "references")

    def list(self) -> list[dict]:
        if not self.root.exists():
            return []
        out = []
        for d in sorted(self.root.iterdir()):
            if (d / "reference.json").exists():
                r = json.loads((d / "reference.json").read_text(encoding="utf-8"))
                out.append({k: r.get(k) for k in ("ref", "name", "version", "release", "built", "content_hash",
                                                  "genes", "cells")} | {"types": list(r.get("types", {}))})
        return sorted(out, key=lambda r: (r["name"], r["version"]))

    def resolve(self, ref: str) -> str:
        """name@version, or name (its latest version)."""
        if "@" in ref:
            if not (self.root / ref / "reference.json").exists():
                raise ReferenceError(f"no reference {ref!r}")
            return ref
        vs = [r["version"] for r in self.list() if r["name"] == ref]
        if not vs:
            raise ReferenceError(f"no reference {ref!r}")
        return f"{ref}@{max(vs)}"

    def folder(self, ref: str) -> Path:
        return self.root / self.resolve(ref)

    def get(self, ref: str) -> dict:
        return json.loads((self.folder(ref) / "reference.json").read_text(encoding="utf-8"))

    def signatures(self, ref: str) -> pd.DataFrame:
        return pd.read_parquet(self.folder(ref) / "signatures.parquet")

    def build(self, catalog, spec: ReferenceSpec) -> dict:
        """Build (or find) the reference; returns its record."""
        built = _build(catalog, spec)
        same = [r for r in self.list() if r["name"] == spec.name]
        match = [r for r in same if r["content_hash"] == built["record"]["content_hash"]]
        if match:                       # the same content as an existing version: that version
            return {**self.get(max(match, key=lambda r: r["version"])["ref"]), "reused": True}
        version = 1 + max((r["version"] for r in same), default=0)
        ref = f"{spec.name}@{version}"
        rec = {**built["record"], "ref": ref, "version": version}
        self.root.mkdir(parents=True, exist_ok=True)
        tmp = self.root / f".tmp-{uuid.uuid4().hex[:8]}"
        tmp.mkdir()
        try:
            built["signatures"].to_parquet(tmp / "signatures.parquet")
            _write_cells(tmp, built["cells"], built["genes"], built["obs"])
            (tmp / "reference.json").write_text(json.dumps(rec, indent=1, default=str) + "\n", encoding="utf-8",
                                                newline="\n")
            tmp.rename(self.root / ref)
        except BaseException:
            shutil.rmtree(tmp, ignore_errors=True)
            raise
        return {**rec, "reused": False}


def _write_cells(folder, m, genes, obs):
    """cells/ (MEX: genes × cells) and, with anndata, cells.h5ad (cells × genes)."""
    import scipy.io
    import scipy.sparse as sp
    c = folder / "cells"
    c.mkdir()
    buf = io.BytesIO()
    scipy.io.mmwrite(buf, sp.coo_matrix(m.T))
    (c / "matrix.mtx.gz").write_bytes(gzip.compress(buf.getvalue(), mtime=0))
    pd.Series(genes).to_csv(c / "genes.tsv", index=False, header=False)
    obs.to_csv(c / "obs.csv", index=False)
    try:
        import anndata
    except ImportError:
        return
    a = anndata.AnnData(X=sp.csr_matrix(m, dtype=np.float32), obs=obs.set_index("cell"),
                        var=pd.DataFrame(index=list(genes)))
    a.write_h5ad(folder / "cells.h5ad")


def _build(catalog, spec: ReferenceSpec) -> dict:
    from .experiments.select import select
    from .experiments.spec import ExperimentSpec
    from .expression import GENE_TYPE, ExpressionStore
    from .integrate.hierarchy import UNMAPPED, Hierarchy, apply, build_mappings
    from .objects import ObjectStore
    h = Hierarchy.build(spec.hierarchy.get("nodes") or [])
    maps = build_mappings(spec.hierarchy.get("mappings") or [], h)
    top = max(h.depth(n) for n in h.nodes)
    depth = spec.depth or top
    if depth > top:
        raise ReferenceError(f"depth {depth} is deeper than the hierarchy ({top})")
    sel = {"modality": ["snrnaseq"], **spec.select}
    if not sel.get("cohorts"):                    # default: every cohort of the release
        sel["cohorts"] = sorted(c["id"] for c in catalog.records("cohort", release=spec.release))
    ex = ExperimentSpec(name=spec.name, release=spec.release, source={"objects": "ingested"}, select=sel,
                        design={"outcomes": [{"composition": {}}]})
    ds = select(catalog, ex).datasets
    if len(ds):     # a reference compares no cohorts: a donor in several of them is still a donor
        multi = ds["reasons"].fillna("").str.fullmatch(r"donor in several selected cohorts \(.*\)")
        ds = ds[ds["selected"] | multi]
    objects, es = ObjectStore.of(catalog), ExpressionStore.of(catalog)
    use = [r for _, r in ds.iterrows() if objects.meta(r["id"]) is not None and es.has(r["id"])]
    if not use:
        raise ReferenceError("no selected dataset has both an object table and counts (ingest them first)")
    genes = None
    for r in use:
        f = es.features(r["id"])
        g = list(f.loc[f["type"] == GENE_TYPE, "name"])
        genes = g if genes is None else [x for x in genes if x in set(g)]
    if not genes:
        raise ReferenceError("the reference datasets measure no gene in common")
    blocks, obs, unmapped, sources = [], [], 0, []
    for r in use:
        t = objects.read(r["id"])
        mapped, _ = apply(t[["cell_type", "cell_type_source"]], maps, h)
        node = mapped["atlas_type"].to_numpy()
        ok = node != UNMAPPED
        unmapped += int((~ok).sum())
        at = np.array([h.at_depth(n, depth) if o else "" for n, o in zip(node, ok, strict=True)], dtype=object)
        f = es.features(r["id"])
        col = {nm: i for i, nm in enumerate(f["name"]) if f["type"].iat[i] == GENE_TYPE}
        m = es.matrix(r["id"]).tocsr()[:, [col[g] for g in genes]]
        keep = np.flatnonzero(ok)
        blocks.append(m[keep])
        ids = es.cell_ids(r["id"])
        obs.append(pd.DataFrame({"cell": [f"{r['id']}:{ids[i]}" for i in keep], "type": at[keep],
                                 "donor": r["donor"], "dataset": r["id"], "row": keep}))
        meta = objects.meta(r["id"])
        sources.append({"dataset": r["id"], "donor": r["donor"],
                        "files": sorted((s["path"], s["sha256"]) for s in meta.get("sources", []))})
    import scipy.sparse as sp
    X = sp.vstack(blocks).tocsr()
    obs = pd.concat(obs, ignore_index=True)
    # The types: the nodes at `depth` (or shallower leaves) that cells are labelled with. A cell
    # labelled with an inner node above the types ("unresolved") is not in any type, until
    # coarsening makes that node a type.
    types = {a for a in obs["type"].unique() if h.depth(a) == depth or not h.children(a)}
    # coarsening: a type below min_cells / min_donors is merged with its siblings into the parent
    merges = []
    while True:
        cur = obs[obs["type"].isin(types)]
        stats = cur.groupby("type").agg(cells=("cell", "size"), donors=("donor", "nunique"))
        stats = stats.reindex(sorted(types), fill_value=0)
        weak = [t for t, s in stats.iterrows() if (s["cells"] < spec.min_cells or s["donors"] < spec.min_donors)
                and h.nodes[t].parent is not None]
        if not weak:
            break
        t = sorted(weak, key=lambda x: (-h.depth(x), x))[0]
        parent = h.nodes[t].parent
        sib = sorted(n for n in types if parent in h.path(n)[:-1])
        s = stats.loc[t]
        why = (f"{int(s['cells'])} cells < {spec.min_cells}" if s["cells"] < spec.min_cells
               else f"{int(s['donors'])} donors < {spec.min_donors}")
        for n in sib:
            merges.append({"type": n, "into": parent, "because": t, "reason": why})
        types = (types - set(sib)) | {parent}
        below = obs["type"].map(lambda n, p=parent: p in h.path(n)[:-1]).to_numpy(bool)
        obs.loc[below, "type"] = parent          # every cell under the parent, typed or unresolved
    resolved = obs["type"].isin(types).to_numpy()
    unresolved = int((~resolved).sum())
    obs = obs[resolved].reset_index(drop=True)
    X = X[np.flatnonzero(resolved)]
    split = None
    if spec.states is not None:
        split = _split_states(catalog, spec, obs, types)
        obs["type"] = split.pop("labels")
    stats = obs.groupby("type").agg(cells=("cell", "size"), donors=("donor", "nunique"))
    lib = np.asarray(X.sum(1)).ravel()
    target = float(np.median(lib[lib > 0])) if (lib > 0).any() else 1.0
    scale = np.ones(len(lib))
    for d in obs["dataset"].unique():              # per dataset: type differences in RNA content are kept
        rows = np.flatnonzero(obs["dataset"].to_numpy() == d)
        med = float(np.median(lib[rows])) if len(rows) else 0.0
        scale[rows] = target / med if med > 0 else 1.0
    Xs = sp.diags(scale) @ X
    sig = {}
    for t in stats.index:
        rows = np.flatnonzero(obs["type"].to_numpy() == t)
        sig[t] = np.asarray(Xs[rows].mean(0)).ravel()
    sig = pd.DataFrame(sig, index=genes)
    sig.index.name = "gene"
    rng = np.random.default_rng(spec.seed)
    keep = []
    for t in stats.index:
        rows = np.flatnonzero(obs["type"].to_numpy() == t)
        keep.extend(sorted(rng.choice(rows, size=min(len(rows), spec.max_cells_per_type), replace=False)))
    keep = np.array(sorted(keep), int)
    leaves = [n for n in h.nodes if (h.depth(n) == depth or (h.depth(n) < depth and not h.children(n)))]
    covered = {leaf: next((t for t in sorted(types) if t in h.path(leaf)), None) for leaf in leaves}
    content = digest({"spec": spec.hash(), "sources": sources, "genes": genes,
                      **({"states": {k: split[k] for k in ("run", "trajectory_sha256")}} if split else {})})
    record = {"name": spec.name, "release": spec.release, "spec": spec.model_dump(mode="json"),
              "spec_hash": spec.hash(), "content_hash": content, "depth": depth,
              "built": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
              "types": {t: {"cells": int(s["cells"]), "donors": int(s["donors"]),
                            "kept": int((obs["type"].to_numpy()[keep] == t).sum())} for t, s in stats.iterrows()},
              "coverage": covered, "missing_leaves": [leaf for leaf, t in covered.items() if t is None],
              "merges": merges, "unresolved_cells": unresolved, "unmapped_cells": unmapped,
              "cells": int(len(obs)), "genes": len(genes), "library_median": target,
              "datasets": sources, "states": split}
    return {"record": record, "signatures": sig, "cells": X[keep], "genes": genes,
            "obs": obs.iloc[keep].drop(columns="row").reset_index(drop=True)}


def _split_states(catalog, spec: ReferenceSpec, obs: pd.DataFrame, types) -> dict:
    """The states of `spec.states` for the reference's cells: new labels per cell, and the record."""
    import hashlib

    from .unsupervised.run import Analyses
    st = spec.states
    if st.type not in types:
        raise ReferenceError(f"states: {st.type!r} is not a type of this reference ({sorted(types)})")
    an = Analyses(catalog)
    runs = an.runs(st.analysis)
    if not runs:
        raise ReferenceError(f"states: analysis {st.analysis!r} has no run")
    run_id = st.run or runs[-1]["run_id"]
    try:
        folder = an.folder(st.analysis, run_id)
    except ValueError as e:
        raise ReferenceError(f"states: {e}") from None
    path = folder / f"trajectory_{st.trajectory}.parquet"
    if not path.exists():
        raise ReferenceError(f"states: run {run_id} of {st.analysis!r} has no trajectory {st.trajectory!r}")
    info = json.loads((folder / f"trajectory_{st.trajectory}.json").read_text(encoding="utf-8"))
    tp = pd.read_parquet(path)
    ends = {int(v): k for k, v in (info.get("lineage_of_end") or {}).items() if v is not None}
    declared = [j for j in sorted(ends)]
    key = pd.MultiIndex.from_frame(obs[["dataset", "row"]])
    tk = pd.MultiIndex.from_frame(tp[["dataset", "row"]])
    pos = tk.get_indexer(key)
    is_type = obs["type"].to_numpy() == st.type
    inside = is_type & (pos >= 0)
    pt = np.full(len(obs), np.nan)
    pt[inside] = tp["pseudotime"].to_numpy(float)[pos[inside]]
    inside &= np.isfinite(pt)
    bins = np.minimum((np.nan_to_num(pt) * st.bins).astype(int), st.bins - 1)
    lineage = np.full(len(obs), "", dtype=object)
    if declared:
        wcols = [f"weight_{j}" for j in declared]
        if all(c in tp.columns for c in wcols):
            w = tp[wcols].to_numpy(float)[pos[inside]]
            choice = np.array(declared)[np.nanargmax(np.where(np.isfinite(w), w, -np.inf), 1)]
        else:
            choice = tp["lineage"].to_numpy(int)[pos[inside]]
        past = pt[inside] > st.branch
        lineage[np.flatnonzero(inside)[past]] = [ends.get(int(c), "") for c in choice[past]]

    def name(b, lin):
        return f"{st.type} {st.trajectory} {b + 1}/{st.bins}" + (f" ({lin})" if lin else "")
    # chains: the shared bins, then each lineage's bins past the branch
    order = [(b, "") for b in range(st.bins)] + [(b, e) for e in sorted(set(ends.values())) for b in range(st.bins)]
    groups = {(b, lin): np.flatnonzero(inside & (bins == b) & (lineage == lin)) for b, lin in order}
    groups = {k: v for k, v in groups.items() if len(v)}
    donors = obs["donor"].to_numpy()
    merges = []
    while True:
        weak = [k for k, v in groups.items() if len(v) < spec.min_cells or len(set(donors[v])) < spec.min_donors]
        if not weak or len(groups) == 1:
            break
        k = weak[0]
        chain = sorted(g for g in groups if g[1] == k[1]) or []
        if len(chain) == 1:                      # a lineage with one bin: into the shared bins
            target = min(groups, key=lambda g: (g[1] != "", abs(g[0] - k[0]), g[0]))
        else:
            i = chain.index(k)
            target = chain[i - 1] if i > 0 else chain[1]
        merges.append({"state": name(*k), "into": name(*target), "cells": int(len(groups[k]))})
        groups[target] = np.concatenate([groups[target], groups.pop(k)])
    labels = obs["type"].to_numpy(dtype=object).copy()
    states = {}
    for k in sorted(groups, key=lambda g: (g[1], g[0])):
        idx = groups[k]
        labels[idx] = name(*k)
        states[name(*k)] = {"type": st.type, "bin": int(k[0]) + 1, "lineage": k[1] or None,
                            "pseudotime": float(np.mean(pt[idx])), "cells": int(len(idx)),
                            "donors": int(len(set(donors[idx])))}
    return {"labels": labels, "analysis": st.analysis, "run": run_id, "trajectory": st.trajectory, "type": st.type,
            "bins": st.bins, "branch": st.branch, "columns": states, "merges": merges,
            "outside": int((is_type & ~inside).sum()),
            "trajectory_sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
