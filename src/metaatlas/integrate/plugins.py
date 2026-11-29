"""Integration plug-ins (task M6.5): deeper integration methods that use the donor table and
the harmonised object tables, and leave the core unchanged (PLAN §7.6).

A plug-in is an object with `name`, `version` and `run(context, options) -> dict`. It writes
its files into `context.out` and returns a short summary (kept in `run.json`). It is found
by name among the built-in plug-ins and the `metaatlas.integrations` entry points:

    # pyproject.toml of a plug-in package
    [project.entry-points."metaatlas.integrations"]
    mofa = "my_package.mofa:MofaPlugin"

The context gives:
- `donor_table`: one row per donor (the wide donor × modality table);
- `long`: proportions per donor, modality, depth and node;
- `missingness`: per donor and modality, present or why not;
- `hierarchy`: the atlas hierarchy;
- `objects(modality)`: yields (dataset, donor, object table with `atlas_type`) per dataset;
- `out`: the plug-in's own folder; `seed`.

Built in: `pca`, a principal component analysis of the donors' centred log-ratio
proportions per modality (a simple factor model: the donors measured in every modality used).
"""
from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
from importlib.metadata import entry_points
from pathlib import Path
from typing import Protocol

import numpy as np
import pandas as pd

from .hierarchy import Hierarchy

GROUP = "metaatlas.integrations"


@dataclass
class PluginContext:
    donor_table: pd.DataFrame
    long: pd.DataFrame
    missingness: pd.DataFrame
    hierarchy: Hierarchy
    depth: int
    objects: Callable[[str], Iterator[tuple[str, str, pd.DataFrame]]]
    out: Path
    seed: int = 0


class IntegrationPlugin(Protocol):
    name: str
    version: str

    def run(self, context: PluginContext, options: dict) -> dict: ...


class PCAPlugin:
    name = "pca"
    version = "1"

    def run(self, context: PluginContext, options: dict) -> dict:
        long = context.long[context.long["depth"] == context.depth]
        mods = options.get("modalities") or sorted(long["modality"].unique())
        pseudo = float(options.get("pseudocount", 0.5))
        blocks = []
        for m in mods:
            w = long[long["modality"] == m].pivot_table(index="donor", columns="node", values="count", aggfunc="sum")
            clr = np.log(w + pseudo)
            clr = clr.sub(clr.mean(axis=1), axis=0)
            blocks.append(clr.add_prefix(f"{m}:"))
        X = pd.concat(blocks, axis=1, join="inner").dropna()
        k = int(min(options.get("components", 3), X.shape[0] - 1, X.shape[1]))
        if k < 1:
            return {"error": f"{len(X)} donor(s) measured in all of {', '.join(mods)}; PCA needs at least 2"}
        Z = X - X.mean()
        sd = Z.std(ddof=1).replace(0, 1.0)
        if options.get("scale", True):
            Z = Z / sd
        U, S, Vt = np.linalg.svd(Z.to_numpy(), full_matrices=False)
        var = S ** 2 / (S ** 2).sum()
        sign = np.sign(Vt[:k, np.abs(Vt[:k]).argmax(axis=1)].diagonal())   # a fixed sign per component
        sign[sign == 0] = 1
        scores = pd.DataFrame(U[:, :k] * S[:k] * sign, index=X.index, columns=[f"PC{i + 1}" for i in range(k)])
        loadings = pd.DataFrame((Vt[:k].T * sign), index=X.columns, columns=scores.columns)
        scores.to_csv(context.out / "scores.csv")
        loadings.to_csv(context.out / "loadings.csv")
        pd.DataFrame({"component": scores.columns, "variance_explained": var[:k]}).to_csv(
            context.out / "variance.csv", index=False)
        return {"donors": len(X), "variables": X.shape[1], "components": k,
                "variance_explained": [round(float(v), 4) for v in var[:k]]}


BUILTIN = {"pca": PCAPlugin}


def plugins() -> dict[str, type]:
    found = dict(BUILTIN)
    for ep in entry_points(group=GROUP):
        if ep.name not in found:
            found[ep.name] = ep
    return found


def get(name) -> IntegrationPlugin:
    found = plugins()
    if name not in found:
        raise ValueError(f"no integration plug-in {name!r} (available: {', '.join(sorted(found))})")
    obj = found[name]
    obj = obj.load() if hasattr(obj, "load") else obj
    return obj() if isinstance(obj, type) else obj
