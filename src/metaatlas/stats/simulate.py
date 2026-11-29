"""Simulated studies with known effects (task M5.5 power; requirements VV-STAT-*).

Each generator returns what an experiment run would give the models: a design table (unit,
group, site, …) and the responses, with the true effect known exactly.

- `composition_logit`: each unit's proportion of a target type is logit-normal around its
  group's mean (effect = difference in logit), the other types share the rest; counts are
  multinomial. The propeller estimand is the logit difference.
- `composition_dm`: counts from Dirichlet-multinomial regression, log α_k = intercept_k +
  effect_k · group (the DM / Bayesian estimand).
- `features`: log mean of a marker per dataset = μ + effect · group + site effect + donor effect
  + dataset effect; cells are log-normal around it. Returns donor means, dataset means and cells.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass
class Study:
    design: pd.DataFrame
    counts: pd.DataFrame | None = None        # units × types
    unit_values: pd.Series | None = None      # unit -> mean
    dataset_values: pd.DataFrame | None = None  # dataset, donor, mean
    cells: pd.DataFrame | None = None         # donor, group, value (for the pooled-cells control)
    truth: float = 0.0
    target: str = ""


TYPES = ("PT", "Endothelial", "Fibroblast", "Podocyte", "Macrophage", "T cell")
BASE = np.array([0.50, 0.17, 0.12, 0.08, 0.08, 0.05])
MU = float(np.log(800.0))   # log of a typical marker mean (a.u.)


def _design(rng, n_per_group, groups=("REF", "AKI"), sites=("SITE-A", "SITE-B"), confounding=0.0):
    rows = []
    for gi, g in enumerate(groups):
        for i in range(n_per_group):
            home = sites[gi % len(sites)]
            site = home if rng.random() < confounding else sites[int(rng.integers(len(sites)))]
            rows.append({"unit": f"{g}-{i:03d}", "donor": f"{g}-{i:03d}", "group": g, "site": site,
                         "sex": ("female", "male")[int(rng.integers(2))]})
    return pd.DataFrame(rows)


def composition_logit(rng, n_per_group=15, effect=0.0, target="Macrophage", sd=0.3, cells=(2000, 4000),
                      site_effect=0.0, confounding=0.0, groups=("REF", "AKI")) -> Study:
    d = _design(rng, n_per_group, groups, confounding=confounding)
    k = TYPES.index(target)
    base_logit = np.log(BASE[k] / (1 - BASE[k]))
    others = np.delete(BASE, k) / np.delete(BASE, k).sum()
    rows = []
    for _, u in d.iterrows():
        lt = base_logit + effect * (u["group"] == groups[1]) + site_effect * (u["site"] == "SITE-B") + rng.normal(0, sd)
        pt = 1 / (1 + np.exp(-lt))
        rest = rng.dirichlet(others * 200) * (1 - pt)
        p = np.insert(rest, k, pt)
        n = int(rng.integers(cells[0], cells[1] + 1))
        rows.append(rng.multinomial(n, p))
    counts = pd.DataFrame(rows, index=d["unit"], columns=TYPES)
    return Study(d, counts=counts, truth=effect, target=target)


def composition_dm(rng, n_per_group=15, effects=None, precision=150.0, cells=(400, 800), groups=("REF", "AKI")) -> Study:
    """Counts from DM regression: α_k = precision · BASE_k · exp(effect_k · group)."""
    d = _design(rng, n_per_group, groups)
    eff = np.zeros(len(TYPES)) if effects is None else np.array([effects.get(t, 0.0) for t in TYPES])
    rows = []
    for _, u in d.iterrows():
        alpha = precision * BASE * np.exp(eff * (u["group"] == groups[1]))
        p = rng.dirichlet(alpha)
        rows.append(rng.multinomial(int(rng.integers(cells[0], cells[1] + 1)), p))
    counts = pd.DataFrame(rows, index=d["unit"], columns=TYPES)
    s = Study(d, counts=counts)
    s.truth = eff  # per type
    return s


def features(rng, n_per_group=15, effect=0.0, donor_sd=0.15, dataset_sd=0.05, datasets=(1, 3),
             cells=(40, 120), cell_sd=0.25, site_effect=0.0, confounding=0.0, mu=MU,
             groups=("REF", "AKI")) -> Study:
    d = _design(rng, n_per_group, groups, confounding=confounding)
    ds_rows, cell_rows, unit_vals = [], [], {}
    for _, u in d.iterrows():
        donor_level = mu + effect * (u["group"] == groups[1]) + site_effect * (u["site"] == "SITE-B") \
            + rng.normal(0, donor_sd)
        all_cells = []
        for j in range(int(rng.integers(datasets[0], datasets[1] + 1))):
            level = donor_level + rng.normal(0, dataset_sd)
            n = int(rng.integers(cells[0], cells[1] + 1))
            x = np.exp(level + rng.normal(0, cell_sd, n))
            ds_rows.append({"dataset": f"{u['unit']}-d{j}", "donor": u["unit"], "mean": float(x.mean()), "n_cells": n})
            all_cells.append(x)
            cell_rows.append(pd.DataFrame({"donor": u["unit"], "group": u["group"], "value": x}))
        unit_vals[u["unit"]] = float(np.concatenate(all_cells).mean())
    return Study(d, unit_values=pd.Series(unit_vals), dataset_values=pd.DataFrame(ds_rows),
                 cells=pd.concat(cell_rows, ignore_index=True), truth=effect)


def spatial_null(rng, n_cells=600, size=500.0, types=TYPES, p=BASE):
    """Cells placed uniformly at random with types independent of position."""
    pts = rng.uniform(0, size, (n_cells, 2))
    lab = rng.choice(list(types), size=n_cells, p=p)
    return pts, lab
