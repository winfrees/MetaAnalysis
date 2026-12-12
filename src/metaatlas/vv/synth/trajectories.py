"""The synthetic atlas, tier S5: cell states and lineages for unsupervised analysis (E4.13).

`add(folder)` takes a folder written by `atlas.generate` and gives every donor one more
snRNA-seq dataset, `<specimen>-<region>-snrnaseq-s5` (an AnnData file), whose nuclei carry
**two unrelated planted lineages**, so nothing depends on one biology:

- **PT, branching:** a nucleus' position s runs from healthy (0) to injured (the branch point,
  0.5), then on to **repaired** or **failed repair** (1). Gene programmes follow s: healthy
  genes fall, injury genes rise to the branch point (and fall again on the repair branch),
  repair and failed-repair genes rise only on their branch.
- **Endothelial, linear:** activation a from 0 to 1, with activation genes rising and resting
  genes falling.

Donors sit at known positions: the mean of s and a per donor, and the share of failed repair
past the branch point, are planted per cohort (`COHORTS`), with donor-level noise. AKI donors are
shifted along both lineages.

Also planted:
- **a sub-type the hierarchy lacks:** a share of fibroblasts are myofibroblasts, with their own
  genes, labelled `Fibroblast` (for node proposals);
- **an artefact cluster:** one donor's dataset holds a population of stressed nuclei, with its
  own strong programme and weakened type markers, labelled `PT`;
- **a cohort × pseudotime interaction:** in AKI donors' PT cells only, `SPP1` rises along s (×6
  at s = 1), for along-pseudotime tests;
- **batch effects:** a gene-wise multiplicative effect per site and per dataset (log-normal).

Counts are negative binomial around library × the cell's profile. Labels (`cell_type`) are the
types only, never the states. The truth is per nucleus in `truth/s5/<dataset>.cells.csv` (type,
state, s, branch, a, artefact, myofibroblast) and the parameters in `truth/s5.json`.

Nuclei come from their own random stream, so the other tiers are unchanged.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .atlas import CELL_TYPES

TYPES = list(CELL_TYPES)
SUFFIX = "-snrnaseq-s5"
NUCLEI, QUICK_NUCLEI = 1500, 700
N_MARKERS = 15                  # marker genes per type
N_PROGRAMME = 15                # genes per programme
N_BACKGROUND = 120
MARKER_FOLD = 8.0
PROGRAMME_FOLD = 6.0
LIBRARY = (2000.0, 0.35)        # median and log-sd of the library
DISPERSION = 10.0
SITE_SD, DATASET_SD = 0.15, 0.1
MYOFIBROBLAST = 0.35            # of fibroblasts
ARTEFACT = 0.08                 # of the artefact donor's nuclei
BRANCH = 0.5                    # s at the branch point
# a cohort × pseudotime interaction: in this cohort's PT cells only, the gene rises along s
INTERACTION = {"gene": "SPP1", "cohort": "AKI", "fold": PROGRAMME_FOLD}   # as strong as the programmes
# per cohort: the mean of s (PT) and a (EC) and the share of failed repair past the branch point
COHORTS = {"REF": {"s": 0.30, "a": 0.30, "failed": 0.30},
           "AKI": {"s": 0.50, "a": 0.55, "failed": 0.55},
           "CKD": {"s": 0.40, "a": 0.40, "failed": 0.65}}
DONOR_SD = 0.04                 # donor-level noise around the cohort's means
CONCENTRATION = 5.0             # Beta concentration of s and a within a donor
STATES = {"PT": ("PT healthy", "PT injured", "PT repaired", "PT failed"), "Endothelial": ("EC resting", "EC activated")}
NAMED = {"injury": ["HAVCR1", "VCAM1", "LCN2"], "healthy": ["LRP2", "CUBN", "SLC34A1"],
         "repair": ["PROM1", "SOX9"], "failed": ["CCL2", "TNC"], "ec_active": ["SELE", "ICAM1"],
         "ec_rest": ["PLVAP"]}

# States and trajectories an analysis of S5 uses (marker-rule states within the type labels); the
# V&V checks (VV-UNS-*) and the demo store's analysis share them.
ANALYSIS_STATES = {
    "PT": {"labels": ["PT"]},
    "PT healthy": {"rule": "LRP2 > 3.6", "within": "PT"},
    "PT repaired": {"rule": "PROM1 > 2.6", "within": "PT"},
    "PT failed": {"rule": "CCL2 > 3.3", "within": "PT"},
    "EC": {"labels": ["Endothelial"]},
    "EC resting": {"rule": "PLVAP > 3.3", "within": "EC"},
    "EC activated": {"rule": "SELE > 3.9", "within": "EC"},
}
ANALYSIS_TRAJECTORIES = [
    {"name": "pt", "scope": "PT", "start": "PT healthy", "ends": ["PT repaired", "PT failed"]},
    # one unbranched lineage: diffusion pseudotime (Slingshot adds a lineage per leaf of its tree)
    {"name": "ec", "scope": "EC", "start": "EC resting", "ends": ["EC activated"], "method": "dpt"},
]


def genes() -> dict[str, list[str]]:
    """The gene sets, in order: markers per type, the programmes, the artefact, background."""
    sets, k = {}, 0

    def block(name, n, named=()):
        nonlocal k
        out = list(named)
        while len(out) < n:
            k += 1
            out.append(f"S5G{k:04d}")
        sets[name] = out
    for t in TYPES:
        block(f"marker:{t}", N_MARKERS)
    block("marker:Myofibroblast", N_MARKERS, ["ACTA2", "POSTN"])
    block("pt:healthy", 10, NAMED["healthy"])
    block("pt:injury", N_PROGRAMME, NAMED["injury"])
    block("pt:repair", N_PROGRAMME, NAMED["repair"])
    block("pt:failed", N_PROGRAMME, NAMED["failed"])
    block("ec:active", N_PROGRAMME, NAMED["ec_active"])
    block("ec:rest", 5, NAMED["ec_rest"])
    block("artefact", N_PROGRAMME, ["HSPA1A", "FOS", "JUN"])
    block("background", N_BACKGROUND, [INTERACTION["gene"]])
    return sets


def pt_programmes(s, branch):
    """Fold changes of the PT programmes at position s (branch: 0 trunk / repair, 1 failed)."""
    s = np.asarray(s, float)
    failed = np.asarray(branch) == 1
    up = np.clip(s / BRANCH, 0, 1)                         # 0 → 1 along the trunk
    past = np.clip((s - BRANCH) / (1 - BRANCH), 0, 1)      # 0 → 1 past the branch point
    f = PROGRAMME_FOLD - 1
    healthy = 1 + f * (1 - up)
    injury = 1 + f * np.where(failed, up, up * (1 - 0.8 * past))
    repair = 1 + f * np.where(failed, 0, past)
    fail = 1 + f * np.where(failed, past, 0)
    return {"pt:healthy": healthy, "pt:injury": injury, "pt:repair": repair, "pt:failed": fail}


def pt_state(s, branch):
    s = np.asarray(s, float)
    return np.where(s < 0.25, "PT healthy", np.where(s < 0.65, "PT injured",
                                                     np.where(np.asarray(branch) == 1, "PT failed", "PT repaired")))


def ec_state(a):
    return np.where(np.asarray(a, float) < 0.5, "EC resting", "EC activated")


def _nb(rng, mu):
    lam = rng.gamma(DISPERSION, np.asarray(mu, float) / DISPERSION)
    return rng.poisson(lam)


def add(folder, seed=None, quick=None, batch=True) -> dict:
    """Write tier S5 into an S1 folder. Returns the summary (also `truth/s5.json`). `batch=False`:
    the same nuclei without the site and dataset effects (the batch-free control of VV-UNS-02)."""
    import anndata
    import scipy.sparse as sp
    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    info = json.loads((truth / "atlas.json").read_text(encoding="utf-8"))
    seed = int(info["spec"]["seed"]) if seed is None else seed
    donors = pd.read_csv(truth / "donors.csv").set_index("donor")
    quick = len(donors) <= 25 if quick is None else quick
    n_cells = QUICK_NUCLEI if quick else NUCLEI
    rng = np.random.default_rng([seed, 50])
    sets = genes()
    gl = [g for v in sets.values() for g in v]
    col = {g: j for j, g in enumerate(gl)}
    idx = {k: np.array([col[g] for g in v]) for k, v in sets.items()}
    base = rng.lognormal(np.log(0.3), 0.8, len(gl))
    profile = {}
    for t in TYPES + ["Myofibroblast"]:
        p = base.copy()
        p[idx[f"marker:{t}"]] *= MARKER_FOLD
        if t == "Myofibroblast":
            p[idx["marker:Fibroblast"]] *= MARKER_FOLD
        profile[t] = p
    dsv = pd.read_csv(man / "datasets.csv", dtype=str, keep_default_na=False)
    tds = pd.read_csv(truth / "datasets.csv")
    sites = sorted(tds["site"].dropna().unique())
    site_fx = {s: rng.lognormal(0, SITE_SD, len(gl)) for s in sites}
    artefact_donor = sorted(donors.index[donors["cohort"] == "AKI"])[0] if (donors["cohort"] == "AKI").any() \
        else sorted(donors.index)[0]
    (truth / "s5").mkdir(parents=True, exist_ok=True)
    new_rows, files, out, donor_rows = [], [], [], []
    for donor in sorted(donors.index):
        mine = tds[tds["donor"] == donor].sort_values("dataset")
        first = mine.iloc[0]
        did = f"{first['region']}{SUFFIX}"
        base_row = dsv[dsv["id"] == first["dataset"]].iloc[0].to_dict()
        new_rows.append({**base_row, "id": did, "modality": "snrnaseq", "qc": "passed"})
        cohort = donors.at[donor, "cohort"]
        c = COHORTS.get(cohort, COHORTS["REF"])
        m_s = float(np.clip(c["s"] + rng.normal(0, DONOR_SD), 0.05, 0.95))
        m_a = float(np.clip(c["a"] + rng.normal(0, DONOR_SD), 0.05, 0.95))
        f_fail = float(np.clip(c["failed"] + rng.normal(0, DONOR_SD), 0.02, 0.98))
        p = np.array([float(donors.at[donor, t]) for t in TYPES])
        types = np.array(TYPES, dtype=object)[rng.choice(len(TYPES), size=n_cells, p=p / p.sum())]
        n = n_cells
        s = rng.beta(m_s * CONCENTRATION, (1 - m_s) * CONCENTRATION, n)
        branch = np.where(s > BRANCH, (rng.random(n) < f_fail).astype(int), -1)
        a = rng.beta(m_a * CONCENTRATION, (1 - m_a) * CONCENTRATION, n)
        myo = (types == "Fibroblast") & (rng.random(n) < MYOFIBROBLAST)
        art = np.zeros(n, bool)
        if donor == artefact_donor:
            art = rng.random(n) < ARTEFACT
        mu = np.array([profile["Myofibroblast" if myo[i] else types[i]] for i in range(n)])
        is_pt, is_ec = types == "PT", types == "Endothelial"
        for k, fold in pt_programmes(s[is_pt], np.maximum(branch[is_pt], 0)).items():
            mu[np.ix_(is_pt, idx[k])] *= fold[:, None]
        mu[np.ix_(is_ec, idx["ec:active"])] *= (1 + (PROGRAMME_FOLD - 1) * a[is_ec])[:, None]
        mu[np.ix_(is_ec, idx["ec:rest"])] *= (1 + (PROGRAMME_FOLD - 1) * (1 - a[is_ec]))[:, None]
        if cohort == INTERACTION["cohort"]:     # no random draw: the other values are unchanged
            mu[is_pt, col[INTERACTION["gene"]]] *= 1 + (INTERACTION["fold"] - 1) * s[is_pt]
        if art.any():
            markers = np.concatenate([idx[f"marker:{t}"] for t in TYPES])
            mu[np.ix_(art, markers)] = base[markers]
            mu[np.ix_(art, idx["artefact"])] *= 4 * PROGRAMME_FOLD
        fx = site_fx[first["site"]] * rng.lognormal(0, DATASET_SD, len(gl))
        if batch:
            mu *= fx
        mu /= mu.sum(1, keepdims=True)
        lib = rng.lognormal(np.log(LIBRARY[0]), LIBRARY[1], n)
        X = _nb(rng, mu * lib[:, None]).astype(np.float32)
        labels = np.where(art, "PT", types)
        state = np.where(is_pt, pt_state(s, np.maximum(branch, 0)), np.where(is_ec, ec_state(a), types))
        state = np.where(myo, "Myofibroblast", state)
        state = np.where(art, "(artefact)", state)
        names = [f"{did}-{i + 1}" for i in range(n)]
        obs = pd.DataFrame({"cell_type": pd.Categorical(labels), "total_counts": X.sum(1),
                            "n_genes_by_counts": (X > 0).sum(1).astype(np.int64)}, index=names)
        anndata.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=gl)).write_h5ad(man / f"data/{did}.h5ad")
        files.append((did, f"data/{did}.h5ad", "table", "anndata"))
        pd.DataFrame({"cell": names, "row": np.arange(n), "type": np.where(art, "(artefact)", types), "state": state,
                      "s": np.where(is_pt & ~art, s, np.nan), "branch": np.where(is_pt & ~art, branch, -9),
                      "a": np.where(is_ec & ~art, a, np.nan), "artefact": art.astype(int),
                      "myofibroblast": myo.astype(int)}).to_csv(
            truth / "s5" / f"{did}.cells.csv", index=False, lineterminator="\n", float_format="%.6g")
        out.append({"dataset": did, "donor": donor, "cohort": cohort, "site": first["site"], "nuclei": n,
                    "artefact": int(art.sum()), "myofibroblast": int(myo.sum())})
        donor_rows.append({"donor": donor, "cohort": cohort, "dataset": did, "mean_s": m_s, "mean_a": m_a,
                           "failed": f_fail})
    pd.concat([dsv, pd.DataFrame(new_rows)], ignore_index=True)[list(dsv.columns)].to_csv(
        man / "datasets.csv", index=False, lineterminator="\n")
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    pd.DataFrame(out).to_csv(truth / "s5.csv", index=False, lineterminator="\n")
    pd.DataFrame(donor_rows).to_csv(truth / "s5_donors.csv", index=False, lineterminator="\n", float_format="%.6g")
    summary = {"seed": seed, "datasets": [o["dataset"] for o in out], "nuclei_per_dataset": n_cells,
               "genes": sets, "cohorts": COHORTS, "donor_sd": DONOR_SD, "concentration": CONCENTRATION,
               "branch": BRANCH, "interaction": INTERACTION, "states": STATES, "myofibroblast": MYOFIBROBLAST,
               "artefact": {"donor": artefact_donor, "share": ARTEFACT}, "site_sd": SITE_SD,
               "dataset_sd": DATASET_SD, "batch": batch, "dispersion": DISPERSION, "library": LIBRARY}
    (truth / "s5.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    return summary
