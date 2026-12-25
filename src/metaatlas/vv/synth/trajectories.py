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

**Other technologies** (`technologies=`, E4.1): the same donors' positions along both lineages,
measured again:
- `xenium`: a section per donor (`<region>-xenium-s5`), alternately on a v1-sized panel (the
  markers and the first genes of each programme, `XEN-S5-V1`, family `xenium-v1`) and a 5K-sized
  one (every S5 gene, `XEN-S5-5K`, family `xenium-prime-5k`). Counts scale with the cell's area;
  each panel family has its own gene-wise probe efficiency (the panel-family batch). The bundle's
  graph-based clustering names the types.
- `visium`: a Visium section per donor (`<region>-visium-s5`, Space Ranger's output), laid out in
  planted **tissue domains** (`VISIUM_DOMAINS`: cortex; glomeruli as disks; an injured region, a
  disk whose radius grows with the donor's mean injury; a fibrotic band along one edge, whose
  width grows with the donor's share of failed repair). Cells (about 7 per spot) take their type
  from their domain's composition; PT cells' position s and endothelial activation a fall with
  the distance from the injured region's centre (a **spatial gradient of injury**). A spot's
  counts are the sum of its cells' S5 profiles, captured at `VISIUM_CAPTURE`, with a library
  factor per spot; `VISIUM_NOISY` of the spots are low-quality (a tenth of the counts). The
  truth per spot: the domain at its centre, its cells per type and per PT state, its PT cells'
  mean s, its distance from the injured centre, and whether it is noisy.
- `imaging`: a 3D cytometry dataset per donor (`<region>-3d-cytometry-s5`), IBIF napari's table,
  with marker intensities (`IMAGING_MARKERS`: identity markers, the programmes' named genes) and
  cell volume (PT cells swell with injury). Each site has its own panel: its own channel order,
  its own reagents (the CD3 clone, KIM-1 named by its alias at one site) and a gain per marker;
  one site also stains SOX9, so SOX9 is not on every panel. Each staining run has a smaller gain.
  Intensities are log-normal around background + signal.
- `post-xenium-if` (with `xenium`; E4.9): every third Xenium section stained again by IF after
  the Xenium run (`<region>-post-xenium-if-s5`, modality `multiplex-if`): IBIF napari's table
  with one more column, `xenium cell`, the Xenium cell id each object was measured in. The
  identity markers and the programmes' named genes (`POST_IF_MARKERS`); the registration keeps
  `POST_IF_REGISTERED` of the cells and links `POST_IF_MISLINKED` of the objects to a
  neighbouring cell. Each type's first RNA marker gene is named for the protein its identity
  marker targets (HNF4A for PT, ...), so marker profiles can be compared by target.

Their truth is per cell in the same `truth/s5/<dataset>.cells.csv` format; the artefact
population is in snRNA-seq only. Each technology has its own random stream.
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
    for t in TYPES:          # each type's first marker gene: the symbol its imaging marker targets
        block(f"marker:{t}", N_MARKERS, [m for m, w in IMAGING_MARKERS.items() if w == f"type:{t}"][:1])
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


def add(folder, seed=None, quick=None, batch=True, technologies=("snrnaseq",), noncomparable=False) -> dict:
    """Write tier S5 into an S1 folder. Returns the summary (also `truth/s5.json`). `batch=False`:
    the same nuclei without the site and dataset effects (the batch-free control of VV-UNS-02).
    `technologies`: snrnaseq (always), xenium, imaging, visium, post-xenium-if (with xenium).
    `noncomparable`: imaging gets one more marker (NONCOMPARABLE), specific at one site and not at
    the others (VV-UNS-14), from its own random stream, so the other values are unchanged."""
    unknown = set(technologies) - {"snrnaseq", "xenium", "imaging", "visium", "post-xenium-if"}
    if unknown:
        raise ValueError(f"unknown technologies {sorted(unknown)}")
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
        out.append({"dataset": did, "technology": "snrnaseq", "donor": donor, "cohort": cohort, "site": first["site"],
                    "nuclei": n,
                    "artefact": int(art.sum()), "myofibroblast": int(myo.sum())})
        donor_rows.append({"donor": donor, "cohort": cohort, "dataset": did, "mean_s": m_s, "mean_a": m_a,
                           "failed": f_fail})
    extra = {}
    dr = pd.DataFrame(donor_rows).set_index("donor")
    if "xenium" in technologies:
        extra["xenium"] = _xenium(folder, seed, n_cells, dr, donors, tds, dsv, profile, sets, quick, batch)
    if "imaging" in technologies:
        extra["imaging"] = _imaging(folder, seed, n_cells, dr, donors, tds, dsv, batch, noncomparable)
    if "visium" in technologies:
        extra["visium"] = _visium(folder, seed, quick, dr, donors, tds, dsv, profile, sets, batch)
    xcells = extra["xenium"].pop("_cells") if "xenium" in extra else {}
    if "post-xenium-if" in technologies:
        if not xcells:
            raise ValueError("post-xenium-if needs xenium")
        extra["post-xenium-if"] = _post_if(folder, seed, xcells, donors, batch)
    for e in extra.values():
        new_rows.extend(e.pop("rows"))
        files.extend(e.pop("files"))
        out.extend(e.pop("out"))
    if "xenium" in technologies:
        for c in ("panel", "source_release"):
            if c not in dsv.columns:
                dsv[c] = ""
    pd.concat([dsv, pd.DataFrame(new_rows)], ignore_index=True)[list(dsv.columns)].fillna("").to_csv(
        man / "datasets.csv", index=False, lineterminator="\n")
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    pd.DataFrame(out).to_csv(truth / "s5.csv", index=False, lineterminator="\n")
    pd.DataFrame(donor_rows).to_csv(truth / "s5_donors.csv", index=False, lineterminator="\n", float_format="%.6g")
    summary = {"seed": seed, "datasets": [o["dataset"] for o in out], "nuclei_per_dataset": n_cells,
               "genes": sets, "cohorts": COHORTS, "donor_sd": DONOR_SD, "concentration": CONCENTRATION,
               "branch": BRANCH, "interaction": INTERACTION, "states": STATES, "myofibroblast": MYOFIBROBLAST,
               "artefact": {"donor": artefact_donor, "share": ARTEFACT}, "site_sd": SITE_SD,
               "dataset_sd": DATASET_SD, "batch": batch, "dispersion": DISPERSION, "library": LIBRARY,
               "technologies": list(dict.fromkeys(["snrnaseq", *technologies]))}
    summary["datasets"] = [o["dataset"] for o in out if o.get("technology", "snrnaseq") == "snrnaseq"]
    for k, e in extra.items():
        summary[k] = e
    for k in ("snrnaseq",):
        summary[k] = {"datasets": summary["datasets"]}
    (truth / "s5.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    return summary


# ---- other technologies (E4.1) ---------------------------------------------------------------

XENIUM_PANELS = {"XEN-S5-V1": {"family": "xenium-v1", "name": "Synthetic S5 Xenium v1 panel"},
                 "XEN-S5-5K": {"family": "xenium-prime-5k", "name": "Synthetic S5 Xenium Prime 5K panel"}}
XENIUM_V1_PER_BLOCK = 8         # genes per marker set and programme on the v1 panel
XENIUM_V1_BACKGROUND = 20
XENIUM_DENSITY = {"xenium-v1": 3.0, "xenium-prime-5k": 8.0}     # transcripts per µm² of cell
XENIUM_FAMILY_SD = 0.3          # gene-wise probe efficiency per panel family
XENIUM_AREA = (60.0, 0.25)      # median µm² and log-sd
# imaging: per marker, the population it marks (a type, or a programme of the lineages)
IMAGING_MARKERS = {
    "HNF4A": "type:PT", "NPHS1": "type:Podocyte", "PECAM1": "type:Endothelial", "CD68": "type:Macrophage",
    "CD3E": "type:T cell", "COL1A1": "type:Fibroblast", "ACTA2": "myofibroblast",
    "LRP2": "pt:healthy", "CUBN": "pt:healthy", "HAVCR1": "pt:injury", "VCAM1": "pt:injury",
    "PROM1": "pt:repair", "CCL2": "pt:failed", "TNC": "pt:failed",
    "SELE": "ec:active", "ICAM1": "ec:active", "PLVAP": "ec:rest", "SOX9": "pt:repair",
}
IMAGING_IDENTITY = [m for m, w in IMAGING_MARKERS.items() if w.startswith("type:") or w == "myofibroblast"]
IMAGING_ONLY_AT = {"SOX9": 0}           # marker -> index of the one site that stains it
IMAGING_ALIAS = {"HAVCR1": ("KIM1", 1)}  # marker -> (the channel name used, at the site with this index)
IMAGING_BACKGROUND, IMAGING_SIGNAL = 100.0, 1500.0
IMAGING_OFF = 0.04              # a marker's signal outside its population, relative to inside
IMAGING_CELL_SD = 0.25          # cell-level log-normal noise
IMAGING_SITE_SD, IMAGING_RUN_SD = 0.25, 0.1
IMAGING_VOLUME = (600.0, 0.2)   # median µm³ and log-sd
IMAGING_SWELL = 0.8             # PT volume × (1 + this × injury level)
IMAGING_RUNS = 2                # staining runs per site
NONCOMPARABLE = "CD44"          # with `noncomparable`: specific (macrophages) at the first site only


def _positions(rng, n, dr, p):
    """Cells of one donor: types from proportions p, PT position s and branch, EC activation a,
    myofibroblasts; from the donor's planted means (`dr`, a row of s5_donors.csv)."""
    m_s, m_a, f_fail = float(dr["mean_s"]), float(dr["mean_a"]), float(dr["failed"])
    types = np.array(TYPES, dtype=object)[rng.choice(len(TYPES), size=n, p=p / p.sum())]
    s = rng.beta(m_s * CONCENTRATION, (1 - m_s) * CONCENTRATION, n)
    branch = np.where(s > BRANCH, (rng.random(n) < f_fail).astype(int), -1)
    a = rng.beta(m_a * CONCENTRATION, (1 - m_a) * CONCENTRATION, n)
    myo = (types == "Fibroblast") & (rng.random(n) < MYOFIBROBLAST)
    return types, s, branch, a, myo


def _truth_table(names, types, s, branch, a, myo) -> pd.DataFrame:
    is_pt, is_ec = types == "PT", types == "Endothelial"
    state = np.where(is_pt, pt_state(s, np.maximum(branch, 0)), np.where(is_ec, ec_state(a), types))
    state = np.where(myo, "Myofibroblast", state)
    return pd.DataFrame({"cell": names, "row": np.arange(len(names)), "type": types, "state": state,
                         "s": np.where(is_pt, s, np.nan), "branch": np.where(is_pt, branch, -9),
                         "a": np.where(is_ec, a, np.nan), "artefact": 0, "myofibroblast": myo.astype(int)})


def _base_row(dsv, tds, donor):
    first = tds[tds["donor"] == donor].sort_values("dataset").iloc[0]
    return first, dsv[dsv["id"] == first["dataset"]].iloc[0].to_dict()


def xenium_genes(sets) -> dict[str, list[str]]:
    """The two S5 panels: 5K has every S5 gene but the artefact's; v1 the first genes of each set."""
    v1, k5 = [], []
    for k, v in sets.items():
        if k == "artefact":
            continue
        k5.extend(v)
        v1.extend(v[: XENIUM_V1_BACKGROUND if k == "background" else XENIUM_V1_PER_BLOCK])
    return {"XEN-S5-V1": v1, "XEN-S5-5K": k5}


def _xenium(folder, seed, n_cells, dr, donors, tds, dsv, profile, sets, quick, batch) -> dict:
    from . import xenium as X
    man, truth = folder / "manifest", folder / "truth"
    rng = np.random.default_rng([seed, 51])
    gl = [g for v in sets.values() for g in v]
    col = {g: j for j, g in enumerate(gl)}
    idx = {k: np.array([col[g] for g in v]) for k, v in sets.items()}
    panel_genes = xenium_genes(sets)
    fam_fx = {f: rng.lognormal(0, XENIUM_FAMILY_SD, len(gl)) for f in ("xenium-v1", "xenium-prime-5k")}
    sites = sorted(tds["site"].dropna().unique())
    site_fx = {s_: rng.lognormal(0, SITE_SD, len(gl)) for s_ in sites}
    (man / "data" / "panels").mkdir(parents=True, exist_ok=True)
    for pid, genes_ in panel_genes.items():
        (man / "data" / "panels" / f"{pid}.json").write_text(json.dumps(X._gene_panel_json(genes_)), encoding="utf-8")
    pfile = man / "panels.csv"
    new_file = not pfile.exists()
    with open(pfile, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        if new_file:
            w.writerow(["id", "name", "family", "version", "vendor", "genes_file"])
        for pid, p in XENIUM_PANELS.items():
            w.writerow([pid, p["name"], p["family"], "1", "synthetic", f"data/panels/{pid}.json"])
    rows, files, out, stash = [], [], [], {}
    for k, donor in enumerate(sorted(donors.index)):
        first, base_row = _base_row(dsv, tds, donor)
        pid = "XEN-S5-V1" if k % 2 == 0 else "XEN-S5-5K"
        fam = XENIUM_PANELS[pid]["family"]
        did = f"{first['region']}-xenium-s5"
        p = np.array([float(donors.at[donor, t]) for t in TYPES])
        types, s, branch, a, myo = _positions(rng, n_cells, dr.loc[donor], p)
        n = n_cells
        mu = np.array([profile["Myofibroblast" if myo[i] else types[i]] for i in range(n)])
        is_pt, is_ec = types == "PT", types == "Endothelial"
        for key, fold in pt_programmes(s[is_pt], np.maximum(branch[is_pt], 0)).items():
            mu[np.ix_(is_pt, idx[key])] *= fold[:, None]
        mu[np.ix_(is_ec, idx["ec:active"])] *= (1 + (PROGRAMME_FOLD - 1) * a[is_ec])[:, None]
        mu[np.ix_(is_ec, idx["ec:rest"])] *= (1 + (PROGRAMME_FOLD - 1) * (1 - a[is_ec]))[:, None]
        if donors.at[donor, "cohort"] == INTERACTION["cohort"]:
            mu[is_pt, col[INTERACTION["gene"]]] *= 1 + (INTERACTION["fold"] - 1) * s[is_pt]
        cols = np.array([col[g] for g in panel_genes[pid]])
        fx = fam_fx[fam] * (site_fx[first["site"]] * rng.lognormal(0, DATASET_SD, len(gl)) if batch else 1.0)
        mu = mu[:, cols] * fx[cols]
        mu /= mu.sum(1, keepdims=True)
        area = rng.lognormal(np.log(XENIUM_AREA[0]), XENIUM_AREA[1], n)
        counts = _nb(rng, mu * (area * XENIUM_DENSITY[fam])[:, None]).astype(np.int64)
        names = [f"s5x{k:03d}{i:05d}-1" for i in range(n)]
        cells = pd.DataFrame({"cell_id": names, "x": rng.uniform(0, 1000, n), "y": rng.uniform(0, 1000, n),
                              "area": area, "nucleus_area": area * rng.uniform(0.3, 0.5, n)})
        labels = types.astype(object)
        X.write_bundle(man / "data" / "xenium" / did, cells, counts, panel_genes[pid],
                       "xoa1" if fam == "xenium-v1" else "xoa2", labels, rng,
                       experiment={"panel_name": XENIUM_PANELS[pid]["name"]})
        rows.append({**base_row, "id": did, "modality": "xenium", "qc": "passed", "voxel_z_um": "",
                     "voxel_y_um": X.PIXEL_SIZE, "voxel_x_um": X.PIXEL_SIZE, "batch.run": "xenium-s5",
                     "panel": pid, "source_release": X.RELEASE})
        files.append((did, f"data/xenium/{did}", "omics", "xenium"))
        _truth_table(names, types, s, branch, a, myo).to_csv(
            truth / "s5" / f"{did}.cells.csv", index=False, lineterminator="\n", float_format="%.6g")
        stash[did] = {"names": names, "x": cells["x"].to_numpy(), "y": cells["y"].to_numpy(), "area": area,
                      "types": types, "s": s, "branch": branch, "a": a, "myo": myo, "row": base_row,
                      "first": first, "donor": donor, "k": k}
        out.append({"dataset": did, "technology": "xenium", "donor": donor, "cohort": donors.at[donor, "cohort"],
                    "site": first["site"], "nuclei": n, "panel": pid, "family": fam, "artefact": 0,
                    "myofibroblast": int(myo.sum())})
    return {"rows": rows, "files": files, "out": out, "datasets": [o["dataset"] for o in out],
            "panels": {pid: {**XENIUM_PANELS[pid], "genes": len(g)} for pid, g in panel_genes.items()},
            "shared_genes": len(panel_genes["XEN-S5-V1"]), "density": XENIUM_DENSITY,
            "family_sd": XENIUM_FAMILY_SD, "_cells": stash}


# Post-Xenium IF (E1.12's format, defined here; E4.9): an IF stain of the same section after the
# Xenium run, measured in the Xenium cells. Its table is an IBIF napari measurement table with
# one more column, `xenium cell`: the Xenium cell id each object was measured in.
POST_IF_EVERY = 3               # every third Xenium section is stained
POST_IF_MARKERS = IMAGING_IDENTITY + ["LRP2", "HAVCR1", "PROM1", "CCL2", "PLVAP", "SELE"]
POST_IF_REGISTERED = 0.92       # share of the Xenium cells the registration keeps
POST_IF_JITTER_UM = 1.0         # registration error of the centroids
POST_IF_MISLINKED = 0.05        # share of objects given a neighbouring Xenium cell's id
POST_IF_SECTION_SD = 0.2        # per-section, per-marker gain


def _post_if(folder, seed, xcells, donors, batch) -> dict:
    from ...ontology import Ontologies
    man, truth = folder / "manifest", folder / "truth"
    rng = np.random.default_rng([seed, 54])
    onto = Ontologies()
    reagents, rrids = [], []
    for j, m in enumerate(POST_IF_MARKERS):
        rr = f"RRID:AB_1096{j:04d}"
        reagents.append((f"aS5IF-{m}", "antibody", f"anti-{m} (S5 post-Xenium IF)", f"S5IF{j}", rr, ""))
        rrids.append((rr, f"anti-{m} (S5 post-Xenium IF)"))
    with open(man / "reagents.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(reagents)
    with open(folder / "rrid_cache.tsv", "a", newline="", encoding="utf-8") as f:
        f.writelines(f"{r}\t{n}\n" for r, n in rrids)
    rows, files, out, channels = [], [], [], []
    for xd, c in xcells.items():
        if c["k"] % POST_IF_EVERY:
            continue
        did = f"{c['first']['region']}-post-xenium-if-s5"
        keep = np.flatnonzero(rng.random(len(c["names"])) < POST_IF_REGISTERED)
        n = len(keep)
        cols = {"label": np.arange(1, n + 1), "area (µm²)": c["area"][keep],
                "centroid Y (µm)": c["y"][keep] + rng.normal(0, POST_IF_JITTER_UM, n),
                "centroid X (µm)": c["x"][keep] + rng.normal(0, POST_IF_JITTER_UM, n)}
        channels.append((did, 0, "DAPI", "DAPI", ""))
        cols["DAPI mean"] = rng.lognormal(np.log(1200), 0.15, n)
        args = (c["types"][keep], c["s"][keep], c["branch"][keep], c["a"][keep], c["myo"][keep])
        for ch, m in enumerate(POST_IF_MARKERS, start=1):
            channels.append((did, ch, m, f"aS5IF-{m}", onto.gene_symbol(m)))
            g = rng.lognormal(0, POST_IF_SECTION_SD) if batch else 1.0
            cols[f"{m} mean"] = (IMAGING_BACKGROUND + IMAGING_SIGNAL * imaging_level(m, *args) * g) * \
                np.exp(rng.normal(0, IMAGING_CELL_SD, n))
        cols["xenium cell"] = np.array(c["names"], dtype=object)[keep]
        true_cell = cols["xenium cell"].copy()
        wrong = np.flatnonzero(rng.random(n) < POST_IF_MISLINKED)
        if len(wrong) and n > 1:         # mis-registered: the id of the nearest other kept cell
            from scipy.spatial import cKDTree
            xy = np.column_stack([c["x"][keep], c["y"][keep]])
            _, nn = cKDTree(xy).query(xy[wrong], 2)
            cols["xenium cell"][wrong] = true_cell[nn[:, 1]]
        tname = f"data/{did}.objects.csv"
        pd.DataFrame(cols).to_csv(man / tname, index=False, lineterminator="\n", float_format="%.6g")
        files.append((did, tname, "table", "ibif-table"))
        rows.append({**c["row"], "id": did, "modality": "multiplex-if", "qc": "passed", "voxel_z_um": "",
                     "voxel_y_um": 0.5, "voxel_x_um": 0.5, "batch.run": f"post-xenium-if-{xd}"})
        _truth_table([str(i + 1) for i in range(n)], *args).assign(
            xenium_dataset=xd, xenium_cell=true_cell, linked_cell=cols["xenium cell"]).to_csv(
            truth / "s5" / f"{did}.cells.csv", index=False, lineterminator="\n", float_format="%.6g")
        out.append({"dataset": did, "technology": "post-xenium-if", "donor": c["donor"],
                    "cohort": donors.at[c["donor"], "cohort"], "site": c["first"]["site"], "nuclei": n,
                    "xenium": xd, "artefact": 0, "myofibroblast": int(c["myo"][keep].sum())})
    with open(man / "channels.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(channels)
    return {"rows": rows, "files": files, "out": out, "datasets": [o["dataset"] for o in out],
            "xenium": {o["dataset"]: o["xenium"] for o in out}, "markers": POST_IF_MARKERS,
            "registered": POST_IF_REGISTERED, "jitter_um": POST_IF_JITTER_UM, "mislinked": POST_IF_MISLINKED,
            "section_sd": POST_IF_SECTION_SD}


def imaging_level(marker, types, s, branch, a, myo) -> np.ndarray:
    """A marker's level per cell, 0–1 (before background, gains and noise)."""
    what = IMAGING_MARKERS[marker]
    off = np.full(len(types), IMAGING_OFF)
    if what.startswith("type:"):
        return np.where(types == what[5:], 1.0, off)
    if what == "myofibroblast":
        return np.where(myo, 1.0, off)
    if what.startswith("pt:"):
        fold = pt_programmes(s, np.maximum(branch, 0))[what]
        return np.where(types == "PT", fold / PROGRAMME_FOLD, off)
    up = a if what == "ec:active" else 1 - a
    return np.where(types == "Endothelial", (1 + (PROGRAMME_FOLD - 1) * up) / PROGRAMME_FOLD, off)


def _imaging(folder, seed, n_cells, dr, donors, tds, dsv, batch, noncomparable=False) -> dict:
    from ...ontology import Ontologies
    man, truth = folder / "manifest", folder / "truth"
    rng = np.random.default_rng([seed, 52])
    onto = Ontologies()
    markers = list(IMAGING_MARKERS)
    sites = sorted(tds["site"].dropna().unique())
    gain = {s_: dict(zip(markers, rng.lognormal(0, IMAGING_SITE_SD, len(markers)), strict=True)) for s_ in sites}
    run_gain = {(s_, r): dict(zip(markers, rng.lognormal(0, IMAGING_RUN_SD, len(markers)), strict=True))
                for s_ in sites for r in range(IMAGING_RUNS)}
    order = {s_: [markers[j] for j in rng.permutation(len(markers))] for s_ in sites}
    # reagents: one antibody per marker, with a second CD3 clone at odd sites; RRIDs into the cache
    reagents, rrids = [], []
    for j, m in enumerate(markers + ["CD3E-2"] + ([NONCOMPARABLE] if noncomparable else [])):
        rid = f"aS5-{m}"
        rr = f"RRID:AB_1095{j:04d}"
        reagents.append((rid, "antibody", f"anti-{m.split('-')[0]} (S5)", f"S5C{j}", rr, ""))
        rrids.append((rr, f"anti-{m.split('-')[0]} (S5)"))
    with open(man / "reagents.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(reagents)
    cache = folder / "rrid_cache.tsv"
    with open(cache, "a", newline="", encoding="utf-8") as f:
        f.writelines(f"{r}\t{n}\n" for r, n in rrids)
    rows, files, out, channels = [], [], [], []
    for donor in sorted(donors.index):
        first, base_row = _base_row(dsv, tds, donor)
        site = first["site"]
        si = sites.index(site)
        srun = int(rng.integers(IMAGING_RUNS))
        did = f"{first['region']}-3d-cytometry-s5"
        p = np.array([float(donors.at[donor, t]) for t in TYPES])
        types, s, branch, a, myo = _positions(rng, n_cells, dr.loc[donor], p)
        n = n_cells
        panel = [m for m in order[site] if IMAGING_ONLY_AT.get(m, si) == si]
        cols = {"label": np.arange(1, n + 1)}
        inj = np.where(types == "PT", (pt_programmes(s, np.maximum(branch, 0))["pt:injury"] - 1) / (PROGRAMME_FOLD - 1), 0)
        cols["volume (µm³)"] = rng.lognormal(np.log(IMAGING_VOLUME[0]), IMAGING_VOLUME[1], n) * (1 + IMAGING_SWELL * inj)
        cols["centroid Z (µm)"] = rng.uniform(0, 20, n)
        cols["centroid Y (µm)"] = rng.uniform(0, 500, n)
        cols["centroid X (µm)"] = rng.uniform(0, 500, n)
        channels.append((did, 0, "DAPI", "DAPI", ""))
        cols["DAPI mean"] = rng.lognormal(np.log(1200), 0.15, n)
        for c, m in enumerate(panel, start=1):
            name = IMAGING_ALIAS[m][0] if m in IMAGING_ALIAS and IMAGING_ALIAS[m][1] == si else m
            reagent = "aS5-CD3E-2" if m == "CD3E" and si % 2 else f"aS5-{m}"
            channels.append((did, c, name, reagent, onto.gene_symbol(m)))
            g = gain[site][m] * run_gain[(site, srun)][m] if batch else 1.0
            level = imaging_level(m, types, s, branch, a, myo)
            cols[f"{name} mean"] = (IMAGING_BACKGROUND + IMAGING_SIGNAL * level * g) * \
                np.exp(rng.normal(0, IMAGING_CELL_SD, n))
        if noncomparable:
            # its own stream: a macrophage marker at the first site, a non-specific stain elsewhere
            r2 = np.random.default_rng([seed, 53, si, len(rows)])
            m, c = NONCOMPARABLE, len(panel) + 1
            channels.append((did, c, m, f"aS5-{m}", onto.gene_symbol(m)))
            level = (types == "Macrophage").astype(float) if si == 0 else np.full(n, 0.5)
            cols[f"{m} mean"] = (IMAGING_BACKGROUND + IMAGING_SIGNAL * np.maximum(level, IMAGING_OFF)) * \
                np.exp(r2.normal(0, IMAGING_CELL_SD, n))
        cols["phenotype"] = types
        tname = f"data/{did}.objects.csv"
        pd.DataFrame(cols).to_csv(man / tname, index=False, lineterminator="\n", float_format="%.6g")
        files.append((did, tname, "table", "ibif-table"))
        rows.append({**base_row, "id": did, "modality": "3d-cytometry", "qc": "passed", "voxel_z_um": 1.0,
                     "voxel_y_um": 0.5, "voxel_x_um": 0.5, "batch.run": f"stain-{site}-{srun + 1}"})
        names = [str(i + 1) for i in range(n)]
        _truth_table(names, types, s, branch, a, myo).assign(volume=cols["volume (µm³)"]).to_csv(
            truth / "s5" / f"{did}.cells.csv", index=False, lineterminator="\n", float_format="%.6g")
        out.append({"dataset": did, "technology": "imaging", "donor": donor, "cohort": donors.at[donor, "cohort"],
                    "site": site, "nuclei": n, "staining_run": srun + 1, "artefact": 0,
                    "myofibroblast": int(myo.sum())})
    with open(man / "channels.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(channels)
    return {"rows": rows, "files": files, "out": out, "datasets": [o["dataset"] for o in out],
            "markers": IMAGING_MARKERS, "only_at": {m: sites[i] for m, i in IMAGING_ONLY_AT.items()},
            "alias": {m: [n_, sites[i]] for m, (n_, i) in IMAGING_ALIAS.items()},
            "site_gain": gain if batch else None, "site_sd": IMAGING_SITE_SD, "run_sd": IMAGING_RUN_SD,
            "background": IMAGING_BACKGROUND, "signal": IMAGING_SIGNAL, "off": IMAGING_OFF,
            "cell_sd": IMAGING_CELL_SD, "swell": IMAGING_SWELL,
            "noncomparable": {"marker": NONCOMPARABLE, "specific_at": sites[0]} if noncomparable else None}


def _programme_genes(keys, panel="XEN-S5-V1") -> list[str]:
    on = set(xenium_genes(genes())[panel])
    return [g for k in keys for g in genes()[k] if g in on]


# States and trajectories for the other technologies (E4.1). Thresholds are in each space's units:
# Xenium log1p(counts per 100 µm²); imaging arcsinh intensities scaled per site (0 the median, 1 the
# 99th percentile). Xenium's counts are sparse, so its trajectories are fitted on the programmes'
# genes on both panels, and imaging's on the programme markers (with PT volume).
XENIUM_STATES = {
    "PT": {"labels": ["PT"]},
    "PT healthy": {"rule": "LRP2 > 1", "within": "PT"},
    "PT repaired": {"rule": "PROM1 > 1.2", "within": "PT"},
    "PT failed": {"rule": "CCL2 > 1.5", "within": "PT"},
    "EC": {"labels": ["Endothelial"]},
    "EC resting": {"rule": "PLVAP > 1.5", "within": "EC"},
    "EC activated": {"rule": "SELE > 2", "within": "EC"},
}
XENIUM_TRAJECTORIES = [
    {"name": "pt", "scope": "PT", "start": "PT healthy", "ends": ["PT repaired", "PT failed"], "pcs": 5,
     "clusters": 6, "features": _programme_genes(("pt:healthy", "pt:injury", "pt:repair", "pt:failed"))},
    {"name": "ec", "scope": "EC", "start": "EC resting", "ends": ["EC activated"], "method": "dpt", "pcs": 5,
     "neighbours": 100, "dcs": 2, "features": _programme_genes(("ec:active", "ec:rest"))},
]
IMAGING_STATES = {
    "PT": {"labels": ["PT"]},
    "PT healthy": {"rule": "LRP2 > 0.6", "within": "PT"},
    "PT repaired": {"rule": "PROM1 > 0.6", "within": "PT"},
    "PT failed": {"rule": "CCL2 > 0.6", "within": "PT"},
    "EC": {"labels": ["Endothelial"]},
    "EC resting": {"rule": "PLVAP > 0.9", "within": "EC"},
    "EC activated": {"rule": "SELE > 0.9", "within": "EC"},
}
IMAGING_TRAJECTORIES = [
    {"name": "pt", "scope": "PT", "start": "PT healthy", "ends": ["PT repaired", "PT failed"], "pcs": 7,
     "features": ["LRP2", "CUBN", "HAVCR1", "VCAM1", "PROM1", "CCL2", "TNC", "volume_um3"]},
    {"name": "ec", "scope": "EC", "start": "EC resting", "ends": ["EC activated"], "method": "dpt", "pcs": 2,
     "dcs": 2, "features": ["SELE", "ICAM1", "PLVAP"]},
]


# ---- Visium (E4.7) -------------------------------------------------------------------------------

VISIUM_DOMAINS = {          # domain -> type composition
    "cortex": {"PT": 0.65, "Endothelial": 0.15, "Fibroblast": 0.08, "Macrophage": 0.05, "T cell": 0.03,
               "Podocyte": 0.04},
    "glomerulus": {"Podocyte": 0.45, "Endothelial": 0.40, "PT": 0.05, "Macrophage": 0.05, "Fibroblast": 0.05},
    "injury": {"PT": 0.50, "Macrophage": 0.20, "T cell": 0.12, "Endothelial": 0.10, "Fibroblast": 0.08},
    "fibrosis": {"Fibroblast": 0.50, "Macrophage": 0.15, "T cell": 0.10, "PT": 0.15, "Endothelial": 0.10},
}
VISIUM_FIELD_UM, VISIUM_QUICK_FIELD_UM = 2000.0, 1300.0
VISIUM_DENSITY = 1 / 330.0          # cells per µm² (about 7 per 55 µm spot)
VISIUM_GLOMERULUS_UM = 90.0         # radius of a glomerulus
VISIUM_GLOMERULI = 1 / 400.0 ** 2   # per µm²
VISIUM_CELL_LIBRARY = 2000.0        # a cell's counts before capture
VISIUM_CAPTURE = 0.4
VISIUM_LIBRARY_SD = 0.25
VISIUM_NOISY, VISIUM_NOISY_FACTOR = 0.15, 0.1
VISIUM_GRADIENT_RADII = 1.0         # PT s and EC activation fall over this many injured-region radii (so
                                    # injured PT cells lie in the injured region, which is what defines it)


def visium_domain(x, y, field, centre, radius, band, glomeruli) -> np.ndarray:
    """The planted domain at positions (x, y): glomerulus, then injury, then fibrosis, else cortex."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = np.full(len(x), "cortex", dtype=object)
    out[x < band] = "fibrosis"
    out[np.hypot(x - centre[0], y - centre[1]) < radius] = "injury"
    for gx, gy in glomeruli:
        out[np.hypot(x - gx, y - gy) < VISIUM_GLOMERULUS_UM] = "glomerulus"
    return out


def _visium(folder, seed, quick, dr, donors, tds, dsv, profile, sets, batch) -> dict:
    from scipy.spatial import cKDTree

    from . import visium as V
    man, truth = folder / "manifest", folder / "truth"
    rng = np.random.default_rng([seed, 53])
    field = VISIUM_QUICK_FIELD_UM if quick else VISIUM_FIELD_UM
    gl = [g for k, v in sets.items() if k != "artefact" for g in v]
    allg = [g for v in sets.values() for g in v]
    col = {g: j for j, g in enumerate(allg)}
    idx = {k: np.array([col[g] for g in v]) for k, v in sets.items()}
    keep = np.array([col[g] for g in gl])
    spots_xy = V.lattice(-V.MARGIN_UM, field + V.MARGIN_UM, -V.MARGIN_UM, field + V.MARGIN_UM)
    full = (field + 2 * V.OFFSET_UM) / V.MPP
    scalef = {"hires": V.HIRES_PX / full, "lowres": V.LOWRES_PX / full}
    in_tissue = ((spots_xy[:, 0] >= 0) & (spots_xy[:, 0] <= field) & (spots_xy[:, 1] >= 0)
                 & (spots_xy[:, 1] <= field)).astype(int)
    names = list(VISIUM_DOMAINS)
    rows, files, out = [], [], []
    for k, donor in enumerate(sorted(donors.index)):
        first, base_row = _base_row(dsv, tds, donor)
        did = f"{first['region']}-visium-s5"
        d = dr.loc[donor]
        centre = rng.uniform(0.3 * field, 0.8 * field, 2)
        radius = field * (0.1 + 0.3 * float(d["mean_s"]))
        band = field * (0.05 + 0.25 * float(d["failed"]))
        n_glom = max(1, rng.poisson(VISIUM_GLOMERULI * field ** 2))
        glomeruli = rng.uniform(0, field, (n_glom, 2))
        n = rng.poisson(VISIUM_DENSITY * field ** 2)
        cx, cy = rng.uniform(0, field, n), rng.uniform(0, field, n)
        dom = visium_domain(cx, cy, field, centre, radius, band, glomeruli)
        types = np.empty(n, dtype=object)
        for name, comp in VISIUM_DOMAINS.items():
            m = dom == name
            t_, p_ = list(comp), np.array(list(comp.values()))
            types[m] = np.array(t_, dtype=object)[rng.choice(len(t_), size=int(m.sum()), p=p_ / p_.sum())]
        dist = np.hypot(cx - centre[0], cy - centre[1]) / radius
        s = np.clip(0.95 - 0.85 * dist / VISIUM_GRADIENT_RADII + rng.normal(0, 0.05, n), 0.02, 0.98)
        s = np.where(dom == "fibrosis", np.clip(0.8 + rng.normal(0, 0.08, n), 0.55, 0.98), s)
        branch = np.where(s > BRANCH, np.where(dom == "fibrosis", 1, (rng.random(n) < float(d["failed"])).astype(int)),
                          -1)
        a = np.clip(0.9 - 0.8 * dist / VISIUM_GRADIENT_RADII + rng.normal(0, 0.05, n), 0.02, 0.98)
        myo = (types == "Fibroblast") & (rng.random(n) < MYOFIBROBLAST) & (dom == "fibrosis")
        mu = np.array([profile["Myofibroblast" if myo[i] else types[i]] for i in range(n)])
        is_pt, is_ec = types == "PT", types == "Endothelial"
        for key, fold in pt_programmes(s[is_pt], np.maximum(branch[is_pt], 0)).items():
            mu[np.ix_(is_pt, idx[key])] *= fold[:, None]
        mu[np.ix_(is_ec, idx["ec:active"])] *= (1 + (PROGRAMME_FOLD - 1) * a[is_ec])[:, None]
        mu[np.ix_(is_ec, idx["ec:rest"])] *= (1 + (PROGRAMME_FOLD - 1) * (1 - a[is_ec]))[:, None]
        mu = mu[:, keep]
        mu = mu / mu.sum(1, keepdims=True) * VISIUM_CELL_LIBRARY
        tree = cKDTree(np.c_[cx, cy])
        found = tree.query_ball_point(spots_xy[:, :2], V.SPOT_UM / 2)
        n_spots = len(spots_xy)
        spot_mu = np.zeros((n_spots, len(gl)))
        comp = np.zeros((n_spots, len(TYPES)), int)
        states = np.zeros((n_spots, 4), int)
        mean_s = np.full(n_spots, np.nan)
        ti = {t: i for i, t in enumerate(TYPES)}
        pt_st = pt_state(s, np.maximum(branch, 0))
        st_names = ["PT healthy", "PT injured", "PT repaired", "PT failed"]
        for j, ix in enumerate(found):
            ix = np.asarray(ix, int)
            if len(ix):
                spot_mu[j] = mu[ix].sum(0)
                np.add.at(comp[j], [ti[t] for t in types[ix]], 1)
                pts = ix[is_pt[ix]]
                if len(pts):
                    mean_s[j] = s[pts].mean()
                    for q_, nm in enumerate(st_names):
                        states[j, q_] = int((pt_st[pts] == nm).sum())
        lib = rng.lognormal(0, VISIUM_LIBRARY_SD, n_spots)
        noisy = rng.random(n_spots) < VISIUM_NOISY
        lib = np.where(noisy, lib * VISIUM_NOISY_FACTOR, lib)
        fx = rng.lognormal(0, DATASET_SD, len(gl)) if batch else np.ones(len(gl))
        counts = _nb(rng, spot_mu * VISIUM_CAPTURE * lib[:, None] * fx).astype(np.int64)
        sdom = visium_domain(spots_xy[:, 0], spots_xy[:, 1], field, centre, radius, band, glomeruli)
        barcodes = np.array([f"{V._barcode(100 + k, j)}-1" for j in range(n_spots)])
        cells = pd.DataFrame({"x": cx, "y": cy, "type": types})
        V.write_outs(man / "data" / "visium" / did, spots_xy, in_tissue, counts, barcodes, gl, cells, field, scalef,
                     "sr2", [names.index(x) + 1 for x in sdom])
        t = pd.DataFrame({"barcode": barcodes, "in_tissue": in_tissue, "x_um": spots_xy[:, 0], "y_um": spots_xy[:, 1],
                          "domain": sdom, "cells": comp.sum(1), "noisy": noisy.astype(int), "library_factor": lib,
                          "mean_s": mean_s,
                          "injury_distance": np.hypot(spots_xy[:, 0] - centre[0], spots_xy[:, 1] - centre[1]) / radius})
        for j, ty in enumerate(TYPES):
            t[f"n:{ty}"] = comp[:, j]
        for q_, nm in enumerate(st_names):
            t[f"n:{nm}"] = states[:, q_]
        (truth / "s5").mkdir(parents=True, exist_ok=True)
        t.to_csv(truth / "s5" / f"{did}.spots.csv", index=False, lineterminator="\n", float_format="%.6g")
        rows.append({**base_row, "id": did, "modality": "visium", "qc": "passed", "voxel_z_um": "",
                     "voxel_y_um": "", "voxel_x_um": "", "batch.run": "visium-s5"})
        files.append((did, f"data/visium/{did}", "omics", "visium"))
        out.append({"dataset": did, "technology": "visium", "donor": donor, "cohort": donors.at[donor, "cohort"],
                    "site": first["site"], "nuclei": int(in_tissue.sum()), "cells": int(n),
                    "injury_radius_um": float(radius), "fibrosis_band_um": float(band), "glomeruli": int(n_glom),
                    "artefact": 0, "myofibroblast": int(myo.sum())})
    return {"rows": rows, "files": files, "out": out, "datasets": [o["dataset"] for o in out],
            "domains": VISIUM_DOMAINS, "field_um": field, "density": VISIUM_DENSITY, "capture": VISIUM_CAPTURE,
            "noisy": VISIUM_NOISY, "noisy_factor": VISIUM_NOISY_FACTOR, "library_sd": VISIUM_LIBRARY_SD,
            "genes": len(gl)}
