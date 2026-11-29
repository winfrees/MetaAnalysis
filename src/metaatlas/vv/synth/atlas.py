"""The synthetic atlas, tier S1: a complete manifest whose true content is known (VV_PLAN §2).

Everything comes from one seed, so the atlas is identical on every computer and never needs
to be stored. `generate(folder, seed)` writes

    folder/manifest/*.csv      the manifest a curator would write (+ the data files it names)
    folder/rrid_cache.tsv      the antibody RRIDs, as a curator would have resolved them
    folder/truth/atlas.json    every parameter: cohorts, sites, confounding, cell types, seed
    folder/truth/donors.csv    each donor's true cell type proportions (Dirichlet draws)

Cell type proportions are part of the design so that later tiers (object tables in M4,
images in M3, other modalities in M6) build on the same donors.
"""
from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from ...ontology import Ontologies

# Cell types with their CL terms; checked against the bundled CL snapshot by VV-H-01.
CELL_TYPES = {
    "PT": "CL:0002306",          # epithelial cell of proximal tubule
    "Podocyte": "CL:0000653",
    "Endothelial": "CL:0000115",
    "Macrophage": "CL:0000235",
    "T cell": "CL:0000084",
    "Fibroblast": "CL:0000057",
}
REGIONS = {"cortex": "UBERON:0001225", "medulla": "UBERON:0000362", "glomerulus": "UBERON:0000074"}
MODALITIES = ("3d-cytometry", "multiplex-if", "snrnaseq", "visium")
AGE_BANDS = ("20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80-89", "90+")

# The marker panel: (reagent id, type, name, gene symbol, clone, rrid or chebi)
# Two anti-CD3 clones target the same gene, to check that clones stay distinct (VV-CAT-08).
PANEL = (
    ("DAPI", "stain", "DAPI", None, None, "CHEBI:51231"),
    ("aLRP2", "antibody", "anti-LRP2", "LRP2", "EPR3784", "RRID:AB_10900001"),
    ("aCD68", "antibody", "anti-CD68", "CD68", "KP1", "RRID:AB_10900002"),
    ("aCD3-UCHT1", "antibody", "anti-CD3 (UCHT1)", "CD3E", "UCHT1", "RRID:AB_10900003"),
    ("aCD3-SP7", "antibody", "anti-CD3 (SP7)", "CD3E", "SP7", "RRID:AB_10900004"),
    ("aPECAM1", "antibody", "anti-CD31", "PECAM1", "JC70A", "RRID:AB_10900005"),
    ("aNPHS1", "antibody", "anti-nephrin", "NPHS1", "B-12", "RRID:AB_10900006"),
)


@dataclass
class CohortSpec:
    id: str
    name: str
    donors: int
    diagnosis: str
    proportions: dict[str, float]  # mean cell type proportions (sum 1)


def _default_cohorts():
    base = {"PT": 0.50, "Podocyte": 0.08, "Endothelial": 0.17, "Macrophage": 0.08,
            "T cell": 0.05, "Fibroblast": 0.12}
    aki = dict(base, PT=0.44, Macrophage=0.12, **{"T cell": 0.07})   # planted: macrophages ×1.5
    ckd = dict(base, PT=0.42, Fibroblast=0.18, Podocyte=0.06, **{"T cell": 0.06})
    return [CohortSpec("REF", "Reference", 20, "reference", base),
            CohortSpec("AKI", "Acute kidney injury", 16, "AKI", aki),
            CohortSpec("CKD", "Chronic kidney disease", 14, "CKD", ckd)]


@dataclass
class AtlasSpec:
    seed: int = 20261128
    atlas_id: str = "synthetic-kidney"
    cohorts: list[CohortSpec] = field(default_factory=_default_cohorts)
    sites: tuple[str, ...] = ("SITE-A", "SITE-B", "SITE-C")
    confounding: float = 0.3      # 0: sites independent of cohort; 1: each cohort at one site
    concentration: float = 60.0   # Dirichlet concentration of donor proportions
    max_specimens: int = 2
    file_bytes: int = 2048
    cells_per_dataset: tuple[int, int] = (120, 360)   # objects per imaging dataset (M4)
    cell_sigma: float = 0.25                          # log-normal spread of a cell's marker intensity
    donor_sigma: float = 0.10                         # log-normal donor effect on each marker

    def to_json(self):
        d = asdict(self)
        d["cohorts"] = [asdict(c) for c in self.cohorts]
        return d


def quick_spec(seed=20261128):
    spec = AtlasSpec(seed=seed)
    for c, n in zip(spec.cohorts, (8, 6, 6), strict=True):
        c.donors = n
    return spec


def _write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow(["" if v is None else (f"{v:.6g}" if isinstance(v, float) else v) for v in r])


def generate(folder, spec: AtlasSpec | None = None) -> dict:
    """Write the synthetic atlas to `folder`. Returns the truth (as also written to truth/)."""
    spec = spec or AtlasSpec()
    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    (man / "data").mkdir(parents=True, exist_ok=True)
    truth.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(spec.seed)
    # object tables draw from their own stream, so adding them leaves the catalogue unchanged
    orng = np.random.default_rng([spec.seed, 1])
    onto = Ontologies()
    types = list(CELL_TYPES)
    feature_truth, dataset_truth, n_objects = [], [], 0

    donors, specimens, regions, datasets, files, channels, true_props = [], [], [], [], [], [], []
    n_sites = len(spec.sites)
    for ci, c in enumerate(spec.cohorts):
        mean = np.array([c.proportions[t] for t in types])
        mean = mean / mean.sum()
        for _ in range(c.donors):
            did = f"D{len(donors) + 1:04d}"
            # Site: with probability `confounding` the cohort's "home" site, otherwise uniform
            home = ci % n_sites
            site = spec.sites[home] if rng.random() < spec.confounding else spec.sites[rng.integers(n_sites)]
            sex = ("female", "male")[int(rng.integers(2))]
            age = int(np.clip(rng.normal(58 if c.id != "REF" else 46, 12), 20, 95))
            band = "90+" if age >= 90 else AGE_BANDS[(age - 20) // 10]
            egfr = float(np.clip(rng.normal({"REF": 95, "AKI": 50, "CKD": 35}.get(c.id, 70), 15), 5, 140))
            p = rng.dirichlet(spec.concentration * mean)
            donor_effect = {m: float(np.exp(orng.normal(0, spec.donor_sigma))) for m in BASE}
            donors.append((did, site, sex, band, c.diagnosis, c.id, round(egfr, 1)))
            true_props.append((did, c.id, *[float(x) for x in p]))
            for s in range(int(rng.integers(1, spec.max_specimens + 1))):
                spid = f"{did}-S{s + 1}"
                specimens.append((spid, did, "biopsy", ("ffpe", "fresh-frozen")[int(rng.integers(2))]))
                for rname in rng.choice(list(REGIONS), size=int(rng.integers(1, 3)), replace=False):
                    rid = f"{spid}-{rname}"
                    regions.append((rid, spid, REGIONS[rname], "annotation"))
                    for mod in rng.choice(MODALITIES, size=int(rng.integers(1, 3)), replace=False):
                        dsid = f"{rid}-{mod}"
                        imaging = mod in ("3d-cytometry", "multiplex-if")
                        qc = "failed" if rng.random() < 0.05 else "passed"
                        vz = 1.0 if mod == "3d-cytometry" else None
                        vxy = 0.5 if imaging else None
                        datasets.append((dsid, spid, rid, mod, qc, vz, vxy, vxy, site, f"run-{int(rng.integers(1, 5))}"))
                        fname = f"data/{dsid}.bin"
                        (man / fname).write_bytes(rng.bytes(spec.file_bytes))
                        files.append((dsid, fname, "raw", ""))
                        dataset_truth.append((dsid, did, spid, rid, REGIONS[rname], c.id, mod, qc, site))
                        if imaging:
                            names = []
                            for idx, reagent in enumerate(_panel_for(rng)):
                                gene = reagent[3]
                                hgnc = onto.gene_symbol(gene) if gene else None
                                channels.append((dsid, idx, gene or reagent[0], reagent[0], hgnc))
                                names.append(gene or reagent[0])
                            table = _objects(orng, spec, p, names, donor_effect, site, c.id, vz is not None)
                            tname = f"data/{dsid}.objects.csv"
                            table.to_csv(man / tname, index=False, lineterminator="\n", float_format="%.6g")
                            files.append((dsid, tname, "table", "ibif-table"))
                            n_objects += len(table)
            for t_ in types:
                for m in BASE:
                    feature_truth.append((did, c.id, site, t_, m, expected_mean(t_, m, donor_effect[m], site, c.id, spec)))

    cohort_rows = [(c.id, c.name, "", "") for c in spec.cohorts]
    cohort_rows.append(("LOW-EGFR", "eGFR below 45", "", "cov.egfr < 45"))
    _write_csv(man / "atlas.csv", ["id", "name", "description"],
               [(spec.atlas_id, "Synthetic kidney atlas", f"metaatlas-vv seed {spec.seed}")])
    _write_csv(man / "cohorts.csv", ["id", "name", "donors", "query"], cohort_rows)
    _write_csv(man / "donors.csv", ["id", "site", "sex", "age_band", "diagnosis", "cohorts", "cov.egfr"], donors)
    _write_csv(man / "specimens.csv", ["id", "donor", "type", "preservation"], specimens)
    _write_csv(man / "regions.csv", ["id", "specimen", "uberon", "defined_by"], regions)
    _write_csv(man / "datasets.csv", ["id", "specimen", "region", "modality", "qc", "voxel_z_um",
                                      "voxel_y_um", "voxel_x_um", "batch.site", "batch.run"], datasets)
    _write_csv(man / "files.csv", ["dataset", "path", "role", "format"], files)
    _write_csv(man / "reagents.csv", ["id", "type", "name", "clone", "rrid", "chebi"],
               [(r[0], r[1], r[2], r[4], r[5] if r[5] and r[5].startswith("RRID") else None,
                 r[5] if r[5] and r[5].startswith("CHEBI") else None) for r in PANEL])
    _write_csv(man / "channels.csv", ["dataset", "index", "name", "reagent", "target_hgnc"], channels)
    with open(folder / "rrid_cache.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("rrid\tname\n" + "".join(f"{r[5]}\t{r[2]}\n" for r in PANEL if r[5].startswith("RRID")))
    _write_csv(truth / "donors.csv", ["donor", "cohort", *types], true_props)
    _write_csv(truth / "features.csv", ["donor", "cohort", "site", "cell_type", "marker", "expected_mean"], feature_truth)
    _write_csv(truth / "datasets.csv", ["dataset", "donor", "specimen", "region", "uberon", "cohort", "modality", "qc", "site"],
               dataset_truth)
    info = {"spec": spec.to_json(), "cell_types": CELL_TYPES, "regions": REGIONS,
            "counts": {"donors": len(donors), "specimens": len(specimens), "regions": len(regions),
                       "datasets": len(datasets), "files": len(files), "channels": len(channels),
                       "reagents": len(PANEL), "cohorts": len(cohort_rows), "objects": n_objects},
            "planted": {"composition": "AKI: macrophages x1.5 vs reference (cohort means)",
                        "feature": f"AKI macrophages: CD68 x{AKI_CD68}", "batch": f"{BATCH_SITE}: CD68 x{BATCH_CD68}"}}
    (truth / "atlas.json").write_text(json.dumps(info, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    return info


# Marker intensity of each cell type (a.u.); other types get the marker's background
BASE = {"DAPI": {"*": 1000.0}, "LRP2": {"PT": 900.0, "*": 120.0}, "NPHS1": {"Podocyte": 850.0, "*": 100.0},
        "CD68": {"Macrophage": 800.0, "*": 110.0}, "CD3E": {"T cell": 750.0, "*": 100.0},
        "PECAM1": {"Endothelial": 700.0, "*": 120.0}}
AKI_CD68 = 1.2      # planted cohort effect: AKI macrophages express 20% more CD68
BATCH_SITE, BATCH_CD68 = "SITE-B", 1.1   # planted batch effect: CD68 10% brighter at SITE-B


def _multiplier(cell_type, marker, donor_effect, site, cohort):
    m = donor_effect
    if marker == "CD68":
        if site == BATCH_SITE:
            m *= BATCH_CD68
        if cohort == "AKI" and cell_type == "Macrophage":
            m *= AKI_CD68
    return m


def expected_mean(cell_type, marker, donor_effect, site, cohort, spec):
    """The expected mean intensity of a marker in a donor's cells of one type (log-normal)."""
    base = BASE[marker].get(cell_type, BASE[marker]["*"])
    return base * _multiplier(cell_type, marker, donor_effect, site, cohort) * float(np.exp(spec.cell_sigma ** 2 / 2))


def _objects(rng, spec, p, channel_names, donor_effect, site, cohort, three_d):
    """A typed object table in IBIF napari's format: cells drawn from the donor's proportions."""
    import pandas as pd
    types = list(CELL_TYPES)
    n = int(rng.integers(spec.cells_per_dataset[0], spec.cells_per_dataset[1] + 1))
    counts = rng.multinomial(n, p)
    labels = np.repeat(np.arange(len(types)), counts)
    rng.shuffle(labels)
    cell_types = [types[i] for i in labels]
    cols = {"label": np.arange(1, n + 1)}
    size = rng.lognormal(np.log(600.0 if three_d else 90.0), 0.3, n)
    cols["volume (µm³)" if three_d else "area (µm²)"] = size
    if three_d:
        cols["centroid Z (µm)"] = rng.uniform(0, 20, n)
    cols["centroid Y (µm)"] = rng.uniform(0, 500, n)
    cols["centroid X (µm)"] = rng.uniform(0, 500, n)
    for name in channel_names:
        marker = "CD3E" if name.startswith("CD3") else name
        if marker not in BASE:
            continue
        base = np.array([BASE[marker].get(t, BASE[marker]["*"]) * _multiplier(t, marker, donor_effect[marker], site, cohort)
                         for t in cell_types])
        cols[f"{name} mean"] = base * np.exp(rng.normal(0, spec.cell_sigma, n))
    cols["phenotype"] = cell_types
    return pd.DataFrame(cols)


def _panel_for(rng):
    """DAPI plus four markers; one of the two CD3 clones."""
    cd3 = PANEL[3] if rng.random() < 0.5 else PANEL[4]
    return [PANEL[0], PANEL[1], PANEL[2], cd3, PANEL[5] if rng.random() < 0.5 else PANEL[6]]


def folder_hash(folder) -> str:
    """SHA-256 over every file (relative path + bytes) under `folder`, in sorted order."""
    folder = Path(folder)
    h = hashlib.sha256()
    for p in sorted(x for x in folder.rglob("*") if x.is_file()):
        h.update(p.relative_to(folder).as_posix().encode())
        h.update(b"\0")
        h.update(p.read_bytes())
    return h.hexdigest()
