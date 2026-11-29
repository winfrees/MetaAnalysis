"""Checks for the M4 requirements: experiments and aggregation (VV-EXP-01 to 03, VV-AGG-01 to 03).

They use the synthetic atlas, whose imaging datasets carry typed object tables drawn from each
donor's true cell type proportions. Expected values are computed independently of the
experiment code: object tables are read with the `csv` module, donors, cohorts and datasets
from the manifest and the generator's truth files, and the region hierarchy straight from the
ontology snapshot file.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import math
from collections import Counter, defaultdict
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

from ...experiments import Experiments, ExperimentSpec
from ...experiments import aggregate as agg
from ...experiments.select import confounding, cramers_v, select
from ...experiments.spec import Composition, Feature, variants
from ...objects import ObjectStore
from ..synth import atlas as synth
from . import Context, Result

GROUPS = ["REF", "AKI", "CKD"]
IMAGING = ["3d-cytometry", "multiplex-if"]
FEATURE = "objects: CD68 mean"


def _read(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def setup(ctx: Context):
    """The synthetic atlas imported, frozen as release r1, and its object tables ingested."""
    if "m4" in ctx.memo:
        return ctx.memo["m4"]
    cat = ctx.new_catalog("m4")
    rep = cat.import_manifest(ctx.manifest)
    if not rep.ok:
        raise RuntimeError("the synthetic manifest does not import")
    cat.freeze("synthetic-kidney", "r1")
    res = ObjectStore.of(cat).ingest(cat)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("object tables failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:500])
    ctx.memo["m4"] = cat
    return cat


def spec(**kw):
    d = {"name": "vv-m4", "release": "r1", "source": {"objects": "ingested"},
         "select": {"cohorts": GROUPS, "modality": IMAGING},
         "design": {"outcomes": [{"composition": {}}, {"feature": {"name": FEATURE, "by": "cell_type"}},
                                 {"feature": {"name": FEATURE, "by": None}}],
                    "contrasts": [["AKI", "REF"], ["CKD", "REF"]], "batch": ["site"]}}
    for k, v in kw.items():
        if k in ("select", "design"):
            d[k] = {**d[k], **v}
        else:
            d[k] = v
    return ExperimentSpec(**d)


# ---- independent truth ----------------------------------------------------------------


def truth_tables(ctx: Context):
    """Datasets (with donor, specimen, region, UBERON, modality, QC) and donors from the files."""
    ds = {r["dataset"]: r for r in _read(ctx.truth / "truth" / "datasets.csv")}
    donors = {r["id"]: r for r in _read(ctx.manifest / "donors.csv")}
    for d in donors.values():
        egfr = float(d["cov.egfr"]) if d["cov.egfr"] else None
        d["_cohorts"] = set(c for c in d["cohorts"].split(";") if c) | ({"LOW-EGFR"} if egfr is not None and egfr < 45 else set())
        d["_egfr"] = egfr
    return ds, donors


def uberon_up():
    """term -> parents by is_a and part_of, read straight from the bundled snapshot file."""
    data = resources.files("metaatlas.ontology").joinpath("data")
    raw = gzip.decompress(data.joinpath("uberon.tsv.gz").read_bytes()).decode()
    up = {}
    for r in csv.DictReader(io.StringIO(raw), delimiter="\t"):
        up[r["id"]] = [p for p in (r["parents"] + "|" + r["part_of"]).split("|") if p]
    return up


def within(up, term, ancestor):
    seen, stack = set(), [term]
    while stack:
        t = stack.pop()
        if t == ancestor:
            return True
        if t not in seen:
            seen.add(t)
            stack.extend(up.get(t, []))
    return False


def object_rows(ctx: Context, dataset):
    path = ctx.manifest / "data" / f"{dataset}.objects.csv"
    if not path.exists():
        return []
    return _read(path)


# ---- VV-EXP-01 ------------------------------------------------------------------------


def exp01_selection(ctx: Context) -> Result:
    res = Result()
    cat = setup(ctx)
    ds, donors = truth_tables(ctx)
    up = uberon_up()
    rng = np.random.default_rng(ctx.spec.seed + 4)
    cohorts = GROUPS + ["LOW-EGFR"]
    regions = ["UBERON:0002113", "UBERON:0001225", "UBERON:0000362", "UBERON:0000074"]
    wheres = [None, "donor.sex == 'female'", "donor.cov.egfr < 60", "not donor.site == 'SITE-A'"]
    rows = []
    for _ in range(int(ctx.limits["exp01_selections"])):
        sel_cohorts = sorted(rng.choice(cohorts, size=int(rng.integers(1, 4)), replace=False).tolist())
        modality = sorted(rng.choice(list(synth.MODALITIES), size=int(rng.integers(0, 4)), replace=False).tolist())
        region = [regions[int(rng.integers(len(regions)))]] if rng.random() < 0.6 else []
        qc = ["passed"] if rng.random() < 0.7 else ["passed", "failed"]
        where = wheres[int(rng.integers(len(wheres)))]
        s = spec(select={"cohorts": sel_cohorts, "modality": modality, "region": region, "qc": qc, "where": where},
                 design={"contrasts": []})
        got = set(select(cat, s).selected["id"])
        want = set()
        for d, r in ds.items():
            donor = donors[r["donor"]]
            member = [c for c in sel_cohorts if c in donor["_cohorts"]]
            ok = len(member) == 1 and (not modality or r["modality"] in modality) and r["qc"] in qc
            ok = ok and (not region or within(up, r["uberon"], region[0]))
            if where == "donor.sex == 'female'":
                ok = ok and donor["sex"] == "female"
            elif where == "donor.cov.egfr < 60":
                ok = ok and donor["_egfr"] is not None and donor["_egfr"] < 60
            elif where == "not donor.site == 'SITE-A'":
                ok = ok and donor["site"] != "SITE-A"
            if ok:
                want.add(d)
        rows.append({"selection": json.dumps({"cohorts": sel_cohorts, "modality": modality, "region": region,
                                              "qc": qc, "where": where}),
                     "expected": len(want), "selected": len(got), "match": got == want})
    t = pd.DataFrame(rows)
    res.tables["exp01_selections"] = t
    res.add("every selection gives exactly the independently computed datasets", t.match.all(),
            f"{int(t.match.sum())} of {len(t)}", "100%")
    # a donor in two selected cohorts is never used, and says why
    s = spec(select={"cohorts": ["AKI", "LOW-EGFR"]}, design={"contrasts": []})
    sel = select(cat, s).datasets
    both = [d for d, r in ds.items() if {"AKI", "LOW-EGFR"} <= donors[r["donor"]]["_cohorts"]]
    flagged = sel[sel["id"].isin(both)]
    ok = len(both) > 0 and (~flagged["selected"]).all() and flagged["reasons"].str.contains("several selected cohorts").all()
    res.add("datasets of a donor in two of the groups are left out, with the reason", ok,
            f"{len(both)} dataset(s) of donors in both", "all left out")
    plan = Experiments(cat).plan(spec(select={"cohorts": GROUPS, "modality": []}))
    no_tables = plan.selection.datasets[plan.selection.datasets["reasons"].str.contains("no object table")]
    expected = {d for d, r in ds.items() if r["modality"] not in IMAGING and r["qc"] == "passed"
                and len([c for c in GROUPS if c in donors[r["donor"]]["_cohorts"]]) == 1}
    res.add("datasets without an object table are left out of an ingested-objects experiment, with the reason",
            set(no_tables["id"]) == expected, f"{len(no_tables)} left out", f"{len(expected)}")
    return res


# ---- VV-EXP-02 ------------------------------------------------------------------------


def exp02_sweeps(ctx: Context) -> Result:
    from .pipelines import base_spec, build
    res = Result()
    cat, man = build(ctx, "exp02")
    # one cohort holding the M3 atlas's donor, and a release
    with open(man / "cohorts.csv", "w", newline="", encoding="utf-8") as f:
        f.write("id,name,donors\nALL,All donors,D1\n")
    rep = cat.import_manifest(man)
    if not rep.ok:
        raise RuntimeError("; ".join(map(str, rep.errors[:3])))
    cat.freeze("m3-fixtures", "r1")
    sweep = {"steps[1].distance": [1.0, 2.0, 3.0], "steps[0].settings.min_size": [15, 25]}
    s = ExperimentSpec(name="sweep", release="r1", source={"pipeline": "nuclei-cells@1"},
                       select={"cohorts": ["ALL"], "datasets": ["A", "B"]},
                       design={"outcomes": [{"feature": {"name": "cells: volume (µm³)", "by": None}}]}, sweep=sweep)
    base = base_spec()
    vs = variants(s, base)
    combos = sorted((v["steps[1].distance"], v["steps[0].settings.min_size"]) for _, v, _ in vs)
    want = sorted((d, m) for d in sweep["steps[1].distance"] for m in sweep["steps[0].settings.min_size"])
    res.add("one variant per combination of the swept values", combos == want, f"{len(vs)} variants", f"{len(want)}")
    exact = all(p.steps[1]["distance"] == v["steps[1].distance"]
                and p.steps[0]["settings"]["min_size"] == v["steps[0].settings.min_size"]
                and p.steps[2] == base.steps[2] and p.requires == base.requires for _, v, p in vs)
    distinct = len({p.hash() for _, _, p in vs}) == len(vs)
    res.add("each variant differs from the pipeline exactly at the swept values, with its own hash",
            exact and distinct and base_spec().hash() == base.hash(), f"exact: {exact}; distinct hashes: {distinct}",
            "True; True")
    bad = []
    for path in ("steps[9].distance", "name", "steps[1].nope.x"):
        try:
            variants(ExperimentSpec(**{**s.model_dump(mode="json"), "sweep": {path: [1]}}), base)
            bad.append(path)
        except ValueError:
            pass
    res.add("sweep paths that do not exist or are not computational are refused", not bad, bad or "all refused", "all refused")
    ex = Experiments(cat)
    plan = ex.plan(s)
    run = ex.run(plan)
    planned = {st.key for v in plan.variants for t in v.plan.tasks for st in t.steps if st.name == "nuclei"}
    engine_ids = {r["run_id"] for r in run["engine_runs"].values()}
    ran = [s for r in ex.engine.runs() if r["run_id"] in engine_ids for x in r["results"] for s in x["steps"]
           if s["name"] == "nuclei" and s["status"] == "ran"]
    seg_runs = len(ran)
    res.add("steps the variants share are computed once (segmentation: datasets × min_size values)",
            len(planned) == 4 and seg_runs == 4,
            f"{len(planned)} distinct segmentations, {seg_runs} run, for {len(vs)} variants", "4 and 4")
    est = plan.estimate
    res.add("the plan counts a shared step once", est["steps_to_run"] == 2 * (2 + 6 + 6),
            f"{est['steps_to_run']} steps to run", f"{2 * (2 + 6 + 6)} (2 datasets × 2 + 6 + 6)")
    vol = {}
    for vid, values, _ in vs:
        f = pd.read_csv(Path(run["folder"]) / vid / "features.csv")
        for _, r in f.iterrows():
            vol[(values["steps[0].settings.min_size"], values["steps[1].distance"], r["unit"])] = r["mean"]
    mono = all(vol[(m, 1.0, u)] < vol[(m, 2.0, u)] < vol[(m, 3.0, u)] for m in (15, 25) for u in {k[2] for k in vol})
    res.add("every variant ran, and larger expansions give larger cells", run["variants"] and
            all(v["failed"] == 0 for v in run["variants"].values()) and mono, f"monotonic: {mono}", "True")
    res.metrics["segmentations_run"] = seg_runs
    return res


# ---- VV-EXP-03 ------------------------------------------------------------------------


def _v_independent(a, b):
    """Cramér's V with plain Python loops."""
    ra, rb = sorted(set(a)), sorted(set(b))
    n = len(a)
    obs = {(x, y): 0 for x in ra for y in rb}
    for x, y in zip(a, b, strict=True):
        obs[(x, y)] += 1
    ca, cb = Counter(a), Counter(b)
    chi2 = sum((obs[(x, y)] - ca[x] * cb[y] / n) ** 2 / (ca[x] * cb[y] / n) for x in ra for y in rb)
    k = min(len(ra), len(rb)) - 1
    return math.sqrt(chi2 / (n * k)) if k > 0 else 0.0


def _design(table):
    """A design (group, site) from a contingency table {(group, site): count}."""
    rows = [{"group": g, "site": s} for (g, s), n in table.items() for _ in range(n)]
    return pd.DataFrame(rows)


def exp03_confounding(ctx: Context) -> Result:
    res = Result()
    rng = np.random.default_rng(ctx.spec.seed + 3)
    diffs = []
    for _ in range(100):
        n = int(rng.integers(6, 80))
        a = [f"g{int(x)}" for x in rng.integers(0, int(rng.integers(2, 4)), n)]
        b = [f"s{int(x)}" for x in rng.integers(0, int(rng.integers(2, 5)), n)]
        diffs.append(abs(cramers_v(a, b) - _v_independent(a, b)))
    res.add("Cramér's V equals an independent calculation (100 random designs)", max(diffs) < 1e-12,
            f"max difference {max(diffs):.1e}", "< 1e-12")
    planted = [
        ("each group at its own site", {("REF", "A"): 10, ("AKI", "B"): 10, ("CKD", "C"): 10}, True),
        ("V = 0.5 exactly", {("REF", "A"): 15, ("REF", "B"): 5, ("AKI", "A"): 5, ("AKI", "B"): 15}, True),
        ("V = 0.1 exactly", {("REF", "A"): 11, ("REF", "B"): 9, ("AKI", "A"): 9, ("AKI", "B"): 11}, False),
        ("balanced: every group at every site", {(g, s): 4 for g in GROUPS for s in "ABC"}, False),
    ]
    rows = []
    for name, table, expect in planted:
        c = confounding(_design(table), ["site"], 0.5).iloc[0]
        rows.append({"design": name, "cramers_v": c["cramers_v"], "flagged": bool(c["flagged"]), "expected": expect,
                     "ok": bool(c["flagged"]) == expect})
    t = pd.DataFrame(rows)
    res.tables["exp03_planted"] = t
    res.add("confounding is flagged at V ≥ 0.5 and not at V ≤ 0.1", t.ok.all(), f"{int(t.ok.sum())} of {len(t)}", "100%")
    # end to end: an atlas with every cohort at its own site warns in the plan
    from ..synth.atlas import generate, quick_spec
    folder = ctx.scratch("m4-confounded")
    q = quick_spec(ctx.spec.seed)
    q.confounding = 1.0
    generate(folder, q)
    cat = ctx.new_catalog("m4-confounded")
    if not cat.import_manifest(folder / "manifest").ok:
        raise RuntimeError("the confounded atlas does not import")
    cat.freeze("synthetic-kidney", "r1")
    plan = Experiments(cat).plan(spec())
    v = float(plan.selection.confounding.iloc[0]["cramers_v"])
    warned = any("confounded" in w for w in plan.warnings)
    res.add("an atlas with every cohort at its own site gets a confounding warning in the plan", warned and v >= 0.99,
            f"V = {v:.2f}; warned: {warned}", "V = 1; warned")
    main = Experiments(setup(ctx)).plan(spec())
    res.metrics["main_atlas_cramers_v"] = float(main.selection.confounding.iloc[0]["cramers_v"])
    return res


# ---- the experiment on the synthetic atlas (AGG-01 to 03) -------------------------------


def _run_main(ctx: Context):
    if "m4-run" not in ctx.memo:
        cat = setup(ctx)
        ex = Experiments(cat)
        run = ex.run(ex.plan(spec()))
        ctx.memo["m4-run"] = (cat, Path(run["folder"]))
    return ctx.memo["m4-run"]


def _independent(ctx: Context, unit="donor"):
    """Per unit and type: counts and CD68 statistics, from the CSV files with plain Python."""
    ds, donors = truth_tables(ctx)
    counts = defaultdict(Counter)
    values = defaultdict(list)
    unit_datasets = defaultdict(set)
    for d, r in ds.items():
        donor = donors[r["donor"]]
        member = [c for c in GROUPS if c in donor["_cohorts"]]
        if r["modality"] not in IMAGING or r["qc"] != "passed" or len(member) != 1:
            continue
        u = {"donor": r["donor"], "specimen": r["specimen"], "region": r["region"], "dataset": d}[unit]
        for row in object_rows(ctx, d):
            counts[u][row["phenotype"]] += 1
            if row.get("CD68 mean"):
                values[(u, row["phenotype"])].append(float(row["CD68 mean"]))
                values[(u, None)].append(float(row["CD68 mean"]))
                unit_datasets[(u, row["phenotype"])].add(d)
    return counts, values, unit_datasets


def _close(a, b, rel=1e-12):
    return a == b or (math.isfinite(a) and math.isfinite(b) and abs(a - b) <= rel * max(abs(a), abs(b)))


def agg01_exact(ctx: Context) -> Result:
    res = Result()
    _, folder = _run_main(ctx)
    counts, values, unit_ds = _independent(ctx)
    comp = pd.read_csv(folder / "base" / "composition.csv")
    types = sorted({t for c in counts.values() for t in c})
    rows = []
    for u, c in counts.items():
        total = sum(c.values())
        for t in types:
            r = comp[(comp.unit == u) & (comp.cell_type == t)]
            ok = len(r) == 1 and int(r["count"].iloc[0]) == c[t] and int(r["total"].iloc[0]) == total \
                and _close(float(r["proportion"].iloc[0]), c[t] / total)
            rows.append(("composition", u, t, ok))
    feats = pd.read_csv(folder / "base" / "features.csv")
    for (u, t), xs in values.items():
        sub = feats[(feats.unit == u) & ((feats.cell_type == t) if t is not None else feats.cell_type.isna())]
        x = np.array(xs)
        ok = len(sub) == 1
        if ok:
            r = sub.iloc[0]
            sd = float(np.std(x, ddof=1)) if len(x) > 1 else float("nan")
            ok = (int(r["n_cells"]) == len(x) and _close(float(r["mean"]), float(np.mean(x)))
                  and _close(float(r["median"]), float(np.median(x)))
                  and (_close(float(r["sd"]), sd) if len(x) > 1 else pd.isna(r["sd"]))
                  and (t is None or int(r["n_datasets"]) == len(unit_ds[(u, t)])))
        rows.append(("feature by type" if t is not None else "feature, all cells", u, t, ok))
    tb = pd.DataFrame(rows, columns=["table", "unit", "cell_type", "matches"])
    res.tables["agg01_values"] = tb
    for name in ("composition", "feature by type", "feature, all cells"):
        part = tb[tb.table == name]
        res.add(f"{name}: every value equals the independent calculation (counts exact, rel. 1e-12)",
                len(part) and part.matches.all(), f"{int(part.matches.sum())} of {len(part)}", "100%")
    n_units = len(counts)
    design = pd.read_csv(folder / "design.csv")
    res.add("one design row per donor, with its group", len(design) == n_units and design["group"].notna().all(),
            f"{len(design)} rows", f"{n_units}")
    return res


def agg02_attribution(ctx: Context) -> Result:
    res = Result()
    cat = setup(ctx)
    store = ObjectStore.of(cat)
    rows = []
    total_objects = None
    for unit in ("donor", "specimen", "region", "dataset"):
        s = spec(design={"unit": unit})
        sel = select(cat, s)
        units = sel.selected[["id", "unit"]].rename(columns={"id": "dataset_id"})
        units = units[units["dataset_id"].isin(store.datasets())]
        comp = agg.composition(store, units, Composition())
        got = comp.groupby("unit")["count"].sum().to_dict()
        counts, _, _ = _independent(ctx, unit)
        want = {u: sum(c.values()) for u, c in counts.items()}
        total_objects = total_objects or sum(want.values())
        rows.append({"unit": unit, "units": len(want), "match": got == want, "total": sum(got.values())})
    t = pd.DataFrame(rows)
    res.tables["agg02_units"] = t
    res.add("every object is counted in the right donor, specimen, region and dataset", t.match.all(),
            f"{int(t.match.sum())} of {len(t)} unit levels", "100%")
    res.add("each object is counted exactly once at every level", (t.total == total_objects).all(),
            f"{t.total.tolist()}", f"{total_objects} each")
    ids = pd.concat([store.read(d)[["object_id"]] for d in store.datasets()[:20]])
    res.metrics["object_ids_reused_across_datasets"] = bool(ids["object_id"].duplicated().any())
    return res


def agg03_truth(ctx: Context) -> Result:
    res = Result()
    _, folder = _run_main(ctx)
    truth = {r["donor"]: r for r in _read(ctx.truth / "truth" / "donors.csv")}
    comp = pd.read_csv(folder / "base" / "composition.csv")
    z = 2.5758293035489  # two-sided 99%
    rows = []
    for _, r in comp.iterrows():
        p = float(truth[r["unit"]][r["cell_type"]])
        n = int(r["total"])
        half = z * math.sqrt(p * (1 - p) / n)
        rows.append({"donor": r["unit"], "cell_type": r["cell_type"], "true": p, "observed": r["proportion"],
                     "n": n, "within_99": abs(r["proportion"] - p) <= half})
    t = pd.DataFrame(rows)
    res.tables["agg03_coverage"] = t
    n, outside = len(t), int((~t.within_99).sum())
    # With correct aggregation each pair falls outside its 99% interval with probability 1%. The
    # chance of at least `outside` of n doing so (exact binomial tail):
    tail = sum(math.comb(n, j) * 0.01 ** j * 0.99 ** (n - j) for j in range(outside, n + 1))
    lim = float(ctx.limits["agg03_tail"])
    res.add("no more donor × type proportions outside their 99% sampling interval than chance allows",
            tail >= lim, f"{outside} of {n} outside ({1 - outside / n:.1%} within); chance of this many: {tail:.3f}",
            f"chance ≥ {lim}")
    res.metrics.update(pairs=n, outside=outside, binomial_tail=round(tail, 4))
    return res


CHECKS = {f.__name__: f for f in (exp01_selection, exp02_sweeps, exp03_confounding, agg01_exact,
                                  agg02_attribution, agg03_truth)}
__all__ = ["CHECKS", "Feature"]
