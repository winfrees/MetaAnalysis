"""Checks for the M6 requirements: multimodal integration (VV-INT-01 to 04).

They use the synthetic atlas with tier S3 added (`vv.synth.omics`): the same donors as
snRNA-seq AnnData files with planted dissociation bias, subtype labels, coarse labels and
artefacts. Each check compares the integration with an independent calculation: the raw files
read with the csv module and anndata (not the object store), the mapping applied with a plain
dictionary, and the truth's expected proportions.
"""
from __future__ import annotations

import csv
import math
import shutil

import numpy as np
import pandas as pd

from ...integrate import Integrations, IntegrationSpec
from ...integrate.concordance import concordance
from ...objects import ObjectStore
from ..synth import omics
from . import Context, Result

GROUPS = ["REF", "AKI", "CKD"]
MODS = {"imaging": ["3d-cytometry", "multiplex-if"], "snrna": ["snrnaseq"]}
FEATURE = "objects: CD68 mean"
PARENT = omics.PARENT


def _spec(**kw):
    d = {"name": "vv-m6", "release": "r1", "select": {"cohorts": GROUPS}, "modalities": MODS,
         "hierarchy": {"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS},
         "features": [{"name": FEATURE, "modality": "imaging", "types": ["Macrophage"]}],
         "concordance": {"pairs": [["imaging", "snrna"]]}, "plugins": [{"name": "pca"}]}
    d.update(kw)
    return IntegrationSpec(**d)


def setup(ctx: Context):
    """The synthetic atlas with tier S3, imported, frozen as r1, ingested and integrated."""
    if "m6" in ctx.memo:
        return ctx.memo["m6"]
    folder = ctx.scratch("m6-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    omics.add(folder)
    cat = ctx.new_catalog("m6")
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the synthetic manifest with tier S3 does not import")
    cat.freeze("synthetic-kidney", "r1")
    res = ObjectStore.of(cat).ingest(cat)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("object tables failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:500])
    integ = Integrations(cat)
    run = integ.run(_spec())
    ctx.memo["m6"] = (folder, cat, run)
    return ctx.memo["m6"]


def _read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _path(node):
    out = [node]
    while PARENT[out[-1]] is not None:
        out.append(PARENT[out[-1]])
    return out[::-1]


def _at(node, depth):
    p = _path(node)
    return p[min(depth, len(p) - 1)]


def _mapping():
    return {(m["source"], m["label"]): m["to"] for m in omics.MAPPINGS}


def _raw_objects(folder):
    """dataset -> (donor, modality, [(source, label, CD68 or None)]), from the raw files."""
    import anndata
    truth = {r["dataset"]: r for r in _read_csv(folder / "truth" / "datasets.csv")}
    mod_of = {m: g for g, ms in MODS.items() for m in ms}
    out = {}
    for ds, r in sorted(truth.items()):
        if r["modality"] not in mod_of or r["qc"] != "passed" or r["cohort"] not in GROUPS:
            continue
        g = mod_of[r["modality"]]
        if g == "imaging":
            rows = _read_csv(folder / "manifest" / "data" / f"{ds}.objects.csv")
            objs = [(omics.IMAGING_SOURCE, x["phenotype"], float(x["CD68 mean"]) if x.get("CD68 mean") else None)
                    for x in rows]
        else:
            obs = anndata.read_h5ad(folder / "manifest" / "data" / f"{ds}.h5ad", backed="r").obs
            objs = [(omics.SOURCE, str(lab), None) for lab in obs["cell_type"]]
        out[ds] = (r["donor"], g, objs)
    return out


# ---- VV-INT-01 --------------------------------------------------------------------------


def int01_mapping(ctx: Context) -> Result:
    res = Result()
    folder, cat, run = setup(ctx)
    from pathlib import Path
    rf = Path(run["folder"])
    labels = pd.read_csv(rf / "labels.csv", keep_default_na=False)
    mapping = _mapping()
    raw = _raw_objects(folder)
    # every object: the store's table with the integration's mapping applied, against the dict
    store = ObjectStore.of(cat)
    from ...integrate.hierarchy import UNMAPPED, Hierarchy, apply, build_mappings
    h = Hierarchy.build(omics.HIERARCHY)
    maps = build_mappings(omics.MAPPINGS, h)
    n_obj, wrong, count_rows, bad_counts = 0, 0, [], 0
    for ds, (_donor, _mod, objs) in raw.items():
        frame, _ = apply(store.read(ds), maps, h)
        want = [mapping.get((s, lab)) or UNMAPPED for s, lab, _ in objs]
        got = list(frame["atlas_type"])
        n_obj += len(want)
        wrong += sum(a != b for a, b in zip(want, got, strict=False)) + abs(len(want) - len(got))
        mine = labels[labels["dataset"] == ds].groupby(["source", "label"])["objects"].sum().to_dict()
        indep: dict = {}
        for s, lab, _ in objs:
            indep[(s, lab)] = indep.get((s, lab), 0) + 1
        bad_counts += int(mine != indep)
        count_rows.append({"dataset": ds, "objects": len(objs), "labels": len(indep), "agree": mine == indep})
    res.add("every object's atlas type equals the mapping table (100%)", wrong == 0 and n_obj > 0,
            f"{n_obj - wrong} of {n_obj} objects", "all")
    res.add("labels.csv counts every (source, label) of every dataset exactly", bad_counts == 0,
            f"{len(raw) - bad_counts} of {len(raw)} datasets", "all")
    un = labels[labels["atlas_type"] == UNMAPPED]
    reasons = un.groupby("label")["reason"].first().to_dict()
    res.add("unmapped labels are listed with their reasons",
            reasons.get("Doublet") == "technical artefact (two nuclei)" and reasons.get("Unknown") == "no mapping"
            and set(reasons) == {"Doublet", "Unknown"}, reasons, "Doublet: its reason; Unknown: no mapping")
    coarse = labels[(labels["label"] == "Immune")]["atlas_type"].unique().tolist()
    many = labels[labels["label"].isin(["PT-S1", "PT-S3"])]["atlas_type"].unique().tolist()
    res.add("a coarse label maps to the parent node, and subtypes to one atlas type", coarse == ["Immune"] and many == ["PT"],
            f"Immune -> {coarse}; PT-S1/PT-S3 -> {many}", "Immune; PT")
    try:
        Hierarchy.build(omics.HIERARCHY + [{"name": "X", "cl": "CL:9999999", "parent": "Cell"}])
        bad_term = False
    except ValueError:
        bad_term = True
    try:
        build_mappings([{"source": "s", "label": "a", "to": None}], h)
        no_reason = False
    except ValueError:
        no_reason = True
    res.add("a node without a valid CL term, and an unmapped label without a reason, are refused",
            bad_term and no_reason, f"bad CL refused: {bad_term}; no reason refused: {no_reason}", "both refused")
    res.tables["int01_datasets"] = pd.DataFrame(count_rows)
    res.metrics.update({"objects": n_obj, "datasets": len(raw)})
    return res


# ---- VV-INT-02 --------------------------------------------------------------------------


def _independent_table(folder):
    """The donor table at depth 2, from the raw files and the truth, in plain Python."""
    raw = _raw_objects(folder)
    mapping = _mapping()
    truth_ds = _read_csv(folder / "truth" / "datasets.csv")
    donors = {r["donor"]: r["cohort"] for r in _read_csv(folder / "truth" / "donors.csv")}
    mod_of = {m: g for g, ms in MODS.items() for m in ms}
    grid = ["PT", "Podocyte", "Endothelial", "Macrophage", "T cell", "Fibroblast", "Immune"]
    table = {}
    for d in donors:
        row = {"group": donors[d]}
        for g in MODS:
            mine = [r for r in truth_ds if r["donor"] == d and mod_of.get(r["modality"]) == g]
            used = [r["dataset"] for r in mine if r["dataset"] in raw]
            counts = dict.fromkeys(grid, 0)
            cd68 = []
            for ds in used:
                for s, lab, v in raw[ds][2]:
                    to = mapping.get((s, lab))
                    if to is None:
                        continue
                    counts[_at(to, 2)] += 1
                    if g == "imaging" and _at(to, 2) == "Macrophage" and v is not None:
                        cd68.append(v)
            total = sum(counts.values())
            if not mine:
                status = "missing"
            elif not used:
                status = "excluded"
            elif total == 0:
                status = "empty"
            else:
                status = "present"
            row[f"{g}:status"] = status
            ok = status == "present"
            row[f"{g}:datasets"] = len(used) if ok else None
            row[f"{g}:objects"] = total if ok else None
            for n in grid:
                row[f"{g}:{n}:count"] = counts[n] if ok else None
                row[f"{g}:{n}:proportion"] = counts[n] / total if ok else None
            if g == "imaging":
                row[f"{g}:Macrophage:{FEATURE}:mean"] = (math.fsum(cd68) / len(cd68)) if ok and cd68 else None
                row[f"{g}:Macrophage:{FEATURE}:n_cells"] = len(cd68) if ok else None
        table[d] = row
    return pd.DataFrame.from_dict(table, orient="index")


def int02_donor_table(ctx: Context) -> Result:
    res = Result()
    folder, cat, run = setup(ctx)
    from pathlib import Path
    got = pd.read_csv(Path(run["folder"]) / "donor_table.csv").set_index("donor")
    want = _independent_table(folder)
    cols = [c for c in want.columns]
    missing_cols = [c for c in cols if c not in got.columns]
    res.add("the donor table has every column of the independent calculation", not missing_cols,
            ", ".join(missing_cols) or "all", "all")
    cells, wrong, na_wrong, zero_for_missing = 0, [], 0, 0
    for d in want.index:
        for c in cols:
            if c not in got.columns:
                continue
            a, b = want.loc[d, c], got.loc[d, c] if d in got.index else None
            cells += 1
            a_na = a is None or (isinstance(a, float) and math.isnan(a))
            b_na = b is None or (isinstance(b, float) and math.isnan(b))
            if a_na or b_na:
                if a_na != b_na:
                    na_wrong += 1
                    wrong.append((d, c, a, b))
                    if a_na and not b_na and b == 0:
                        zero_for_missing += 1
                continue
            if isinstance(a, str) or isinstance(b, str):
                ok = str(a) == str(b)
            else:
                ok = math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-12)
            if not ok:
                wrong.append((d, c, a, b))
    res.add("every cell equals the independent calculation", not wrong and cells > 0,
            f"{cells - len(wrong)} of {cells} cells" + (f"; first: {wrong[0]}" if wrong else ""), "all")
    res.add("a missing modality is NA, never 0", zero_for_missing == 0 and na_wrong == 0,
            f"{zero_for_missing} zero(s) for missing; {na_wrong} NA mismatch(es)", "0")
    statuses = {g: want[f"{g}:status"].value_counts().to_dict() for g in MODS}
    has_missing = all(s.get("missing", 0) + s.get("excluded", 0) > 0 for s in statuses.values())
    res.add("the atlas has donors without each modality (so the check is not empty)", has_missing, statuses,
            "≥ 1 per modality")
    miss = pd.read_csv(Path(run["folder"]) / "missingness.csv", keep_default_na=False)
    reasons_ok = (miss.loc[miss["status"] == "missing", "reason"] == "no dataset of this modality").all() and \
        miss.loc[miss["status"] == "excluded", "reason"].str.contains("QC").all()
    res.add("missingness.csv says why: no dataset, or excluded (QC)", bool(reasons_ok),
            miss.groupby(["modality", "status"]).size().to_dict(), "a reason per row")
    res.metrics.update({"donors": len(want), "cells": cells})
    return res


# ---- VV-INT-03 --------------------------------------------------------------------------


def _expected(folder, depth):
    e = pd.read_csv(folder / "truth" / "omics.csv")
    return e[e["depth"] == depth].set_index(["donor", "node"])


def _ccc_expected(x, y, vx, vy):
    """Lin's CCC expected from true values x, y with independent sampling variances vx, vy."""
    mx, my = x.mean(), y.mean()
    sxy = ((x - mx) * (y - my)).mean()
    return 2 * sxy / (((x - mx) ** 2).mean() + vx.mean() + ((y - my) ** 2).mean() + vy.mean() + (mx - my) ** 2)


def int03_concordance(ctx: Context) -> Result:
    res = Result()
    folder, cat, run = setup(ctx)
    from pathlib import Path
    rf = Path(run["folder"])
    conc = pd.read_csv(rf / "concordance.csv")
    long = pd.read_csv(rf / "proportions.csv")
    totals = long.groupby(["donor", "modality", "depth"])["total"].first()
    rows = []
    reps = int(ctx.limits["int03_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 63])
    for depth in (1, 2):
        e = _expected(folder, depth)
        cd = conc[conc["depth"] == depth]
        donors = sorted(set(long[(long["modality"] == "imaging")]["donor"]) & set(long[long["modality"] == "snrna"]["donor"]))
        nodes = sorted(cd["node"])
        # replicate draws from the truth with each donor's observed totals
        sims = []
        for r in range(reps):
            parts = []
            for d in donors:
                for mod, col in (("imaging", "imaging"), ("snrna", "snrnaseq")):
                    n = int(totals.loc[(d, mod, depth)])
                    p = np.array([e.loc[(d, k), col] if (d, k) in e.index else 0.0 for k in nodes])
                    c = rng.multinomial(n, p / p.sum())
                    parts.append(pd.DataFrame({"donor": d, "modality": mod, "depth": depth, "node": nodes,
                                               "count": c, "total": n, "proportion": c / n}))
            sims.append(concordance(pd.concat(parts, ignore_index=True), "imaging", "snrna").assign(rep=r))
        sims = pd.concat(sims, ignore_index=True)
        for node in nodes:
            est = cd[cd["node"] == node].iloc[0]
            x = np.array([e.loc[(d, node), "imaging"] if (d, node) in e.index else 0.0 for d in donors])
            y = np.array([e.loc[(d, node), "snrnaseq"] if (d, node) in e.index else 0.0 for d in donors])
            nx = np.array([totals.loc[(d, "imaging", depth)] for d in donors], float)
            ny = np.array([totals.loc[(d, "snrna", depth)] for d in donors], float)
            planted = float((y - x).mean())
            expect_ccc = _ccc_expected(x, y, x * (1 - x) / nx, y * (1 - y) / ny)
            sim = sims[sims["node"] == node]
            rows.append({"depth": depth, "node": node, "donors": len(donors), "planted_bias": planted,
                         "estimated_bias": est["bias"], "bias_low": est["bias_low"], "bias_high": est["bias_high"],
                         "expected_ccc": expect_ccc, "estimated_ccc": est["ccc"],
                         "replicate_mean_ccc": float(sim["ccc"].mean()), "replicate_mean_bias": float(sim["bias"].mean()),
                         "replicates": reps})
    t = pd.DataFrame(rows)
    t["bias_error"] = (t["estimated_bias"] - t["planted_bias"]).abs()
    t["ccc_error"] = (t["replicate_mean_ccc"] - t["expected_ccc"]).abs()
    res.tables["int03_concordance"] = t
    worst = t.loc[t["bias_error"].idxmax()]
    res.add("estimated Bland–Altman bias within 0.02 of the planted dissociation bias, every node",
            (t["bias_error"] <= 0.02).all(), f"worst {worst['node']} (depth {worst['depth']}): {worst['bias_error']:.4f}", "≤ 0.02")
    big = t[t["planted_bias"].abs() >= 0.01]
    sign_ok = (np.sign(big["estimated_bias"]) == np.sign(big["planted_bias"])).all()
    res.add("the direction of every planted bias of at least 0.01 is recovered", bool(sign_ok) and len(big) > 0,
            "; ".join(f"{r.node}: {r.planted_bias:+.3f} → {r.estimated_bias:+.3f}" for r in big.itertuples()), "same sign")
    fin = t[np.isfinite(t["expected_ccc"]) & np.isfinite(t["replicate_mean_ccc"])]
    w2 = fin.loc[fin["ccc_error"].idxmax()]
    res.add("CCC within 0.05 of its expected value (mean over replicate draws), every node",
            (fin["ccc_error"] <= 0.05).all(), f"worst {w2['node']} (depth {w2['depth']}): {w2['ccc_error']:.4f} (R = {reps})",
            "≤ 0.05")
    # the atlas's own estimate: the expected CCC is inside its 95% CI for most nodes
    ci = conc.merge(t[["depth", "node", "expected_ccc"]], on=["depth", "node"])
    inside = ((ci["ccc_low"] <= ci["expected_ccc"]) & (ci["expected_ccc"] <= ci["ccc_high"]))[ci["ccc_low"].notna()]
    res.metrics.update({"ccc_ci_covers_expected": f"{int(inside.sum())} of {len(inside)}",
                        "donors_in_both": int(t["donors"].iloc[0]) if len(t) else 0})
    return res


# ---- VV-INT-04 --------------------------------------------------------------------------


def int04_coarsening(ctx: Context) -> Result:
    res = Result()
    folder, cat, run = setup(ctx)
    from pathlib import Path
    long = pd.read_csv(Path(run["folder"]) / "proportions.csv")
    checked, bad = 0, []
    for (donor, mod), part in long.groupby(["donor", "modality"]):
        for depth in sorted(part["depth"].unique())[:-1]:
            up = part[part["depth"] == depth].set_index("node")
            down = part[part["depth"] == depth + 1]
            for node, r in up.iterrows():
                kids = down[down["node"].map(lambda n, d=depth: _at(n, d)) == node]
                checked += 1
                if int(kids["count"].sum()) != int(r["count"]) or \
                        not math.isclose(kids["proportion"].sum(), r["proportion"], rel_tol=1e-12, abs_tol=1e-12):
                    bad.append((donor, mod, depth, node))
        sums = part.groupby("depth")["proportion"].sum()
        if not np.allclose(sums, 1.0, atol=1e-12):
            bad.append((donor, mod, "sum", sums.to_dict()))
    res.add("proportions (and counts) at a parent equal the sums of its children's, for every donor and modality",
            not bad and checked > 0, f"{checked - len(bad)} of {checked}" + (f"; first: {bad[0]}" if bad else ""), "all")
    # the same against the truth's expected proportions, which are coarsened independently
    e = pd.read_csv(folder / "truth" / "omics.csv")
    worst = 0.0
    for (donor, depth), part in e.groupby(["donor", "depth"]):
        if depth >= 2:
            continue
        kids = e[(e["donor"] == donor) & (e["depth"] == depth + 1)]
        for node, v in part.set_index("node")["snrnaseq"].items():
            s = kids[kids["node"].map(lambda n, d=depth: _at(n, d)) == node]["snrnaseq"].sum()
            worst = max(worst, abs(s - v))
    res.add("the truth's expected snRNA-seq proportions coarsen the same way", worst < 1e-9, f"{worst:.2e}", "< 1e-9")
    res.metrics["parent_checks"] = checked
    return res


CHECKS = {f.__name__: f for f in (int01_mapping, int02_donor_table, int03_concordance, int04_coarsening)}
