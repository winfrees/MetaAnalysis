"""Checks for the M3 requirements: pipelines and their execution (VV-PIPE-01, 02, 04, 05;
VV-EXEC-01 to 05).

The test atlas has six imaging datasets (the synthetic scene of `synth.objects` with six
seeds) that fit the pipeline, and five that each break the input contract in one known way.
The pipeline is IBIF napari's threshold + watershed on DAPI, nuclei grown into cells, and
measurements, run through MetaAnalysis; VV-PIPE-01 runs the same IBIF napari functions
directly and compares.
"""
from __future__ import annotations

import copy
import csv
import importlib.util
import json
import os
import random
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from ...engine import Engine
from ...engine.cache import Cache, outputs_of
from ...engine.executors import SlurmConfig, SlurmExecutor
from ...engine.worker import reproduce
from ...pipelines.adapters import read_labels, read_table
from ...pipelines.spec import PipelineSpec
from ..synth import objects as scene_mod
from . import Context, Result

FITTING = ["A", "B", "C", "A2", "B2", "C2"]
SEEDS = dict(zip(FITTING, (7, 8, 9, 10, 11, 12), strict=True))
EXCLUDED = {  # dataset -> the reasons the contract must give (each one a phrase it must contain)
    "D-no-dapi": ["no channel for nuclei"],
    "E-voxel": ["voxel_z_um = 5.0 µm is outside"],
    "F-qc": ["QC is failed"],
    "G-modality": ["modality snrnaseq is not one of", "no channel for nuclei"],
    "H-no-image": ["no image file"],
}
SETTINGS = {"threshold": "otsu", "min_size": 20, "smooth": 1.0}


def base_spec(**changes):
    d = {"name": "nuclei-cells", "version": 1, "adapter": "ibif-napari",
         "description": "threshold + watershed nuclei, grown into cells, measured",
         "requires": {"modality": ["3d-cytometry"], "qc": ["passed"], "channels": {"nuclei": "DAPI"},
                      "voxel_size_um": {"z": [0.3, 2.0], "xy": [0.1, 0.6]}},
         "steps": [{"step": "segment", "name": "nuclei", "method": "classic", "channel": "nuclei",
                    "settings": dict(SETTINGS)},
                   {"step": "secondary", "name": "cells", "from": "nuclei", "kind": "expand", "distance": 2.0},
                   {"step": "measure", "objects": ["nuclei", "cells"]}]}
    d.update(changes)
    return PipelineSpec(**d)


def need_ibif():
    if importlib.util.find_spec("ibif_napari") is None or importlib.util.find_spec("skimage") is None:
        raise RuntimeError('needs IBIF napari\'s processing code: pip install --no-deps '
                           '"ibif-napari @ git+https://github.com/CU-IBIF/Napari_Cellpose" scikit-image')


def _write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def make_manifest(folder: Path):
    """The M3 test atlas: images as OME-TIFF (T, C, Z, Y, X)."""
    import tifffile
    (folder / "data").mkdir(parents=True, exist_ok=True)
    rows, files, chans = [], [], []
    names = list(scene_mod.CHANNELS)
    z, y, x = scene_mod.SPACING
    for d in FITTING + list(EXCLUDED):
        seed = SEEDS.get(d, 13)
        img = folder / "data" / f"{d}.ome.tif"
        if d != "H-no-image":
            _, _, image = scene_mod.scene(seed)
            tifffile.imwrite(img, image, ome=True, metadata={"axes": "TCZYX"})
            files.append([d, f"data/{d}.ome.tif", "raw"])
        modality = "snrnaseq" if d == "G-modality" else "3d-cytometry"
        qc = "failed" if d == "F-qc" else "passed"
        vz = 5.0 if d == "E-voxel" else z
        rows.append([d, "S1", modality, qc, vz, y, x])
        if d == "G-modality":
            continue
        for i, n in enumerate(names):
            if d == "D-no-dapi" and n == "DAPI":
                continue
            chans.append([d, i, n, n])
    _write(folder / "atlas.csv", ["id", "name"], [["m3-fixtures", "Pipeline fixtures"]])
    _write(folder / "donors.csv", ["id"], [["D1"]])
    _write(folder / "specimens.csv", ["id", "donor", "type"], [["S1", "D1", "biopsy"]])
    _write(folder / "datasets.csv", ["id", "specimen", "modality", "qc", "voxel_z_um", "voxel_y_um", "voxel_x_um"], rows)
    _write(folder / "files.csv", ["dataset", "path", "role"], files)
    _write(folder / "channels.csv", ["dataset", "index", "name", "marker"], chans)


def build(ctx: Context, name: str, manifest: Path | None = None):
    """A fresh catalogue with the M3 atlas imported and the base pipeline registered."""
    need_ibif()
    if manifest is None:
        manifest = ctx.scratch(f"m3-{name}") / "manifest"
        make_manifest(manifest)
    cat = ctx.new_catalog(f"m3-{name}")
    rep = cat.import_manifest(manifest)
    if not rep.ok:
        raise RuntimeError("the M3 manifest does not import: " + "; ".join(map(str, rep.errors[:5])))
    cat.register_pipeline(base_spec())
    return cat, manifest


def shared_manifest(ctx: Context) -> Path:
    """One manifest (with its images) shared by checks that do not change it."""
    folder = ctx.work / "m3-shared" / "manifest"
    if not (folder / "datasets.csv").exists():
        make_manifest(folder)
    return folder


# ---- VV-PIPE-01 -----------------------------------------------------------------------


def pipe01_ibif(ctx: Context) -> Result:
    res = Result()
    cat, man = build(ctx, "pipe01", shared_manifest(ctx))
    eng = Engine(cat)
    plan = eng.plan("nuclei-cells@1")
    run = eng.run(plan)
    from ibif_napari import _classic, _measure, _secondary

    from ...io.images import read_image
    rows = []
    for task in plan.tasks:
        d = task.dataset["id"]
        image, _ = read_image(man / "data" / f"{d}.ome.tif")
        nuc_direct, cell_direct, tables = {}, {}, {}
        for t in range(image.shape[0]):
            labels, _ = _classic.segment(image[t, 0], scene_mod.SPACING, **SETTINGS)
            nuc_direct[(t, 0)] = labels
            cell_direct[(t, 0)] = _secondary.expand(labels, 2.0, scene_mod.SPACING)
        for name, blocks in (("nuclei", nuc_direct), ("cells", cell_direct)):
            parts = []
            for (t, _), lab in sorted(blocks.items()):
                chans = {n: image[t, c] for c, n in enumerate(scene_mod.CHANNELS)}
                tab = _measure.measure_block(lab, chans, spacing=scene_mod.SPACING, units="µm")
                tab.insert(0, "T", t)
                parts.append(tab)
            tables[name] = pd.concat(parts, ignore_index=True)
        direct = _measure.combine(tables)
        keys = {s.name: s.key for s in task.steps}
        eng_nuc = read_labels(eng.cache.path(keys["nuclei"]))
        eng_cell = read_labels(eng.cache.path(keys["cells"]))
        eng_tab = read_table(eng.cache.path(keys["measure"]))
        same_labels = all(np.array_equal(eng_nuc[k], nuc_direct[k]) for k in nuc_direct) and \
            all(np.array_equal(eng_cell[k], cell_direct[k]) for k in cell_direct)
        try:
            pd.testing.assert_frame_equal(eng_tab.reset_index(drop=True), direct.reset_index(drop=True))
            same_table = True
        except AssertionError:
            same_table = False
        objs = eng.objects("nuclei-cells@1").read(d)
        rows.append({"dataset": d, "objects": int(nuc_direct[(0, 0)].max()), "labels_identical": same_labels,
                     "table_identical": same_table, "object_rows": len(objs), "table_rows": len(direct),
                     "rows_match": len(objs) == len(direct)})
    table = pd.DataFrame(rows)
    res.tables["pipe01_datasets"] = table
    ok = run["summary"]["failed"] == 0 and len(table) == len(FITTING)
    res.add("the pipeline runs on every fitting dataset", ok, run["summary"], f"{len(FITTING)} ok")
    res.add("nuclei and cell labels identical to IBIF napari's functions run directly", table.labels_identical.all(),
            f"{int(table.labels_identical.sum())} of {len(table)}", "100%")
    res.add("measurement tables identical to IBIF napari's measure_block + combine", table.table_identical.all(),
            f"{int(table.table_identical.sum())} of {len(table)}", "100%")
    res.add("every object of the table reaches the atlas object table", table.rows_match.all(),
            f"{int(table.rows_match.sum())} of {len(table)}", "100%")
    res.notes.append("Cellpose steps run the same code path (IBIF napari's _cellpose.segment) but need model "
                     "weights; they are validated against the truth in VV-PIPE-03 (M5).")
    return res


# ---- VV-PIPE-02 -----------------------------------------------------------------------


def _vtea_protocol():
    from vtea_core.workflow.io import Protocol, protocol_to_dict
    from vtea_core.workflow.pipeline import Pipeline, Step
    taken: list[str] = []

    def step(category, function, **kw):
        s = Step.for_function(category, function, taken_names=taken, **kw)
        taken.append(s.name)
        return s
    processing = Pipeline([step("segmentation", "threshold_mask", params={"method": "otsu"}, channel=0),
                           step("segmentation", "label_components")], channel_axis=0)
    analysis = Pipeline([step("measurements", "extract_measurements_by_channel",
                              input_keys={"labels": "label_components_1", "intensity": "volume",
                                          "channel_axis": "channel_axis", "spacing": "spacing"},
                              output_key="measurements")], channel_axis=0)
    return protocol_to_dict(Protocol(processing=processing, analysis=analysis, channel_axis=0))


def pipe02_vtea(ctx: Context) -> Result:
    res = Result()
    if importlib.util.find_spec("vtea_core") is None:
        raise RuntimeError("needs vtea-core (pip install vtea-core from the vtea-python repository)")
    need_ibif()
    from vtea_core.data.spacing import Spacing
    from vtea_core.workflow.io import protocol_from_dict

    from ...io.images import read_image
    man = shared_manifest(ctx)
    cat = ctx.new_catalog("m3-pipe02")
    cat.import_manifest(man)
    proto = _vtea_protocol()
    for k in ("created", "environment", "source"):
        proto.pop(k, None)
    spec = PipelineSpec(name="vtea-threshold", version=1, adapter="vtea-core",
                        requires={"modality": ["3d-cytometry"], "channels": {"nuclei": "DAPI"}},
                        steps=[{"name": "protocol", "protocol": proto}])
    cat.register_pipeline(spec)
    eng = Engine(cat)
    plan = eng.plan("vtea-threshold@1", datasets=FITTING[:3])
    run = eng.run(plan)
    rows = []
    for task in plan.tasks:
        d = task.dataset["id"]
        image, _ = read_image(man / "data" / f"{d}.ome.tif")
        protocol = protocol_from_dict(copy.deepcopy(proto))
        parts = []
        for t in range(image.shape[0]):
            vol = image[t]
            context = {"volume": vol, "intensity": vol, "channel_axis": 0, "spacing": Spacing(scene_mod.SPACING, unit="µm")}
            out = protocol.analysis.run(protocol.processing.run(context, channel_axis=0), channel_axis=0)
            tab = out["measurements"].copy()
            tab.insert(0, "T", t)
            parts.append(tab)
        direct = pd.concat(parts, ignore_index=True)
        eng_tab = read_table(eng.cache.path(task.steps[0].key))
        try:
            pd.testing.assert_frame_equal(eng_tab.reset_index(drop=True), direct.reset_index(drop=True))
            same = True
        except AssertionError:
            same = False
        objs = eng.objects("vtea-threshold@1").read(d)
        v = direct[direct["T"] == 0].sort_values("object_id")
        o = objs[objs["t"] == 0].sort_values("object_id")
        um = np.allclose(o["centroid_z_um"].to_numpy(), v["centroid-0"].to_numpy() * scene_mod.SPACING[0]) and \
            np.allclose(o["centroid_x_um"].to_numpy(), v["centroid-2"].to_numpy() * scene_mod.SPACING[2])
        rows.append({"dataset": d, "table_identical": same, "objects": len(v), "centroids_in_um": um,
                     "markers": "nuclei: DAPI mean" in objs.columns or "objects: DAPI mean" in objs.columns})
    table = pd.DataFrame(rows)
    res.tables["pipe02_datasets"] = table
    res.add("the protocol runs on every selected dataset", run["summary"]["failed"] == 0 and len(table) == 3,
            run["summary"], "3 ok")
    res.add("measurement tables identical to vtea-core's own run of the protocol", table.table_identical.all(),
            f"{int(table.table_identical.sum())} of {len(table)}", "100%")
    res.add("the object tables have centroids in µm (the dataset's voxel size) and features by marker",
            (table.centroids_in_um & table.markers).all(), f"{int((table.centroids_in_um & table.markers).sum())} of {len(table)}",
            "100%")
    return res


# ---- VV-PIPE-04 -----------------------------------------------------------------------


def pipe04_contract(ctx: Context) -> Result:
    res = Result()
    cat, _ = build(ctx, "pipe04", shared_manifest(ctx))
    plan = Engine(cat).plan("nuclei-cells@1")
    fits = {f.dataset: f for f in plan.fits}
    rows = []
    for d, want in EXCLUDED.items():
        f = fits[d]
        found = all(any(w in r for r in f.reasons) for w in want)
        extra = [r for r in f.reasons if not any(w in r for w in want)]
        rows.append({"dataset": d, "excluded": not f.ok, "reasons": "; ".join(f.reasons), "expected_found": found,
                     "other_reasons": len(extra)})
    t = pd.DataFrame(rows)
    res.tables["pipe04_excluded"] = t
    res.add("each unfit dataset is excluded with the right reason(s) and no other",
            (t.excluded & t.expected_found & (t.other_reasons == 0)).all(),
            f"{int((t.excluded & t.expected_found & (t.other_reasons == 0)).sum())} of {len(t)}", "100%")
    fit_ok = [d for d in FITTING if fits[d].ok and fits[d].channels == {"nuclei": 0}]
    res.add("every fitting dataset is kept, with its nuclei channel mapped", len(fit_ok) == len(FITTING),
            f"{len(fit_ok)} of {len(FITTING)}", "100%")
    return res


# ---- VV-PIPE-05 -----------------------------------------------------------------------


def _leaves(d, path=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from _leaves(v, path + (i,))
    else:
        yield path, d


def _set(d, path, value):
    for p in path[:-1]:
        d = d[p]
    d[path[-1]] = value


def _perturb(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, (int, float)):
        return v + 1 if isinstance(v, int) else v * 1.1 + 0.01
    if isinstance(v, str):
        return v + "-changed"
    return "changed"


def pipe05_hashing(ctx: Context) -> Result:
    res = Result()
    base = base_spec()
    h = base.hash()
    d = base.model_dump(mode="json")
    import yaml
    reordered = json.loads(json.dumps(d), object_pairs_hook=lambda kv: dict(reversed(kv)))
    floats = copy.deepcopy(d)
    floats["steps"][1]["distance"] = 2           # 2.0 -> 2
    floats["steps"][0]["settings"]["min_size"] = 20.0
    via_yaml = yaml.safe_load(yaml.safe_dump(d, sort_keys=False))
    relabelled = dict(d, name="renamed", version=7, description="other words")
    same = {"keys in another order": PipelineSpec(**reordered).hash() == h,
            "2.0 written as 2 (and 20 as 20.0)": PipelineSpec(**floats).hash() == h,
            "YAML instead of JSON": PipelineSpec(**via_yaml).hash() == h,
            "another name, version number and description": PipelineSpec(**relabelled).hash() == h}
    res.tables["pipe05_equivalent"] = pd.DataFrame(list(same.items()), columns=["variant", "same_hash"])
    res.add("equivalent specs give the same hash", all(same.values()),
            ", ".join(k for k, ok in same.items() if not ok) or f"{len(same)} of {len(same)}", "all")
    rows = []
    comp = {k: d[k] for k in ("requires", "steps", "outputs")}
    for path, value in _leaves(comp):
        changed = copy.deepcopy(d)
        _set(changed, path, _perturb(value))
        try:
            h2 = PipelineSpec(**changed).hash()
        except Exception as e:  # an invalid change is refused, which also cannot reuse the old result
            h2 = f"refused: {type(e).__name__}"
        rows.append({"parameter": ".".join(map(str, path)), "value": value, "different_hash": h2 != h})
    t = pd.DataFrame(rows)
    res.tables["pipe05_parameters"] = t
    res.add("changing any single parameter changes the hash", t.different_hash.all(),
            f"{int(t.different_hash.sum())} of {len(t)} parameters", "100%")
    return res


# ---- VV-EXEC-01 -----------------------------------------------------------------------


def exec01_cache(ctx: Context) -> Result:
    res = Result()
    man = ctx.scratch("m3-exec01") / "manifest"
    make_manifest(man)
    cat, _ = build(ctx, "exec01", man)
    eng = Engine(cat)
    eng.run(eng.plan("nuclei-cells@1"))
    rows = []

    def case(name, plan, expected):
        got = sorted(plan.to_run())
        rows.append({"change": name, "expected": len(expected), "to_run": len(got), "exact": got == sorted(expected)})
        return plan

    case("nothing changed", eng.plan("nuclei-cells@1"), [])
    d = base_spec().model_dump(mode="json")
    d2 = copy.deepcopy(d)
    d2.update(version=2)
    d2["steps"][1]["distance"] = 3.0
    cat.register_pipeline(d2)
    p = case("step 2 (expand distance)", eng.plan("nuclei-cells@2"),
             [(x, s) for x in FITTING for s in ("cells", "measure")])
    eng.run(p)
    d3 = copy.deepcopy(d)
    d3.update(version=3)
    d3["steps"][0]["settings"]["min_size"] = 25
    cat.register_pipeline(d3)
    case("step 1 (segmentation)", eng.plan("nuclei-cells@3"), [(x, s) for x in FITTING for s in ("nuclei", "cells", "measure")])
    d4 = copy.deepcopy(d)
    d4.update(version=4, description="relabelled only")
    cat.register_pipeline(d4)
    case("only the name / version / description", eng.plan("nuclei-cells@4"), [])
    # one dataset's channel records change: only that dataset re-runs
    with open(man / "channels.csv", encoding="utf-8") as f:
        chans = list(csv.DictReader(f))
    for c in chans:
        if c["dataset"] == "B" and c["name"] == "CD68":
            c["name"] = "CD68-AF647"
    with open(man / "channels.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(chans[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(chans)
    cat.import_manifest(man)
    eng.run(case("one dataset's channel record", eng.plan("nuclei-cells@1"),
                 [("B", s) for s in ("nuclei", "cells", "measure")]))
    # one dataset's image changes: only that dataset re-runs
    import tifffile
    _, _, image = scene_mod.scene(99)
    tifffile.imwrite(man / "data" / "C.ome.tif", image, ome=True, metadata={"axes": "TCZYX"})
    cat.import_manifest(man)
    case("one dataset's image", eng.plan("nuclei-cells@1"), [("C", s) for s in ("nuclei", "cells", "measure")])
    t = pd.DataFrame(rows)
    res.tables["exec01_changes"] = t
    res.add("each change re-runs exactly the steps it affects", t.exact.all(),
            f"{int(t.exact.sum())} of {len(t)} changes", "100%")
    return res


# ---- runs in fresh stores (EXEC-02 to 05) ---------------------------------------------


def _fresh(ctx, name):
    cat, _ = build(ctx, name, shared_manifest(ctx))
    return cat


def _outputs(eng, plan):
    """{key: output checksums} for every step of a plan, and {dataset: object table}."""
    outs = {s.key: eng.cache.record(s.key)["outputs"] for t in plan.tasks for s in t.steps}
    objects = eng.objects(plan.spec)
    tables = {t.dataset["id"]: objects.read(t.dataset["id"]) for t in plan.tasks}
    return outs, tables


def _same_tables(a, b):
    if set(a) != set(b):
        return False
    for k in a:
        try:
            pd.testing.assert_frame_equal(a[k], b[k])
        except AssertionError:
            return False
    return True


def exec02_resume(ctx: Context) -> Result:
    res = Result()
    if os.name != "posix":
        raise RuntimeError("the kill test needs POSIX process groups")
    ref_cat = _fresh(ctx, "exec02-ref")
    ref = Engine(ref_cat)
    ref_plan = ref.plan("nuclei-cells@1")
    ref.run(ref_plan, "local", workers=2)
    ref_out, ref_tables = _outputs(ref, ref_plan)
    total = sum(len(t.steps) for t in ref_plan.tasks)
    rng = random.Random(ctx.spec.seed)
    rows = []
    wanted = int(ctx.limits["exec02_trials"])
    trial = 0
    # Trials continue until `wanted` kills have landed part-way through a run (at most 3 × wanted
    # trials): on a fast machine a kill can come after the last step, which tests nothing.
    while sum(1 for r in rows if r["part_way"]) < wanted and trial < 3 * wanted:
        cat = _fresh(ctx, f"exec02-{trial}")
        cache = Cache(Path(cat.store_dir) / "cache")
        # kill once a random number of steps (0 … all but one) are in the cache, after a random
        # extra pause of up to 20 ms, so the kill can land while a step is being written
        target, jitter = rng.randrange(0, total), rng.uniform(0, 0.02)
        cmd = [sys.executable, "-m", "metaatlas.cli", "pipeline", "run", cat.url, "nuclei-cells@1",
               "--executor", "local", "--workers", "2", "--store-dir", str(cat.store_dir)]
        proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
        deadline = time.time() + 120
        while proc.poll() is None and len(cache.keys()) < target and time.time() < deadline:
            time.sleep(0.005)
        time.sleep(jitter)
        finished_before_kill = proc.poll() is not None
        if not finished_before_kill:
            os.killpg(proc.pid, signal.SIGKILL)
        proc.wait()
        delay = f"after {target} step(s) + {jitter * 1000:.0f} ms"
        eng = Engine(cat)
        before = eng.plan("nuclei-cells@1")
        n = sum(len(t.steps) for t in before.tasks)
        done_before = n - len(before.to_run())
        eng.run(before)  # resume
        plan = eng.plan("nuclei-cells@1")
        out, tables = _outputs(eng, plan)
        intact = all(eng.cache.verify(k) for k in eng.cache.keys())
        rows.append({"trial": trial, "kill": delay, "finished_before_kill": finished_before_kill,
                     "steps_done_at_kill": f"{done_before}/{n}",
                     "part_way": not finished_before_kill and done_before < n,
                     "identical": out == ref_out and _same_tables(tables, ref_tables), "cache_intact": intact})
        trial += 1
    t = pd.DataFrame(rows)
    res.tables["exec02_trials"] = t
    mid = int(t.part_way.sum())
    res.add("resumed runs give results identical to an uninterrupted run", t.identical.all(),
            f"{int(t.identical.sum())} of {len(t)} trials", "100%")
    res.add("no partial cache entry is ever read (every entry matches its checksums)", t.cache_intact.all(),
            f"{int(t.cache_intact.sum())} of {len(t)}", "100%")
    res.add("enough trials were killed part-way through the run", mid >= wanted,
            f"{mid} part-way in {len(t)} trials", f"{wanted}")
    return res


def exec03_executors(ctx: Context) -> Result:
    res = Result()
    outs, tables, rows = {}, {}, []
    for name in ("serial", "local", "slurm"):
        cat = _fresh(ctx, f"exec03-{name}")
        eng = Engine(cat)
        plan = eng.plan("nuclei-cells@1")
        if name == "slurm":
            if os.name != "posix":
                raise RuntimeError("the fake SLURM needs bash")
            state = ctx.scratch("fake-slurm-state")
            os.environ["FAKE_SLURM_STATE"] = str(state)
            ex = SlurmExecutor(SlurmConfig(sbatch=[sys.executable, "-m", "metaatlas.vv.fake_slurm", "sbatch"],
                                           squeue=[sys.executable, "-m", "metaatlas.vv.fake_slurm", "squeue"],
                                           poll_seconds=0.5, timeout_hours=0.2, python=sys.executable))
            run = eng.run(plan, ex)
        else:
            run = eng.run(plan, name, workers=2)
        outs[name], tables[name] = _outputs(eng, plan)
        executors = {r["executor"].split(":")[0] for r in run["results"]}
        rows.append({"executor": name, "ok": run["summary"]["ok"], "failed": run["summary"]["failed"],
                     "ran_as": ", ".join(sorted(executors))})
    t = pd.DataFrame(rows)
    res.tables["exec03_executors"] = t
    res.add("every executor runs every dataset", (t.failed == 0).all() and (t.ok == len(FITTING)).all(),
            ", ".join(f"{r['executor']}: {r['ok']} ok" for r in rows), f"{len(FITTING)} ok each")
    same = outs["serial"] == outs["local"] == outs["slurm"] and _same_tables(tables["serial"], tables["local"]) \
        and _same_tables(tables["serial"], tables["slurm"])
    res.add("serial, local and SLURM (fake) give identical outputs", same, same, True)
    res.notes.append("SLURM is exercised with a stand-in sbatch / squeue (metaatlas.vv.fake_slurm) that runs the "
                     "same job script; a run on a real cluster is part of the release checks (VV_PLAN §6).")
    return res


def _clean_results(run):
    out = []
    for r in run["results"]:
        r = {k: v for k, v in r.items() if k not in ("run_id", "started", "finished", "host", "executor")}
        r["steps"] = [{k: v for k, v in s.items() if k != "seconds"} for s in r["steps"]]
        out.append(r)
    return sorted(out, key=lambda r: r["dataset"])


def exec04_reproducible(ctx: Context) -> Result:
    res = Result()
    got = []
    for i in (1, 2):
        cat = _fresh(ctx, f"exec04-{i}")
        eng = Engine(cat)
        plan = eng.plan("nuclei-cells@1")
        run = eng.run(plan)
        outs, tables = _outputs(eng, plan)
        parquet = {d: outputs_of(Path(eng.objects(plan.spec).folder(d))).get("objects.parquet") for d in tables}
        got.append((outs, tables, parquet, _clean_results(run)))
    (o1, t1, p1, r1), (o2, t2, p2, r2) = got
    res.add("every step's outputs are byte-identical (SHA-256)", o1 == o2, f"{sum(o1[k] == o2.get(k) for k in o1)} of {len(o1)}", "100%")
    res.add("object tables are identical, down to the Parquet bytes", _same_tables(t1, t2) and p1 == p2,
            f"tables: {_same_tables(t1, t2)}; files: {p1 == p2}", "True; True")
    res.add("run results are identical apart from times and host", r1 == r2, r1 == r2, True)
    return res


REQUIRED = ("key", "run_id", "executor", "pipeline", "step", "adapter", "dataset", "channels", "roles",
            "inputs", "seed", "environment", "host", "started", "finished", "seconds", "outputs")


def exec05_provenance(ctx: Context) -> Result:
    res = Result()
    cat = _fresh(ctx, "exec05")
    eng = Engine(cat)
    plan = eng.plan("nuclei-cells@1")
    eng.run(plan)
    rows = []
    for t in plan.tasks:
        for s in t.steps:
            rec = eng.cache.record(s.key)
            missing = [f for f in REQUIRED if f not in rec or rec[f] in (None, "")]
            versions = rec["adapter"]["versions"]
            checks = {
                "fields": not missing,
                "image checksum": rec["inputs"]["image"]["sha256"] is not None,
                "tool versions": bool(versions.get("ibif-napari")) and bool(versions.get("numpy")),
                "inputs by key": rec["inputs"]["steps"] == s.deps,
                "outputs verify": eng.cache.verify(s.key),
            }
            r = reproduce(eng.cache.root, s.key)
            rows.append({"dataset": t.dataset["id"], "step": s.name, **checks, "reproduced": r["match"],
                         "missing": ", ".join(missing)})
    tb = pd.DataFrame(rows)
    res.tables["exec05_records"] = tb
    complete = tb[["fields", "image checksum", "tool versions", "inputs by key", "outputs verify"]].all(axis=1)
    res.add("every result records its inputs (with checksums), parameters, versions, host, seed and time",
            complete.all(), f"{int(complete.sum())} of {len(tb)}", "100%")
    res.add("every result is re-created exactly from its provenance record alone", tb.reproduced.all(),
            f"{int(tb.reproduced.sum())} of {len(tb)}", "100%")
    return res


CHECKS = {f.__name__: f for f in (pipe01_ibif, pipe02_vtea, pipe04_contract, pipe05_hashing, exec01_cache,
                                  exec02_resume, exec03_executors, exec04_reproducible, exec05_provenance)}
__all__ = ["CHECKS", "Cache", "base_spec", "build", "make_manifest"]
