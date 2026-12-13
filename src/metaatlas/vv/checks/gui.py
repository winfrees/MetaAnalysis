"""Checks for the M7 requirements: the GUI (VV-GUI-01 to 04).

They run the real Qt widgets offscreen (`QT_QPA_PLATFORM=offscreen` when there is no
display) on the demo store (`vv.synth.demo`, built from the run's truth), and compare what
the GUI shows with the service's own answers. VV-UX-01 (a usability study with people) is
not automated.
"""
from __future__ import annotations

import os
import subprocess
import sys
import threading
import time
from pathlib import Path

from . import Context, Result

SECTIONS_WITH_NOTES = ("atlas", "cohorts", "datasets", "genes", "analyses", "pipelines", "designer", "runs", "results", "integration",
                       "export")


def _app():
    if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from qtpy.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def setup(ctx: Context):
    """The demo store, built once per run, and a LocalService on it."""
    if "m7" in ctx.memo:
        return ctx.memo["m7"]
    from ...service import LocalService
    from ..synth.demo import build
    folder = ctx.scratch("m7-demo")
    info = build(folder, ctx.spec)
    svc = LocalService.open(info["store"])
    ctx.memo["m7"] = (folder, svc, info)
    ctx._catalogs.append(svc.catalog)
    return ctx.memo["m7"]


def _wait_jobs(svc, timeout=600):
    t0 = time.monotonic()
    while any(j["state"] == "running" for j in svc.jobs()):
        if time.monotonic() - t0 > timeout:
            return False
        time.sleep(0.2)
    return True


# ---- VV-GUI-01 --------------------------------------------------------------------------


def gui01_same_api(ctx: Context) -> Result:
    """Each section's action shows what the corresponding service call returns."""
    res = Result()
    app = _app()
    _, svc, _ = setup(ctx)
    from ...gui.panel import MetaAtlasPanel
    panel = MetaAtlasPanel(svc, "r1")
    rows = []

    def record(section, action, ok, detail=""):
        rows.append({"section": section, "action": action, "ok": bool(ok), "detail": detail})

    atlas = panel.show_section("atlas")
    app.processEvents()
    top = atlas.tree.topLevelItem(0)
    record("atlas", "tree: datasets at the atlas node", int(top.text(1)) == len(svc.datasets(release="r1")),
           f"{top.text(1)} vs {len(svc.datasets(release='r1'))}")
    atlas.modality.set_checked(["snrnaseq"])
    app.processEvents()
    want = len(svc.datasets(where='modality == "snrnaseq"', release="r1"))
    record("atlas", "filter by modality", int(atlas.tree.topLevelItem(0).text(1)) == want, f"{want}")
    cov = svc.coverage(release="r1")
    shown = atlas.plot.spec["data"]["values"]
    record("atlas", "coverage grid", shown == [r for r in cov if r["modality"] == "snrnaseq"], f"{len(shown)} cells")

    coh = panel.show_section("cohorts")
    record("cohorts", "cohort list", coh.table.rows == svc.cohorts(release="r1"))
    coh.cid.setText("OLDER")
    coh.query.setText('age_band in ["60-69", "70-79", "80-89", "90+"]')
    coh._preview()
    want = svc.cohort_preview({"query": coh.query.text(), "donors": [], "release": "r1"})
    record("cohorts", "preview members", coh.vm.preview_result == want, f"{want['size']} donors")
    record("cohorts", "balance of compared cohorts",
           {k: v for k, v in coh.vm.balance.items() if "draft" not in k} ==
           svc.cohort_balance(cohort=coh.compare.checked(), release="r1"))

    ds = panel.show_section("datasets")
    ds.where.setText('modality == "multiplex-if"')
    ds._search()
    want = svc.datasets(where='modality == "multiplex-if"', release="r1")
    record("datasets", "search", [r["id"] for r in ds.table.rows] == [r["id"] for r in want], f"{len(want)} rows")
    ds.table.selectRow(0)
    app.processEvents()
    d = svc.dataset(want[0]["id"], release="r1")
    record("datasets", "open a dataset", ds.vm.current == d and ds.channels.rows == d["channels"])

    pp = panel.show_section("pipelines")
    record("pipelines", "registry", pp.table.rows == svc.pipelines())
    pp.table.selectRow(1)
    app.processEvents()
    record("pipelines", "a version's spec", pp.vm.current == svc.pipeline(f"{pp.table.rows[1]['name']}@{pp.table.rows[1]['version']}"))

    des = panel.show_section("designer")
    from ..synth.demo import EXPERIMENT
    des.load_spec(EXPERIMENT)
    des._plan()
    want = svc.experiment_plan(des.vm.clean())
    record("designer", "plan", des.vm.plan == want and des.plan_datasets.rows == want["datasets"])

    rs = panel.show_section("results")
    e = svc.experiments()[0]
    rs.vm.open(e["experiment"], e["run_id"])
    app.processEvents()
    want = svc.experiment_results(e["experiment"], e["run_id"])
    record("results", "tests table", rs.tests.rows == want["results"], f"{len(want['results'])} tests")

    it = panel.show_section("integration")
    r = svc.integrations()[0]
    it.vm.open(r["integration"], r["run_id"])
    app.processEvents()
    want = svc.integration_results(r["integration"], r["run_id"])
    record("integration", "donor × modality table", it.table.rows == want["donor_table"])
    record("integration", "labels to map", [x["label"] for x in it.labels.rows] ==
           [x["label"] for x in svc.integration_labels(release="r1")])

    runs = panel.show_section("runs")
    record("runs", "runs and jobs", runs.runs.rows == svc.runs() and runs.jobs.rows == svc.jobs())
    runs.timer.stop()
    import pandas as pd
    t = pd.DataFrame(rows)
    res.tables["gui01_actions"] = t
    res.add("every GUI action shows what the corresponding service call returns", t["ok"].all(),
            f"{int(t['ok'].sum())} of {len(t)} actions" + ("; failed: " + ", ".join(t.loc[~t.ok, "action"]) if not t.ok.all() else ""),
            "all")
    res.add("every section was exercised", set(t["section"]) >= {"atlas", "cohorts", "datasets", "pipelines", "designer",
                                                                  "results", "integration", "runs"},
            sorted(set(t["section"])), "8 sections (export: VV-GUI-03, J7)")
    panel.close()
    return res


# ---- VV-GUI-02 --------------------------------------------------------------------------


class _FakeLayer:
    def __init__(self, name, data, kw):
        self.name, self.data, self.kw = name, data, kw


class _FakeViewer:
    """Records what the napari bridge adds (napari itself is not needed for the check)."""

    def __init__(self):
        self.layers = []

    def add_points(self, data, name, **kw):
        ly = _FakeLayer(name, data, kw)
        self.layers.append(ly)
        return ly

    def open(self, path, name=None):
        ly = _FakeLayer(name or path, None, {"path": path})
        self.layers.append(ly)
        return [ly]


def gui02_drilldown(ctx: Context) -> Result:
    res = Result()
    app = _app()
    _, svc, _ = setup(ctx)
    from ...gui.panel import MetaAtlasPanel
    from ...objects import ObjectStore
    viewer = _FakeViewer()
    panel = MetaAtlasPanel(svc, "r1", napari_viewer=viewer)
    e = svc.experiments()[0]
    rs = panel.show_section("results", experiment=e["experiment"], run=e["run_id"])
    app.processEvents()
    # click every bar of the composition plot (each is one donor × cell type)
    hits = rs.comp.drawn.hits
    wrong, clicked = [], 0
    run = svc.experiment_results(e["experiment"], e["run_id"])
    for artist, rows_ in hits[: min(len(hits), 60)]:
        row = rows_[0]
        rs.comp._pick(type("Ev", (), {"artist": artist, "ind": [0]})())
        clicked += 1
        want = sorted(d["id"] for d in run["datasets"] if d["unit"] == row["unit"] and d["selected"])
        got = sorted(r["id"] for r in rs.drill.rows)
        if got != want:
            wrong.append(row["unit"])
    res.add("clicking a donor's point lists exactly that donor's datasets in the run", not wrong and clicked > 0,
            f"{clicked - len(wrong)} of {clicked} clicks" + (f"; wrong: {wrong[:5]}" if wrong else ""), "all")
    # double-click a dataset: the Datasets section opens it
    first = rs.drill.rows[0]
    rs.drill.row_activated.emit(first)
    app.processEvents()
    ds = panel.pages["datasets"]
    res.add("double-clicking a dataset opens it in Datasets", panel.current_section() == "datasets" and
            ds.vm.current and ds.vm.current["id"] == first["id"],
            f"{panel.current_section()}: {(ds.vm.current or {}).get('id')}", first["id"])
    # Open in IBIF napari: the objects at the dataset's voxel size, coloured by cell type
    ds._napari()
    objects = ObjectStore.of(svc.catalog).read(first["id"])
    pts = [ly for ly in viewer.layers if ly.name.endswith("objects")]
    rec = ds.vm.current["record"]
    ok = bool(pts) and len(pts[-1].data) == len(objects)
    if ok:
        k = pts[-1].kw
        types = list(k["properties"]["cell_type"])
        ok = types == list(objects["cell_type"].fillna("(none)").astype(str))
        scale = k["scale"]
        want_scale = tuple(v for v in (rec.get("voxel_z_um"), rec.get("voxel_y_um"), rec.get("voxel_x_um"))
                           if v is not None and v == v)
        ok = ok and tuple(round(s, 9) for s in scale[-len(want_scale):]) == tuple(round(v, 9) for v in want_scale)
    res.add("Open in IBIF napari shows the dataset's objects with their cell types, at the right voxel size", ok,
            f"{len(pts[-1].data) if pts else 0} points, scale {pts[-1].kw['scale'] if pts else None}",
            f"{len(objects)} objects, voxel {rec.get('voxel_y_um')} µm")
    # coverage grid: clicking a donor filters the tree to that donor
    atlas = panel.show_section("atlas")
    app.processEvents()
    artist, rows_ = atlas.plot.drawn.hits[0]
    i = next(i for i, r in enumerate(rows_) if r["state"] == "present")
    atlas.plot._pick(type("Ev", (), {"artist": artist, "ind": [i]})())
    app.processEvents()
    donor = rows_[i]["donor"]
    want = len(svc.datasets(where=f'donor == "{donor}"', release="r1"))
    got = int(atlas.tree.topLevelItem(0).text(1))
    res.add("clicking a donor on the coverage grid shows that donor's datasets in the tree", got == want,
            f"{got} datasets for {donor}", f"{want}")
    panel.pages["runs"].timer.stop()
    panel.close()
    return res


# ---- VV-GUI-03 --------------------------------------------------------------------------


def gui03_journeys(ctx: Context) -> Result:
    """J1 to J7 (PLAN §2) scripted through the GUI on the demo store."""
    import yaml
    res = Result()
    app = _app()
    folder, svc, info = setup(ctx)
    from ...gui.panel import MetaAtlasPanel
    panel = MetaAtlasPanel(svc, "r1", napari_viewer=_FakeViewer())
    out = {}
    # J1 Explore: browse the atlas, find the donors missing a modality
    atlas = panel.show_section("atlas")
    missing = [r for r in atlas.vm.coverage_rows if r["state"] == "missing"]
    out["J1 explore the atlas and its coverage"] = bool(atlas.vm.nodes()) and len(missing) > 0
    # J2 Build a cohort and check its balance
    coh = panel.show_section("cohorts")
    coh.cid.setText("FEMALE")
    coh.query.setText('sex == "female"')
    coh._preview()
    out["J2 build a cohort, compare balance"] = coh.vm.preview_result["size"] > 0 and len(coh.vm.balance_specs()) == 3
    # J3 Import a pipeline (a vtea-core protocol)
    pp = panel.show_section("pipelines")
    proto = Path(ctx.scratch("m7-proto")) / "kidney-cells.vtea.json"
    proto.write_text('{"version": 1, "steps": [{"op": "threshold", "channel": "DAPI"}], "created": "today"}',
                     encoding="utf-8")
    pp.import_path(proto)
    out["J3 import a pipeline"] = any(r["name"] == "kidney-cells" for r in pp.vm.rows)
    # J4 Design and run an experiment
    des = panel.show_section("designer")
    from ..synth.demo import EXPERIMENT
    spec = dict(EXPERIMENT, name="journey-j4")
    des.load_spec(spec)
    des._run()
    _wait_jobs(svc)
    job = svc.job(des.vm.job["id"]) if des.vm.job else {"state": "none"}
    out["J4 design and run an experiment"] = job["state"] == "done" and panel.current_section() == "runs"
    # J5 Inspect: from the forest plot to a donor's datasets, and open one
    rs = panel.show_section("results", experiment="journey-j4", run=svc.experiments("journey-j4")[-1]["run_id"])
    app.processEvents()
    artist, rows_ = rs.comp.drawn.hits[0]
    rs.comp._pick(type("Ev", (), {"artist": artist, "ind": [0]})())
    first = rs.drill.rows[0] if rs.drill.rows else None
    if first:
        rs.drill.row_activated.emit(first)
    out["J5 inspect a donor and open its dataset"] = bool(first) and panel.current_section() == "datasets"
    # J6 Integrate: map a label, run, concordance plots
    it = panel.show_section("integration")
    from ..synth.demo import INTEGRATION
    it.vm.set_hierarchy(INTEGRATION["hierarchy"])
    it.vm.map_label("anndata:cell_type", "Unknown", None, "not annotated")
    job = it.vm.run({**INTEGRATION, "name": "journey-j6", "plugins": []})
    _wait_jobs(svc)
    r = [x for x in svc.integrations("journey-j6")][-1]
    it.vm.open(r["integration"], r["run_id"])
    app.processEvents()
    sc, ba = it.vm.concordance_specs("Podocyte", 2)
    out["J6 integrate imaging and snRNA-seq"] = svc.job(job["id"])["state"] == "done" and len(sc["data"]["values"]) > 0 \
        and r["unmapped_objects"] > 0
    # J7 Publish: figures, the spec, the report and an RO-Crate
    ex = panel.show_section("export")
    exp_dir = ctx.scratch("m7-export")
    files = []
    for name in list(panel.ctx.plots)[:3]:
        ex.plots.setCurrentText(name)
        files.append(ex.save_figure(exp_dir / f"{name.replace(' ', '_').replace(':', '')}.svg"))
    run = svc.experiments("journey-j4")[-1]
    crate = ex.vm.crate(run["folder"], exp_dir / "crate")
    meta = yaml.safe_load((crate / "ro-crate-metadata.json").read_text(encoding="utf-8"))
    out["J7 export figures and an RO-Crate"] = all(f.exists() and f.stat().st_size > 1000 for f in files) and \
        any(g.get("@id") == "stats/results.csv" for g in meta["@graph"])
    panel.pages["runs"].timer.stop()
    panel.close()
    import pandas as pd
    t = pd.DataFrame([{"journey": k, "ok": bool(v)} for k, v in out.items()])
    res.tables["gui03_journeys"] = t
    res.add("journeys J1 to J7 complete with the expected outputs", t["ok"].all(),
            f"{int(t.ok.sum())} of {len(t)}" + ("; failed: " + ", ".join(t.loc[~t.ok, "journey"]) if not t.ok.all() else ""),
            "7 of 7")
    return res


# ---- VV-GUI-04 --------------------------------------------------------------------------


def gui04_web_path(ctx: Context) -> Result:
    res = Result()
    from fastapi.testclient import TestClient

    from ...gui import plotspec
    from ...server import create_app
    from ...service import ENDPOINTS
    from ...service.contract import cases, check, missing
    from ...service.rest import RestService
    _, svc, _ = setup(ctx)
    # view-models, plot specs and the matplotlib renderer import no Qt
    code = ("import sys; import metaatlas.gui.viewmodels, metaatlas.gui.plotspec, metaatlas.gui.mplrender, "
            "metaatlas.service, metaatlas.service.rest; "
            "bad=[m for m in sys.modules if m.split('.')[0] in ('PySide6','PyQt5','PyQt6','PySide2','qtpy')]; "
            "print(','.join(bad)); sys.exit(1 if bad else 0)")
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    res.add("view-models, plot specifications and the service import no Qt module", p.returncode == 0,
            p.stdout.strip() or "none", "none")
    # every endpoint: in the OpenAPI schema, with contract cases equal in-process and over REST
    app = create_app(svc)
    paths = app.openapi()["paths"]
    absent = [e.path for e in ENDPOINTS.values() if e.path not in paths or e.method.lower() not in paths[e.path]]
    res.add("every endpoint is in the OpenAPI schema", not absent, ", ".join(absent) or f"{len(ENDPOINTS)} endpoints",
            "all")
    cs = cases(svc)
    res.add("every endpoint has a contract test", not missing(cs), ", ".join(missing(cs)) or f"{len(cs)} cases", "all")
    rows = check(svc, RestService(client=TestClient(app)), cs)
    bad = [f"{r['endpoint']} ({r['mode']})" for r in rows if not r["ok"]]
    res.add("each action gives identical results in-process and through the REST API", not bad,
            f"{len(rows) - len(bad)} of {len(rows)} cases" + (f"; differ: {', '.join(bad)}" if bad else ""), "all")
    import pandas as pd
    res.tables["gui04_contract"] = pd.DataFrame(rows)
    # a real local server on a socket
    import socket

    import uvicorn
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    server = uvicorn.Server(uvicorn.Config(app, host="127.0.0.1", port=port, log_level="warning"))
    th = threading.Thread(target=server.run, daemon=True)
    th.start()
    t0 = time.monotonic()
    while not server.started and time.monotonic() - t0 < 30:
        time.sleep(0.05)
    try:
        remote = RestService(f"http://127.0.0.1:{port}")
        same = [n for n, kw, m in cs if m == "equal" and not n.startswith("job")]
        diff = [n for n in same if getattr(remote, n)(**dict(next(k for nn, k, mm in cs if nn == n and mm == "equal")))
                != getattr(svc, n)(**dict(next(k for nn, k, mm in cs if nn == n and mm == "equal")))]
        remote.close()
    finally:
        server.should_exit = True
        th.join(10)
    res.add("the desktop service works against a local server (metaatlas serve)", not diff,
            f"{len(same) - len(diff)} of {len(same)} endpoints" + (f"; differ: {diff}" if diff else ""), "all")
    # every plot the GUI shows is built from a valid plot specification
    qapp = _app()
    from ...gui.panel import SECTIONS, MetaAtlasPanel
    panel = MetaAtlasPanel(svc, "r1")
    for s in SECTIONS:
        kw = {}
        if s.key == "results":
            e = svc.experiments()[0]
            kw = {"experiment": e["experiment"], "run": e["run_id"]}
        page = panel.show_section(s.key, **kw)
        if s.key == "integration":
            r = svc.integrations()[0]
            page.vm.open(r["integration"], r["run_id"])
        qapp.processEvents()
    panel.pages["runs"].timer.stop()
    from ...gui.widgets import PlotView
    views = panel.findChildren(PlotView)
    drawn = [v for v in views if v.spec is not None]
    invalid = [v.spec.get("title") for v in drawn if plotspec.problems(v.spec)]
    res.add("every plot is drawn from a valid plot specification (Vega-Lite subset)", drawn and not invalid,
            f"{len(drawn)} plots" + (f"; invalid: {invalid}" if invalid else ""), "all valid")
    panel.close()
    # every finished section has its web-readiness note
    notes = Path(__file__).resolve().parents[2] / "gui" / "web"
    absent = [s for s in SECTIONS_WITH_NOTES if not (notes / f"{s}.md").exists()]
    res.add("every finished section has its web-readiness note", not absent, ", ".join(absent) or f"{len(SECTIONS_WITH_NOTES)} notes", "all")
    return res


CHECKS = {f.__name__: f for f in (gui01_same_api, gui02_drilldown, gui03_journeys, gui04_web_path)}
