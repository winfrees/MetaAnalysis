"""M7: the service and its REST twin, plot specifications, view-models, and the Qt GUI
(offscreen) on the demo store."""
import os
import subprocess
import sys

import pytest

pytest.importorskip("anndata")

from metaatlas.gui import plotspec as ps  # noqa: E402
from metaatlas.gui import viewmodels as vm  # noqa: E402
from metaatlas.service import ENDPOINTS, LocalService, ServiceError, jsonable  # noqa: E402


@pytest.fixture(scope="session")
def demo(tmp_path_factory):
    from metaatlas.vv.synth.demo import build
    folder = tmp_path_factory.mktemp("demo")
    info = build(folder)
    svc = LocalService.open(info["store"])
    yield svc
    svc.close()


def test_jsonable():
    import numpy as np
    import pandas as pd
    out = jsonable({"a": np.float64("nan"), "b": np.int64(3), "c": pd.DataFrame({"x": [1.5, None]}),
                    "d": pd.Timestamp("2026-01-02T03:04:05")})
    assert out == {"a": None, "b": 3, "c": [{"x": 1.5}, {"x": None}], "d": "2026-01-02T03:04:05"}


def test_plot_specs_validate():
    rows = [{"cell_type": "A", "estimate": 0.2, "ci_low": 0.1, "ci_high": 0.3, "q": 0.01, "significant": True}]
    s = ps.forest(rows)
    assert ps.problems(s) == [] and s["usermeta"]["select"]["field"] == "cell_type"
    assert ps.problems({"data": {"values": rows}, "mark": "pie", "encoding": {"x": ps.q("estimate")}})
    assert "field 'nope' is not in the data" in "; ".join(ps.problems(
        {"data": {"values": rows}, "mark": "point", "encoding": {"x": ps.q("nope")}}))
    with pytest.raises(ps.SpecError):
        ps.validate({"data": {"values": rows}, "mark": "bar"})


def test_render_and_pick(tmp_path):
    from matplotlib.figure import Figure

    from metaatlas.gui.mplrender import draw, save
    rows = [{"donor": "D1", "modality": "a", "state": "present", "datasets": 1, "passed": 1},
            {"donor": "D2", "modality": "a", "state": "missing", "datasets": 0, "passed": 0}]
    spec = ps.coverage_grid(rows)
    d = draw(spec, Figure())
    coll, hit_rows = d.hits[0]
    assert d.row(coll, 1)["donor"] == "D2" and d.select["kind"] == "donor"
    for suffix in (".svg", ".png", ".pdf"):
        assert save(spec, tmp_path / f"f{suffix}").stat().st_size > 500


@pytest.mark.req("VV-GUI-04")
def test_service_contract(demo):
    fastapi = pytest.importorskip("fastapi")  # noqa: F841
    from fastapi.testclient import TestClient

    from metaatlas.server import create_app
    from metaatlas.service.contract import cases, check, missing
    from metaatlas.service.rest import RestService
    app = create_app(demo)
    assert {e.path for e in ENDPOINTS.values()} <= set(app.openapi()["paths"])
    cs = cases(demo)
    assert missing(cs) == []
    rows = check(demo, RestService(client=TestClient(app)), cs)
    assert [r for r in rows if not r["ok"]] == []


def test_service_errors(demo):
    with pytest.raises(ServiceError) as e:
        demo.dataset("nope")
    assert e.value.status == 404
    with pytest.raises(ServiceError):
        demo.datasets(where="modality ==")


@pytest.mark.req("VV-GUI-04")
def test_viewmodels_do_not_import_qt():
    code = ("import sys, metaatlas.gui.viewmodels, metaatlas.gui.plotspec, metaatlas.gui.mplrender, metaatlas.service; "
            "sys.exit(any(m.split('.')[0] in ('PySide6','PyQt5','PyQt6','qtpy') for m in sys.modules))")
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0


def test_viewmodels(demo, tmp_path):
    a = vm.AtlasVM(demo)
    seen = []
    a.subscribe(seen.append)
    a.load("r1")
    assert a.nodes()[0]["count"] == len(demo.datasets(release="r1")) and "tree" in seen
    a.set_filter(modality=["snrnaseq"], qc=["passed"])
    assert all(d["modality"] == "snrnaseq" and d["qc"] == "passed" for d in a.datasets())
    with pytest.raises(KeyError):
        a.set_filter(colour="red")
    c = vm.CohortsVM(demo)
    c.load("r1")
    c.set_draft(id="X", donors=["D0001", "D0002"])
    assert c.preview()["size"] == 2 and c.manifest_row() == "X,,D0001;D0002,"
    c.set_draft(query="sex ==")
    assert c.preview() is None and "query" in c.error
    d = vm.DesignerVM(demo)
    assert d.problems()                       # nothing filled in yet
    from metaatlas.vv.synth.demo import EXPERIMENT
    d.load_yaml(__import__("yaml").safe_dump(EXPERIMENT))
    assert d.problems() == [] and d.make_plan()["design"]
    p = vm.PipelinesVM(demo)
    p.load()
    proto = tmp_path / "my protocol.vtea.json"
    proto.write_text('{"steps": [], "created": "now"}', encoding="utf-8")
    rec = p.import_file(proto)
    assert rec["new"] and rec["ref"] == "my-protocol@1" and p.import_file(proto)["new"] is False
    i = vm.IntegrationVM(demo)
    i.load("r1")
    i.set_hierarchy({"nodes": [{"name": "Cell", "cl": "CL:0000000"}], "mappings": []})
    i.add_node("Macrophage", "CL:0000235", "Cell")
    i.map_label("anndata:cell_type", "MAC", "Macrophage")
    i.map_label("anndata:cell_type", "Doublet", None, "artefact")
    t = {r["label"]: r for r in i.label_table()}
    assert t["MAC"]["status"] == "mapped" and t["Doublet"]["status"] == "unmapped (reason)" and i.check_result["ok"]
    i.add_node("Bad", "CL:9999999")
    assert i.check_result["ok"] is False
    assert i.lookup("podocyte")[0]["id"] == "CL:0000653"


@pytest.fixture
def qt_panel(demo, qtbot):
    pytest.importorskip("PySide6")
    from metaatlas.gui.panel import MetaAtlasPanel
    p = MetaAtlasPanel(demo, "r1")
    qtbot.addWidget(p)
    yield p
    p.pages["runs"].timer.stop()


@pytest.mark.req("VV-GUI-01")
def test_panel_sections(qt_panel, demo):
    from metaatlas.gui.panel import SECTIONS
    for s in SECTIONS:
        page = qt_panel.show_section(s.key)
        assert qt_panel.current_section() == s.key and qt_panel.title.text() == s.title
        assert qt_panel.buttons[s.key].toolTip().startswith(f"<b>{s.title}</b>")
        assert page.status_line.styleSheet() == "" or "c0392b" not in page.status_line.styleSheet()
    with pytest.raises(ValueError):
        qt_panel.show_section("nope")
    assert qt_panel.show_guide().browser.toPlainText()


@pytest.mark.req("VV-GUI-02")
def test_results_drill_down_to_dataset(qt_panel, demo):
    e = demo.experiments()[0]
    rs = qt_panel.show_section("results", experiment=e["experiment"], run=e["run_id"])
    artist, rows = rs.comp.drawn.hits[0]
    rs.comp._pick(type("Ev", (), {"artist": artist, "ind": [0]})())
    assert rs.drill.rows and all(r["unit"] == rows[0]["unit"] for r in rs.drill.rows)
    rs.drill.row_activated.emit(rs.drill.rows[0])
    assert qt_panel.current_section() == "datasets"


def test_export_and_designer_run(qt_panel, demo, tmp_path):
    qt_panel.show_section("atlas")
    ex = qt_panel.show_section("export")
    assert "Coverage grid" in qt_panel.ctx.plots
    ex.plots.setCurrentText("Coverage grid")
    assert ex.save_figure(tmp_path / "cov.svg").read_text(encoding="utf-8").startswith("<?xml")
    from metaatlas.vv.synth.demo import EXPERIMENT
    des = qt_panel.show_section("designer")
    des.load_spec({**EXPERIMENT, "name": "gui-run", "design": {**EXPERIMENT["design"], "outcomes": [{"composition": {}}]}})
    des._run()
    assert qt_panel.current_section() == "runs"
    job = demo.wait(des.vm.job["id"], timeout=300)
    assert job["state"] == "done", job.get("error")


@pytest.mark.skipif(os.name == "nt", reason="binds a local port")
def test_local_server(demo):
    pytest.importorskip("uvicorn")
    import socket
    import threading
    import time

    import uvicorn

    from metaatlas.server import create_app
    from metaatlas.service.rest import RestService
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    server = uvicorn.Server(uvicorn.Config(create_app(demo), host="127.0.0.1", port=port, log_level="warning"))
    th = threading.Thread(target=server.run, daemon=True)
    th.start()
    for _ in range(200):
        if server.started:
            break
        time.sleep(0.05)
    try:
        r = RestService(f"http://127.0.0.1:{port}")
        assert r.coverage(release="r1") == demo.coverage(release="r1")
        assert r.datasets(cohort=["AKI", "CKD"]) == demo.datasets(cohort=["AKI", "CKD"])
    finally:
        server.should_exit = True
        th.join(10)


# ---- Xenium views (E1.8) -----------------------------------------------------------------------


def _xenium(demo):
    return [d["id"] for d in demo.datasets() if d["modality"] == "xenium"]


@pytest.mark.req("VV-XEN-12")
def test_xenium_endpoints(demo):
    from metaatlas.objects import ObjectStore
    x = _xenium(demo)
    assert len(x) >= 2
    q = demo.dataset_qc(x[0])
    assert q["qc"] in ("passed", "failed") and {m["metric"] for m in q["metrics"]} >= {"cells", "median_gene_fdr"}
    assert q["summary"]["cells"] == next(m["value"] for m in q["metrics"] if m["metric"] == "cells")
    g = demo.dataset_genes(x[0], q="lrp")
    assert g["genes"][0] == "LRP2" and g["total"] >= 300
    obj = ObjectStore.of(demo.catalog).read(x[0])
    sp = demo.dataset_spatial(x[0])
    assert sp["mode"] == "points" and len(sp["rows"]) == len(obj) and sp["kind"] == "nominal"
    assert ps.problems(sp["spec"]) == [] and sp["spec"]["encoding"]["y"]["scale"]["reverse"] is True
    b = demo.dataset_spatial(x[0], color="gene:LRP2", max_points=10, bins=6)
    assert b["mode"].startswith("bins") and sum(r["cells"] for r in b["rows"]) == len(obj) and b["kind"] == "quantitative"
    with pytest.raises(ServiceError) as e:
        demo.dataset_spatial(x[0], color="gene:NOT-A-GENE")
    assert e.value.status == 404 and "panel" in str(e.value)
    with pytest.raises(ServiceError):
        demo.dataset_spatial(x[0], color="no such column")
    other = next(d["id"] for d in demo.datasets() if d["modality"] == "multiplex-if")
    for call in (demo.dataset_qc, demo.dataset_genes):
        with pytest.raises(ServiceError):
            call(other)
    for name in ("dataset_qc", "dataset_genes", "dataset_spatial"):
        assert ENDPOINTS[name].section == "datasets"


def test_xenium_viewmodel(demo):
    d = vm.DatasetsVM(demo)
    seen = []
    d.subscribe(seen.append)
    d.search(release="r1")
    x = _xenium(demo)
    d.open(x[0])
    assert d.is_xenium and d.qc and d.spatial["color"] == "cell_type"
    assert {"current", "qc", "spatial"} <= set(seen)
    assert "LRP2" in d.find_genes("LR")
    d.colour_by("gene:LRP2")
    assert d.spatial["kind"] == "quantitative" and d.error is None
    d.colour_by("gene:NOT-A-GENE")
    assert d.error and "panel" in d.error
    d.open(next(r["id"] for r in d.rows if r["modality"] == "multiplex-if"))
    assert not d.is_xenium and d.qc is None and d.spatial is None and d.find_genes("LR") == []


def test_xenium_tabs(demo, qtbot):
    pytest.importorskip("PySide6")
    from metaatlas.gui.sections import AppContext, DatasetsSection
    sec = DatasetsSection(AppContext(demo, release="r1"))
    qtbot.addWidget(sec)
    sec.activate()
    x = _xenium(demo)
    sec.vm.open(x[0])
    assert sec.tabs.isTabEnabled(sec._qc_index) and sec.tabs.isTabEnabled(sec._space_index)
    assert sec.qc_table.rowCount() == len(sec.vm.qc["metrics"]) and "QC" in sec.qc_state.text()
    assert sec.spatial_plot.spec["encoding"]["color"]["type"] == "nominal"
    sec._colour_gene("LRP2")
    assert sec.spatial_plot.spec["encoding"]["color"]["type"] == "quantitative"
    assert "gene:LRP2" in sec.spatial_note.text()
    sec.vm.open(next(r["id"] for r in sec.vm.rows if r["modality"] == "multiplex-if"))
    assert not sec.tabs.isTabEnabled(sec._qc_index) and not sec.tabs.isTabEnabled(sec._space_index)


# ---- single-cell views (E2) ---------------------------------------------------------------------


def _snrna(demo):
    return [d["id"] for d in demo.datasets() if d["modality"] == "snrnaseq" and not d["id"].endswith("-s5")]   # S3


@pytest.mark.req("VV-VIZ-01", "VV-VIZ-02")
def test_single_cell_endpoints(demo):
    sn = _snrna(demo)
    e = demo.dataset_embedding(sn[0])
    assert e["mode"] == "points" and set(e["bases"]) == {"umap", "pca"} and ps.problems(e["spec"]) == []
    b = demo.dataset_embedding(sn[0], color="gene:LRP2", max_points=100, bins=12)
    assert b["mode"].startswith("bins") and sum(r["cells"] for r in b["rows"]) == e["cells"]
    r = b["rows"][0]
    cells = demo.dataset_bin(sn[0], view="umap", ix=r["ix"], iy=r["iy"], bins=12, limit=10000)
    assert cells["cells"] == r["cells"] == len(cells["rows"])
    with pytest.raises(ServiceError):
        demo.dataset_embedding(sn[0], basis="tsne")
    g = demo.genes("LRP")
    assert g[0]["symbol"] == "LRP2" and g[0]["datasets"] > 0        # measured genes first
    sel = {"release": "r1", "modality": ["snrnaseq"], "cohorts": ["REF", "AKI"]}
    dp = demo.dotplot({**sel, "genes": ["LRP2", "CD68"]})
    rows = {(x["gene"], x["type"]): x for x in dp["rows"]}
    assert rows[("LRP2", "PT-S1")]["fraction"] > 0.9 > rows[("LRP2", "MAC")]["fraction"]
    assert max(x["scaled"] for x in dp["rows"] if x["gene"] == "LRP2") == 1.0 and rows[("LRP2", "PT-S1")]["scaled"] > 0.9
    assert ps.problems(dp["spec"]) == []
    integ = demo.integrations()[0]
    dpa = demo.dotplot({**sel, "genes": ["LRP2"], "integration": {"name": integ["integration"], "run": integ["run_id"]},
                        "depth": 2})
    assert {"PT", "Macrophage"} <= {x["type"] for x in dpa["rows"]}
    hm = demo.heatmap({**sel, "genes": ["LRP2", "CD68"], "type": "PT-S1"})
    assert {x["gene"] for x in hm["rows"]} == {"LRP2", "CD68"} and ps.problems(hm["spec"]) == []
    v = demo.violin({**sel, "gene": "LRP2", "types": ["PT-S1"], "contrast": ["AKI", "REF"]})
    assert {b["group"] for b in v["boxes"]} == {"REF", "AKI"} and v["tests"] and v["tests"][0]["model"] == "pseudobulk-voom"
    assert len(v["donors"]) == len({d["donor"] for d in v["donors"]}) and ps.problems(v["spec"]) == []
    with pytest.raises(ServiceError):
        demo.violin({**sel, "gene": "NOT-A-GENE"})
    with pytest.raises(ServiceError):
        demo.dotplot({**sel})
    q = demo.dataset_qc(sn[0])
    assert {d["metric"] for d in q["distributions"]} >= {"total_counts", "doublet_score"} and q["qc"] is None
    for name in ("dataset_embedding", "dataset_bin"):
        assert ENDPOINTS[name].section == "datasets"
    for name in ("genes", "dotplot", "heatmap", "violin", "region_summary"):
        assert ENDPOINTS[name].section == "genes"


def test_genes_viewmodel(demo):
    g = vm.GenesVM(demo)
    g.release, g.cohorts = "r1", ["REF", "AKI"]
    assert "LRP2" in g.search("LRP")
    assert g.dotplot(["LRP2", "CD68"])["rows"] and g.kind == "dotplot"
    assert g.heatmap(["LRP2"], "PT-S1")["rows"]
    r = g.violin("LRP2", ("AKI", "REF"))
    assert r["tests"] and g.error is None
    g.violin("NOT-A-GENE")
    assert g.error
    r = g.region_summary(gene="LRP2")
    assert g.error is None and r["rows"] and all(x["region"].startswith("UBERON:") for x in r["rows"])
    assert all(x["group"] in ("REF", "AKI") for x in r["rows"])
    g.modality = ["visium"]
    r = g.region_summary(result="synthetic@noisy", type_="Podocyte")
    assert g.error is None and all(0 <= x["value"] <= 1 for x in r["rows"])
    g.region_summary(type_="PT")
    assert g.error


def test_single_cell_tabs_and_genes_section(demo, qtbot):
    pytest.importorskip("PySide6")
    from metaatlas.gui.sections import AppContext, DatasetsSection, GenesSection
    sec = DatasetsSection(AppContext(demo, release="r1"))
    qtbot.addWidget(sec)
    sec.activate()
    sec.vm.open(_snrna(demo)[0])
    assert sec.tabs.isTabEnabled(sec._emb_index) and sec.tabs.isTabEnabled(sec._qc_index)
    assert not sec.tabs.isTabEnabled(sec._space_index)
    assert sec.emb_plot.spec and sec.basis.count() == 2 and sec.qc_plot.spec
    sec.vm.show_embedding(color="gene:LRP2", max_points=50)
    row = next(r for r in sec.vm.embedding["rows"])
    sec._emb_picked(row, {"field": "ix"})
    assert sec.emb_cells.rowCount() >= 1
    gs = GenesSection(AppContext(demo, release="r1"))
    qtbot.addWidget(gs)
    gs.activate()
    assert gs.cohorts.count() >= 2 and gs.integration.count() >= 2
    gs.genes.setText("LRP2, CD68")
    gs._dot()
    assert gs.plot.spec and gs.vm.kind == "dotplot"
    gs._violin()
    assert gs.vm.kind == "violin" and gs.plot.spec
    gs._regions()
    assert gs.vm.kind == "region summary" and gs.plot.spec and gs.vm.error is None


# ---- neighbourhoods (E3.8) ---------------------------------------------------------------------


def _niche_run(demo):
    r = next(r for r in demo.integrations() if r["integration"] == "niches-imaging-visium")
    return r


@pytest.mark.req("VV-NBH-09")
def test_niche_endpoint(demo):
    r = _niche_run(demo)
    d = demo.integration_niches(r["integration"], r["run_id"])
    assert set(d["modalities"]) == {"if2d", "visium", "visium:corrected"} and d["factors"]
    assert d["definition"]["names"] and all(not ps.problems(s) for s in d["specs"].values())
    vis = next(x["dataset"] for x in d["datasets"] if x["modality"] == "visium")
    m = demo.integration_niches(r["integration"], r["run_id"], modality="visium:corrected", dataset=vis)
    assert m["modality"] == "visium:corrected" and m["map"]["rows"] and not ps.problems(m["map_spec"])
    with pytest.raises(ServiceError) as e:
        demo.integration_niches(r["integration"], r["run_id"], modality="nope")
    assert e.value.status == 400
    other = next(x for x in demo.integrations() if x["integration"] != r["integration"])
    with pytest.raises(ServiceError) as e:
        demo.integration_niches(other["integration"], other["run_id"])
    assert e.value.status == 404


def test_niche_viewmodel(demo):
    r = _niche_run(demo)
    v = vm.IntegrationVM(demo)
    d = v.niches(r["integration"], r["run_id"], modality="visium")
    c = d["concordance"][0]
    sc, ba = v.niche_concordance_specs(c["niche"], c["a"], c["b"])
    assert not ps.problems(sc) and not ps.problems(ba) and sc["data"]["values"]
    donor = next(x["donor"] for x in d["datasets"] if x["modality"] == "visium")
    assert v.dataset_of(donor, "visium:corrected").endswith("-visium")
    with pytest.raises(ValueError):
        v.niche_concordance_specs("no-such-niche")


def test_niche_tab(demo, qtbot):
    pytest.importorskip("PySide6")
    from metaatlas.gui.sections import AppContext, IntegrationSection
    sec = IntegrationSection(AppContext(demo, release="r1"))
    qtbot.addWidget(sec)
    sec.activate()
    r = _niche_run(demo)
    sec._open_run(r)
    assert sec.niche_tab.isEnabled() and sec.niche_mod.count() == 3 and sec.niche_pick.count() >= 2
    assert sec.niche_comp.spec and sec.niche_abund.spec and sec.factors.rowCount()
    sec._set_combo(sec.niche_mod, "visium")
    donor = next(x["donor"] for x in sec.vm.niche_data["datasets"] if x["modality"] == "visium")
    sec._niche_donor({"donor": donor}, {"field": "donor"})
    assert sec.niche_ds.currentText().endswith("-visium") and sec.niche_mapv.spec
    other = next(x for x in demo.integrations() if x["integration"] != r["integration"])
    sec._open_run(other)
    assert not sec.niche_tab.isEnabled()


# ---- spatial statistics over spots (E2.6) ---------------------------------------------------------


def _visium(demo):
    return [d["id"] for d in demo.datasets() if d["modality"] == "visium"]


@pytest.mark.req("VV-VIZ-11")
def test_spatial_stats_endpoint(demo):
    v = _visium(demo)[0]
    r = demo.dataset_spatial_stats(v, genes="LRP2,NOPE")
    assert [m["gene"] for m in r["moran"]] == ["LRP2", "NOPE"] and r["unmeasured"] == ["NOPE"]
    assert not ps.problems(r["specs"]["moran"]) and "enrichment" not in r["specs"]
    e = demo.dataset_spatial_stats(v, top=5, result=r["deconvolutions"][0], permutations=50)
    assert len(e["specs"]["moran"]["layer"][0]) and len(e["enrichment"]) == len(
        set(x["from"] for x in e["enrichment"])) ** 2
    assert not ps.problems(e["specs"]["enrichment"])
    with pytest.raises(ServiceError) as err:
        demo.dataset_spatial_stats(next(d["id"] for d in demo.datasets() if d["modality"] == "multiplex-if"))
    assert err.value.status == 404


def test_spatial_stats_tab(demo, qtbot):
    pytest.importorskip("PySide6")
    from metaatlas.gui.sections import AppContext, DatasetsSection
    sec = DatasetsSection(AppContext(demo, release="r1"))
    qtbot.addWidget(sec)
    sec.activate()
    sec.vm.open(_visium(demo)[0])
    assert sec.tabs.isTabEnabled(sec._ss_index)
    sec._spatial_stats()
    assert sec.ss_moran.spec and sec.ss_result.count() >= 2 and not sec.ss_enrich.spec
    sec.ss_result.setCurrentIndex(1)
    sec._spatial_stats()
    assert sec.ss_enrich.spec and sec.ss_stats_result
    gene = sec.vm.sstats["specs"]["moran"]["data"]["values"][0]["gene"]
    sec.ss_moran.picked.emit({"gene": gene}, {"field": "gene"})
    assert sec.tabs.currentIndex() == sec._space_index and sec.vm.color == f"gene:{gene}"
    sec.vm.open(_snrna(demo)[0])
    assert not sec.tabs.isTabEnabled(sec._ss_index)


# ---- analyses (E4.12) ---------------------------------------------------------------------------


@pytest.mark.req("VV-UNS-11")
def test_analysis_endpoints(demo):
    runs = demo.analyses()
    if not runs:
        pytest.skip("demo built without the unsupervised extras / vtea-core")
    assert runs and runs[0]["analysis"] == "kidney-states"
    name, run = runs[0]["analysis"], runs[0]["run_id"]
    for e in ("analyses", "analysis_run", "analysis_embedding", "analysis_trajectory"):
        assert ENDPOINTS[e].section == "analyses"
    s = demo.analysis_run(name, run)
    assert s["clusters"] and s["trajectories"] and "pseudotime:pt" in s["colors"]
    assert all(not ps.problems(x) for x in s["specs"].values())
    e = demo.analysis_embedding(name, run, color="donor", max_points=100, bins=20)
    assert e["mode"].startswith("bins") and e["cells"] == runs[0]["cells"] and not ps.problems(e["spec"])
    g = demo.analysis_embedding(name, run, color="gene:LRP2", max_points=10 ** 6)
    assert g["mode"] == "points" and g["kind"] == "quantitative" and len(g["rows"]) == g["cells"]
    t = demo.analysis_trajectory(name, run, "pt", gene="SPP1", bins=5)
    assert {"REF", "AKI", "CKD"} <= {d["cohort"] for d in t["donors"]}
    assert {r["bin"] for r in t["cohorts"]} <= set(range(5)) and not ps.problems(t["specs"]["along"])
    # the cohort line is the mean of its donors' bin means
    aki = [r for r in t["along"] if r["cohort"] == "AKI" and r["bin"] == 4]
    line = next(r for r in t["cohorts"] if r["cohort"] == "AKI" and r["bin"] == 4)
    assert abs(line["value"] - sum(r["value"] for r in aki) / len(aki)) < 1e-12
    for bad in ({"color": "nope"}, {"space": "umap"}):
        with pytest.raises(ServiceError):
            demo.analysis_embedding(name, run, **bad)
    with pytest.raises(ServiceError) as err:
        demo.analysis_trajectory(name, run, "nope")
    assert err.value.status == 404


def test_analyses_section(demo, qtbot):
    pytest.importorskip("PySide6")
    if not demo.analyses():
        pytest.skip("demo built without the unsupervised extras / vtea-core")
    from metaatlas.gui.sections import AnalysesSection, AppContext
    went = []
    sec = AnalysesSection(AppContext(demo, release="r1", navigate=lambda k, **kw: went.append((k, kw))))
    qtbot.addWidget(sec)
    sec.activate()
    assert sec.run.count() >= 1 and sec.vm.summary and sec.emb_plot.spec and sec.stab_plot.spec and sec.mk_plot.spec
    assert sec.colour.count() > 5 and sec.traj.count() == 2 and sec.clusters.rowCount() >= 2
    sec.gene.setText("SELE")
    sec._gene()
    assert sec.vm.embedding["color"] == "gene:SELE" and sec.vm.error is None
    row = next(r for r in sec.stab_plot.spec["data"]["values"])
    sec.stab_plot.picked.emit(row, {})
    assert sec.vm.embedding["color"].startswith("cluster@")
    sec.traj.setCurrentText("pt")
    sec.lgene.setText("HAVCR1")
    sec._lineage()
    assert sec.prog_plot.spec and sec.along_plot.spec and "lineage" in sec.lineage_info.text()
    sec._donor({"donor": "D0001"}, {})
    assert went == [("atlas", {"text": "D0001"})]
