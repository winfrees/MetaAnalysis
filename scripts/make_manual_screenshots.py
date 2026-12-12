"""Generate the user guide's screenshots (task M7.11) from the demo store.

    python scripts/make_manual_screenshots.py [OUT]     (default src/metaatlas/gui/manual/images)

Builds the demo store (`metaatlas-vv demo`) in a temporary folder, opens every section of the
panel offscreen with representative content, and saves one PNG per section. Run it again after
a change to a section; CI runs it to check that every screenshot can still be made.
"""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

if not os.environ.get("DISPLAY"):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def main(out=None):
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    from metaatlas.gui.panel import SECTIONS, MetaAtlasPanel
    from metaatlas.service import LocalService
    from metaatlas.vv.synth.demo import build
    out = Path(out or Path(__file__).resolve().parents[1] / "src" / "metaatlas" / "gui" / "manual" / "images")
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        info = build(tmp)
        svc = LocalService.open(info["store"])
        panel = MetaAtlasPanel(svc, "r1")
        panel.resize(1280, 820)
        panel.show()
        e = svc.experiments()[0]
        written = []
        for s in SECTIONS:
            kw = {"experiment": e["experiment"], "run": e["run_id"]} if s.key == "results" else {}
            page = panel.show_section(s.key, **kw)
            if s.key == "cohorts":
                page.cid.setText("OLDER")
                page.query.setText('age_band in ["60-69", "70-79", "80-89"]')
                page._preview()
            elif s.key == "datasets":
                page.table.selectRow(0)
            elif s.key == "genes":
                page.genes.setText("LRP2, NPHS1, PECAM1, CD68, CD3E, COL1A1")
                page._dot()
            elif s.key == "pipelines":
                page.table.selectRow(1)
            elif s.key == "designer":
                from metaatlas.vv.synth.demo import EXPERIMENT
                page.load_spec(EXPERIMENT)
                page._plan()
            elif s.key == "results":
                artist, _rows = page.comp.drawn.hits[0]
                page.comp._pick(type("Ev", (), {"artist": artist, "ind": [0]})())
            elif s.key == "integration":
                r = svc.integrations()[0]
                page.vm.open(r["integration"], r["run_id"])
            app.processEvents()
            path = out / f"{s.key}.png"
            panel.grab().save(str(path))
            written.append(path)
        if "integration" in panel.pages:     # the results tab of the integration section too
            page = panel.show_section("integration")
            page.findChildren(type(page.layout().itemAt(0).widget()))[0].setCurrentIndex(1)
            page.depth.setCurrentText("2")
            page.node.setCurrentText("Podocyte")
            app.processEvents()
            path = out / "integration-results.png"
            panel.grab().save(str(path))
            written.append(path)
        panel.pages["runs"].timer.stop()
        svc.close()
    for p in written:
        print(p)
    return written


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
