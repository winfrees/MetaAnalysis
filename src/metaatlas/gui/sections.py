"""The GUI sections (tasks M7.2 to M7.10): Qt views bound to the view-models.

Each section gets an `AppContext`: the service, the current release, `navigate(section,
**args)` to open another section (drill-down), `status(text)` and `last_plot` (what Export
offers). The sections hold no logic of their own beyond layout: state and actions are the
view-models' (`metaatlas.gui.viewmodels`).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import yaml
from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import (
    QCheckBox,
    QComboBox,
    QCompleter,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QSpinBox,
    QSplitter,
    QTabWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from . import viewmodels as vm
from .widgets import CheckList, PlotView, RecordsTable, Status, button, hbox


@dataclass
class AppContext:
    service: object
    release: str | None = None
    navigate: object = None          # callable(section key, **kwargs)
    status: object = None            # callable(text)
    last_plot: dict | None = None
    plots: dict = field(default_factory=dict)   # name -> spec, offered by Export
    napari_viewer: object = None

    def offer(self, name, spec):
        self.plots[name] = spec
        self.last_plot = spec


class Section(QWidget):
    key = ""

    def __init__(self, ctx: AppContext):
        super().__init__()
        self.ctx = ctx
        self.status_line = Status()

    def activate(self, **kwargs):
        """Called when the section is shown (with navigation arguments)."""

    def report(self, model):
        if model.error:
            self.status_line.fail(model.error)


def _vbox(widget, *items, margins=4):
    lay = QVBoxLayout(widget)
    lay.setContentsMargins(margins, margins, margins, margins)
    for it in items:
        if isinstance(it, QWidget):
            grow = isinstance(it, (QSplitter, QTabWidget, QTreeWidget, RecordsTable, PlotView, QPlainTextEdit))
            lay.addWidget(it, 1 if grow else 0)
        else:
            lay.addLayout(it)
    return lay


# ---- Atlas -------------------------------------------------------------------------------


class AtlasSection(Section):
    key = "atlas"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.AtlasVM(ctx.service)
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search donors, specimens, regions, datasets…")
        self.search.textChanged.connect(lambda t: self.vm.set_filter(text=t))
        self.release = QComboBox()
        self.release.setToolTip("The frozen release to browse (or the current catalogue)")
        self.release.currentIndexChanged.connect(self._release)
        self.modality, self.qc, self.site = CheckList(), CheckList(), CheckList()
        for w, name in ((self.modality, "modality"), (self.qc, "qc"), (self.site, "site")):
            w.setMaximumHeight(110)
            w.changed.connect(lambda n=name, w=w: self.vm.set_filter(**{n: w.checked()}))
        filters = QWidget()
        f = QFormLayout(filters)
        f.addRow("Release", self.release)
        f.addRow("Modality", self.modality)
        f.addRow("QC", self.qc)
        f.addRow("Site", self.site)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Atlas", "Datasets"])
        self.tree.itemDoubleClicked.connect(self._open)
        self.plot = PlotView()
        self.plot.picked.connect(self._picked)
        left = QWidget()
        _vbox(left, self.search, filters, margins=0)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(left)
        split.addWidget(self.tree)
        split.addWidget(self.plot)
        split.setSizes([220, 380, 420])
        _vbox(self, split, self.status_line)
        self.vm.subscribe(self._changed)
        self._loaded = False

    def activate(self, **kw):
        if not self._loaded:
            self._loaded = True
            tags = [""] + [r["tag"] for r in (self.ctx.service.releases() or [])]
            self.release.blockSignals(True)
            self.release.clear()
            self.release.addItems([t or "(current catalogue)" for t in tags])
            if self.ctx.release in tags:
                self.release.setCurrentIndex(tags.index(self.ctx.release))
            self.release.blockSignals(False)
            self.vm.load(self.ctx.release)
            opts = self.vm.options()
            self.modality.set_items(opts["modality"])
            self.qc.set_items(opts["qc"])
            self.site.set_items(opts["site"])
        if kw.get("text") is not None:
            self.search.setText(kw["text"])

    def _release(self, i):
        tag = self.release.itemText(i)
        self.ctx.release = None if tag.startswith("(") else tag
        self.vm.load(self.ctx.release)

    def _changed(self, what):
        self.report(self.vm)
        if what != "tree":
            return
        self.tree.clear()

        def add(parent, node):
            it = QTreeWidgetItem([node["label"], str(node["count"])])
            it.setData(0, Qt.UserRole, (node["kind"], node["id"]))
            (parent.addChild(it) if isinstance(parent, QTreeWidgetItem) else parent.addTopLevelItem(it))
            for ch in node["children"]:
                add(it, ch)
            return it
        for n in self.vm.nodes():
            top = add(self.tree, n)
            top.setExpanded(True)
            for i in range(top.childCount()):
                top.child(i).setExpanded(True)
        self.tree.resizeColumnToContents(0)
        spec = self.vm.coverage_spec()
        self.plot.show_spec(spec)
        self.ctx.offer("Coverage grid", spec)
        self.status_line.info(f"{len(self.vm.datasets())} dataset(s) shown")

    def _open(self, item, _col):
        kind, id_ = item.data(0, Qt.UserRole)
        self.vm.select(kind, id_)
        if kind == "dataset" and self.ctx.navigate:
            self.ctx.navigate("datasets", dataset=id_)

    def _picked(self, row, select):
        if select.get("kind") == "donor":
            self.search.setText(row["donor"])


# ---- Cohorts -----------------------------------------------------------------------------


class CohortsSection(Section):
    key = "cohorts"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.CohortsVM(ctx.service)
        self.table = RecordsTable(["id", "name", "size", "query", "static"])
        self.compare = CheckList()
        self.compare.changed.connect(lambda: self.vm.set_compare(self.compare.checked()))
        self.cid, self.cname, self.query = QLineEdit(), QLineEdit(), QLineEdit()
        self.query.setPlaceholderText('e.g. sex == "female" and cov.egfr < 60')
        self.donors = QLineEdit()
        self.donors.setPlaceholderText("donor ids, separated by commas (a static list)")
        form = QGroupBox("New cohort")
        f = QFormLayout(form)
        f.addRow("Id", self.cid)
        f.addRow("Name", self.cname)
        f.addRow("Query", self.query)
        f.addRow("Donors", self.donors)
        f.addRow(hbox(button("Preview", "Members and covariate balance of this cohort", self._preview),
                      button("Copy manifest row", "The cohort as a row of the manifest's cohorts.csv", self._copy)))
        self.members = QLabel()
        self.members.setWordWrap(True)
        self.plots = [PlotView(size=(4, 3)) for _ in vm.CohortsVM.COVARIATES]
        self.numeric = RecordsTable()
        plots = QWidget()
        pl = QHBoxLayout(plots)
        for p in self.plots:
            pl.addWidget(p)
        left = QWidget()
        _vbox(left, QLabel("Cohorts (tick to compare)"), self.table, self.compare, form, self.members, margins=0)
        right = QWidget()
        _vbox(right, plots, QLabel("Numeric covariates"), self.numeric, margins=0)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(left)
        split.addWidget(right)
        split.setSizes([380, 700])
        _vbox(self, split, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        self.vm.load(self.ctx.release)

    def _draft(self):
        donors = [d.strip() for d in self.donors.text().split(",") if d.strip()]
        self.vm.set_draft(id=self.cid.text().strip(), name=self.cname.text().strip(), query=self.query.text().strip(),
                          donors=donors)

    def _preview(self):
        self._draft()
        self.vm.preview()
        self.vm.set_compare(self.compare.checked())

    def _copy(self):
        from qtpy.QtWidgets import QApplication
        self._draft()
        try:
            row = self.vm.manifest_row()
        except ValueError as e:
            self.status_line.fail(str(e))
            return
        QApplication.clipboard().setText(row)
        self.status_line.info(f"copied: {row}")

    def _changed(self, what):
        self.report(self.vm)
        if what == "cohorts":
            self.table.set_rows(self.vm.cohorts)
            ids = [c["id"] for c in self.vm.cohorts]
            self.compare.set_items(ids, checked=[c["id"] for c in self.vm.cohorts if not c.get("query")])
            self.vm.set_compare(self.compare.checked())
        elif what == "preview" and self.vm.preview_result:
            p = self.vm.preview_result
            extra = f"; unknown donors: {', '.join(p['unknown'])}" if p["unknown"] else ""
            self.members.setText(f"<b>{p['size']} donor(s)</b>: {', '.join(p['donors'])}{extra}")
        elif what == "balance":
            specs = self.vm.balance_specs()
            for view, spec in zip(self.plots, specs or [None] * len(self.plots), strict=True):
                view.show_spec(spec) if spec else view.clear()
            for s, c in zip(specs, vm.CohortsVM.COVARIATES, strict=False):
                self.ctx.offer(f"Balance: {c}", s)
            self.numeric.set_rows(self.vm.numeric_table(), ["cohort", "covariate", "n", "mean", "sd", "min", "max"])


# ---- Datasets ----------------------------------------------------------------------------


class DatasetsSection(Section):
    key = "datasets"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.DatasetsVM(ctx.service)
        self.where = QLineEdit()
        self.where.setPlaceholderText('a query, e.g. modality == "3d-cytometry" and qc == "passed"')
        self.where.returnPressed.connect(self._search)
        self.table = RecordsTable(["id", "donor", "modality", "qc", "batch.site", "region.uberon", "cohorts"])
        self.table.row_selected.connect(lambda r: self.vm.open(r["id"]))
        self.meta = RecordsTable(["field", "value"])
        self.channels = RecordsTable(["index", "name", "reagent", "clone", "rrid", "target_hgnc"])
        self.files = RecordsTable(["path", "role", "format", "size", "sha256"])
        self.types = RecordsTable(["cell_type", "objects"])
        self.results = RecordsTable(["experiment", "run_id", "unit", "group"])
        self.results.row_activated.connect(lambda r: ctx.navigate and ctx.navigate("results", experiment=r["experiment"],
                                                                                    run=r["run_id"]))
        self.napari = button("Open in IBIF napari", "Open this dataset (images, workspace, objects coloured by cell "
                             "type) in the napari viewer of this process", self._napari)
        # Xenium (E1.8): QC and the cells in space
        self.qc_state = QLabel()
        self.qc_table = RecordsTable(["metric", "value", "limit", "passed"])
        self.qc_table.row_selected.connect(self._qc_histogram)
        self.qc_plot = PlotView(size=(5.0, 2.6))          # single-cell QC: the metric's histogram (E2.3)
        qc_page = QWidget()
        _vbox(qc_page, self.qc_state, self.qc_table, self.qc_plot, margins=0)
        # single-cell embedding (E2.1)
        self.basis = QComboBox()
        self.basis.activated.connect(lambda i: self.vm.show_embedding(basis=self.basis.itemText(i)))
        self.emb_gene = QLineEdit()
        self.emb_gene.setPlaceholderText("a gene, e.g. LRP2")
        self.emb_gene.returnPressed.connect(lambda: self.emb_gene.text().strip() and self.vm.show_embedding(
            color=f"gene:{self.emb_gene.text().strip()}"))
        self.emb_plot = PlotView(size=(5.5, 5.0))
        self.emb_plot.picked.connect(self._emb_picked)
        self.emb_note = QLabel()
        self.emb_cells = RecordsTable(["id", "cell_type", "x", "y"])
        emb_page = QWidget()
        _vbox(emb_page, hbox(QLabel("Embedding"), self.basis,
                             button("Cell type", "Colour the cells by cell type",
                                    lambda: self.vm.show_embedding(color="cell_type")),
                             QLabel("or gene"), self.emb_gene, stretch=False),
              self.emb_plot, self.emb_note, self.emb_cells, margins=0)
        self.gene = QLineEdit()
        self.gene.setPlaceholderText("a gene on this dataset's panel, e.g. LRP2")
        self.gene.textEdited.connect(lambda t: self.vm.find_genes(t) if len(t) >= 2 else None)
        self.gene.returnPressed.connect(self._colour_gene)
        self.gene_list = QComboBox()
        self.gene_list.activated.connect(lambda i: self._colour_gene(self.gene_list.itemText(i)))
        self.spatial_plot = PlotView(size=(5.5, 5.0))
        self.spatial_note = QLabel()
        self.image_res = QComboBox()                        # Visium: the tissue image under the spots (E2.4)
        self.image_res.addItems(["lowres", "hires", "none"])
        self.image_res.setToolTip("Visium: the tissue image under the spots")
        self.image_res.activated.connect(lambda i: self.vm.colour_by(self.vm.color,
                                                                     image_res=self.image_res.itemText(i)))
        self.deconv = QComboBox()                           # Visium: a deconvolved proportion or dominant type (E2.5)
        self.deconv.setToolTip("Visium: colour the spots by a deconvolution result (method@reference: type)")
        self.deconv.activated.connect(lambda i: self.deconv.itemData(i) and self.vm.colour_by(self.deconv.itemData(i)))
        space_page = QWidget()
        _vbox(space_page, hbox(button("Cell type", "Colour the cells (Visium: the spots) by cell type (cluster)",
                                      lambda: self.vm.colour_by("cell_type")),
                               QLabel("or gene"), self.gene, self.gene_list,
                               button("Colour", "Colour the cells by this gene's counts", self._colour_gene),
                               QLabel("Image"), self.image_res, QLabel("Deconvolution"), self.deconv, stretch=False),
              self.spatial_plot, self.spatial_note, margins=0)
        # Visium spatial statistics (E2.6)
        self.ss_genes = QLineEdit()
        self.ss_genes.setPlaceholderText("genes, comma-separated (empty: every gene, the highest shown)")
        self.ss_genes.returnPressed.connect(self._spatial_stats)
        self.ss_result = QComboBox()
        self.ss_result.setToolTip("A deconvolution result: neighbourhood enrichment between its types")
        self.ss_radius = QComboBox()
        self.ss_radius.addItems(["150", "250", "350"])
        self.ss_radius.setToolTip("Neighbours: spots within this many µm (150: the six nearest)")
        self.ss_moran, self.ss_enrich = PlotView(size=(4.5, 5.0)), PlotView(size=(5.0, 4.5))
        self.ss_moran.picked.connect(lambda row, sel: row.get("gene") and self._show_spatial(f"gene:{row['gene']}"))
        self.ss_enrich.picked.connect(lambda row, sel: row.get("from") and self.ss_stats_result and
                                      self._show_spatial(f"deconv:{self.ss_stats_result}:{row['from']}"))
        self.ss_stats_result = None
        self.ss_note = QLabel()
        self.ss_note.setWordWrap(True)
        ss_page, ss_plots = QWidget(), QWidget()
        sl = QHBoxLayout(ss_plots)
        sl.addWidget(self.ss_moran)
        sl.addWidget(self.ss_enrich)
        _vbox(ss_page, hbox(QLabel("Genes"), self.ss_genes, QLabel("Deconvolution"), self.ss_result,
                            QLabel("Radius (µm)"), self.ss_radius,
                            button("Compute", "Moran's I of the genes; enrichment between the deconvolved types",
                                   self._spatial_stats), stretch=False),
              ss_plots, self.ss_note, margins=0)
        tabs = QTabWidget()
        self.tabs = tabs
        for w, name in ((self.meta, "Metadata"), (self.channels, "Channels"), (self.files, "Files"),
                        (self.types, "Objects"), (self.results, "Results"), (qc_page, "QC"), (space_page, "Spatial"),
                        (emb_page, "Embedding"), (ss_page, "Spatial statistics")):
            tabs.addTab(w, name)
        self._qc_index, self._space_index, self._emb_index = tabs.count() - 4, tabs.count() - 3, tabs.count() - 2
        self._ss_index = tabs.count() - 1
        self.title = QLabel()
        right = QWidget()
        _vbox(right, self.title, tabs, self.napari, margins=0)
        top = hbox(QLabel("Where"), self.where, button("Search", "Find datasets matching the query", self._search),
                   stretch=False)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(self.table)
        split.addWidget(right)
        split.setSizes([520, 560])
        _vbox(self, top, split, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        if not self.vm.rows:
            self._search()
        if kw.get("dataset"):
            self.table.select_where("id", kw["dataset"]) or self.vm.open(kw["dataset"])

    def _search(self):
        self.vm.search(self.where.text().strip(), release=self.ctx.release)

    def _changed(self, what):
        self.report(self.vm)
        if what in ("qc", "genes", "spatial", "embedding"):
            self._xenium_changed(what)
            return
        if what == "sstats":
            self._sstats_changed()
            return
        if what == "rows":
            self.table.set_rows(self.vm.rows)
            self.status_line.info(f"{len(self.vm.rows)} dataset(s)")
        elif what == "current" and self.vm.current:
            c = self.vm.current
            self.title.setText(f"<b>{c['id']}</b>")
            self.meta.set_rows([{"field": k, "value": v} for k, v in c["record"].items()])
            self.channels.set_rows(c["channels"])
            self.files.set_rows(c["files"])
            self.types.set_rows((self.vm.objects or {}).get("cell_types", []))
            self.results.set_rows(c["results"])
            self.tabs.setTabEnabled(self._space_index, self.vm.is_spatial)
            self.tabs.setTabEnabled(self._qc_index, self.vm.has_counts)
            self.tabs.setTabEnabled(self._emb_index, self.vm.has_counts)
            self.tabs.setTabEnabled(self._ss_index, self.vm.is_visium and self.vm.has_counts)
            self.ss_moran.clear()
            self.ss_enrich.clear()
            self.ss_note.setText("")
            self.ss_result.clear()
            self.image_res.setEnabled(self.vm.is_visium)
            if not self.vm.is_spatial:
                self.spatial_plot.clear()
                self.spatial_note.setText("")
            if not self.vm.has_counts:
                self.qc_table.set_rows([])
                self.qc_state.setText("")
                self.qc_plot.clear()
                self.emb_plot.clear()
                self.emb_note.setText("")
            from .napari_bridge import napari_available
            self.napari.setEnabled(self.ctx.napari_viewer is not None or napari_available())

    def _xenium_changed(self, what):
        if what == "qc":
            q = self.vm.qc
            self.tabs.setTabEnabled(self._qc_index, bool(q))
            self.qc_plot.clear()
            if not q:
                self.qc_table.set_rows([])
                self.qc_state.setText("")
            elif q.get("distributions"):                  # single-cell QC (E2.3)
                self.qc_state.setText("<b>Cell QC</b>: per metric, its median and the cells outside median ± 3 MAD; "
                                      "select a metric for its histogram")
                self.qc_table.set_rows(q["metrics"])
                first = q["distributions"][0]["metric"]
                self.qc_plot.show_spec(q["specs"][first])
            else:
                self.qc_state.setText(f"<b>QC {q['qc']}</b>" + (": " + "; ".join(q["reasons"]) if q["reasons"] else "")
                                      + f" (layout {q.get('layout')}, "
                                      f"{(q.get('software') or {}).get('analysis_sw_version') or 'software unknown'})")
                self.qc_table.set_rows(q["metrics"])
        elif what == "embedding":
            e = self.vm.embedding
            self.tabs.setTabEnabled(self._emb_index, bool(e))
            self.emb_cells.set_rows([])
            if e:
                self.basis.blockSignals(True)
                self.basis.clear()
                self.basis.addItems(e["bases"])
                self.basis.setCurrentText(e["basis"])
                self.basis.blockSignals(False)
                self.emb_plot.show_spec(e["spec"])
                self.emb_note.setText(f"{e['cells']} cells; {e['mode']}; coloured by {e['color']}"
                                      + ("; click a bin for its cells" if e["mode"] != "points" else ""))
            else:
                self.emb_plot.clear()
                self.emb_note.setText("")
        elif what == "genes":
            self.gene_list.clear()
            self.gene_list.addItems(self.vm.genes)
        elif what == "spatial":
            sp = self.vm.spatial
            if sp and "spots" in sp:                       # Visium (E2.4)
                self.deconv.blockSignals(True)
                self.deconv.clear()
                for d in sp.get("deconvolutions") or []:
                    self.deconv.addItem(f"{d['key']}: dominant type", f"deconv:{d['key']}:dominant")
                    for ty in d["types"]:
                        self.deconv.addItem(f"{d['key']}: {ty}", f"deconv:{d['key']}:{ty}")
                i = self.deconv.findData(sp["color"])
                self.deconv.setCurrentIndex(i)
                self.deconv.setEnabled(self.deconv.count() > 0)
                self.deconv.blockSignals(False)
                self.spatial_plot.show_spec(sp["spec"])
                im = sp.get("image")
                self.spatial_note.setText(f"{sp['spots']} spots of {sp['spot_diameter_um']:.0f} µm, at their true size; "
                                          f"coloured by {sp['color']}"
                                          + (f"; over the {im['res']} image ({im['um_per_px']:.2f} µm per pixel)"
                                             if im else ""))
            elif sp:
                self.spatial_plot.show_spec(sp["spec"])
                self.spatial_note.setText(f"{sp['cells']} cells; {sp['mode']}; coloured by {sp['color']}")
            else:
                self.spatial_plot.clear()

    def _qc_histogram(self, row):
        q = self.vm.qc or {}
        if q.get("specs") and row.get("metric") in q["specs"]:
            self.qc_plot.show_spec(q["specs"][row["metric"]])

    def _emb_picked(self, row, select):
        if "ix" in row and self.vm.embedding:
            b = self.vm.bin_cells(row["ix"], row["iy"])
            if b:
                self.emb_cells.set_rows(b["rows"])
                self.status_line.info(f"{b['cells']} cell(s) in this bin" + (f"; the first {len(b['rows'])} listed"
                                                                           if b["cells"] > len(b["rows"]) else ""))

    def _spatial_stats(self):
        genes = [g.strip() for g in self.ss_genes.text().split(",") if g.strip()]
        self.vm.spatial_stats(genes or None, self.ss_result.currentData() or None, float(self.ss_radius.currentText()))

    def _sstats_changed(self):
        s = self.vm.sstats
        if not s:
            return
        keep = self.ss_result.currentData()
        self.ss_result.blockSignals(True)
        self.ss_result.clear()
        self.ss_result.addItem("(none)", None)
        for k in s.get("deconvolutions") or []:
            self.ss_result.addItem(k, k)
        if keep:
            self.ss_result.setCurrentIndex(max(0, self.ss_result.findData(keep)))
        self.ss_result.blockSignals(False)
        self.ss_moran.show_spec(s["specs"]["moran"])
        self.ctx.offer("Moran's I", s["specs"]["moran"])
        self.ss_stats_result = s.get("result")
        if "enrichment" in s["specs"]:
            self.ss_enrich.show_spec(s["specs"]["enrichment"])
            self.ctx.offer("Neighbourhood enrichment", s["specs"]["enrichment"])
        else:
            self.ss_enrich.clear()
        un = s.get("unmeasured") or []
        self.ss_note.setText(f"Spots within {s['radius_um']:g} µm are neighbours. Moran's I of log1p counts per "
                             f"10,000; z under randomisation. Click a gene to map it, or a type pair to map its "
                             f"'from' type." + (f" Not measured here: {', '.join(un)}." if un else ""))

    def _show_spatial(self, color):
        self.vm.colour_by(color)
        self.tabs.setCurrentIndex(self._space_index)

    def _colour_gene(self, gene=None):
        gene = (gene or self.gene.text()).strip()
        if gene:
            self.vm.colour_by(f"gene:{gene}")

    def _napari(self):
        from .napari_bridge import open_dataset
        viewer = self.ctx.napari_viewer
        if viewer is None:
            try:
                import napari
                viewer = self.ctx.napari_viewer = napari.Viewer()
            except ImportError:
                self.status_line.fail("napari is not installed here: pip install \"metaatlas[napari]\"")
                return
        objects = None
        svc = self.ctx.service
        if hasattr(svc, "catalog"):
            from ..objects import ObjectStore
            try:
                objects = ObjectStore.of(svc.catalog).read(self.vm.current["id"])
            except Exception:  # noqa: BLE001 - shown without objects
                objects = None
        added = open_dataset(viewer, self.vm.napari_request(), objects=objects)
        self.status_line.info("opened in napari: " + (", ".join(added) or "nothing to show"))


# ---- Genes (E2) ----------------------------------------------------------------------------


class GenesSection(Section):
    """Genes across datasets: dot plot, heat map and a donor-aware violin with its pseudobulk test."""

    key = "genes"
    MODALITIES = ("snrnaseq", "scrnaseq", "xenium")

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.GenesVM(ctx.service)
        self.cohorts = CheckList()
        self.modalities = CheckList()
        self.modalities.set_items(self.MODALITIES, checked=("snrnaseq",))
        self.integration = QComboBox()
        self.integration.setToolTip("Types: the datasets' own labels, or atlas types through an integration run")
        self.depth = QSpinBox()
        self.depth.setRange(1, 10)
        self.depth.setValue(2)
        self.depth.setToolTip("The atlas hierarchy's level (with an integration run)")
        self.genes = QLineEdit()
        self.genes.setPlaceholderText("genes, separated by commas, e.g. LRP2, NPHS1, CD68")
        self.genes.textEdited.connect(self._suggest)
        self.suggest = QComboBox()
        self.suggest.activated.connect(self._add_suggestion)
        self.type_ = QLineEdit()
        self.type_.setPlaceholderText("heat map per donor: one type (empty: all types)")
        self.deconv = QLineEdit()
        self.deconv.setPlaceholderText("by region: method@reference:Type (empty: the first gene)")
        self.contrast_a, self.contrast_b = QComboBox(), QComboBox()
        self.plot = PlotView(size=(7.0, 4.6))
        self.notes = QLabel()
        self.notes.setWordWrap(True)
        self.tests = RecordsTable(["type", "estimate", "p", "n_units", "warnings"])
        left = QWidget()
        _vbox(left, QLabel("Cohorts (each donor's group)"), self.cohorts, QLabel("Modalities"), self.modalities,
              QLabel("Types"), self.integration, hbox(QLabel("Depth"), self.depth, stretch=False), margins=0)
        right = QWidget()
        _vbox(right, hbox(self.genes, self.suggest, stretch=False),
              hbox(button("Dot plot", "Fraction of cells detecting each gene, and its mean, per type", self._dot),
                   button("Heat map", "Mean expression per type, or per donor within one type", self._heat),
                   self.type_, stretch=False),
              hbox(button("Violin", "The first gene per type and cohort: cells as boxes, one dot per donor, and the "
                                    "pseudobulk test of the two cohorts", self._violin),
                   QLabel("compare"), self.contrast_a, QLabel("with"), self.contrast_b, stretch=False),
              hbox(button("By region", "The first gene (pooled CP10k), or a deconvolved type's proportion, per "
                                       "annotated region (UBERON) and donor", self._regions),
                   self.deconv, stretch=False),
              self.plot, self.notes, self.tests, margins=0)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(left)
        split.addWidget(right)
        split.setSizes([260, 820])
        _vbox(self, split, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        if not self.cohorts.count():
            names = [c["id"] for c in (self.ctx.service.cohorts() or [])]
            self.cohorts.set_items(names, checked=names)
            for cb in (self.contrast_a, self.contrast_b):
                cb.clear()
                cb.addItems(names)
            ref = "REF" if "REF" in names else (names[0] if names else "")
            self.contrast_b.setCurrentText(ref)
            self.contrast_a.setCurrentText(next((c for c in names if c != ref), ref))
            self.integration.clear()
            self.integration.addItem("the datasets' labels", None)
            for r in self.ctx.service.integrations() or []:
                self.integration.addItem(f"{r['integration']} ({r['run_id']})",
                                         {"name": r["integration"], "run": r["run_id"]})

    def _sync(self):
        self.vm.release = self.ctx.release
        self.vm.cohorts = self.cohorts.checked()
        self.vm.modality = self.modalities.checked()
        self.vm.integration = self.integration.currentData()
        self.vm.depth = self.depth.value() if self.vm.integration else None

    def _gene_list(self):
        return [g.strip() for g in self.genes.text().replace(";", ",").split(",") if g.strip()]

    def _suggest(self, text):
        last = text.split(",")[-1].strip()
        if len(last) >= 2:
            self.vm.search(last)

    def _add_suggestion(self, i):
        parts = [p.strip() for p in self.genes.text().split(",")][:-1] + [self.suggest.itemText(i)]
        self.genes.setText(", ".join(p for p in parts if p))

    def _dot(self):
        self._sync()
        self.vm.dotplot(self._gene_list())

    def _heat(self):
        self._sync()
        self.vm.heatmap(self._gene_list(), self.type_.text().strip() or None)

    def _violin(self):
        self._sync()
        genes = self._gene_list()
        if not genes:
            self.status_line.fail("give a gene")
            return
        a, b = self.contrast_a.currentText(), self.contrast_b.currentText()
        self.vm.violin(genes[0], (a, b) if a and b and a != b else None)

    def _regions(self):
        self._sync()
        d = self.deconv.text().strip()
        if d:
            result, _, type_ = d.rpartition(":")
            if not result or not type_:
                self.status_line.fail("give method@reference:Type")
                return
            self.vm.region_summary(result=result, type_=type_)
            return
        genes = self._gene_list()
        if not genes:
            self.status_line.fail("give a gene, or method@reference:Type")
            return
        self.vm.region_summary(gene=genes[0])

    def _changed(self, what):
        self.report(self.vm)
        if what == "suggestions":
            self.suggest.clear()
            self.suggest.addItems(self.vm.suggestions)
        elif what == "result":
            r = self.vm.result
            if not r:
                return
            self.plot.show_spec(r["spec"])
            self.ctx.last_plot = r["spec"]
            self.notes.setText("; ".join(r.get("notes") or []))
            self.tests.set_rows(r.get("tests") or [])
            self.status_line.info(f"{self.vm.kind}: {len(r.get('rows') or r.get('boxes') or [])} row(s)")


# ---- Analyses ----------------------------------------------------------------------------


class AnalysesSection(Section):
    """Unsupervised analysis runs (E4.12): the embedding coloured by cluster, donor, batch, gene,
    state or pseudotime; clusters with their stability, markers and flags; trajectories with each
    donor's progression and a gene along pseudotime per cohort."""

    key = "analyses"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.AnalysesVM(ctx.service)
        self.run = QComboBox()
        self.run.setToolTip("An analysis run (metaatlas analyses run, or Analyses(catalog).run)")
        self.run.activated.connect(self._open)
        self.colour = QComboBox()
        self.colour.setToolTip("Colour the cells by a cluster column, label, donor, cohort, dataset, a state or a "
                               "trajectory's pseudotime")
        self.colour.activated.connect(lambda _i: self._colour())
        self.gene = QLineEdit()
        self.gene.setPlaceholderText("or a gene, e.g. LRP2 (log1p CP10k)")
        self.gene.returnPressed.connect(self._gene)
        self.space = QComboBox()
        self.space.addItems(["integrated", "pca"])
        self.space.setToolTip("The integrated embedding (Harmony) or the PCA before integration")
        self.space.activated.connect(lambda _i: self._colour())
        self.emb_plot = PlotView(size=(6.0, 5.4))
        self.emb_plot.picked.connect(self._emb_picked)
        emb = QWidget()
        _vbox(emb, hbox(QLabel("Colour"), self.colour, self.gene, QLabel("Space"), self.space, stretch=False),
              self.emb_plot, margins=0)
        self.stab_plot = PlotView(size=(4.6, 3.2))
        self.stab_plot.picked.connect(lambda row, sel: row.get("resolution") is not None
                                      and self._colour(f"cluster@{row['resolution']:g}"))
        self.mk_plot = PlotView(size=(6.0, 3.6))
        self.mk_plot.picked.connect(lambda row, sel: row.get("cluster") is not None and self._colour("cluster"))
        self.clusters = RecordsTable(["cluster", "cells", "donors", "flags"])
        self.quality = QLabel()
        self.quality.setWordWrap(True)
        clus = QWidget()
        _vbox(clus, self.quality, hbox(self.stab_plot, self.mk_plot), self.clusters, margins=0)
        self.traj = QComboBox()
        self.traj.activated.connect(lambda _i: self._lineage())
        self.lgene = QLineEdit()
        self.lgene.setPlaceholderText("a gene along pseudotime, e.g. HAVCR1")
        self.lgene.returnPressed.connect(self._lineage)
        self.bins = QSpinBox()
        self.bins.setRange(2, 50)
        self.bins.setValue(10)
        self.prog_plot = PlotView(size=(4.0, 3.8))
        self.prog_plot.picked.connect(self._donor)
        self.along_plot = PlotView(size=(6.0, 3.8))
        self.along_plot.picked.connect(self._donor)
        self.lineage_info = QLabel()
        self.lineage_info.setWordWrap(True)
        lin = QWidget()
        _vbox(lin, hbox(QLabel("Trajectory"), self.traj, self.lgene, QLabel("bins"), self.bins,
                        button("Show", "The donors' progression, and the gene along pseudotime per cohort with one "
                                       "point per donor and bin", self._lineage), stretch=False),
              self.lineage_info, hbox(self.prog_plot, self.along_plot), margins=0)
        self.tabs = QTabWidget()
        self.tabs.addTab(emb, "Embedding")
        self.tabs.addTab(clus, "Clusters")
        self.tabs.addTab(lin, "Lineages")
        self.map_ds = QComboBox()
        self.map_ds.setToolTip("A spatial dataset of the run (Xenium, imaging)")
        self.map_colour = QComboBox()
        self.map_colour.setToolTip("Cluster, label, a state or a trajectory's pseudotime at the tissue")
        self.map_plot = PlotView(size=(6.0, 5.4))
        tis = QWidget()
        _vbox(tis, hbox(QLabel("Dataset"), self.map_ds, QLabel("Colour"), self.map_colour,
                        button("Show", "The run's cells at their positions in the section", self._tissue),
                        stretch=False), self.map_plot, margins=0)
        self.tabs.addTab(tis, "Tissue")
        self.corr = QComboBox()
        self.corr.setToolTip("An RNA–protein cluster correspondence (unsupervised.correspondence)")
        self.corr.activated.connect(lambda _i: self.corr.currentData() and self.vm.correspondence(self.corr.currentData()))
        self.corr_plot = PlotView(size=(5.0, 4.2))
        self.corr_table = RecordsTable(["protein_cluster", "match", "score", "confidence", "disagree"])
        self.corr_info = QLabel()
        self.corr_info.setWordWrap(True)
        cor = QWidget()
        _vbox(cor, hbox(QLabel("Correspondence"), self.corr, stretch=False), self.corr_info,
              hbox(self.corr_plot, self.corr_table), margins=0)
        self.tabs.addTab(cor, "Correspondence")
        _vbox(self, hbox(QLabel("Run"), self.run, stretch=False), self.tabs, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        if not self.run.count():
            self.vm.load()
            self.vm.correspondences()
        if kw.get("analysis") and kw.get("run"):
            self.vm.open(kw["analysis"], kw["run"])

    def _open(self, _i=None):
        d = self.run.currentData()
        if d:
            self.vm.open(*d)

    def _colour(self, color=None):
        color = color or self.colour.currentText() or "cluster"
        if color != self.colour.currentText():
            i = self.colour.findText(color)
            if i >= 0:
                self.colour.setCurrentIndex(i)
        self.tabs.setCurrentIndex(0)
        self.vm.color(color, self.space.currentText())

    def _gene(self):
        g = self.gene.text().strip()
        if g:
            self._colour(f"gene:{g}")

    def _emb_picked(self, row, select):
        v = row.get("value")
        self.status_line.info(f"{self.vm.embedding.get('color')}: {v}" + (f" ({row['cells']} cells)" if row.get("cells")
                                                                          else ""))

    def _tissue(self):
        d = self.map_ds.currentText()
        if d:
            self.vm.tissue(d, self.map_colour.currentText() or "cluster")

    def _lineage(self):
        t = self.traj.currentText()
        if t:
            self.vm.lineage(t, self.lgene.text().strip() or None, self.bins.value())

    def _donor(self, row, select):
        if row.get("donor") and self.ctx.navigate:
            self.ctx.navigate("atlas", text=row["donor"])

    def _changed(self, what):
        self.report(self.vm)
        if what == "runs":
            self.run.clear()
            for r in self.vm.runs:
                self.run.addItem(f"{r['analysis']}@{r['version']} ({r['run_id']}, {r['cells']} cells)",
                                 (r["analysis"], r["run_id"]))
            if self.vm.runs and not self.vm.current:
                self._open()
        elif what == "summary" and self.vm.summary:
            s = self.vm.summary
            self.colour.clear()
            self.colour.addItems(s["colors"])
            self.traj.clear()
            self.traj.addItems([t["name"] for t in s["trajectories"]])
            q = s["quality"]
            mix = "; ".join(f"{k}: iLISI {v['ilisi_before']:.2f} → {v['ilisi_after']:.2f} of {v['levels']}"
                            for k, v in (q.get("integration") or {}).items())
            lab = q.get("labels") or {}
            self.quality.setText(
                f"Resolution {q['chosen']:g} chosen; {s['record']['clusters']} clusters of {s['record']['cells']} cells. "
                + (f"Batch mixing: {mix}. " if mix else "")
                + (f"Labels: silhouette {lab['silhouette_before']:.2f} → {lab['silhouette_after']:.2f}"
                   + (" (over-corrected)" if q.get("over_corrected") else "") + ". " if lab else "")
                + (f"{len({f['cluster'] for f in q['flags']})} cluster(s) flagged as one donor's or dataset's."
                   if q.get("flags") else "No cluster is dominated by one donor or dataset."))
            self.stab_plot.show_spec(s["specs"]["stability"])
            self.mk_plot.show_spec(s["specs"]["markers"])
            self.clusters.set_rows(s["clusters"])
            self.map_ds.clear()
            self.map_ds.addItems(s.get("spatial_datasets") or [])
            self.map_colour.clear()
            self.map_colour.addItems([c for c in s["colors"] if c not in ("donor", "cohort", "dataset")])
            self._colour("cluster")
        elif what == "embedding" and self.vm.embedding:
            self.emb_plot.show_spec(self.vm.embedding["spec"])
            self.ctx.last_plot = self.vm.embedding["spec"]
            self.status_line.info(f"{self.vm.embedding['cells']} cells, {self.vm.embedding['mode']}")
        elif what == "map" and self.vm.map:
            self.map_plot.show_spec(self.vm.map["spec"])
            self.ctx.last_plot = self.vm.map["spec"]
            self.status_line.info(f"{self.vm.map['dataset']}: {self.vm.map['cells']} cells, {self.vm.map['mode']}")
        elif what == "correspondences":
            self.corr.clear()
            for c in self.vm.pairs:
                self.corr.addItem(f"{c['protein']} ↔ {c['rna']} ({', '.join(c['links'] or [])})", c["id"])
        elif what == "correspondence" and self.vm.match:
            m = self.vm.match
            self.corr_plot.show_spec(m["spec"])
            self.corr_table.set_rows(m["matches"])
            s = m["summary"]
            self.corr_info.setText(f"Links: {', '.join(s.get('links') or [])}; {s.get('linked_cells', 0)} linked cells; "
                                   f"{s.get('disagree', 0)} protein cluster(s) where the links disagree.")
        elif what == "trajectory" and self.vm.trajectory:
            t = self.vm.trajectory
            self.prog_plot.show_spec(t["specs"]["progression"])
            if "along" in t["specs"]:
                self.along_plot.show_spec(t["specs"]["along"])
                self.ctx.last_plot = t["specs"]["along"]
            self.lineage_info.setText(f"{t['method']}: {t['start']} → {', '.join(t['ends'])}; "
                                      + ", ".join(f"lineage {r['lineage']}: {r['cells']} cells" for r in t["lineages"])
                                      + (f"; ends on lineages {t['lineage_of_end']}" if t.get("lineage_of_end") else ""))


# ---- Pipelines ---------------------------------------------------------------------------


class PipelinesSection(Section):
    key = "pipelines"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.PipelinesVM(ctx.service)
        self.table = RecordsTable()
        self.table.row_selected.connect(lambda r: self.vm.open(f"{r['name']}@{r['version']}"))
        self.spec = QPlainTextEdit()
        self.spec.setReadOnly(True)
        self.a, self.b = QComboBox(), QComboBox()
        self.diff = RecordsTable()
        left = QWidget()
        _vbox(left, self.table, hbox(button("Import…", "Register a pipeline from a spec (YAML / JSON) exported by "
                                            "IBIF napari, or from a vtea-core .vtea.json protocol", self._import)),
              margins=0)
        right = QTabWidget()
        right.addTab(self.spec, "Spec and contract")
        d = QWidget()
        _vbox(d, hbox(QLabel("Compare"), self.a, QLabel("with"), self.b,
                      button("Diff", "What differs between the two versions", self._diff)), self.diff, margins=0)
        right.addTab(d, "Versions")
        split = QSplitter(Qt.Horizontal)
        split.addWidget(left)
        split.addWidget(right)
        _vbox(self, split, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        self.vm.load()

    def import_path(self, path):
        rec = self.vm.import_file(path)
        if rec:
            self.status_line.info(f"{'registered' if rec['new'] else 'already registered'} {rec['ref']}")

    def _import(self):
        path, _ = QFileDialog.getOpenFileName(self, "Import a pipeline", "", "Pipelines (*.yaml *.yml *.json)")
        if path:
            self.import_path(path)

    def _diff(self):
        self.vm.diff(self.a.currentText(), self.b.currentText())

    def _changed(self, what):
        self.report(self.vm)
        if what == "rows":
            self.table.set_rows(self.vm.rows)
            refs = [f"{r['name']}@{r['version']}" for r in self.vm.rows]
            for c in (self.a, self.b):
                c.clear()
                c.addItems(refs)
        elif what == "current":
            self.spec.setPlainText(self.vm.spec_yaml())
        elif what == "diff":
            self.diff.set_rows(self.vm.diff_rows)


# ---- Experiment designer -----------------------------------------------------------------


class DesignerSection(Section):
    key = "designer"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.DesignerVM(ctx.service)
        self.name, self.release, self.source = QLineEdit(), QComboBox(), QComboBox()
        self.cohorts, self.modality = CheckList(), CheckList()
        self.qc_passed = QCheckBox("Only datasets that passed QC")
        self.qc_passed.setChecked(True)
        self.composition = QCheckBox("Cell type composition")
        self.composition.setChecked(True)
        self.feature, self.feature_types = QLineEdit(), QLineEdit()
        self.feature.setPlaceholderText('a feature, e.g. "objects: CD68 mean" (optional)')
        self.feature_types.setPlaceholderText("cell types, comma-separated (optional)")
        self.contrasts = QLineEdit()
        self.contrasts.setPlaceholderText("e.g. AKI-REF, CKD-REF (group vs reference)")
        self.covariates, self.batch = QLineEdit(), QLineEdit("site")
        self.models = CheckList()
        self.models.set_items(["propeller", "dirichlet-multinomial", "bayesian"], checked=["propeller"])
        self.executor = QComboBox()
        self.executor.addItems(["serial", "local", "slurm"])
        self.workers = QSpinBox()
        self.workers.setRange(1, 256)
        self.workers.setValue(4)
        steps = QTabWidget()
        p1 = QWidget()
        f = QFormLayout(p1)
        f.addRow("Name", self.name)
        f.addRow("Release", self.release)
        f.addRow("Objects from", self.source)
        steps.addTab(p1, "1 Pipeline")
        p2 = QWidget()
        f = QFormLayout(p2)
        f.addRow("Cohorts (groups)", self.cohorts)
        f.addRow("Modalities", self.modality)
        f.addRow("", self.qc_passed)
        steps.addTab(p2, "2 Cohorts")
        p3 = QWidget()
        f = QFormLayout(p3)
        f.addRow("", self.composition)
        f.addRow("Feature", self.feature)
        f.addRow("Of cell types", self.feature_types)
        steps.addTab(p3, "3 Outcomes")
        p4 = QWidget()
        f = QFormLayout(p4)
        f.addRow("Contrasts", self.contrasts)
        f.addRow("Covariates", self.covariates)
        f.addRow("Batch", self.batch)
        f.addRow("Composition models", self.models)
        steps.addTab(p4, "4 Design")
        p5 = QWidget()
        f = QFormLayout(p5)
        f.addRow("Executor", self.executor)
        f.addRow("Workers", self.workers)
        steps.addTab(p5, "5 Executor")
        self.plan_text = QPlainTextEdit()
        self.plan_text.setReadOnly(True)
        self.plan_datasets = RecordsTable(["id", "donor", "modality", "group", "selected", "reasons"])
        self.confounding = RecordsTable()
        out = QTabWidget()
        out.addTab(self.plan_text, "Plan")
        out.addTab(self.plan_datasets, "Datasets")
        out.addTab(self.confounding, "Batch confounding")
        buttons = hbox(button("Check", "Check the experiment for problems", self._check),
                       button("Plan", "What would run: datasets used or not and why, cost, confounding", self._plan),
                       button("Save YAML…", "Save the experiment as a YAML file", self._save),
                       button("Open YAML…", "Load an experiment YAML file", self._load),
                       button("Run", "Run the experiment in the background (see Runs)", self._run))
        _vbox(self, steps, buttons, out, self.status_line)
        self.vm.subscribe(self._changed)
        self._loaded = False

    def activate(self, **kw):
        if self._loaded:
            return
        self._loaded = True
        svc = self.ctx.service
        self.release.addItems([r["tag"] for r in svc.releases() or []])
        if self.ctx.release:
            self.release.setCurrentText(self.ctx.release)
        self.source.addItems(["ingested object tables"] + [f"{r['name']}@{r['version']}" for r in svc.pipelines()])
        self.cohorts.set_items([c["id"] for c in svc.cohorts(release=self.ctx.release)])
        tree = svc.tree(release=self.ctx.release)
        self.modality.set_items(sorted({d["modality"] for d in tree["datasets"] if d.get("modality")}))

    def gather(self):
        """The form into the view-model's spec."""
        v = self.vm
        v.set("name", self.name.text().strip())
        v.set("release", self.release.currentText())
        src = self.source.currentText()
        v.set("source", {"objects": "ingested"} if src.startswith("ingested") or not src else {"pipeline": src})
        v.set("select.cohorts", self.cohorts.checked())
        v.set("select.modality", self.modality.checked())
        v.set("select.qc", ["passed"] if self.qc_passed.isChecked() else ["passed", "failed"])
        outcomes = [{"composition": {}}] if self.composition.isChecked() else []
        if self.feature.text().strip():
            types = [t.strip() for t in self.feature_types.text().split(",") if t.strip()]
            outcomes.append({"feature": {"name": self.feature.text().strip(), **({"types": types} if types else {})}})
        v.set("design.outcomes", outcomes)
        pairs = []
        for c in self.contrasts.text().split(","):
            if "-" in c:
                a, b = (x.strip() for x in c.split("-", 1))
                pairs.append([a, b])
        v.set("design.contrasts", pairs)
        v.set("design.covariates", [x.strip() for x in self.covariates.text().split(",") if x.strip()])
        v.set("design.batch", [x.strip() for x in self.batch.text().split(",") if x.strip()])
        v.set("design.models", {"composition": self.models.checked() or ["propeller"]})
        v.set("executor", {"kind": self.executor.currentText(), "workers": self.workers.value()})

    def _check(self):
        self.gather()
        p = self.vm.problems()
        self.status_line.fail("; ".join(p)) if p else self.status_line.info("the experiment is complete")

    def _plan(self):
        self.gather()
        if self.vm.problems():
            return self._check()
        self.vm.make_plan()

    def _save(self):
        self.gather()
        path, _ = QFileDialog.getSaveFileName(self, "Save the experiment", f"{self.vm.spec['name'] or 'experiment'}.yaml",
                                              "YAML (*.yaml)")
        if path:
            Path(path).write_text(self.vm.to_yaml(), encoding="utf-8")
            self.status_line.info(f"saved {path}")

    def _load(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open an experiment", "", "YAML (*.yaml *.yml)")
        if path:
            self.load_spec(yaml.safe_load(Path(path).read_text(encoding="utf-8")))

    def load_spec(self, spec: dict):
        """Fill the form from a spec."""
        self.name.setText(spec.get("name", ""))
        if spec.get("release"):
            self.release.setCurrentText(spec["release"])
        src = spec.get("source") or {}
        self.source.setCurrentText(src.get("pipeline") or "ingested object tables")
        sel = spec.get("select") or {}
        self.cohorts.set_checked(sel.get("cohorts") or [])
        self.modality.set_checked(sel.get("modality") or [])
        self.qc_passed.setChecked(sel.get("qc", ["passed"]) == ["passed"])
        d = spec.get("design") or {}
        outs = d.get("outcomes") or []
        self.composition.setChecked(any("composition" in o for o in outs))
        feat = next((o["feature"] for o in outs if "feature" in o), None)
        self.feature.setText(feat["name"] if feat else "")
        self.feature_types.setText(", ".join((feat or {}).get("types") or []))
        self.contrasts.setText(", ".join(f"{a}-{b}" for a, b in d.get("contrasts") or []))
        self.covariates.setText(", ".join(d.get("covariates") or []))
        self.batch.setText(", ".join(d.get("batch") or []))
        self.models.set_checked(((d.get("models") or {}).get("composition")) or ["propeller"])
        self.gather()

    def _run(self):
        self.gather()
        if self.vm.problems():
            return self._check()
        job = self.vm.run()
        if job and self.ctx.navigate:
            self.ctx.navigate("runs", job=job["id"])

    def _changed(self, what):
        self.report(self.vm)
        if what == "plan" and self.vm.plan:
            p = self.vm.plan
            self.plan_text.setPlainText(p["summary"])
            self.plan_datasets.set_rows(p["datasets"])
            self.confounding.set_rows(p["confounding"])
            self.status_line.info(f"{sum(1 for d in p['datasets'] if d['selected'])} dataset(s) would be used; "
                                  f"{len(p['warnings'])} warning(s)")
        elif what == "job" and self.vm.job:
            self.status_line.info(f"started job {self.vm.job['id']}")


# ---- Runs --------------------------------------------------------------------------------


class RunsSection(Section):
    key = "runs"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.RunsVM(ctx.service)
        self.jobs = RecordsTable(["id", "kind", "name", "state", "started", "finished", "error"])
        self.runs = RecordsTable(["run_id", "pipeline", "executor", "summary", "excluded"])
        self.runs.row_selected.connect(lambda r: self.vm.open(r["run_id"]))
        self.detail = RecordsTable(["dataset", "status", "steps", "cached", "error"])
        self.auto = QCheckBox("Refresh every 2 s")
        self.auto.setChecked(True)
        self.timer = QTimer(self)
        self.timer.setInterval(2000)
        self.timer.timeout.connect(self._tick)
        _vbox(self, hbox(button("Refresh", "Read the runs and jobs again", self.vm.refresh), self.auto,
                         button("Cancel run", "Stop the selected pipeline run before each dataset's next step",
                                self._cancel)),
              QLabel("Background jobs (experiments and integrations started here)"), self.jobs,
              QLabel("Pipeline runs (from the GUI or the command line)"), self.runs,
              QLabel("Datasets of the selected run"), self.detail, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        self.vm.refresh()
        self.timer.start()
        if kw.get("job"):
            self.jobs.select_where("id", kw["job"])

    def _tick(self):
        if self.isVisible() and self.auto.isChecked():
            self.vm.refresh()
            if self.vm.current:
                self.vm.open(self.vm.current["run_id"])

    def _cancel(self):
        r = self.runs.current()
        if r:
            self.vm.cancel(r["run_id"])
            self.status_line.info(f"asked run {r['run_id']} to stop")

    def _changed(self, what):
        self.report(self.vm)
        if what == "runs":
            sel = self.jobs.current()
            self.jobs.set_rows(self.vm.jobs)
            if sel:
                self.jobs.select_where("id", sel["id"])
            self.runs.set_rows(self.vm.runs)
        elif what == "current":
            self.detail.set_rows(self.vm.datasets_table())


# ---- Results -----------------------------------------------------------------------------


class ResultsSection(Section):
    key = "results"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.ResultsVM(ctx.service)
        self.table = RecordsTable(["experiment", "run_id", "release", "finished"])
        self.table.row_selected.connect(lambda r: self.vm.open(r["experiment"], r["run_id"]))
        self.outcome, self.contrast, self.model = QComboBox(), QComboBox(), QComboBox()
        self.cell_type, self.color = QComboBox(), QComboBox()
        for c in (self.outcome, self.contrast, self.model, self.cell_type, self.color):
            c.currentIndexChanged.connect(lambda _i: self._redraw())
        self.forest, self.comp, self.volcano, self.strip = (PlotView() for _ in range(4))
        for p in (self.forest, self.comp, self.volcano, self.strip):
            p.picked.connect(self._picked)
        self.tests = RecordsTable(["outcome", "contrast", "kind", "cell_type", "feature", "model", "estimate", "ci_low",
                                   "ci_high", "p", "q", "warnings"])
        self.drill = RecordsTable(["id", "donor", "modality", "region", "qc", "group"])
        self.drill.row_activated.connect(lambda r: ctx.navigate and ctx.navigate("datasets", dataset=r["id"]))
        self.drill_title = QLabel("Click a point to see the datasets or tests behind it; double-click a dataset to open it")
        self.drill_title.setWordWrap(True)
        tabs = QTabWidget()
        tabs.addTab(self.forest, "Forest")
        tabs.addTab(self.comp, "Composition")
        tabs.addTab(self.volcano, "Volcano")
        tabs.addTab(self.strip, "Donor values")
        tabs.addTab(self.tests, "Tests")
        controls = hbox(QLabel("Outcome"), self.outcome, QLabel("Contrast"), self.contrast, QLabel("Model"), self.model,
                        QLabel("Cell type"), self.cell_type, QLabel("Colour by"), self.color)
        right = QWidget()
        _vbox(right, controls, tabs, self.drill_title, self.drill, margins=0)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(self.table)
        split.addWidget(right)
        split.setSizes([300, 800])
        _vbox(self, split, self.status_line)
        self.vm.subscribe(self._changed)

    def activate(self, **kw):
        self.vm.load()
        if kw.get("experiment"):
            self.table.select_where("run_id", kw.get("run")) or self.vm.open(kw["experiment"], kw.get("run"))

    def _fill(self, combo, values):
        combo.blockSignals(True)
        cur = combo.currentText()
        combo.clear()
        combo.addItems([str(v) for v in values])
        if cur in [str(v) for v in values]:
            combo.setCurrentText(cur)
        combo.blockSignals(False)

    def _changed(self, what):
        self.report(self.vm)
        if what == "experiments":
            self.table.set_rows(self.vm.experiments)
        elif what == "data" and self.vm.data:
            ch = self.vm.choices()
            self._fill(self.outcome, ch["outcome"])
            self._fill(self.contrast, ch["contrast"])
            self._fill(self.model, ch["model"])
            types = sorted({r.get("cell_type") for r in self.vm.data.get("features") or [] if r.get("cell_type")})
            self._fill(self.cell_type, ["(all)"] + types)
            self._fill(self.color, ["(none)", "site", "sex", "age_band"])
            self.tests.set_rows(self.vm.data.get("results") or [])
            self._redraw()
        elif what == "drill" and self.vm.drill:
            d = self.vm.drill
            self.drill_title.setText(f"<b>{d['kind']} {d['id']}</b>")
            if d.get("datasets") is not None:
                self.drill.set_rows(d["datasets"], ["id", "donor", "modality", "region", "qc", "group"])
            else:
                self.drill.set_rows(d.get("tests") or [], ["contrast", "model", "estimate", "ci_low", "ci_high", "q"])

    def _redraw(self):
        if not self.vm.data or not self.outcome.count():
            return
        o = int(self.outcome.currentText())
        c, m = self.contrast.currentText(), self.model.currentText()
        if self.vm.tests(o, c, m):
            s = self.vm.forest_spec(o, c, m)
            self.forest.show_spec(s)
            self.ctx.offer("Forest plot", s)
        if self.vm.data.get("composition"):
            s = self.vm.composition_spec(0)
            self.comp.show_spec(s)
            self.ctx.offer("Composition per donor", s)
        v = self.vm.volcano_spec(c)
        if v["data"]["values"]:
            self.volcano.show_spec(v)
            self.ctx.offer("Volcano", v)
        feats = {r["outcome"] for r in self.vm.data.get("features") or []}
        if feats:
            ct = self.cell_type.currentText()
            col = self.color.currentText()
            s = self.vm.strip_spec(min(feats), None if ct in ("", "(all)") else ct, None if col in ("", "(none)") else col)
            if s["data"]["values"]:
                self.strip.show_spec(s)
                self.ctx.offer("Donor values", s)

    def _picked(self, row, select):
        self.vm.drill_down(row, select)


# ---- Integration -------------------------------------------------------------------------


class IntegrationSection(Section):
    key = "integration"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.IntegrationVM(ctx.service)
        # mapping editor
        self.nodes = RecordsTable(["name", "cl", "parent", "depth", "path"])
        self.node_name, self.node_cl, self.node_parent = QLineEdit(), QLineEdit(), QComboBox()
        self.node_cl.setPlaceholderText("type to look up the Cell Ontology, e.g. podocyte")
        self.cl_completer = QCompleter([])
        self.cl_completer.setCaseSensitivity(Qt.CaseInsensitive)
        self.cl_completer.setFilterMode(Qt.MatchContains)
        self.node_cl.setCompleter(self.cl_completer)
        self.node_cl.textEdited.connect(self._lookup)
        self.labels = RecordsTable(["source", "label", "objects", "datasets", "to", "status", "reason"])
        self.map_to = QComboBox()
        self.reason = QLineEdit()
        self.reason.setPlaceholderText("why a label is left unmapped")
        self.check_text = QLabel()
        self.check_text.setWordWrap(True)
        editor = QWidget()
        addnode = hbox(QLabel("Node"), self.node_name, QLabel("CL"), self.node_cl, QLabel("Parent"), self.node_parent,
                       button("Add", "Add this node to the hierarchy", self._add_node),
                       button("Remove", "Remove the selected node", self._remove_node))
        mapper = hbox(QLabel("Map the selected label to"), self.map_to, self.reason,
                      button("Set", "Map the selected label (or leave it unmapped, with the reason)", self._map))
        _vbox(editor, hbox(button("Open hierarchy…", "Load a hierarchy YAML (nodes and mappings)", self._open_h),
                           button("Save hierarchy…", "Save the hierarchy and mappings as YAML", self._save_h)),
              QLabel("Atlas cell type hierarchy"), self.nodes, addnode, self.check_text,
              QLabel("Labels found in the object tables"), self.labels, mapper, margins=0)
        # results
        self.runs = RecordsTable(["integration", "run_id", "donors", "present", "unmapped_objects"])
        self.runs.row_selected.connect(self._open_run)
        self.table = RecordsTable()
        self.missing = RecordsTable(["donor", "group", "modality", "status", "reason", "datasets", "objects"])
        self.depth, self.node = QComboBox(), QComboBox()
        self.depth.currentIndexChanged.connect(lambda _i: self._nodes())
        self.node.currentIndexChanged.connect(lambda _i: self._concordance())
        self.scatter, self.ba, self.bias = PlotView(size=(4.5, 3.5)), PlotView(size=(4.5, 3.5)), PlotView()
        self.scatter.picked.connect(lambda row, sel: ctx.navigate and ctx.navigate("atlas", text=row.get("donor")))
        conc = QWidget()
        plots = QWidget()
        pl = QHBoxLayout(plots)
        pl.addWidget(self.scatter)
        pl.addWidget(self.ba)
        _vbox(conc, hbox(QLabel("Depth"), self.depth, QLabel("Node"), self.node), plots, self.bias, margins=0)
        res = QTabWidget()
        res.addTab(conc, "Concordance")
        res.addTab(self.table, "Donor × modality table")
        res.addTab(self.missing, "Missingness")
        # neighbourhoods (E3.8)
        self.niche_mod, self.niche_ds, self.niche_pick = QComboBox(), QComboBox(), QComboBox()
        self.niche_mod.currentIndexChanged.connect(lambda _i: self._niche_reload())
        self.niche_ds.currentIndexChanged.connect(lambda _i: self._niche_map())
        self.niche_pick.currentIndexChanged.connect(lambda _i: self._niche_concordance())
        self.niche_comp, self.niche_abund = PlotView(size=(4.5, 3.5)), PlotView(size=(4.5, 3.5))
        self.niche_mapv = PlotView(size=(4.5, 4.5))
        self.niche_sc, self.niche_ba = PlotView(size=(4.5, 3.5)), PlotView(size=(4.5, 3.5))
        self.niche_abund.picked.connect(self._niche_donor)
        self.niche_comp.picked.connect(lambda row, sel: self._set_combo(self.niche_pick, row.get("niche")))
        self.factors = RecordsTable(["type", "factor", "low", "high", "supported", "applied", "donors"])
        niches = QWidget()
        top, bottom = QWidget(), QWidget()
        tl, bl = QHBoxLayout(top), QHBoxLayout(bottom)
        for w in (self.niche_comp, self.niche_abund, self.niche_mapv):
            tl.addWidget(w)
        for w in (self.niche_sc, self.niche_ba):
            bl.addWidget(w)
        _vbox(niches, hbox(QLabel("Modality"), self.niche_mod, QLabel("Section"), self.niche_ds,
                           QLabel("Niche"), self.niche_pick), top, bottom,
              QLabel("Spot bias factors (Visium against the cell-resolved modality)"), self.factors, margins=0)
        self.niche_tab = niches
        res.addTab(niches, "Neighbourhoods")
        self._niche_run = None
        results = QWidget()
        _vbox(results, QLabel("Integration runs"), self.runs, res, margins=0)
        tabs = QTabWidget()
        tabs.addTab(editor, "Mapping editor")
        tabs.addTab(results, "Results")
        _vbox(self, tabs, self.status_line)
        self.vm.subscribe(self._changed)
        self._loaded = False

    def activate(self, **kw):
        if not self._loaded:
            self._loaded = True
            self.vm.load(self.ctx.release)
            if self.vm.runs and not self.vm.hierarchy["nodes"]:
                # start from the newest run's hierarchy, if any
                last = self.vm.runs[-1]
                spec_path = Path(last["folder"]) / "integration.yaml"
                if spec_path.exists():
                    self.vm.set_hierarchy(yaml.safe_load(spec_path.read_text(encoding="utf-8"))["hierarchy"])

    def _lookup(self, text):
        if len(text) >= 3:
            hits = self.vm.lookup(text)
            from qtpy.QtCore import QStringListModel
            self.cl_completer.setModel(QStringListModel([f"{h['id']} {h['label']}" for h in hits]))

    def _add_node(self):
        cl = self.node_cl.text().strip().split(" ")[0]
        parent = self.node_parent.currentText() or None
        self.vm.add_node(self.node_name.text().strip(), cl, parent if parent != "(root)" else None)

    def _remove_node(self):
        r = self.nodes.current()
        if r:
            self.vm.remove_node(r["name"])

    def _map(self):
        r = self.labels.current()
        if not r:
            return
        to = self.map_to.currentText()
        self.vm.map_label(r["source"], r["label"], None if to == "(unmapped)" else to, self.reason.text().strip())

    def _open_h(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open a hierarchy", "", "YAML (*.yaml *.yml)")
        if path:
            self.vm.set_hierarchy(yaml.safe_load(Path(path).read_text(encoding="utf-8")))

    def _save_h(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save the hierarchy", "hierarchy.yaml", "YAML (*.yaml)")
        if path:
            Path(path).write_text(self.vm.hierarchy_yaml(), encoding="utf-8")

    def _changed(self, what):
        self.report(self.vm)
        if what == "labels":
            self.runs.set_rows(self.vm.runs)
        if what in ("labels", "hierarchy"):
            cr = self.vm.check_result or {}
            self.nodes.set_rows(cr.get("nodes") or [{"name": n["name"], "cl": n["cl"], "parent": n.get("parent")}
                                                    for n in self.vm.hierarchy["nodes"]])
            names = [n["name"] for n in self.vm.hierarchy["nodes"]]
            for combo, extra in ((self.node_parent, "(root)"), (self.map_to, "(unmapped)")):
                combo.clear()
                combo.addItems([extra] + names)
            self.labels.set_rows(self.vm.label_table())
            if cr.get("ok") is False:
                self.check_text.setText(f"<span style='color:#c0392b'>{cr['error']}</span>")
            else:
                n_un = sum(1 for r in self.vm.label_table() if r["status"] == "no mapping")
                self.check_text.setText(f"{len(names)} node(s); {n_un} label(s) without a mapping"
                                        + "".join(f"<br>note: {i}" for i in cr.get("issues") or []))
        elif what == "data" and self.vm.data:
            d = self.vm.data
            self.table.set_rows(d["donor_table"])
            self.missing.set_rows(d["missingness"])
            self.depth.blockSignals(True)
            self.depth.clear()
            self.depth.addItems([str(x) for x in sorted({r["depth"] for r in d["concordance"]})])
            self.depth.blockSignals(False)
            self._nodes()

    def _nodes(self):
        if not self.depth.count():
            return
        depth = int(self.depth.currentText())
        self.node.blockSignals(True)
        self.node.clear()
        self.node.addItems([r["node"] for r in self.vm.nodes_with_concordance(depth)])
        self.node.blockSignals(False)
        s = self.vm.bias_forest(depth)
        self.bias.show_spec(s)
        self.ctx.offer("Concordance bias", s)
        self._concordance()

    def _concordance(self):
        if not self.node.count():
            return
        sc, ba = self.vm.concordance_specs(self.node.currentText(), int(self.depth.currentText()))
        self.scatter.show_spec(sc)
        self.ba.show_spec(ba)
        self.ctx.offer("Concordance scatter", sc)
        self.ctx.offer("Bland–Altman", ba)

    # -- neighbourhoods --

    def _open_run(self, r):
        self.vm.open(r["integration"], r["run_id"])
        self._niche_run = (r["integration"], r["run_id"])
        self.niche_tab.setEnabled(self._has_niches(r))
        if self.niche_tab.isEnabled():
            self._niche_reload(first=True)

    @staticmethod
    def _has_niches(r):
        return (Path(r.get("folder") or "") / "niches.csv").exists()

    @staticmethod
    def _set_combo(combo, text):
        if text is not None and combo.findText(str(text)) >= 0:
            combo.setCurrentIndex(combo.findText(str(text)))

    def _niche_reload(self, first=False):
        if not self._niche_run:
            return
        mod = None if first else (self.niche_mod.currentText() or None)
        d = self.vm.niches(*self._niche_run, modality=mod)
        if not d:
            return
        if first:
            for combo, items in ((self.niche_mod, d["modalities"]), (self.niche_pick, d["definition"]["names"])):
                combo.blockSignals(True)
                combo.clear()
                combo.addItems(items)
                combo.blockSignals(False)
            self._set_combo(self.niche_mod, d["modality"])
        base = d["modality"].split(":")[0]
        self.niche_ds.blockSignals(True)
        self.niche_ds.clear()
        self.niche_ds.addItems(["(none)"] + [r["dataset"] for r in d["datasets"] if r["modality"] == base])
        self.niche_ds.blockSignals(False)
        self.niche_comp.show_spec(d["specs"]["composition"])
        self.niche_abund.show_spec(d["specs"]["abundance"])
        self.ctx.offer("Niche composition", d["specs"]["composition"])
        self.ctx.offer("Niche abundance", d["specs"]["abundance"])
        self.factors.set_rows(d.get("factors") or [])
        self._niche_concordance()

    def _niche_donor(self, row, sel):
        ds = self.vm.dataset_of(row.get("donor"), self.niche_mod.currentText())
        self._set_combo(self.niche_ds, ds)

    def _niche_map(self):
        ds = self.niche_ds.currentText()
        if not self._niche_run or not ds or ds == "(none)":
            return
        d = self.vm.niches(*self._niche_run, modality=self.niche_mod.currentText() or None, dataset=ds)
        if d and d.get("map_spec"):
            self.niche_mapv.show_spec(d["map_spec"])
            self.ctx.offer("Niche map", d["map_spec"])

    def _niche_concordance(self):
        niche = self.niche_pick.currentText()
        if not niche:
            return
        try:
            sc, ba = self.vm.niche_concordance_specs(niche)
        except ValueError:
            return
        self.niche_sc.show_spec(sc)
        self.niche_ba.show_spec(ba)
        self.ctx.offer("Niche concordance", sc)


# ---- Export ------------------------------------------------------------------------------


class ExportSection(Section):
    key = "export"

    def __init__(self, ctx):
        super().__init__(ctx)
        self.vm = vm.ExportVM(ctx.service)
        self.plots = QComboBox()
        self.preview = PlotView()
        self.plots.currentIndexChanged.connect(self._show)
        self.runs = RecordsTable(["experiment", "run_id", "folder"])
        _vbox(self, QLabel("Figures shown in the other sections"), hbox(self.plots,
              button("Save figure…", "Save the figure as SVG, PNG or PDF", self._figure),
              button("Save specification…", "Save the plot specification (Vega-Lite JSON)", self._spec)),
              self.preview, QLabel("Experiment runs"), self.runs,
              hbox(button("Save report…", "Save the run's statistics report (Markdown)", self._report),
                   button("Save tables…", "Save the run's statistics results as CSV", self._tables),
                   button("RO-Crate…", "Copy the run folder with an RO-Crate description", self._crate)),
              self.status_line)

    def activate(self, **kw):
        self.plots.blockSignals(True)
        self.plots.clear()
        self.plots.addItems(list(self.ctx.plots))
        self.plots.blockSignals(False)
        self._show()
        self.runs.set_rows(self.ctx.service.experiments())

    def _current(self):
        return self.ctx.plots.get(self.plots.currentText())

    def _show(self, *_):
        s = self._current()
        self.preview.show_spec(s) if s else self.preview.clear()

    def save_figure(self, path):
        out = self.vm.figure(self._current(), path)
        self.status_line.info(f"saved {out}")
        return out

    def _figure(self):
        if not self._current():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save the figure", "figure.svg", "Figures (*.svg *.png *.pdf)")
        if path:
            self.save_figure(path)

    def _spec(self):
        if not self._current():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save the specification", "figure.vl.json", "JSON (*.json)")
        if path:
            self.vm.spec_json(self._current(), path)
            self.status_line.info(f"saved {path}")

    def _run(self):
        r = self.runs.current()
        if not r:
            self.status_line.fail("choose an experiment run")
        return r

    def _report(self):
        r = self._run()
        if not r:
            return
        data = self.ctx.service.experiment_results(r["experiment"], r["run_id"])
        if not data.get("report_md"):
            self.status_line.fail("this run has no statistics report")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save the report", "report.md", "Markdown (*.md)")
        if path:
            Path(path).write_text(data["report_md"], encoding="utf-8")
            self.status_line.info(f"saved {path}")

    def _tables(self):
        r = self._run()
        if not r:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save the results", "results.csv", "CSV (*.csv)")
        if path:
            data = self.ctx.service.experiment_results(r["experiment"], r["run_id"])
            self.vm.table(data.get("results") or [], path)
            self.status_line.info(f"saved {path}")

    def _crate(self):
        r = self._run()
        if not r:
            return
        out = QFileDialog.getExistingDirectory(self, "Choose an empty folder's parent")
        if out:
            target = Path(out) / f"{r['experiment']}-{r['run_id']}"
            try:
                self.vm.crate(r["folder"], target)
                self.status_line.info(f"wrote {target}")
            except (OSError, FileExistsError) as e:
                self.status_line.fail(str(e))


SECTION_CLASSES = {c.key: c for c in (AtlasSection, CohortsSection, DatasetsSection, GenesSection, AnalysesSection,
                                      PipelinesSection,
                                      DesignerSection, RunsSection, ResultsSection, IntegrationSection, ExportSection)}
