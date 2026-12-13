"""The metaatlas panel (task M7.1): one row of icon buttons that switches between the sections,
like IBIF napari's panel. Each button's name and what it does are in its tooltip; the current
section's name is shown above it. It runs in its own window (`metaatlas gui`) or docks into
napari (`dock(viewer, service)`).
"""
from __future__ import annotations

from dataclasses import dataclass

from qtpy.QtCore import QSize
from qtpy.QtWidgets import (
    QButtonGroup,
    QFrame,
    QHBoxLayout,
    QLabel,
    QStackedWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .icons import icon
from .sections import SECTION_CLASSES, AppContext

ICON_SIZE = 36
BUTTON_STYLE = """
QToolButton { border: 1px solid transparent; border-radius: 6px; padding: 3px; }
QToolButton:hover:enabled { background-color: rgba(128, 128, 128, 0.25); }
QToolButton:checked { background-color: rgba(70, 130, 230, 0.35); border-color: rgba(70, 130, 230, 0.9); }
"""


@dataclass(frozen=True)
class Section:
    key: str
    title: str
    tip: str


SECTIONS = (
    Section("atlas", "Atlas", "Browse the atlas: cohorts, donors, specimens, regions and datasets, with filters, "
            "and the donor × modality coverage grid"),
    Section("cohorts", "Cohorts", "Build cohorts from a donor list or a query, and compare their covariate balance "
            "(sex, age, site)"),
    Section("datasets", "Datasets", "A dataset's metadata, files and checksums, channels and markers, object table "
            "and results; open it in IBIF napari"),
    Section("genes", "Genes", "Genes across datasets: dot plot and heat map of marker genes, and a gene per type and "
            "cohort with one point per donor and its pseudobulk test"),
    Section("analyses", "Analyses", "Unsupervised analysis runs: the embedding by cluster, donor, batch, gene, state or "
            "pseudotime; cluster stability, markers and flags; lineages with each donor's progression and genes "
            "along pseudotime per cohort"),
    Section("pipelines", "Pipelines", "The pipeline registry: versions, specs and input contracts, differences "
            "between versions; import from IBIF napari or vtea-core"),
    Section("designer", "Experiment designer", "Design a comparison experiment step by step, see the plan (datasets, "
            "cost, batch confounding) and run it"),
    Section("runs", "Runs", "Progress of pipeline runs and background jobs, per dataset; cancel a run"),
    Section("results", "Results", "Forest, composition, volcano and donor plots of an experiment run; click a point "
            "for the donors and datasets behind it"),
    Section("integration", "Integration", "The cell type hierarchy and mapping editor (with Cell Ontology lookup), "
            "the donor × modality table and concordance between modalities"),
    Section("export", "Export", "Save figures (SVG, PNG, PDF) and their specifications, reports, tables and an "
            "RO-Crate of a run"),
)
DEFAULT = "atlas"


class MetaAtlasPanel(QWidget):
    """All sections in one panel, chosen with icon buttons."""

    def __init__(self, service, release=None, napari_viewer=None):
        super().__init__()
        self.ctx = AppContext(service, release, navigate=self.show_section, napari_viewer=napari_viewer)
        self.ctx.status = lambda text: self.pages[self.current_section()].status_line.info(text)
        self.pages, self.buttons = {}, {}
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        bar = QHBoxLayout()
        bar.setSpacing(2)
        self._group = QButtonGroup(self)
        self._group.setExclusive(True)
        self.stack = QStackedWidget()
        self._index = {}
        for s in SECTIONS:
            b = QToolButton()
            b.setIcon(icon(s.key))
            b.setIconSize(QSize(ICON_SIZE, ICON_SIZE))
            b.setAutoRaise(True)
            b.setCheckable(True)
            b.setStyleSheet(BUTTON_STYLE)
            b.setAccessibleName(s.title)
            b.setObjectName(f"metaatlas_{s.key}")
            b.setToolTip(f"<b>{s.title}</b><br>{s.tip}")
            b.clicked.connect(lambda _=False, key=s.key: self.show_section(key))
            self._group.addButton(b)
            self.buttons[s.key] = b
            bar.addWidget(b)
            page = SECTION_CLASSES[s.key](self.ctx)
            self.pages[s.key] = page
            self._index[s.key] = self.stack.addWidget(page)
        bar.addStretch(1)
        help_button = QToolButton()
        help_button.setText("?")
        help_button.setToolTip("<b>User guide</b><br>The metaatlas user guide, with a search box")
        help_button.clicked.connect(self.show_guide)
        bar.addWidget(help_button)
        layout.addLayout(bar)
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        line.setFrameShadow(QFrame.Sunken)
        layout.addWidget(line)
        self.title = QLabel()
        font = self.title.font()
        font.setBold(True)
        font.setPointSizeF(font.pointSizeF() * 1.15)
        self.title.setFont(font)
        layout.addWidget(self.title)
        layout.addWidget(self.stack, 1)
        self._guide = None
        self.show_section(DEFAULT)

    def show_section(self, key, **kwargs):
        """Switch to a section (see SECTIONS), passing navigation arguments; returns its widget."""
        if key not in self._index:
            raise ValueError(f"{key!r} is not a section")
        self.stack.setCurrentIndex(self._index[key])
        self.buttons[key].setChecked(True)
        self.title.setText(next(s.title for s in SECTIONS if s.key == key))
        page = self.pages[key]
        page.activate(**kwargs)
        return page

    def current_section(self):
        i = self.stack.currentIndex()
        return next(k for k, j in self._index.items() if j == i)

    def show_guide(self):
        from .guide import GuideWindow
        if self._guide is None:
            self._guide = GuideWindow()
        self._guide.show()
        self._guide.raise_()
        return self._guide


def dock(viewer, service, release=None):
    """Dock the panel into a napari viewer; "Open in IBIF napari" then uses that viewer."""
    panel = MetaAtlasPanel(service, release, napari_viewer=viewer)
    viewer.window.add_dock_widget(panel, name="metaatlas", area="right")
    return panel
