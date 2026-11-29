"""Small Qt building blocks shared by the sections: record tables, check lists, a status line,
and the plot view (a plot specification drawn with matplotlib, clickable)."""
from __future__ import annotations

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import (
    QAbstractItemView,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QToolTip,
    QVBoxLayout,
    QWidget,
)


def fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.4g}"
    if isinstance(v, (list, tuple)):
        return ", ".join(fmt(x) for x in v)
    if isinstance(v, dict):
        return ", ".join(f"{k}: {fmt(x)}" for k, x in v.items())
    return str(v)


class RecordsTable(QTableWidget):
    """A read-only table of records (list of dicts); `row_activated` gives the record."""

    row_activated = Signal(dict)      # double-click
    row_selected = Signal(dict)       # selection changed

    def __init__(self, columns=None, parent=None):
        super().__init__(parent)
        self.columns = list(columns or [])
        self.rows: list[dict] = []
        self.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.setSelectionMode(QAbstractItemView.SingleSelection)
        self.setAlternatingRowColors(True)
        self.verticalHeader().setVisible(False)
        self.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.horizontalHeader().setStretchLastSection(True)
        self.cellDoubleClicked.connect(lambda r, _c: self.row_activated.emit(self.rows[r]))
        self.itemSelectionChanged.connect(self._sel)

    def _sel(self):
        r = self.current()
        if r is not None:
            self.row_selected.emit(r)

    def set_rows(self, rows, columns=None):
        self.rows = list(rows or [])
        cols = list(columns or self.columns or (list(self.rows[0].keys()) if self.rows else []))
        self.columns = cols
        self.setSortingEnabled(False)
        self.clear()
        self.setColumnCount(len(cols))
        self.setHorizontalHeaderLabels([c.replace("_", " ") for c in cols])
        self.setRowCount(len(self.rows))
        for i, r in enumerate(self.rows):
            for j, c in enumerate(cols):
                v = r.get(c)
                item = QTableWidgetItem(fmt(v))
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    item.setData(Qt.UserRole, v)
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.setItem(i, j, item)
        self.resizeColumnsToContents()

    def current(self):
        r = self.currentRow()
        return self.rows[r] if 0 <= r < len(self.rows) else None

    def select_where(self, key, value):
        for i, r in enumerate(self.rows):
            if r.get(key) == value:
                self.selectRow(i)
                return True
        return False


class CheckList(QListWidget):
    """A list of checkable items; `checked()` gives the checked values."""

    changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.itemChanged.connect(lambda _i: self.changed.emit())

    def set_items(self, values, checked=()):
        self.blockSignals(True)
        self.clear()
        for v in values:
            it = QListWidgetItem(str(v))
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if v in checked else Qt.Unchecked)
            it.setData(Qt.UserRole, v)
            self.addItem(it)
        self.blockSignals(False)

    def checked(self):
        return [self.item(i).data(Qt.UserRole) for i in range(self.count()) if self.item(i).checkState() == Qt.Checked]

    def set_checked(self, values):
        self.blockSignals(True)
        for i in range(self.count()):
            it = self.item(i)
            it.setCheckState(Qt.Checked if it.data(Qt.UserRole) in values else Qt.Unchecked)
        self.blockSignals(False)
        self.changed.emit()


class Status(QLabel):
    """A one-line status: information, or an error in red."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWordWrap(True)
        self.setTextInteractionFlags(Qt.TextSelectableByMouse)

    def info(self, text):
        self.setStyleSheet("")
        self.setText(text)

    def fail(self, text):
        self.setStyleSheet("color: #c0392b;")
        self.setText(text)


def button(text, tip, slot):
    b = QPushButton(text)
    b.setToolTip(tip)
    b.clicked.connect(lambda _=False: slot())
    return b


def hbox(*widgets, stretch=True):
    w = QWidget()
    lay = QHBoxLayout(w)
    lay.setContentsMargins(0, 0, 0, 0)
    for x in widgets:
        lay.addWidget(x) if isinstance(x, QWidget) else lay.addLayout(x)
    if stretch:
        lay.addStretch(1)
    return w


class PlotView(QWidget):
    """A plot specification drawn with matplotlib. Clicking a mark emits `picked(row, select)`;
    hovering shows the specification's tooltip fields."""

    picked = Signal(dict, dict)

    def __init__(self, parent=None, size=(6.5, 4.0)):
        super().__init__(parent)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        self.figure = Figure(figsize=size)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setMinimumHeight(260)
        self.spec = None
        self.drawn = None
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.canvas)
        self.canvas.mpl_connect("pick_event", self._pick)
        self.canvas.mpl_connect("motion_notify_event", self._hover)

    def show_spec(self, spec):
        from .mplrender import draw
        self.spec = spec
        self.drawn = draw(spec, self.figure)
        self.canvas.draw_idle()

    def clear(self):
        self.figure.clear()
        self.spec = self.drawn = None
        self.canvas.draw_idle()

    def _pick(self, event):
        if not self.drawn:
            return
        ind = getattr(event, "ind", None)
        idx = int(ind[0]) if ind is not None and len(ind) else 0
        row = self.drawn.row(event.artist, idx)
        if row is not None:
            self.picked.emit(row, self.drawn.select or {})

    def row_at(self, x, y):
        """The data row under display point (x, y), if any (also used by tests)."""
        if not self.drawn:
            return None
        from matplotlib.backend_bases import MouseEvent
        ev = MouseEvent("motion_notify_event", self.canvas, x, y)
        for artist, rows in self.drawn.hits:
            hit, info = artist.contains(ev)
            if hit:
                ind = info.get("ind") if info else None
                i = int(ind[0]) if ind is not None and len(ind) else 0
                return rows[i] if i < len(rows) else None
        return None

    def _hover(self, event):
        if event.x is None or not self.spec:
            return
        row = self.row_at(event.x, event.y)
        if row is None:
            QToolTip.hideText()
            return
        fields = []
        for layer in self.spec.get("layer") or [self.spec]:
            for t in (layer.get("encoding") or {}).get("tooltip") or []:
                if t.get("field") and t["field"] not in fields:
                    fields.append(t["field"])
        text = "<br>".join(f"<b>{f}</b>: {fmt(row.get(f))}" for f in fields if f in row)
        if text:
            from qtpy.QtGui import QCursor
            QToolTip.showText(QCursor.pos(), text, self.canvas)
