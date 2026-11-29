"""The user guide (gui/manual/README.md, installed with the package) in a window with Find,
like IBIF napari's guide (Help > metaatlas user guide)."""
from __future__ import annotations

from pathlib import Path

from qtpy.QtCore import Qt
from qtpy.QtGui import QTextDocument
from qtpy.QtWidgets import QHBoxLayout, QLineEdit, QPushButton, QTextBrowser, QVBoxLayout, QWidget

GUIDE = Path(__file__).with_name("manual") / "README.md"
TITLE = "metaatlas user guide"


class GuideWindow(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent, Qt.Window)
        self.setWindowTitle(TITLE)
        self.resize(900, 800)
        lay = QVBoxLayout(self)
        bar = QHBoxLayout()
        self.find_box = QLineEdit()
        self.find_box.setPlaceholderText("Find in the guide… (Enter for the next match)")
        self.find_box.returnPressed.connect(self.find_next)
        bar.addWidget(self.find_box, 1)
        top = QPushButton("Contents")
        top.setToolTip("Back to the start of the guide")
        top.clicked.connect(lambda: self.browser.verticalScrollBar().setValue(0))
        bar.addWidget(top)
        lay.addLayout(bar)
        self.browser = QTextBrowser()
        self.browser.setOpenExternalLinks(True)
        self.browser.setSearchPaths([str(GUIDE.parent)])
        text = GUIDE.read_text(encoding="utf-8") if GUIDE.exists() else "# The user guide is not installed"
        self.browser.setMarkdown(text)
        lay.addWidget(self.browser)

    def find_next(self):
        text = self.find_box.text()
        if text and not self.browser.find(text):
            self.browser.moveCursor(self.browser.textCursor().Start)
            self.browser.find(text)
        return self.browser.textCursor().hasSelection()


_ = QTextDocument
