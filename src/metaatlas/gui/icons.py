"""Section icons, drawn with QPainter (no image files): simple line drawings in IBIF napari's
style, legible on dark and light themes."""
from __future__ import annotations

from qtpy.QtCore import QPointF, QRectF, Qt
from qtpy.QtGui import QColor, QIcon, QPainter, QPainterPath, QPen, QPixmap

SIZE = 64
INK = QColor(70, 130, 230)
INK2 = QColor(216, 96, 59)


def _canvas():
    pm = QPixmap(SIZE, SIZE)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    p.setPen(QPen(INK, 4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
    return pm, p


def _atlas(p):
    p.drawEllipse(QPointF(32, 12), 6, 6)
    for x in (14, 32, 50):
        p.drawLine(QPointF(32, 18), QPointF(x, 34))
        p.drawEllipse(QPointF(x, 40), 6, 6)
    for x in (8, 20):
        p.drawLine(QPointF(14, 46), QPointF(x, 52))
    p.drawRect(QRectF(4, 52, 8, 8))
    p.drawRect(QRectF(16, 52, 8, 8))


def _cohorts(p):
    for x, c in ((20, INK), (44, INK2)):
        p.setPen(QPen(c, 4, Qt.SolidLine, Qt.RoundCap))
        p.drawEllipse(QPointF(x, 20), 8, 8)
        path = QPainterPath()
        path.moveTo(x - 14, 56)
        path.cubicTo(x - 14, 36, x + 14, 36, x + 14, 56)
        p.drawPath(path)


def _datasets(p):
    for i, y in enumerate((14, 26, 38)):
        p.setPen(QPen(INK if i < 2 else INK2, 4))
        p.drawRoundedRect(QRectF(10 + i * 4, y, 36, 18), 3, 3)


def _pipelines(p):
    for x, y in ((12, 32), (32, 14), (32, 50), (52, 32)):
        p.drawEllipse(QPointF(x, y), 6, 6)
    p.drawLine(QPointF(17, 28), QPointF(27, 18))
    p.drawLine(QPointF(17, 36), QPointF(27, 46))
    p.drawLine(QPointF(37, 18), QPointF(47, 28))
    p.drawLine(QPointF(37, 46), QPointF(47, 36))


def _designer(p):
    p.drawRect(QRectF(12, 8, 40, 50))
    for y in (20, 32, 44):
        p.drawLine(QPointF(20, y), QPointF(44, y))
    p.setPen(QPen(INK2, 4, Qt.SolidLine, Qt.RoundCap))
    p.drawLine(QPointF(40, 50), QPointF(58, 32))


def _runs(p):
    path = QPainterPath()
    path.moveTo(16, 10)
    path.lineTo(50, 32)
    path.lineTo(16, 54)
    path.closeSubpath()
    p.drawPath(path)
    p.setPen(QPen(INK2, 4, Qt.SolidLine, Qt.RoundCap))
    p.drawLine(QPointF(8, 60), QPointF(40, 60))


def _results(p):
    p.drawLine(QPointF(32, 6), QPointF(32, 58))
    for y, a, b in ((14, 14, 40), (30, 30, 56), (46, 8, 30)):
        p.setPen(QPen(INK, 4, Qt.SolidLine, Qt.RoundCap))
        p.drawLine(QPointF(a, y), QPointF(b, y))
        p.setPen(QPen(INK2, 4))
        p.setBrush(INK2)
        p.drawEllipse(QPointF((a + b) / 2, y), 4, 4)
        p.setBrush(Qt.NoBrush)


def _integration(p):
    p.drawEllipse(QPointF(24, 32), 16, 16)
    p.setPen(QPen(INK2, 4))
    p.drawEllipse(QPointF(40, 32), 16, 16)


def _export(p):
    p.drawRect(QRectF(10, 22, 34, 34))
    p.setPen(QPen(INK2, 4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
    p.drawLine(QPointF(30, 36), QPointF(56, 10))
    p.drawLine(QPointF(40, 10), QPointF(56, 10))
    p.drawLine(QPointF(56, 10), QPointF(56, 26))


def _genes(p):
    for i, x in enumerate((14, 32, 50)):                  # a dot plot: dots of different sizes
        for j, y in enumerate((14, 32, 50)):
            r = (2, 4, 7)[(i + 2 * j) % 3]
            p.setPen(QPen(INK if (i + j) % 2 else INK2, 3))
            p.setBrush(INK if (i + j) % 2 else INK2)
            p.drawEllipse(QPointF(x, y), r, r)
    p.setBrush(Qt.NoBrush)


DRAW = {"genes": _genes, "atlas": _atlas, "cohorts": _cohorts, "datasets": _datasets, "pipelines": _pipelines, "designer": _designer,
        "runs": _runs, "results": _results, "integration": _integration, "export": _export}


def icon(key) -> QIcon:
    pm, p = _canvas()
    DRAW.get(key, _datasets)(p)
    p.end()
    return QIcon(pm)
