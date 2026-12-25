"""Generate small anti-aliased UI control PNGs (@1x and @2x) for QSS indicators.

Run from repository root:
    python assets/ui/make_ui_icons.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from PySide6.QtCore import QPointF, Qt  # noqa: E402
from PySide6.QtGui import QColor, QGuiApplication, QImage, QPainter, QPen  # noqa: E402

from bonddos.gui.theme import TEXT_2  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent


def _render(name: str, draw_fn, size: int = 12, dpr: int = 1) -> None:
    px = size * dpr
    img = QImage(px, px, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(Qt.GlobalColor.transparent)
    p = QPainter(img)
    try:
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.scale(dpr, dpr)
        draw_fn(p)
    finally:
        p.end()
    suffix = "" if dpr == 1 else f"@{dpr}x"
    img.save(str(OUT_DIR / f"{name}{suffix}.png"), "PNG")


def _chevron_down(color: str):
    def fn(p: QPainter):
        pen = QPen(QColor(color), 1.6)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        p.drawPolyline([QPointF(2.5, 4.3), QPointF(6.0, 7.8), QPointF(9.5, 4.3)])
    return fn


def _chevron_up(color: str):
    def fn(p: QPainter):
        pen = QPen(QColor(color), 1.6)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        p.drawPolyline([QPointF(2.5, 7.7), QPointF(6.0, 4.2), QPointF(9.5, 7.7)])
    return fn


def _tick(color: str):
    def fn(p: QPainter):
        pen = QPen(QColor(color), 1.9)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        p.drawPolyline([QPointF(2.4, 6.2), QPointF(5.0, 8.8), QPointF(9.6, 3.6)])
    return fn


def _minus(color: str):
    def fn(p: QPainter):
        pen = QPen(QColor(color), 1.9)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        p.setPen(pen)
        p.drawLine(QPointF(2.8, 6.0), QPointF(9.2, 6.0))
    return fn


def main() -> None:
    QGuiApplication.instance() or QGuiApplication([])
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    specs = {
        "chevron_down": _chevron_down(TEXT_2),
        "chevron_up": _chevron_up(TEXT_2),
        "chevron_down_disabled": _chevron_down("#B5C0CC"),
        "tick": _tick("#FFFFFF"),
        "minus": _minus("#FFFFFF"),
    }
    for name, fn in specs.items():
        _render(name, fn, size=12, dpr=1)
        _render(name, fn, size=12, dpr=2)
    print(f"Generated {len(specs) * 2} icons in {OUT_DIR}")


if __name__ == "__main__":
    main()
