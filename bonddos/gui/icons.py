"""Runtime-drawn line icons via QPainter (no SVG plugin required)."""
from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPainterPath, QPen, QPixmap

from .theme import TEXT_2

ICONS: tuple[str, ...] = (
    "dos",
    "cohp",
    "charge",
    "structure",
    "gamma",
    "bands",
    "compare",
    "input",
    "method",
    "log",
    "refresh",
    "home",
    "back",
    "forward",
    "pan",
    "zoom",
    "layout",
    "curves",
    "save",
    "style",
    "export",
    "folder",
    "close",
)


def _pen(color: QColor, width: float = 1.6) -> QPen:
    pen = QPen(color, width)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    return pen


def _draw_icon(p: QPainter, name: str, color: QColor) -> None:
    """Draw in a 20x20 logical coordinate box."""
    p.setPen(_pen(color, 1.6))
    p.setBrush(Qt.BrushStyle.NoBrush)

    if name == "dos":
        path = QPainterPath(QPointF(2.5, 15.5))
        path.cubicTo(QPointF(5.5, 15.5), QPointF(6.2, 4.5), QPointF(8.3, 4.5))
        path.cubicTo(QPointF(10.0, 4.5), QPointF(10.4, 12.2), QPointF(12.2, 12.2))
        path.cubicTo(QPointF(14.0, 12.2), QPointF(14.8, 7.5), QPointF(16.0, 7.5))
        path.cubicTo(QPointF(17.0, 7.5), QPointF(17.3, 15.5), QPointF(18.0, 15.5))
        p.drawPath(path)
        p.drawLine(QPointF(2.5, 16.0), QPointF(18.0, 16.0))
    elif name == "cohp":
        # Vertical energy axis + mirrored bonding/antibonding curve
        p.drawLine(QPointF(10.0, 2.8), QPointF(10.0, 17.2))
        path = QPainterPath(QPointF(10.0, 3.5))
        path.cubicTo(QPointF(16.5, 4.8), QPointF(16.2, 8.2), QPointF(10.0, 9.6))
        path.cubicTo(QPointF(4.0, 11.2), QPointF(4.2, 14.8), QPointF(10.0, 16.5))
        p.drawPath(path)
    elif name == "charge":
        p.drawEllipse(QRectF(3.5, 3.5, 13.0, 13.0))
        p.drawLine(QPointF(10.0, 7.0), QPointF(10.0, 13.0))
        p.drawLine(QPointF(7.0, 10.0), QPointF(13.0, 10.0))
    elif name == "structure":
        # Bonded 3-atom network
        p.drawLine(QPointF(6.8, 6.9), QPointF(13.1, 5.4))
        p.drawLine(QPointF(6.3, 8.4), QPointF(11.3, 13.8))
        p.drawLine(QPointF(14.5, 7.2), QPointF(13.2, 12.8))
        p.drawEllipse(QRectF(2.8, 4.6, 4.6, 4.6))
        p.drawEllipse(QRectF(12.8, 2.8, 4.6, 4.6))
        p.drawEllipse(QRectF(10.4, 12.6, 4.6, 4.6))
    elif name == "bands":
        # Two bands in a frame
        p.drawRect(QRectF(3.0, 3.2, 14.0, 13.6))
        for y, d in ((7.6, -3.0), (12.2, 3.0)):
            path = QPainterPath(QPointF(3.0, y))
            path.cubicTo(QPointF(7.0, y), QPointF(7.5, y + d), QPointF(10.0, y + d))
            path.cubicTo(QPointF(12.5, y + d), QPointF(13.0, y), QPointF(17.0, y))
            p.drawPath(path)
    elif name == "compare":
        # Two groups of bars on one baseline
        p.drawLine(QPointF(2.8, 16.4), QPointF(17.2, 16.4))
        p.drawRect(QRectF(4.0, 8.6, 2.6, 7.8))
        p.drawRect(QRectF(6.6, 5.2, 2.6, 11.2))
        p.drawRect(QRectF(11.2, 10.4, 2.6, 6.0))
        p.drawRect(QRectF(13.8, 3.6, 2.6, 12.8))
    elif name == "gamma":
        # Capital Gamma glyph + small node
        path = QPainterPath(QPointF(6.0, 16.2))
        path.lineTo(QPointF(6.0, 4.2))
        path.lineTo(QPointF(14.6, 4.2))
        p.drawPath(path)
        p.drawEllipse(QRectF(11.6, 11.4, 3.6, 3.6))
    elif name == "input":
        # Document with code lines
        p.drawRoundedRect(QRectF(4.0, 2.8, 12.0, 14.4), 2.0, 2.0)
        p.drawLine(QPointF(7.0, 7.2), QPointF(13.0, 7.2))
        p.drawLine(QPointF(7.0, 10.2), QPointF(13.0, 10.2))
        p.drawLine(QPointF(7.0, 13.2), QPointF(10.8, 13.2))
    elif name == "method":
        # Open book
        path = QPainterPath(QPointF(10.0, 5.2))
        path.cubicTo(QPointF(8.0, 3.8), QPointF(5.2, 3.8), QPointF(2.8, 4.6))
        path.lineTo(QPointF(2.8, 15.2))
        path.cubicTo(QPointF(5.2, 14.4), QPointF(8.0, 14.4), QPointF(10.0, 16.0))
        path.cubicTo(QPointF(12.0, 14.4), QPointF(14.8, 14.4), QPointF(17.2, 15.2))
        path.lineTo(QPointF(17.2, 4.6))
        path.cubicTo(QPointF(14.8, 3.8), QPointF(12.0, 3.8), QPointF(10.0, 5.2))
        p.drawPath(path)
        p.drawLine(QPointF(10.0, 5.2), QPointF(10.0, 16.0))
    elif name == "log":
        # Terminal prompt box
        p.drawRoundedRect(QRectF(2.8, 3.8, 14.4, 12.4), 2.2, 2.2)
        p.drawLine(QPointF(6.0, 7.8), QPointF(8.6, 10.0))
        p.drawLine(QPointF(8.6, 10.0), QPointF(6.0, 12.2))
        p.drawLine(QPointF(10.6, 12.2), QPointF(14.0, 12.2))
    elif name == "refresh":
        p.drawArc(QRectF(3.6, 3.6, 12.8, 12.8), 35 * 16, 285 * 16)
        p.drawLine(QPointF(15.6, 4.0), QPointF(15.6, 7.6))
        p.drawLine(QPointF(12.0, 7.6), QPointF(15.6, 7.6))
    elif name == "home":
        roof = QPainterPath(QPointF(3.0, 9.6))
        roof.lineTo(QPointF(10.0, 3.6))
        roof.lineTo(QPointF(17.0, 9.6))
        p.drawPath(roof)
        body = QPainterPath(QPointF(5.2, 8.6))
        body.lineTo(QPointF(5.2, 16.4))
        body.lineTo(QPointF(14.8, 16.4))
        body.lineTo(QPointF(14.8, 8.6))
        p.drawPath(body)
        p.drawLine(QPointF(8.8, 16.4), QPointF(8.8, 12.2))
        p.drawLine(QPointF(8.8, 12.2), QPointF(11.2, 12.2))
        p.drawLine(QPointF(11.2, 12.2), QPointF(11.2, 16.4))
    elif name == "back":
        p.drawLine(QPointF(15.6, 10.0), QPointF(4.8, 10.0))
        p.drawLine(QPointF(9.2, 5.6), QPointF(4.8, 10.0))
        p.drawLine(QPointF(4.8, 10.0), QPointF(9.2, 14.4))
    elif name == "forward":
        p.drawLine(QPointF(4.4, 10.0), QPointF(15.2, 10.0))
        p.drawLine(QPointF(10.8, 5.6), QPointF(15.2, 10.0))
        p.drawLine(QPointF(15.2, 10.0), QPointF(10.8, 14.4))
    elif name == "pan":
        p.drawLine(QPointF(10.0, 3.2), QPointF(10.0, 16.8))
        p.drawLine(QPointF(3.2, 10.0), QPointF(16.8, 10.0))
        # Arrow tips
        p.drawLine(QPointF(8.0, 5.2), QPointF(10.0, 3.2))
        p.drawLine(QPointF(12.0, 5.2), QPointF(10.0, 3.2))
        p.drawLine(QPointF(8.0, 14.8), QPointF(10.0, 16.8))
        p.drawLine(QPointF(12.0, 14.8), QPointF(10.0, 16.8))
        p.drawLine(QPointF(5.2, 8.0), QPointF(3.2, 10.0))
        p.drawLine(QPointF(5.2, 12.0), QPointF(3.2, 10.0))
        p.drawLine(QPointF(14.8, 8.0), QPointF(16.8, 10.0))
        p.drawLine(QPointF(14.8, 12.0), QPointF(16.8, 10.0))
    elif name == "zoom":
        p.drawEllipse(QRectF(3.6, 3.6, 9.6, 9.6))
        p.drawLine(QPointF(12.0, 12.0), QPointF(16.4, 16.4))
    elif name == "layout":
        # Sliders / subplot margins
        p.drawLine(QPointF(3.6, 6.2), QPointF(16.4, 6.2))
        p.drawLine(QPointF(3.6, 10.0), QPointF(16.4, 10.0))
        p.drawLine(QPointF(3.6, 13.8), QPointF(16.4, 13.8))
        p.setBrush(QColor(255, 255, 255))
        p.drawEllipse(QPointF(7.2, 6.2), 1.8, 1.8)
        p.drawEllipse(QPointF(12.8, 10.0), 1.8, 1.8)
        p.drawEllipse(QPointF(8.8, 13.8), 1.8, 1.8)
    elif name == "curves":
        # Axes + smooth line + dot
        p.drawLine(QPointF(3.5, 4.0), QPointF(3.5, 16.2))
        p.drawLine(QPointF(3.5, 16.2), QPointF(16.8, 16.2))
        path = QPainterPath(QPointF(5.2, 13.2))
        path.lineTo(QPointF(8.8, 8.6))
        path.lineTo(QPointF(12.2, 11.2))
        path.lineTo(QPointF(16.0, 5.8))
        p.drawPath(path)
    elif name == "save":
        # Floppy-style save outline
        path = QPainterPath(QPointF(4.0, 3.5))
        path.lineTo(QPointF(13.6, 3.5))
        path.lineTo(QPointF(16.5, 6.4))
        path.lineTo(QPointF(16.5, 16.5))
        path.lineTo(QPointF(4.0, 16.5))
        path.closeSubpath()
        p.drawPath(path)
        p.drawRect(QRectF(7.0, 3.5, 5.8, 4.2))
        p.drawRect(QRectF(6.8, 11.2, 6.8, 5.3))
    elif name == "style":
        # Palette / tuning dots + circle
        p.drawEllipse(QRectF(3.2, 3.2, 13.6, 13.6))
        p.setBrush(color)
        p.setPen(Qt.PenStyle.NoPen)
        p.drawEllipse(QPointF(7.4, 8.0), 1.15, 1.15)
        p.drawEllipse(QPointF(11.6, 7.2), 1.15, 1.15)
        p.drawEllipse(QPointF(13.0, 11.0), 1.15, 1.15)
        p.drawEllipse(QPointF(8.6, 12.6), 1.15, 1.15)
    elif name == "export":
        # Upload / export tray
        p.drawLine(QPointF(10.0, 12.5), QPointF(10.0, 3.8))
        p.drawLine(QPointF(6.6, 7.2), QPointF(10.0, 3.8))
        p.drawLine(QPointF(10.0, 3.8), QPointF(13.4, 7.2))
        tray = QPainterPath(QPointF(3.8, 12.5))
        tray.lineTo(QPointF(3.8, 16.2))
        tray.lineTo(QPointF(16.2, 16.2))
        tray.lineTo(QPointF(16.2, 12.5))
        p.drawPath(tray)
    elif name == "folder":
        path = QPainterPath(QPointF(2.8, 6.0))
        path.lineTo(QPointF(7.8, 6.0))
        path.lineTo(QPointF(9.6, 8.0))
        path.lineTo(QPointF(17.2, 8.0))
        path.lineTo(QPointF(17.2, 15.8))
        path.lineTo(QPointF(2.8, 15.8))
        path.closeSubpath()
        p.drawPath(path)
    elif name == "globe":
        p.drawEllipse(QRectF(3.0, 3.0, 14.0, 14.0))
        p.drawEllipse(QRectF(6.9, 3.0, 6.2, 14.0))
        p.drawLine(QPointF(3.0, 10.0), QPointF(17.0, 10.0))
    elif name == "close":
        p.drawLine(QPointF(5.5, 5.5), QPointF(14.5, 14.5))
        p.drawLine(QPointF(14.5, 5.5), QPointF(5.5, 14.5))
    else:
        raise ValueError(f"Unknown icon name: {name!r}")


def render_pixmap(name: str, color: str = TEXT_2, size: int = 20, dpr: float = 1.0) -> QPixmap:
    """Render an icon pixmap scaled by devicePixelRatio."""
    px = max(1, int(round(size * dpr)))
    pm = QPixmap(px, px)
    pm.fill(Qt.GlobalColor.transparent)
    pm.setDevicePixelRatio(dpr)
    p = QPainter(pm)
    try:
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        scale = size / 20.0
        p.scale(scale, scale)
        _draw_icon(p, name, QColor(color))
    finally:
        p.end()
    return pm


def icon(name: str, color: str = TEXT_2, size: int = 20) -> QIcon:
    """Create a HiDPI-aware QIcon (1x and 2x pixmaps) for a line icon."""
    ic = QIcon()
    for dpr in (1.0, 2.0):
        ic.addPixmap(render_pixmap(name, color=color, size=size, dpr=dpr))
    return ic
