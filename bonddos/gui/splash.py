"""Start-up splash and launcher.

Only PySide6 is imported here, so the loading window can appear before numpy /
matplotlib / the analysis pages are imported. Those heavy imports run in a
background thread while the main thread keeps the animation going.

In the one-file Windows build PyInstaller first shows a static splash image
(assets/splash.png, the first frame of this window) while it unpacks; it is
closed as soon as this animated window is on screen.
"""
from __future__ import annotations

import math
import os
import sys
import threading
import time
from pathlib import Path

from PySide6.QtCore import QLocale, QPointF, QRectF, QSettings, Qt, QTimer
from PySide6.QtGui import (QColor, QFont, QIcon, QLinearGradient, QPainter, QPainterPath, QPen, QPixmap,
                           QGuiApplication)
from PySide6.QtWidgets import QApplication, QWidget

from .. import __version__
from ..i18n import LANGUAGES, language, set_language, tr

NAVY = QColor("#14324f")
NAVY_DARK = QColor("#0f2740")
TEAL = QColor("#35c2a1")
ORANGE = QColor("#f08a4b")
MUTED = QColor("#9fb4c8")

SPLASH_W, SPLASH_H = 520, 300


def _resource(rel: str) -> str:
    base = getattr(sys, "_MEIPASS", None)
    if base:
        return str(Path(base) / rel)
    return str(Path(__file__).resolve().parents[2] / rel)


def light_app_icon() -> QIcon:
    """Same as common.app_icon() but without importing matplotlib."""
    for name in ("assets/app_icon.ico", "assets/app_icon.png"):
        p = _resource(name)
        if Path(p).exists():
            return QIcon(p)
    return QIcon()


def close_pyi_splash():
    """Close PyInstaller's static splash image, if the build has one."""
    if "_PYI_SPLASH_IPC" not in os.environ:
        return
    try:
        import pyi_splash  # type: ignore
        pyi_splash.close()
    except Exception:
        pass


def _gauss(x, c, w):
    return math.exp(-((x - c) / w) ** 2)


class LoadingSplash(QWidget):
    """Frameless loading window: icon, title, an animated DOS-like curve and a status line."""

    # (centre, width, height) of the peaks, x in [0, 1]
    PEAKS = [(0.10, 0.035, 0.45), (0.20, 0.045, 0.85), (0.31, 0.04, 0.55), (0.44, 0.05, 1.0),
             (0.55, 0.035, 0.40), (0.70, 0.05, 0.75), (0.82, 0.04, 0.95), (0.92, 0.03, 0.35)]

    def __init__(self, animate: bool = True):
        super().__init__(None, Qt.WindowType.SplashScreen | Qt.WindowType.FramelessWindowHint)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, False)
        self.setFixedSize(SPLASH_W, SPLASH_H)
        self.setWindowTitle("CP2K BondDOS")
        self.message = tr("正在启动…")
        self.phase = 0.0
        self._t0 = time.perf_counter()
        icon = light_app_icon()
        self.setWindowIcon(icon)
        self._icon = icon.pixmap(72, 72) if not icon.isNull() else QPixmap()
        self._timer = QTimer(self)
        self._timer.timeout.connect(self._tick)
        if animate:
            self._timer.start(30)

    # ------------------------------------------------------------------ helpers
    def center_on_screen(self):
        scr = QGuiApplication.primaryScreen()
        if scr is not None:
            g = scr.availableGeometry()
            self.move(g.center().x() - self.width() // 2, g.center().y() - self.height() // 2)

    def set_message(self, text: str):
        if text != self.message:
            self.message = text
            self.update()

    def _tick(self):
        self.phase = (time.perf_counter() - self._t0) * 1.6
        self.update()

    def finish(self):
        self._timer.stop()
        self.close()

    # ------------------------------------------------------------------ paint
    def paintEvent(self, _ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        w, h = self.width(), self.height()

        bg = QLinearGradient(0, 0, 0, h)
        bg.setColorAt(0.0, NAVY)
        bg.setColorAt(1.0, NAVY_DARK)
        p.fillRect(self.rect(), bg)
        p.setPen(QPen(QColor("#2a5179"), 1))
        p.drawRect(QRectF(0.5, 0.5, w - 1, h - 1))

        # icon + title
        if not self._icon.isNull():
            p.drawPixmap(28, 26, self._icon)
        p.setPen(QColor("white"))
        f = QFont("Microsoft YaHei UI", 20)
        f.setBold(True)
        p.setFont(f)
        p.drawText(QRectF(114, 30, w - 130, 40), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   "CP2K BondDOS")
        p.setPen(MUTED)
        p.setFont(QFont("Microsoft YaHei UI", 10))
        p.drawText(QRectF(116, 68, w - 130, 24), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   f"v{__version__} · DOS / PDOS / COHP for CP2K")

        # animated curve
        self._paint_curve(p, QRectF(28, 118, w - 56, 110))

        # status + indeterminate bar
        p.setPen(MUTED)
        p.setFont(QFont("Microsoft YaHei UI", 9))
        p.drawText(QRectF(28, h - 52, w - 56, 20), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   self.message)
        bar = QRectF(28, h - 26, w - 56, 4)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor("#21476d"))
        p.drawRoundedRect(bar, 2, 2)
        seg = bar.width() * 0.28
        x0 = bar.left() + (bar.width() + seg) * ((self.phase * 0.35) % 1.0) - seg
        left, right = max(bar.left(), x0), min(bar.right(), x0 + seg)
        if right > left:
            p.setBrush(TEAL)
            p.drawRoundedRect(QRectF(left, bar.top(), right - left, bar.height()), 2, 2)
        p.end()

    def _paint_curve(self, p: QPainter, r: QRectF):
        n = 160
        pts = []
        for i in range(n + 1):
            x = i / n
            y = 0.0
            for k, (c, wd, a) in enumerate(self.PEAKS):
                amp = a * (0.72 + 0.28 * math.sin(self.phase * 1.3 + k * 1.1))
                y += amp * _gauss(x, c, wd)
            pts.append(QPointF(r.left() + x * r.width(), r.bottom() - min(y, 1.15) / 1.15 * r.height()))

        # baseline
        p.setPen(QPen(QColor("#2f5b85"), 1))
        p.drawLine(QPointF(r.left(), r.bottom()), QPointF(r.right(), r.bottom()))

        path = QPainterPath(QPointF(r.left(), r.bottom()))
        for q in pts:
            path.lineTo(q)
        path.lineTo(QPointF(r.right(), r.bottom()))
        path.closeSubpath()
        fill = QLinearGradient(0, r.top(), 0, r.bottom())
        fill.setColorAt(0.0, QColor(53, 194, 161, 150))
        fill.setColorAt(1.0, QColor(53, 194, 161, 25))
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(fill)
        p.drawPath(path)

        line = QPainterPath(pts[0])
        for q in pts[1:]:
            line.lineTo(q)
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setPen(QPen(TEAL, 2.2))
        p.drawPath(line)

        # sweeping Fermi-level marker
        ef = 0.5 + 0.42 * math.sin(self.phase * 0.55)
        x = r.left() + ef * r.width()
        pen = QPen(ORANGE, 1.4, Qt.PenStyle.DashLine)
        p.setPen(pen)
        p.drawLine(QPointF(x, r.top() - 4), QPointF(x, r.bottom()))
        p.setPen(ORANGE)
        p.setFont(QFont("Segoe UI", 8))
        p.drawText(QPointF(x + 4, r.top() + 6), "E_F")


def apply_saved_language():
    """Language chosen in the window; before any choice BONDDOS_LANG, then the language of the system."""
    saved = QSettings("CP2K-BondDOS", "CP2K-BondDOS").value("language", "")
    if saved in LANGUAGES:
        set_language(saved)
    elif not os.environ.get("BONDDOS_LANG"):
        set_language("zh" if QLocale.system().language() == QLocale.Language.Chinese else "en")


def splash_disabled() -> bool:
    if os.environ.get("BONDDOS_NO_SPLASH") == "1":
        return True
    return os.environ.get("QT_QPA_PLATFORM", "") == "offscreen"


def _import_heavy(state: dict):
    """Runs in a background thread: import numpy, matplotlib and the GUI pages."""
    try:
        state["msg"] = tr("正在加载 numpy…")
        import numpy  # noqa: F401
        state["msg"] = tr("正在加载 matplotlib（首次运行会建立字体缓存，稍慢）…")
        import matplotlib  # noqa: F401
        state["msg"] = tr("正在加载分析模块…")
        from . import app  # noqa: F401  (imports common, pages, matplotlib Qt backend)
        state["msg"] = tr("正在创建窗口…")
    except BaseException as e:  # re-raised in the main thread
        state["error"] = e


def run_gui() -> int:
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("CP2K.BondDOS.1")
        except Exception:
            pass
    app = QApplication.instance() or QApplication(sys.argv)
    app.setWindowIcon(light_app_icon())
    app.setFont(QFont("Microsoft YaHei UI", 9))
    apply_saved_language()

    splash = None
    if not splash_disabled():
        splash = LoadingSplash()
        splash.center_on_screen()
        splash.show()
        splash.raise_()
        app.processEvents()
    close_pyi_splash()

    state: dict = {"msg": tr("正在启动…")}
    if splash is None:
        _import_heavy(state)
    else:
        th = threading.Thread(target=_import_heavy, args=(state,), daemon=True)
        th.start()
        while th.is_alive():
            splash.set_message(state["msg"])
            app.processEvents()
            th.join(0.015)
        splash.set_message(state["msg"])
        app.processEvents()
    if "error" in state:
        if splash is not None:
            splash.finish()
        raise state["error"]

    from .app import MainWindow
    from .structure_view import ensure_ui_fonts
    from .theme import apply_theme
    ensure_ui_fonts()
    apply_theme(app)
    w = app.main_window = MainWindow()               # replaced when the language changes
    w.show()
    if splash is not None:
        splash.finish()
    w.raise_()
    w.activateWindow()
    return app.exec()


def render_static_splash(path: str):
    """Write the first frame of the loading window as PNG (used for PyInstaller's Splash)."""
    QApplication.instance() or QApplication(sys.argv)
    s = LoadingSplash(animate=False)
    s.message = "正在解压，首次启动需要几秒…  /  Unpacking, slower on the first start…"
    s.phase = 0.9
    s.grab().save(path, "PNG")
