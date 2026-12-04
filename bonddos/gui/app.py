"""Main window."""
from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtCore import Qt, QSize
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QHBoxLayout, QVBoxLayout, QListWidget,
                               QListWidgetItem, QStackedWidget, QPlainTextEdit, QTextBrowser, QLabel, QStatusBar,
                               QSystemTrayIcon, QMenu)

from .. import __version__, APP_TITLE
from ..session import BondSession
from .common import app_icon, resource_path, task_events
from .dos_page import DosPage
from .cohp_page import CohpPage
from .gamma_page import GammaPage
from .loader import DataLoader
from .pop_page import PopPage
from .structure_page import StructurePage

QSS = """
QMainWindow, QWidget { background: #f6f7f9; color: #1f2328; font-size: 10pt; }
QListWidget#nav { background: #14324f; color: #dfe8f1; border: none; font-size: 11pt; outline: 0; }
QListWidget#nav::item { padding: 12px 14px; border-left: 3px solid transparent; }
QListWidget#nav::item:selected { background: #1d4670; color: white; border-left: 3px solid #35c2a1; }
QListWidget#nav::item:hover:!selected { background: #1a3d60; }
QGroupBox { background: white; border: 1px solid #dfe3e8; border-radius: 6px; margin-top: 14px; padding: 8px; }
QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 4px; color: #14324f; font-weight: bold; }
QPushButton { background: white; border: 1px solid #c8cfd8; border-radius: 4px; padding: 5px 10px; }
QPushButton:hover { background: #eef3f8; }
QPushButton:disabled { color: #9aa3ad; }
QPushButton#primary { background: #1f6fd1; color: white; border: 1px solid #1f6fd1; font-weight: bold; }
QPushButton#primary:hover { background: #2a7de0; }
QPushButton#primary:disabled { background: #9db9de; border-color: #9db9de; }
QLineEdit, QComboBox, QDoubleSpinBox, QSpinBox, QPlainTextEdit { background: white; border: 1px solid #c8cfd8;
    border-radius: 3px; padding: 3px; }
QTableWidget { background: white; gridline-color: #e6e9ee; alternate-background-color: #f7f9fb; }
QHeaderView::section { background: #eef1f5; border: none; border-right: 1px solid #dde2e8; padding: 4px; }
QTabWidget::pane { border: 1px solid #dfe3e8; background: white; }
QTabBar::tab { padding: 6px 12px; }
QTabBar::tab:selected { background: white; font-weight: bold; }
QTextBrowser { background: white; border: 1px solid #dfe3e8; }
QProgressBar { border: none; background: #e3e7ec; border-radius: 3px; }
QProgressBar::chunk { background: #35c2a1; border-radius: 3px; }
QScrollArea { border: none; }
"""


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{APP_TITLE}  v{__version__}")
        self.setWindowIcon(app_icon())
        self.resize(1480, 920)
        self.session = BondSession()

        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(QFont("Consolas", 9))
        self.setStatusBar(QStatusBar())

        self.dos = DosPage(self.log)
        self.loader = DataLoader(self.session, self.log, self.status, self)
        self.cohp = CohpPage(self.loader, self.log, self.status)
        self.pop = PopPage(self.loader, self.log, self.status)
        self.structure = StructurePage(self.loader, self.cohp, self.pop, self.log, self.status)
        self.gamma = GammaPage(self.loader, self.log, self.status)
        self.loader.loaded.connect(lambda: self.cohp.on_loaded(emit_signal=False))
        self.loader.loaded.connect(self.pop.on_loaded)
        self.loader.loaded.connect(self.structure.on_loaded)
        self.cohp.loaded.connect(self.pop.on_loaded)
        self.cohp.loaded.connect(self.structure.on_loaded)
        self.cohp.bond_highlighted.connect(self.structure.set_highlighted_bond)
        self.methods = QTextBrowser()
        self.methods.setOpenExternalLinks(True)
        doc = Path(resource_path("docs/方法说明.md"))
        if doc.exists():
            self.methods.setMarkdown(doc.read_text(encoding="utf-8"))
        else:
            self.methods.setPlainText("缺少 docs/方法说明.md")

        self.cp2k_doc = QTextBrowser()
        self.cp2k_doc.setOpenExternalLinks(True)
        doc = Path(resource_path("docs/CP2K输入设置.md"))
        if doc.exists():
            self.cp2k_doc.setMarkdown(doc.read_text(encoding="utf-8"))
        else:
            self.cp2k_doc.setPlainText("缺少 docs/CP2K输入设置.md")

        self.stack = QStackedWidget()
        self.nav = QListWidget()
        self.nav.setObjectName("nav")
        self.nav.setFixedWidth(190)
        self.nav.setIconSize(QSize(20, 20))
        pages = [("态密度 DOS / PDOS", self.dos), ("k 点成键 COHP", self.cohp), ("电荷与原子 PDOS", self.pop),
                 ("结构 / 选原子", self.structure), ("Γ 点模式（无 k 点）", self.gamma),
                 ("CP2K 输入设置", self.cp2k_doc), ("方法说明", self.methods), ("运行日志", self.log_view)]
        for name, w in pages:
            QListWidgetItem(name, self.nav)
            self.stack.addWidget(w)
        self.nav.currentRowChanged.connect(self.stack.setCurrentIndex)
        self.cohp.pick_in_structure.connect(lambda: self.nav.setCurrentRow(3))
        self.pop.pick_in_structure.connect(lambda: self.nav.setCurrentRow(3))
        self.gamma.open_page.connect(self.nav.setCurrentRow)
        self.nav.setCurrentRow(0)

        side = QWidget()
        side.setObjectName("side")
        side.setStyleSheet("#side { background: #14324f; }")
        sl = QVBoxLayout(side)
        sl.setContentsMargins(0, 0, 0, 0)
        brand = QLabel()
        brand.setAlignment(Qt.AlignmentFlag.AlignCenter)
        pm = app_icon().pixmap(64, 64)
        if not pm.isNull():
            brand.setPixmap(pm)
        brand.setStyleSheet("background:#14324f; padding-top:16px;")
        title = QLabel("CP2K BondDOS")
        title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        title.setStyleSheet("background:#14324f; color:white; font-size:13pt; font-weight:bold; padding:6px;")
        ver = QLabel(f"v{__version__} · CP2K 2026.2+")
        ver.setAlignment(Qt.AlignmentFlag.AlignCenter)
        ver.setStyleSheet("background:#14324f; color:#9fb4c8; padding-bottom:12px;")
        sl.addWidget(brand)
        sl.addWidget(title)
        sl.addWidget(ver)
        sl.addWidget(self.nav, 1)

        central = QWidget()
        lay = QHBoxLayout(central)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(side)
        lay.addWidget(self.stack, 1)
        self.setCentralWidget(central)
        self.tray = None
        self._setup_tray()
        task_events().finished.connect(self._on_task_finished)
        self.log(f"CP2K BondDOS {__version__} 启动")

    def log(self, text):
        self.log_view.appendPlainText(str(text))

    def status(self, text):
        self.statusBar().showMessage(str(text))

    # ------------------------------------------------------------------ tray icon
    def _setup_tray(self):
        app = QApplication.instance()
        if app is None or app.platformName() == "offscreen" or not QSystemTrayIcon.isSystemTrayAvailable():
            return
        tray = QSystemTrayIcon(app_icon(), self)
        tray.setToolTip(f"{APP_TITLE}  v{__version__}")
        menu = QMenu(self)
        menu.addAction("显示主窗口", self.show_from_tray)
        menu.addAction("运行日志", lambda: (self.show_from_tray(), self.nav.setCurrentRow(self.stack.count() - 1)))
        menu.addSeparator()
        menu.addAction("退出", self.close)
        tray.setContextMenu(menu)
        tray.activated.connect(self._on_tray_activated)
        tray.messageClicked.connect(self.show_from_tray)
        tray.show()
        self.tray = tray

    def _on_tray_activated(self, reason):
        if reason in (QSystemTrayIcon.ActivationReason.Trigger, QSystemTrayIcon.ActivationReason.DoubleClick):
            if self.isVisible() and not self.isMinimized() and self.isActiveWindow():
                self.showMinimized()
            else:
                self.show_from_tray()

    def show_from_tray(self):
        if self.isMinimized():
            self.showNormal()
        self.show()
        self.raise_()
        self.activateWindow()

    def _on_task_finished(self, seconds: float, ok: bool):
        """Background job done: notify from the tray if it took a while and the window is not in front."""
        if self.tray is None or seconds < 3.0:
            return
        if self.isActiveWindow() and not self.isMinimized():
            return
        if ok:
            msg = self.statusBar().currentMessage() or "后台任务已完成"
            self.tray.showMessage("CP2K BondDOS · 已完成", f"{msg}（用时 {seconds:.0f} s）",
                                  QSystemTrayIcon.MessageIcon.Information, 6000)
        else:
            self.tray.showMessage("CP2K BondDOS · 出错", "后台任务出错，详情见「运行日志」",
                                  QSystemTrayIcon.MessageIcon.Warning, 8000)

    def closeEvent(self, event):
        if self.tray is not None:
            self.tray.hide()
        self.loader.wait_idle(5000)
        for page in (self.cohp, self.pop, self.gamma):
            w = getattr(page, "worker", None)
            if w is not None and w.isRunning():
                w.wait(5000)
        super().closeEvent(event)


def run_gui():
    """Kept for compatibility; the launcher with the loading window lives in splash.py."""
    from .splash import run_gui as _run
    return _run()
