"""Main window."""
from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtCore import QRectF, QSize, QTimer, Qt
from PySide6.QtGui import QColor, QFont, QPainter
from PySide6.QtWidgets import (
    QApplication,
    QAbstractScrollArea,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QSizePolicy,
    QStackedWidget,
    QStatusBar,
    QStyle,
    QStyledItemDelegate,
    QSystemTrayIcon,
    QTextBrowser,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import APP_TITLE, __version__, update
from ..i18n import N_, language, set_language, tr
from ..session import BondSession
from .cohp_page import CohpPage
from .bands_page import BandsPage
from .compare_page import ComparePage
from .common import app_icon, card, error_box, info_box, resource_path, set_role, settings, show_markdown, task_events
from .dos_page import DosPage
from .gamma_page import GammaPage
from .icons import icon as ui_icon
from .loader import DataLoader
from .pop_page import PopPage
from .structure_page import StructurePage
from .theme import (
    ACCENT,
    ACCENT_SOFT,
    NAV_HOVER,
    QSS,
    TEXT,
    TEXT_2,
    TEXT_3,
    apply_theme,
)
from .workstate import WorkState, add_recent, recent
from .update_bar import (
    AUTO_CHECK_DELAY_MS,
    UpdateBar,
    UpdateChecker,
    auto_check_disabled,
    clear_cached_release,
    is_auto_check_enabled,
    is_check_due,
    is_version_skipped,
    load_cached_release,
    record_check_success,
    save_cached_release,
    set_auto_check_enabled,
)

__all__ = ["MainWindow", "QSS", "apply_theme", "run_gui"]

_NAV_CAPTIONS: dict[int, tuple[str, int]] = {
    0: (N_("分析"), 26),
    7: (N_("帮助"), 34),
}

_NAV_ICONS: tuple[str, ...] = (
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
)

_PAGE_DESCS: tuple[str, ...] = (
    N_("导入原生 .pdos / .dos 文件，绘制态密度与轨道投影并统计能带中心"),
    N_("基于 MO_KP 与 KS 矩阵计算 k 点 COHP / COOP / COBI 并导出 LOBSTER 文件"),
    N_("由 MO_KP 直接投影原子与轨道分辨 PDOS，并计算 Mulliken / Löwdin 电荷"),
    N_("三维查看晶体结构与周期镜像，点选原子并一键发送到 COHP 或 PDOS"),
    N_("适用于不写 &KPOINTS 的 OT 与对角化超胞算例，自动求解广义本征值"),
    N_("由现有的 k 网格矩阵插值得到能带，按轨道成分或每条能带的 COHP 上色"),
    N_("把几个算例里同类键的键长、−ICOHP、ICOBI 放在一起比较，并检查计算设置是否一致"),
    N_("启用 DOS、k 点 COHP 与 Γ 点模式所需的 CP2K 输入片段与关键参数"),
    N_("CP2K BondDOS 的数学定义、规范约定与验证说明"),
    N_("查看数据读取、计算任务与更新检查的运行记录"),
)


class _NavDelegate(QStyledItemDelegate):
    """Paints rounded sidebar navigation pills plus group captions above the first row of each part."""

    ROW_H = 38
    SIDE_MARGIN = 8
    ICON_SIZE = 18

    def __init__(self, parent=None):
        super().__init__(parent)
        self._icons_normal = [ui_icon(name, TEXT_2, self.ICON_SIZE) for name in _NAV_ICONS]
        self._icons_active = [ui_icon(name, ACCENT, self.ICON_SIZE) for name in _NAV_ICONS]
        self._icons_hover = [ui_icon(name, TEXT, self.ICON_SIZE) for name in _NAV_ICONS]

    def sizeHint(self, option, index):
        cap_h = _NAV_CAPTIONS.get(index.row(), ("", 0))[1]
        return QSize(option.rect.width() or 208, self.ROW_H + cap_h + 2)

    def paint(self, painter: QPainter, option, index):
        row = index.row()
        cap_text, cap_h = _NAV_CAPTIONS.get(row, ("", 0))
        cap_text = tr(cap_text)
        rect = option.rect

        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)

        if cap_h > 0:
            cap_font = QFont(option.font)
            cap_font.setPointSizeF(8.3)
            cap_font.setWeight(QFont.Weight.DemiBold)
            painter.setFont(cap_font)
            painter.setPen(QColor(TEXT_3))
            top_pad = max(0, cap_h - 20)
            cap_rect = QRectF(rect.left() + 18, rect.top() + top_pad, rect.width() - 26, 20)
            painter.drawText(cap_rect, Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, cap_text)

        pill = QRectF(
            rect.left() + self.SIDE_MARGIN,
            rect.top() + cap_h + 1,
            rect.width() - 2 * self.SIDE_MARGIN,
            self.ROW_H - 2,
        )
        is_sel = bool(option.state & QStyle.StateFlag.State_Selected)
        is_hov = bool(option.state & QStyle.StateFlag.State_MouseOver)

        if is_sel:
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(ACCENT_SOFT))
            painter.drawRoundedRect(pill, 8.0, 8.0)
            text_color = QColor(ACCENT)
            ic = self._icons_active[row] if row < len(self._icons_active) else None
        elif is_hov:
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(NAV_HOVER))
            painter.drawRoundedRect(pill, 8.0, 8.0)
            text_color = QColor(TEXT)
            ic = self._icons_hover[row] if row < len(self._icons_hover) else None
        else:
            text_color = QColor(TEXT_2)
            ic = self._icons_normal[row] if row < len(self._icons_normal) else None

        icon_x = pill.left() + 12
        icon_y = pill.center().y() - self.ICON_SIZE / 2.0
        if ic is not None:
            pm = ic.pixmap(self.ICON_SIZE, self.ICON_SIZE)
            painter.drawPixmap(int(round(icon_x)), int(round(icon_y)), pm)

        item_font = QFont(option.font)
        item_font.setPointSizeF(9.5)
        item_font.setWeight(QFont.Weight.DemiBold if is_sel else QFont.Weight.Medium)
        painter.setFont(item_font)
        painter.setPen(text_color)
        text_rect = QRectF(icon_x + self.ICON_SIZE + 10, pill.top(), pill.width() - 48, pill.height())
        painter.drawText(
            text_rect,
            Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
            str(index.data(Qt.ItemDataRole.DisplayRole) or ""),
        )
        painter.restore()


def _wrap_in_card(widget: QWidget, margins=(0, 0, 0, 0)) -> QFrame:
    return card(title=None, layout=widget, margins=margins, spacing=0)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{tr(APP_TITLE)}  v{__version__}")
        self.setWindowIcon(app_icon())
        self.resize(1480, 920)
        self.session = BondSession()

        self._status_bar = QStatusBar(self)
        self._status_bar.setSizeGripEnabled(False)

        self.log_view = QPlainTextEdit()
        self.log_view.setObjectName("logView")
        self.log_view.setReadOnly(True)
        self.log_view.setFont(QFont("Consolas", 9))
        self.log_view.setFrameShape(QFrame.Shape.NoFrame)
        self.log_view.document().setDocumentMargin(16)

        self.dos = DosPage(self.log)
        self.loader = DataLoader(self.session, self.log, self.status, self)
        self.cohp = CohpPage(self.loader, self.log, self.status)
        self.pop = PopPage(self.loader, self.log, self.status)
        self.structure = StructurePage(self.loader, self.cohp, self.pop, self.log, self.status)
        self.gamma = GammaPage(self.loader, self.log, self.status)
        self.compare = ComparePage(self.log, self.status)
        self.bands = BandsPage(self.loader, self.log, self.status)
        self.work = WorkState(self)
        self.loader.loaded.connect(self._remember_loaded)
        self.loader.loaded.connect(lambda: self.cohp.on_loaded(emit_signal=False))
        self.loader.loaded.connect(self.pop.on_loaded)
        self.loader.loaded.connect(self.structure.on_loaded)
        self.loader.loaded.connect(self.bands.on_loaded)
        self.cohp.loaded.connect(self.pop.on_loaded)
        self.cohp.loaded.connect(self.structure.on_loaded)
        self.cohp.bond_highlighted.connect(self.structure.set_highlighted_bond)

        self.methods = self._make_doc_browser(tr("docs/方法说明.md"), tr("缺少 docs/方法说明.md"))
        self.cp2k_doc = self._make_doc_browser(tr("docs/CP2K输入设置.md"), tr("缺少 docs/CP2K输入设置.md"))

        self.stack = QStackedWidget()
        self.nav = QListWidget()
        self.nav.setObjectName("nav")
        self.nav.setMouseTracking(True)
        self.nav.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.nav.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.nav.setIconSize(QSize(18, 18))
        self.nav.setItemDelegate(_NavDelegate(self.nav))

        pages = [
            (tr("态密度 DOS / PDOS"), self.dos),
            (tr("k 点成键 COHP"), self.cohp),
            (tr("电荷与原子 PDOS"), self.pop),
            (tr("结构 / 选原子"), self.structure),
            (tr("Γ 点模式（无 k 点）"), self.gamma),
            (tr("能带"), self.bands),
            (tr("多算例比较"), self.compare),
            (tr("CP2K 输入设置"), _wrap_in_card(self.cp2k_doc)),
            (tr("方法说明"), _wrap_in_card(self.methods)),
            (tr("运行日志"), _wrap_in_card(self.log_view, margins=(4, 4, 4, 4))),
        ]
        self._page_titles = [name for name, _ in pages]
        for name, w in pages:
            QListWidgetItem(name, self.nav)
            self.stack.addWidget(w)

        # ---- page header (right column)
        self._page_title_lbl = QLabel("", self)
        set_role(self._page_title_lbl, "pageTitle")
        self._page_desc_lbl = QLabel("", self)
        set_role(self._page_desc_lbl, "pageDesc")
        header_w = QWidget(self)
        hl = QVBoxLayout(header_w)
        hl.setContentsMargins(20, 16, 20, 10)
        hl.setSpacing(2)
        hl.addWidget(self._page_title_lbl)
        hl.addWidget(self._page_desc_lbl)

        self.nav.currentRowChanged.connect(self._on_page_changed)
        self.cohp.pick_in_structure.connect(lambda: self.nav.setCurrentRow(3))
        self.pop.pick_in_structure.connect(lambda: self.nav.setCurrentRow(3))
        self.gamma.open_page.connect(self.nav.setCurrentRow)
        self.nav.setCurrentRow(0)

        # ---- sidebar (208 px full window height)
        side = QWidget()
        side.setObjectName("side")
        side.setFixedWidth(208)
        sl = QVBoxLayout(side)
        sl.setContentsMargins(0, 0, 0, 0)
        sl.setSpacing(0)

        brand_row = QWidget(side)
        bl = QHBoxLayout(brand_row)
        bl.setContentsMargins(16, 18, 12, 14)
        bl.setSpacing(10)
        brand_icon = QLabel(brand_row)
        brand_icon.setFixedSize(34, 34)
        pm = app_icon().pixmap(34, 34)
        if not pm.isNull():
            brand_icon.setPixmap(pm)
            brand_icon.setScaledContents(True)
        title_col = QVBoxLayout()
        title_col.setContentsMargins(0, 0, 0, 0)
        title_col.setSpacing(0)
        title = QLabel("CP2K BondDOS", brand_row)
        tf = QFont(title.font())
        tf.setPointSizeF(12.2)
        tf.setWeight(QFont.Weight.DemiBold)
        title.setFont(tf)
        title.setStyleSheet(f"color: {TEXT};")
        sub = QLabel(tr("态密度与成键分析"), brand_row)
        set_role(sub, "caption")
        title_col.addWidget(title)
        title_col.addWidget(sub)
        bl.addWidget(brand_icon)
        bl.addLayout(title_col, 1)

        footer = QWidget(side)
        footer.setObjectName("sideFooter")
        fl = QVBoxLayout(footer)
        fl.setContentsMargins(16, 10, 12, 12)
        fl.setSpacing(6)
        ver = QLabel(f"v{__version__} · CP2K 2026.2+", footer)
        set_role(ver, "caption")

        self.update_btn = QToolButton(footer)
        self.update_btn.setObjectName("updateBtn")
        self.update_btn.setText(tr("检查更新"))
        self.update_btn.setIcon(ui_icon("refresh", TEXT_2, 15))
        self.update_btn.setIconSize(QSize(15, 15))
        self.update_btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.update_btn.setPopupMode(QToolButton.ToolButtonPopupMode.MenuButtonPopup)
        self.update_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        update_menu = QMenu(self.update_btn)
        self.act_check_now = update_menu.addAction(tr("立即检查"), self.check_updates_manual)
        self.act_auto_check = update_menu.addAction(tr("启动时自动检查"))
        self.act_auto_check.setCheckable(True)
        self.act_auto_check.setChecked(is_auto_check_enabled())
        self.act_auto_check.toggled.connect(set_auto_check_enabled)
        self.update_btn.setMenu(update_menu)
        self.update_btn.clicked.connect(self.check_updates_manual)

        self.open_btn = QToolButton(footer)
        self.open_btn.setObjectName("updateBtn")
        self.open_btn.setText(tr("打开 / 最近"))
        self.open_btn.setToolTip(tr("打开算例文件夹、保存或恢复工作状态；也可以把文件夹或文件直接拖进窗口"))
        self.open_btn.setIcon(ui_icon("folder", TEXT_2, 15))
        self.open_btn.setIconSize(QSize(15, 15))
        self.open_btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.open_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.open_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.open_menu = QMenu(self.open_btn)
        self.open_menu.aboutToShow.connect(self._fill_open_menu)
        self.open_btn.setMenu(self.open_menu)
        self.lang_btn = QToolButton(footer)
        self.lang_btn.setObjectName("updateBtn")
        self.lang_btn.setText("English" if language() == "zh" else "中文")
        self.lang_btn.setToolTip("Switch the interface to English" if language() == "zh" else "把界面换成中文")
        self.lang_btn.setIcon(ui_icon("globe", TEXT_2, 15))
        self.lang_btn.setIconSize(QSize(15, 15))
        self.lang_btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.lang_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.lang_btn.clicked.connect(lambda: self.change_language("en" if language() == "zh" else "zh"))
        fl.addWidget(self.open_btn)
        fl.addWidget(self.lang_btn)
        fl.addWidget(ver)
        fl.addWidget(self.update_btn)

        sl.addWidget(brand_row)
        sl.addWidget(self.nav, 1)
        sl.addWidget(footer)

        # ---- right column: update bar -> page header -> stack (with 20 px margins) -> status bar
        self.update_bar = UpdateBar(on_status=self.status, parent=self)
        stack_wrap = QWidget(self)
        sw_lay = QVBoxLayout(stack_wrap)
        sw_lay.setContentsMargins(20, 0, 20, 16)
        sw_lay.setSpacing(12)
        sw_lay.addWidget(self.stack, 1)

        right = QWidget()
        right.setObjectName("rightCol")
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(0)
        rl.addWidget(self.update_bar)
        rl.addWidget(header_w)
        rl.addWidget(stack_wrap, 1)
        rl.addWidget(self._status_bar)

        central = QWidget()
        central.setObjectName("workspace")
        lay = QHBoxLayout(central)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(side)
        lay.addWidget(right, 1)
        self.setCentralWidget(central)

        self.setAcceptDrops(True)
        for w in self.findChildren(QLineEdit) + self.findChildren(QAbstractScrollArea):
            w.setAcceptDrops(False)              # files dropped on a text field belong to the window
            if isinstance(w, QAbstractScrollArea):
                w.viewport().setAcceptDrops(False)

        self.tray = None
        self._closing = False
        self._notified_versions: set[str] = set()
        self._setup_tray()

        self.update_checker = UpdateChecker(self)
        self.update_checker.started.connect(self._on_update_check_started)
        self.update_checker.found.connect(self._on_update_found)
        self.update_checker.failed.connect(self._on_update_failed)

        task_events().finished.connect(self._on_task_finished)
        self.log(tr("CP2K BondDOS {0} 启动", __version__))
        self._restore_cached_update()
        QTimer.singleShot(AUTO_CHECK_DELAY_MS, self, self._maybe_auto_check)

    def _make_doc_browser(self, rel_path: str, missing_msg: str) -> QTextBrowser:
        b = QTextBrowser()
        b.setOpenExternalLinks(True)
        b.setFrameShape(QFrame.Shape.NoFrame)
        doc_obj = b.document()
        doc_obj.setDocumentMargin(32)
        p = Path(resource_path(rel_path))
        if p.exists():
            show_markdown(b, p.read_text(encoding="utf-8"))
        else:
            b.setPlainText(missing_msg)
        return b

    def _on_page_changed(self, row: int):
        if 0 <= row < self.stack.count():
            self.stack.setCurrentIndex(row)
            self._page_title_lbl.setText(self._page_titles[row])
            self._page_desc_lbl.setText(tr(_PAGE_DESCS[row]) if row < len(_PAGE_DESCS) else "")

    def show_page(self, page: QWidget):
        self.nav.setCurrentRow(self.stack.indexOf(page))

    # ------------------------------------------------------------------ language
    def is_busy(self):
        return self.loader.is_busy() or any(
            p.worker is not None and p.worker.isRunning()
            for p in (self.cohp, self.pop, self.gamma, self.bands, self.compare) if hasattr(p, "worker"))

    def change_language(self, lang, ask=True):
        """Build the window again in the other language and restore the work; returns the new window."""
        if self.is_busy():
            info_box(self, tr("请稍等"), tr("后台任务还在运行，完成后再切换语言"))
            return None
        if ask and self.session.system is not None and QMessageBox.question(
                self, tr("切换语言"), tr("切换语言会重新读取数据，并重算已经算过的键。继续吗？")) != QMessageBox.StandardButton.Yes:
            return None
        state, geometry, log = self.work.state(), self.saveGeometry(), self.log_view.toPlainText()
        settings().setValue("language", lang)
        set_language(lang)
        new = MainWindow()
        new.log_view.setPlainText(log + "\n" + new.log_view.toPlainText())
        new.restoreGeometry(geometry)
        new.show()                                             # before the old one closes, or the program would end
        QApplication.instance().main_window = new
        self.close()
        new.work.restore(state)
        return new

    # ------------------------------------------------------------------ open, drop, recent
    def _fill_open_menu(self):
        m = self.open_menu
        m.clear()
        m.addAction(tr("打开算例文件夹…"), self.work.pick_folder)
        m.addAction(tr("打开工作状态…"), self.work.pick_state)
        m.addAction(tr("保存工作状态…"), self.work.save)
        items = recent()
        if items:
            m.addSection(tr("最近打开"))
            for p in items:
                q = Path(p)
                a = m.addAction(f"{q.name}  —  {q.parent.name}", lambda p=p: self.work.open_path(p))
                a.setToolTip(p)
            m.setToolTipsVisible(True)

    def _remember_loaded(self):
        inp = self.session.inputs
        p = inp.get("gamma_dir") or inp.get("mokp")
        if p:
            add_recent(p)

    def dragEnterEvent(self, event):
        if any(u.isLocalFile() for u in event.mimeData().urls()):
            event.acceptProposedAction()

    def dropEvent(self, event):
        paths = [u.toLocalFile() for u in event.mimeData().urls() if u.isLocalFile()]
        if paths:
            event.acceptProposedAction()
            QTimer.singleShot(0, self, lambda: self.work.open_paths(paths))   # let the file manager go first

    def statusBar(self) -> QStatusBar:
        """Keep statusBar() pointing to the status bar mounted inside the right column."""
        return self._status_bar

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
        tray.setToolTip(f"{tr(APP_TITLE)}  v{__version__}")
        menu = QMenu(self)
        menu.addAction(tr("显示主窗口"), self.show_from_tray)
        menu.addAction(tr("运行日志"), lambda: (self.show_from_tray(), self.nav.setCurrentRow(self.stack.count() - 1)))
        menu.addAction(tr("检查更新"), lambda: (self.show_from_tray(), self.check_updates_manual()))
        menu.addSeparator()
        menu.addAction(tr("退出"), self.close)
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
            msg = self.statusBar().currentMessage() or tr("后台任务已完成")
            self.tray.showMessage(tr("CP2K BondDOS · 已完成"), tr("{0}（用时 {1:.0f} s）", msg, seconds),
                                  QSystemTrayIcon.MessageIcon.Information, 6000)
        else:
            self.tray.showMessage(tr("CP2K BondDOS · 出错"), tr("后台任务出错，详情见「运行日志」"),
                                  QSystemTrayIcon.MessageIcon.Warning, 8000)

    # ------------------------------------------------------------------ updates
    def _restore_cached_update(self):
        """Show an already known newer version; no tray message, the window is about to open anyway."""
        info = load_cached_release(__version__)
        if info is not None and is_auto_check_enabled() and not is_version_skipped(info.version):
            self.update_bar.show_release(info, __version__)

    def _maybe_auto_check(self):
        if self._closing or auto_check_disabled() or not is_check_due():
            return
        self.update_checker.start(manual=False)

    def check_updates_manual(self):
        if self._closing:
            return
        self.update_checker.start(manual=True)

    def _on_update_check_started(self, _manual: bool):
        self.update_btn.setEnabled(False)
        self.update_btn.setText(tr("正在检查…"))

    def _reset_update_button(self):
        self.update_btn.setEnabled(True)
        self.update_btn.setText(tr("检查更新"))

    def _notify_update_tray(self, info: update.ReleaseInfo):
        if self.tray is None:
            return
        if self.isActiveWindow() and not self.isMinimized():
            return
        ver = update.normalize_version(info.version)
        if ver in self._notified_versions:
            return
        self._notified_versions.add(ver)
        self.tray.showMessage(
            tr("CP2K BondDOS · 有新版本"),
            tr("发现新版本 v{0}（当前 v{1}），点击查看", ver, __version__),
            QSystemTrayIcon.MessageIcon.Information,
            8000,
        )

    def _on_update_found(self, info, manual: bool):
        self._reset_update_button()
        record_check_success()
        if info is not None and update.is_newer(info.version, __version__):
            save_cached_release(info)
            if manual or not is_version_skipped(info.version):
                self.update_bar.show_release(info, __version__)
                self._notify_update_tray(info)
            return
        clear_cached_release()
        if manual:
            msg = tr("已是最新版本（v{0}）", __version__)
            self.status(msg)
            info_box(self, tr("检查更新"), msg)

    def _on_update_failed(self, message: str, manual: bool):
        self._reset_update_button()
        self.log(tr("检查更新失败：{0}", message))
        if manual:
            self.status(tr("检查更新失败：{0}", message))
            error_box(self, tr("检查更新失败"), tr("{0}\n也可以打开发布页查看：{1}", message, update.RELEASES_PAGE))

    def closeEvent(self, event):
        self._closing = True
        self.update_checker.shutdown()
        if self.tray is not None:
            self.tray.hide()
        self.loader.wait_idle(5000)
        for page in (self.cohp, self.pop, self.gamma, self.bands, self.compare):
            w = getattr(page, "worker", None)
            if w is not None and w.isRunning():
                w.wait(5000)
        super().closeEvent(event)


def run_gui():
    """Kept for compatibility; the launcher with the loading window lives in splash.py."""
    from .splash import run_gui as _run
    return _run()
