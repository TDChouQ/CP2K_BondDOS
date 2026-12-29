"""Shared Qt widgets: background worker, plot panel, cards, side panels, small helpers."""
from __future__ import annotations

import os
import sys
import time
import traceback
from pathlib import Path

os.environ.setdefault("QT_API", "pyside6")

from PySide6.QtCore import QEvent, QObject, QPoint, QSettings, QSize, QThread, Qt, Signal  # noqa: E402
from PySide6.QtGui import (  # noqa: E402
    QColor,
    QFont,
    QFontMetrics,
    QIcon,
    QTextBlockFormat,
    QTextCursor,
    QTextFormat,
    QTextFrameFormat,
    QTextTable,
)
from PySide6.QtWidgets import (  # noqa: E402
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QStyle,
    QStyleOptionComboBox,
    QStylePainter,
    QTableWidget,
    QTableWidgetItem,
    QTextBrowser,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

import matplotlib  # noqa: E402
matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from ..i18n import tr
from ..plotting import PlotStyle, apply_rc  # noqa: E402
from .icons import icon as ui_icon  # noqa: E402
from .theme import BG, BORDER, TEXT_2  # noqa: E402

apply_rc()


def resource_path(rel):
    base = getattr(sys, "_MEIPASS", None)
    if base:
        return str(Path(base) / rel)
    return str(Path(__file__).resolve().parents[2] / rel)


def app_icon():
    for name in ("assets/app_icon.ico", "assets/app_icon.png"):
        p = resource_path(name)
        if Path(p).exists():
            return QIcon(p)
    return QIcon()


def settings():
    return QSettings("CP2K-BondDOS", "CP2K-BondDOS")


def last_dir(key="last_dir"):
    v = settings().value(key, "")
    return v if v and Path(v).exists() else str(Path.home())


def remember_dir(path, key="last_dir"):
    p = Path(path)
    settings().setValue(key, str(p if p.is_dir() else p.parent))


DIALOG_LOG: list[tuple[str, str, str]] = []


def _suppress_dialogs() -> bool:
    if os.environ.get("BONDDOS_NO_DIALOG") == "1":
        return True
    app = QApplication.instance()
    return app is not None and app.platformName() == "offscreen"


def error_box(parent, title, text, detail=None):
    if _suppress_dialogs():
        DIALOG_LOG.append(("warning", str(title), str(text)))
        return
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle(title)
    box.setText(text)
    if detail:
        box.setDetailedText(detail)
    box.exec()


def info_box(parent, title, text):
    if _suppress_dialogs():
        DIALOG_LOG.append(("info", str(title), str(text)))
        return
    QMessageBox.information(parent, title, text)


def set_role(widget: QWidget, role: str) -> QWidget:
    """Assign a theme role property (hint/info/warn/error/caption/...) and repolish."""
    widget.setProperty("role", role)
    st = widget.style()
    if st is not None:
        st.unpolish(widget)
        st.polish(widget)
    return widget


def make_flat(btn):
    """Style a button as a quiet borderless flat button."""
    btn.setProperty("flat", True)
    st = btn.style()
    if st is not None:
        st.unpolish(btn)
        st.polish(btn)
    return btn


def _compact_spin(w):
    """Let a spin box shrink below the width of its (much longer) range limits."""
    w.setMinimumWidth(84)
    w.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)


def dspin(value, lo, hi, step=0.1, decimals=3, suffix=""):
    w = QDoubleSpinBox()
    w.setRange(lo, hi)
    w.setDecimals(decimals)
    w.setSingleStep(step)
    w.setValue(value)
    if suffix:
        w.setSuffix(suffix)
    w.setKeyboardTracking(False)
    _compact_spin(w)
    return w


def ispin(value, lo, hi):
    w = QSpinBox()
    w.setRange(lo, hi)
    w.setValue(value)
    w.setKeyboardTracking(False)
    _compact_spin(w)
    return w


def fit_combo_popup(c: QComboBox) -> None:
    """Widen a combo popup list so full item text is visible even when the box is narrow."""
    view = c.view()
    if view is None:
        return
    fm = QFontMetrics(c.font())
    max_w = max((fm.horizontalAdvance(c.itemText(i)) for i in range(c.count())), default=0)
    view.setMinimumWidth(max(c.width(), max_w + 42))


class FitPopupComboBox(QComboBox):
    """QComboBox whose narrow collapsed width does not stretch panels, with a full-width popup."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.setMinimumContentsLength(3)
        self.setMinimumWidth(84)

    def paintEvent(self, _event):
        """Same as QComboBox, but text that does not fit ends in an ellipsis instead of being cut."""
        p = QStylePainter(self)
        opt = QStyleOptionComboBox()
        self.initStyleOption(opt)
        r = self.style().subControlRect(QStyle.ComplexControl.CC_ComboBox, opt,
                                        QStyle.SubControl.SC_ComboBoxEditField, self)
        opt.currentText = self.fontMetrics().elidedText(opt.currentText, Qt.TextElideMode.ElideRight, r.width() - 6)
        p.drawComplexControl(QStyle.ComplexControl.CC_ComboBox, opt)
        p.drawControl(QStyle.ControlElement.CE_ComboBoxLabel, opt)

    def showPopup(self):
        fit_combo_popup(self)
        super().showPopup()


def combo(items, current=0):
    c = FitPopupComboBox()
    for it in items:
        if isinstance(it, tuple):
            c.addItem(tr(it[0]), it[1])
        else:
            c.addItem(it, it)
    c.setCurrentIndex(current)
    return c


def make_table(headers, stretch_last=True):
    t = QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(headers)
    t.verticalHeader().setVisible(False)
    t.verticalHeader().setDefaultSectionSize(30)
    t.setShowGrid(False)
    t.setAlternatingRowColors(False)
    t.setWordWrap(False)
    t.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    t.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    t.setFocusPolicy(Qt.FocusPolicy.NoFocus)
    t.setFrameShape(QFrame.Shape.NoFrame)
    h = t.horizontalHeader()
    h.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    h.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
    h.setMinimumSectionSize(36)
    h.setStretchLastSection(bool(stretch_last))
    fit_table_columns(t)
    return t


def align_table_headers(table: QTableWidget, align_right_from: int = 1):
    """Align numeric headers with their right-aligned data columns."""
    for j in range(table.columnCount()):
        it = table.horizontalHeaderItem(j)
        if it is None:
            continue
        align = (Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
                 if j >= align_right_from
                 else Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        it.setTextAlignment(align)


def fit_table_columns(table: QTableWidget, pad: int = 28):
    """Size every column to fit both header and visible/sample cell text without ellipsis."""
    ncols = table.columnCount()
    if ncols == 0:
        return
    h = table.horizontalHeader()
    hf = QFontMetrics(h.font())
    cf = QFontMetrics(table.font())
    nrows = table.rowCount()
    sample_rows = range(nrows) if nrows <= 250 else list(range(120)) + list(range(nrows - 120, nrows))
    for j in range(ncols):
        hit = table.horizontalHeaderItem(j)
        w = hf.horizontalAdvance(hit.text()) if hit is not None else 0
        # Account for semi-bold header rendering slightly wider than default metrics
        w = int(w * 1.08) + pad
        for i in sample_rows:
            it = table.item(i, j)
            if it is not None:
                cw = cf.horizontalAdvance(it.text()) + pad
                if cw > w:
                    w = cw
        table.setColumnWidth(j, max(44, w))


def set_row(table, row, values, align_right_from=1):
    for j, v in enumerate(values):
        it = QTableWidgetItem("" if v is None else str(v))
        if j >= align_right_from:
            it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        else:
            it.setTextAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        table.setItem(row, j, it)
    if row == 0:
        align_table_headers(table, align_right_from)


def fmt(x, nd=4):
    try:
        if x is None or x != x:
            return "—"
        return f"{x:.{nd}f}"
    except Exception:
        return str(x)


class _TaskEvents(QObject):
    """App-wide notice that a background Worker ended: (seconds, ok). Used for the tray notification."""
    finished = Signal(float, bool)


_TASK_EVENTS: _TaskEvents | None = None


def task_events() -> _TaskEvents:
    """Create on first use, from the GUI thread (the QObject must live there)."""
    global _TASK_EVENTS
    if _TASK_EVENTS is None:
        _TASK_EVENTS = _TaskEvents()
    return _TASK_EVENTS


class Worker(QThread):
    """Run fn(progress=cb, cancel=cb) in a thread; emits progress / done / failed."""
    progressed = Signal(float, str)
    done = Signal(object)
    failed = Signal(str, str)

    def __init__(self, fn, *args, **kwargs):
        super().__init__()
        self.fn = fn
        self.args = args
        self.kwargs = kwargs
        self._cancel = False

    def cancel(self):
        self._cancel = True

    def run(self):
        t0 = time.perf_counter()
        ok = True
        try:
            res = self.fn(*self.args, progress=lambda f, t: self.progressed.emit(float(f), str(t)),
                          cancel=lambda: self._cancel, **self.kwargs)
            self.done.emit(res)
        except Exception as e:
            ok = False
            self.failed.emit(str(e), traceback.format_exc())
        ev = _TASK_EVENTS
        if ev is not None and not self._cancel:
            ev.finished.emit(time.perf_counter() - t0, ok)


class _FloatingPopup(QFrame):
    """Popup card that stays open while interacting with controls inside it."""

    def __init__(self, parent=None, width: int = 300):
        super().__init__(parent, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        self.setObjectName("floatingPopup")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self.setFixedWidth(width)

    def show_below(self, anchor: QWidget):
        self.adjustSize()
        pos = anchor.mapToGlobal(QPoint(anchor.width() - self.width(), anchor.height() + 4))
        scr = anchor.screen()
        if scr is not None:
            geo = scr.availableGeometry()
            x = max(geo.left() + 8, min(pos.x(), geo.right() - self.width() - 8))
            y = pos.y()
            if y + self.height() > geo.bottom() - 8:
                y = max(geo.top() + 8, anchor.mapToGlobal(QPoint(0, -self.height() - 4)).y())
            pos = QPoint(x, y)
        self.move(pos)
        self.show()


class _CanvasHost(QWidget):
    """Container that overlays a centered grey hint label over the matplotlib canvas."""

    def __init__(self, canvas: QWidget, hint: str = "", parent=None):
        super().__init__(parent)
        self.canvas = canvas
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(canvas, 1)

        self.hint_label = QLabel(hint, self)
        self.hint_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.hint_label.setWordWrap(True)
        self.hint_label.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents, True)
        set_role(self.hint_label, "plotHint")
        self.hint_label.setVisible(bool(hint))

    def set_hint(self, text: str):
        self.hint_label.setText(text)
        if not text:
            self.hint_label.setVisible(False)
        self._place_hint()

    def set_hint_visible(self, visible: bool):
        self.hint_label.setVisible(bool(visible and self.hint_label.text()))
        self._place_hint()

    def _place_hint(self):
        pad = 24
        self.hint_label.setGeometry(pad, pad, max(0, self.width() - 2 * pad), max(0, self.height() - 2 * pad))
        self.hint_label.raise_()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._place_hint()


class PlotPanel(QFrame):
    """Card containing matplotlib canvas, custom icon toolbar, popup style/export panels, and toggles."""

    def __init__(self, parent=None, vertical_default=False, hint: str = ""):
        super().__init__(parent)
        self.setObjectName("card")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)

        self.figure = Figure(figsize=(7, 4.8), dpi=100, facecolor="white")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        # Keep real matplotlib navigation backend hidden behind our vector icon toolbar
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.toolbar.setVisible(False)
        self.redraw_cb = None

        self._host = _CanvasHost(self.canvas, hint=hint, parent=self)
        self._coords_lbl = QLabel("", self)
        set_role(self._coords_lbl, "coords")
        self._coords_lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.canvas.mpl_connect("motion_notify_event", self._on_mouse_move)

        # ---- controls (kept as public attributes)
        self.font = dspin(11, 6, 30, 1, 1)
        self.lw = dspin(1.6, 0.3, 6, 0.2, 1)
        self.fill = QCheckBox(tr("填充"))
        self.vertical = QCheckBox(tr("能量竖排"))
        self.vertical.setChecked(vertical_default)
        self.legend = QCheckBox(tr("图例"))
        self.legend.setChecked(True)
        self.grid = QCheckBox(tr("网格"))
        self.grid.setChecked(True)
        self.ef_line = QCheckBox(tr("E_F 线"))
        self.ef_line.setChecked(True)
        self.ymin = QLineEdit()
        self.ymin.setPlaceholderText(tr("自动"))
        self.ymax = QLineEdit()
        self.ymax.setPlaceholderText(tr("自动"))
        self.title = QLineEdit()
        self.title.setPlaceholderText(tr("图标题（可选）"))
        self.exp_w = dspin(3.5, 1, 20, 0.1, 2, " in")
        self.exp_h = dspin(3.0, 1, 20, 0.1, 2, " in")
        self.exp_dpi = ispin(600, 72, 1200)
        self.btn_save = QPushButton(tr("保存图片…"))
        self.btn_save.setObjectName("primary")
        self.btn_save.clicked.connect(self.save_figure)

        # ---- style popup
        self._style_popup = _FloatingPopup(self, width=300)
        sl = QVBoxLayout(self._style_popup)
        sl.setContentsMargins(14, 12, 14, 14)
        sl.setSpacing(10)
        st_title = QLabel(tr("图形样式"))
        set_role(st_title, "cardTitle")
        sl.addWidget(st_title)
        rng_row = QHBoxLayout()
        rng_row.setSpacing(6)
        rng_row.addWidget(self.ymin, 1)
        rng_row.addWidget(QLabel("~"))
        rng_row.addWidget(self.ymax, 1)
        st_form = QFormLayout()
        st_form.setSpacing(8)
        st_form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        st_form.addRow(tr("字号"), self.font)
        st_form.addRow(tr("线宽"), self.lw)
        st_form.addRow(tr("纵轴"), rng_row)
        st_form.addRow(tr("标题"), self.title)
        sl.addLayout(st_form)

        # ---- export popup
        self._export_popup = _FloatingPopup(self, width=280)
        el = QVBoxLayout(self._export_popup)
        el.setContentsMargins(14, 12, 14, 14)
        el.setSpacing(10)
        ex_title = QLabel(tr("导出图片"))
        set_role(ex_title, "cardTitle")
        el.addWidget(ex_title)
        ex_form = QFormLayout()
        ex_form.setSpacing(8)
        ex_form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        ex_form.addRow(tr("宽度"), self.exp_w)
        ex_form.addRow(tr("高度"), self.exp_h)
        ex_form.addRow("DPI", self.exp_dpi)
        el.addLayout(ex_form)
        el.addWidget(self.btn_save)

        # ---- custom icon toolbar
        self._header_slot = QVBoxLayout()
        self._header_slot.setContentsMargins(0, 0, 0, 0)
        self._header_slot.setSpacing(0)

        tb = QHBoxLayout()
        tb.setContentsMargins(0, 0, 0, 0)
        tb.setSpacing(2)

        def _icon_btn(icon_name: str, tip: str, slot, checkable: bool = False):
            b = QToolButton(self)
            b.setProperty("toolIcon", True)
            b.setIcon(ui_icon(icon_name, TEXT_2, 18))
            b.setIconSize(QSize(18, 18))
            b.setToolTip(tip)
            b.setCheckable(checkable)
            b.clicked.connect(slot)
            return b

        self._btn_home = _icon_btn("home", tr("复位视图"), self.toolbar.home)
        self._btn_back = _icon_btn("back", tr("后退"), self.toolbar.back)
        self._btn_fwd = _icon_btn("forward", tr("前进"), self.toolbar.forward)
        self._btn_pan = _icon_btn("pan", tr("平移"), self._toggle_pan, checkable=True)
        self._btn_zoom = _icon_btn("zoom", tr("框选缩放"), self._toggle_zoom, checkable=True)
        self._btn_layout = _icon_btn("layout", tr("调整边距"), self.toolbar.configure_subplots)
        self._btn_curves = _icon_btn("curves", tr("曲线与坐标轴"), self.toolbar.edit_parameters)
        self._btn_quick_save = _icon_btn("save", tr("保存当前视图"), self.toolbar.save_figure)
        for b in (self._btn_home, self._btn_back, self._btn_fwd, self._btn_pan, self._btn_zoom,
                  self._btn_layout, self._btn_curves, self._btn_quick_save):
            tb.addWidget(b)

        tb.addStretch(1)
        tb.addWidget(self._coords_lbl)

        self.btn_style = QPushButton(tr("图形样式"), self)
        self.btn_style.setIcon(ui_icon("style", TEXT_2, 16))
        self.btn_style.setIconSize(QSize(16, 16))
        self.btn_style.clicked.connect(self._toggle_style_popup)
        self.btn_export = QPushButton(tr("导出图片"), self)
        self.btn_export.setIcon(ui_icon("export", TEXT_2, 16))
        self.btn_export.setIconSize(QSize(16, 16))
        self.btn_export.clicked.connect(self._toggle_export_popup)
        tb.addSpacing(6)
        tb.addWidget(self.btn_style)
        tb.addSpacing(4)
        tb.addWidget(self.btn_export)

        # ---- bottom single row of toggles
        toggles = QHBoxLayout()
        toggles.setContentsMargins(0, 2, 0, 0)
        toggles.setSpacing(14)
        for w in (self.fill, self.vertical, self.legend, self.grid, self.ef_line):
            toggles.addWidget(w)
        toggles.addStretch(1)
        self._toggle_row = toggles

        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 10, 14, 10)
        lay.setSpacing(6)
        lay.addLayout(self._header_slot)
        lay.addLayout(tb)
        lay.addWidget(self._host, 1)
        lay.addLayout(toggles)

        for w in (self.font, self.lw):
            w.valueChanged.connect(self._changed)
        for w in (self.fill, self.vertical, self.legend, self.grid, self.ef_line):
            w.toggled.connect(self._changed)
        for w in (self.ymin, self.ymax, self.title):
            w.editingFinished.connect(self._changed)

    def set_header(self, item):
        """Insert a page-specific control row above the plot icon toolbar."""
        while self._header_slot.count():
            old = self._header_slot.takeAt(0)
            if old.widget() is not None:
                old.widget().setParent(None)
        if isinstance(item, QWidget):
            self._header_slot.addWidget(item)
        else:
            wrap = QWidget(self)
            item.setContentsMargins(0, 0, 0, 4)
            wrap.setLayout(item)
            self._header_slot.addWidget(wrap)

    def add_footer(self, *widgets):
        """Add page-specific controls at the right end of the toggle row."""
        for w in widgets:
            self._toggle_row.addWidget(w)

    def set_hint(self, text: str):
        self._host.set_hint(text)
        self._update_hint_visibility()

    def _update_hint_visibility(self):
        self._host.set_hint_visible(len(self.figure.axes) == 0)

    def _toggle_pan(self):
        self.toolbar.pan()
        mode = str(getattr(self.toolbar, "mode", "")).lower()
        self._btn_pan.setChecked("pan" in mode)
        self._btn_zoom.setChecked("zoom" in mode)

    def _toggle_zoom(self):
        self.toolbar.zoom()
        mode = str(getattr(self.toolbar, "mode", "")).lower()
        self._btn_pan.setChecked("pan" in mode)
        self._btn_zoom.setChecked("zoom" in mode)

    def _toggle_style_popup(self):
        if self._style_popup.isVisible():
            self._style_popup.hide()
        else:
            self._export_popup.hide()
            self._style_popup.show_below(self.btn_style)

    def _toggle_export_popup(self):
        if self._export_popup.isVisible():
            self._export_popup.hide()
        else:
            self._style_popup.hide()
            self._export_popup.show_below(self.btn_export)

    def _on_mouse_move(self, event):
        if event.inaxes is not None and event.xdata is not None and event.ydata is not None:
            self._coords_lbl.setText(f"x={event.xdata:.3g}  y={event.ydata:.3g}")
        else:
            self._coords_lbl.setText("")

    def _changed(self, *a):
        if self.redraw_cb:
            self.redraw_cb()

    @staticmethod
    def _num(edit):
        t = edit.text().strip()
        try:
            return float(t) if t else None
        except ValueError:
            return None

    def state(self):
        """Settings of the picture for the work file."""
        out = {k: getattr(self, k).value() for k in ("font", "lw", "exp_w", "exp_h", "exp_dpi")}
        out |= {k: getattr(self, k).isChecked() for k in ("fill", "vertical", "legend", "grid", "ef_line")}
        return out | {k: getattr(self, k).text() for k in ("ymin", "ymax", "title")}

    def set_state(self, s):
        for k, v in (s or {}).items():
            w = getattr(self, k, None)
            if isinstance(w, QCheckBox):
                w.setChecked(bool(v))
            elif isinstance(w, QLineEdit):
                w.setText(str(v))
            elif hasattr(w, "setValue"):
                w.setValue(v)

    def style(self, xmin=None, xmax=None, mirror_beta=True):
        return PlotStyle(font_size=self.font.value(), line_width=self.lw.value(), fill=self.fill.isChecked(),
                         legend=self.legend.isChecked(), grid=self.grid.isChecked(),
                         fermi_line=self.ef_line.isChecked(), vertical=self.vertical.isChecked(),
                         mirror_beta=mirror_beta, xmin=xmin, xmax=xmax, ymin=self._num(self.ymin),
                         ymax=self._num(self.ymax), title=self.title.text().strip())

    def draw(self):
        self._update_hint_visibility()
        self.canvas.draw_idle()

    def save_figure(self):
        self._export_popup.hide()
        path, _ = QFileDialog.getSaveFileName(self, tr("保存图片"), str(Path(last_dir()) / "figure.png"),
                                              "PNG (*.png);;PDF (*.pdf);;SVG (*.svg);;TIFF (*.tif)")
        if not path:
            return
        remember_dir(path)
        old = self.figure.get_size_inches()
        try:
            self.figure.set_size_inches(self.exp_w.value(), self.exp_h.value())
            self.figure.tight_layout()
            self.figure.savefig(path, dpi=self.exp_dpi.value(), bbox_inches="tight")
        except Exception as e:
            error_box(self, tr("保存失败"), str(e))
        finally:
            self.figure.set_size_inches(*old)
            self.figure.tight_layout()
            self.canvas.draw_idle()


def card(title: str | None = None, layout=None, margins=(16, 14, 16, 16), spacing=10) -> QFrame:
    """Create a white rounded surface card with optional title inside."""
    frame = QFrame()
    frame.setObjectName("card")
    frame.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
    outer = QVBoxLayout(frame)
    outer.setContentsMargins(*margins)
    outer.setSpacing(spacing)
    if title:
        lbl = QLabel(title)
        set_role(lbl, "cardTitle")
        outer.addWidget(lbl)
    if layout is not None:
        if isinstance(layout, QWidget):
            outer.addWidget(layout, 1)
        else:
            outer.addLayout(layout, 1)
    return frame


def group(title, layout) -> QFrame:
    """Card with an internal semi-bold title and 16 px padding."""
    return card(title=title, layout=layout, margins=(16, 14, 16, 16), spacing=10)


class _SideScrollArea(QScrollArea):
    """Vertical-only scroll area whose minimum width tracks its content's minimum width."""

    def __init__(self, content: QWidget, min_width: int = 340, max_min_width: int = 410, parent=None):
        super().__init__(parent)
        self._base_min = min_width
        self._max_min = max_min_width
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setWidget(content)
        content.installEventFilter(self)
        self._sync_min_width()

    def _sync_min_width(self):
        w = self.widget()
        if w is None:
            return
        st = self.style()
        sb_w = st.pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent) if st is not None else 12
        content_min = w.minimumSizeHint().width()
        target = max(self._base_min, min(self._max_min, content_min + sb_w + 2))
        if content_min + sb_w + 2 > self._max_min:
            # Never clip content horizontally: follow content min width if needed
            target = content_min + sb_w + 2
        if self.minimumWidth() != target:
            self.setMinimumWidth(target)

    def eventFilter(self, obj, event):
        if obj is self.widget() and event.type() in (QEvent.Type.LayoutRequest, QEvent.Type.Resize, QEvent.Type.Show):
            self._sync_min_width()
        return super().eventFilter(obj, event)

    def showEvent(self, event):
        self._sync_min_width()
        super().showEvent(event)


def side_panel(widget: QWidget, min_width: int = 360, max_width: int = 400) -> QScrollArea:
    """Wrap a left-column control stack in a vertical-only QScrollArea sized to fit."""
    return _SideScrollArea(widget, min_width=min_width, max_min_width=max_width)


def plot_table_splitter(plot: QWidget, table_card: QWidget) -> QSplitter:
    """Plot above, tables below; the table part always keeps a few readable rows."""
    sp = QSplitter(Qt.Orientation.Vertical)
    sp.addWidget(plot)
    sp.addWidget(table_card)
    sp.setChildrenCollapsible(False)
    plot.setMinimumHeight(300)
    table_card.setMinimumHeight(170)
    sp.setStretchFactor(0, 3)
    sp.setStretchFactor(1, 2)
    sp.setSizes([540, 260])
    return sp


def show_markdown(browser: QTextBrowser, text: str) -> None:
    """Show a Markdown document. Qt ignores style sheets for Markdown, so spacing, code and tables are set here."""
    browser.setMarkdown(text)
    doc = browser.document()
    mono = ["Cascadia Mono", "Consolas", "Microsoft YaHei UI"]
    cur = QTextCursor(doc)
    cur.beginEditBlock()

    def is_code(b):
        return b.isValid() and (b.blockFormat().hasProperty(QTextFormat.Property.BlockCodeFence)
                                or b.blockFormat().hasProperty(QTextFormat.Property.BlockCodeLanguage)
                                or b.blockFormat().nonBreakableLines())

    b = doc.begin()
    while b.isValid():
        bf = b.blockFormat()
        code = is_code(b)
        level = bf.headingLevel()
        # Qt draws "---" as a black line; the space above headings separates sections well enough
        bf.clearProperty(QTextFormat.Property.BlockTrailingHorizontalRulerWidth)
        if code:
            bf.setBackground(QColor(BG))
            bf.setLineHeight(100.0, QTextBlockFormat.LineHeightTypes.SingleHeight.value)
            bf.setTopMargin(0 if is_code(b.previous()) else 6)
            bf.setBottomMargin(0 if is_code(b.next()) else 12)
            bf.setLeftMargin(0)
            bf.setTextIndent(12)
        elif level:
            bf.setTopMargin({1: 0, 2: 26, 3: 18}.get(level, 14))
            bf.setBottomMargin({1: 12, 2: 10}.get(level, 6))
        else:
            bf.setLineHeight(145.0, QTextBlockFormat.LineHeightTypes.ProportionalHeight.value)
            if QTextCursor(b).currentTable() is None:
                bf.setTopMargin(2)
                bf.setBottomMargin(4 if b.textList() else 8)
        cur.setPosition(b.position())
        cur.setBlockFormat(bf)
        spans = []
        it = b.begin()
        while not it.atEnd():
            fr = it.fragment()
            if fr.isValid():
                spans.append((fr.position(), fr.length(), fr.charFormat()))
            it += 1
        for pos, n, cf in spans:
            fixed = cf.fontFixedPitch()
            if level:
                cf.clearProperty(QTextFormat.Property.FontSizeAdjustment)
                cf.setFontPointSize({1: 17.0, 2: 13.0, 3: 11.0}.get(level, 10.0))
                cf.setFontWeight(QFont.Weight.DemiBold)
            if fixed or code:
                cf.setFontFamilies(mono)
                if not level:
                    cf.setFontPointSize(9.0)
                if not level and not code:
                    cf.setBackground(QColor(BG))
            if level or fixed or code:
                cur.setPosition(pos)
                cur.setPosition(pos + n, QTextCursor.MoveMode.KeepAnchor)
                cur.setCharFormat(cf)
        b = b.next()
    for fr in doc.rootFrame().childFrames():
        if isinstance(fr, QTextTable):
            tf = fr.format()
            tf.setBorder(1)
            tf.setBorderCollapse(True)
            tf.setBorderStyle(QTextFrameFormat.BorderStyle.BorderStyle_Solid)
            tf.setBorderBrush(QColor(BORDER))
            tf.setCellPadding(7)
            tf.setCellSpacing(0)
            tf.setTopMargin(6)
            tf.setBottomMargin(14)
            fr.setFormat(tf)
            for c in range(fr.columns()):
                cell = fr.cellAt(0, c)
                hf = cell.format()
                hf.setBackground(QColor(BG))
                cell.setFormat(hf)
    cur.endEditBlock()
    browser.moveCursor(QTextCursor.MoveOperation.Start)


def form(*rows):
    f = QFormLayout()
    f.setLabelAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    f.setHorizontalSpacing(10)
    f.setVerticalSpacing(8)
    f.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
    for lab, w in rows:
        if isinstance(w, (list, tuple)):
            h = QHBoxLayout()
            h.setContentsMargins(0, 0, 0, 0)
            h.setSpacing(6)
            for x in w:
                if isinstance(x, str):
                    h.addWidget(QLabel(x))
                else:
                    h.addWidget(x)
            f.addRow(lab, h)
        else:
            f.addRow(lab, w)
    return f


def tool_button(text, tip=""):
    b = QToolButton()
    b.setText(text)
    b.setToolTip(tip)
    return b
