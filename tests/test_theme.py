"""Appearance layer: theme, icons, layout at small sizes, plot card controls."""
import os

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QSettings  # noqa: E402
from PySide6.QtWidgets import QApplication, QComboBox, QScrollArea, QTableWidget  # noqa: E402


@pytest.fixture()
def app(tmp_path, monkeypatch):
    a = QApplication.instance() or QApplication([])
    from bonddos.gui import common, theme
    ini = str(tmp_path / "settings.ini")
    monkeypatch.setattr(common, "settings", lambda: QSettings(ini, QSettings.Format.IniFormat))
    from bonddos.gui.structure_view import ensure_ui_fonts
    ensure_ui_fonts()
    old = a.styleSheet(), a.font(), a.palette()
    theme.apply_theme(a)
    yield a
    a.setStyleSheet(old[0])
    a.setFont(old[1])
    a.setPalette(old[2])


@pytest.fixture()
def window(app):
    from bonddos.gui.app import MainWindow
    w = MainWindow()
    w.resize(1280, 760)
    w.show()
    app.processEvents()
    yield w
    w.close()


def test_theme_uses_shipped_images(app):
    from bonddos.gui import theme
    qss = app.styleSheet()
    assert theme.ACCENT in qss
    for name in ("chevron_down", "chevron_up", "chevron_down_disabled", "tick", "minus"):
        assert f"assets/ui/{name}.png" in qss
        assert (theme._resource_path(f"assets/ui/{name}@2x.png")).is_file()


def test_theme_survives_missing_images(monkeypatch):
    from bonddos.gui import theme
    monkeypatch.setattr(theme, "_ui_icon_url", lambda name: "")
    qss = theme.build_qss()
    assert "url(" not in qss and "None" not in qss


def test_every_icon_draws_something(app):
    from bonddos.gui.icons import icon
    for name in ("dos", "cohp", "charge", "structure", "gamma", "input", "method", "log", "refresh", "home", "back",
                 "forward", "pan", "zoom", "layout", "curves", "save", "style", "export", "folder", "close"):
        img = icon(name, "#000000", 20).pixmap(20, 20).toImage()
        painted = sum(img.pixelColor(x, y).alpha() > 40 for x in range(img.width()) for y in range(img.height()))
        assert painted > 8, name


def test_window_fits_a_1280_screen(app, window):
    assert window.minimumSizeHint().width() <= 1280
    assert window.width() == 1280
    for row in range(window.stack.count()):
        window.nav.setCurrentRow(row)
        app.processEvents()
        for area in window.stack.currentWidget().findChildren(QScrollArea):
            inner = area.widget()
            if inner is not None:
                assert inner.minimumSizeHint().width() <= area.viewport().width(), window.nav.item(row).text()


def test_page_header_and_status_bar(app, window):
    for row in range(window.nav.count()):
        window.nav.setCurrentRow(row)
        assert window.stack.currentIndex() == row
        assert window._page_title_lbl.text() == window.nav.item(row).text()
        assert window._page_desc_lbl.text()
    window.status("测试消息")
    assert window.statusBar().currentMessage() == "测试消息"
    assert window.statusBar().isVisible()


def test_short_combo_texts_are_not_cut(app, window):
    from PySide6.QtWidgets import QStyle, QStyleOptionComboBox
    window.nav.setCurrentRow(1)
    app.processEvents()
    for box in (window.cohp.q_plot, window.cohp.channel):
        assert isinstance(box, QComboBox)
        opt = QStyleOptionComboBox()
        box.initStyleOption(opt)
        r = box.style().subControlRect(QStyle.ComplexControl.CC_ComboBox, opt,
                                       QStyle.SubControl.SC_ComboBoxEditField, box)
        assert box.fontMetrics().horizontalAdvance(box.currentText()) <= r.width() - 6


def test_table_numbers_are_not_cut(app, window):
    """Columns must leave room for the cell padding set in the style sheet."""
    window.dos.load_example()
    app.processEvents()
    checked = 0
    table = next(t for t in window.dos.findChildren(QTableWidget) if t.rowCount())
    for r in range(table.rowCount()):
        for c in range(table.columnCount()):
            item = table.item(r, c)
            if item and item.text() and table.columnWidth(c) < 200:
                need = table.fontMetrics().horizontalAdvance(item.text()) + 2 * 11 + 4
                assert table.columnWidth(c) >= need, (r, c, item.text())
                checked += 1
    assert checked > 10


def test_structure_refits_until_the_user_zooms(app):
    from types import SimpleNamespace

    import numpy as np
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QResizeEvent, QWheelEvent

    from bonddos.gui.structure_view import StructureView

    v = StructureView()
    v.resize(120, 90)
    pts = np.array([[0.0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]])
    v.scene = SimpleNamespace(positions=pts, n_home=4, cell=None, atoms=[])
    v._fit_if_needed()
    small = v.camera.scale
    v.resize(900, 700)
    app.sendPostedEvents()
    v.resizeEvent(QResizeEvent(v.size(), v.size()))
    fitted = v.camera.scale
    assert fitted == pytest.approx(small * 700 / v.minimumHeight(), rel=0.01)   # small was fitted at the minimum size
    v.wheelEvent(QWheelEvent(QPointF(50, 50), QPointF(50, 50), QPoint(0, 0), QPoint(0, 240), Qt.MouseButton.NoButton,
                             Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase, False))
    zoomed = v.camera.scale
    v.resize(500, 400)
    v.resizeEvent(QResizeEvent(v.size(), v.size()))
    assert zoomed > fitted and v.camera.scale == zoomed


def test_plot_hint_only_when_empty_and_never_exported(app, window, tmp_path, monkeypatch):
    from matplotlib.image import imread
    from bonddos.gui import common
    dos = window.dos
    hint = dos.plot._host.hint_label
    assert not hint.isHidden()
    out = tmp_path / "empty.png"
    monkeypatch.setattr(common.QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(out), "")))
    monkeypatch.setattr(dos.plot.figure, "tight_layout", lambda *a, **k: None)
    dos.plot.figure.savefig(out)
    assert imread(out)[..., :3].min() == 1.0          # an empty figure is plain white: no hint text in it
    dos.load_example()
    app.processEvents()
    assert hint.isHidden()
    dos.plot.save_figure()
    assert imread(out)[..., :3].min() < 0.5
    dos.clear()
    assert not hint.isHidden()


def test_style_popup_controls_redraw(app, window):
    plot = window.dos.plot
    calls = []
    plot.redraw_cb = lambda: calls.append(1)
    plot.btn_style.click()
    assert plot._style_popup.isVisible()
    plot.font.setValue(14)
    plot.lw.setValue(2.4)
    plot.title.setText("T")
    plot.title.editingFinished.emit()
    assert plot._style_popup.isVisible()
    assert len(calls) == 3
    st = plot.style()
    assert (st.font_size, st.line_width, st.title) == (14, 2.4, "T")
    plot.btn_export.click()
    assert plot._export_popup.isVisible() and not plot._style_popup.isVisible()
    plot._export_popup.hide()


def test_document_pages_keep_their_text(app, window):
    """Restyling the Markdown must not lose content."""
    from pathlib import Path
    from PySide6.QtWidgets import QTextBrowser
    root = Path(__file__).resolve().parents[1]
    for name, browser in (("方法说明", window.methods), ("CP2K输入设置", window.cp2k_doc)):
        ref = QTextBrowser()
        ref.setMarkdown((root / "docs" / f"{name}.md").read_text(encoding="utf-8"))
        assert browser.toPlainText() == ref.toPlainText()
        assert len(browser.toPlainText()) > 1000
