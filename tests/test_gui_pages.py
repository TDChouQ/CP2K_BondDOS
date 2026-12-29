"""Pages added in v1.8.0 and v1.9.0: comparison, coordination, texts, bands, open/drop, saved work."""
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")

from PySide6.QtCore import QMimeData, QPointF, Qt, QUrl  # noqa: E402
from PySide6.QtGui import QDropEvent  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402

from test_theme import app, window  # noqa: E402,F401  (fixtures)

REAL = Path(__file__).resolve().parent / "fixtures" / "real_cp2k_2026.2"
MNO, GRAPHENE = REAL / "MnO_fm_uks_3x3x3_smear", REAL / "graphene_3x3x1_smear"


def wait(app, cond, ms=60000):  # noqa: F811
    for _ in range(ms // 20):
        app.processEvents()
        if cond():
            return
        QTest.qWait(20)
    raise AssertionError("timed out")


def picture(panel):
    panel.canvas.draw()
    return np.asarray(panel.canvas.buffer_rgba()).copy()


def drop(app, window, paths):  # noqa: F811
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(p)) for p in paths])
    window.dropEvent(QDropEvent(QPointF(5, 5), Qt.DropAction.CopyAction, mime, Qt.MouseButton.LeftButton,
                                Qt.KeyboardModifier.NoModifier))
    app.processEvents()


def test_compare_page(app, window, tmp_path, no_unexpected_dialogs):  # noqa: F811
    drop(app, window, [MNO, GRAPHENE])
    page = window.compare
    wait(app, lambda: page.cases.rowCount() == 2)
    assert window.stack.currentWidget() is page and page.labels() == [MNO.name, GRAPHENE.name]
    page.cases.item(0, 0).setText("A")
    page.auto.setChecked(False)
    page.dmin.setValue(1.0)
    page.dmax.setValue(2.5)
    page.run()
    wait(app, lambda: page.comparison is not None and not page.worker.isRunning())
    rows = [(page.table.item(i, 0).text(), page.table.item(i, 1).text()) for i in range(page.table.rowCount())]
    assert set(rows) == {("Mn-O", "A"), ("C-C", GRAPHENE.name)}
    assert "自旋" in page.notes.toPlainText()
    assert page.plot.figure.axes and page.plot.figure.axes[0].patches
    for i in range(page.quantity.count()):
        page.quantity.setCurrentIndex(i)
    n = len(page.paths())
    page.add_paths([MNO])                                            # the same folder is not added twice
    assert len(page.paths()) == n


def test_open_env_texts_and_restore(app, window, tmp_path, no_unexpected_dialogs):  # noqa: F811
    from bonddos.gui.workstate import recent
    page = window.cohp
    drop(app, window, [MNO])
    wait(app, lambda: window.session.system is not None and not window.loader.is_busy())
    assert window.stack.currentWidget() is page and recent()
    page.bonds.setRowCount(0)
    page.append_bond_text("1 2 ALL")
    assert page.basis.currentData() == "auto"                        # the default of the window: minimal when possible
    page.run()
    wait(app, lambda: page.results.rowCount() == 6 and not page.worker.isRunning())
    text = page.text_view.toPlainText()
    assert "Mn" in text and "CP2K" in text
    assert window.session.settings.basis == "minimal" and not page.fallback
    page.basis.setCurrentIndex(page.basis.findData("minimal"))
    page.run_env()
    wait(app, lambda: page.env_table.rowCount() == 2)
    assert "八面体" in " ".join(page.env_table.item(0, j).text() for j in range(page.env_table.columnCount()))
    page.results.clearSelection()
    page.results.selectRow(2)
    page.plot.lw.setValue(3.0)
    page.plot.title.setText("MnO")
    page.redraw()
    before = picture(page.plot)
    window.bands.path.setPlainText("G 0 0 0\nX 0.5 0 0.5")
    f = tmp_path / "w.bonddos.json"
    f.write_text(json.dumps(window.work.state(), ensure_ascii=False), encoding="utf-8")

    page.plot.lw.setValue(1.0)
    page.plot.title.setText("")
    page.bonds.setRowCount(0)
    window.bands.path.clear()
    page.results.setRowCount(0)
    assert window.work.open_path(f)
    wait(app, lambda: page.results.rowCount() == 6 and not page.worker.isRunning())
    assert page.basis.currentData() == "minimal" and window.bands.path.toPlainText().startswith("G 0 0 0")
    assert np.array_equal(picture(page.plot), before)                # the same picture after opening the work file


def test_auto_basis_falls_back_and_config_keeps_ao(app, window, tmp_path, no_unexpected_dialogs):  # noqa: F811
    from bonddos.demo import generate_demo
    folder, *_ = generate_demo(tmp_path / "demo", mesh=(3, 3, 3))    # not a MOLOPT basis set
    page = window.cohp
    page.basis.setCurrentIndex(page.basis.findData("auto"))
    drop(app, window, [folder])
    wait(app, lambda: window.session.system is not None and not window.loader.is_busy())
    page.bonds.setRowCount(0)
    page.auto.setChecked(False)
    page.append_bond_text("1 2 0 0 0")
    page.run()
    wait(app, lambda: page.results.rowCount() == 1 and not page.worker.isRunning())
    assert window.session.settings.basis == "ao" and page.fallback
    cfg = tmp_path / "cohp.in"
    cfg.write_text(f"MOKP = {next(Path(folder).glob('*.mokp'))}\nBOND = 1 2\n", encoding="utf-8")
    page.load_config(str(cfg))
    assert page.basis.currentData() == "ao"                          # a configuration without COHP_BASIS means AO


def test_bands_page(app, window, tmp_path, no_unexpected_dialogs):  # noqa: F811
    page = window.bands
    window.show_page(page)
    window.work.open_path(GRAPHENE)
    wait(app, lambda: window.session.system is not None and not window.loader.is_busy())
    assert window.stack.currentWidget() is page
    page.path.setPlainText("G 0 0 0\nM 0.5 0 0\n\nK 1/3 1/3 0\nG 0 0 0")
    page.spacing.setValue(0.2)
    page.bonds.setText("C-C 1.2 1.6")
    page.run()
    wait(app, lambda: page.bands is not None and not page.worker.isRunning())
    assert [t for _, t in page.bands.path.ticks] == ["Γ", "M|K", "Γ"]
    assert [page.show_what.itemData(i) for i in range(page.show_what.count())] == ["weights", "cohp:C-C 1.2 1.6", "none"]
    pics = []
    for i in range(3):
        page.show_what.setCurrentIndex(i)
        pics.append(picture(page.plot))
    assert not np.array_equal(pics[0], pics[1]) and not np.array_equal(pics[1], pics[2])
    assert page.notes.toPlainText()
    b = page.bands
    ref = tmp_path / "x.bs"
    ref.write_text("# Set 1: x\n" + "".join(
        f"#  Point {i + 1}  Spin 1: {k[0]:.8f} {k[1]:.8f} {k[2]:.8f} 1.0\n# Band\n"
        + "".join(f" {n + 1} {e + b.eref:.8f} 2.0\n" for n, e in enumerate(b.energies[0, i, :4]))
        for i, k in enumerate(b.path.points)), encoding="utf-8")
    page.load_reference(ref)
    x, e = page.reference
    assert set(np.round(x, 6)) == set(np.round(b.path.x, 6)) and e.shape[2] == 4


def test_new_icons(app):  # noqa: F811
    from bonddos.gui.icons import icon
    for name in ("compare", "bands"):
        img = icon(name, "#000000", 20).pixmap(20, 20).toImage()
        assert any(img.pixelColor(x, y).alpha() for x in range(img.width()) for y in range(img.height()))
