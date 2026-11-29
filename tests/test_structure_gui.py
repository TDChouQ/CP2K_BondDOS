"""GUI tests for StructureView, StructurePage, shared LoaderBar, and PDOS-only flow (offscreen Qt)."""
import os
import sys
import time
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("BONDDOS_NO_DIALOG", "1")

PySide6 = pytest.importorskip("PySide6")
from PySide6.QtCore import QPoint, Qt  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bonddos.kspace import Bond  # noqa: E402
from bonddos.session import BondRequest  # noqa: E402
from bonddos.structure import atom_distance, read_structure_file  # noqa: E402

REAL = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2"
MNO_DIR = REAL / "MnO_fm_uks_3x3x3_smear"
MNO_MOKP = MNO_DIR / "cohp_mo-1_0.mokp"
SI_INP = ROOT / "examples" / "cp2k_input" / "Si_rks.inp"


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication([])
    yield app
    app.closeAllWindows()
    app.processEvents()
    if "matplotlib" in sys.modules:
        import matplotlib
        matplotlib.use("Agg", force=True)


def wait_until(qapp, pred, timeout_s: float = 60.0, msg: str = "timed out"):
    deadline = time.monotonic() + timeout_s
    while not pred():
        if time.monotonic() > deadline:
            raise AssertionError(msg)
        qapp.processEvents()
        time.sleep(0.02)
    qapp.processEvents()


def test_structure_page_click_and_link(qapp, no_unexpected_dialogs):
    from bonddos.gui.app import MainWindow
    win = MainWindow()
    try:
        win.resize(1480, 920)
        win.show()
        qapp.processEvents()

        # Load MnO fixture through session + CohpPage._loaded path
        win.loader.set_paths(str(MNO_MOKP), str(MNO_DIR))
        win.session.load(MNO_MOKP, MNO_DIR, win.cohp.ksset.currentData(), "FULL", "XYZ")
        win.cohp._loaded(True)
        qapp.processEvents()

        nav_labels = [win.nav.item(i).text() for i in range(win.nav.count())]
        assert "结构 / 选原子" in nav_labels
        idx_pop = nav_labels.index("电荷与原子 PDOS")
        idx_struct = nav_labels.index("结构 / 选原子")
        assert idx_struct == idx_pop + 1

        # Lazy highlight check while structure page is hidden
        b_sample = Bond(1, 2, (0, 0, -1), (0, 0, -1), 2.2225, "IMAGE", "Mn1–O2 [0 0 -1]")
        win.cohp.bond_highlighted.emit(b_sample)
        assert win.structure._highlight_dirty is True
        assert win.structure.view._highlight_pair is None

        win.nav.setCurrentRow(idx_struct)
        qapp.processEvents()
        assert win.structure._highlight_dirty is False
        assert win.structure.view._highlight_pair is not None

        page = win.structure
        view = page.view
        scene = view.scene
        assert scene is not None
        assert scene.n_home == 2
        assert not page.chk_metal.isChecked()
        assert len(scene.bonds) == 12
        assert page.atom_table.rowCount() == 2

        # Ensure -0.0000 never appears in the atom table
        for r in range(page.atom_table.rowCount()):
            for c in range(2, 5):
                assert page.atom_table.item(r, c).text() != "-0.0000"

        idx_mn1 = 0
        idx_o2_img = next(
            b.b if b.a == idx_mn1 else b.a
            for b in scene.bonds
            if (b.a == idx_mn1 and scene.atoms[b.b].is_image and scene.atoms[b.b].element == "O")
            or (b.b == idx_mn1 and scene.atoms[b.a].is_image and scene.atoms[b.a].element == "O")
        )

        view.set_view_preset("default")
        qapp.processEvents()
        p_mn = view.atom_screen_pos(idx_mn1)
        p_o = view.atom_screen_pos(idx_o2_img)
        assert view.pick_at(p_mn[0], p_mn[1]) == idx_mn1
        assert view.pick_at(p_o[0], p_o[1]) == idx_o2_img

        QTest.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(int(round(p_mn[0])), int(round(p_mn[1]))))
        QTest.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(int(round(p_o[0])), int(round(p_o[1]))))
        qapp.processEvents()

        assert view.selected_scene_indices() == [idx_mn1, idx_o2_img]
        assert page.sel_edit.text() == "1,2"
        assert page.cp2k_list_edit.text() == "LIST 1 2"
        assert page.b_add_bond.isEnabled()

        # Blank click does NOT clear selection
        QTest.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(12, 12))
        qapp.processEvents()
        assert view.selected_scene_indices() == [idx_mn1, idx_o2_img]

        before_rows = win.cohp.bonds.rowCount()
        page.b_add_bond.click()
        qapp.processEvents()
        assert win.cohp.bonds.rowCount() == before_rows + 1
        bond_str = win.cohp.bonds.item(before_rows, 0).text()
        rq = BondRequest.parse(bond_str)
        expected_d = atom_distance(scene.atoms[idx_mn1].pos, scene.atoms[idx_o2_img].pos)
        assert win.session.system.structure.distance(rq.a, rq.b, rq.r) == pytest.approx(expected_d, abs=1e-6)

        # Deduplication check
        page.b_add_bond.click()
        qapp.processEvents()
        assert win.cohp.bonds.rowCount() == before_rows + 1

        # Send to PDOS atom groups
        win.pop.groups.clear()
        page.b_add_group.click()
        qapp.processEvents()
        groups = win.pop.parse_groups()
        assert len(groups) == 1
        assert groups[0].atoms == [1, 2]

        QTest.keyClick(view, Qt.Key.Key_Escape)
        qapp.processEvents()
        assert view.selected_scene_indices() == []
    finally:
        win.close()
        qapp.processEvents()


def test_pdos_only_flow(qapp, no_unexpected_dialogs):
    from bonddos.gui.app import MainWindow
    win = MainWindow()
    try:
        win.resize(1480, 920)
        win.show()
        nav_labels = [win.nav.item(i).text() for i in range(win.nav.count())]
        win.nav.setCurrentRow(nav_labels.index("电荷与原子 PDOS"))
        qapp.processEvents()

        # Load ONLY .mokp (no KS folder!) via PopPage top LoaderBar
        win.pop.loader_bar.mokp.setText(str(MNO_MOKP))
        win.pop.loader_bar.ksdir.clear()
        win.pop.loader_bar.b_load.click()
        wait_until(qapp, lambda: (not win.loader.is_busy()) and (win.session.system is not None),
                   msg="LoaderBar failed to finish loading .mokp")

        # Shared paths synced across all three pages
        assert win.cohp.loader_bar.mokp.text() == str(MNO_MOKP)
        assert win.structure.loader_bar.mokp.text() == str(MNO_MOKP)
        assert win.structure.view.scene is not None

        # Pick Mn1 in StructurePage and send to PDOS atom group
        win.nav.setCurrentRow(nav_labels.index("结构 / 选原子"))
        qapp.processEvents()
        p_mn = win.structure.view.atom_screen_pos(0)
        QTest.mouseClick(win.structure.view, Qt.MouseButton.LeftButton,
                         pos=QPoint(int(round(p_mn[0])), int(round(p_mn[1]))))
        qapp.processEvents()
        win.pop.groups.clear()
        win.structure.group_name.setText("Mn_pick")
        win.structure.b_add_group.click()
        qapp.processEvents()

        # Run PDOS on PopPage and verify output curves
        win.nav.setCurrentRow(nav_labels.index("电荷与原子 PDOS"))
        qapp.processEvents()
        win.pop.b_pdos.click()
        wait_until(qapp, lambda: win.pop.worker is not None and (not win.pop.worker.isRunning()) and len(win.pop.series) > 0,
                   msg="PopPage PDOS worker timed out")
        assert any(s.name.startswith("Mn_pick") for s in win.pop.series)
        assert all(np.all(np.isfinite(s.y)) for s in win.pop.series)
    finally:
        win.close()
        qapp.processEvents()


def test_structure_mismatch_guard(qapp, no_unexpected_dialogs):
    from bonddos.gui.app import MainWindow
    win = MainWindow()
    try:
        win.resize(1480, 920)
        win.show()
        nav_labels = [win.nav.item(i).text() for i in range(win.nav.count())]
        win.nav.setCurrentRow(nav_labels.index("结构 / 选原子"))
        win.loader.set_paths(str(MNO_MOKP), "")
        win.session.load(MNO_MOKP, None, None, "FULL", "XYZ")
        win.cohp.on_loaded()
        win.pop.on_loaded()
        win.structure.on_loaded()
        qapp.processEvents()

        # Load mismatched Si_rks.inp -> should record warning dialog and disable send buttons
        cell, atoms, per = read_structure_file(SI_INP)
        win.structure.load_external_structure(cell, atoms, per, "Si_rks.inp")
        qapp.processEvents()

        assert len(no_unexpected_dialogs) == 1
        assert "不一致" in no_unexpected_dialogs[0][2]
        no_unexpected_dialogs.clear()

        assert win.structure.mismatch_lbl.isVisible()
        win.structure.view.set_selected_scene_indices([0, 1], emit=True)
        qapp.processEvents()
        assert not win.structure.b_add_bond.isEnabled()
        assert not win.structure.b_add_group.isEnabled()
    finally:
        win.close()
        qapp.processEvents()
