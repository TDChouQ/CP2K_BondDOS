"""Tests for independent Gamma-only (no &KPOINTS, OT & diagonalization) mode and k-point regression."""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from bonddos import cli  # noqa: E402
from bonddos.cp2k_template import cp2k_template, cp2k_template_gamma  # noqa: E402
from bonddos.gamma import discover_gamma_folder, load_gamma_system  # noqa: E402
from bonddos.mokp import MOKPError  # noqa: E402
from bonddos.population import PDOSGroup  # noqa: E402
from bonddos.session import BondRequest, BondSession  # noqa: E402

REAL = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2"
GAMMA_OT1 = REAL / "gamma_ot1"
GAMMA_OT2 = REAL / "gamma_ot2"
GAMMA_OT3 = REAL / "gamma_ot3"


def _load_ref(folder: Path):
    return json.loads((folder / "reference_gamma.json").read_text(encoding="utf-8"))


def test_kpoint_mokp_regression():
    """Original k-point (.mokp) flow produces exact reference.json numbers unchanged."""
    for name in ("graphene_3x3x1_smear", "MnO_fm_uks_3x3x3_smear"):
        case = REAL / name
        ref = json.loads((case / "reference.json").read_text(encoding="utf-8"))
        s = BondSession()
        s.settings.basis = "ao"
        s.settings.cohp_gauge = "raw"
        s.load(case / "cohp_mo-1_0.mokp", case)
        assert all(c.ok for c in s.system.checks)
        assert not getattr(s.system, "is_gamma_only", False)
        res = s.compute([BondRequest(b["a"], b["b"], tuple(b["R"])) for b in ref["bonds"]])
        for b, r in zip(ref["bonds"], res):
            for q, vals in b["ao"].items():
                for key, v in vals.items():
                    assert r.integrals[q][key] == pytest.approx(v, abs=ref["tol"])
        pm, _ = s.compute_populations()
        assert pm.charges == pytest.approx(ref["mulliken_charges_cp2k"], abs=2e-5)


def test_gamma_vs_mokp_ot1_rks_ot():
    ref = _load_ref(GAMMA_OT1)
    s = BondSession()
    s.settings.emin, s.settings.emax, s.settings.de = -12.0, 8.0, 0.05
    s.load_gamma(GAMMA_OT1)
    assert all(c.ok for c in s.system.checks)
    assert s.eref == pytest.approx(ref["eref_eV"], abs=1e-4)

    nmo_m = ref["nmo_mokp"]
    assert s.system.d.eig[(0, 0)][:nmo_m] == pytest.approx(ref["eig_ha"]["0"], abs=1e-6)
    assert s.system.d.occ[(0, 0)][:nmo_m] == pytest.approx(ref["occ"]["0"], abs=1e-8)

    res = s.compute([BondRequest(b["a"], b["b"], mode="PAIR") for b in ref["bonds"]])
    for r, b in zip(res, ref["bonds"]):
        for q, d in b["integrals"].items():
            for k, v in d.items():
                assert r.integrals[q][k] == pytest.approx(v, abs=1e-5)

    pm, pl = s.compute_populations()
    assert pm.charges == pytest.approx(ref["mulliken_charges"], abs=1e-5)
    assert pl.charges == pytest.approx(ref["lowdin_charges"], abs=1e-5)

    groups = [PDOSGroup(f"atom{idx}", [idx], "l") for idx in ref["pdos_atoms"]]
    grid, cur = s.pdos(groups, method="mulliken", include_tdos=True)
    # Compare PDOS within energy range covered by the control .mokp (ADDED_MOS 40)
    max_diag_ev = float(np.max(ref["eig_ha"]["0"])) * 27.211386245988 - ref["eref_eV"] - 1.0
    m = grid <= max_diag_ev
    for k in cur[0]:
        assert cur[0][k][m] == pytest.approx(np.array(ref["pdos"]["0"][k])[m], rel=1e-4, abs=2e-4)

    # Virtual orbital truncation option keeps occupied states and identical integrals
    s_cut = BondSession()
    s_cut.load_gamma(GAMMA_OT1, max_unocc_ev=5.0)
    assert s_cut.system.nmo < s.system.nmo
    res_cut = s_cut.compute([BondRequest(1, 2, mode="PAIR")])
    assert res_cut[0].integrals["cohp"]["total"] == pytest.approx(res[0].integrals["cohp"]["total"], abs=1e-7)


def test_gamma_vs_mokp_ot2_uks_ot():
    ref = _load_ref(GAMMA_OT2)
    s = BondSession()
    s.settings.emin, s.settings.emax, s.settings.de = -12.0, 8.0, 0.05
    s.load_gamma(GAMMA_OT2)
    assert s.system.ns == 2
    assert all(c.ok for c in s.system.checks)
    assert s.eref == pytest.approx(ref["eref_eV"], abs=1e-4)

    nmo_m = ref["nmo_mokp"]
    for sp in (0, 1):
        assert s.system.d.eig[(0, sp)][:nmo_m] == pytest.approx(ref["eig_ha"][str(sp)], abs=1e-6)
        assert s.system.d.occ[(0, sp)][:nmo_m] == pytest.approx(ref["occ"][str(sp)], abs=1e-8)

    res = s.compute([BondRequest(b["a"], b["b"], mode="PAIR") for b in ref["bonds"]])
    for r, b in zip(res, ref["bonds"]):
        for q, d in b["integrals"].items():
            for k, v in d.items():
                assert r.integrals[q][k] == pytest.approx(v, abs=1e-5)

    pm, pl = s.compute_populations()
    assert pm.charges == pytest.approx(ref["mulliken_charges"], abs=1e-5)
    assert pl.charges == pytest.approx(ref["lowdin_charges"], abs=1e-5)
    assert pm.moments == pytest.approx(ref["mulliken_moments"], abs=1e-5)
    assert pl.moments == pytest.approx(ref["lowdin_moments"], abs=1e-5)

    groups = [PDOSGroup(f"atom{idx}", [idx], "l") for idx in ref["pdos_atoms"]]
    grid, cur = s.pdos(groups, method="mulliken", include_tdos=True)
    for sp in (0, 1):
        for k in cur[sp]:
            assert cur[sp][k] == pytest.approx(np.array(ref["pdos"][str(sp)][k]), abs=1e-5)


def test_gamma_vs_mokp_ot3_diag_smear():
    files = discover_gamma_folder(GAMMA_OT3)
    assert len(files.all_mologs) == 3
    assert files.molog_file.name == "ot_mo-1_0.MOLog"

    ref = _load_ref(GAMMA_OT3)
    s = BondSession()
    s.settings.emin, s.settings.emax, s.settings.de = -12.0, 8.0, 0.05
    s.load_gamma(GAMMA_OT3)
    assert all(c.ok for c in s.system.checks)
    assert s.eref == pytest.approx(ref["eref_eV"], abs=1e-4)

    nmo_m = ref["nmo_mokp"]
    assert s.system.d.eig[(0, 0)][:nmo_m] == pytest.approx(ref["eig_ha"]["0"], abs=1e-6)
    assert s.system.d.occ[(0, 0)][:nmo_m] == pytest.approx(ref["occ"]["0"], abs=1e-6)

    res = s.compute([BondRequest(b["a"], b["b"], mode="PAIR") for b in ref["bonds"]])
    for r, b in zip(res, ref["bonds"]):
        for q, d in b["integrals"].items():
            for k, v in d.items():
                assert r.integrals[q][k] == pytest.approx(v, abs=1e-5)

    pm, _ = s.compute_populations()
    assert pm.charges == pytest.approx(ref["mulliken_charges"], abs=1e-5)


def test_gamma_missing_files_errors(tmp_path):
    # Missing all files
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(MOKPError, match="S CSR"):
        load_gamma_system(empty)

    # Copy ot2 but remove MOLog
    no_mo = tmp_path / "no_mo"
    no_mo.mkdir()
    for p in GAMMA_OT2.iterdir():
        if p.suffix.lower() != ".molog":
            (no_mo / p.name).write_bytes(p.read_bytes())
    with pytest.raises(MOKPError, match="MOLog"):
        load_gamma_system(no_mo)

    # Remove .out and POTENTIAL -qZ from .inp -> electron count unknown
    no_el = tmp_path / "no_el"
    no_el.mkdir()
    for p in GAMMA_OT2.iterdir():
        if p.suffix.lower() == ".out" or p.name == "reference_gamma.json":
            continue
        if p.suffix.lower() == ".inp":
            lines = [ln for ln in p.read_text(encoding="utf-8").splitlines() if "POTENTIAL" not in ln.upper()]
            (no_el / p.name).write_text("\n".join(lines), encoding="utf-8")
        else:
            (no_el / p.name).write_bytes(p.read_bytes())
    with pytest.raises(ValueError, match="价电子数"):
        load_gamma_system(no_el)


def test_gamma_cli_and_template(tmp_path):
    # No Qt imported by bonddos.gamma
    code = f"import sys; sys.path.insert(0, {str(ROOT)!r}); import bonddos.gamma; assert 'PySide6' not in sys.modules"
    subprocess.check_call([sys.executable, "-c", code])

    # Default template unchanged; --gamma prints Gamma-only template
    t_std = cp2k_template()
    t_gam = cp2k_template_gamma(uks=True, smear=True)
    assert "&KPOINTS" in t_std and "&MO_KP" in t_std
    non_comment_gam = "\n".join(ln for ln in t_gam.splitlines() if not ln.lstrip().startswith("!"))
    assert "&KPOINTS" not in non_comment_gam and "&S_CSR_WRITE" in t_gam and "ADD_LAST NUMERIC" in t_gam and "QS_SCF 0" in t_gam

    assert cli.main(["gamma-check", str(GAMMA_OT1)]) == 0
    out_csv = tmp_path / "gamma_pdos.csv"
    assert cli.main(["pdos", str(GAMMA_OT2), "--gamma", "--group", "O2: 1,2", "--out", str(out_csv)]) == 0
    assert out_csv.stat().st_size > 0

    cfg = tmp_path / "cohp_gamma.in"
    cfg.write_text(f"GAMMA_DIR = {GAMMA_OT1}\nBOND = 1 2\nOUTPUT_PREFIX = {tmp_path / 'res' / 'G'}\n", encoding="utf-8")
    assert cli.main(["cohp", str(cfg)]) == 0
    assert (tmp_path / "res" / "G_bonds.csv").stat().st_size > 0


def _wait_until(qapp, pred, timeout_s=60.0, msg="timed out"):
    deadline = time.monotonic() + timeout_s
    while not pred():
        if time.monotonic() > deadline:
            raise AssertionError(msg)
        qapp.processEvents()
        time.sleep(0.02)
    qapp.processEvents()


def test_gamma_gui_offscreen(no_unexpected_dialogs):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    PySide6 = pytest.importorskip("PySide6")  # noqa: F841
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication
    from bonddos.gui.app import MainWindow

    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    try:
        win.resize(1480, 920)
        win.show()
        app.processEvents()

        # Verify LoaderBar is unchanged before Gamma data is loaded
        assert win.cohp.loader_bar.mokp.placeholderText() == "选择 cohp_mo-1_0.mokp"
        assert not win.cohp.loader_bar.gamma_banner.isVisible()

        nav_labels = [win.nav.item(i).text() for i in range(win.nav.count())]
        idx_gamma = nav_labels.index("Γ 点模式（无 k 点）")
        idx_struct = nav_labels.index("结构 / 选原子")
        idx_pop = nav_labels.index("电荷与原子 PDOS")
        idx_cohp = nav_labels.index("k 点成键 COHP")
        assert idx_gamma == idx_struct + 1

        # Load gamma_ot1 in GammaPage
        win.nav.setCurrentRow(idx_gamma)
        win.gamma.folder_edit.setText(str(GAMMA_OT1))
        win.gamma.scan_folder()
        win.gamma.b_run.click()
        _wait_until(app, lambda: (win.gamma.worker is not None and not win.gamma.worker.isRunning()
                                  and win.session.system is not None), msg="GammaPage worker timed out")
        assert getattr(win.session.system, "is_gamma_only", False)
        assert not win.cohp.loader_bar.gamma_banner.isHidden()

        # StructurePage: click two Si atoms -> add PDOS group + PAIR COHP bond
        win.nav.setCurrentRow(idx_struct)
        app.processEvents()
        view = win.structure.view
        p0 = view.atom_screen_pos(0)
        p1 = view.atom_screen_pos(1)
        QTest.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(int(round(p0[0])), int(round(p0[1]))))
        QTest.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(int(round(p1[0])), int(round(p1[1]))))
        app.processEvents()

        win.pop.groups.clear()
        win.structure.group_name.setText("Si_pair")
        win.structure.b_add_group.click()
        win.cohp.bonds.setRowCount(0)
        win.structure.b_add_bond.click()
        app.processEvents()
        assert win.cohp.bonds.rowCount() == 1
        assert win.cohp.bonds.item(0, 0).text() == "1 2 PAIR"

        # PopPage: run PDOS
        win.nav.setCurrentRow(idx_pop)
        app.processEvents()
        win.pop.b_pdos.click()
        _wait_until(app, lambda: (win.pop.worker is not None and not win.pop.worker.isRunning()
                                  and len(win.pop.series) > 0), msg="PopPage worker timed out")

        # CohpPage: run PAIR bond calculation
        win.nav.setCurrentRow(idx_cohp)
        app.processEvents()
        win.cohp.basis.setCurrentIndex(win.cohp.basis.findData("ao"))       # the reference values are for the AO basis
        win.cohp.b_run.click()
        _wait_until(app, lambda: (win.cohp.worker is not None and not win.cohp.worker.isRunning()
                                  and len(win.session.results) > 0), msg="CohpPage worker timed out")
        ref = _load_ref(GAMMA_OT1)
        assert win.session.results[0].bond.mode == "PAIR"
        assert win.session.results[0].integrals["cohp"]["total"] == pytest.approx(
            ref["bonds"][0]["integrals"]["cohp"]["total"], abs=1e-5
        )
    finally:
        win.close()
        app.processEvents()
        if "matplotlib" in sys.modules:
            import matplotlib
            matplotlib.use("Agg", force=True)
