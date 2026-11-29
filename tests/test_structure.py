"""Unit tests for bonddos.structure and read_mokp_structure (no Qt dependency)."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bonddos.bonding import BondingEngine, BondingOptions  # noqa: E402
from bonddos.kspace import KSystem, Structure  # noqa: E402
from bonddos.mokp import Atom, read_mokp, read_mokp_structure  # noqa: E402
from bonddos.session import BondRequest  # noqa: E402
from bonddos.structure import (  # noqa: E402
    Camera,
    atom_distance,
    bond_angle,
    bond_text,
    build_scene,
    compress_indices,
    covalent_radius,
    cp2k_list,
    dihedral_angle,
    element_color,
    read_cp2k_inp,
    read_structure_file,
    read_xyz,
)

REAL = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2"
MNO_MOKP = REAL / "MnO_fm_uks_3x3x3_smear" / "cohp_mo-1_0.mokp"
GRAPHENE_MOKP = REAL / "graphene_3x3x1_smear" / "cohp_mo-1_0.mokp"


def test_no_qt_imported():
    import subprocess
    code = (
        f"import sys; sys.path.insert(0, {str(ROOT)!r}); "
        "import bonddos.cli, bonddos.structure; "
        "assert 'PySide6' not in sys.modules"
    )
    subprocess.check_call([sys.executable, "-c", code])


def test_compress_indices():
    assert compress_indices([]) == ""
    assert compress_indices([5]) == "5"
    assert compress_indices([1, 2]) == "1,2"
    assert compress_indices([1, 2, 3, 4, 9]) == "1-4,9"
    assert compress_indices([9, 3, 1, 2, 4, 3, 11, 12, 13]) == "1-4,9,11-13"


def test_cp2k_list():
    assert cp2k_list([]) == ""
    assert cp2k_list([5]) == "LIST 5"
    assert cp2k_list([1, 2]) == "LIST 1 2"
    assert cp2k_list([1, 2, 3, 4, 9]) == "LIST 1..4 9"
    assert cp2k_list([9, 3, 1, 2, 4, 3, 11, 12, 13]) == "LIST 1..4 9 11..13"


def test_element_data_fallback():
    assert covalent_radius("Mn") > 1.0
    assert covalent_radius("MN") == covalent_radius("Mn")
    assert covalent_radius("Rn") > 1.0
    assert covalent_radius("Xx") > 0.0
    assert len(element_color("C")) == 3
    assert len(element_color("Unknown")) == 3


def test_read_mokp_structure_matches_full():
    for path in (MNO_MOKP, GRAPHENE_MOKP):
        cell_fast, atoms_fast = read_mokp_structure(path)
        full = read_mokp(path, keep_coefficients=False)
        assert np.allclose(cell_fast, full.cell, atol=1e-12)
        assert len(atoms_fast) == len(full.atoms)
        for af, ag in zip(atoms_fast, full.atoms):
            assert af.index == ag.index
            assert af.element == ag.element
            assert np.allclose(af.pos, ag.pos, atol=1e-12)


def test_build_scene_preserves_cp2k_order():
    cell = np.diag([10.0, 10.0, 10.0])
    # Deliberately unsorted elements: O(1), Mn(2), C(3)
    atoms = [
        Atom(1, "O", 8, 6.0, np.array([1.0, 1.0, 1.0]), 1, 4),
        Atom(2, "Mn", 25, 15.0, np.array([3.0, 1.0, 1.0]), 5, 14),
        Atom(3, "C", 6, 4.0, np.array([5.0, 1.0, 1.0]), 15, 18),
    ]
    scene = build_scene(cell, atoms, periodic=(True, True, True))
    assert scene.n_home == 3
    assert [a.index for a in scene.atoms[:3]] == [1, 2, 3]
    assert [a.element for a in scene.atoms[:3]] == ["O", "Mn", "C"]


def test_build_scene_fixtures_and_bond_text_roundtrip():
    for path, periodic, expected_dmin in (
        (MNO_MOKP, (True, True, True), 2.2225),
        (GRAPHENE_MOKP, (True, True, False), 1.420282),
    ):
        mokp = read_mokp(path)
        sysm = KSystem(mokp, periodic="XYZ" if periodic[2] else "XY")
        eng = BondingEngine(sysm, BondingOptions(quantities=("coop",)))
        st = sysm.structure

        scene = build_scene(mokp.cell, mokp.atoms, periodic=periodic)
        assert scene.n_home == len(mokp.atoms)
        assert len(scene.atoms) > scene.n_home
        assert len(scene.bonds) > 0

        min_len = min(b.length for b in scene.bonds)
        assert min_len == pytest.approx(expected_dmin, abs=1e-4)

        # Core verification: every bond in the scene (and sample pairs) matches BondRequest.parse + make_bond
        for b in scene.bonds:
            aa = scene.atoms[b.a]
            bb = scene.atoms[b.b]
            geom_d = float(np.linalg.norm(bb.pos - aa.pos))
            assert geom_d == pytest.approx(b.length, abs=1e-9)
            txt = bond_text(aa.index, aa.shift, bb.index, bb.shift, structure=st)
            rq = BondRequest.parse(txt)
            made = eng.make_bond(rq.a, rq.b, rq.r, rq.mode, rq.all_images)
            assert len(made) == 1
            assert made[0].length == pytest.approx(geom_d, abs=1e-6)

        # Also check a same-atom periodic image pair (atom 1 home vs atom 1 image)
        home0 = scene.atoms[0]
        img_same = next((a for a in scene.atoms[scene.n_home:] if a.index == home0.index), None)
        if img_same is not None:
            geom_d = float(np.linalg.norm(img_same.pos - home0.pos))
            txt = bond_text(home0.index, home0.shift, img_same.index, img_same.shift, structure=st)
            rq = BondRequest.parse(txt)
            made = eng.make_bond(rq.a, rq.b, rq.r, rq.mode, rq.all_images)
            assert made[0].length == pytest.approx(geom_d, abs=1e-6)


def test_camera_project_and_pick_frontmost():
    cam = Camera()
    cam.rot = np.eye(3)  # +Z points toward viewer
    pts = np.array([
        [0.0, 0.0, -2.0],   # back atom
        [0.0, 0.0, 2.0],    # front atom directly in front of atom 0
        [4.0, 0.0, 0.0],    # separated atom
    ])
    radii = np.array([1.0, 1.0, 1.0])
    cam.fit(pts, 400, 300)
    proj = cam.project(pts, 400, 300)

    # Overlapping x, y -> must pick frontmost atom (index 1, z=2.0)
    assert cam.pick(proj[0, 0], proj[0, 1], pts, radii, 400, 300) == 1
    # Clicking separated atom hits index 2
    assert cam.pick(proj[2, 0], proj[2, 1], pts, radii, 400, 300) == 2
    # Clicking empty corner returns None
    assert cam.pick(10.0, 10.0, pts, radii, 400, 300) is None


def test_geometry_measurements():
    p1 = np.array([1.0, 0.0, 0.0])
    p2 = np.array([0.0, 0.0, 0.0])
    p3 = np.array([0.0, 1.0, 0.0])
    p4 = np.array([0.0, 1.0, 1.0])
    assert atom_distance(p1, p2) == pytest.approx(1.0)
    assert bond_angle(p1, p2, p3) == pytest.approx(90.0)
    assert abs(dihedral_angle(p1, p2, p3, p4)) == pytest.approx(90.0)


def test_metal_metal_bond_suppression():
    cell, atoms = read_mokp_structure(MNO_MOKP)
    sc_off = build_scene(cell, atoms, periodic=(True, True, True), metal_metal_bonds=False)
    # 2 home atoms (Mn1, O2): 6 Mn1-O bonds around Mn1 + 6 O2-Mn bonds around O2 = 12 Mn-O bonds; no image-image
    assert len(sc_off.bonds) == 12
    for b in sc_off.bonds:
        els = {sc_off.atoms[b.a].element, sc_off.atoms[b.b].element}
        assert els == {"Mn", "O"}
        assert b.a < sc_off.n_home or b.b < sc_off.n_home
        assert b.length == pytest.approx(2.2225, abs=1e-4)

    sc_on = build_scene(cell, atoms, periodic=(True, True, True), metal_metal_bonds=True)
    assert len(sc_on.bonds) > len(sc_off.bonds)


def test_read_xyz_molecule_and_extended(tmp_path):
    mol = tmp_path / "h2o.xyz"
    mol.write_text("3\nwater\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n", encoding="utf-8")
    cell, atoms, per = read_xyz(mol)
    assert cell is None and per == (False, False, False)
    assert [a.element for a in atoms] == ["O", "H", "H"]
    assert [a.index for a in atoms] == [1, 2, 3]
    sc = build_scene(cell, atoms, per)
    assert not sc.has_cell and len(sc.atoms) == 3 and len(sc.bonds) == 2

    ext = tmp_path / "slab.xyz"
    ext.write_text(
        '2\nLattice="2.46 0.0 0.0 -1.23 2.130422 0.0 0.0 0.0 12.0" pbc="T T F"\n'
        "C 0.0 0.0 6.0\nC 0.0 1.420282 6.0\n",
        encoding="utf-8",
    )
    cell2, atoms2, per2 = read_xyz(ext)
    assert cell2 is not None and per2 == (True, True, False)
    assert len(atoms2) == 2


def test_read_cp2k_inp_examples_and_variants(tmp_path):
    ex_dir = ROOT / "examples" / "cp2k_input"
    c_si, a_si, p_si = read_structure_file(ex_dir / "Si_rks.inp")
    assert c_si is not None and p_si == (True, True, True)
    assert len(a_si) == 2 and [a.element for a in a_si] == ["Si", "Si"]
    assert np.allclose(a_si[1].pos, [1.35775, 1.35775, 1.35775])

    c_mno, a_mno, p_mno = read_cp2k_inp(ex_dir / "MnO_uks_smear.inp")
    assert c_mno is not None and p_mno == (True, True, True)
    assert [a.element for a in a_mno] == ["Mn", "O"]

    # ABC + ALPHA_BETA_GAMMA + SCALED
    inp_scaled = tmp_path / "scaled.inp"
    inp_scaled.write_text(
        "&FORCE_EVAL\n  &SUBSYS\n    &CELL\n      ABC 4.0 4.0 10.0\n      ALPHA_BETA_GAMMA 90 90 120\n"
        "      PERIODIC XY\n    &END CELL\n    &COORD\n      SCALED\n      C 0.0 0.0 0.5\n      N 0.5 0.5 0.5\n"
        "    &END COORD\n  &END SUBSYS\n&END FORCE_EVAL\n",
        encoding="utf-8",
    )
    c_s, a_s, p_s = read_cp2k_inp(inp_scaled)
    assert p_s == (True, True, False)
    assert np.allclose(c_s[0], [4.0, 0.0, 0.0])
    assert np.allclose(c_s[1], [-2.0, 4.0 * np.sqrt(3) / 2, 0.0])
    assert np.allclose(a_s[1].pos, 0.5 * c_s[0] + 0.5 * c_s[1] + 0.5 * c_s[2])

    # &TOPOLOGY COORD_FILE_NAME -> xyz
    xyz_ref = tmp_path / "geom.xyz"
    xyz_ref.write_text("2\ngeom\nFe 0.0 0.0 0.0\nO 1.8 0.0 0.0\n", encoding="utf-8")
    inp_topo = tmp_path / "topo.inp"
    inp_topo.write_text(
        "&FORCE_EVAL\n  &SUBSYS\n    &CELL\n      ABC 10 10 10\n    &END CELL\n"
        "    &TOPOLOGY\n      COORD_FILE_NAME geom.xyz\n    &END TOPOLOGY\n  &END SUBSYS\n&END FORCE_EVAL\n",
        encoding="utf-8",
    )
    c_t, a_t, _ = read_cp2k_inp(inp_topo)
    assert c_t is not None and [a.element for a in a_t] == ["Fe", "O"]

