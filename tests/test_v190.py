"""Tests added in v1.9.0: band structure interpolated from the k mesh (bonddos/bands.py)."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bonddos import bands as bs  # noqa: E402
from bonddos import cli  # noqa: E402
from bonddos.constants import HARTREE_EV  # noqa: E402
from bonddos.demo import generate_demo  # noqa: E402
from bonddos.session import BondRequest, BondSession, SessionSettings  # noqa: E402

REAL = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2"


def _load(folder):
    s = BondSession()
    s.load(next(folder.glob("*.mokp")), folder)
    return s


@pytest.fixture(scope="module")
def mno():
    return _load(REAL / "MnO_fm_uks_3x3x3_smear")


@pytest.fixture(scope="module")
def graphene():
    return _load(REAL / "graphene_3x3x1_smear")


def _mesh_path(system):
    return bs.KPath(np.array(system.kpts), np.arange(system.nk, dtype=float), [])


@pytest.mark.parametrize("method", ["full", "minimal"])
def test_mesh_points_are_reproduced(mno, method):
    """At the k points of the calculation the interpolated bands are the eigenvalues of CP2K."""
    sysm = mno.system
    if method == "full":
        ip = bs.Interpolator.full(sysm)
    else:
        ip = bs.Interpolator.minimal(mno.minimal_system())
    for k in range(sysm.nk):
        for s in range(sysm.ns):
            e, _, _ = ip.solve(sysm.kpts[k], s)
            f = sysm.occ(k, s)
            filled = np.where(f > 1 - 1e-6)[0]                       # partly filled bands lose a little in the projection
            assert np.max(np.abs(e[filled] - sysm.eps_ev(k, s)[filled])) < 1e-4


def test_exact_for_a_short_ranged_model(tmp_path):
    """The model has matrices that reach one cell: a 5x5x5 mesh gives H(q) and S(q) of any point exactly."""
    folder, model, *_ = generate_demo(tmp_path / "d", mesh=(5, 5, 5))
    s = _load(folder)
    ip = bs.Interpolator.full(s.system)
    rng = np.random.default_rng(3)
    from scipy.linalg import eigh
    for q in rng.uniform(-0.5, 0.5, (4, 3)):
        H, S = model.hk(q, 0)
        ref = eigh(H, S, eigvals_only=True) * HARTREE_EV
        assert np.allclose(ip.solve(q, 0)[0], ref, atol=1e-6)


@pytest.mark.parametrize("basis", ["ao", "lowdin", "minimal"])
def test_cohp_per_band_sums_to_icohp(mno, basis):
    """Σ over the mesh and the occupied bands = ICOHP of the bonding analysis, in every representation."""
    sess = BondSession()
    sess.system, sess.inputs = mno.system, mno.inputs
    sess.settings = SessionSettings(basis=basis, quantities=("cohp",))
    sess.compute([BondRequest(1, 2, all_images=True)])
    bonds = [r.bond for r in sess.results]
    total = sum(r.integrals["cohp"]["total"] for r in sess.results)
    res = bs.compute_bands(sess, _mesh_path(mno.system), basis, [], {"b": bonds}, method="full")
    sysm = mno.system
    got = sum(sysm.wts[k] * float(res.cohp["b"][s, k] @ np.pad(sysm.occ(k, s), (0, res.energies.shape[2] - sysm.nmo)))
              for k in range(sysm.nk) for s in range(sysm.ns))
    assert len(bonds) == 6
    assert got == pytest.approx(total, abs=2e-4)


def test_weights_add_up(graphene):
    """Weights of all orbitals of a filled band are 1 in the minimal basis."""
    kp = bs.make_path(graphene.system.structure.cell, bs.parse_path("G 0 0 0; M 1/2 0 0"), 0.2)
    res = bs.compute_bands(graphene, kp, "minimal", ["C"])
    assert np.allclose(res.weights["C"][0, :, :3], 1.0, atol=1e-6)
    res = bs.compute_bands(graphene, kp, "minimal", ["C:pz", "C:s+px+py"])
    pz = res.weights["C:pz"][0, 0, :4]
    assert sorted(np.round(pz, 6)) == pytest.approx([0, 0, 0, 1], abs=1e-5)          # one π band at Γ


def test_path():
    segs = bs.parse_path("G 0 0 0; X 0.5 0 1/2 | L 0.5,0.5,0.5; GAMMA 0 0 0")
    assert [len(s) for s in segs] == [2, 2] and segs[0][1] == ("X", (0.5, 0.0, 0.5))
    cell = 4.0 * np.eye(3)
    kp = bs.make_path(cell, segs, 0.05)
    assert [t for _, t in kp.ticks] == ["Γ", "X|L", "Γ"]
    L = 2 * np.pi / 4 * np.array([np.sqrt(0.5), np.sqrt(0.75)])
    assert [x for x, _ in kp.ticks] == pytest.approx([0, L[0], L.sum()])
    assert len(kp.breaks) == 1 and np.all(np.diff(kp.x) >= 0)
    for bad in ("", "G 0 0", "G 0 0 x; X 0 0 1", "G 0 0 0", "G 0 0 0; G 0 0 0"):
        with pytest.raises(ValueError):
            bs.make_path(cell, bs.parse_path(bad))


def test_standard_path(mno, graphene):
    pytest.importorskip("seekpath")
    segs, note = bs.auto_segments(mno.system.structure)
    assert "Fm-3m" in note and segs[0][0][0] == "GAMMA"
    segs, note = bs.auto_segments(graphene.system.structure)
    assert {p for s in segs for p, _ in s} >= {"GAMMA", "M", "K"}


def test_coarse_mesh_is_reported(mno):
    """3x3x3 is too coarse for MnO: the program must say so, not draw wrong bands silently."""
    kp = bs.make_path(mno.system.structure.cell, bs.parse_path("G 0 0 0; X 0.5 0 0.5"), 0.1)
    res = bs.compute_bands(mno, kp, "ao")
    print(res.method, res.basis, res.error, res.notes)
    assert res.error is None or res.error > bs.ERROR_WARN
    assert any("偏疏" in n for n in res.notes)


def test_bonds_and_groups(mno):
    b = bs.select_bonds(mno, "Mn-O 1.8 2.5")
    assert len(b) == 6
    for bad in ("Mn-O", "Mn-O 5 1", "Mn O 1 2", "Fe-O 1 3"):
        with pytest.raises(ValueError):
            bs.select_bonds(mno, bad)
    with pytest.raises(ValueError):
        bs.parse_groups(["O:q"], mno.system)
    names = [g.name for g in bs.default_groups(mno.system, mno.eref)]
    assert {"Mn:d", "O:p"} <= set(names) and "Mn:f" not in names


BS = """# Set 1: 2 special points, 2 k-points, 3 bands
#  Special point 1          0.00000000     0.00000000     0.00000000  GAMMA
#  Point 1      Spin 1:     0.00000000     0.00000000     0.00000000       0.5
#   Band    Energy [eV]     Occupation
       1    -6.5     2.0
       2     5.25    2.0
#  Point 2      Spin 1:     0.50000000     0.00000000     0.50000000       0.5
#   Band    Energy [eV]     Occupation
       1    -3.0     2.0
       2     4.0     0.0
"""


def test_read_cp2k_band_file(tmp_path):
    f = tmp_path / "x.bs"
    f.write_text(BS, encoding="utf-8")
    (pts, e), = bs.read_bs(f)
    assert pts.tolist() == [[0, 0, 0], [0.5, 0, 0.5]] and e.tolist() == [[[-6.5, 5.25], [-3.0, 4.0]]]
    f.write_text("nothing", encoding="utf-8")
    with pytest.raises(ValueError):
        bs.read_bs(f)


def test_cli(tmp_path, capsys):
    folder = REAL / "graphene_3x3x1_smear"
    argv = ["bands", str(folder), "--kpath", "G 0 0 0; M 0.5 0 0; K 1/3 1/3 0; G 0 0 0", "--group", "C:pz", "--bond", "C-C 1.2 1.6",
            "--spacing", "0.2", "--plot", "--out", str(tmp_path), "--emin", "-22", "--json"]
    assert cli.main(argv) == 0
    d = json.loads(capsys.readouterr().out)
    assert [t["label"] for t in d["data"]["path"]] == ["Γ", "M", "K", "Γ"]
    assert d["data"]["bonds"] == [{"spec": "C-C 1.2 1.6", "n_bonds": 3}]
    assert all(Path(f["path"]).stat().st_size > 0 for f in d["files"]) and len(d["files"]) == 5
    with open(tmp_path / "CP2K_bands_projected.csv", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert {"weight[C:pz]", "-COHP[C-C 1.2 1.6]_eV"} <= set(rows[0])
    assert cli.main(["bands", str(folder), "--kpath", "G 0 0", "--json"]) == 1
    capsys.readouterr()
