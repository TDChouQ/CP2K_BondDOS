"""Tests added in v1.6.1: definition used in the LOBSTER files, .mokp format versions, block-wise CSR reader."""
import csv
import json
import sys
import tracemalloc
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bonddos import demo as demo_mod, mokp as mokp_mod  # noqa: E402
from bonddos.constants import HARTREE_EV  # noqa: E402
from bonddos.demo import generate_demo, mp_mesh, write_csr, write_mokp  # noqa: E402
from bonddos.mokp import MOKPError, read_csr, read_mokp  # noqa: E402
from bonddos.session import BondRequest, BondSession  # noqa: E402


# ------------------------------------------------------------------ LOBSTER definition
def _h2(folder):
    """H2 in a large box, one s function per atom: every number can be worked out by hand."""
    folder.mkdir(parents=True, exist_ok=True)
    h, b, s = -0.5, -0.6, 0.6
    H = np.array([[h, b], [b, h]], complex)
    S = np.array([[1, s], [s, 1]], complex)
    c, d = 1 / np.sqrt(2 * (1 + s)), 1 / np.sqrt(2 * (1 - s))
    C = np.array([[c, d], [c, -d]], complex)
    e = np.array([(h + b) / (1 + s), (h - b) / (1 - s)])
    model = SimpleNamespace(uks=False, nao=2, elements=["H", "H"], cell=np.eye(3) * 12.0,
                            frac_raw=np.array([[0.1, 0.1, 0.1], [0.1, 0.1, 0.1 + 0.74 / 12]]),
                            aos=[(1, 1, 0, 0), (2, 1, 0, 0)], atom_slices=lambda: [(0, 1), (1, 2)],
                            hk=lambda k, sp: (H, S))
    kpts = mp_mesh((3, 3, 3), True)
    keys = [(k, 0) for k in range(len(kpts))]
    write_mokp(folder / "h2_mo-1_0.mokp", model, kpts, {q: e for q in keys}, {q: C for q in keys},
               {q: np.array([2.0, 0.0]) for q in keys})
    write_csr(folder, model, kpts)
    P = 2 * c * c                                        # density matrix element between the two atoms
    return P * (b - h * s) * HARTREE_EV, P * s           # one direction A->B: ICOHP (covalent gauge), ICOOP


def _icoxx(path):
    return [float(ln.split()[7]) for ln in path.read_text().split("\n") if ln.strip() and "#" not in ln]


def test_h2_lobster_files_count_one_direction(tmp_path, monkeypatch):
    monkeypatch.setitem(demo_mod.ZNUC, "H", 1)
    monkeypatch.setitem(demo_mod.ZEFF, "H", 1)
    icohp, icoop = _h2(tmp_path / "h2")
    assert icohp == pytest.approx(-0.1875 * HARTREE_EV) and icoop == pytest.approx(0.375)
    s = BondSession()
    s.load(tmp_path / "h2" / "h2_mo-1_0.mokp", tmp_path / "h2")
    s.compute([BondRequest.parse("1 2")])
    out = tmp_path / "o"
    s.export(out, "T")
    assert _icoxx(out / "ICOHPLIST.lobster") == [pytest.approx(icohp, abs=2e-5)]
    assert _icoxx(out / "ICOOPLIST.lobster") == [pytest.approx(icoop, abs=2e-5)]
    assert _icoxx(out / "ICOBILIST.lobster") == [pytest.approx(1.0, abs=2e-5)]           # single bond
    with open(out / "T_bonds.csv", encoding="utf-8-sig") as fh:
        row = next(csv.DictReader(fh))
    assert float(row["ICOHP_total"]) == pytest.approx(2 * icohp, abs=2e-5)               # both directions
    assert float(row["ICOOP_total"]) == pytest.approx(2 * icoop, abs=2e-5)
    assert float(row["ICOBI_total"]) == pytest.approx(1.0, abs=2e-5)
    assert "LOBSTER" in json.loads((out / "T_report.json").read_text(encoding="utf-8"))["conventions"]["directions"]


def test_lobster_curves_match_csv_curves(tmp_path):
    folder, *_ = generate_demo(tmp_path / "uks", uks=True)
    s = BondSession()
    s.load(folder / "cohp_mo-1_0.mokp", folder)
    s.compute([BondRequest.parse("1 2"), BondRequest.parse("2 3")])
    out = tmp_path / "o"
    s.export(out, "T", pdos=False)
    for kind, factor in (("COHP", 0.5), ("COOP", 0.5), ("COBI", 1.0)):
        lines = (out / f"{kind}CAR.lobster").read_text().split("\n")
        assert ("one direction" in lines[0]) == (factor == 0.5)
        lob = np.array([ln.split() for ln in lines[5:] if ln.strip()], float)            # E, spin 1, spin 2
        own = np.loadtxt(out / f"T_{kind}_curves.csv", delimiter=",", skiprows=1, encoding="utf-8-sig")
        n = 2                                                # bonds; CSV order: bond 1 up, down, bond 2 up, down
        for sp in range(2):
            for i in range(n):
                a = lob[:, 1 + sp * 2 * (n + 1) + 2 * (i + 1):][:, :2]
                b = own[:, 1 + 4 * i + 2 * sp:][:, :2]
                assert np.allclose(a, factor * b, atol=2e-5, rtol=1e-5) and np.abs(b).max() > 1e-3


# ------------------------------------------------------------------ .mokp versions
@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    return generate_demo(tmp_path_factory.mktemp("v161"), mesh=(2, 2, 2))[0]


SPINORS = """# BEGIN_SPINORS ikp = {k}
# NSPINORS = 4
# EIGENVALUES
 9.0 9.0 9.0 9.0
# OCCUPATIONS
 1.0 1.0 0.0 0.0
# MO_COEFF_RE (Sparse: mo_index  ao_index  value)
     1     1  5.0
# END_SPINORS ikp = {k}"""


def _with_version(demo, tmp_path, version, spinors=False):
    text = (demo / "cohp_mo-1_0.mokp").read_text().replace("Version 2.0", f"Version {version}")
    if spinors:
        out = []
        for ln in text.split("\n"):
            out.append(ln)
            if ln.startswith("# END_KPOINT_SPIN"):
                out.append(SPINORS.format(k=ln.split()[-2]))
        text = "\n".join(out)
    p = tmp_path / "v.mokp"
    p.write_text(text)
    return p


@pytest.mark.parametrize("version,spinors,expected", [
    ("2.0", False, []), ("2.1", False, []), ("2.2", False, ["格式版本是 2.2"]),
    ("2.2", True, ["格式版本是 2.2", "SOC"]), ("3.0", False, ["格式版本是 3.0"])])
def test_mokp_versions(demo, tmp_path, version, spinors, expected):
    ref = read_mokp(demo / "cohp_mo-1_0.mokp")
    d = read_mokp(_with_version(demo, tmp_path, version, spinors))
    assert len(d.warnings) == len(expected) and all(e in w for e, w in zip(expected, d.warnings))
    for key in ref.eig:                                      # the scalar data are read unchanged
        assert np.array_equal(d.eig[key], ref.eig[key]) and np.array_equal(d.occ[key], ref.occ[key])
        assert np.array_equal(d.coeff[key], ref.coeff[key])
    assert all(np.array_equal(d.overlap[k], ref.overlap[k]) for k in ref.overlap)


def test_mokp_version_warning_reaches_the_user(demo, tmp_path):
    from bonddos.kspace import load_system
    sysm = load_system(_with_version(demo, tmp_path, "2.2", True), demo)
    assert any("SOC" in w for w in sysm.warnings)


# ------------------------------------------------------------------ CSR reader
def _write_csr(path, M, imag=None):
    n = len(M)
    path.write_text("".join(f"{i + 1:8d}{j + 1:8d}{M[i, j]:23.14E}" + (f"{imag[i, j]:23.14E}" if imag is not None else "") + "\n"
                            for i in range(n) for j in range(n)))
    return path


def test_csr_blocks_do_not_change_the_matrix(tmp_path, monkeypatch):
    rng = np.random.default_rng(3)
    A, B = rng.standard_normal((2, 30, 30))
    A, B = A + A.T, B - B.T
    f = _write_csr(tmp_path / "c.csr", A, B)
    g = _write_csr(tmp_path / "r.csr", A)
    whole, real = read_csr(f, 30), read_csr(g, 30)
    assert np.allclose(whole, A + 1j * B, atol=1e-13) and np.allclose(real, A, atol=1e-13)
    assert whole.dtype == complex and real.dtype == float
    monkeypatch.setattr(mokp_mod, "_CSR_BLOCK", 100)         # one or two lines at a time
    assert np.array_equal(read_csr(f, 30), whole) and np.array_equal(read_csr(g, 30), real)
    lines = f.read_text().split("\n")
    up = tmp_path / "u.csr"
    up.write_text("# comment\n\n" + "\n".join(ln for ln in lines if ln and int(ln[:8]) <= int(ln[8:16])))
    assert np.array_equal(read_csr(up, 30), whole) and np.array_equal(read_csr(up, 30, "UPPER"), whole)


def test_csr_errors_in_a_later_block(tmp_path, monkeypatch):
    monkeypatch.setattr(mokp_mod, "_CSR_BLOCK", 40)
    f = tmp_path / "x.csr"
    f.write_text("1 1 1.0\n1 2 0.5D-01\n2 1 5.0-102\n2 2 1.0\n")
    assert read_csr(f, 2).tolist() == [[1.0, 0.05], [5.0e-102, 1.0]]
    f.write_text("1 1 1.0\n" * 10 + "2 2\n")
    with pytest.raises(MOKPError, match="截断"):
        read_csr(f, 2)
    f.write_text("1 1 1.0\n" * 10 + "3 2 1.0\n")
    with pytest.raises(MOKPError, match="索引"):
        read_csr(f, 2)
    f.write_text("# only a comment\n\n")
    with pytest.raises(MOKPError, match="空文件"):
        read_csr(f, 2)


def test_csr_peak_memory(tmp_path):
    n = 400
    f = _write_csr(tmp_path / "m.csr", np.ones((n, n)))
    read_csr(f, n)
    tracemalloc.start()
    try:
        read_csr(f, n)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 80e6                                       # one block of text plus the matrix
