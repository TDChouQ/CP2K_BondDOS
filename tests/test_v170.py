"""Tests added in v1.7.0: projection onto the minimal basis (bonddos/minimal.py)."""
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from supercell_ref import supercell_matrices  # noqa: E402
from bonddos import cli, minimal  # noqa: E402
from bonddos.bonding import BondingEngine, BondingOptions  # noqa: E402
from bonddos.constants import HARTREE_EV  # noqa: E402
from bonddos.demo import generate_demo  # noqa: E402
from bonddos.kspace import load_system  # noqa: E402
from bonddos.minimal import MinimalBasisError, iao, match_basis, minimal_system, supported  # noqa: E402
from bonddos.population import populations  # noqa: E402
from bonddos.session import BondRequest, BondSession  # noqa: E402

REAL = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2"


def _first_shells(system):
    """Reference orbitals for the synthetic model: the first shell of each l of every atom."""
    d = system.d
    cols, seen = [], {}
    for mu in range(d.nao):
        key = (int(d.ao_atom[mu]), int(d.ao_l[mu]))
        if seen.setdefault(key, int(d.ao_shell[mu])) == int(d.ao_shell[mu]):
            cols.append(mu)
    B = np.eye(d.nao)[:, cols]
    return B, d.ao_atom[cols], d.ao_shell[cols], d.ao_l[cols], d.ao_m[cols]


def test_iao_against_gamma_supercell(tmp_path):
    """k points of the primitive cell and a 3x3x3 Gamma supercell, coded separately, give the same bonds."""
    from scipy.linalg import eigh, sqrtm
    folder, model, *_ = generate_demo(tmp_path / "d", mesh=(3, 3, 3))
    sysm = load_system(folder / "cohp_mo-1_0.mokp", folder)
    ref = _first_shells(sysm)
    m = minimal_system(sysm, reference=ref)
    eng = BondingEngine(m, BondingOptions("ao", ("cohp", "cobi"), cohp_gauge="raw"))
    bonds = eng.make_bond(1, 2, all_images=True) + eng.make_bond(2, 3)
    res = eng.run(bonds)
    H, S, cells, idx = supercell_matrices(model, (3, 3, 3))
    e, C = eigh(H, S)
    n = int(round(model.nelectrons() * 27 / 2))
    Co = C[:, :n]
    cols = [int(np.argmax(ref[0][:, j])) for j in range(ref[0].shape[1])]
    B = np.eye(len(S))[:, [i * model.nao + c for i in range(27) for c in cols]]
    orth = lambda X: X @ np.linalg.inv(np.real(sqrtm(X.T @ S @ X)))                       # noqa: E731
    P2 = B @ np.linalg.inv(B.T @ S @ B) @ B.T @ S
    Ct = orth(P2 @ Co)
    O, Ot, one = Co @ Co.T @ S, Ct @ Ct.T @ S, np.eye(len(S))
    A = orth((one + O - Ot) @ B)
    D, h = 2 * (A.T @ S @ Co) @ (A.T @ S @ Co).T, A.T @ H @ A
    assert np.trace(D) == pytest.approx(2 * n, abs=1e-8)                                  # no electron is lost
    atom = np.array([(i, int(ref[1][j])) for i in range(27) for j in range(len(cols))])
    for r in res:
        b = r.bond
        ia = np.where((atom[:, 0] == idx[(0, 0, 0)]) & (atom[:, 1] == b.a))[0]
        ib = np.where((atom[:, 0] == idx[tuple(x % 3 for x in b.r_wrap)]) & (atom[:, 1] == b.b))[0]
        assert r.integrals["cohp"]["total"] == pytest.approx(
            2 * HARTREE_EV * np.sum(D[np.ix_(ia, ib)] * h[np.ix_(ia, ib)]), abs=1e-6)
        assert r.integrals["cobi"]["total"] == pytest.approx(np.sum(D[np.ix_(ia, ib)] ** 2), abs=1e-8)
    assert m.minimal["electrons_lost"] == pytest.approx(0, abs=1e-8)
    assert populations(m, "mulliken").atom_pop.sum() == pytest.approx(model.nelectrons(), abs=1e-8)


@pytest.mark.parametrize("name,d", [("MnO_fm_uks_3x3x3_smear", 2.4), ("graphene_3x3x1_smear", 1.6)])
def test_szv_basis_equals_loewdin(name, d):
    """With a single-zeta basis the minimal basis is the whole space: same numbers as the Löwdin representation."""
    f = REAL / name
    s = BondSession()
    s.load(next(f.glob("*.mokp")), f)
    out = {}
    for basis in ("lowdin", "minimal"):
        s.settings.basis = basis
        out[basis] = [(r.integrals["cohp"]["total"], r.integrals["cobi"]["total"]) for r in s.compute([], {"dmax": d})]
    assert np.allclose(out["lowdin"], out["minimal"], atol=1e-6)
    assert s.minimal_info["spilling"] == pytest.approx(0, abs=1e-10)


def test_real_dzvp_calculation_and_report(tmp_path):
    s = BondSession()
    s.load_gamma(REAL / "gamma_ot2")
    s.settings.basis = "minimal"
    s.compute([BondRequest.parse("1 2 ORB", "PAIR")])
    i = s.minimal_info
    assert i["n_orbitals"] == s.engine.sys.nao < s.system.nao and i["electrons_lost"] == pytest.approx(0, abs=1e-8)
    assert 0 < i["spilling"] < 0.02 and i["basis"]["O"].startswith("DZVP-MOLOPT-SR")
    assert s.engine.quantities == ["cohp", "cobi"] and any("没有 COOP" in n for n in s.notes)
    names = [n for n, _ in s.results[0].channels_a]
    assert names == (["s", "p"] if s.system.d.atoms[0].element == "O" else ["s"])
    files = s.export(tmp_path, "T")
    assert not any("COOP" in f.name for f in files)
    rep = json.loads((tmp_path / "T_report.json").read_text(encoding="utf-8"))
    assert rep["minimal_basis"]["spilling"] == pytest.approx(i["spilling"])
    s.settings.basis = "ao"                                    # and back: the full basis is untouched
    s.compute([BondRequest.parse("1 2", "PAIR")])
    assert s.minimal_info is None and "coop" in s.engine.quantities and not any("没有 COOP" in n for n in s.notes)


def test_fractional_occupations_reduce_to_the_integer_formula_and_are_smooth():
    rng = np.random.default_rng(5)
    n, nmin = 12, 5
    M = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    S = np.eye(n) + 0.02 * (M @ M.conj().T)
    w, V = np.linalg.eigh(S)
    B = np.eye(n)[:, :nmin].astype(complex)
    C = ((V / np.sqrt(w)) @ V.conj().T) @ np.linalg.qr(np.eye(n) + 0.05 * M)[0]
    f = np.array([1.0] * 3 + [0.0] * (n - 3))
    A = iao(S, C, f, B)
    assert np.allclose(iao(S, C, f, B, "product"), iao(S, C, f, B, "half"), atol=1e-10)
    assert np.abs(A - iao(S, C, f, B, "product")).max() < 0.02                             # two formulas, nearly equal
    assert np.allclose(A.conj().T @ S @ A, np.eye(nmin), atol=1e-10)
    P = lambda A: A @ A.conj().T                               # noqa: E731
    assert np.allclose(np.diag(C.conj().T @ S @ P(A) @ S @ C)[:3], 1.0, atol=1e-10)
    f2 = f.copy()
    steps = []
    for x in (0.0, 1e-6, 1e-3, 0.1, 0.4999, 0.5001, 0.9, 1.0):
        f2[3] = x
        steps.append(iao(S, C, f2, B))
    assert np.abs(steps[1] - steps[0]).max() < 1e-4 and np.abs(steps[5] - steps[4]).max() < 1e-2


def test_table_and_unknown_basis(tmp_path):
    t = supported()
    assert ("Si", 4) in t and "DZVP-MOLOPT-SR-GTH-q4" in t[("Si", 4)] and len(t) >= 70
    for v in minimal._table().values():
        for e in v:
            for x in e["l"].values():
                S = np.array(x["S"])
                assert np.allclose(np.diag(S), 1, atol=1e-5) and np.allclose(S, S.T)
                if "X" in x:
                    X = np.array(x["X"])
                    assert np.allclose(np.diag(X.T @ S @ X), 1, atol=1e-3)   # S has 6 digits
    folder, *_ = generate_demo(tmp_path / "d")                 # synthetic basis: not a CP2K basis set
    sysm = load_system(folder / "cohp_mo-1_0.mokp", folder)
    with pytest.raises(MinimalBasisError):
        match_basis(sysm)
    sysm.d.atoms[0] = dataclasses.replace(sysm.d.atoms[0], z_eff=99.0)
    with pytest.raises(MinimalBasisError, match="不支持"):
        match_basis(sysm)


def test_cli_and_config(tmp_path, capsys):
    f = REAL / "gamma_ot2"
    assert cli.main(["cohp", str(f), "--auto", "0.8", "1.3", "--basis", "minimal", "--no-files", "--json"]) == 0
    d = json.loads(capsys.readouterr().out)["data"]
    assert d["settings"]["minimal_basis"]["n_orbitals"] == 14 and d["settings"]["quantities_computed"] == ["cohp", "cobi"]
    folder, *_ = generate_demo(tmp_path / "d")
    assert cli.main(["cohp", str(folder), "--auto", "1", "2.2", "--basis", "minimal", "--no-files", "--json"]) != 0
    assert "基组" in json.loads(capsys.readouterr().out)["error"]["message"]
