"""Tests for CP2K BondDOS v1.8 analysis modules."""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bonddos.compare import compare_cases, compare_paths, load_case  # noqa: E402
from bonddos.demo import generate_demo  # noqa: E402
from bonddos.descriptors import (  # noqa: E402
    antibonding_fraction,
    asymmetry_index,
    band_center,
    effective_coordination,
    pd_centers,
)
from bonddos.environment import environments, find_coordination, polyhedron_name  # noqa: E402
from bonddos.kspace import Structure  # noqa: E402
from bonddos.mokp import Atom  # noqa: E402
from bonddos.origin_text import curves_for_origin, pdos_for_origin, write_origin  # noqa: E402
from bonddos.session import BondSession, SessionSettings  # noqa: E402
from bonddos.cp2k_input import read_calculation  # noqa: E402
from bonddos.summary_text import bond_groups, method_text, summary_text  # noqa: E402

FX_MNO = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2" / "MnO_fm_uks_3x3x3_smear"
FX_GRAPHENE = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2" / "graphene_3x3x1_smear"


def _make_structure(cell, specs, periodic=(True, True, True)) -> Structure:
    atoms = [
        Atom(index=i, element=el, z_nuc=0, z_eff=0.0, pos=np.asarray(pos, dtype=float), first_ao=1, last_ao=1)
        for i, (el, pos) in enumerate(specs, 1)
    ]
    return Structure(np.asarray(cell, dtype=float), atoms, periodic=periodic)


def _load_fixture(folder: Path, periodic: str = "XYZ", auto: dict | None = None, basis: str = "ao"):
    sess = BondSession()
    sess.settings.basis = basis
    sess.load(folder / "cohp_mo-1_0.mokp", folder, periodic=periodic)
    if auto is not None:
        sess.compute([], auto=auto)
    return sess


@pytest.fixture(scope="module")
def mno_session():
    return _load_fixture(FX_MNO, periodic="XYZ", auto={"dmin": 1.5, "dmax": 3.5})


@pytest.fixture(scope="module")
def graphene_session():
    return _load_fixture(FX_GRAPHENE, periodic="XY", auto={"dmin": 1.0, "dmax": 2.6})


# ------------------------------------------------------------------ environment.py

def test_polyhedron_names_all_shapes():
    assert polyhedron_name(2, [[1, 0, 0], [-1, 0, 0]]) == "直线 (2)"
    assert polyhedron_name(2, [[1, 0, 0], [0, 1, 0]]) == "其他 (2)"

    tri = [[1, 0, 0], [-0.5, math.sqrt(3) / 2, 0], [-0.5, -math.sqrt(3) / 2, 0]]
    assert polyhedron_name(3, tri) == "三角形 (3)"

    tet = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    assert polyhedron_name(4, tet) == "四面体 (4)"

    sqp = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]]
    assert polyhedron_name(4, sqp) == "平面四边形 (4)"

    spy = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1]]
    assert polyhedron_name(5, spy) == "四方锥 (5)"

    tbp = [[1, 0, 0], [-0.5, math.sqrt(3) / 2, 0], [-0.5, -math.sqrt(3) / 2, 0], [0, 0, 1], [0, 0, -1]]
    assert polyhedron_name(5, tbp) == "三角双锥 (5)"

    octa = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]
    assert polyhedron_name(6, octa) == "八面体 (6)"

    h = math.sqrt(3) / 2
    tp = [
        [math.cos(t), math.sin(t), s]
        for s in (-h, h)
        for t in (0.0, 2 * math.pi / 3, 4 * math.pi / 3)
    ]
    assert polyhedron_name(6, tp) == "三棱柱 (6)"

    cube = [[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
    assert polyhedron_name(8, cube) == "立方体 (8)"

    assert polyhedron_name(7, octa + [[1, 1, 1]]) == "其他 (7)"


def test_find_coordination_cation_anion_and_ambiguous():
    # Rocksalt MnO conventional-like cell around Mn at origin with O at ±2.2 Å along axes.
    cell = np.eye(3) * 8.0
    specs = [
        ("Mn", [4.0, 4.0, 4.0]),
        ("O", [6.2, 4.0, 4.0]), ("O", [1.8, 4.0, 4.0]),
        ("O", [4.0, 6.2, 4.0]), ("O", [4.0, 1.8, 4.0]),
        ("O", [4.0, 4.0, 6.2]), ("O", [4.0, 4.0, 1.8]),
        # Closer Mn atom would appear if cation-anion rule did not filter it out.
        ("Mn", [6.0, 4.0, 4.0]),
    ]
    st = _make_structure(cell, specs, periodic=(False, False, False))
    nbs = find_coordination(st, 1)
    assert len(nbs) == 6
    assert all(st.symbol(nb.atom) == "O" for nb in nbs)
    assert all(nb.distance == pytest.approx(2.2) for nb in nbs)

    # Explicit neighbours override includes Mn.
    nbs_all = find_coordination(st, 1, neighbours=["Mn", "O"])
    assert any(st.symbol(nb.atom) == "Mn" for nb in nbs_all)

    # Ambiguous electronegativity pair (Fe=1.83, Co=1.88): falls back to all elements.
    alloy = _make_structure(cell, [("Fe", [4.0, 4.0, 4.0]), ("Fe", [6.0, 4.0, 4.0]), ("Co", [2.0, 4.0, 4.0])],
                            periodic=(False, False, False))
    nbs_alloy = find_coordination(alloy, 1)
    assert len(nbs_alloy) == 2


def test_environments_distorted_octahedron_and_tetrahedron_hand_worked():
    # Regular tetrahedron inside a fake session (no electronic matrices).
    tet_cell = np.eye(3) * 10.0
    tet_specs = [
        ("Si", [5.0, 5.0, 5.0]),
        ("O", [6.0, 6.0, 6.0]), ("O", [6.0, 4.0, 4.0]),
        ("O", [4.0, 6.0, 4.0]), ("O", [4.0, 4.0, 6.0]),
    ]
    st_tet = _make_structure(tet_cell, tet_specs, periodic=(False, False, False))
    dummy_tet = SimpleNamespace(
        system=SimpleNamespace(structure=st_tet),
        results=[], engine=None, notes=[], eref=0.0, eref_note="",
    )
    calls = {"n": 0}

    def fake_compute(reqs):
        calls["n"] += 1
        out = []
        for rq in reqs:
            bond = SimpleNamespace(a=rq.a, b=rq.b, r_raw=rq.r, mode="IMAGE", length=math.sqrt(3))
            out.append(SimpleNamespace(
                bond=bond, status="ok",
                integrals={"cohp": {"total": -2.0}, "cobi": {"total": 0.5}}, values={},
            ))
        dummy_tet.results = out
        return out

    dummy_tet.compute = fake_compute
    sentinel = []
    dummy_tet.results = sentinel
    envs_tet = environments(dummy_tet, elements=["Si"])
    assert calls["n"] == 1
    assert dummy_tet.results is sentinel  # session.results restored unchanged
    e_tet = envs_tet[0]
    assert e_tet.name == "四面体 (4)"
    assert e_tet.cn == 4
    assert e_tet.angle_variance == pytest.approx(0.0, abs=1e-10)
    assert e_tet.distortion_index == pytest.approx(0.0, abs=1e-10)
    assert e_tet.minus_icohp_mean == pytest.approx(2.0)
    assert e_tet.minus_icohp_sum == pytest.approx(8.0)
    assert e_tet.icobi_mean == pytest.approx(0.5)
    assert e_tet.icobi_sum == pytest.approx(2.0)

    # Distorted octahedron: 4 equatorial at 2.0 Å, 2 axial tilted by 0.2 Å along x at 2.2 Å.
    d_eq, d_ax = 2.0, 2.2
    dx = 0.2
    dz = math.sqrt(d_ax * d_ax - dx * dx)
    oct_specs = [
        ("Ti", [5.0, 5.0, 5.0]),
        ("O", [5.0 + d_eq, 5.0, 5.0]), ("O", [5.0 - d_eq, 5.0, 5.0]),
        ("O", [5.0, 5.0 + d_eq, 5.0]), ("O", [5.0, 5.0 - d_eq, 5.0]),
        ("O", [5.0 + dx, 5.0, 5.0 + dz]), ("O", [5.0 - dx, 5.0, 5.0 - dz]),
    ]
    st_oct = _make_structure(np.eye(3) * 12.0, oct_specs, periodic=(False, False, False))
    dummy_oct = SimpleNamespace(
        system=SimpleNamespace(structure=st_oct),
        results=[], engine=None, notes=[], eref=0.0, eref_note="",
        compute=lambda reqs: [
            SimpleNamespace(bond=SimpleNamespace(a=rq.a, b=rq.b, r_raw=rq.r, mode="IMAGE", length=2.0),
                            status="ok", integrals={})
            for rq in reqs
        ],
    )
    e_oct = environments(dummy_oct, elements=["Ti"])[0]
    assert e_oct.name == "八面体 (6)"
    l_av = (4 * d_eq + 2 * d_ax) / 6.0
    expected_d = (4 * abs(d_eq - l_av) + 2 * abs(d_ax - l_av)) / (6.0 * l_av)
    assert e_oct.distortion_index == pytest.approx(expected_d, rel=1e-10)
    # 4 pairs tilted from 90° by arcsin(dx/d_ax): 2 smaller (90 - delta), 2 larger (90 + delta); 8 pairs at 90°.
    delta = math.degrees(math.asin(dx / d_ax))
    expected_var = 4.0 * delta * delta / 11.0
    assert e_oct.angle_variance == pytest.approx(expected_var, rel=1e-9)
    # Missing COHP/COBI reported as None with Chinese notes.
    assert e_oct.minus_icohp_mean is None and e_oct.icobi_mean is None
    assert any("ICOHP" in n for n in e_oct.notes)


def test_environments_real_fixtures_and_compute_once(mno_session, graphene_session, monkeypatch):
    old_mno = list(mno_session.results)
    calls = {"n": 0}
    orig_compute = mno_session.compute

    def counting_compute(*args, **kwargs):
        calls["n"] += 1
        return orig_compute(*args, **kwargs)

    monkeypatch.setattr(mno_session, "compute", counting_compute)
    envs_mno = environments(mno_session, elements=["Mn"])
    assert len(envs_mno) == 1
    assert envs_mno[0].name == "八面体 (6)"
    assert envs_mno[0].cn == 6
    assert envs_mno[0].dist_mean == pytest.approx(2.2225, abs=1e-4)
    assert envs_mno[0].angle_variance == pytest.approx(0.0, abs=1e-6)
    assert envs_mno[0].distortion_index == pytest.approx(0.0, abs=1e-6)
    assert envs_mno[0].minus_icohp_per_spin is not None
    assert set(envs_mno[0].minus_icohp_per_spin) == {"up", "down", "total"}
    assert calls["n"] <= 1
    assert mno_session.results == old_mno

    # Fresh empty results across all atoms must call compute exactly once and restore [].
    fresh = _load_fixture(FX_MNO, periodic="XYZ")
    fresh_calls = {"n": 0}
    orig_fresh = fresh.compute

    def count_fresh(*args, **kwargs):
        fresh_calls["n"] += 1
        return orig_fresh(*args, **kwargs)

    monkeypatch.setattr(fresh, "compute", count_fresh)
    envs_all = environments(fresh)
    assert len(envs_all) == 2
    assert fresh_calls["n"] == 1
    assert fresh.results == []

    old_gr = list(graphene_session.results)
    cc_expected = [-r.integrals["cohp"]["total"] for r in graphene_session.results if r.bond.length < 1.6]
    envs_gr = environments(graphene_session, elements=["C"])
    assert len(envs_gr) == 2
    for env in envs_gr:
        assert env.name == "三角形 (3)"
        assert env.cn == 3
        assert env.angle_variance is None
        assert env.distortion_index == pytest.approx(0.0, abs=1e-6)
        assert env.minus_icohp_mean == pytest.approx(float(np.mean(cc_expected)), abs=1e-6)
        assert env.icobi_mean == pytest.approx(1.230880, abs=1e-3)
    assert graphene_session.results == old_gr


# ------------------------------------------------------------------ descriptors.py

def test_band_center_hand_worked():
    e = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    # Flat DOS=1 on [0, 4] -> center = 2.0; on [1, 3] -> center = 2.0; on [0, 2] -> center = 1.0
    dos = np.ones_like(e)
    assert band_center(e, dos) == pytest.approx(2.0)
    assert band_center(e, dos, emin=0.0, emax=2.0) == pytest.approx(1.0)
    assert band_center(e, np.zeros_like(e)) is None


def test_effective_coordination_and_asymmetry_index():
    econ_eq = effective_coordination([2.5, 2.5, 2.5, 2.5])
    assert econ_eq.value == pytest.approx(4.0)
    assert "sum" in econ_eq.formula

    econ_uneq = effective_coordination([2.0, 1.0, 1.0], distances=[1.9, 2.1, 2.1])
    assert econ_uneq.value == pytest.approx(16.0 / 6.0)
    assert effective_coordination([]).value is None
    assert effective_coordination([0.0, 0.0]).value is None

    octa = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]
    assert asymmetry_index(octa, [1.5] * 6) == pytest.approx(0.0, abs=1e-12)
    assert asymmetry_index([[0, 0, 2.0]], [3.0]) == pytest.approx(1.0, abs=1e-12)
    assert asymmetry_index([[1, 0, 0], [-1, 0, 0]], [3.0, 1.0]) == pytest.approx(0.5, abs=1e-12)
    assert asymmetry_index([], []) is None


def test_antibonding_fraction_h2_like():
    # Synthetic session with 1 k-point, 1 spin, 2 states.
    def make_sess(occ, v):
        sysm = SimpleNamespace(nk=1, ns=1, wts=np.array([1.0]), occ=lambda k, s: np.asarray(occ, float))
        sess = SimpleNamespace(system=sysm)
        res = SimpleNamespace(status="ok", values={"cohp": {0: np.asarray([v], float)}})
        return sess, res

    s1, r1 = make_sess([2.0, 0.0], [-1.5, 2.0])
    assert antibonding_fraction(s1, r1).total == pytest.approx(0.0)

    s2, r2 = make_sess([0.0, 2.0], [-1.5, 2.0])
    assert antibonding_fraction(s2, r2).total == pytest.approx(1.0)

    # Occupied weights: state 0 contributes -3.0, state 1 contributes +1.0 -> 1 / (3 + 1) = 0.25
    s3, r3 = make_sess([2.0, 2.0], [-1.5, 0.5])
    assert antibonding_fraction(s3, r3).total == pytest.approx(0.25)

    s4, r4 = make_sess([0.0, 0.0], [-1.5, 0.5])
    af4 = antibonding_fraction(s4, r4)
    assert af4.total is None and af4.reason is not None


def test_pd_centers_real_mno(mno_session):
    res = pd_centers(mno_session, window=(-10.0, 0.0))
    assert res.anion == "O"
    assert "Mn" in res.metals
    assert set(res.anion_p_center) == {"up", "down", "total"}
    assert set(res.metal_d_centers["Mn"]) == {"up", "down", "total"}
    assert res.diff["Mn"]["total"] == pytest.approx(
        res.metal_d_centers["Mn"]["total"] - res.anion_p_center["total"]
    )
    # Cross-check unbroadened Mn d total center directly against stick weights.
    sysm = mno_session.system
    from bonddos.population import state_weights
    mn_d_idx = [mu for mu in sysm.atom_aos(1) if int(sysm.d.ao_l[mu]) == 2]
    es, ws = [], []
    for s in range(sysm.ns):
        for k in range(sysm.nk):
            W = state_weights(sysm, k, s, "mulliken")
            es.append(sysm.eps_ev(k, s) - mno_session.eref)
            ws.append(sysm.g * sysm.wts[k] * W[mn_d_idx].sum(axis=0))
    e = np.concatenate(es)
    w = np.concatenate(ws)
    m = (e >= -10.0) & (e <= 0.0)
    assert res.metal_d_centers["Mn"]["total"] == pytest.approx(float((e[m] * w[m]).sum() / w[m].sum()))

    # Verify antibonding_fraction on an actual Mn-O bond is in [0, 1].
    mn_o = next(r for r in mno_session.results if r.bond.a == 1 and r.bond.b == 2 and r.bond.length < 2.5)
    af = antibonding_fraction(mno_session, mn_o)
    assert af.total is not None and 0.0 <= af.total <= 1.0


def test_real_graphene_descriptors(graphene_session):
    cc = [r for r in graphene_session.results if r.bond.a == 1 and r.bond.b == 2 and r.bond.length < 1.6]
    assert len(cc) == 3
    vecs = [graphene_session.system.structure.bond_vector(r.bond.a, r.bond.b, r.bond.r_raw) for r in cc]
    strengths = [-r.integrals["cohp"]["total"] for r in cc]
    assert asymmetry_index(vecs, strengths) == pytest.approx(0.0, abs=1e-4)
    econ = effective_coordination(strengths)
    assert econ.value == pytest.approx(3.0, abs=1e-4)


# ------------------------------------------------------------------ compare.py

def test_compare_synthetic_cases_warnings_io_and_plot(tmp_path):
    f1, *_ = generate_demo(tmp_path / "case_a", uks=False, mesh=(3, 3, 3))
    f2, *_ = generate_demo(tmp_path / "case_b", uks=True, mesh=(2, 2, 2))
    (f1 / "cp2k.inp").write_text("&DFT\n&XC\n&XC_FUNCTIONAL PBE\n&END\n&END\n&END\n", encoding="utf-8")
    (f2 / "cp2k.inp").write_text("&DFT\n&XC\n&XC_FUNCTIONAL HSE06\n&END\n&END\n&END\n&SUBSYS\n&KIND Mn\n&DFT_PLUS_U\n"
                                 "U_MINUS_J [eV] 4.0\n&END\n&END\n&END\n", encoding="utf-8")

    s1 = SessionSettings(basis="ao", cohp_gauge="ecov")
    s2 = SessionSettings(basis="lowdin", cohp_gauge="raw")
    c1 = load_case(f1, label="A_RKS_AO", dmin=1.0, dmax=2.4, settings=s1)
    c2 = load_case(f2, label="B_UKS_L", dmin=1.0, dmax=2.8, settings=s2)
    cmp_res = compare_cases([c1, c2], bin_width=0.05)

    assert len(cmp_res.rows) >= 1
    first_row = cmp_res.rows[0]
    assert first_row.cases[0].diff["minus_icohp"] == pytest.approx(0.0)
    expected_diff = first_row.cases[1].minus_icohp.mean - first_row.cases[0].minus_icohp.mean
    assert first_row.cases[1].diff["minus_icohp"] == pytest.approx(expected_diff)

    w_text = "\n".join(cmp_res.warnings)
    assert "表象不同" in w_text
    assert "自旋极化" in w_text
    assert "k 网格密度差异超过 20%" in w_text
    assert "泛函不同" in w_text
    assert "DFT+U" in w_text

    csv_path = cmp_res.write_table(tmp_path / "cmp.csv")
    with open(csv_path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == sum(len(r.cases) for r in cmp_res.rows)

    as_json = json.dumps(cmp_res.to_dict(), allow_nan=False)
    assert [c["label"] for c in json.loads(as_json)["cases"]] == ["A_RKS_AO", "B_UKS_L"]

    fig = cmp_res.plot("minus_icohp")
    from matplotlib.figure import Figure
    assert isinstance(fig, Figure)
    assert fig.canvas.manager is None        # not created through pyplot


# ------------------------------------------------------------------ origin_text.py

def test_origin_text_roundtrip(tmp_path, graphene_session):
    p = tmp_path / "table.txt"
    cols = [
        ("Energy", "eV", "relative to Ef", [-1.0, 0.0, 1.23456789123]),
        ("CurveA", "eV/eV", "bond 1", [2.5, float("nan")]),
        ("CurveB", "", "short", [None]),
    ]
    write_origin(p, cols)
    raw = p.read_bytes()
    assert raw.startswith(b"\xef\xbb\xbf")  # UTF-8 BOM
    lines = p.read_text(encoding="utf-8-sig").splitlines()
    assert lines[0] == "Energy\tCurveA\tCurveB"
    assert lines[1] == "eV\teV/eV\t"
    assert lines[2] == "relative to Ef\tbond 1\tshort"
    assert lines[3] == "-1\t2.5\t"
    assert lines[4] == "0\t\t"
    assert lines[5] == "1.2345679\t\t"

    cohp_cols = curves_for_origin(graphene_session, "cohp", sign=-1)
    assert len(cohp_cols) >= 2 and cohp_cols[0][1] == "eV"
    write_origin(tmp_path / "cohp_origin.txt", cohp_cols)

    pdos_cols = pdos_for_origin(graphene_session)
    assert len(pdos_cols) >= 2 and pdos_cols[0][1] == "eV"


# ------------------------------------------------------------------ summary_text.py

def _numbers(text):
    return {float(x) for x in re.findall(r"(?<![\w.])\d+\.\d+(?![\w.])", text)}


@pytest.mark.parametrize("fixture_name", ["mno_session", "graphene_session"])
def test_summary_numbers_come_from_the_results(fixture_name, request):
    sess = request.getfixturevalue(fixture_name)
    text = summary_text(sess)
    allowed = {round(sess.minimal_info["spilling"] * 100, 1)} if sess.minimal_info else set()
    for g in bond_groups(sess):
        st = sess.system.structure
        rs = [r for r in sess.results if abs(r.bond.length - g["length"]) < 0.03 and r.status not in ("aliased", "nonperiodic")
              and "–".join(sorted((st.symbol(r.bond.a), st.symbol(r.bond.b)))) == g["pair"]]
        assert len(rs) == g["n"]
        assert g["minus_icohp"] == pytest.approx(np.mean([-r.integrals["cohp"]["total"] for r in rs]))
        allowed |= {abs(round(g[k], 2)) for k in ("length", "minus_icohp", "minus_icohp_min", "minus_icohp_max", "icobi")}
    assert _numbers(text) <= allowed and len(_numbers(text)) >= 3
    assert "LOBSTER" in text


def test_method_text_uses_the_cp2k_input(graphene_session, mno_session, tmp_path):
    text = method_text(mno_session)
    zh, en, refs = text.split("\n\n")
    s = mno_session.settings
    assert f"{s.fwhm:g} eV" in zh and f"{s.fwhm:g} eV" in en and "3×3×3" in zh and "COHP [2]" in zh and "Dronskowski" in refs
    inp = tmp_path / "a.inp"
    inp.write_text("""@SET CUT 550
&FORCE_EVAL
 &DFT
  &XC
   &XC_FUNCTIONAL
     &PBE
     &END PBE
   &END XC_FUNCTIONAL
   &VDW_POTENTIAL
     &PAIR_POTENTIAL
       TYPE DFTD3(BJ)
     &END
   &END
   &HF
     FRACTION 0.25   ! hybrid
   &END HF
  &END XC
  &MGRID
    CUTOFF ${CUT}
  &END
  &SCF
    EPS_SCF 1.0E-7
  &END
 &END DFT
 &SUBSYS
  &KIND Mn1
    ELEMENT Mn
    BASIS_SET ORB DZVP-MOLOPT-SR-GTH-q15
    BASIS_SET RI_AUX RI-X
    POTENTIAL GTH-PBE-q15
    &DFT_PLUS_U
      U_MINUS_J [eV] 3.9
    &END
  &END KIND
  &KIND O
    BASIS_SET DZVP-MOLOPT-SR-GTH-q6
    POTENTIAL GTH-PBE-q6
  &END KIND
 &END SUBSYS
&END FORCE_EVAL
""", encoding="utf-8")
    (tmp_path / "a.out").write_text(" CP2K| version string:   CP2K version 2026.2\n", encoding="utf-8")
    c = read_calculation(tmp_path)
    assert c["version"] == "2026.2" and c["functional"] == "PBE (HF 0.25)" and c["vdw"] == "DFTD3(BJ)"
    assert c["cutoff_Ry"] == 550 and c["eps_scf"] == "1.0E-7" and c["plus_u"] == {"Mn1": "3.9 eV"}
    assert c["basis"] == {"Mn": ["DZVP-MOLOPT-SR-GTH-q15"], "O": ["DZVP-MOLOPT-SR-GTH-q6"]}
    assert c["potential"]["O"] == ["GTH-PBE-q6"] and c["files"] == ["a.inp", "a.out"]


def test_molecule_keeps_bonds_between_similar_elements():
    st = _make_structure(np.eye(3) * 20, [("C", [5, 5, 5]), ("C", [6.4, 5, 5]), ("O", [4.3, 6.2, 5]), ("H", [4.4, 4.1, 5.2])],
                         periodic=(False, False, False))
    assert {st.symbol(n.atom) for n in find_coordination(st, 1, tol=0.4)} == {"C", "O", "H"}


def test_compare_uses_one_distance_range(tmp_path):
    a, *_ = generate_demo(tmp_path / "x" / "run", mesh=(3, 3, 3))
    b, *_ = generate_demo(tmp_path / "y" / "run", mesh=(3, 3, 3))
    c = compare_paths([a, b])
    assert c.case_labels == ["x/run", "y/run"] and c.cases[0].dmax == c.cases[1].dmax
    assert all(abs(r.cases[1].diff["minus_icohp"]) < 1e-12 for r in c.rows) and c.rows
    with pytest.raises(ValueError):
        compare_paths([a, b], labels=["one"])


def test_cli_env_and_compare(tmp_path, capsys):
    from bonddos import cli
    out = tmp_path / "env.csv"
    assert cli.main(["env", str(FX_MNO), "--basis", "minimal", "--out", str(out), "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    mn = d["data"]["environments"][0]
    assert mn["polyhedron"] == "八面体 (6)" and mn["effective_CN"] == pytest.approx(6, abs=1e-3)
    assert mn["asymmetry"] == pytest.approx(0, abs=1e-3) and 0 <= mn["antibonding_share"] <= 1
    assert {(c["element"], c["orbital"]) for c in d["data"]["band_centers"]} == {("O", "p"), ("Mn", "d")}
    assert len(out.read_text(encoding="utf-8-sig").splitlines()) == 3
    png = tmp_path / "c.png"
    assert cli.main(["compare", str(FX_MNO), str(FX_GRAPHENE), "--auto", "1.2", "2.5", "--plot", str(png), "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert [c["label"] for c in d["data"]["cases"]] == [FX_MNO.name, FX_GRAPHENE.name] and png.stat().st_size > 5000
    assert any("自旋" in w for w in d["warnings"])
    assert cli.main(["compare", str(FX_MNO), "--json"]) == 2
    capsys.readouterr()
    assert cli.main(["env", str(FX_MNO)]) == 0 and "八面体" in capsys.readouterr().out
    assert cli.main(["cohp", str(FX_MNO), "--auto", "1", "2.5", "--origin", "--no-lobster", "--out", str(tmp_path / "o"),
                     "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    kinds = [f["kind"] for f in d["files"]]
    assert kinds.count("origin_text") == 4 and "summary_text" in kinds and "Mn–O" in d["data"]["summary"]
