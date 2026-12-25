"""Tests for the v1.4.0 AI-callable CLI and pure-Python API."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from bonddos import api, cli  # noqa: E402
from bonddos.population import PDOSGroup, group_ao_channels, stick_weights  # noqa: E402
from bonddos.session import BondRequest, BondSession  # noqa: E402
from bonddos.spectra import stick_descriptors  # noqa: E402

REAL = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2"
MNO = REAL / "MnO_fm_uks_3x3x3_smear"
GRAPHENE = REAL / "graphene_3x3x1_smear"
GAMMA_OT1 = REAL / "gamma_ot1"
WO3_DOS = ROOT / "examples" / "WO3_gamma_pdos"


def _reject_const(token: str):
    raise ValueError(f"Non-strict JSON constant: {token}")


def _parse_strict_json(raw: str) -> dict:
    doc = json.loads(raw, parse_constant=_reject_const)
    assert isinstance(doc, dict)
    assert doc["schema"] == api.SCHEMA
    assert "ok" in doc and "version" in doc and "command" in doc and "warnings" in doc
    return doc


def _run_cli(argv: list[str], capsys) -> tuple[int, str, str]:
    rc = cli.main(argv)
    captured = capsys.readouterr()
    return rc, captured.out, captured.err


def _run_cli_json(argv: list[str], capsys) -> tuple[int, dict, str]:
    rc, out, err = _run_cli(argv, capsys)
    return rc, _parse_strict_json(out), err


@pytest.fixture(scope="module")
def mno_session():
    sess = BondSession()
    sess.load(MNO / "cohp_mo-1_0.mokp", MNO)
    sess.compute([], {"dmin": 1.8, "dmax": 2.6})
    sess.compute_populations()
    return sess


@pytest.fixture(scope="module")
def graphene_session():
    sess = BondSession()
    sess.load(GRAPHENE / "cohp_mo-1_0.mokp", GRAPHENE)
    sess.compute([], {"dmin": 1.0, "dmax": 1.8})
    sess.compute_populations()
    return sess


@pytest.fixture(scope="module")
def gamma_ot1_session():
    sess = BondSession()
    sess.settings.fwhm = 0.1
    sess.settings.emin = -15.0
    sess.settings.emax = 10.0
    sess.settings.de = 0.01
    sess.load_gamma(GAMMA_OT1)
    st = sess.system.structure
    reqs, seen = [], set()
    for a, b, _R, _d in st.neighbor_search(0.5, 3.0):
        if a != b and (a, b) not in seen and (b, a) not in seen:
            seen.add((a, b))
            reqs.append(BondRequest(a, b, mode="PAIR"))
    sess.compute(reqs)
    sess.compute_populations()
    return sess


def test_api_importable_without_pyside6():
    code = (
        "import sys; sys.modules['PySide6'] = None; "
        "import bonddos.api as a; "
        "assert 'PySide6' not in [k for k, v in sys.modules.items() if v is not None]; "
        "assert 'argparse' not in sys.modules; "
        "print(a.SCHEMA)"
    )
    proc = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, check=True)
    assert proc.stdout.strip() == api.SCHEMA


def test_describe_lists_all_subcommands_without_json_flag(capsys):
    rc, doc, _ = _run_cli_json(["describe"], capsys)
    assert rc == 0 and doc["ok"] is True and doc["command"] == "describe"
    parser = cli.build_parser()
    sub_names = set()
    for act in parser._actions:
        if hasattr(act, "choices") and isinstance(act.choices, dict):
            sub_names.update(act.choices.keys())
    desc_names = {c["name"] for c in doc["data"]["commands"]}
    assert desc_names == sub_names
    assert set(doc["data"]["error_codes"].keys()) == set(api.ERROR_CODES.keys())
    assert set(doc["data"]["bond_status"].keys()) == {"ok", "nyquist", "gamma", "aliased", "nonperiodic"}


def test_inspect_modes_and_checks(capsys, tmp_path):
    # k-point MnO
    rc, doc, _ = _run_cli_json(["inspect", str(MNO), "--json"], capsys)
    assert rc == 0 and doc["ok"] is True
    d = doc["data"]
    assert d["mode"] == "kpoint" and d["checks_passed"] is True
    assert d["system"]["formula"] == "Mn1 O1"
    assert d["system"]["elements"] == {"Mn": [1], "O": [2]}
    assert d["available"]["cohp"]["available"] is True
    assert d["available"]["dos"]["available"] is False
    assert isinstance(d["suggested_commands"], list) and all(isinstance(c, list) for c in d["suggested_commands"])

    # Gamma folder
    rc, doc_g, _ = _run_cli_json(["inspect", str(GAMMA_OT1), "--json"], capsys)
    assert rc == 0 and doc_g["ok"] is True
    assert doc_g["data"]["mode"] == "gamma" and doc_g["data"]["checks_passed"] is True

    # DOS-only folder
    rc, doc_d, _ = _run_cli_json(["inspect", str(WO3_DOS), "--json"], capsys)
    assert rc == 0 and doc_d["ok"] is True
    assert doc_d["data"]["mode"] == "dos_only"
    assert doc_d["data"]["available"]["dos"]["available"] is True
    assert doc_d["data"]["available"]["cohp"]["available"] is False

    # Empty folder
    empty = tmp_path / "empty"
    empty.mkdir()
    rc, doc_e, _ = _run_cli_json(["inspect", str(empty), "--json"], capsys)
    assert rc == 0 and doc_e["ok"] is True
    assert doc_e["data"]["mode"] == "none"
    assert all(not v["available"] for v in doc_e["data"]["available"].values())


def test_bonds_shells(capsys):
    rc, doc, _ = _run_cli_json(["bonds", str(MNO), "--dmin", "1.5", "--dmax", "2.5", "--json"], capsys)
    assert rc == 0 and doc["ok"] is True
    d = doc["data"]
    assert d["n_bonds"] == 6
    assert len(d["shells"]) == 1
    assert d["shells"][0]["pair"] == "Mn-O" and d["shells"][0]["multiplicity"] == 6

    rc, doc_f, _ = _run_cli_json(
        ["bonds", str(MNO), "--dmin", "1.5", "--dmax", "2.5", "--elements", "Mn", "O", "--atoms", "1", "--json"],
        capsys,
    )
    assert rc == 0 and doc_f["data"]["n_bonds"] == 6


def test_mno_cohp_and_charges_match_session(capsys, mno_session):
    rc, doc, _ = _run_cli_json(
        ["cohp", str(MNO), "--auto", "1.8", "2.6", "--no-files", "--json"], capsys
    )
    assert rc == 0 and doc["ok"] is True and doc["files"] == []
    assert doc["data"]["checks_passed"] is True
    assert doc["data"]["energy_zero_eV"] == pytest.approx(mno_session.eref, abs=1e-9)
    assert doc["data"]["n_bonds"] == len(mno_session.results)
    for row, ref_r in zip(doc["data"]["bonds"], mno_session.results):
        for q, qlabel in (("cohp", "COHP"), ("coop", "COOP"), ("cobi", "COBI")):
            for sp_k, val in ref_r.integrals[q].items():
                assert row["integrals"][qlabel][sp_k] == pytest.approx(val, abs=1e-9)
        assert row["minus_ICOHP_eV"] == pytest.approx(-ref_r.integrals["cohp"]["total"], abs=1e-9)

    rc, cdoc, _ = _run_cli_json(["charges", str(MNO), "--json"], capsys)
    assert rc == 0 and cdoc["ok"] is True
    for i, atom in enumerate(cdoc["data"]["atoms"]):
        assert atom["mulliken_charge"] == pytest.approx(float(mno_session.pop_m.charges[i]), abs=1e-9)
        assert atom["lowdin_charge"] == pytest.approx(float(mno_session.pop_l.charges[i]), abs=1e-9)
        assert atom["mulliken_moment"] == pytest.approx(float(mno_session.pop_m.moments[i]), abs=1e-9)
        assert atom["lowdin_moment"] == pytest.approx(float(mno_session.pop_l.moments[i]), abs=1e-9)


def test_graphene_cohp_and_charges_match_session(capsys, graphene_session):
    rc, doc, _ = _run_cli_json(
        ["cohp", str(GRAPHENE), "--auto", "1.0", "1.8", "--no-files", "--json"], capsys
    )
    assert rc == 0 and doc["ok"] is True
    assert doc["data"]["n_bonds"] == len(graphene_session.results)
    for row, ref_r in zip(doc["data"]["bonds"], graphene_session.results):
        for q, qlabel in (("cohp", "COHP"), ("coop", "COOP"), ("cobi", "COBI")):
            assert row["integrals"][qlabel]["total"] == pytest.approx(ref_r.integrals[q]["total"], abs=1e-9)

    rc, cdoc, _ = _run_cli_json(["charges", str(GRAPHENE), "--json"], capsys)
    assert rc == 0 and cdoc["ok"] is True
    for i, atom in enumerate(cdoc["data"]["atoms"]):
        assert atom["mulliken_charge"] == pytest.approx(float(graphene_session.pop_m.charges[i]), abs=1e-9)


def test_gamma_ot1_auto_pair_and_pdos_match_session(capsys, tmp_path, gamma_ot1_session):
    rc, doc, _ = _run_cli_json(
        ["cohp", str(GAMMA_OT1), "--auto", "0.5", "3.0", "--no-files", "--json"], capsys
    )
    assert rc == 0 and doc["ok"] is True
    bonds = doc["data"]["bonds"]
    assert len(bonds) == len(gamma_ot1_session.results)
    seen_pairs = set()
    for row, ref_r in zip(bonds, gamma_ot1_session.results):
        assert row["mode"] == "PAIR"
        assert row["a"] != row["b"]
        pair_key = (min(row["a"], row["b"]), max(row["a"], row["b"]))
        assert pair_key not in seen_pairs
        seen_pairs.add(pair_key)
        for q, qlabel in (("cohp", "COHP"), ("coop", "COOP"), ("cobi", "COBI")):
            assert row["integrals"][qlabel]["total"] == pytest.approx(ref_r.integrals[q]["total"], abs=1e-9)

    # pdos auto-detects Gamma folder without --gamma
    out_csv = tmp_path / "gamma_pdos.csv"
    rc, pdoc, _ = _run_cli_json(
        ["pdos", str(GAMMA_OT1), "--out", str(out_csv), "--json"], capsys
    )
    assert rc == 0 and pdoc["ok"] is True and pdoc["data"]["mode"] == "gamma"
    assert out_csv.is_file()
    assert len(pdoc["data"]["groups"]) >= 1
    assert len(pdoc["data"]["series"]) >= 1
    # Verify descriptor math matches direct BondSession call
    first_g = pdoc["data"]["groups"][0]
    g = PDOSGroup(first_g["name"], first_g["atoms"], first_g["resolution"])
    ch, _ = group_ao_channels(gamma_ot1_session.system, g)[0]
    e, w = stick_weights(gamma_ot1_session.system, g, "mulliken", ch)
    desc = stick_descriptors(e, w, -15.0, 10.0, zero=gamma_ot1_session.eref)
    s0 = pdoc["data"]["series"][0]
    assert s0["integral"] == pytest.approx(desc.integral, abs=1e-9)
    assert s0["center"] == pytest.approx(desc.center, abs=1e-9)


def test_config_and_flag_routes_agree_and_guard(capsys, tmp_path):
    cfg = tmp_path / "cohp.in"
    out_dir = tmp_path / "cfg_out"
    cfg.write_text(
        f"MOKP = {MNO / 'cohp_mo-1_0.mokp'}\n"
        f"KS_DIR = {MNO}\n"
        "COHP_BASIS = AO\n"
        "COHP_GAUGE = ECOV\n"
        "BOND = 1 2\n"
        "AUTO_BONDS = 1.8 2.6\n"
        f"OUTPUT_PREFIX = {out_dir / 'T'}\n",
        encoding="utf-8",
    )
    rc1, d_cfg, _ = _run_cli_json(["cohp", str(cfg), "--no-files", "--json"], capsys)
    rc2, d_flg, _ = _run_cli_json(
        ["cohp", str(MNO), "--bond", "1 2", "--auto", "1.8", "2.6", "--no-files", "--json"], capsys
    )
    assert rc1 == 0 and rc2 == 0
    assert d_cfg["data"]["n_bonds"] == d_flg["data"]["n_bonds"]
    for b1, b2 in zip(d_cfg["data"]["bonds"], d_flg["data"]["bonds"]):
        assert b1["minus_ICOHP_eV"] == pytest.approx(b2["minus_ICOHP_eV"], abs=1e-9)

    # Disallowed flag with config file -> usage (exit 2)
    rc_bad, d_bad, _ = _run_cli_json(["cohp", str(cfg), "--basis", "lowdin", "--json"], capsys)
    assert rc_bad == 2 and d_bad["ok"] is False and d_bad["error"]["code"] == "usage"

    # Allowed flags with config file
    rc_ok, d_ok, _ = _run_cli_json(["cohp", str(cfg), "--check", "--limit", "2", "--json"], capsys)
    assert rc_ok == 0 and d_ok["ok"] is True


def test_aliased_and_nonperiodic_give_null_and_excluded(capsys):
    rc, doc, _ = _run_cli_json(
        ["cohp", str(MNO), "--bond", "1 2", "--bond", "1 2 5 0 0", "--orbitals", "--no-files", "--json"],
        capsys,
    )
    assert rc == 0 and doc["ok"] is True
    bonds = doc["data"]["bonds"]
    b_ok, b_alias = bonds[0], bonds[1]
    assert b_ok["status"] == "ok" and b_ok["minus_ICOHP_eV"] is not None
    assert b_alias["status"] == "aliased"
    assert b_alias["minus_ICOHP_eV"] is None
    assert b_alias["orbital_integrals"] is None
    for qlabel, d in b_alias["integrals"].items():
        assert all(v is None for v in d.values()), f"{qlabel} had non-null value for aliased bond"

    # Group containing only the aliased bond must have excluded_count=1 and null integrals
    aliased_groups = [g for g in doc["data"]["groups"] if g["excluded_count"] == 1]
    assert len(aliased_groups) == 1
    assert aliased_groups[0]["computed_count"] == 0
    assert aliased_groups[0]["minus_ICOHP_eV"] is None

    # Nonperiodic bond
    rc_np, doc_np, _ = _run_cli_json(
        ["cohp", str(GRAPHENE), "--periodic", "XY", "--bond", "1 2 0 0 1", "--no-files", "--json"], capsys
    )
    assert rc_np == 0
    b_np = doc_np["data"]["bonds"][0]
    assert b_np["status"] == "nonperiodic"
    assert b_np["minus_ICOHP_eV"] is None


def test_truncation_and_csv_has_all_bonds(capsys, tmp_path):
    out_dir = tmp_path / "trunc_out"
    rc, doc, _ = _run_cli_json(
        ["cohp", str(MNO), "--auto", "1.8", "2.6", "--out", str(out_dir), "--no-lobster", "--limit", "2", "--json"],
        capsys,
    )
    assert rc == 0 and doc["ok"] is True
    assert doc["data"]["n_bonds"] == 6
    assert doc["data"]["truncated"] is True
    assert len(doc["data"]["bonds"]) == 2
    bonds_csv = out_dir / "CP2K_bonds.csv"
    assert bonds_csv.is_file()
    data_lines = [ln for ln in bonds_csv.read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
    assert len(data_lines) == 7  # header + 6 bonds
    assert any(f["kind"] == "bonds_csv" for f in doc["files"])


def test_checks_failed_exit_codes_and_warning(capsys):
    rc, doc, _ = _run_cli_json(
        ["cohp", str(MNO), "--check", "--electrons", "999", "--json"], capsys
    )
    assert rc == 2 and doc["ok"] is True and doc["data"]["checks_passed"] is False
    assert any("不可靠" in w for w in doc["warnings"])

    rc_g, doc_g, _ = _run_cli_json(
        ["gamma-check", str(GAMMA_OT1), "--electrons", "999", "--json"], capsys
    )
    assert rc_g == 2 and doc_g["ok"] is True and doc_g["data"]["checks_passed"] is False
    assert any("不可靠" in w for w in doc_g["warnings"])


def test_all_error_codes_and_argparse(capsys, tmp_path, monkeypatch):
    # usage: missing --bond / --auto
    rc, doc, _ = _run_cli_json(["cohp", str(MNO), "--json"], capsys)
    assert rc == 2 and doc["ok"] is False and doc["error"]["code"] == "usage"
    assert "bonds" in (doc["error"]["hint"] or "")

    # usage: argparse error with --json anywhere
    rc, doc, _ = _run_cli_json(["cohp", "--nonexistent-flag", "--json"], capsys)
    assert rc == 2 and doc["ok"] is False and doc["error"]["code"] == "usage"

    # file_not_found
    rc, doc, _ = _run_cli_json(["inspect", str(tmp_path / "missing_dir"), "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "file_not_found"

    # no_input_found
    empty = tmp_path / "empty2"
    empty.mkdir()
    rc, doc, _ = _run_cli_json(["charges", str(empty), "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "no_input_found"

    # ambiguous_input (two .mokp files in one folder)
    amb = tmp_path / "amb"
    amb.mkdir()
    shutil.copy2(MNO / "cohp_mo-1_0.mokp", amb / "a.mokp")
    shutil.copy2(MNO / "cohp_mo-1_0.mokp", amb / "b.mokp")
    rc, doc, _ = _run_cli_json(["inspect", str(amb), "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "ambiguous_input"
    assert "a.mokp" in (doc["error"]["hint"] or "") and "b.mokp" in (doc["error"]["hint"] or "")

    # missing_data (no S(k) -> charges fails)
    no_s = tmp_path / "no_s"
    no_s.mkdir()
    mokp_text = (MNO / "cohp_mo-1_0.mokp").read_text(encoding="utf-8")
    mokp_text = mokp_text.replace("OVERLAP_MATRIX", "GTO_BASIS")
    # Drop overlap blocks and truncate NMO so S cannot be reconstructed
    lines = []
    skip = False
    in_mo_coeff = False
    for ln in mokp_text.splitlines():
        st = ln.strip()
        if st.startswith("# BEGIN_OVERLAP"):
            skip = True
            in_mo_coeff = False
        elif st.startswith("# END_OVERLAP"):
            skip = False
            continue
        if skip:
            continue
        if st.startswith("# MO_COEFF_"):
            in_mo_coeff = True
            lines.append(ln)
            continue
        if st.startswith("#"):
            in_mo_coeff = False
        if st.startswith("# NMO ="):
            lines.append("# NMO = 10")
            continue
        if in_mo_coeff and st:
            if int(st.split()[0]) > 10:
                continue
        lines.append(ln)
    (no_s / "nos.mokp").write_text("\n".join(lines) + "\n", encoding="utf-8")
    rc, doc, _ = _run_cli_json(["charges", str(no_s / "nos.mokp"), "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "missing_data"

    # invalid_value: dmax <= dmin and output path == input path
    rc, doc, _ = _run_cli_json(["bonds", str(MNO), "--dmin", "3.0", "--dmax", "1.0", "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "invalid_value"

    in_file = MNO / "cohp_mo-1_0.mokp"
    rc, doc, _ = _run_cli_json(["charges", str(in_file), "--out", str(in_file), "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "invalid_value"

    # internal (without and with --debug)
    def boom(*a, **kw):
        raise RuntimeError("boom!")

    monkeypatch.setattr(api, "run_template", boom)
    rc, doc, err = _run_cli_json(["template", "--json"], capsys)
    assert rc == 1 and doc["ok"] is False and doc["error"]["code"] == "internal"
    assert "RuntimeError" in doc["error"]["message"]
    assert "Traceback" not in err

    rc, doc, err = _run_cli_json(["template", "--json", "--debug"], capsys)
    assert rc == 1 and doc["error"]["code"] == "internal"
    assert "Traceback" in err


def test_dos_merge_band_center_template_demo_json(capsys, tmp_path):
    # dos with folder + wildcard
    rc, d_dir, _ = _run_cli_json(["dos", str(WO3_DOS), "--json"], capsys)
    assert rc == 0 and d_dir["ok"] is True and len(d_dir["data"]["statistics"]) > 0

    rc, d_glob, _ = _run_cli_json(["dos", str(ROOT / "tests" / "fixtures" / "*.pdos"), "--json"], capsys)
    assert rc == 0 and d_glob["ok"] is True and len(d_glob["data"]["inputs"]) >= 2

    # merge_pdos
    merged = tmp_path / "merged.dat"
    rc, dm, _ = _run_cli_json(["merge_pdos", str(WO3_DOS), "--out", str(merged), "--json"], capsys)
    assert rc == 0 and dm["ok"] is True and merged.is_file()

    # band_center
    bc = tmp_path / "bc.dat"
    rc, db, _ = _run_cli_json(["band_center", str(WO3_DOS), "--out", str(bc), "--json"], capsys)
    assert rc == 0 and db["ok"] is True and bc.is_file() and len(db["data"]["statistics"]) > 0

    # template
    rc, dt, _ = _run_cli_json(["template", "--gamma", "--json"], capsys)
    assert rc == 0 and dt["ok"] is True and "S_CSR_WRITE" in dt["data"]["text"]

    # demo
    demo_dir = tmp_path / "demo"
    rc, dd, _ = _run_cli_json(["demo", str(demo_dir), "--json"], capsys)
    assert rc == 0 and dd["ok"] is True and (demo_dir / "cohp.in").is_file()

    # gamma-check success
    rc, dg, _ = _run_cli_json(["gamma-check", str(GAMMA_OT1), "--json"], capsys)
    assert rc == 0 and dg["ok"] is True and dg["data"]["checks_passed"] is True


def _error(argv, capsys):
    rc, doc, _ = _run_cli_json(argv + ["--json"], capsys)
    assert rc in (1, 2) and doc["ok"] is False
    return doc["error"]


def test_bad_values_are_not_reported_as_internal(capsys, tmp_path):
    base = ["cohp", str(MNO), "--no-files"]
    one = base + ["--bond", "1 2"]
    cfg = tmp_path / "no_input.in"
    cfg.write_text("BOND = 1 2\n", encoding="utf-8")
    cases = [one + ["--de", "0"], one + ["--emin", "5", "--emax", "-5"], one + ["--fwhm", "-1"],
             one + ["--periodic", "QQ"], base + ["--bond", "Mn O"], base + ["--bond", "1 99"],
             base + ["--auto", "1", "3", "--elements", "Mn", "Zz"], ["bonds", str(MNO), "--elements", "Zz"],
             ["pdos", str(MNO), "--de", "0", "--out", str(tmp_path / "p.csv")],
             ["charges", str(MNO), "--out", str(tmp_path)],          # a folder: OSError when opening
             ["cohp", str(cfg)]]
    for argv in cases:
        assert _error(argv, capsys)["code"] == "invalid_value", argv
    assert "Mn, O" in _error(["bonds", str(MNO), "--elements", "Zz"], capsys)["hint"]


def test_config_guard_rejects_abbreviated_flags(capsys, tmp_path):
    cfg = tmp_path / "c.in"
    cfg.write_text(f"MOKP = {MNO / 'cohp_mo-1_0.mokp'}\nBOND = 1 2\n", encoding="utf-8")
    assert _error(["cohp", str(cfg), "--bas", "lowdin"], capsys)["code"] == "usage"


def test_json_flag_before_subcommand(capsys):
    rc, doc, _ = _run_cli_json(["--json", "bonds", str(MNO), "--dmax", "2.5"], capsys)
    assert rc == 0 and doc["command"] == "bonds" and doc["data"]["n_bonds"] == 6


def test_gui_start_path_stays_light():
    """The splash window must appear before numpy is imported, so bonddos.cli may not load it."""
    code = "import sys, bonddos.cli; print('numpy' in sys.modules)"
    proc = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, check=True)
    assert proc.stdout.strip() == "False"


def test_gbk_subprocess_text_and_json_modes():
    env = {**os.environ, "PYTHONIOENCODING": "gbk", "OMP_NUM_THREADS": "1"}
    # Text mode with --check prints \u2212 and must not crash under GBK pipe
    proc_txt = subprocess.run(
        [sys.executable, "main.py", "cohp", str(MNO), "--check"],
        cwd=ROOT, env=env, capture_output=True,
    )
    assert proc_txt.returncode == 0, proc_txt.stderr.decode("gbk", errors="replace")

    # JSON mode must emit pure ASCII strict JSON under GBK pipe
    proc_json = subprocess.run(
        [sys.executable, "main.py", "cohp", str(MNO), "--auto", "1.8", "2.6", "--no-files", "--json"],
        cwd=ROOT, env=env, capture_output=True,
    )
    assert proc_json.returncode == 0, proc_json.stderr.decode("gbk", errors="replace")
    raw_ascii = proc_json.stdout.decode("ascii")
    doc = _parse_strict_json(raw_ascii)
    assert doc["ok"] is True and doc["data"]["n_bonds"] == 6
