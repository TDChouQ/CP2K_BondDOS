"""examples/bonding: files are complete and check.py finds a wrong value."""
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "examples" / "bonding"
FIXTURE = Path(__file__).parent / "fixtures" / "real_cp2k_2026.2" / "MnO_fm_uks_3x3x3_smear"


def load_check():
    spec = importlib.util.spec_from_file_location("bonding_check", ROOT / "check.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_every_example_has_input_and_reference():
    ref = json.loads((ROOT / "reference.json").read_text(encoding="utf-8"))
    assert set(ref) == {p.parent.name for p in ROOT.glob("*/cp2k.inp")}
    for name, r in ref.items():
        text = (ROOT / name / "cp2k.inp").read_text(encoding="utf-8")
        assert f"PROJECT {name}\n" in text and "AO_EXPORT_TYPE OVERLAP_MATRIX" in text and "&KS_CSR_WRITE ON" in text
        assert set(r["minimal"]) == set(r["ao"]) == set(r["lobster"])


def test_check_reports_agreement_and_difference(tmp_path, monkeypatch, capsys):
    check = load_check()
    monkeypatch.setattr(check, "HERE", tmp_path)
    ref = {FIXTURE.name: {"range_A": [1.8, 2.6], **check.results(FIXTURE, 1.8, 2.6)}}
    (tmp_path / "reference.json").write_text(json.dumps(ref), encoding="utf-8")
    assert check.main([str(FIXTURE)]) == 0
    assert check.main([str(FIXTURE.parent)]) == 0
    ref[FIXTURE.name]["ao"]["Mn-O 2.223"]["icobi"] += 0.01
    (tmp_path / "reference.json").write_text(json.dumps(ref), encoding="utf-8")
    assert check.main([str(FIXTURE)]) == 1
    assert "DIFFERENT" in capsys.readouterr().out
    assert check.main([str(tmp_path)]) == 2
