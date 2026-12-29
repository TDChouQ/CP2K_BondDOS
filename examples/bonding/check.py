"""Repeat the examples and compare with reference.json.

    python examples/bonding/check.py DATA            all example folders found in DATA
    python examples/bonding/check.py DATA/silicon    one of them

DATA is the unpacked bonding-examples archive of the release page, or your own CP2K runs of the cp2k.inp files
(folders with the same names).  Needs the source tree or an installed cp2k-bonddos.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from bonddos.api import run_cohp  # noqa: E402

TOLERANCE = {"minus_icohp_eV": 0.005, "icobi": 0.001, "length_A": 0.002}


def results(folder, dmin, dmax):
    """{basis: {bond: {count, length_A, minus_icohp_eV, icobi}}}, averages of equal bonds, both directions."""
    out = {}
    for basis in ("minimal", "ao"):
        d = run_cohp(folder, auto=(dmin, dmax), basis=basis, no_files=True)["data"]
        out[basis] = {f"{g['pair']} {g['length_A_mean']:.3f}": {
            "count": g["count"], "length_A": round(g["length_A_mean"], 4),
            "minus_icohp_eV": round(g["minus_ICOHP_eV"]["mean"], 4),
            "icobi": round(g["integrals"]["COBI"]["total"]["mean"], 4)} for g in d["groups"]}
    return out


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    ref = json.loads((HERE / "reference.json").read_text(encoding="utf-8"))
    root = Path(argv[0])
    folders = [root] if root.name in ref else [root / n for n in ref if (root / n).is_dir()]
    if not folders:
        print(f"No example folder ({', '.join(ref)}) in {root}")
        return 2
    bad = 0
    print(f"{'example':10s} {'basis':8s} {'bond':12s} {'n':>3s} {'-ICOHP (eV)':>12s} {'reference':>10s} {'ICOBI':>8s} {'reference':>10s}")
    for f in folders:
        r = ref[f.name]
        for basis, bonds in results(f, *r["range_A"]).items():
            for name, want in r[basis].items():
                got = bonds.get(name)
                ok = got is not None and got["count"] == want["count"] and all(
                    abs(got[k] - want[k]) <= t for k, t in TOLERANCE.items())
                bad += not ok
                g = got or {"count": 0, "minus_icohp_eV": float("nan"), "icobi": float("nan")}
                print(f"{f.name:10s} {basis:8s} {name:12s} {g['count']:3d} {g['minus_icohp_eV']:12.4f} "
                      f"{want['minus_icohp_eV']:10.4f} {g['icobi']:8.4f} {want['icobi']:10.4f}  {'ok' if ok else 'DIFFERENT'}")
    print("All values agree with the reference." if not bad else f"{bad} value(s) differ from the reference.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
