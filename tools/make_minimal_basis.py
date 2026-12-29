"""Build bonddos/data/minimal_basis.json.gz from the MOLOPT basis files of CP2K.

    python tools/make_minimal_basis.py CP2K_DATA_DIR

Reference: the SZV-MOLOPT(-SR)-GTH functions of BASIS_MOLOPT, one shell per atomic valence orbital.  For every
other MOLOPT basis of the same element and valence charge the table holds, for each l,
  S   overlap of the contracted shells on one atom (fingerprint used to recognise the basis),
  X   coefficients of the reference orbitals in these shells (least squares, normalised),
  q   share of the reference orbitals that the shells can describe (smallest squared singular value).
The first shells of the UCL and UZH sets are often not atomic orbitals, so taking "the first n shells" is wrong.
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np

FILES = ["BASIS_MOLOPT", "BASIS_MOLOPT_UCL", "BASIS_MOLOPT_UZH", "BASIS_MOLOPT_UZH_2026.1", "BASIS_MOLOPT_UZH_2026.2"]
NAME = re.compile(r"^(SZV|DZVP|TZVP|TZV2P|TZV2PX)-MOLOPT-.*GTH.*-(q\d+)$")


def parse(path):
    """Yield (element, names, [(l, exponents, coefficients)]) for every basis set of a CP2K file."""
    lines = [ln.split("#")[0].rstrip() for ln in path.read_text(errors="replace").splitlines()]
    lines = [ln for ln in lines if ln.strip() and not ln.lstrip().startswith("!")]
    i = 0
    while i < len(lines):
        t = lines[i].split()
        i += 1
        if not (re.match(r"^[A-Z][A-Za-z]?$", t[0]) and len(t) > 1 and "MOLOPT" in " ".join(t)):
            continue
        shells = []
        try:
            while not re.match(r"^\s*\d+\s*$", lines[i]):
                i += 1
            nset = int(lines[i])
            i += 1
            for _ in range(nset):
                h = [int(x) for x in lines[i].split()]
                lmin, lmax, nexp, counts = h[1], h[2], h[3], h[4:]
                rows = np.array([[float(x) for x in ln.split()] for ln in lines[i + 1:i + 1 + nexp]])
                i += 1 + nexp
                c = 1
                for l, n in zip(range(lmin, lmax + 1), counts):
                    for _ in range(n):
                        shells.append((l, rows[:, 0], rows[:, c]))
                        c += 1
        except (ValueError, IndexError):
            print("skipped (cannot be parsed):", path.name, *t[:2])
            continue
        yield t[0].capitalize(), t[1:], shells


def overlap(a, b):
    """Overlap of two sets of contracted shells with the same l; the shells are normalised."""
    def raw(x, y):
        l = x[0]
        cx, cy = x[2] * x[1] ** ((2 * l + 3) / 4), y[2] * y[1] ** ((2 * l + 3) / 4)
        return float(cx @ (1.0 / (x[1][:, None] + y[1][None, :]) ** (l + 1.5)) @ cy)
    na, nb = [raw(x, x) ** -0.5 for x in a], [raw(y, y) ** -0.5 for y in b]
    return np.array([[raw(x, y) * p * q for y, q in zip(b, nb)] for x, p in zip(a, na)]).reshape(len(a), len(b))


def isqrt(m):
    w, v = np.linalg.eigh(m)
    return (v / np.sqrt(w)) @ v.T


def main(folder):
    sets = [(f, *s) for f in FILES if (Path(folder) / f).is_file() for s in parse(Path(folder) / f)]
    ref = {}
    for f, el, names, shells in sets:
        for nm in names:
            m = NAME.match(nm)
            if f == "BASIS_MOLOPT" and m and m[1] == "SZV":
                ref.setdefault((el, int(m[2][1:])), shells)
    out, poor = {}, []
    for f, el, names, shells in sets:
        for nm in names:
            m = NAME.match(nm)
            if not m or (el, int(m[2][1:])) not in ref:
                continue
            rs = ref[(el, int(m[2][1:]))]
            entry = {"name": nm, "file": f, "l": {}}
            qmin = 1.0
            for l in sorted({s[0] for s in shells} | {s[0] for s in rs}):
                own, want = [s for s in shells if s[0] == l], [s for s in rs if s[0] == l]
                S = overlap(own, own)
                e = {"S": np.round(S, 6).tolist()}
                if want:
                    if not own:
                        qmin = 0.0
                        continue
                    T = overlap(own, want)
                    X = np.linalg.solve(S, T)
                    W = isqrt(overlap(want, want))
                    q = float(np.linalg.eigvalsh(W @ T.T @ X @ W).min())
                    qmin = min(qmin, max(q, 0.0))
                    e["X"] = np.round(X / np.sqrt(np.diag(X.T @ S @ X)), 9).tolist()
                entry["l"][str(l)] = e
            entry["q"] = round(qmin, 5)
            lst = out.setdefault(f"{el} {m[2][1:]}", [])
            if any(x["l"] == entry["l"] for x in lst):
                continue
            lst.append(entry)
            if qmin < 0.98:
                poor.append((round(qmin, 3), el, nm, f))
    text = json.dumps(out, separators=(",", ":"), sort_keys=True)
    path = Path(__file__).resolve().parents[1] / "bonddos" / "data" / "minimal_basis.json.gz"
    path.write_bytes(gzip.compress(text.encode(), 9, mtime=0))
    n = [x["q"] for v in out.values() for x in v]
    print(f"{len(out)} element/charge pairs, {len(n)} basis sets, {path.stat().st_size / 1024:.0f} KB")
    print("q < 0.90:", sum(x < 0.90 for x in n), " 0.90-0.98:", sum(0.9 <= x < 0.98 for x in n))
    for p in sorted(poor):
        print("  ", *p)


if __name__ == "__main__":
    main(sys.argv[1])
