"""Projection of a CP2K calculation onto a minimal basis of atomic orbitals (intrinsic atomic orbitals, IAO).

The Gaussian basis of a CP2K calculation has several functions per valence orbital, so matrix elements between
two atoms depend on the basis set.  Here the occupied states are described by one orbital per atomic valence
orbital, as in LOBSTER, and COHP / COBI are evaluated in that basis:

1. reference orbitals: the SZV-MOLOPT functions, expressed in the shells of the basis in use.  The coefficients
   B come from ``data/minimal_basis.json.gz`` (tools/make_minimal_basis.py); the basis set is recognised by the
   overlap of the shells on one atom, not by its name.
2. IAO (G. Knizia, J. Chem. Theory Comput. 9, 4834 (2013)) for every k point, with S2 = B†SB:
       C~ = B S2^-1 B†S C_occ, orthonormalised;  O = C_occ C_occ† S,  O~ = C~ C~† S
       A  = orth[ (1 + O - O~) B ]                      (symmetric orthogonalisation)
   For completely filled bands (1 + O - O~) C~ = O C~, so the orbitals A span the occupied states exactly.
3. c = A†SC,  H' = A†HA,  S' = 1.

States with fractional occupation f (metals): O = Σ f |n><n| and O~ = Σ f |ñ><ñ|, where the |ñ> come from the
occupation-weighted symmetric orthonormalisation.  This is the formula above for f = 0 or 1, changes smoothly with k
and with the smearing, and gives the Löwdin representation when the basis set is already a minimal one.
Other schemes, kept to check that the choice does not matter: ``product`` uses Knizia's first formula
O O~ + (1 - O)(1 - O~); ``half`` and ``window`` use it with all states of f > 0.5 or f > 1e-4 counted as filled.
"""
from __future__ import annotations

import copy
import dataclasses
import gzip
import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from .i18n import tr
from .mokp import MOKPError

SPILL_WARN = 0.05            # share of the electrons outside the minimal basis
MATCH_OK = 0.02              # largest deviation of the on-site overlap accepted without a note
MATCH_MAX = 0.10             # ... beyond this the basis set counts as unknown
QUALITY_MIN = 0.90           # share of the reference orbitals that the basis set must describe
SCHEMES = ("linear", "product", "half", "window")


class MinimalBasisError(MOKPError):
    pass


@lru_cache(maxsize=1)
def _table():
    raw = (Path(__file__).resolve().parent / "data" / "minimal_basis.json.gz").read_bytes()
    return json.loads(gzip.decompress(raw))


def supported():
    """{(element, valence electrons): names of the basis sets}"""
    return {(k.split()[0], int(k.split()[1])): [e["name"] for e in v] for k, v in _table().items()}


def isqrt(M, floor=0.0):
    w, V = np.linalg.eigh(0.5 * (M + M.conj().T))
    w = np.maximum(w, floor) if floor else w
    if w.min() <= 0:
        raise MinimalBasisError(tr("最小基组投影失败：投影后的轨道线性相关"))
    return (V / np.sqrt(w)) @ V.conj().T


# ------------------------------------------------------------------ recognise the basis set

def _onsite_shells(system, atom, Sdiag):
    """{l: (list of shells, overlap between them averaged over m)} from the on-site block Sdiag."""
    d = system.d
    idx = system.atom_aos(atom)
    out = {}
    for l in sorted(set(int(x) for x in d.ao_l[idx])):
        shells = []
        for mu in idx:
            if d.ao_l[mu] == l and int(d.ao_shell[mu]) not in shells:
                shells.append(int(d.ao_shell[mu]))
        pos = {(int(d.ao_shell[mu]), int(d.ao_m[mu])): mu - idx[0] for mu in idx if d.ao_l[mu] == l}
        ms = sorted({m for _, m in pos})
        S = np.array([[np.mean([Sdiag[pos[a, m], pos[b, m]] for m in ms]) for b in shells] for a in shells])
        out[l] = (shells, S)
    return out


def match_basis(system):
    """Recognise the basis set of every atom. Returns [(table entry, deviation)] in the order of the atoms."""
    onsite = {}
    for i, a in enumerate(system.d.atoms, 1):
        idx = system.atom_aos(i)
        onsite[i] = sum(system.wts[k] * np.real(system.S(k)[np.ix_(idx, idx)]) for k in range(system.nk))
    table = _table()
    out, cache = [], {}
    for i, a in enumerate(system.d.atoms, 1):
        key = f"{a.element.capitalize()} {int(round(a.z_eff))}"
        cands = table.get(key)
        if not cands:
            raise MinimalBasisError(tr("最小基组投影不支持 {0}（价电子数 {1:g}）：没有对应的 SZV-MOLOPT 参考轨道。"
                                    "请改用 AO 或 Löwdin 表象", a.element, a.z_eff))
        sh = _onsite_shells(system, i, onsite[i])
        best = None
        for e in cands:
            if {int(l): len(v["S"]) for l, v in e["l"].items()} != {l: len(v[0]) for l, v in sh.items()}:
                continue
            dev = max(float(np.max(np.abs(np.array(e["l"][str(l)]["S"]) - v[1]))) for l, v in sh.items())
            if best is None or dev < best[1] - 1e-5:
                best = (e, dev)
        if best is None or best[1] > MATCH_MAX:
            why = tr("壳层数和 CP2K 自带的 MOLOPT 基组都不同") if best is None else tr("最接近的是 {0}，偏差 {1:.2f}", best[0]['name'], best[1])
            raise MinimalBasisError(tr("认不出 {0} 用的基组（{1}）。最小基组投影只支持 MOLOPT 系列基组；"
                                    "k 点很少的小晶胞也可能认不出。请改用 AO 或 Löwdin 表象", a.element, why))
        if best[0]["q"] < QUALITY_MIN:
            raise MinimalBasisError(tr("{0} 的基组 {1} 只能描述参考原子轨道的 {2:.0f}%，"
                                    "不能做最小基组投影", a.element, best[0]['name'], best[0]['q'] * 100))
        cache[i] = best
        out.append(best)
    return out


def reference_orbitals(system, matches):
    """(B, atom, shell, l, m): coefficients (nao, nmin) of the reference orbitals and their labels."""
    d = system.d
    cols, atom, shell, ls, ms = [], [], [], [], []
    for i, (e, _) in enumerate(matches, 1):
        idx = system.atom_aos(i)
        n = 0
        for l in sorted(int(x) for x in e["l"]):
            X = e["l"][str(l)].get("X")
            if X is None:
                continue
            X = np.array(X)
            shells = []
            for mu in idx:
                if d.ao_l[mu] == l and int(d.ao_shell[mu]) not in shells:
                    shells.append(int(d.ao_shell[mu]))
            for j in range(X.shape[1]):
                n += 1
                for m in sorted(set(int(x) for x in d.ao_m[idx][d.ao_l[idx] == l])):
                    v = np.zeros(d.nao)
                    for mu in idx:
                        if d.ao_l[mu] == l and d.ao_m[mu] == m:
                            v[mu] = X[shells.index(int(d.ao_shell[mu])), j]
                    cols.append(v)
                    atom.append(i)
                    shell.append(n)
                    ls.append(l)
                    ms.append(m)
    return np.array(cols).T, np.array(atom), np.array(shell), np.array(ls), np.array(ms)


# ------------------------------------------------------------------ intrinsic atomic orbitals

def iao(S, C, f, B, scheme="linear"):
    """Orthonormal IAO coefficients A (nao, nmin) for one k point; f = occupation / degeneracy (0..1)."""
    SB = S @ B
    S2 = B.conj().T @ SB
    if scheme == "half":
        keep, w = f > 0.5, np.ones_like(f)
    elif scheme == "window":
        keep, w = f > 1e-4, np.ones_like(f)
    else:
        keep, w = f > 1e-8, f
    C, w = C[:, keep], w[keep]
    if C.shape[1] == 0:
        return B @ isqrt(S2)
    D = np.linalg.solve(S2, SB.conj().T @ C)                     # occupied states in the reference orbitals
    r = np.sqrt(w)
    G = (D.conj().T @ S2 @ D) * (r[:, None] * r[None, :])
    if C.shape[1] > B.shape[1]:
        e, V = np.linalg.eigh(0.5 * (G + G.conj().T))            # more partly occupied bands than orbitals
        ok = e > 1e-10
        T = (V[:, ok] / np.sqrt(e[ok])) @ V[:, ok].conj().T
    else:
        T = isqrt(G, floor=1e-14)
    Dt = (D * r) @ T                                             # weighted orthonormalisation
    SC = S @ C
    OB = C @ (w[:, None] * (SC.conj().T @ B))                    # O B
    DtS = Dt.conj().T @ S2                                       # <ñ|reference orbitals>
    OtB = Dt @ (w[:, None] * DtS)                                # O~ B in the reference orbitals
    OtB = B @ OtB
    if scheme == "linear":
        X = B + OB - OtB
    else:
        X = B - OB - OtB + 2.0 * C @ (w[:, None] * (SC.conj().T @ OtB))
    return X @ isqrt(X.conj().T @ S @ X)


def minimal_system(system, scheme="linear", progress=None, reference=None):
    """KSystem-like object in the IAO basis (S = 1) with ``minimal`` = information for reports.

    All analysis code that works with coefficients, S and H can use it; energies and occupations are unchanged.
    reference: (B, atom, shell, l, m) as returned by ``reference_orbitals``, instead of the built-in table.
    """
    if scheme not in SCHEMES:
        raise ValueError(tr("未知的投影方案: {0!r}", scheme))
    if not system.has_S:
        raise MinimalBasisError(tr("最小基组投影需要重叠矩阵 S(k)（MO_KP 需 AO_EXPORT_TYPE OVERLAP_MATRIX）"))
    matches = match_basis(system) if reference is None else []
    B, atom, shell, ls, ms = reference_orbitals(system, matches) if reference is None else reference
    d = system.d
    nmin = B.shape[1]
    coeff, H, lost, total, raw = {}, {}, np.zeros(system.ns), 0.0, {}
    worst = 0.0
    n = 0
    for k in range(system.nk):
        S = system.S(k)
        for s in range(system.ns):
            n += 1
            if progress:
                progress(n / (system.nk * system.ns), tr("最小基组投影 k {0}/{1}", k + 1, system.nk))
            C, occ = system.C(k, s), system.occ(k, s)
            A = iao(S, C, occ / system.g, B, scheme)
            c = A.conj().T @ S @ C
            coeff[(k, s)] = c
            raw[(k, s)] = A.conj().T @ S @ B
            if system.has_H:
                h = A.conj().T @ system.H[(k, s)] @ A
                H[(k, s)] = 0.5 * (h + h.conj().T)
            miss = 1.0 - np.sum(np.abs(c) ** 2, axis=0)
            lost[s] += system.wts[k] * float(occ @ miss)
            total += system.wts[k] * float(occ.sum())
            full = occ > 0.99 * system.g
            if full.any():
                worst = max(worst, float(miss[full].max()))
    # spilling as in LOBSTER: how much of the occupied states the reference orbitals alone describe
    spill = _reference_spilling(system, B)
    first = [int(np.where(atom == i)[0][0]) + 1 for i in range(1, len(d.atoms) + 1)]
    last = [int(np.where(atom == i)[0][-1]) + 1 for i in range(1, len(d.atoms) + 1)]
    atoms = [dataclasses.replace(a, first_ao=p, last_ao=q) for a, p, q in zip(d.atoms, first, last)]
    eye = np.eye(nmin)
    out = copy.copy(system)
    out.d = dataclasses.replace(d, nao=nmin, atoms=atoms, ao_atom=atom, ao_shell=shell, ao_l=ls, ao_m=ms,
                                coeff=coeff, overlap={k: eye for k in range(system.nk)})
    out.nao, out.H, out._lowdin = nmin, H, {}
    # for bands.py: the reference orbitals, and their projections on the IAO space, A·raw, which are not orthogonal
    # but shorter ranged than A
    out.reference, out.raw = B, raw
    names = {}
    notes = []
    for a, (e, dev) in zip(d.atoms, matches):
        names.setdefault(a.element, e["name"])
        if dev > MATCH_OK:
            t = tr("{0} 的基组按 {1} 处理，但重叠偏差 {2:.3f} 较大（k 点少的小晶胞会这样），请确认基组", a.element, e['name'], dev)
            if t not in notes:
                notes.append(t)
    if spill > SPILL_WARN:
        notes.append(tr("最小基组漏掉 {0:.1f}% 的电子（超过 {1:.0f}%）：这个体系的价电子不能用原子轨道很好地描述，"
                     "COHP 和 COBI 只能作参考", spill * 100, SPILL_WARN * 100))
    out.minimal = {"scheme": scheme, "n_orbitals": nmin, "spilling": spill, "electrons_lost": float(lost.sum()),
                   "electrons": total, "max_state_loss": worst, "basis": names, "notes": notes,
                   "max_overlap_deviation": max((m[1] for m in matches), default=0.0)}
    return out


def _reference_spilling(system, B):
    num = den = 0.0
    for k in range(system.nk):
        SB = system.S(k) @ B
        W = isqrt(B.conj().T @ SB) @ SB.conj().T
        for s in range(system.ns):
            occ = system.occ(k, s) * system.wts[k]
            num += float(occ @ (1.0 - np.sum(np.abs(W @ system.C(k, s)) ** 2, axis=0)))
            den += float(occ.sum())
    return num / den if den else 0.0
