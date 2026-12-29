"""Band structure along a path, with orbital weights and COHP per band, from the matrices on the k mesh.

    M(q) = Σ_k F(k, q) ∘ M(k),     F_ab(k, q) = w_k Σ_R W_ab(R) exp(2πi (q − k)·R)

R runs over the lattice vectors of the supercell that belongs to the mesh.  For every pair of atoms the image of R
with the shortest distance b(R) − a is used (Wigner–Seitz cell of the supercell, equally short images share the
weight), as in Wannier interpolation (Yates, Wang, Vanderbilt, Souza, Phys. Rev. B 75, 195121 (2007); Pizzi et al.,
J. Phys.: Condens. Matter 32, 165902 (2020)).  At the mesh points M(q) = M(k) exactly, so there the bands are the
eigenvalues of CP2K.  Two sets of matrices can be interpolated:

    full      H and S in the basis of the calculation.  Best for dense meshes, but the diffuse functions reach far:
              when the supercell is too small S(q) is no longer positive definite.
    minimal   H and S of the reference orbitals of minimal.py projected on the IAO space.  They are not orthogonal
              and shorter ranged than orthogonal ones, so this also works for coarse meshes; valence bands only.

compute_bands takes the one with the smaller estimated error.  The estimate is the rms change of the occupied bands
when the images farther than half the shortest supercell vector are left out.  It is a typical value: the largest
error at a single point was 1 to 4 times the estimate in the cases below.
Largest error of the valence bands against the band structure printed by CP2K (DZVP-MOLOPT-SR; see docs):
Si 4×4×4 0.013 eV, Al 9×9×9 below 0.001 eV (full); NiO 4×4×4 0.031 eV, MgO 5×5×5 0.066 eV (minimal).
"""
from __future__ import annotations

import copy
import csv
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .i18n import tr
from .minimal import MinimalBasisError, iao

BASES = ("ao", "lowdin", "minimal")
ERROR_WARN = 0.05                 # eV, estimated error of the occupied bands


# ------------------------------------------------------------------ path

@dataclass
class KPath:
    """Points in fractions of the reciprocal vectors of the calculated cell."""
    points: np.ndarray            # (nq, 3)
    x: np.ndarray                 # (nq,) distance along the path in 1/Å (with 2π)
    ticks: list                   # [(x, label)]
    note: str = ""

    @property
    def breaks(self):
        """Indices where a new line starts (the path jumps there)."""
        return [i for i in range(1, len(self.x)) if self.x[i] == self.x[i - 1]
                and not np.allclose(self.points[i], self.points[i - 1])]


def pretty_label(name):
    n = str(name).strip()
    if n.upper() in ("GAMMA", "G", "Γ", "\\GAMMA"):
        return "Γ"
    m = re.fullmatch(r"([A-Za-z]+)_?(\d+)", n)
    return f"{m[1]}$_{m[2]}$" if m else n


def make_path(cell, segments, spacing=0.03, note=""):
    """segments: [[(label, (k1, k2, k3)), ...], ...]; a new inner list starts a disconnected part."""
    B = 2.0 * np.pi * np.linalg.inv(np.asarray(cell, float)).T
    pts, xs, ticks, x0 = [], [], [], 0.0
    for seg in segments:
        if len(seg) < 2:
            raise ValueError(tr("路径的每一段至少要有两个点"))
        for i, ((la, a), (lb, b)) in enumerate(zip(seg[:-1], seg[1:])):
            a, b = np.asarray(a, float), np.asarray(b, float)
            length = float(np.linalg.norm((b - a) @ B))
            if length < 1e-9:
                raise ValueError(tr("路径上相邻两点相同：{0}、{1}", la, lb))
            n = max(int(np.ceil(length / spacing)), 4)
            t = np.linspace(0.0, 1.0, n + 1)
            if i == 0:
                if ticks and ticks[-1][0] == x0:
                    ticks[-1] = (x0, f"{ticks[-1][1]}|{pretty_label(la)}")
                else:
                    ticks.append((x0, pretty_label(la)))
            else:
                t = t[1:]
            pts.append(a + t[:, None] * (b - a))
            xs.append(x0 + t * length)
            x0 += length
            ticks.append((x0, pretty_label(lb)))
    return KPath(np.vstack(pts), np.concatenate(xs), ticks, note)


def parse_path(text):
    """'G 0 0 0; X 0.5 0 0.5 | L 0.5 0.5 0.5; G 0 0 0' -> segments; fractions such as 1/3 are accepted."""
    def num(t):
        a, _, b = t.partition("/")
        return float(a) / float(b) if b else float(a)
    segments = []
    for part in re.split(r"\|", text):
        seg = []
        for item in re.split(r"[;；\n]+", part):
            tok = item.replace(",", " ").split()
            if not tok:
                continue
            if len(tok) != 4:
                raise ValueError(tr("路径上的点要写成“名称 k1 k2 k3”：{0!r}", item.strip()))
            try:
                seg.append((tok[0], tuple(num(t) for t in tok[1:])))
            except (ValueError, ZeroDivisionError):
                raise ValueError(tr("路径上的坐标不是数字：{0!r}", item.strip())) from None
        if seg:
            segments.append(seg)
    if not segments:
        raise ValueError(tr("路径是空的"))
    return segments


def auto_segments(structure, symprec=1e-3):
    """Standard path of the lattice (seekpath, Hinuma et al., Comput. Mater. Sci. 128, 140 (2017)), and a note."""
    try:
        import seekpath
    except ImportError as exc:
        raise ValueError(tr("自动选路径需要 seekpath（pip install seekpath，或用 --kpath 手动写路径）")) from exc
    els = sorted({a.element for a in structure.atoms})
    cell = (structure.cell, structure.frac_raw, [els.index(a.element) + 1 for a in structure.atoms])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = seekpath.get_path_orig_cell(cell, with_time_reversal=True, symprec=symprec)
    pc = res["point_coords"]
    segs = []
    for a, b in res["path"]:
        if any(abs(pc[p][i]) > 1e-9 for p in (a, b) for i in range(3) if not structure.periodic[i]):
            continue                                              # no dispersion along a non-periodic axis
        if segs and segs[-1][-1][0] == a:
            segs[-1].append((b, tuple(pc[b])))
        else:
            segs.append([(a, tuple(pc[a])), (b, tuple(pc[b]))])
    if not segs:
        raise ValueError(tr("没有找到位于周期方向内的标准路径，请手动写路径"))
    note = tr("路径按 {0}（{1}）的标准路径选取", res['spacegroup_international'], res['bravais_lattice_extended'])
    if any("supercell" in type(w.message).__name__.lower() for w in caught):
        note += tr("；计算用的不是原胞，能带是折叠后的")
    return segs, note


# ------------------------------------------------------------------ interpolation

class CoarseMesh(ValueError):
    """The interpolated overlap matrix is not positive definite."""


class Interpolator:
    """H and S at any k point.  matrices(k, s) -> (H in eV, S); atom_of: 0-based atom of each basis function."""

    def __init__(self, system, matrices, atom_of):
        if system.nk > 1 and not system.mesh.full:
            raise ValueError(tr("能带插值需要完整的规则 k 网格（SYMMETRY F）"))
        self.sys, self.matrices = system, matrices
        self._at = np.asarray(atom_of, int)
        self._images()

    @classmethod
    def full(cls, system):
        if not system.has_H or not system.has_S:
            raise ValueError(tr("能带插值需要 H(k) 和 S(k)：请输出 KS_CSR 矩阵，并给 MO_KP 设置 AO_EXPORT_TYPE OVERLAP_MATRIX"))
        return cls(system, lambda k, s: (system.H_ev(k, s), system.S(k)), np.asarray(system.d.ao_atom) - 1)

    @classmethod
    def minimal(cls, msys):
        """msys: result of minimal_system."""
        cache = {}

        def mats(k, s):
            if (k, s) not in cache:
                T = msys.raw[(k, s)]
                cache[(k, s)] = (T.conj().T @ msys.H_ev(k, s) @ T, T.conj().T @ T)
            return cache[(k, s)]
        return cls(msys, mats, np.asarray(msys.d.ao_atom) - 1)

    def _images(self):
        """Lattice vectors and weights for every pair of atoms (see the module text)."""
        sysm, st = self.sys, self.sys.structure
        n = len(st.atoms)
        mesh = np.array(sysm.mesh.mesh, int)
        per = np.array(st.periodic, bool)
        T = np.array(np.meshgrid(*[np.arange(m) for m in mesh], indexing="ij")).reshape(3, -1).T
        rng = [np.arange(-2, 3) if p else np.array([0]) for p in per]
        shifts = np.array(np.meshgrid(*rng, indexing="ij")).reshape(3, -1).T
        super_cell = shifts * mesh
        lengths = np.linalg.norm(super_cell @ st.cell, axis=1)
        half = 0.5 * lengths[lengths > 1e-6].min() if (lengths > 1e-6).any() else np.inf
        R_all, w_all, far, start = [], [], [], [0]
        for a in range(n):
            for b in range(n):
                ds = st.frac_raw[b] - st.frac_raw[a]
                base = np.where(per, -np.round((ds + T) / mesh), 0).astype(int) * mesh
                R = (T + base)[:, None, :] + super_cell[None, :, :]                     # (nT, nshift, 3), raw frame
                dist = np.linalg.norm((ds + R) @ st.cell, axis=2)
                keep = dist < dist.min(axis=1, keepdims=True) + 1e-3
                w = keep / keep.sum(axis=1, keepdims=True)
                R_all.append(R[keep] - st.g[b] + st.g[a])                               # frame of the matrices
                w_all.append(w[keep])
                far.append(dist[keep] > half - 1e-3)
                start.append(start[-1] + len(R_all[-1]))
        self._R = np.concatenate(R_all).astype(float)
        self._start = np.array(start[:-1])
        self._far = np.concatenate(far)
        phase = np.exp(-2j * np.pi * self._R @ sysm.kpts.T)
        self._pre = np.concatenate(w_all)[:, None] * sysm.wts[None, :] * phase           # (nR, nk)

    def truncated(self):
        """The same without the images outside the sphere that fits into the supercell."""
        out = copy.copy(self)
        out._pre = np.where(self._far[:, None], 0.0, self._pre)
        return out

    def kernel(self, q):
        """F_ab(k, q), shape (atoms, atoms, nk)."""
        n = len(self.sys.structure.atoms)
        F = np.add.reduceat(self._pre * np.exp(2j * np.pi * self._R @ np.asarray(q, float))[:, None], self._start, axis=0)
        return F.reshape(n, n, -1)

    def solve(self, q, s, F=None):
        """Energies (eV), coefficients and S at q."""
        F = self.kernel(q) if F is None else F
        H = S = 0
        for k in range(self.sys.nk):
            h, o = self.matrices(k, s)
            f = F[:, :, k][np.ix_(self._at, self._at)]
            H, S = H + f * h, S + f * o
        S = 0.5 * (S + S.conj().T)
        w, U = np.linalg.eigh(S)
        if w[0] <= 1e-9:
            raise CoarseMesh(tr("k 网格太疏，基函数的重叠矩阵插值后不再正定，画不了能带：请加密 k 网格"))
        X = U / np.sqrt(w)
        e, y = np.linalg.eigh(X.conj().T @ (0.5 * (H + H.conj().T)) @ X)
        return e, X @ y, S


# ------------------------------------------------------------------ results

@dataclass
class BandGroup:
    name: str
    indices: np.ndarray


@dataclass
class Bands:
    path: KPath
    basis: str
    method: str                                            # full | minimal, see the module text
    energies: np.ndarray                                   # (ns, nq, nb), eV relative to eref
    eref: float
    eref_note: str
    weights: dict = field(default_factory=dict)            # name -> (ns, nq, nb), 0..1
    cohp: dict = field(default_factory=dict)               # name -> (ns, nq, nb), eV, both directions summed
    cohp_bonds: dict = field(default_factory=dict)         # name -> number of bonds
    n_occupied: list = field(default_factory=list)         # per spin; None for a metal
    error: float | None = None                             # estimated error of the occupied bands between mesh points, eV
    notes: list = field(default_factory=list)
    warnings: list = field(default_factory=list)           # the notes that limit how far the bands can be trusted

    @property
    def spins(self):
        return ["total"] if len(self.energies) == 1 else ["up", "down"]

    def visible(self, s, lo, hi):
        """Bands that reach into [lo, hi]; without the empty ones when they were interpolated in the minimal basis."""
        e = self.energies[s]
        top = e.shape[1] if self.method == "full" or self.n_occupied[s] is None else self.n_occupied[s]
        return [n for n in range(top) if e[:, n].max() >= lo and e[:, n].min() <= hi]


def parse_groups(texts, system):
    """'Ni:d', 'O:p', '1-4:s', 'Co', 'Co:dxy' -> BandGroups (atoms, then optionally l or an orbital name)."""
    from .constants import l_name, m_name
    from .kspace import parse_atom_selection
    d, out = system.d, []
    for text in texts:
        sel, _, orb = text.partition(":")
        atoms = parse_atom_selection(sel, len(d.atoms), system.structure)
        idx = np.concatenate([system.atom_aos(a) for a in atoms])
        orb = orb.strip()
        if orb and orb.lower() not in ("all", "total"):
            names = [t for t in re.split(r"[+\s]+", orb.lower()) if t]
            keep = [mu for mu in idx if l_name(int(d.ao_l[mu])).lower() in names
                    or m_name(int(d.ao_l[mu]), int(d.ao_m[mu])).lower() in names]
            if not keep:
                known = sorted({m_name(int(d.ao_l[mu]), int(d.ao_m[mu])) for mu in idx})
                raise ValueError(tr("{0} 没有 {1} 轨道（可选 s/p/d/f 或 {2}）", sel.strip(), orb, ', '.join(known)))
            idx = np.array(keep)
        out.append(BandGroup(text.strip(), np.asarray(idx, int)))
    return out


def default_groups(system, eref, window=10.0):
    """One group per element and l that holds electrons in the ``window`` (eV) below the energy zero."""
    d = system.d
    els = list(dict.fromkeys(a.element for a in d.atoms))
    out = []
    valence = {"s": 0, "p": 1, "d": 2, "f": 3}
    for el in els:
        idx = np.concatenate([system.atom_aos(a.index) for a in d.atoms if a.element == el])
        ls = np.asarray(d.ao_l)[idx]
        for name, l in valence.items():
            pop = 0.0
            sel = idx[ls == l]
            if sel.size == 0:
                continue
            for k in range(system.nk):
                for s in range(system.ns):
                    C = system.C(k, s)[sel]
                    SC = system.S(k)[sel] @ system.C(k, s)
                    occ = np.where(system.eps_ev(k, s) > eref - window, system.occ(k, s), 0.0)
                    pop += system.wts[k] * float(np.real(np.sum(C.conj() * SC, axis=0)) @ occ)
            if pop / sum(a.element == el for a in d.atoms) > 0.3:
                out.append(BandGroup(f"{el}:{name}", sel))
    return out


class _BandCOHP:
    """COHP of every band at any k point for a set of bonds, summed over the bonds."""

    def __init__(self, system, basis, bonds):
        self.sys, self.bonds = system, bonds
        if not bonds:
            raise ValueError(tr("没有符合条件的键"))
        for b in bonds:
            status, notes = system.image_status(b.r_wrap)
            if status in ("aliased", "nonperiodic"):
                raise ValueError(tr("{0}：", b.label) + tr("；").join(notes))
        self.aos = {i: system.atom_aos(i) for b in bonds for i in (b.a, b.b)}
        self.blocks = {}
        for s in range(system.ns):
            if basis == "ao":                                     # same gauge as the default of the COHP page
                e = sum(system.wts[k] * np.real(np.diag(system.H_ev(k, s))) for k in range(system.nk))
            for k in range(system.nk):
                M = system.H_ev(k, s)
                if basis == "ao":
                    M = M - 0.5 * (e[:, None] + e[None, :]) * system.S(k)
                elif basis == "lowdin":
                    _, sih, _, _ = system.lowdin(k)
                    M = sih @ M @ sih
                for i, b in enumerate(bonds):
                    ph = system.wts[k] * np.exp(-2j * np.pi * np.dot(system.kpts[k], b.r_wrap))
                    self.blocks[(i, s)] = self.blocks.get((i, s), 0) + ph * M[np.ix_(self.aos[b.a], self.aos[b.b])]

    def __call__(self, q, s, c):
        out = np.zeros(c.shape[1])
        for i, b in enumerate(self.bonds):
            M = self.blocks[(i, s)] * np.exp(2j * np.pi * np.dot(q, b.r_wrap))
            out += 2.0 * np.real(np.sum(c[self.aos[b.a]].conj() * (M @ c[self.aos[b.b]]), axis=0))
        return out


class _Occupation:
    """Occupation (0..1) as a function of the energy, for the projection between the mesh points."""

    def __init__(self, system, nocc):
        self.nocc, self.tab = nocc, []
        for s in range(system.ns):
            e = np.concatenate([system.eps_ev(k, s) for k in range(system.nk)])
            f = np.concatenate([system.occ(k, s) / system.g for k in range(system.nk)])
            o = np.argsort(e, kind="stable")
            self.tab.append((e[o], np.minimum.accumulate(np.clip(f[o], 0.0, 1.0))))

    def __call__(self, s, e):
        if self.nocc[s] is not None:
            return (np.arange(len(e)) < self.nocc[s]).astype(float)
        return np.interp(e, *self.tab[s], left=1.0, right=0.0)


def occupied_bands(system):
    """Number of filled bands per spin, None where a band is only partly filled."""
    out = []
    for s in range(system.ns):
        f = np.array([system.occ(k, s) / system.g for k in range(system.nk)])
        n = np.sum(f > 0.5, axis=1)
        out.append(int(n[0]) if np.all(n == n[0]) and np.all((f < 1e-3) | (f > 1 - 1e-3)) else None)
    return out


def _solve_path(ip, path, eref, nocc, progress=None):
    """[[(E, C, S) per spin] per q] and the estimated error of the occupied bands; CoarseMesh when it fails."""
    check = ip.truncated() if ip.sys.nk > 1 else None
    sol, diffs = [], []
    for i, q in enumerate(path.points):
        if progress:
            progress(i / len(path.points))
        F = ip.kernel(q)
        F2 = check.kernel(q) if check else None
        sol.append([ip.solve(q, s, F) for s in range(ip.sys.ns)])
        for s in range(ip.sys.ns):
            if check:
                e = sol[-1][s][0]
                n = nocc[s] if nocc[s] is not None else int(np.sum(e < eref))
                try:
                    diffs.append(np.abs(e[:n] - check.solve(q, s, F2)[0][:n]))
                except CoarseMesh:
                    check = None
    if ip.sys.nk == 1:
        return sol, float("nan")
    if check is None:
        return sol, float("inf")
    d = np.concatenate(diffs)
    return sol, float(np.sqrt(np.mean(d ** 2))) if d.size else 0.0


def compute_bands(session, path, basis="minimal", groups=None, bonds=None, method="auto", progress=None):
    """path: KPath.  groups: list of 'element:orbital' texts or None for the default.
    bonds: {name: [Bond, ...]}; COHP per band is summed over the bonds of each entry.
    basis: ao | lowdin | minimal, for the weights and the COHP.  method: auto | full | minimal, see the module text.
    """
    if basis not in BASES:
        raise ValueError(tr("未知的表象: {0!r}（可选 {1}）", basis, tr('、').join(BASES)))
    full, eref = session.system, session.update_reference()
    nocc = occupied_bands(full)
    notes, warnings = [path.note] if path.note else [], []

    def part(a, b, text):
        return (lambda f: progress(a + (b - a) * f, text)) if progress else None
    found = {}
    if method in ("auto", "full"):
        try:
            found["full"] = _solve_path(Interpolator.full(full), path, eref, nocc, part(0.0, 0.5, tr("能带插值")))
        except CoarseMesh:
            if method == "full":
                raise
    if method == "minimal" or "full" not in found or found["full"][1] > ERROR_WARN:
        try:
            found["minimal"] = _solve_path(Interpolator.minimal(session.minimal_system()), path, eref, nocc,
                                           part(0.5, 0.8, tr("能带插值（最小基组）")))
        except (CoarseMesh, MinimalBasisError) as exc:
            if not found:
                raise CoarseMesh(tr("k 网格 {0} 太疏，画不了能带，请加密 k 网格（{1}）", '×'.join(map(str, full.mesh.mesh)), exc)) from exc
    if method == "auto":
        method = min(found, key=lambda m: np.nan_to_num(found[m][1], posinf=np.inf))
    sol, err = found[method]
    if method == "minimal":
        if basis != "minimal":
            warnings.append(tr("k 网格偏疏，不能在原基组里插值，成分和 COHP 由 {0} 改用最小基组", basis.upper()))
        basis = "minimal"
    system = session.minimal_system() if basis == "minimal" else full
    grp = default_groups(system, eref) if groups is None else parse_groups(groups, system)
    cohp = {name: _BandCOHP(system, basis, bl) for name, bl in (bonds or {}).items()}
    occ = _Occupation(full, nocc)
    nq, ns, nb = len(path.points), full.ns, len(sol[0][0][0])
    E = np.zeros((ns, nq, nb))
    W = {g.name: np.zeros((ns, nq, nb)) for g in grp}
    X = {name: np.zeros((ns, nq, nb)) for name in cohp}
    for i, q in enumerate(path.points):
        if progress:
            progress(0.8 + 0.2 * i / nq, tr("能带的成分和 COHP"))
        for s in range(ns):
            e, C, S = sol[i][s]
            E[s, i] = e - eref
            if basis == "ao":
                c, P = C, np.real(C.conj() * (S @ C))
            else:
                if method == "minimal" or basis == "lowdin":
                    w, U = np.linalg.eigh(S)
                    c = (U * np.sqrt(w)) @ (U.conj().T @ C)
                else:
                    c = iao(S, C, occ(s, e), system.reference).conj().T @ S @ C
                P = np.abs(c) ** 2
            for g in grp:
                W[g.name][s, i] = P[g.indices].sum(axis=0)
            for name, fn in cohp.items():
                X[name][s, i] = fn(q, s, c)
    if err > ERROR_WARN:
        size = tr("约 {0:.2f} eV", err) if np.isfinite(err) else tr("很大")
        warnings.append(tr("k 网格 {0} 对能带插值偏疏：网格点之间占据能带的误差估计{1}，请加密 k 网格", '×'.join(map(str, full.mesh.mesh)), size))
    for ax in range(3):
        if full.structure.periodic[ax] and full.mesh.mesh[ax] == 1 and np.ptp(path.points[:, ax]) > 1e-6:
            warnings.append(tr("{0} 方向只有 1 个 k 点：沿这个方向的色散只来自最近的周期镜像，不可靠", 'abc'[ax]))
    if method == "minimal":
        notes.append(tr("能带由最小基组插值得到：只有价轨道，占据能带可用，空带不可靠，图和表里不给出"))
    elif basis == "minimal":
        notes.append(tr("成分和 COHP 用最小基组：它只有价轨道，较高的空带的成分加起来小于 1"))
    if basis == "ao" and cohp:
        notes.append(tr("COHP 用 ECOV 规范，和成键分析的默认设置相同"))
    return Bands(path, basis, method, E, eref, session.eref_note, W, X, {n: len(b) for n, b in (bonds or {}).items()},
                 nocc, err if np.isfinite(err) else None, warnings + notes, warnings)


def select_bonds(session, spec):
    """'Co-O 1.8 2.1' or 'Co-O 2.1' -> [Bond] of the calculation (all symmetry-unique bonds in that range)."""
    from .kspace import Bond
    m = re.fullmatch(r"\s*([A-Za-z]{1,2})\s*[-–]\s*([A-Za-z]{1,2})\s+([\d.]+)(?:\s*[-–\s]\s*([\d.]+))?\s*", spec)
    if not m:
        raise ValueError(tr("键要写成“Co-O 1.8 2.1”（元素、最短和最长距离）：{0!r}", spec))
    lo, hi = (0.5, float(m[3])) if m[4] is None else (float(m[3]), float(m[4]))
    st = session.system.structure
    out = [Bond(a, b, tuple(R), st.wrap_translation(a, b, R), d, "IMAGE",
                f"{st.label(a)}–{st.label(b)} [{R[0]} {R[1]} {R[2]}]")
           for a, b, R, d in st.neighbor_search(lo, hi, [m[1].capitalize()], [m[2].capitalize()])]
    if not out:
        raise ValueError(tr("{0}–{1} Å 内没有 {2}–{3} 键", lo, hi, m[1], m[2]))
    return out


def band_edges(bands):
    """[{spin, vbm_eV, vbm_at, cbm_eV, cbm_at, gap_eV, direct}] on the path for the spins without partly filled bands."""
    def place(i):
        x = bands.path.x[i]
        for t, lab in bands.path.ticks:
            if abs(t - x) < 1e-9:
                return lab.replace("$", "").replace("_", "")
        return "(" + " ".join(f"{v:.3f}" for v in bands.path.points[i]) + ")"
    out = []
    for s, tag in enumerate(bands.spins):
        n, e = bands.n_occupied[s], bands.energies[s]
        if not n:
            continue
        i = int(e[:, n - 1].argmax())
        row = {"spin": tag, "vbm_eV": round(float(e[i, n - 1]), 6) + 0.0, "vbm_at": place(i), "vbm_k": bands.path.points[i].tolist(),
               "cbm_eV": None, "cbm_at": None, "cbm_k": None, "gap_eV": None, "direct": None}
        if n < e.shape[1] and bands.method == "full":
            j = int(e[:, n].argmin())
            row |= {"cbm_eV": float(e[j, n]), "cbm_at": place(j), "cbm_k": bands.path.points[j].tolist(),
                    "gap_eV": float(e[j, n] - e[i, n - 1]), "direct": bool(np.allclose(bands.path.points[i], bands.path.points[j]))}
        out.append(row)
    return out


def reference_on_path(bands, ref):
    """(x, energies relative to the zero) of the points of ``read_bs`` that lie on the path."""
    pts, e = ref
    if len(e) != len(bands.energies):
        raise ValueError(tr("能带文件有 {0} 个自旋通道，算例有 {1} 个", len(e), len(bands.energies)))
    P, x, breaks = bands.path.points, bands.path.x, set(bands.path.breaks)
    xs, use = [], []
    for i in range(1, len(P)):
        if i in breaks:
            continue
        v = P[i] - P[i - 1]
        t = (pts - P[i - 1]) @ v / (v @ v)
        ok = (t > -1e-6) & (t < 1 + 1e-6) & (np.abs(pts - P[i - 1] - t[:, None] * v).max(axis=1) < 1e-5)
        for j in np.where(ok)[0]:
            xs.append(x[i - 1] + t[j] * (x[i] - x[i - 1]))
            use.append(j)
    if not xs:
        raise ValueError(tr("能带文件里的 k 点都不在当前路径上，请把路径改成和 CP2K 输入里的一样"))
    return np.array(xs), e[:, use] - bands.eref


# ------------------------------------------------------------------ output

def write_bands_csv(folder, prefix, bands, emin=None, emax=None):
    """{prefix}_bands_*.csv: one column per band, for lines; {prefix}_bands_projected.csv: one row per band and
    k point with the weights and −COHP, for bubble or colour-mapped plots.  Returns the paths."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    out, p = [], bands.path
    lo, hi = -np.inf if emin is None else emin, np.inf if emax is None else emax
    use = [bands.visible(s, lo, hi) for s in range(len(bands.energies))]
    for s, tag in enumerate(bands.spins):
        f = folder / (f"{prefix}_bands.csv" if tag == "total" else f"{prefix}_bands_{tag}.csv")
        with open(f, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(["path_1/A", "k1", "k2", "k3"] + [f"band{n + 1}_eV" for n in use[s]])
            for i, (x, k) in enumerate(zip(p.x, p.points)):
                w.writerow([f"{x:.6f}", *(f"{v:.6f}" for v in k), *(f"{bands.energies[s, i, n]:.5f}" for n in use[s])])
        out.append(f)
    if bands.weights or bands.cohp:
        f = folder / f"{prefix}_bands_projected.csv"
        with open(f, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(["spin", "band", "path_1/A", "E-Eref_eV"] + [f"weight[{g}]" for g in bands.weights]
                       + [f"-COHP[{b}]_eV" for b in bands.cohp])
            for s, tag in enumerate(bands.spins):
                for n in use[s]:
                    for i, x in enumerate(p.x):
                        w.writerow([tag, n + 1, f"{x:.6f}", f"{bands.energies[s, i, n]:.5f}",
                                    *(f"{v[s, i, n]:.5f}" for v in bands.weights.values()),
                                    *(f"{-v[s, i, n]:.5f}" for v in bands.cohp.values())])
        out.append(f)
    f = folder / f"{prefix}_bands_ticks.csv"
    with open(f, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["path_1/A", "label"])
        w.writerows([f"{x:.6f}", t.replace("$", "").replace("_", "")] for x, t in p.ticks)
    return out + [f]


def draw_bands(fig, bands, style=None, color_by="weights", names=None, reference=None):
    """color_by: 'weights' (circles, area = weight), 'cohp' (−COHP as colour, names[0]) or 'none'.
    reference: (x, energies (ns, nq, nb) relative to the same zero) drawn as dots, e.g. from read_bs."""
    from matplotlib.collections import LineCollection
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    from .plotting import INK, MUTED, PlotStyle, _style_axes, clear, color
    st = style or PlotStyle()
    clear(fig)
    ns = len(bands.energies)
    axes = fig.subplots(1, ns, sharey=True, squeeze=False)[0]
    lo = -10.0 if st.xmin is None else st.xmin
    hi = 5.0 if st.xmax is None else st.xmax
    x, cuts = bands.path.x, [0, *bands.path.breaks, len(bands.path.x)]
    spans = list(zip(cuts[:-1], cuts[1:]))
    pool = bands.cohp if color_by == "cohp" else bands.weights
    names = [n for n in (names or pool) if n in pool] if color_by != "none" else []
    mappable = None
    if color_by == "cohp" and names:
        seen = (bands.energies >= lo) & (bands.energies <= hi)
        v = np.abs(pool[names[0]][seen])
        top = float(np.quantile(v, 0.98)) if v.size else 1.0
        norm = Normalize(-max(top, 1e-6), max(top, 1e-6))
    for s, ax in enumerate(axes):
        _style_axes(ax, st)
        ax.grid(False)
        shown = bands.visible(s, lo, hi)
        for n in shown:
            e = bands.energies[s, :, n]
            for a, b in spans:
                if color_by == "cohp" and names:
                    pts = np.column_stack([x[a:b], e[a:b]])
                    c = -pool[names[0]][s, a:b, n]
                    mappable = ax.add_collection(LineCollection(
                        np.stack([pts[:-1], pts[1:]], axis=1), array=0.5 * (c[:-1] + c[1:]), cmap="RdBu_r", norm=norm,
                        linewidths=st.line_width * 1.6))
                else:
                    ax.plot(x[a:b], e[a:b], color="#b5b5b5" if names else color(0), lw=st.line_width * (0.6 if names else 1.0),
                            zorder=2)
        if color_by == "weights" and names and shown:
            E = bands.energies[s][:, shown].ravel()
            X = np.repeat(x, len(shown))
            P = np.array([np.clip(pool[n][s][:, shown], 0.0, 1.0).ravel() for n in names])
            gi, pt = np.nonzero((P > 0.02) & (E >= lo) & (E <= hi))
            order = np.argsort(-P[gi, pt], kind="stable")                      # small circles on top of large ones
            gi, pt = gi[order], pt[order]
            ax.scatter(X[pt], E[pt], s=26.0 * P[gi, pt], c=[color(g) for g in gi], linewidths=0, zorder=3)
        if reference is not None:
            ax.plot(reference[0], reference[1][min(s, len(reference[1]) - 1)], ".", color=INK, ms=2.0, zorder=9)
        for t, _ in bands.path.ticks[1:-1]:
            ax.axvline(t, color="#999999", lw=0.7, zorder=1)
        ax.set_xticks([t for t, _ in bands.path.ticks])
        ax.set_xticklabels([lab for _, lab in bands.path.ticks])
        ax.set_xlim(x[0], x[-1])
        ax.set_ylim(lo, hi)
        if st.fermi_line:
            ax.axhline(0.0, color=MUTED, lw=0.9, ls="--", zorder=2)
        if ns == 2:
            ax.set_title(("α", "β")[s], fontsize=st.font_size, color=INK)
    axes[0].set_ylabel(st.energy_label, fontsize=st.font_size, color=INK)
    if st.title:
        fig.suptitle(st.title, fontsize=st.font_size * 1.05, color=INK)
    if color_by == "weights" and names and st.legend:
        axes[-1].legend(handles=[Line2D([], [], ls="", marker="o", ms=6, mew=0, color=color(i), label=n) for i, n in enumerate(names)],
                        loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=st.font_size * 0.85, borderaxespad=0.0)
    fig.tight_layout()
    if mappable is not None:
        cb = fig.colorbar(mappable, ax=list(axes), pad=0.02, aspect=30)
        cb.set_label(f"−COHP {names[0]} (eV)", fontsize=st.font_size, color=INK)
        cb.ax.tick_params(labelsize=st.font_size * 0.85)
    return axes


# ------------------------------------------------------------------ CP2K band files

def read_bs(path):
    """CP2K .bs file (&PRINT &BAND_STRUCTURE): [(points (nq, 3), energies (ns, nq, nb) in eV), ...] per set."""
    sets, pts, bands = [], [], {}

    def close():
        if pts:
            ns = 1 + max(s for s, _ in bands)
            n = min(len(v) for v in bands.values())
            sets.append((np.array(pts), np.array([[bands[(s, i)][:n] for i in range(len(pts))] for s in range(ns)])))
    cur = None
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("#"):
            if re.match(r"#\s*Set\s+\d+", line):
                close()
                pts, bands, cur = [], {}, None
            m = re.match(r"#\s*Point\s+(\d+)\s+Spin\s+(\d+):\s+(.*)", line)
            if m:
                i, s = int(m[1]) - 1, int(m[2]) - 1
                if i == len(pts):
                    pts.append([float(t) for t in m[3].split()[:3]])
                cur = bands.setdefault((s, i), [])
        elif line.split() and cur is not None:
            cur.append(float(line.split()[1]))
    close()
    if not sets:
        raise ValueError(tr("{0} 不是 CP2K 的能带文件", Path(path).name))
    return sets
