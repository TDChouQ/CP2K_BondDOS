"""Coordination environment analysis for crystal structures and BondSession results."""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .descriptors import antibonding_fraction, asymmetry_index, effective_coordination
from .i18n import N_, tr
from .session import BondRequest
from .structure import norm_symbol

# Pauling electronegativities (Allred 1961 / standard Pauling scale) for cation/anion detection.
PAULING_EN: dict[str, float] = {
    "H": 2.20,
    "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Na": 0.93, "Mg": 1.31, "Al": 1.61, "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16,
    "K": 0.82, "Ca": 1.00, "Sc": 1.36, "Ti": 1.54, "V": 1.63, "Cr": 1.66, "Mn": 1.55,
    "Fe": 1.83, "Co": 1.88, "Ni": 1.91, "Cu": 1.90, "Zn": 1.65, "Ga": 1.81, "Ge": 2.01,
    "As": 2.18, "Se": 2.55, "Br": 2.96, "Kr": 3.00,
    "Rb": 0.82, "Sr": 0.95, "Y": 1.22, "Zr": 1.33, "Nb": 1.60, "Mo": 2.16, "Tc": 1.90,
    "Ru": 2.20, "Rh": 2.28, "Pd": 2.20, "Ag": 1.93, "Cd": 1.69, "In": 1.78, "Sn": 1.96,
    "Sb": 2.05, "Te": 2.10, "I": 2.66, "Xe": 2.60,
    "Cs": 0.79, "Ba": 0.89, "La": 1.10, "Ce": 1.12, "Pr": 1.13, "Nd": 1.14, "Sm": 1.17,
    "Eu": 1.20, "Gd": 1.20, "Tb": 1.10, "Dy": 1.22, "Ho": 1.23, "Er": 1.24, "Tm": 1.25,
    "Yb": 1.10, "Lu": 1.27, "Hf": 1.30, "Ta": 1.50, "W": 2.36, "Re": 1.90, "Os": 2.20,
    "Ir": 2.20, "Pt": 2.28, "Au": 2.54, "Hg": 2.00, "Tl": 1.62, "Pb": 2.33, "Bi": 2.02,
    "Po": 2.00, "At": 2.20, "Ra": 0.90, "Ac": 1.10, "Th": 1.30, "Pa": 1.50, "U": 1.38,
    "Np": 1.36, "Pu": 1.28, "Am": 1.13,
}

# Smallest gap on the Pauling scale that separates cations from anions.  Below it (molecules, carbides, alloys)
# every element counts as a possible neighbour: C-C bonds next to C-O bonds must not get lost.
_EN_GAP_THRESHOLD = 1.0
_TET_ANGLE_DEG = math.degrees(math.acos(-1.0 / 3.0))  # 109.47122063449069 deg

# Ideal sorted pairwise bond-angle spectra (degrees) for polyhedron recognition.
_TP_EDGE = math.degrees(math.acos(1.0 / 7.0))         # regular trigonal prism (h/r = sqrt(3)/2)
_TP_DIAG = math.degrees(math.acos(-5.0 / 7.0))
_CUBE_EDGE = math.degrees(math.acos(1.0 / 3.0))       # 70.5288 deg
_CUBE_FACE = math.degrees(math.acos(-1.0 / 3.0))      # 109.4712 deg

_IDEAL_ANGLES: dict[int, list[tuple[str, np.ndarray, float]]] = {
    2: [(N_("直线"), np.array([180.0]), 30.0)],
    3: [(N_("三角形"), np.array([120.0] * 3), 20.0)],
    4: [
        (N_("四面体"), np.array([_TET_ANGLE_DEG] * 6), 20.0),
        (N_("平面四边形"), np.array([90.0] * 4 + [180.0] * 2), 20.0),
    ],
    5: [
        (N_("四方锥"), np.array([90.0] * 8 + [180.0] * 2), 20.0),
        (N_("三角双锥"), np.array([90.0] * 6 + [120.0] * 3 + [180.0]), 20.0),
    ],
    6: [
        (N_("八面体"), np.array([90.0] * 12 + [180.0] * 3), 20.0),
        (N_("三棱柱"), np.array([_TP_EDGE] * 9 + [_TP_DIAG] * 6), 20.0),
    ],
    8: [
        (N_("立方体"), np.array([_CUBE_EDGE] * 12 + [_CUBE_FACE] * 12 + [180.0] * 4), 18.0),
    ],
}


@dataclass(frozen=True)
class Neighbour:
    """One coordinating neighbour around a centre atom."""

    atom: int                    # 1-based atom index
    R: tuple[int, int, int]      # raw lattice translation
    distance: float              # Angstrom


@dataclass
class Environment:
    """Coordination geometry and bond-strength summary for one centre atom."""

    element: str
    index: int                                 # 1-based
    name: str                                  # e.g. "八面体 (6)"
    cn: int
    dist_mean: float | None = None
    dist_min: float | None = None
    dist_max: float | None = None
    minus_icohp_mean: float | None = None
    minus_icohp_sum: float | None = None
    minus_icohp_per_spin: dict[str, dict[str, float]] | None = None
    icobi_mean: float | None = None
    icobi_sum: float | None = None
    icobi_per_spin: dict[str, dict[str, float]] | None = None
    effective_cn: float | None = None          # (sum I)^2 / sum(I^2), I = -ICOHP (descriptors.effective_coordination)
    asymmetry: float | None = None             # 0 symmetric .. 1 one-sided (descriptors.asymmetry_index)
    antibonding: float | None = None           # antibonding share of the occupied states, mean over the bonds
    angle_variance: float | None = None        # Robinson-Gibbs-Ribbe (1971), deg^2
    distortion_index: float | None = None      # Baur (1974), dimensionless
    neighbours: list[Neighbour] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _allowed_elements(structure, center: int, neighbours) -> set[str] | None:
    """Return allowed neighbour element symbols, or None to accept all elements."""
    if neighbours is not None:
        if isinstance(neighbours, str):
            return {norm_symbol(neighbours)}
        return {norm_symbol(e) for e in neighbours}

    unique_els = sorted({norm_symbol(structure.symbol(i)) for i in range(1, len(structure.atoms) + 1)})
    if len(unique_els) <= 1:
        return None
    if any(el not in PAULING_EN for el in unique_els):
        return None

    ordered = sorted(unique_els, key=lambda el: PAULING_EN[el])
    vals = [PAULING_EN[el] for el in ordered]
    gaps = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
    max_idx = int(np.argmax(gaps))
    if gaps[max_idx] < _EN_GAP_THRESHOLD:
        return None

    cations = set(ordered[: max_idx + 1])
    anions = set(ordered[max_idx + 1:])
    c_el = norm_symbol(structure.symbol(center))
    return anions if c_el in cations else cations


def _collect_candidates(structure, center: int, allowed: set[str] | None, dmax: float | None) -> list[Neighbour]:
    """Collect sorted non-self neighbour candidates up to an adaptive radius."""
    natom = len(structure.atoms)
    if not (1 <= center <= natom):
        raise ValueError(tr("中心原子编号超出 1..{0}: {1}", natom, center))

    targets = [
        b for b in range(1, natom + 1)
        if allowed is None or norm_symbol(structure.symbol(b)) in allowed
    ]
    if not targets:
        return []

    def gather(radius: float) -> list[Neighbour]:
        out: list[Neighbour] = []
        for b in targets:
            for R, dist in structure.images(center, b, radius):
                if b == center and R == (0, 0, 0):
                    continue
                if dist <= 1e-9:
                    continue
                out.append(Neighbour(b, tuple(int(x) for x in R), float(dist)))
        out.sort(key=lambda nb: (nb.distance, nb.atom, nb.R))
        return out

    if dmax is not None:
        return [nb for nb in gather(float(dmax)) if nb.distance <= float(dmax) + 1e-9]

    radius = 2.0
    cands: list[Neighbour] = []
    while radius <= 100.0:
        cands = gather(radius)
        if cands:
            break
        radius *= 2.0
    return cands


def find_coordination(structure, center: int, neighbours=None, tol: float = 0.25,
                      dmax: float | None = None) -> list[Neighbour]:
    """Find first-shell neighbours of ``center`` (1-based).

    By default bonds cations to anions using the largest gap on the Pauling electronegativity scale
    (falling back to all elements when the pair is ambiguous or missing). Sorted distances are cut at
    the largest gap within ``d_min * (1 + tol)`` (and ``dmax`` when given).
    """
    if tol < 0:
        raise ValueError(tr("tol 不能为负数: {0}", tol))
    allowed = _allowed_elements(structure, center, neighbours)
    cands = _collect_candidates(structure, center, allowed, dmax)
    if not cands:
        return []

    d_min = cands[0].distance
    hi = d_min * (1.0 + float(tol))
    if dmax is not None:
        hi = min(hi, float(dmax))

    # Ensure we also see at least one candidate outside `hi` when searching automatically.
    if dmax is None and cands[-1].distance <= hi + 1e-9:
        expanded = _collect_candidates(structure, center, allowed, max(hi * 1.6, hi + 2.0))
        if expanded:
            cands = expanded

    in_win = [nb for nb in cands if nb.distance <= hi + 1e-9]
    if not in_win:
        return []

    n_in = len(in_win)
    has_outer = len(cands) > n_in
    # Compare consecutive gaps starting from every atom inside the window (plus the boundary gap to outer).
    upper = n_in if has_outer else n_in - 1
    if upper <= 0:
        return in_win

    gaps = [cands[i + 1].distance - cands[i].distance for i in range(upper)]
    max_gap = max(gaps)
    if max_gap < 1e-3:
        return in_win
    if not has_outer and max_gap < 0.05:
        return in_win
    if not has_outer:
        # Isolated cluster with no atom beyond `hi`: keep the whole window rather than splitting small distortions.
        return in_win
    cut = int(np.argmax(gaps)) + 1
    return in_win[:cut]


def _pairwise_angles_deg(vectors) -> np.ndarray:
    """Sorted pairwise angles (degrees) between bond vectors radiating from the centre atom."""
    v = np.asarray(vectors, dtype=float)
    if v.ndim != 2 or v.shape[1] != 3 or v.shape[0] < 2:
        return np.array([], dtype=float)
    norms = np.linalg.norm(v, axis=1)
    if np.any(norms <= 1e-12):
        return np.array([], dtype=float)
    u = v / norms[:, None]
    dots = np.clip(u @ u.T, -1.0, 1.0)
    idx = np.triu_indices(u.shape[0], k=1)
    return np.sort(np.degrees(np.arccos(dots[idx])))


def polyhedron_name(n: int, vectors) -> str:
    """Classify coordination polyhedron from coordination number ``n`` and bond angles only.

    Returns the geometry label in the current language followed by ``(n)``, e.g. ``八面体 (6)``.
    """
    n = int(n)
    cands = _IDEAL_ANGLES.get(n)
    if not cands:
        return tr("其他 ({0})", n)
    ang = _pairwise_angles_deg(vectors)
    if ang.size != n * (n - 1) // 2:
        return tr("其他 ({0})", n)

    best_name = None
    best_rms = float("inf")
    for label, ideal, rms_tol in cands:
        rms = float(np.sqrt(np.mean((ang - ideal) ** 2)))
        max_dev = float(np.max(np.abs(ang - ideal)))
        if rms <= rms_tol and max_dev <= 35.0 and rms < best_rms:
            best_rms = rms
            best_name = label
    if best_name is None:
        return tr("其他 ({0})", n)
    return f"{tr(best_name)} ({n})"


def _bond_angle_variance(cn: int, vectors) -> float | None:
    """Robinson, Gibbs & Ribbe (Science 172, 567, 1971) bond-angle variance for octahedra/tetrahedra."""
    ang = _pairwise_angles_deg(vectors)
    if cn == 6 and ang.size == 15:
        cis = ang[:12]
        return float(np.sum((cis - 90.0) ** 2) / 11.0)
    if cn == 4 and ang.size == 6:
        return float(np.sum((ang - _TET_ANGLE_DEG) ** 2) / 5.0)
    return None


def _distortion_index(distances: list[float]) -> float | None:
    """Baur (Acta Cryst. B30, 1195, 1974) bond-length distortion index."""
    if not distances:
        return None
    d = np.asarray(distances, dtype=float)
    d_av = float(np.mean(d))
    if d_av <= 0.0:
        return None
    return float(np.mean(np.abs(d - d_av) / d_av))


def _canon_key(a: int, b: int, r_raw: tuple[int, int, int]) -> tuple[int, int, tuple[int, int, int]]:
    """Canonical undirected key so A(0)-B(R) and B(0)-A(-R) share one calculation."""
    r = tuple(int(x) for x in r_raw)
    if a < b:
        return (a, b, r)
    if a > b:
        return (b, a, (-r[0], -r[1], -r[2]))
    for x in r:
        if x != 0:
            return (a, b, r if x > 0 else (-r[0], -r[1], -r[2]))
    return (a, b, r)


def _aggregate_quantity(results: list, q: str, sign: float) -> tuple[
    float | None, float | None, dict[str, dict[str, float]] | None
]:
    if not results:
        return None, None, None
    keys: list[str] = []
    for r in results:
        d = r.integrals.get(q)
        if not d:
            return None, None, None
        for k in d:
            if k not in keys:
                keys.append(k)
    if "total" not in keys:
        return None, None, None

    per_spin: dict[str, dict[str, float]] = {}
    for k in keys:
        vals = [sign * float(r.integrals[q][k]) for r in results if k in r.integrals.get(q, {})]
        if vals:
            per_spin[k] = {"mean": float(np.mean(vals)), "sum": float(np.sum(vals))}
    return per_spin["total"]["mean"], per_spin["total"]["sum"], per_spin


def environments(session, elements=None, tol: float = 0.25) -> list[Environment]:
    """Compute coordination environments and bonded -ICOHP/ICOBI summaries for centre atoms.

    Computes all missing bonds through a single ``session.compute`` call and restores
    ``session.results`` (and associated session state) before returning.  Earlier results are not reused: they may
    belong to other settings.
    """
    if session.system is None:
        raise ValueError(tr("session 尚未加载体系数据"))
    st = session.system.structure
    if elements is None:
        el_filter = None
    elif isinstance(elements, str):
        el_filter = {norm_symbol(elements)}
    else:
        el_filter = {norm_symbol(e) for e in elements}

    centres = [
        i for i in range(1, len(st.atoms) + 1)
        if el_filter is None or norm_symbol(st.symbol(i)) in el_filter
    ]
    centre_nbs: dict[int, list[Neighbour]] = {i: find_coordination(st, i, tol=tol) for i in centres}

    old_results = session.results
    old_engine = session.engine
    old_notes = list(session.notes)
    old_eref = session.eref
    old_eref_note = session.eref_note

    # Unique bonds of all centres.
    needed: dict[tuple[int, int, tuple[int, int, int]], BondRequest] = {}
    for c, nbs in centre_nbs.items():
        for nb in nbs:
            ck = _canon_key(c, nb.atom, nb.R)
            if ck not in needed:
                needed[ck] = BondRequest(ck[0], ck[1], r=ck[2], mode="IMAGE")

    computed: dict[tuple[int, int, tuple[int, int, int]], object] = {}
    if needed:
        try:
            new_res = session.compute(list(needed.values()))
            for r in new_res:
                computed[_canon_key(r.bond.a, r.bond.b, r.bond.r_raw)] = r
        finally:
            session.results = old_results
            session.engine = old_engine
            session.notes = old_notes
            session.eref = old_eref
            session.eref_note = old_eref_note

    out: list[Environment] = []
    for c in centres:
        nbs = centre_nbs[c]
        el = st.symbol(c)
        cn = len(nbs)
        notes: list[str] = []
        if cn == 0:
            out.append(Environment(
                element=el, index=c, name=tr("其他 (0)"), cn=0,
                notes=[tr("未找到第一配位壳层近邻")],
            ))
            continue

        vecs = [st.bond_vector(c, nb.atom, nb.R) for nb in nbs]
        dists = [nb.distance for nb in nbs]
        name = polyhedron_name(cn, vecs)
        # defined for octahedra and tetrahedra only
        d_var = _bond_angle_variance(cn, vecs) if name in (tr("八面体 (6)"), tr("四面体 (4)")) else None

        d_idx = _distortion_index(dists)

        valid_res, valid_vec = [], []
        skipped = 0
        for nb, v in zip(nbs, vecs):
            r = computed.get(_canon_key(c, nb.atom, nb.R))
            if r is None or r.status in ("aliased", "nonperiodic"):
                skipped += 1
            else:
                valid_res.append(r)
                valid_vec.append(v)
        if skipped:
            notes.append(tr("{0} 根配位键因 k 网格混叠或非周期未参与积分统计", skipped))

        micohp_mean, micohp_sum, micohp_spin = _aggregate_quantity(valid_res, "cohp", -1.0)
        icobi_mean, icobi_sum, icobi_spin = _aggregate_quantity(valid_res, "cobi", 1.0)
        eff = asym = anti = None
        if micohp_mean is not None:
            strengths = [-r.integrals["cohp"]["total"] for r in valid_res]
            eff = effective_coordination(strengths).value
            asym = asymmetry_index(valid_vec, strengths)
            shares = [antibonding_fraction(session, r).total for r in valid_res]
            anti = float(np.mean(shares)) if shares and None not in shares else None
        if micohp_mean is None:
            notes.append(tr("无法计算 -ICOHP（缺少 KS/COHP 结果）"))
        if icobi_mean is None:
            notes.append(tr("无法计算 ICOBI（缺少重叠矩阵/COBI 结果）"))

        out.append(Environment(
            element=el,
            index=c,
            name=name,
            cn=cn,
            dist_mean=float(np.mean(dists)),
            dist_min=float(np.min(dists)),
            dist_max=float(np.max(dists)),
            minus_icohp_mean=micohp_mean,
            minus_icohp_sum=micohp_sum,
            minus_icohp_per_spin=micohp_spin,
            icobi_mean=icobi_mean,
            icobi_sum=icobi_sum,
            icobi_per_spin=icobi_spin,
            effective_cn=eff,
            asymmetry=asym,
            antibonding=anti,
            angle_variance=d_var,
            distortion_index=d_idx,
            neighbours=nbs,
            notes=notes,
        ))
    return out
