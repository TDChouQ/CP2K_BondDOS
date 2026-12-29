"""Bonding and electronic-structure descriptors (pure NumPy)."""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .i18n import tr
from .population import state_weights
from .spectra import curve_descriptors, stick_descriptors
from .structure import is_metal, norm_symbol


@dataclass
class PDCenterResult:
    """Anion p and metal d band centres from raw (unbroadened) state weights (eV rel. to eref)."""

    anion: str
    metals: list[str]
    window: tuple[float, float]
    method: str
    anion_p_center: dict[str, float | None] = field(default_factory=dict)
    metal_d_centers: dict[str, dict[str, float | None]] = field(default_factory=dict)
    diff: dict[str, dict[str, float | None]] = field(default_factory=dict)  # metal_d - anion_p
    notes: list[str] = field(default_factory=list)


@dataclass
class AntibondingFraction:
    """Share of occupied states' COHP contributions that are positive (antibonding)."""

    total: float | None
    per_spin: dict[str, float | None] = field(default_factory=dict)
    reason: str | None = None


@dataclass
class EffectiveCoordination:
    """ICOHP-weighted effective coordination number."""

    value: float | None
    n_bonds: int
    formula: str = "(sum I_i)^2 / sum(I_i^2)"
    reason: str | None = None
    notes: list[str] = field(default_factory=list)


def band_center(energy, dos, emin: float | None = None, emax: float | None = None) -> float | None:
    """First moment of a DOS curve inside [emin, emax]; returns None if the integral vanishes."""
    desc = curve_descriptors(energy, dos, emin=emin, emax=emax)
    if not math.isfinite(desc.center):
        return None
    return float(desc.center)


def _stick_center(energies: np.ndarray, weights: np.ndarray, emin: float, emax: float) -> float | None:
    desc = stick_descriptors(energies, weights, emin=emin, emax=emax)
    if not math.isfinite(desc.center):
        return None
    return float(desc.center)


def _ao_indices_for(system, element: str, l_target: int) -> np.ndarray:
    target = norm_symbol(element)
    idx = []
    for a in system.d.atoms:
        if norm_symbol(a.element) != target:
            continue
        aos = system.atom_aos(a.index)
        idx.extend(int(mu) for mu in aos if int(system.d.ao_l[mu]) == l_target)
    return np.array(idx, dtype=int)


def pd_centers(session, metals=None, anion: str = "O",
               window: tuple[float, float] = (-10.0, 0.0), method: str = "mulliken") -> PDCenterResult:
    """Compute anion p and metal d band centres from raw (unbroadened) state weights.

    Energies are relative to ``session.eref``. Difference is defined as ``metal_d - anion_p``.
    """
    sysm = session.system
    if sysm is None:
        raise ValueError(tr("session 尚未加载体系数据"))
    emin, emax = float(window[0]), float(window[1])
    if emax <= emin:
        raise ValueError(tr("能量窗口上限 ({0}) 必须大于下限 ({1})", emax, emin))

    unique_els = list(dict.fromkeys(norm_symbol(a.element) for a in sysm.d.atoms))
    if metals is None:
        metal_list = [el for el in unique_els if is_metal(el)]
    elif isinstance(metals, str):
        metal_list = [norm_symbol(metals)]
    else:
        metal_list = [norm_symbol(el) for el in metals]

    an_sym = norm_symbol(anion)
    res = PDCenterResult(anion=an_sym, metals=metal_list, window=(emin, emax), method=method)

    if not sysm.has_S:
        res.notes.append(tr("缺少重叠矩阵 S(k)，无法计算原始态权重与能带中心"))
        return res

    spin_names = {0: "up", 1: "down"} if sysm.ns == 2 else {0: "total"}
    an_idx = _ao_indices_for(sysm, an_sym, 1)
    if an_idx.size == 0:
        res.notes.append(tr("体系中未找到 {0} 元素的 p 轨道", an_sym))

    metal_idx = {}
    for m in metal_list:
        idx = _ao_indices_for(sysm, m, 2)
        metal_idx[m] = idx
        if idx.size == 0:
            res.notes.append(tr("体系中未找到 {0} 元素的 d 轨道", m))

    # Collect unbroadened (E - E_ref, weight) sticks once per spin channel.
    e_by_spin: dict[int, np.ndarray] = {}
    an_w_by_spin: dict[int, np.ndarray] = {}
    m_w_by_spin: dict[str, dict[int, np.ndarray]] = {m: {} for m in metal_list}

    for s in range(sysm.ns):
        es, an_ws = [], []
        m_ws = {m: [] for m in metal_list}
        for k in range(sysm.nk):
            W = state_weights(sysm, k, s, method)
            fac = sysm.g * sysm.wts[k]
            es.append(sysm.eps_ev(k, s) - session.eref)
            if an_idx.size:
                an_ws.append(fac * W[an_idx].sum(axis=0))
            for m, idx in metal_idx.items():
                if idx.size:
                    m_ws[m].append(fac * W[idx].sum(axis=0))
        e_by_spin[s] = np.concatenate(es)
        if an_idx.size:
            an_w_by_spin[s] = np.concatenate(an_ws)
        for m in metal_list:
            if metal_idx[m].size:
                m_w_by_spin[m][s] = np.concatenate(m_ws[m])

    # Anion p centres
    if an_idx.size:
        for s in range(sysm.ns):
            val = _stick_center(e_by_spin[s], an_w_by_spin[s], emin, emax)
            res.anion_p_center[spin_names[s]] = val
        if sysm.ns == 2:
            e_all = np.concatenate([e_by_spin[0], e_by_spin[1]])
            w_all = np.concatenate([an_w_by_spin[0], an_w_by_spin[1]])
            res.anion_p_center["total"] = _stick_center(e_all, w_all, emin, emax)
        if res.anion_p_center.get("total") is None:
            res.notes.append(tr("窗口 [{0}, {1}] eV 内 {2} p 态权重之和为 0", emin, emax, an_sym))
    else:
        for key in (list(spin_names.values()) + (["total"] if sysm.ns == 2 else [])):
            res.anion_p_center[key] = None

    # Metal d centres and (metal_d - anion_p) differences
    all_keys = list(spin_names.values()) + (["total"] if sysm.ns == 2 else [])
    for m in metal_list:
        res.metal_d_centers[m] = {}
        res.diff[m] = {}
        if metal_idx[m].size == 0:
            for key in all_keys:
                res.metal_d_centers[m][key] = None
                res.diff[m][key] = None
            continue
        for s in range(sysm.ns):
            key = spin_names[s]
            val = _stick_center(e_by_spin[s], m_w_by_spin[m][s], emin, emax)
            res.metal_d_centers[m][key] = val
            p_val = res.anion_p_center.get(key)
            res.diff[m][key] = (val - p_val) if (val is not None and p_val is not None) else None
        if sysm.ns == 2:
            e_all = np.concatenate([e_by_spin[0], e_by_spin[1]])
            w_all = np.concatenate([m_w_by_spin[m][0], m_w_by_spin[m][1]])
            val = _stick_center(e_all, w_all, emin, emax)
            res.metal_d_centers[m]["total"] = val
            p_val = res.anion_p_center.get("total")
            res.diff[m]["total"] = (val - p_val) if (val is not None and p_val is not None) else None
        if res.metal_d_centers[m].get("total") is None:
            res.notes.append(tr("窗口 [{0}, {1}] eV 内 {2} d 态权重之和为 0", emin, emax, m))

    return res


def antibonding_fraction(session, result) -> AntibondingFraction:
    """Fraction of occupied states' COHP magnitude with positive (antibonding) sign.

    Computed exactly from ``result.values["cohp"]`` without broadening:
    ``sum(w * f * v for v > 0) / sum(w * f * |v|)``.
    """
    sysm = session.system
    if sysm is None:
        return AntibondingFraction(None, reason=tr("session 尚未加载体系数据"))
    if result.status in ("aliased", "nonperiodic"):
        return AntibondingFraction(None, reason=tr("该键因 k 网格混叠或非周期未计算"))
    cohp_vals = result.values.get("cohp")
    if not cohp_vals:
        return AntibondingFraction(None, reason=tr("该键结果不包含 COHP 逐态数据"))

    spin_names = {0: "up", 1: "down"} if sysm.ns == 2 else {0: "total"}
    per_spin: dict[str, float | None] = {}
    pos_tot = 0.0
    den_tot = 0.0
    for s, v in cohp_vals.items():
        occ = np.array([sysm.occ(k, s) for k in range(sysm.nk)], dtype=float)
        wf = sysm.wts[:, None] * occ
        va = np.asarray(v, dtype=float)
        pos = float(np.sum(wf * np.where(va > 0.0, va, 0.0)))
        den = float(np.sum(wf * np.abs(va)))
        per_spin[spin_names[s]] = (pos / den) if den > 0.0 else None
        pos_tot += pos
        den_tot += den

    if den_tot <= 0.0:
        return AntibondingFraction(None, per_spin=per_spin, reason=tr("占据态的 COHP 绝对贡献之和为 0"))
    return AntibondingFraction(total=pos_tot / den_tot, per_spin=per_spin)


def effective_coordination(values, distances=None) -> EffectiveCoordination:
    """Effective coordination number of one atom from the bond strengths: ``(sum I_i)^2 / sum(I_i^2)``.

    ``n`` equal bonds give ``n``, one dominant bond gives nearly ``1``.  It is the per-atom form of the effective
    interaction number of LobsterPy (Naik et al., arXiv:2602.12109, eq. S4), and does not depend on whether the
    ICOHP counts one or both directions.
    """
    vals = np.asarray(list(values), dtype=float)
    notes: list[str] = []
    if distances is not None:
        dists = np.asarray(list(distances), dtype=float)
        if dists.size != vals.size:
            raise ValueError(tr("values 与 distances 长度不一致"))
    finite = np.isfinite(vals)
    if not np.all(finite):
        notes.append(tr("已忽略 {0} 个非有限值", int(np.sum(~finite))))
        vals = vals[finite]
    if vals.size == 0:
        return EffectiveCoordination(None, 0, reason=tr("没有有效的键强度数值"), notes=notes)
    s1 = float(np.sum(vals))
    s2 = float(np.sum(vals * vals))
    if s2 <= 0.0:
        return EffectiveCoordination(None, int(vals.size), reason=tr("键强度平方和为 0，无法计算有效配位数"), notes=notes)
    if np.any(vals > 0.0) and np.any(vals < 0.0):
        notes.append(tr("输入值同时包含正负号，直接按 (sum I_i)^2 / sum(I_i^2) 计算可能偏小"))
    return EffectiveCoordination(value=(s1 * s1) / s2, n_bonds=int(vals.size), notes=notes)


def asymmetry_index(vectors, strengths) -> float | None:
    """Asymmetry of the bonds of one atom, ``|sum_i w_i e_i| / |sum_i w_i|`` (0 symmetric .. 1 one-sided).

    ``e_i``: unit vectors along the bonds, ``w_i``: bond strengths (-ICOHP or ICOBI).  This is the asymmetry index
    ``|(1/n) sum_i w_i e_i|`` of Belli et al., npj Comput. Mater. (2026), 10.1038/s41524-026-01973-7, divided by the
    mean bond strength, which makes it dimensionless.
    """
    vecs = np.asarray(vectors, dtype=float)
    w = np.asarray(strengths, dtype=float)
    if vecs.size == 0 and w.size == 0:
        return None
    if vecs.ndim != 2 or vecs.shape[1] != 3:
        raise ValueError(tr("vectors 形状必须为 (n, 3)"))
    if w.ndim != 1 or w.size != vecs.shape[0]:
        raise ValueError(tr("strengths 必须是一维数组且与 vectors 长度一致"))
    if w.size == 0:
        return None
    norms = np.linalg.norm(vecs, axis=1)
    if np.any(norms <= 1e-12):
        return None
    denom = float(np.sum(w))
    if abs(denom) <= 1e-15:
        return None
    unit = vecs / norms[:, None]
    resultant = np.sum(w[:, None] * unit, axis=0)
    return float(np.linalg.norm(resultant) / abs(denom))
