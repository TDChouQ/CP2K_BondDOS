"""Plain-language summary of the results and a methods paragraph (Chinese and English).

Every number comes from the session, i.e. it is also in the bond table or the report; settings of the CP2K run are
read from its input and output files, and what is not found there appears as 【请填写：…】.
"""
from __future__ import annotations

import re

import numpy as np

from .bonding import QLABEL
from .cp2k_input import read_calculation
from .i18n import N_, language, tr

SPLIT = 0.05                 # Å; bonds of one element pair further apart than this belong to different shells
GAUGE_ZH = {"ecov": N_("共价键能规范（ECOV）"), "eref": N_("以能量零点为参考的规范（EREF）"), "raw": N_("原始 COHP（RAW）")}
REFS = {
    "COHP": "R. Dronskowski, P. E. Blöchl, J. Phys. Chem. 97, 8617 (1993)",
    "COOP": "T. Hughbanks, R. Hoffmann, J. Am. Chem. Soc. 105, 3528 (1983)",
    "COBI": "P. C. Müller et al., J. Phys. Chem. C 125, 7959 (2021)",
    "IAO": "G. Knizia, J. Chem. Theory Comput. 9, 4834 (2013)",
    "CP2K": "T. D. Kühne et al., J. Chem. Phys. 152, 194103 (2020)",
}


def bond_groups(session):
    """Bonds grouped by element pair and length: [{pair, length, n, minus_icohp, icobi, ...}], strongest first."""
    st = session.system.structure
    pairs = {}
    for r in session.results:
        if r.status in ("aliased", "nonperiodic"):
            continue
        key = ("–".join(sorted((st.symbol(r.bond.a), st.symbol(r.bond.b)))), r.bond.mode)
        pairs.setdefault(key, []).append(r)
    out = []
    for (pair, mode), rs in pairs.items():
        rs.sort(key=lambda r: r.bond.length)
        shells = [[rs[0]]]
        for r in rs[1:]:
            if r.bond.length - shells[-1][-1].bond.length > SPLIT:
                shells.append([])
            shells[-1].append(r)
        for sh in shells:
            g = {"pair": pair, "mode": mode, "n": len(sh), "length": float(np.mean([r.bond.length for r in sh]))}
            for q, sign, name in (("cohp", -1, "minus_icohp"), ("cobi", 1, "icobi")):
                v = [sign * r.integrals[q]["total"] for r in sh if q in r.integrals]
                g[name] = float(np.mean(v)) if v else None
                g[name + "_min"], g[name + "_max"] = (float(min(v)), float(max(v))) if v else (None, None)
            out.append(g)
    out.sort(key=lambda g: -(g["minus_icohp"] if g["minus_icohp"] is not None else (g["icobi"] or 0.0)))
    return out


def _describe(g):
    parts = [tr("{0}（{1:.2f} Å，{2} 根）", g['pair'], g['length'], g['n'])]
    if g["minus_icohp"] is not None:
        parts.append(f"−ICOHP {g['minus_icohp']:.2f} eV")
    if g["icobi"] is not None:
        parts.append(f"ICOBI {g['icobi']:.2f}")
    return " ".join(parts[:1]) + tr("：") + tr("，").join(parts[1:]) if len(parts) > 1 else parts[0]


def _basis_zh(session):
    s = session.settings
    if s.basis == "minimal":
        return tr("最小基组（IAO 投影）")
    if s.basis == "lowdin":
        return tr("Löwdin 正交基")
    return tr("CP2K 原子轨道基组，") + tr(GAUGE_ZH[session.engine.gauge if session.engine else s.cohp_gauge])


def _formula(info):
    return re.sub(r"(?<=[A-Za-z])1(?![0-9])", "", info["formula"]).replace(" ", "")


def summary_text(session, max_groups: int = 6) -> str:
    """A few plain sentences about the computed bonds."""
    if session.system is None:
        raise ValueError(tr("还没有加载数据"))
    sysm, info = session.system, session.summary()
    formula = _formula(info)
    kind = tr("Γ 点计算") if info["is_gamma_only"] else tr("k 网格 {0}", info['mesh'])
    out = [tr("体系 {0}（{1}，{2}）。成键分析用{3}。", formula, kind, tr('自旋极化') if sysm.ns == 2 else tr('不考虑自旋极化'), _basis_zh(session))]
    failed = [c for c in sysm.checks if not c.ok]
    if failed:
        out.append(tr("数据检查没有全部通过（") + tr("、").join(c.name for c in failed) + tr("），下面的数值先不要用，请先排查。"))
    groups = bond_groups(session)
    if not groups:
        out.append(tr("还没有可以统计的键。"))
        return "\n".join(out)
    shown = groups[:max_groups]
    out.append(tr("按键的强弱从大到小：") + tr("；").join(_describe(g) for g in shown) + tr("。")
               + (tr("另有 {0} 组较弱的键没有列出。", len(groups) - len(shown)) if len(groups) > len(shown) else ""))
    with_c = [g for g in groups if g["minus_icohp"] is not None]
    if len(with_c) > 1 and with_c[0]["pair"] != with_c[-1]["pair"] and with_c[-1]["minus_icohp"] > 0:
        a, b = with_c[0], with_c[-1]
        out.append(tr("按 −ICOHP 看，{0} 最强，{1} 最弱。", a['pair'], b['pair']))
    spread = [g for g in shown if g["minus_icohp"] is not None and g["n"] > 1
              and g["minus_icohp_max"] - g["minus_icohp_min"] > max(0.05, 0.1 * abs(g["minus_icohp"]))]
    if spread:
        out.append(tr("同一组里的键并不一样强：") + tr("；").join(
            tr("{0}（{1:.2f} Å）的 −ICOHP 从 {2:.2f} 到 {3:.2f} eV", g['pair'], g['length'], g['minus_icohp_min'], g['minus_icohp_max'])
            for g in spread) + tr("。"))
    anti = [g for g in shown if g["minus_icohp"] is not None and g["minus_icohp"] < -0.05]
    if anti:
        out.append(tr("−ICOHP 为负，总体上是反键：") + tr("、").join(tr("{0}（{1:.2f} Å）", g['pair'], g['length']) for g in anti) + tr("。"))
    odd = [g for g in shown if None not in (g["icobi"], g["minus_icohp"]) and abs(g["icobi"]) < 0.05
           and abs(g["minus_icohp"]) > 0.5]
    if odd:
        out.append(tr("ICOBI 接近 0 而 −ICOHP 较大，两者不一致，解释时要谨慎：") +
                   tr("、").join(tr("{0}（{1:.2f} Å）", g['pair'], g['length']) for g in odd) + tr("。"))
    m = session.minimal_info
    if m:
        out.append(tr("最小基组漏掉了 {0:.1f}% 的电子", m['spilling'] * 100) +
                   (tr("，偏大，COHP 和 COBI 只能作参考。") if m["spilling"] > 0.05 else tr("，可以接受。")))
    skipped = sum(r.status in ("aliased", "nonperiodic") for r in session.results)
    if skipped:
        out.append(tr("有 {0} 根键没有算（k 点太少或不是周期方向），没有计入上面的统计。", skipped))
    if with_c:
        out.append(tr("这里的 −ICOHP 是两个方向之和，除以 2 才能和 LOBSTER 或文献里的数值比较；ICOBI 可以直接比较。"))
    return "\n".join(out)


def _ask(zh):
    return f"【请填写：{zh}】"


def _fill(en):
    return f"[fill in: {en}]"


def _by_element(d):
    """{'Mn': ['X-q15'], 'O': ['X-q6']} -> 'X-q15 (Mn), X-q6 (O)'"""
    return ", ".join(f"{'/'.join(v)} ({k})" for k, v in sorted(d.items()))


def _folder(session):
    inp = session.inputs or {}
    return inp.get("gamma_dir") or (re.sub(r"[^\\/]*$", "", str(inp["mokp"])) if inp.get("mokp") else None)


def method_text(session) -> str:
    """One Chinese and one English methods paragraph plus the references; only the English one in English."""
    if session.system is None:
        raise ValueError(tr("还没有加载数据"))
    from . import __version__
    folder = _folder(session)
    c = read_calculation(folder or ".") if folder is not None else read_calculation("/nonexistent")
    s, sysm, info = session.settings, session.system, session.summary()
    qs = [QLABEL[q] for q in (session.engine.quantities if session.engine else ())] or ["COHP", "COOP", "COBI"]
    gamma = info["is_gamma_only"]
    basis, pot = _by_element(c["basis"]), _by_element(c["potential"])
    cut = f"{c['cutoff_Ry']:g} Ry" if c["cutoff_Ry"] else None
    u = ", ".join(f"{k} {v}" for k, v in sorted(c["plus_u"].items()))
    cited = [f"{q} [{i}]" for i, q in enumerate(qs, 2)]
    both = " 和 ".join("I" + q for q in qs if q in ("COHP", "COOP"))
    fwhm = f"{s.fwhm:g} eV"
    shape = {"gaussian": ("高斯", "Gaussian"), "lorentzian": ("洛伦兹", "Lorentzian")}.get(s.shape, (s.shape, s.shape))
    smear = c["smearing_K"]
    zh = [
        f"电子结构用 CP2K（版本 {c['version'] or _ask('CP2K 版本')}）[1] 计算，交换关联泛函为 {c['functional'] or _ask('泛函')}"
        + (f"，色散校正为 {c['vdw']}" if c["vdw"] else "") + (f"，DFT+U 的 U−J 取 {u}" if u else "")
        + f"，基组为 {basis or _ask('基组')}，赝势为 {pot or _ask('赝势')}，平面波截断能为 {cut or _ask('截断能')}，"
        + f"SCF 收敛标准为 {c['eps_scf'] or _ask('SCF 收敛标准')}。"
        + ("布里渊区只取 Γ 点" if gamma else f"布里渊区取 {info['mesh']} 的 k 网格")
        + (f"，Fermi-Dirac 展宽的电子温度为 {smear:g} K" if smear else "") + "。",
        f"{'、'.join(cited)} 由 CP2K BondDOS {__version__} 根据 CP2K 输出的哈密顿矩阵、重叠矩阵和轨道系数计算。",
    ]
    en = [
        f"Electronic-structure calculations were performed with CP2K (version {c['version'] or _fill('CP2K version')}) [1] "
        f"using the {c['functional'] or _fill('functional')} functional"
        + (f" with the {c['vdw']} dispersion correction" if c["vdw"] else "") + (f" and DFT+U (U−J: {u})" if u else "")
        + f", the basis sets {basis or _fill('basis sets')}, the pseudopotentials {pot or _fill('pseudopotentials')}, "
        f"a plane-wave cutoff of {cut or _fill('cutoff')} and an SCF convergence threshold of "
        f"{c['eps_scf'] or _fill('SCF threshold')}. "
        + ("Only the Γ point was used" if gamma else f"The Brillouin zone was sampled with a {info['mesh']} k-point mesh")
        + (f" and Fermi-Dirac smearing at {smear:g} K" if smear else "") + ".",
        f"{' and '.join(', '.join(cited).rsplit(', ', 1))} were evaluated with CP2K BondDOS {__version__} from the Hamiltonian and overlap matrices and the "
        f"orbital coefficients written by CP2K.",
    ]
    refs = [REFS["CP2K"]] + [REFS[q] for q in qs]
    if s.basis == "minimal":
        refs.append(REFS["IAO"])
        spill = session.minimal_info["spilling"] * 100 if session.minimal_info else None
        zh.append(f"占据态先投影到由 SZV-MOLOPT 轨道构成的内禀原子轨道（IAO）[{len(refs)}] 上"
                  + (f"，参考轨道漏掉的电子占 {spill:.2f}%" if spill is not None else "") + "。")
        en.append(f"The occupied states were represented by intrinsic atomic orbitals [{len(refs)}] built from the SZV-MOLOPT "
                  "functions" + (f"; the reference orbitals miss {spill:.2f}% of the electrons" if spill is not None else "") + ".")
    elif s.basis == "lowdin":
        zh.append("矩阵元用 Löwdin 正交化的基函数计算。")
        en.append("Matrix elements were evaluated with Löwdin-orthogonalised basis functions.")
    else:
        g = session.engine.gauge if session.engine else s.cohp_gauge
        zh.append(f"矩阵元直接用 CP2K 的原子轨道基函数计算，COHP 采用{GAUGE_ZH[g]}。")
        en.append("Matrix elements were evaluated in the CP2K atomic-orbital basis"
                  + {"ecov": "; the COHP is given in the covalent bond energy form, which does not depend on the zero of the "
                             "potential", "eref": "; energies in the COHP are relative to the energy zero", "raw": ""}[g] + ".")
    how = "Γ 点" if gamma else "所有 k 点"
    zh.append(f"积分值由{how}的占据态直接求和，与展宽无关；曲线用半高宽 {fwhm} 的{shape[0]}函数展宽。"
              + (f"{both} 为 A→B 与 B→A 两个方向之和，是 LOBSTER 定义的 2 倍。" if both else ""))
    en.append(f"Integrated values are sums over the occupied states and do not depend on the broadening; curves were "
              f"broadened with a {shape[1]} function (FWHM {fwhm})."
              + (f" Both directions (A→B and B→A) are included in {both.replace(' 和 ', ' and ')}, i.e. twice the LOBSTER definition."
                 if both else ""))
    head = "".join(zh) + "\n\n" + " ".join(en) + "\n\n参考文献 / References\n"
    if language() == "en":
        head = " ".join(en) + "\n\nReferences\n"
    return (head
            + "\n".join(f"[{i}] {r}" for i, r in enumerate(refs, 1)))
