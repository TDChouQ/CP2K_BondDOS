"""Side-by-side comparison of several CP2K BondDOS calculations."""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from .api import (
    _check_elements,
    _gamma_convert_auto_to_pair,
    _load_session,
    _suggest_distance_range,
    resolve_input,
    sanitize_json,
)
from .cp2k_input import read_calculation
from .i18n import tr
from .plotting import GRID, INK, PlotStyle, apply_rc, color
from .session import SessionSettings


@dataclass
class CaseBond:
    """Lightweight summary of one bond (matrices freed)."""

    label: str
    pair: str
    a: int
    b: int
    length: float
    status: str
    minus_icohp: float | None = None
    icoop: float | None = None
    icobi: float | None = None


@dataclass
class Case:
    """Compact metadata and bond integrals kept for cross-case comparison."""

    label: str
    path: str
    mode: str
    basis: str
    cohp_gauge: str
    mesh: tuple[int, int, int]
    periodic: tuple[bool, bool, bool]
    k_spacing_inv_A: tuple[float | None, float | None, float | None]
    nspins: int
    ao_per_element: dict[str, int]
    calculation: dict[str, Any] = field(default_factory=dict)      # cp2k_input.read_calculation
    dmin: float = 0.0
    dmax: float = 0.0
    minimal: dict[str, Any] | None = None
    bonds: list[CaseBond] = field(default_factory=list)
    skipped_bonds: int = 0
    notes: list[str] = field(default_factory=list)


@dataclass
class StatSummary:
    mean: float | None = None
    min: float | None = None
    max: float | None = None

    def to_dict(self) -> dict[str, float | None]:
        return {"mean": self.mean, "min": self.min, "max": self.max}


@dataclass
class ShellCaseData:
    label: str
    n_bonds: int
    length: StatSummary
    minus_icohp: StatSummary
    icoop: StatSummary
    icobi: StatSummary
    diff: dict[str, float | None] = field(default_factory=dict)


@dataclass
class ShellRow:
    pair: str
    shell: int
    cases: list[ShellCaseData]


@dataclass
class Comparison:
    """Grouped comparison table, methodological warnings, exporters, and plot helper."""

    case_labels: list[str]
    rows: list[ShellRow]
    warnings: list[str] = field(default_factory=list)
    bin_width: float = 0.05
    cases: list[Case] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        payload = {
            "bin_width_A": self.bin_width,
            "cases": [
                {"label": c.label, "path": c.path, "mode": c.mode, "basis": c.basis, "cohp_gauge": c.cohp_gauge,
                 "mesh": list(c.mesh), "nspins": c.nspins, "ao_per_element": c.ao_per_element,
                 "distance_range_A": [c.dmin, c.dmax], "n_bonds": len(c.bonds), "skipped_bonds": c.skipped_bonds,
                 "calculation": c.calculation, "minimal_basis": c.minimal, "notes": c.notes}
                for c in self.cases
            ],
            "warnings": list(self.warnings),
            "rows": [
                {
                    "pair": row.pair,
                    "shell": row.shell,
                    "cases": [
                        {
                            "label": cd.label,
                            "n_bonds": cd.n_bonds,
                            "length_A": cd.length.to_dict(),
                            "minus_ICOHP_eV": cd.minus_icohp.to_dict(),
                            "ICOOP_e": cd.icoop.to_dict(),
                            "ICOBI": cd.icobi.to_dict(),
                            "diff_from_first": dict(cd.diff),
                        }
                        for cd in row.cases
                    ],
                }
                for row in self.rows
            ],
        }
        return sanitize_json(payload)

    def write_table(self, path) -> Path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        head = [
            "pair", "shell", "case", "n_bonds",
            "length_mean_A", "length_min_A", "length_max_A",
            "minus_ICOHP_mean_eV", "minus_ICOHP_min_eV", "minus_ICOHP_max_eV",
            "ICOOP_mean_e", "ICOOP_min_e", "ICOOP_max_e",
            "ICOBI_mean", "ICOBI_min", "ICOBI_max",
            "diff_length_A", "diff_minus_ICOHP_eV", "diff_ICOOP_e", "diff_ICOBI",
        ]

        def fmt(v: float | None) -> str:
            if v is None or not math.isfinite(float(v)):
                return ""
            return f"{float(v):.6f}"

        with open(p, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(head)
            for row in self.rows:
                for cd in row.cases:
                    w.writerow([
                        row.pair, row.shell, cd.label, cd.n_bonds,
                        fmt(cd.length.mean), fmt(cd.length.min), fmt(cd.length.max),
                        fmt(cd.minus_icohp.mean), fmt(cd.minus_icohp.min), fmt(cd.minus_icohp.max),
                        fmt(cd.icoop.mean), fmt(cd.icoop.min), fmt(cd.icoop.max),
                        fmt(cd.icobi.mean), fmt(cd.icobi.min), fmt(cd.icobi.max),
                        fmt(cd.diff.get("length")), fmt(cd.diff.get("minus_icohp")),
                        fmt(cd.diff.get("icoop")), fmt(cd.diff.get("icobi")),
                    ])
        return p

    def plot(self, quantity: str = "minus_icohp", figsize: tuple[float, float] | None = None,
             title: str | None = None):
        """Grouped bar chart on a new matplotlib Figure (no pyplot)."""
        from matplotlib.figure import Figure
        apply_rc()
        fig = Figure(figsize=figsize or (max(6.4, 1.5 * max(1, len(self.rows)) + 1.8), 4.6))
        self.draw(fig, quantity, PlotStyle(title=title or ""))
        return fig

    def draw(self, fig, quantity: str = "minus_icohp", style: PlotStyle | None = None):
        """Draw the bars into ``fig``; whiskers show the range inside a group of bonds."""
        style = style or PlotStyle()
        qkey = quantity.lower().replace("-", "minus_")
        if qkey in ("minus_icohp", "icohp"):
            attr, ylabel = "minus_icohp", "−ICOHP (eV)"
        elif qkey == "icoop":
            attr, ylabel = "icoop", "ICOOP (e)"
        elif qkey == "icobi":
            attr, ylabel = "icobi", "ICOBI"
        elif qkey in ("length", "distance"):
            attr, ylabel = "length", tr("键长 (Å)")
        else:
            raise ValueError(tr("未知的比较量: {0!r}（可选 minus_icohp | icoop | icobi | length）", quantity))

        nc = max(1, len(self.case_labels))
        fs = style.font_size
        ax = fig.add_subplot(111)
        ax.tick_params(direction="in", top=True, right=True, colors=INK, labelsize=fs)
        for sp in ax.spines.values():
            sp.set_color("#555555")
            sp.set_linewidth(0.9)
        if style.grid:
            ax.grid(True, axis="y", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)

        x = np.arange(len(self.rows), dtype=float)
        width = min(0.8 / nc, 0.34)
        # bars of a group are centred on its tick, also when a case does not have this bond
        for ci, clab in enumerate(self.case_labels):
            pos, means, lo_err, hi_err = [], [], [], []
            for ri, row in enumerate(self.rows):
                have = [i for i, c in enumerate(row.cases) if getattr(c, attr).mean is not None]
                if ci not in have:
                    continue
                st: StatSummary = getattr(row.cases[ci], attr)
                pos.append(x[ri] + (have.index(ci) - 0.5 * (len(have) - 1)) * width)
                means.append(st.mean)
                lo_err.append(max(0.0, st.mean - st.min))
                hi_err.append(max(0.0, st.max - st.mean))
            bars = ax.bar(pos, means, width=width * 0.92, color=color(ci), label=clab)
            for b, m, lo, hi in zip(bars, means, lo_err, hi_err):
                if lo + hi > 1e-3 * max(1.0, abs(m)):               # spread inside the group
                    ax.errorbar(b.get_x() + b.get_width() / 2, m, yerr=[[lo], [hi]], capsize=3, ecolor=INK,
                                elinewidth=1.0, capthick=1.0)
        xlabels = []
        for r in self.rows:
            d = [c.length.mean for c in r.cases if c.length.mean is not None]
            xlabels.append(r.pair + (f"\n{min(d):.2f} Å" if max(d) - min(d) < 0.005 else f"\n{min(d):.2f}–{max(d):.2f} Å"))

        if self.rows:
            ax.set_xticks(x)
            ax.set_xticklabels(xlabels)
        ax.axhline(0.0, color="#888888", linewidth=0.7)
        ax.set_ylabel(ylabel, color=INK, fontsize=fs + 1)
        ax.set_ylim(style.ymin, style.ymax)
        if style.title:
            ax.set_title(style.title, color=INK, fontsize=fs + 1)
        if nc >= 2 and self.rows:
            if style.legend:
                ax.legend(frameon=False, loc="best", fontsize=fs)
            ax.set_xlim(-0.6, len(self.rows) - 0.4)
        fig.tight_layout()


def _k_spacing(cell: np.ndarray, mesh: tuple[int, int, int],
               periodic: tuple[bool, bool, bool]) -> tuple[float | None, float | None, float | None]:
    """Reciprocal-space k spacing |b_i| / N_i in 1/Å (includes 2π factor) for periodic axes."""
    try:
        inv = np.linalg.inv(np.asarray(cell, dtype=float))
    except np.linalg.LinAlgError:
        return (None, None, None)
    out: list[float | None] = []
    for ax in range(3):
        if not periodic[ax] or mesh[ax] <= 0:
            out.append(None)
        else:
            b_norm = 2.0 * math.pi * float(np.linalg.norm(inv[:, ax]))
            out.append(b_norm / float(mesh[ax]))
    return (out[0], out[1], out[2])


def load_case(path: str | Path, label: str | None = None, dmin: float | None = None,
              dmax: float | None = None, elements: list[str] | None = None,
              settings: SessionSettings | None = None, periodic: str = "XYZ") -> Case:
    """Load one calculation folder/.mokp through BondSession, compute auto bonds, and free matrices."""
    resolved = resolve_input(path)
    st_set = SessionSettings(**settings.__dict__) if settings is not None else SessionSettings()
    sess = _load_session(resolved, settings=st_set, periodic=periodic)
    sysm = sess.system
    st = sysm.structure

    if elements:
        _check_elements(elements, st)
        ea = [elements[0]]
        eb = [elements[1]] if len(elements) >= 2 else None
    else:
        ea = eb = None

    if dmin is None or dmax is None:
        sdmin, sdmax = _suggest_distance_range(st)
        dmin = sdmin if dmin is None else float(dmin)
        dmax = sdmax if dmax is None else float(dmax)

    auto: dict[str, Any] = {"dmin": float(dmin), "dmax": float(dmax), "elements_a": ea, "elements_b": eb}
    reqs = []
    if resolved.mode == "gamma":
        reqs, auto = _gamma_convert_auto_to_pair(sess, reqs, auto)

    results = sess.compute(reqs, auto=auto)
    calc = read_calculation(resolved.folder)

    ao_per_el: dict[str, int] = {}
    for a in sysm.d.atoms:
        if a.element not in ao_per_el:
            ao_per_el[a.element] = int(a.last_ao - a.first_ao + 1)

    bonds: list[CaseBond] = []
    skipped = 0
    for r in results:
        if r.status in ("aliased", "nonperiodic"):
            skipped += 1
            continue
        b = r.bond
        p1, p2 = sorted((st.symbol(b.a), st.symbol(b.b)))
        cohp = r.integrals.get("cohp", {}).get("total")
        coop = r.integrals.get("coop", {}).get("total")
        cobi = r.integrals.get("cobi", {}).get("total")
        bonds.append(CaseBond(
            label=b.label,
            pair=f"{p1}-{p2}",
            a=b.a,
            b=b.b,
            length=float(b.length),
            status=r.status,
            minus_icohp=(-float(cohp)) if cohp is not None else None,
            icoop=float(coop) if coop is not None else None,
            icobi=float(cobi) if cobi is not None else None,
        ))

    mesh_t = tuple(int(x) for x in sysm.mesh.mesh)
    per_t = tuple(bool(x) for x in st.periodic)
    spacing = _k_spacing(st.cell, mesh_t, per_t)
    nspins = int(sysm.ns)
    gauge = sess.engine.gauge if st_set.basis == "ao" else "none"
    minimal = sess.minimal_info
    notes = list(calc["notes"]) + ([] if minimal is None else list(minimal["notes"]))
    failed = [c.name for c in sysm.checks if not c.ok]
    if failed:
        notes.append(tr("数据检查未通过：") + tr("、").join(failed))

    case_label = label or (resolved.input_path.name if resolved.input_path.is_dir() else resolved.input_path.stem)
    return Case(
        label=case_label,
        path=str(resolved.input_path),
        mode=resolved.mode,
        basis=st_set.basis,
        cohp_gauge=gauge,
        mesh=mesh_t,
        periodic=per_t,
        k_spacing_inv_A=spacing,
        nspins=nspins,
        ao_per_element=ao_per_el,
        calculation=calc,
        dmin=float(dmin),
        dmax=float(dmax),
        minimal=minimal,
        bonds=bonds,
        skipped_bonds=skipped,
        notes=notes,
    )


def _cluster_shells(bonds: list[CaseBond], bin_width: float) -> list[list[CaseBond]]:
    if not bonds:
        return []
    ordered = sorted(bonds, key=lambda b: b.length)
    shells: list[list[CaseBond]] = [[ordered[0]]]
    for b in ordered[1:]:
        if b.length - shells[-1][-1].length > bin_width:
            shells.append([b])
        else:
            shells[-1].append(b)
    return shells


def _stat_summary(vals: list[float | None]) -> StatSummary:
    good = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    if not good:
        return StatSummary()
    return StatSummary(mean=float(np.mean(good)), min=float(np.min(good)), max=float(np.max(good)))


def _method_warnings(cases: list[Case]) -> list[str]:
    if len(cases) < 2:
        return []
    warns: list[str] = []

    if len({c.mode for c in cases}) > 1:
        warns.append(tr("计算方式不同：Γ 点算例的键是全部周期镜像之和（PAIR），k 点算例是单根键（IMAGE），数值不能直接比：") +
                     tr("，").join(f"{c.label}={tr('Γ 点') if c.mode == 'gamma' else tr('k 点')}" for c in cases))
    bases = {c.basis for c in cases}
    if len(bases) > 1:
        warns.append(tr("表象不同：") + tr("，").join(f"{c.label}={c.basis}" for c in cases))

    ranges = {(round(c.dmin, 3), round(c.dmax, 3)) for c in cases}
    if len(ranges) > 1:
        warns.append(tr("搜索键的距离范围不同：") + tr("，").join(f"{c.label}={c.dmin:g}–{c.dmax:g} Å" for c in cases))

    gauges = {c.cohp_gauge for c in cases if c.basis == "ao"}
    if len(gauges) > 1:
        warns.append(tr("AO 表象的 COHP 规范不同：") + tr("，").join(f"{c.label}={c.cohp_gauge}" for c in cases))

    spins = {c.nspins for c in cases}
    if len(spins) > 1:
        tag = {1: "RKS", 2: "UKS"}
        warns.append(tr("自旋极化设置不同：") + tr("，").join(f"{c.label}={tag.get(c.nspins, str(c.nspins))}" for c in cases))

    pers = {c.periodic for c in cases}
    if len(pers) > 1:
        desc = tr("，").join(
            f"{c.label}={''.join(a for a, p in zip('XYZ', c.periodic) if p) or 'NONE'}" for c in cases
        )
        warns.append(tr("周期边界条件不同：") + desc)

    # k spacing check along periodic axes (difference > 20%).
    for ax, name in enumerate("abc"):
        sp_vals = [(c.label, c.k_spacing_inv_A[ax]) for c in cases if c.k_spacing_inv_A[ax] is not None]
        if len(sp_vals) >= 2:
            nums = [v for _, v in sp_vals]
            lo = min(nums)
            hi = max(nums)
            if lo > 0 and (hi - lo) / lo > 0.20:
                warns.append(
                    tr("k 网格密度差异超过 20%（{0} 方向间距 1/Å）：", name)
                    + tr("，").join(f"{lbl}={v:.3f}" for lbl, v in sp_vals)
                )

    def show(v):
        if isinstance(v, dict):
            return tr("；").join(f"{k}: {'/'.join(x) if isinstance(x, list) else x}" for k, x in sorted(v.items())) or tr("无")
        return tr("无") if v is None else str(v)

    known = [c for c in cases if c.calculation.get("files")]
    if len(known) < len(cases):
        warns.append(tr("没有找到 CP2K 输入或输出文件，无法核对泛函、+U、截断能和赝势：") +
                     tr("，").join(c.label for c in cases if c not in known))
    for key, name in (("functional", tr("泛函")), ("vdw", tr("色散校正")), ("plus_u", "DFT+U"), ("cutoff_Ry", tr("截断能 (Ry)")),
                      ("smearing_K", tr("展宽温度 (K)"))):
        vals = [show(c.calculation.get(key)) for c in known]
        if len(set(vals)) > 1:
            warns.append(tr("{0}{1}不同：", name, '' if name[-1] > '~' else ' ') + tr("，").join(f"{c.label}={v}" for c, v in zip(known, vals)))
    for key, name in (("potential", tr("赝势")), ("basis", tr("基组"))):
        for el in sorted({e for c in known for e in c.calculation[key]}):
            vals = [(c.label, "/".join(c.calculation[key][el])) for c in known if el in c.calculation[key]]
            if len({v for _, v in vals}) > 1:
                warns.append(tr("{0} 的{1}不同：", el, name) + tr("，").join(f"{lab}={v}" for lab, v in vals))

    shared_els = sorted({el for c in cases for el in c.ao_per_element})
    for el in shared_els:
        counts = [(c.label, c.ao_per_element[el]) for c in cases if el in c.ao_per_element]
        if len({n for _, n in counts}) > 1:
            warns.append(tr("元素 {0} 的 AO 数量不同：", el) + tr("，").join(f"{lbl}={n}" for lbl, n in counts))

    return warns


def compare_cases(cases: list[Case], bin_width: float = 0.05) -> Comparison:
    """Group bonds by element pair and distance shell, then compare statistics to the first case."""
    if bin_width < 0:
        raise ValueError(tr("bin_width 不能为负数: {0}", bin_width))
    labels = [c.label for c in cases]
    warns = _method_warnings(cases)

    all_pairs = sorted({b.pair for c in cases for b in c.bonds})
    rows: list[ShellRow] = []
    for pair in all_pairs:
        shells_per_case = [
            _cluster_shells([b for b in c.bonds if b.pair == pair], bin_width)
            for c in cases
        ]
        counts = [len(s) for s in shells_per_case]
        if len({n for n in counts if n}) > 1:
            warns.append(
                tr("元素对 {0} 在各算例中的键长壳层数不同：", pair)
                + tr("，").join(f"{c.label}={n}" for c, n in zip(cases, counts))
            )
        max_shells = max(counts, default=0)
        for si in range(max_shells):
            cdata: list[ShellCaseData] = []
            for ci, c in enumerate(cases):
                sh = shells_per_case[ci][si] if si < len(shells_per_case[ci]) else []
                cdata.append(ShellCaseData(
                    label=c.label,
                    n_bonds=len(sh),
                    length=_stat_summary([b.length for b in sh]),
                    minus_icohp=_stat_summary([b.minus_icohp for b in sh]),
                    icoop=_stat_summary([b.icoop for b in sh]),
                    icobi=_stat_summary([b.icobi for b in sh]),
                ))
            base = cdata[0] if cdata else None
            for cd in cdata:
                if base is None:
                    continue
                for q in ("length", "minus_icohp", "icoop", "icobi"):
                    bv = getattr(base, q).mean
                    cv = getattr(cd, q).mean
                    cd.diff[q] = (cv - bv) if (bv is not None and cv is not None) else None
            rows.append(ShellRow(pair=pair, shell=si + 1, cases=cdata))

    return Comparison(case_labels=labels, rows=rows, warnings=warns, bin_width=float(bin_width), cases=list(cases))


def compare_paths(paths, labels=None, dmin=None, dmax=None, elements=None, settings=None, periodic="XYZ",
                  bin_width: float = 0.05, progress=None) -> Comparison:
    """Load the calculations one after the other and compare them; the first one fixes the distance range."""
    paths = list(paths)
    if labels and len(labels) != len(paths):
        raise ValueError(tr("名称有 {0} 个，算例有 {1} 个，数目要相同", len(labels), len(paths)))
    if not labels:
        names = [Path(p).resolve().name if Path(p).is_dir() else Path(p).resolve().parent.name for p in paths]
        full = [Path(p).resolve() if Path(p).is_dir() else Path(p).resolve().parent for p in paths]
        labels = [n if names.count(n) == 1 else f"{f.parent.name}/{n}" for n, f in zip(names, full)]
    cases = []
    for i, (p, lab) in enumerate(zip(paths, labels)):
        if progress:
            progress(i / len(paths), tr("读取 {0}", lab))
        cases.append(load_case(p, lab, dmin, dmax, elements, settings, periodic))
        dmin, dmax = cases[0].dmin, cases[0].dmax
    if progress:
        progress(1.0, tr("完成"))
    return compare_cases(cases, bin_width)
