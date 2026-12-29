"""Coordination environments, descriptors and comparison of calculations for the command line and scripts."""
from __future__ import annotations

import csv
from pathlib import Path

from . import api
from .api import CLIError
from .compare import compare_paths
from .descriptors import pd_centers
from .environment import environments
from .i18n import N_, said, tr, tr_all
from .minimal import MinimalBasisError
from .session import SessionSettings
from .structure import is_metal, norm_symbol

ENV_COLUMNS = [("atom", "atom"), ("element", "element"), ("polyhedron", "polyhedron"), ("cn", "CN"),
               ("distance_mean_A", "distance_mean_A"), ("distance_min_A", "distance_min_A"),
               ("distance_max_A", "distance_max_A"), ("minus_ICOHP_mean_eV", "minus_ICOHP_mean_eV"),
               ("minus_ICOHP_sum_eV", "minus_ICOHP_sum_eV"), ("ICOBI_mean", "ICOBI_mean"), ("ICOBI_sum", "ICOBI_sum"),
               ("effective_CN", "effective_CN"), ("asymmetry", "asymmetry"),
               ("antibonding_share", "antibonding_share"), ("angle_variance_deg2", "angle_variance_deg2"),
               ("distortion_index", "distortion_index")]

DEFINITIONS = {
    "polyhedron": N_("由键角和理想多面体比较得到，括号里是配位数"),
    "minus_ICOHP_*_eV": N_("该原子到第一配位层的 −ICOHP（两个方向之和，LOBSTER 定义的 2 倍）"),
    "effective_CN": N_("(ΣI)²/ΣI²，I = −ICOHP：n 根一样强的键得到 n，只有一根主要的键时接近 1（Naik 等，arXiv:2602.12109）"),
    "asymmetry": N_("|Σ I·e|/|Σ I|，e 是键方向的单位矢量：0 表示键对称分布，1 表示全在一侧"
                 "（Belli 等，10.1038/s41524-026-01973-7，这里除以平均键强，没有单位）"),
    "antibonding_share": N_("占据态里反键部分占 COHP 绝对值的比例，各键平均"),
    "angle_variance_deg2": N_("八面体、四面体的键角方差（Robinson 等，Science 172, 567 (1971)）"),
    "distortion_index": N_("键长畸变指数（Baur，Acta Cryst. B30, 1195 (1974)）"),
    "band_centers": N_("d 带中心和阴离子 p 带中心：能量窗口内未展宽的态按投影权重求平均，相对能量零点"),
}


def environment_rows(envs):
    """Plain dictionaries for JSON, tables and the GUI."""
    return [{
        "atom": e.index, "element": e.element, "polyhedron": e.name, "cn": e.cn,
        "distance_mean_A": e.dist_mean, "distance_min_A": e.dist_min, "distance_max_A": e.dist_max,
        "minus_ICOHP_mean_eV": e.minus_icohp_mean, "minus_ICOHP_sum_eV": e.minus_icohp_sum,
        "ICOBI_mean": e.icobi_mean, "ICOBI_sum": e.icobi_sum, "effective_CN": e.effective_cn,
        "asymmetry": e.asymmetry, "antibonding_share": e.antibonding, "angle_variance_deg2": e.angle_variance,
        "distortion_index": e.distortion_index,
        "neighbours": [{"atom": n.atom, "R": list(n.R), "distance_A": n.distance} for n in e.neighbours],
        "notes": e.notes,
    } for e in envs]


def write_environment_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow([h for _, h in ENV_COLUMNS] + ["notes"])
        for r in rows:
            cells = ["" if r[k] is None else (f"{r[k]:.6f}" if isinstance(r[k], float) else r[k]) for k, _ in ENV_COLUMNS]
            w.writerow(cells + ["; ".join(r["notes"])])
    return path


def default_anion(structure):
    """The p-block element of the structure with the largest electronegativity that is not a metal, or None."""
    from .environment import PAULING_EN
    els = {norm_symbol(structure.symbol(i)) for i in range(1, len(structure.atoms) + 1)}
    cand = [e for e in els if not is_metal(e) and e != "H" and e in PAULING_EN]
    return max(cand, key=PAULING_EN.get) if cand else None


def band_center_rows(session, window=(-10.0, 0.0), anion=None, method="mulliken"):
    """[{element, orbital, spin, center_eV}] and notes; empty when there is no d metal and no anion."""
    anion = anion or default_anion(session.system.structure)
    if anion is None:
        return [], [tr("体系里没有非金属元素，没有计算 p 带中心")]
    res = pd_centers(session, anion=anion, window=window, method=method)
    rows = [{"element": res.anion, "orbital": "p", "spin": s, "center_eV": v} for s, v in res.anion_p_center.items()]
    for m, d in res.metal_d_centers.items():
        rows += [{"element": m, "orbital": "d", "spin": s, "center_eV": v, "minus_p_center_eV": res.diff[m][s]}
                 for s, v in d.items() if v is not None]
    return rows, [n for n in res.notes if not said(n, "体系中未找到 {0} 元素的 d 轨道")]


def _settings(basis, gauge, ref):
    s = SessionSettings(basis=basis, cohp_gauge=gauge)
    api._apply_ref(s, ref)
    return s


def run_env(path, *, elements=None, tol=0.25, basis="ao", gauge="ecov", ref="auto", window=(-10.0, 0.0), anion=None,
            periodic="XYZ", ks_dir=None, out=None, progress=None):
    """Coordination of every atom with bond strengths, distortion and descriptors; p and d band centres."""
    if not 0 <= tol <= 2:
        raise CLIError("invalid_value", tr("--tol 应在 0 到 2 之间: {0}", tol))
    if window[1] <= window[0]:
        raise CLIError("invalid_value", tr("--window 的上限必须大于下限: {0} {1}", window[0], window[1]))
    resolved = api.resolve_input(path, ks_dir=ks_dir)
    sess = api._load_session(resolved, settings=_settings(basis, gauge, ref), periodic=periodic, progress=progress)
    st = sess.system.structure
    for el in (elements or []) + ([anion] if anion else []):
        api._check_elements([el], st)
    checks, passed = api._checks_payload(sess.system.checks)
    warnings = list(resolved.warnings or []) + sess.notes + ([] if passed else [tr(api._CHECK_FAIL_WARNING)])
    if resolved.mode == "gamma":
        warnings.append(tr("Γ 点算例只能得到所有周期镜像之和，小晶胞的单根键强度不可靠；大晶胞或分子不受影响"))
    try:
        envs = environments(sess, elements, tol)
    except MinimalBasisError as exc:
        raise CLIError("invalid_value", str(exc), hint=tr("去掉 --basis minimal 即用默认的 AO 表象"))
    except ValueError as exc:
        raise CLIError("invalid_value", str(exc))
    rows = environment_rows(envs)
    centers, notes = band_center_rows(sess, window, anion)
    files = []
    if out:
        api._ensure_not_input([out], api._session_input_paths(sess))
        files.append(api._file_entry(write_environment_csv(out, rows), "environment_csv", tr("配位环境与描述符表 CSV")))
    return {"data": {"energy_zero_eV": sess.eref, "energy_zero_note": sess.eref_note, "basis": basis,
                     "checks": checks, "checks_passed": passed, "environments": rows, "band_centers": centers,
                     "band_center_window_eV": list(window), "definitions": tr_all(DEFINITIONS)},
            "files": files, "warnings": api._dedupe_warnings(warnings + notes), "_session": sess}


def run_compare(paths, *, labels=None, dmin=None, dmax=None, elements=None, basis="ao", gauge="ecov", periodic="XYZ",
                bin_width=0.05, out=None, plot=None, quantity="minus_icohp", progress=None):
    """Bond strengths of several calculations side by side, with warnings when their settings differ."""
    if len(paths) < 2:
        raise CLIError("usage", tr("至少要给 2 个算例"))
    if elements and len(elements) > 2:
        raise CLIError("usage", tr("--elements 最多接受 2 个元素符号，实际给了 {0} 个", len(elements)))
    if None not in (dmin, dmax) and not 0 <= dmin < dmax:
        raise CLIError("invalid_value", tr("--auto 距离范围无效: {0} {1}（需满足 0 <= dmin < dmax）", dmin, dmax))
    try:
        cmp = compare_paths(paths, labels, dmin, dmax, elements, _settings(basis, gauge, None), periodic, bin_width, progress)
    except MinimalBasisError as exc:
        raise CLIError("invalid_value", str(exc), hint=tr("去掉 --basis minimal 即用默认的 AO 表象"))
    except ValueError as exc:
        raise CLIError("invalid_value", str(exc))
    files = []
    if out:
        files.append(api._file_entry(cmp.write_table(out), "compare_csv", tr("多算例比较表 CSV")))
    if plot:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig = cmp.plot(quantity)
        FigureCanvasAgg(fig)
        Path(plot).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(plot, dpi=300, bbox_inches="tight")
        files.append(api._file_entry(plot, "plot_png", tr("多算例比较图")))
    return {"data": cmp.to_dict(), "files": files, "warnings": api._dedupe_warnings(cmp.warnings), "_comparison": cmp}


def run_bands(path, *, kpath=None, groups=None, bonds=None, basis="auto", method="auto", spacing=0.03, ref="auto",
              periodic="XYZ", ks_dir=None, reference=None, emin=-10.0, emax=5.0, out=None, prefix="CP2K", plot=False,
              progress=None):
    """Band structure on a path from the matrices of the k mesh, with orbital weights and COHP per band."""
    from . import bands as bs
    from .plotting import PlotStyle, apply_rc
    if emax <= emin:
        raise CLIError("invalid_value", tr("--emax 必须大于 --emin: {0} {1}", emin, emax))
    if not 0.001 <= spacing <= 1:
        raise CLIError("invalid_value", tr("--spacing 应在 0.001 到 1 之间 (1/Å): {0}", spacing))
    resolved = api.resolve_input(path, ks_dir=ks_dir)
    sess = api._load_session(resolved, settings=_settings("ao", "ecov", ref), periodic=periodic, progress=progress)
    st = sess.system.structure
    checks, passed = api._checks_payload(sess.system.checks)
    warnings = list(resolved.warnings or []) + sess.notes + ([] if passed else [tr(api._CHECK_FAIL_WARNING)])
    ref_bands = None
    try:
        if reference:
            sets = bs.read_bs(reference)
            ref_bands = sets[0]
        if kpath:
            kp = bs.make_path(st.cell, bs.parse_path(kpath), spacing)
        else:
            segs, note = bs.auto_segments(st)
            kp = bs.make_path(st.cell, segs, spacing, note)
        picked = {b.strip(): bs.select_bonds(sess, b) for b in bonds or []}
        if basis == "auto":
            try:
                sess.minimal_system()
                basis = "minimal"
            except MinimalBasisError as exc:
                basis = "ao"
                warnings.append(tr("不能用最小基组（{0}），成分和 COHP 改用原来的基组", exc))
        res = bs.compute_bands(sess, kp, basis, groups, picked, method, progress)
        compare = compare_reference(sess, bs, ref_bands, method) if ref_bands is not None else None
    except (MinimalBasisError, ValueError) as exc:
        raise CLIError("invalid_value", str(exc))
    files = []
    if out:
        api._ensure_not_input([Path(out) / f"{prefix}_bands.csv"], api._session_input_paths(sess))
        names = {"projected": ("bands_projected_csv", tr("每条能带的轨道成分和 −COHP")), "ticks": ("bands_ticks_csv", tr("高对称点位置"))}
        for f in bs.write_bands_csv(out, prefix, res, emin, emax):
            kind, text = names.get(f.stem.rsplit("_", 1)[-1], ("bands_csv", tr("能带（每列一条）")))
            files.append(api._file_entry(f, kind, text))
        if plot:
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from matplotlib.figure import Figure
            apply_rc()
            jobs = [("weights", None, "")] + [("cohp", [b], f"_cohp{i}") for i, b in enumerate(picked, 1)]
            for color_by, name, tag in jobs:
                fig = Figure(figsize=(6.4 if len(res.energies) == 1 else 9.0, 5.0))
                FigureCanvasAgg(fig)
                bs.draw_bands(fig, res, PlotStyle(xmin=emin, xmax=emax), color_by, name)
                f = Path(out) / f"{prefix}_bands{tag}.png"
                fig.savefig(f, dpi=300, bbox_inches="tight")
                files.append(api._file_entry(f, "plot_png", tr("能带图") + (tr("（{0} 的 −COHP）", name[0]) if name else tr("（轨道成分）"))))
    data = {"energy_zero_eV": res.eref, "energy_zero_note": res.eref_note, "checks": checks, "checks_passed": passed,
            "mesh": list(sess.system.mesh.mesh), "basis": res.basis, "interpolation": res.method,
            "estimated_error_eV": res.error, "n_points": len(kp.x), "n_bands": int(res.energies.shape[2]),
            "path": [{"x_1_per_A": float(x), "label": lab.replace("$", "").replace("_", "")} for x, lab in kp.ticks],
            "groups": list(res.weights), "bonds": [{"spec": k, "n_bonds": n} for k, n in res.cohp_bonds.items()],
            "band_edges_on_path": bs.band_edges(res), "comparison_with_cp2k": compare}
    return {"data": data, "files": files, "warnings": api._dedupe_warnings(warnings + res.notes), "_bands": res,
            "_session": sess}


def compare_reference(sess, bs, ref, method="auto"):
    """Largest and rms difference of the occupied bands from a CP2K .bs file, at the points of that file."""
    import numpy as np
    pts, e_ref = ref
    if len(e_ref) != sess.system.ns:
        raise ValueError(tr("能带文件有 {0} 个自旋通道，算例有 {1} 个", len(e_ref), sess.system.ns))
    res = bs.compute_bands(sess, bs.KPath(pts, np.arange(len(pts), dtype=float), []), "ao", [], {}, method)
    d = []
    for s in range(sess.system.ns):
        r = e_ref[s] - sess.eref
        for i in range(len(pts)):
            n = res.n_occupied[s] if res.n_occupied[s] is not None else int(np.sum(r[i] < 0))
            n = min(n, r.shape[1])
            d.append(np.abs(res.energies[s, i, :n] - r[i, :n]))
    d = np.concatenate(d)
    return {"occupied_max_eV": float(d.max()), "occupied_rms_eV": float(np.sqrt(np.mean(d ** 2))), "n_points": len(pts)}
