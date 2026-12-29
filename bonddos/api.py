"""Pure-Python, AI-callable API for CP2K BondDOS (no Qt, no argparse)."""
from __future__ import annotations

import csv
import glob
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from . import __version__
from .bonding import QLABEL, QUNIT
from .cp2k_template import cp2k_template, cp2k_template_gamma
from .demo import generate_demo
from .dosanalysis import DosOptions, DosProject, write_series_csv, write_stats_csv
from .dosfiles import scan_folder
from .gamma import discover_gamma_folder
from .i18n import N_, tr
from .kspace import parse_atom_selection, parse_periodic
from .minimal import MinimalBasisError
from .mokp import MissingData, MOKPError, MOKPNotFound, SeveralKSSets, diagnose_ks_folder, find_ks_sets, read_mokp_structure
from .population import PDOSGroup, group_ao_channels, stick_weights
from .session import BondRequest, BondSession, SessionSettings, parse_config, session_from_config
from .spectra import stick_descriptors
from .structure import read_structure_file
from .summary_text import summary_text

SCHEMA = "bonddos.cli/1"

ERROR_CODES: dict[str, str] = {
    "usage": N_("命令行参数或调用方式有误"),
    "file_not_found": N_("指定的文件或文件夹不存在"),
    "no_input_found": N_("目录中未找到可用的 CP2K 输出文件"),
    "ambiguous_input": N_("存在多个候选输入文件（如多个 .mokp 或多组 KS 文件），需要显式指定"),
    "missing_data": N_("缺少该分析所需的矩阵或字段（例如 S(k) 或 H(k)）"),
    "invalid_value": N_("参数取值非法，或输出路径与输入文件冲突"),
    "internal": N_("未预期的内部错误"),
}

EXIT_CODES: dict[str, str] = {
    "0": N_("成功"),
    "1": N_("运行失败（error 字段说明原因）"),
    "2": N_("参数用法错误（ok=false, code=usage），或数据一致性检查未通过（ok=true, data.checks_passed=false，适用于 --check / gamma-check）"),
}

BOND_STATUS: dict[str, str] = {
    "ok": N_("正常：k 网格足以分辨该周期镜像"),
    "nyquist": N_("警告：WRAP 后该方向 |R| 正好等于 k 网格尺寸的一半，R 与 −R 混叠"),
    "gamma": N_("警告：该方向只有 1 个 k 点，沿该方向的周期镜像全部叠加"),
    "aliased": N_("未计算：WRAP 后 |R| 超过 k 网格尺寸的一半，无法分辨（JSON 中积分为 null，不计入分组均值）"),
    "nonperiodic": N_("未计算：非周期方向上的非零晶格平移（JSON 中积分为 null，不计入分组均值）"),
}

INVOCATION: dict[str, str] = {
    "command": N_("cp2k-bonddos <子命令> ...（pip 安装后）；未安装时在仓库根目录用 python main.py <子命令> ..."),
    "suggested_commands": N_("inspect 返回的 suggested_commands 是参数数组，不含程序名，执行时把上面的命令加在最前面"),
    "windows_exe": N_("Windows 命令行用发布页的 cp2k-bonddos.exe，或用 pip 安装；CP2K_BondDOS.exe 是图形界面程序，没有控制台输出"),
}

CONVENTIONS: dict[str, Any] = {
    "COHP": {
        "sign": N_("负值表示成键，正值表示反键；minus_ICOHP_eV (= -ICOHP) 正值表示成键"),
        "unit": QUNIT["cohp"],
        "default_gauge": N_("ecov（共价键能规范，平移不变）；eref 与 raw 仅用于 AO 表象对比或复现 v1.0.0"),
    },
    "COOP": {
        "sign": N_("正值表示成键，负值表示反键"),
        "unit": QUNIT["coop"],
    },
    "COBI": {
        "sign": N_("正值表示成键键级（Löwdin 为 Wiberg 型，AO 为 Mayer 型）"),
        "unit": QUNIT["cobi"],
    },
    "directions": N_("JSON 和 CSV 里的 COHP、COOP 是 A→B 与 B→A 两个方向之和，等于 LOBSTER 定义的 2 倍；"
                  "*.lobster 文件已除以 2，与 LOBSTER 的定义相同。COBI 两者定义一致，不需要换算"),
    "integrals": N_("Σ_k w_k f_nk v_nk（使用 CP2K 占据数，与展宽和能量窗口无关）"),
    "energy_zero": N_("相对 energy_zero_eV（默认 auto：有部分占据时取费米能，否则取 HOCO/VBM）"),
    "gap": N_("gap_eV = cbm_eV − vbm_eV；partial_occupation 为 true 或 gap_eV 为负时体系有部分占据（金属或展宽），不能当作带隙"),
    "multiplicity": N_("bonds 的 multiplicity 和 cohp 分组的 count 是晶胞内不重复的键数，不是配位数（同种原子间的 R 与 −R 只算一根）"),
    "charges": N_("Mulliken / Löwdin 电荷 = Z_eff − 总布居；UKS 磁矩 = up − down"),
}

BOND_SYNTAX: list[dict[str, str]] = [
    {"syntax": "a b", "meaning": N_("1-based 原子 a 与 b 的最近一根键（Γ 点模式自动用 PAIR）")},
    {"syntax": "a b ALL", "meaning": N_("a 与 b 之间所有等距的最近周期镜像")},
    {"syntax": "a b R1 R2 R3", "meaning": N_("指定晶格平移矢量 R（基于 .mokp 原始坐标）")},
    {"syntax": "a b PAIR", "meaning": N_("a 与 b 的全部周期镜像之和（Γ 点模式唯一有意义的模式）")},
    {"syntax": "... ORB", "meaning": N_("末尾加 ORB 对该键做轨道分解（粒度由 --resolution 控制）")},
]

WORKFLOW: list[str] = [
    N_("1. inspect PATH --json：探测输入模式、体系信息、检查结果、可用分析项与建议命令"),
    N_("2. bonds PATH --dmin 0.5 --dmax 3.5 --json：查看近邻原子对、晶格平移和壳层距离（无需读矩阵）"),
    N_("3. cohp PATH --auto DMIN DMAX --json / env PATH --json / pdos PATH --json / charges PATH --json：运行分析并导出结果；"
    "比较多个算例用 compare PATH1 PATH2 ... --json"),
    N_("4. 读取返回 JSON 的 data 与 files 中的 CSV/LOBSTER/报告文件"),
]

_CHECK_FAIL_WARNING = N_("数据一致性检查未通过，计算数值不可靠，请先排查 checks 中 ok=false 的项目")


class CLIError(Exception):
    """Structured error mapped directly onto the JSON error envelope."""

    def __init__(self, code: str, message: str, hint: str | None = None, exit_code: int | None = None):
        super().__init__(message)
        if code not in ERROR_CODES:
            raise ValueError(f"Unknown CLI error code: {code!r}")
        self.code = code
        self.message = str(message)
        self.hint = hint
        self.exit_code = (2 if code == "usage" else 1) if exit_code is None else int(exit_code)


def sanitize_json(obj: Any) -> Any:
    """Convert numpy types, Paths, and non-finite floats into strict JSON-serializable values."""
    if obj is None or isinstance(obj, bool):
        return obj
    if isinstance(obj, (int, str)):
        return obj
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (complex, np.complexfloating)):
        re_v = float(obj.real) if math.isfinite(float(obj.real)) else None
        im_v = float(obj.imag) if math.isfinite(float(obj.imag)) else None
        if im_v == 0.0:
            return re_v
        return {"real": re_v, "imag": im_v}
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(v) for v in obj]
    return str(obj)


def success_envelope(command: str, data: Any, files: list[dict] | None = None,
                     warnings: list[str] | None = None) -> dict[str, Any]:
    return sanitize_json({
        "ok": True,
        "schema": SCHEMA,
        "version": __version__,
        "command": command,
        "data": data,
        "files": list(files or []),
        "warnings": list(warnings or []),
    })


def error_envelope(command: str | None, code: str, message: str, hint: str | None = None,
                   warnings: list[str] | None = None) -> dict[str, Any]:
    return sanitize_json({
        "ok": False,
        "schema": SCHEMA,
        "version": __version__,
        "command": command,
        "error": {"code": code, "message": message, "hint": hint},
        "warnings": list(warnings or []),
    })


def _file_entry(path: str | Path, kind: str, description: str) -> dict[str, str]:
    return {"path": str(Path(path).resolve()), "kind": kind, "description": description}


def _describe_export_file(path: str | Path) -> dict[str, str]:
    p = Path(path)
    n = p.name
    nl = n.lower()
    if nl.endswith("_bonds.csv"):
        return _file_entry(p, "bonds_csv", tr("键积分汇总表（包含全部键，不受 --limit 截断）"))
    if nl.endswith("_curves.csv"):
        return _file_entry(p, "curves_csv", tr("成键谱曲线与积分曲线 CSV"))
    if nl.endswith("_orbital_integrals.csv"):
        return _file_entry(p, "orbital_integrals_csv", tr("轨道分解积分表 CSV"))
    if nl.endswith("_charges.csv"):
        return _file_entry(p, "charges_csv", tr("Mulliken / Löwdin 电荷与磁矩表 CSV"))
    if nl.endswith("_grosspop.csv"):
        return _file_entry(p, "grosspop_csv", tr("逐轨道布居表 CSV"))
    if nl.endswith("_atom_pdos.csv"):
        return _file_entry(p, "pdos_csv", tr("逐原子 PDOS 曲线 CSV"))
    if nl.endswith("_summary.txt"):
        return _file_entry(p, "summary_text", tr("结果小结和论文方法段落（中英文，待填处用【】标出）"))
    if "_origin_" in nl and nl.endswith(".txt"):
        return _file_entry(p, "origin_text", tr("Origin 数据文件：前三行是长名称、单位、注释"))
    if nl.endswith("_report.json"):
        return _file_entry(p, "report_json", tr("完整分析报告 JSON"))
    if nl.endswith(".lobster"):
        return _file_entry(p, "lobster", tr("LOBSTER 兼容文件 ({0})", n) + (
            tr("，数值已换成 LOBSTER 的单方向定义（CSV 的一半）") if "COHP" in n or "COOP" in n else ""))
    if n == "POSCAR":
        return _file_entry(p, "poscar", tr("晶体结构 POSCAR"))
    if nl.endswith(".png"):
        return _file_entry(p, "plot_png", tr("可视化曲线图 ({0})", n))
    return _file_entry(p, "output", tr("输出文件 ({0})", n))


def _dedupe_warnings(items: list[str]) -> list[str]:
    out = []
    for w in items:
        if w and w not in out:
            out.append(str(w))
    return out


def _checks_payload(checks) -> tuple[list[dict[str, Any]], bool]:
    rows = [
        {"name": c.name, "value": sanitize_json(float(c.value)), "ok": bool(c.ok), "note": c.note}
        for c in checks
    ]
    passed = all(bool(c.ok) for c in checks) if checks else True
    return rows, passed


def _ensure_not_input(output_paths, input_paths) -> None:
    inputs_resolved = set()
    for p in input_paths:
        if p is None:
            continue
        try:
            rp = Path(p).resolve()
            if rp.is_file():
                inputs_resolved.add(rp)
        except OSError:
            continue
    for out in output_paths:
        if out is None:
            continue
        ro = Path(out).resolve()
        if ro in inputs_resolved:
            raise CLIError(
                "invalid_value",
                tr("输出路径不能与输入文件相同: {0}", out),
                hint=tr("请指定不同的输出文件或目录"),
            )


def _session_input_paths(sess: BondSession, extra=()) -> list[Path]:
    paths: list[Path] = [Path(p) for p in extra if p]
    inp = sess.inputs or {}
    if inp.get("mokp"):
        mp = Path(inp["mokp"])
        paths.append(mp)
    if inp.get("ks_dir"):
        kd = Path(inp["ks_dir"])
        if kd.is_dir():
            for fs in find_ks_sets(kd).values():
                paths.extend(fs.values())
    gf = getattr(sess.system, "gamma_files", None)
    if gf is not None:
        if gf.s_file:
            paths.append(gf.s_file)
        paths.extend(gf.ks_files.values())
        if gf.molog_file:
            paths.append(gf.molog_file)
        if gf.struct_file:
            paths.append(gf.struct_file)
        if gf.out_file:
            paths.append(gf.out_file)
    return paths


def _expected_export_paths(sess: BondSession, out_dir: Path, prefix: str, lobster_files: bool,
                           pdos: bool = True, origin: bool = False) -> list[Path]:
    paths = [out_dir / f"{prefix}_report.json"]
    if origin:
        qs = [QLABEL[q] for q in sess.engine.quantities] if sess.results and sess.engine else []
        paths += [out_dir / f"{prefix}_origin_{n}.txt" for n in qs + ["PDOS"]]
    if sess.results:
        paths.append(out_dir / f"{prefix}_summary.txt")
        paths.append(out_dir / f"{prefix}_bonds.csv")
        if sess.engine:
            for q in sess.engine.quantities:
                paths.append(out_dir / f"{prefix}_{QLABEL[q]}_curves.csv")
                if lobster_files:
                    paths.append(out_dir / f"{QLABEL[q]}CAR.lobster")
                    paths.append(out_dir / f"I{QLABEL[q]}LIST.lobster")
        if any(r.channels_a for r in sess.results):
            paths.append(out_dir / f"{prefix}_orbital_integrals.csv")
    if lobster_files:
        paths.append(out_dir / "POSCAR")
    if sess.system and sess.system.has_S:
        paths.append(out_dir / f"{prefix}_charges.csv")
        paths.append(out_dir / f"{prefix}_grosspop.csv")
        if lobster_files:
            paths.append(out_dir / "CHARGE.lobster")
            paths.append(out_dir / "GROSSPOP.lobster")
        if pdos:
            paths.append(out_dir / f"{prefix}_atom_pdos.csv")
            if lobster_files:
                paths.append(out_dir / "DOSCAR.lobster")
    return paths


def _apply_ref(settings: SessionSettings, ref: str | None) -> None:
    if ref is None:
        return
    r = str(ref).strip().lower()
    if r in ("auto", "hoco", "midgap", "fermi"):
        settings.eref_mode = r
        settings.eref_value = None
    else:
        try:
            settings.eref_mode = "manual"
            settings.eref_value = float(r)
        except ValueError:
            raise CLIError(
                "invalid_value",
                tr("无法解析能量零点 --ref: {0!r}", ref),
                hint=tr("可选 auto | hoco | midgap | fermi 或以 eV 为单位的数值"),
            )


def _check_grid(fwhm: float, emin: float, emax: float, de: float) -> None:
    if not de > 0:
        raise CLIError("invalid_value", tr("--de 必须为正: {0}", de))
    if not emax > emin:
        raise CLIError("invalid_value", tr("--emax ({0}) 必须大于 --emin ({1})", emax, emin))
    if not fwhm >= 0:
        raise CLIError("invalid_value", tr("--fwhm 不能为负: {0}", fwhm))


def _check_periodic(periodic: str) -> None:
    text = str(periodic or "").upper().replace(" ", "")      # same spellings as kspace.parse_periodic
    if text not in ("", "NONE", "0") and set(text) - set("XYZ"):
        raise CLIError("invalid_value", tr("无法解析 --periodic: {0!r}", periodic), hint=tr("可选 XYZ、XY、X、NONE 等"))


def _check_elements(elements, structure) -> None:
    known = list(dict.fromkeys(structure.symbol(i) for i in range(1, len(structure.atoms) + 1)))
    bad = [e for e in elements or [] if e not in known]
    if bad:
        raise CLIError("invalid_value", tr("体系中没有这些元素: {0}", ', '.join(bad)), hint=tr("可选元素：") + ", ".join(known))


def _parse_electrons_value(electrons, is_gamma: bool):
    if electrons is None:
        return None
    if is_gamma:
        return electrons
    try:
        return float(electrons)
    except (TypeError, ValueError):
        raise CLIError(
            "invalid_value",
            tr("k 点模式下 --electrons 必须是数值，实际为 {0!r}", electrons),
            hint=tr("例如 --electrons 64"),
        )


# ------------------------------------------------------------------ input resolution

@dataclass
class ResolvedInput:
    mode: str                     # "kpoint" | "gamma" | "dos_only"
    input_path: Path
    folder: Path
    mokp: Path | None = None
    ks_dir: Path | None = None
    ks_sets: list[str] | None = None
    gamma_files: Any = None
    scanned: dict[str, list[Path]] | None = None
    warnings: list[str] | None = None


def is_config_file(path: str | Path) -> bool:
    """Return True if path looks like a cohp.in configuration file."""
    p = Path(path)
    if not p.is_file():
        return False
    suf = p.suffix.lower()
    if suf in (".mokp", ".dos", ".pdos", ".csr", ".molog"):
        return False
    if suf == ".in":
        return True
    try:
        head = p.read_text(encoding="utf-8-sig", errors="replace")[:4096]
    except OSError:
        return False
    for raw in head.splitlines():
        line = raw.split("#", 1)[0].strip()
        if "=" in line:
            key = line.split("=", 1)[0].strip().upper()
            if key in ("MOKP", "GAMMA_DIR", "AUTO_BONDS", "COHP_BASIS"):
                return True
    return False


def _resolve_ks_dir(folder: Path, ks_dir: str | Path | None) -> tuple[Path | None, list[str], list[str]]:
    warns: list[str] = []
    if ks_dir is not None:
        kd = Path(ks_dir)
        if not kd.exists():
            raise CLIError("file_not_found", tr("KS 文件夹不存在: {0}", kd), hint=tr("请检查 --ks-dir 路径"))
        if not kd.is_dir():
            raise CLIError("invalid_value", tr("--ks-dir 必须是文件夹: {0}", kd))
        sets = list(find_ks_sets(kd).keys())
        if not sets:
            warns.extend(diagnose_ks_folder(kd))
        return kd.resolve(), sets, warns
    sets = list(find_ks_sets(folder).keys())
    if sets:
        return folder.resolve(), sets, warns
    # Do not pass ks_dir into load_system if there are no matching KS files, but report helpful notes.
    if any(p.suffix.lower() == ".csr" for p in folder.iterdir() if p.is_file()):
        warns.extend(diagnose_ks_folder(folder))
    return None, [], warns


def resolve_input(path: str | Path, ks_dir: str | Path | None = None,
                  allow_dos_only: bool = False) -> ResolvedInput:
    """Resolve a user-supplied PATH into kpoint / gamma (or dos_only) input metadata."""
    p = Path(path)
    if not p.exists():
        raise CLIError("file_not_found", tr("路径不存在: {0}", p), hint=tr("请检查文件或文件夹路径是否正确"))
    rp = p.resolve()

    if rp.is_file():
        folder = rp.parent
        scanned = scan_folder(folder)
        if rp.suffix.lower() == ".mokp":
            kdir, ksets, warns = _resolve_ks_dir(folder, ks_dir)
            return ResolvedInput(
                mode="kpoint", input_path=rp, folder=folder, mokp=rp,
                ks_dir=kdir, ks_sets=ksets, scanned=scanned, warnings=warns,
            )
        if allow_dos_only and rp.suffix.lower() in (".dos", ".pdos"):
            return ResolvedInput(
                mode="dos_only", input_path=rp, folder=folder, scanned=scanned, warnings=[],
            )
        raise CLIError(
            "no_input_found",
            tr("无法识别的文件类型: {0}（缺少 .mokp 或完整的 Γ 点输出文件）", rp.name),
            hint=tr("请传入 .mokp 文件、包含 .mokp 或 Γ 点输出（S/KS CSR + MOLog + 结构）的文件夹；"
                 "运行 `CP2K_BondDOS template` 或 `CP2K_BondDOS template --gamma` 查看 CP2K 输入设置"),
        )

    # Directory
    folder = rp
    scanned = scan_folder(folder)
    mokps = scanned["mokp"]
    if len(mokps) == 1:
        kdir, ksets, warns = _resolve_ks_dir(folder, ks_dir)
        return ResolvedInput(
            mode="kpoint", input_path=folder, folder=folder, mokp=mokps[0].resolve(),
            ks_dir=kdir, ks_sets=ksets, scanned=scanned, warnings=warns,
        )
    if len(mokps) > 1:
        names = [m.name for m in mokps]
        raise CLIError(
            "ambiguous_input",
            tr("目录 {0} 中找到 {1} 个 .mokp 文件", folder.name, len(mokps)),
            hint=tr("请直接指定其中一个 .mokp 文件：") + ", ".join(names),
        )

    gf = discover_gamma_folder(folder)
    missing = gf.missing_required()
    if not missing:
        return ResolvedInput(
            mode="gamma", input_path=folder, folder=folder, gamma_files=gf, scanned=scanned, warnings=[],
        )
    if allow_dos_only and (scanned["dos"] or scanned["pdos"]):
        return ResolvedInput(
            mode="dos_only", input_path=folder, folder=folder, scanned=scanned, warnings=[],
        )
    raise CLIError(
        "no_input_found",
        tr("目录 {0} 中未找到 .mokp 文件，且作为 Γ 点模式缺少以下文件：", folder) + tr("；").join(missing),
        hint=tr("k 点模式请参考 `CP2K_BondDOS template`；无 &KPOINTS 的 Γ 点模式请参考 `CP2K_BondDOS template --gamma`"),
    )


def _load_session(resolved: ResolvedInput, settings: SessionSettings | None = None,
                  periodic: str = "XYZ", ks_set: str | None = None, electrons=None,
                  max_unocc_ev: float | None = None, force_gamma: bool = False,
                  progress=None) -> BondSession:
    _check_periodic(periodic)
    sess = BondSession()
    if settings is not None:
        sess.settings = settings
    try:
        if force_gamma or resolved.mode == "gamma":
            el = _parse_electrons_value(electrons, True)
            sess.load_gamma(resolved.folder, periodic=periodic, electrons=el,
                            max_unocc_ev=max_unocc_ev, progress=progress)
        else:
            if ks_set is not None:
                if resolved.ks_dir is None:
                    raise CLIError("missing_data", tr("指定了 --ks-set，但未找到任何 KS CSR 文件夹"),
                                   hint=tr("请同时指定 --ks-dir"))
                sets = find_ks_sets(resolved.ks_dir)
                if ks_set not in sets:
                    raise CLIError("invalid_value", tr("未知的 --ks-set: {0!r}", ks_set),
                                   hint=tr("可选值：") + ("; ".join(sets) if sets else tr("无")))
            el = _parse_electrons_value(electrons, False)
            sess.load(resolved.mokp, resolved.ks_dir, ks_set=ks_set, periodic=periodic,
                      electrons=el, progress=progress)
    except CLIError:
        raise
    except MOKPError as exc:
        msg = str(exc)
        if isinstance(exc, SeveralKSSets):
            raise CLIError("ambiguous_input", msg, hint=tr("请用 --ks-set 指定其中一组 KS 文件"))
        raise CLIError("missing_data", msg)
    except FileNotFoundError as exc:
        raise CLIError("file_not_found", str(exc))
    except ValueError as exc:
        raise CLIError("invalid_value", str(exc))
    return sess


def expand_dos_inputs(patterns: list[str]) -> list[Path]:
    """Expand files, folders (non-recursive *.dos/*.pdos), and glob wildcards."""
    out: list[Path] = []
    seen: set[Path] = set()
    for raw in patterns:
        if glob.has_magic(raw):
            matches = sorted(Path(x) for x in glob.glob(raw) if Path(x).is_file())
            if not matches:
                raise CLIError("file_not_found", tr("通配符未匹配到任何文件: {0}", raw),
                               hint=tr("请确认路径与扩展名（.dos / .pdos）"))
            candidates = matches
        else:
            p = Path(raw)
            if not p.exists():
                raise CLIError("file_not_found", tr("文件或文件夹不存在: {0}", raw))
            if p.is_dir():
                sc = scan_folder(p)
                candidates = sc["dos"] + sc["pdos"]
                if not candidates:
                    raise CLIError("no_input_found", tr("文件夹中未找到 .dos 或 .pdos 文件: {0}", raw),
                                   hint=tr("请在 CP2K 输入的 &DFT/&PRINT 中添加 &DOS 段"))
            else:
                candidates = [p]
        for c in candidates:
            rc = c.resolve()
            if rc not in seen:
                seen.add(rc)
                out.append(rc)
    return out


# ------------------------------------------------------------------ commands

def _suggest_distance_range(structure) -> tuple[float, float]:
    try:
        hits = structure.neighbor_search(0.1, 6.0)
        if hits:
            d0 = hits[0][3]
            dmin = 0.1 if d0 < 0.6 else max(0.5, round(d0 * 0.85, 2))
            dmax = round(min(3.5, max(d0 * 1.25, d0 + 0.3)), 2)
            if dmax <= dmin:
                dmax = round(dmin + 0.5, 2)
            return dmin, dmax
    except Exception:
        pass
    return 0.5, 3.0


def inspect_path(path: str | Path, ks_dir: str | Path | None = None,
                 periodic: str = "XYZ", max_unocc_ev: float | None = None,
                 progress=None) -> dict[str, Any]:
    """Inspect a folder or .mokp file: contents, mode, system summary, checks, availability, suggestions."""
    p = Path(path)
    if not p.exists():
        raise CLIError("file_not_found", tr("路径不存在: {0}", p), hint=tr("请检查文件或文件夹路径"))
    rp = p.resolve()
    folder = rp if rp.is_dir() else rp.parent
    scanned = scan_folder(folder)
    files_info = {
        "counts": {k: len(v) for k, v in scanned.items()},
        "names": {k: [x.name for x in v] for k, v in scanned.items()},
    }
    has_dos = bool(scanned["dos"] or scanned["pdos"])
    warnings: list[str] = []

    try:
        resolved = resolve_input(rp, ks_dir=ks_dir, allow_dos_only=True)
    except CLIError as exc:
        if exc.code != "no_input_found":
            raise
        # Folder exists but contains no usable CP2K outputs
        reason = exc.message
        available = {
            k: {
                "available": False,
                "reason": reason,
                "cp2k_hint": tr("k 点模式运行 `template`；Γ 点模式运行 `template --gamma`"),
            }
            for k in ("cohp", "coop", "cobi", "pdos", "charges")
        }
        available["dos"] = {
            "available": False,
            "reason": tr("目录中没有 .dos 或 .pdos 文件"),
            "cp2k_hint": tr("在 CP2K 输入的 &DFT/&PRINT 中添加 &DOS 段"),
        }
        return {
            "data": {
                "path": str(rp),
                "folder": str(folder),
                "mode": "none",
                "files": files_info,
                "system": None,
                "checks": [],
                "checks_passed": None,
                "available": available,
                "suggested_commands": [["template", "--json"], ["template", "--gamma", "--json"]],
                "missing_reason": reason,
            },
            "files": [],
            "warnings": [],
            "exit_code": 0,
        }

    if resolved.mode == "dos_only":
        available = {
            k: {
                "available": False,
                "reason": tr("目录中只有 .dos/.pdos 文件，没有波函数/矩阵文件（.mokp 或 Γ 点 CSR+MOLog）"),
                "cp2k_hint": tr("k 点模式运行 `template`；Γ 点模式运行 `template --gamma`"),
            }
            for k in ("cohp", "coop", "cobi", "pdos", "charges")
        }
        available["dos"] = {"available": True, "reason": None, "cp2k_hint": None}
        dos_target = str(rp) if rp.is_file() else str(folder)
        return {
            "data": {
                "path": str(rp),
                "folder": str(folder),
                "mode": "dos_only",
                "files": files_info,
                "system": None,
                "checks": [],
                "checks_passed": None,
                "available": available,
                "suggested_commands": [["dos", dos_target, "--json"]],
            },
            "files": [],
            "warnings": [],
            "exit_code": 0,
        }

    warnings.extend(resolved.warnings or [])
    sess = _load_session(resolved, periodic=periodic, max_unocc_ev=max_unocc_ev, progress=progress)
    sysm = sess.system
    info = sess.summary()
    checks, checks_passed = _checks_payload(sysm.checks)
    warnings.extend(info["mesh_messages"] + info["warnings"])
    if not checks_passed:
        warnings.append(tr(_CHECK_FAIL_WARNING))

    elements_indices: dict[str, list[int]] = {}
    for a in sysm.d.atoms:
        elements_indices.setdefault(a.element, []).append(a.index)

    system_summary = {
        "formula": info["formula"],
        "atoms": info["atoms"],
        "elements": elements_indices,
        "nao": info["nao"],
        "nmo": info["nmo"],
        "nkp": info["nkp"],
        "nspins": info["nspins"],
        "mesh": info["mesh"],
        "mesh_tuple": list(sysm.mesh.mesh),
        "full_mesh": info["full_mesh"],
        "vbm_eV": info["vbm"],
        "cbm_eV": info["cbm"],
        "gap_eV": info["gap"],
        "partial_occupation": info["partial"],
        "electrons": info["electrons"],
        "energy_zero_eV": sess.eref,
        "energy_zero_note": sess.eref_note,
        "has_H": sysm.has_H,
        "has_S": sysm.has_S,
        "h_source": info["H"],
        "use_real_wfn": info["use_real_wfn"],
        "is_gamma_only": info["is_gamma_only"],
    }
    if resolved.mode == "kpoint":
        system_summary["mokp"] = str(resolved.mokp)
        system_summary["ks_dir"] = str(resolved.ks_dir) if resolved.ks_dir else None
        system_summary["ks_sets"] = resolved.ks_sets or []

    s_hint = (tr("在 &MO_KP 中添加 AO_EXPORT_TYPE OVERLAP_MATRIX") if resolved.mode == "kpoint"
              else tr("在 &DFT/&PRINT 中添加 &S_CSR_WRITE ON"))
    h_hint = (tr("在 &DFT/&PRINT 中添加 &KS_CSR_WRITE ON（REAL_SPACE F）") if resolved.mode == "kpoint"
              else tr("在 &DFT/&PRINT 中添加 &KS_CSR_WRITE ON"))

    available = {
        "cohp": {
            "available": bool(sysm.has_H),
            "reason": None if sysm.has_H else tr("缺少哈密顿/KS 矩阵 H(k)"),
            "cp2k_hint": None if sysm.has_H else h_hint,
        },
        "coop": {
            "available": bool(sysm.has_S),
            "reason": None if sysm.has_S else tr("缺少重叠矩阵 S(k)"),
            "cp2k_hint": None if sysm.has_S else s_hint,
        },
        "cobi": {
            "available": bool(sysm.has_S),
            "reason": None if sysm.has_S else tr("缺少重叠矩阵 S(k)"),
            "cp2k_hint": None if sysm.has_S else s_hint,
        },
        "pdos": {
            "available": bool(sysm.has_S),
            "reason": None if sysm.has_S else tr("缺少重叠矩阵 S(k)"),
            "cp2k_hint": None if sysm.has_S else s_hint,
        },
        "charges": {
            "available": bool(sysm.has_S),
            "reason": None if sysm.has_S else tr("缺少重叠矩阵 S(k)"),
            "cp2k_hint": None if sysm.has_S else s_hint,
        },
        "dos": {
            "available": has_dos,
            "reason": None if has_dos else tr("目录中没有 .dos 或 .pdos 文件"),
            "cp2k_hint": None if has_dos else tr("在 &DFT/&PRINT 中添加 &DOS 段"),
        },
    }

    target_str = str(resolved.input_path)
    dmin, dmax = _suggest_distance_range(sysm.structure)
    suggested: list[list[str]] = [
        ["bonds", target_str, "--dmin", f"{dmin:.2f}", "--dmax", f"{dmax:.2f}", "--json"]
    ]
    if sysm.has_H or sysm.has_S:
        cmd = ["cohp", target_str, "--auto", f"{dmin:.2f}", f"{dmax:.2f}"]
        if ks_dir is not None:
            cmd += ["--ks-dir", str(Path(ks_dir).resolve())]
        cmd.append("--json")
        suggested.append(cmd)
    if sysm.has_S:
        suggested.append(["pdos", target_str, "--json"])
        suggested.append(["charges", target_str, "--json"])
    if has_dos:
        suggested.append(["dos", str(folder), "--json"])

    return {
        "data": {
            "path": str(resolved.input_path),
            "folder": str(folder),
            "mode": resolved.mode,
            "files": files_info,
            "system": system_summary,
            "checks": checks,
            "checks_passed": checks_passed,
            "available": available,
            "suggested_commands": suggested,
        },
        "files": [],
        "warnings": _dedupe_warnings(warnings),
        "exit_code": 0,
    }


def _build_shells(bond_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    groups: dict[tuple[tuple[str, str], float], list[dict[str, Any]]] = {}
    for row in bond_rows:
        pair_els = tuple(sorted(row["elements"]))
        lbin = round(float(row["length_A"]), 2)
        groups.setdefault((pair_els, lbin), []).append(row)
    shells = []
    for (pair_els, lbin), items in sorted(groups.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        ds = [float(x["length_A"]) for x in items]
        sample = items[0]
        shells.append({
            "pair": f"{pair_els[0]}-{pair_els[1]}",
            "elements": list(pair_els),
            "length_bin_A": lbin,
            "length_A_mean": float(np.mean(ds)),
            "length_A_min": float(np.min(ds)),
            "length_A_max": float(np.max(ds)),
            "multiplicity": len(items),
            "sample_bond": {"a": sample["a"], "b": sample["b"], "R": sample["R"]},
        })
    return shells


def list_bonds(path: str | Path, dmin: float = 0.5, dmax: float = 3.0,
               elements: list[str] | None = None, atoms: str | None = None,
               periodic: str = "XYZ") -> dict[str, Any]:
    """Neighbor search without loading electronic matrices; returns bonds and shells."""
    if dmin < 0:
        raise CLIError("invalid_value", tr("--dmin 不能为负数: {0}", dmin))
    if dmax <= dmin:
        raise CLIError("invalid_value", tr("--dmax ({0}) 必须大于 --dmin ({1})", dmax, dmin))
    ea = eb = None
    if elements:
        if len(elements) > 2:
            raise CLIError("usage", tr("--elements 最多接受 2 个元素符号，实际给了 {0} 个", len(elements)))
        ea = [elements[0]]
        eb = [elements[1]] if len(elements) == 2 else None

    _check_periodic(periodic)
    resolved = resolve_input(path)
    from .kspace import Structure
    try:
        if resolved.mode == "gamma":
            cell, atom_objs, _ = read_structure_file(resolved.gamma_files.struct_file)
            if cell is None or not atom_objs:
                raise CLIError("missing_data", tr("结构文件 {0} 缺少晶胞或原子", resolved.gamma_files.struct_file))
        else:
            cell, atom_objs = read_mokp_structure(resolved.mokp)
    except CLIError:
        raise
    except (MOKPError, ValueError) as exc:
        raise CLIError("missing_data", str(exc))

    st = Structure(cell, atom_objs, parse_periodic(periodic))
    _check_elements(elements, st)
    subset = None
    if atoms:
        try:
            subset = parse_atom_selection(atoms, len(atom_objs), st)
        except ValueError as exc:
            raise CLIError("invalid_value", str(exc))

    el_counts: dict[str, int] = {}
    for a in atom_objs:
        el_counts[a.element] = el_counts.get(a.element, 0) + 1
    formula = " ".join(f"{k}{v}" for k, v in el_counts.items())

    hits = st.neighbor_search(dmin, dmax, ea, eb, subset)
    rows = []
    for idx, (a, b, R, d) in enumerate(hits, 1):
        rows.append({
            "index": idx,
            "a": int(a),
            "b": int(b),
            "elements": [st.symbol(a), st.symbol(b)],
            "label": f"{st.label(a)}–{st.label(b)} [{R[0]} {R[1]} {R[2]}]",
            "R": [int(x) for x in R],
            "length_A": float(d),
        })
    return {
        "data": {
            "path": str(resolved.input_path),
            "mode": resolved.mode,
            "formula": formula,
            "n_atoms": len(atom_objs),
            "dmin": float(dmin),
            "dmax": float(dmax),
            "periodic": periodic,
            "n_bonds": len(rows),
            "bonds": rows,
            "shells": _build_shells(rows),
        },
        "files": [],
        "warnings": _dedupe_warnings(resolved.warnings or []),
        "exit_code": 0,
    }


def compute_charges(path: str | Path, out: str | Path | None = None,
                    ks_dir: str | Path | None = None, periodic: str = "XYZ",
                    electrons=None, max_unocc_ev: float | None = None,
                    progress=None) -> dict[str, Any]:
    """Compute Mulliken/Löwdin charges (and UKS moments) per atom and totals."""
    resolved = resolve_input(path, ks_dir=ks_dir)
    sess = _load_session(resolved, periodic=periodic, electrons=electrons,
                         max_unocc_ev=max_unocc_ev, progress=progress)
    sysm = sess.system
    checks, checks_passed = _checks_payload(sysm.checks)
    warnings = list(resolved.warnings or []) + list(sysm.warnings) + list(sess.notes)
    if not checks_passed:
        warnings.append(tr(_CHECK_FAIL_WARNING))
    if not sysm.has_S:
        raise CLIError(
            "missing_data",
            tr("需要重叠矩阵 S(k) 才能计算 Mulliken / Löwdin 电荷"),
            hint=(tr("k 点模式请在 &MO_KP 中设置 AO_EXPORT_TYPE OVERLAP_MATRIX")
                  if resolved.mode == "kpoint" else tr("Γ 点模式请添加 &S_CSR_WRITE ON")),
        )
    if out is not None:
        _ensure_not_input([out], _session_input_paths(sess, [path]))

    pm, pl = sess.compute_populations(progress=progress)
    atoms_out = []
    for i, a in enumerate(sysm.d.atoms):
        entry = {
            "atom": a.index,
            "element": a.element,
            "z_eff": float(a.z_eff),
            "mulliken_pop": float(pm.atom_pop[:, i].sum()),
            "mulliken_charge": float(pm.charges[i]),
            "lowdin_pop": float(pl.atom_pop[:, i].sum()),
            "lowdin_charge": float(pl.charges[i]),
        }
        if sysm.ns == 2:
            entry["mulliken_moment"] = float(pm.moments[i])
            entry["lowdin_moment"] = float(pl.moments[i])
        atoms_out.append(entry)

    totals = {
        "z_eff_sum": float(sum(a.z_eff for a in sysm.d.atoms)),
        "mulliken_pop_sum": float(pm.atom_pop.sum()),
        "mulliken_charge_sum": float(pm.charges.sum()),
        "lowdin_pop_sum": float(pl.atom_pop.sum()),
        "lowdin_charge_sum": float(pl.charges.sum()),
    }
    if sysm.ns == 2:
        totals["mulliken_moment_sum"] = float(pm.moments.sum())
        totals["lowdin_moment_sum"] = float(pl.moments.sum())

    files = []
    if out is not None:
        op = Path(out)
        op.parent.mkdir(parents=True, exist_ok=True)
        with open(op, "w", newline="", encoding="utf-8-sig") as fh:
            wr = csv.writer(fh)
            head = ["atom", "element", "Z_eff", "Mulliken_pop", "Mulliken_charge",
                    "Loewdin_pop", "Loewdin_charge"]
            if sysm.ns == 2:
                head += ["Mulliken_moment", "Loewdin_moment"]
            wr.writerow(head)
            for row in atoms_out:
                vals = [
                    row["atom"], row["element"], row["z_eff"],
                    f"{row['mulliken_pop']:.5f}", f"{row['mulliken_charge']:.5f}",
                    f"{row['lowdin_pop']:.5f}", f"{row['lowdin_charge']:.5f}",
                ]
                if sysm.ns == 2:
                    vals += [f"{row['mulliken_moment']:.5f}", f"{row['lowdin_moment']:.5f}"]
                wr.writerow(vals)
        files.append(_file_entry(op, "charges_csv", tr("Mulliken / Löwdin 电荷与磁矩表 CSV")))

    return {
        "data": {
            "path": str(resolved.input_path),
            "mode": resolved.mode,
            "formula": sess.summary()["formula"],
            "nspins": sysm.ns,
            "checks": checks,
            "checks_passed": checks_passed,
            "atoms": atoms_out,
            "totals": totals,
        },
        "files": files,
        "warnings": _dedupe_warnings(warnings),
        "exit_code": 0,
    }


def _serialize_bond_results(sess: BondSession, limit: int) -> tuple[list[dict], list[dict], bool]:
    st = sess.system.structure
    sysm = sess.system
    spin_name = {0: "up", 1: "down"} if sysm.ns == 2 else {0: "total"}
    qs = sess.engine.quantities if sess.engine else []
    all_rows = []
    group_map: dict[tuple[tuple[str, str], float, str], list[tuple[Any, dict]]] = {}

    for idx, r in enumerate(sess.results, 1):
        b = r.bond
        ea, eb = st.symbol(b.a), st.symbol(b.b)
        skipped = r.status in ("aliased", "nonperiodic")
        integrals_out: dict[str, dict[str, float | None]] = {}
        minus_icohp = None
        for q in qs:
            q_label = QLABEL[q]
            raw_int = r.integrals.get(q, {})
            if skipped:
                integrals_out[q_label] = {k: None for k in raw_int}
            else:
                integrals_out[q_label] = {k: float(v) for k, v in raw_int.items()}
                if q == "cohp" and "total" in raw_int:
                    minus_icohp = float(-raw_int["total"])

        row: dict[str, Any] = {
            "index": idx,
            "label": b.label,
            "a": int(b.a),
            "b": int(b.b),
            "elements": [ea, eb],
            "R": [int(x) for x in b.r_raw],
            "length_A": float(b.length),
            "mode": b.mode,
            "status": r.status,
            "notes": list(r.notes),
            "integrals": integrals_out,
            "minus_ICOHP_eV": minus_icohp,
        }
        if r.channels_a:
            if skipped:
                row["orbital_integrals"] = None
            else:
                mats = {}
                for q in qs:
                    q_label = QLABEL[q]
                    mats[q_label] = {
                        spin_name[sp]: r.resolved_integrals[q][sp].tolist()
                        for sp in sess.engine.spins
                    }
                row["orbital_integrals"] = {
                    "channels_a": [na for na, _ in r.channels_a],
                    "channels_b": [nb for nb, _ in r.channels_b],
                    "matrices": mats,
                }
        all_rows.append(row)
        gkey = (tuple(sorted((ea, eb))), round(float(b.length), 2), b.mode)
        group_map.setdefault(gkey, []).append((r, row))

    groups_out = []
    for (pair_els, lbin, mode), items in sorted(group_map.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2])):
        ds = [float(row["length_A"]) for _, row in items]
        valid = [row for r, row in items if r.status not in ("aliased", "nonperiodic")]
        g_integrals: dict[str, Any] = {}
        for q in qs:
            q_label = QLABEL[q]
            if not valid:
                g_integrals[q_label] = None
                continue
            spin_keys = list(valid[0]["integrals"][q_label].keys())
            q_stats = {}
            for sk in spin_keys:
                vals = [row["integrals"][q_label][sk] for row in valid if row["integrals"][q_label][sk] is not None]
                if vals:
                    q_stats[sk] = {
                        "mean": float(np.mean(vals)),
                        "min": float(np.min(vals)),
                        "max": float(np.max(vals)),
                    }
                else:
                    q_stats[sk] = None
            g_integrals[q_label] = q_stats

        micohp_vals = [row["minus_ICOHP_eV"] for row in valid if row["minus_ICOHP_eV"] is not None]
        g_minus = (
            {
                "mean": float(np.mean(micohp_vals)),
                "min": float(np.min(micohp_vals)),
                "max": float(np.max(micohp_vals)),
            }
            if micohp_vals else None
        )
        groups_out.append({
            "pair": f"{pair_els[0]}-{pair_els[1]}",
            "elements": list(pair_els),
            "length_bin_A": lbin,
            "length_A_mean": float(np.mean(ds)),
            "length_A_min": float(np.min(ds)),
            "length_A_max": float(np.max(ds)),
            "mode": mode,
            "count": len(items),
            "computed_count": len(valid),
            "excluded_count": len(items) - len(valid),
            "integrals": g_integrals,
            "minus_ICOHP_eV": g_minus,
        })

    truncated = len(all_rows) > limit
    return all_rows[:limit], groups_out, truncated


def _gamma_convert_auto_to_pair(sess: BondSession, reqs: list[BondRequest], auto: dict | None):
    """Exact mirror of bonddos/gui/cohp_page.py lines 434-450 for Gamma-only systems."""
    for rq in reqs:
        if rq.mode != "PAIR" and rq.r is None:
            rq.mode = "PAIR"
            rq.all_images = False
    if auto is not None:
        st = sess.system.structure
        seen_pairs = {(rq.a, rq.b) for rq in reqs}
        for a, b, _R, _d in st.neighbor_search(
            auto.get("dmin", 0.0), auto["dmax"],
            auto.get("elements_a"), auto.get("elements_b"),
        ):
            if a != b and (a, b) not in seen_pairs and (b, a) not in seen_pairs:
                seen_pairs.add((a, b))
                reqs.append(BondRequest(a, b, mode="PAIR", resolve=bool(auto.get("resolve"))))
        auto = None
    return reqs, auto


def run_cohp(
    path: str | Path,
    *,
    bonds: list[str] | None = None,
    auto: tuple[float, float] | None = None,
    elements: list[str] | None = None,
    orbitals: bool = False,
    resolution: str = "l",
    basis: str = "ao",
    gauge: str = "ecov",
    spin: str = "auto",
    mode: str | None = None,
    fwhm: float = 0.2355,
    emin: float = -15.0,
    emax: float = 10.0,
    de: float = 0.01,
    ref: str = "auto",
    electrons=None,
    periodic: str = "XYZ",
    ks_dir: str | Path | None = None,
    ks_set: str | None = None,
    max_unocc_ev: float | None = None,
    out: str | Path = "./bonddos_out",
    prefix: str = "CP2K",
    no_files: bool = False,
    no_lobster: bool = False,
    origin: bool = False,
    limit: int = 50,
    check_only: bool = False,
    plot: bool = False,
    plot_fn=None,
    progress=None,
) -> dict[str, Any]:
    """Run k-point or Gamma-only COHP/COOP/COBI analysis from either a cohp.in file or flags."""
    if limit < 0:
        raise CLIError("invalid_value", tr("--limit 不能为负数: {0}", limit))
    if no_files and plot:
        raise CLIError("usage", tr("--no-files 不能与 --plot 同时使用"), hint=tr("如需保存图片请去掉 --no-files"))

    p = Path(path)
    if not p.exists():
        raise CLIError("file_not_found", tr("路径不存在: {0}", p), hint=tr("请检查配置文件、.mokp 或文件夹路径"))

    cfg_mode = is_config_file(p)
    warnings: list[str] = []

    if cfg_mode:
        try:
            cfg = parse_config(p)
            if "MOKP" not in cfg and "GAMMA_DIR" not in cfg:
                raise CLIError("invalid_value", tr("配置文件 {0} 中没有 MOKP 或 GAMMA_DIR", p.name),
                               hint=tr("参考 cohp.in.example，或不用配置文件：cohp <文件夹> --bond '1 2' --json"))
            sess, reqs, auto_spec = session_from_config(cfg, progress=progress)
        except MOKPError as exc:
            msg = str(exc)
            code = "file_not_found" if isinstance(exc, MOKPNotFound) else "missing_data"
            raise CLIError(code, msg)
        except ValueError as exc:
            raise CLIError("invalid_value", str(exc))
        out_target = Path(cfg["_dir"]) / cfg.get("OUTPUT_PREFIX", "results/CP2K")
        out_dir, out_prefix = out_target.parent, out_target.name
        lobster_files = cfg.get("LOBSTER_FILES", "T").upper().startswith("T")
        origin = cfg.get("ORIGIN_FILES", "F").upper().startswith("T")
        extra_inputs = [p]
    else:
        if not check_only and not bonds and auto is None:
            raise CLIError(
                "usage",
                tr("未指定要计算的键（请提供 --bond 或 --auto）"),
                hint=tr("可先运行 `CP2K_BondDOS bonds \"{0}\" --dmin 0.5 --dmax 3.5 --json` 查看近邻原子对和壳层距离", p),
            )
        if auto is not None:
            dmin, dmax = float(auto[0]), float(auto[1])
            if dmin < 0 or dmax <= dmin:
                raise CLIError("invalid_value", tr("--auto 距离范围无效: {0} {1}（需满足 0 <= dmin < dmax）", dmin, dmax))
        if elements and len(elements) > 2:
            raise CLIError("usage", tr("--elements 最多接受 2 个元素符号，实际给了 {0} 个", len(elements)))

        _check_grid(fwhm, emin, emax, de)
        settings = SessionSettings(
            basis=basis.lower(),
            quantities=("cohp", "coop", "cobi"),
            resolution=resolution.lower(),
            spins=spin.lower(),
            fwhm=float(fwhm),
            emin=float(emin),
            emax=float(emax),
            de=float(de),
            cohp_gauge=gauge.lower(),
        )
        _apply_ref(settings, ref)

        resolved = resolve_input(p, ks_dir=ks_dir)
        warnings.extend(resolved.warnings or [])
        sess = _load_session(
            resolved, settings=settings, periodic=periodic, ks_set=ks_set,
            electrons=electrons, max_unocc_ev=max_unocc_ev, progress=progress,
        )
        _check_elements(elements, sess.system.structure)
        is_gamma = bool(getattr(sess.system, "is_gamma_only", False))
        eff_mode = (mode or ("PAIR" if is_gamma else "IMAGE")).upper()
        try:
            reqs = [BondRequest.parse(b, eff_mode) for b in (bonds or [])]
        except ValueError as exc:
            raise CLIError("invalid_value", tr("无法解析 --bond: {0}", exc),
                           hint=tr("写原子编号，如 --bond '1 2'、'1 2 ALL'、'1 2 PAIR'、'1 2 -1 0 0 ORB'；"
                                "编号可用 inspect 或 bonds 查看，按元素找键请用 --auto 配合 --elements"))
        if orbitals:
            for rq in reqs:
                rq.resolve = True
        auto_spec = None
        if auto is not None:
            auto_spec = {"dmin": float(auto[0]), "dmax": float(auto[1]), "resolve": bool(orbitals)}
            if elements:
                auto_spec["elements_a"] = [elements[0]]
                auto_spec["elements_b"] = [elements[1]] if len(elements) == 2 else None
        if is_gamma:
            reqs, auto_spec = _gamma_convert_auto_to_pair(sess, reqs, auto_spec)
        out_dir, out_prefix = Path(out), prefix
        lobster_files = not no_lobster
        extra_inputs = []

    info = sess.summary()
    checks, checks_passed = _checks_payload(sess.system.checks)
    warnings.extend(info["mesh_messages"] + info["warnings"])
    if not checks_passed:
        warnings.append(tr(_CHECK_FAIL_WARNING))

    if check_only:
        return {
            "data": {
                "energy_zero_eV": sess.eref,
                "energy_zero_note": sess.eref_note,
                "settings": dict(sess.settings.__dict__),
                "system": info,
                "checks": checks,
                "checks_passed": checks_passed,
                "gauge_check": sess.gauge,
            },
            "files": [],
            "warnings": _dedupe_warnings(warnings),
            "exit_code": 0 if checks_passed else 2,
            "_session": sess,
        }

    try:
        sess.compute(reqs, auto_spec, progress=progress)
    except MinimalBasisError as exc:
        raise CLIError("invalid_value", str(exc), hint=tr("去掉 --basis minimal 即用默认的 AO 表象"))
    except ValueError as exc:
        msg = str(exc)
        code = "missing_data" if isinstance(exc, MissingData) else "invalid_value"
        raise CLIError(code, msg)

    warnings.extend(sess.notes)
    if not sess.system.has_H:
        warnings.append(tr("未提供 H(k)，本次结果不包含 COHP（仅计算了可用量）"))

    bond_rows, groups_out, truncated = _serialize_bond_results(sess, limit)

    files: list[dict[str, str]] = []
    if not no_files:
        in_paths = _session_input_paths(sess, extra_inputs)
        planned = _expected_export_paths(sess, out_dir, out_prefix, lobster_files, origin=origin)
        if plot:
            for q in (sess.engine.quantities if sess.engine else []):
                planned.append(out_dir / f"{out_prefix}_{QLABEL[q]}.png")
        _ensure_not_input(planned, in_paths)
        written = sess.export(out_dir, out_prefix, lobster_files=lobster_files, progress=progress, origin=origin)
        for wp in written:
            files.append(_describe_export_file(wp))
        if plot and plot_fn is not None:
            for pp in plot_fn(sess, out_dir, out_prefix):
                files.append(_describe_export_file(pp))

    eff_settings = {
        **sess.settings.__dict__,
        "cohp_gauge_effective": sess.engine.gauge if sess.engine else sess.settings.cohp_gauge,
        "minimal_basis": sess.minimal_info,
        "quantities_computed": list(sess.engine.quantities) if sess.engine else [],
    }
    return {
        "data": {
            "energy_zero_eV": sess.eref,
            "energy_zero_note": sess.eref_note,
            "settings": eff_settings,
            "system": info,
            "checks": checks,
            "checks_passed": checks_passed,
            "gauge_check": sess.gauge,
            "n_bonds": len(sess.results),
            "truncated": truncated,
            "limit": limit,
            "bonds": bond_rows,
            "groups": groups_out,
            "summary": summary_text(sess),
        },
        "files": files,
        "warnings": _dedupe_warnings(warnings),
        "exit_code": 0,
        "_session": sess,
        "_out_dir": out_dir,
        "_out_prefix": out_prefix,
    }


def run_gamma_check(folder: str | Path, periodic: str = "XYZ", electrons=None,
                    max_unocc_ev: float | None = None, progress=None) -> dict[str, Any]:
    """Load and check a Gamma-only CP2K folder."""
    p = Path(folder)
    if not p.exists():
        raise CLIError("file_not_found", tr("路径不存在: {0}", p))
    sess = BondSession()
    try:
        sess.load_gamma(p, periodic=periodic, electrons=electrons,
                        max_unocc_ev=max_unocc_ev, progress=progress)
    except MOKPError as exc:
        raise CLIError("no_input_found", str(exc), hint=tr("运行 `CP2K_BondDOS template --gamma` 查看 Γ 点模式所需输出"))
    except ValueError as exc:
        raise CLIError("invalid_value", str(exc))
    info = sess.summary()
    checks, checks_passed = _checks_payload(sess.system.checks)
    warnings = list(info["warnings"])
    if not checks_passed:
        warnings.append(tr(_CHECK_FAIL_WARNING))
    return {
        "data": {
            "system": info,
            "energy_zero_eV": sess.eref,
            "energy_zero_note": sess.eref_note,
            "checks": checks,
            "checks_passed": checks_passed,
        },
        "files": [],
        "warnings": _dedupe_warnings(warnings),
        "exit_code": 0 if checks_passed else 2,
        "_session": sess,
    }


def run_pdos(
    path: str | Path,
    *,
    group: list[str] | None = None,
    resolution: str = "l",
    method: str = "mulliken",
    fwhm: float = 0.1,
    emin: float = -15.0,
    emax: float = 10.0,
    de: float = 0.01,
    ref: str = "auto",
    periodic: str = "XYZ",
    occupied: bool = False,
    tdos: bool = False,
    out: str | Path = "atom_pdos.csv",
    stats: str | Path | None = None,
    charges: str | Path | None = None,
    plot: str | Path | None = None,
    plot_channels: str | None = None,
    gamma: bool = False,
    electrons=None,
    max_unocc_ev: float | None = None,
    progress=None,
) -> dict[str, Any]:
    """Compute atom/orbital-resolved PDOS, descriptors, and optional charges."""
    _check_grid(fwhm, emin, emax, de)
    settings = SessionSettings(fwhm=float(fwhm), emin=float(emin), emax=float(emax), de=float(de))
    _apply_ref(settings, ref)

    if gamma:
        p = Path(path)
        if not p.exists():
            raise CLIError("file_not_found", tr("路径不存在: {0}", p))
        resolved = ResolvedInput(mode="gamma", input_path=p.resolve(),
                                 folder=p.resolve() if p.is_dir() else p.resolve().parent)
    else:
        resolved = resolve_input(path)

    sess = _load_session(resolved, settings=settings, periodic=periodic, electrons=electrons,
                         max_unocc_ev=max_unocc_ev, force_gamma=gamma, progress=progress)
    sysm, st = sess.system, sess.system.structure
    checks, checks_passed = _checks_payload(sysm.checks)
    info = sess.summary()
    warnings = [w for w in (resolved.warnings or []) + info["mesh_messages"] + info["warnings"] if "KS" not in w]
    if not checks_passed:
        warnings.append(tr(_CHECK_FAIL_WARNING))
    if not sysm.has_S:
        raise CLIError(
            "missing_data",
            tr("需要 S(k)（MO_KP 的 AO_EXPORT_TYPE OVERLAP_MATRIX）"),
            hint=tr("k 点模式在 &MO_KP 中添加 AO_EXPORT_TYPE OVERLAP_MATRIX；Γ 点模式添加 &S_CSR_WRITE ON"),
        )

    out_paths = [out, stats, charges, plot]
    _ensure_not_input(out_paths, _session_input_paths(sess, [path]))

    specs = group or [f"{el}: {el}" for el in dict.fromkeys(a.element for a in sysm.d.atoms)]
    groups = []
    for spec in specs:
        name, _, sel = spec.partition(":")
        sel = sel.strip() or name.strip()
        try:
            idx = parse_atom_selection(sel, len(sysm.d.atoms), st)
        except ValueError as exc:
            raise CLIError("invalid_value", str(exc))
        groups.append(PDOSGroup(name.strip(), idx, resolution))

    grid, cur = sess.pdos(groups, method, True, occupied=occupied, progress=progress)
    spin_name = {0: "up", 1: "down"} if sysm.ns == 2 else {0: "total"}
    names = list(cur[0].keys())
    rows = []
    for g in groups:
        for ch, _ in group_ao_channels(sysm, g):
            e, w = stick_weights(sysm, g, method, ch)
            d = stick_descriptors(e, w, emin, emax, zero=sess.eref)
            nm = g.name if ch == "total" else f"{g.name}·{ch}"
            rows.append({"series": nm, "atoms": len(g.atoms), **d.as_dict()})

    files: list[dict[str, str]] = []
    out_p = Path(out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    with open(out_p, "w", newline="", encoding="utf-8-sig") as fh:
        wr = csv.writer(fh)
        wr.writerow(["E-Eref_eV"] + [f"{n}[{spin_name[sp]}]" for sp in cur for n in names])
        for row in np.column_stack([grid] + [cur[sp][n] for sp in cur for n in names]):
            wr.writerow([f"{x:.6g}" for x in row])
    files.append(_file_entry(out_p, "pdos_csv", tr("原子/轨道分辨 PDOS 曲线 CSV")))

    if stats:
        stats_p = Path(stats)
        stats_p.parent.mkdir(parents=True, exist_ok=True)
        keys = ["series", "atoms", "integral", "center", "width", "skewness", "kurtosis",
                "filling", "occ_integral", "occ_center"]
        with open(stats_p, "w", newline="", encoding="utf-8-sig") as fh:
            wr = csv.writer(fh)
            wr.writerow(keys)
            for r in rows:
                wr.writerow([r[k] if isinstance(r[k], (str, int)) else f"{r[k]:.6f}" for k in keys])
        files.append(_file_entry(stats_p, "stats_csv", tr("能带统计表 CSV")))

    if charges:
        ch_p = Path(charges)
        ch_p.parent.mkdir(parents=True, exist_ok=True)
        pm, pl = sess.compute_populations()
        with open(ch_p, "w", newline="", encoding="utf-8-sig") as fh:
            wr = csv.writer(fh)
            wr.writerow(["atom", "element", "Z_eff", "Mulliken_charge", "Loewdin_charge"] +
                        (["Mulliken_moment", "Loewdin_moment"] if sysm.ns == 2 else []))
            for i, a in enumerate(sysm.d.atoms):
                wr.writerow([a.index, a.element, a.z_eff, f"{pm.charges[i]:.5f}", f"{pl.charges[i]:.5f}"] +
                            ([f"{pm.moments[i]:.5f}", f"{pl.moments[i]:.5f}"] if sysm.ns == 2 else []))
        files.append(_file_entry(ch_p, "charges_csv", tr("Mulliken / Löwdin 电荷与磁矩表 CSV")))

    return {
        "data": {
            "path": str(resolved.input_path),
            "mode": resolved.mode,
            "formula": info["formula"],
            "energy_zero_eV": sess.eref,
            "energy_zero_note": sess.eref_note,
            "checks": checks,
            "checks_passed": checks_passed,
            "groups": [{"name": g.name, "atoms": [int(x) for x in g.atoms], "resolution": g.resolution}
                       for g in groups],
            "series": rows,
        },
        "files": files,
        "warnings": _dedupe_warnings(warnings),
        "exit_code": 0,
        "_session": sess,
        "_grid": grid,
        "_cur": cur,
        "_names": names,
    }


def run_dos(
    patterns: list[str],
    *,
    ref: str = "fermi",
    fwhm: float = 0.1,
    channels: str = "total,s,p,d,f",
    merge: bool = False,
    occupied: bool = False,
    scale: float = 1.0,
    emin: float | None = None,
    emax: float | None = None,
    out: str | Path | None = None,
    stats: str | Path | None = None,
    plot: str | Path | None = None,
) -> dict[str, Any]:
    """Read CP2K .dos/.pdos files (expanding folders and wildcards) and compute band statistics."""
    paths = expand_dos_inputs(patterns)
    _ensure_not_input([out, stats, plot], paths)

    pr = DosProject()
    pr.add_files([str(p) for p in paths])
    if not pr.data:
        raise CLIError("no_input_found", tr("未成功读取任何 DOS/PDOS 数据：") + tr("；").join(pr.errors))
    chans = tuple(x.strip() for x in channels.split(",") if x.strip())
    opt = DosOptions(reference=ref, fwhm=fwhm, channels=chans, merge=merge, occupied=occupied, scale=scale)
    series, warns = pr.build_series(pr.data, opt)
    rows = pr.statistics(series, emin, emax)

    files: list[dict[str, str]] = []
    if out:
        op = Path(out)
        op.parent.mkdir(parents=True, exist_ok=True)
        write_series_csv(op, series)
        files.append(_file_entry(op, "dos_csv", tr("DOS/PDOS 曲线 CSV")))
    if stats:
        sp = Path(stats)
        sp.parent.mkdir(parents=True, exist_ok=True)
        write_stats_csv(sp, rows)
        files.append(_file_entry(sp, "stats_csv", tr("DOS/PDOS 统计表 CSV")))

    notes = _dedupe_warnings(list(pr.notes) + list(warns))
    return {
        "data": {
            "inputs": [str(p) for p in paths],
            "statistics": rows,
            "notes": notes,
            "errors": list(pr.errors),
        },
        "files": files,
        "warnings": _dedupe_warnings(notes + list(pr.errors)),
        "exit_code": 0,
        "_series": series,
        "_errors": list(pr.errors),
    }


def run_merge_pdos(patterns: list[str], ref: str = "fermi", fwhm: float = 0.1,
                   out: str | Path = "merged_pdos.dat") -> dict[str, Any]:
    paths = expand_dos_inputs(patterns)
    _ensure_not_input([out], paths)
    pr = DosProject()
    pr.add_files([str(p) for p in paths])
    if not pr.data:
        raise CLIError("no_input_found", tr("未成功读取任何 PDOS 数据：") + tr("；").join(pr.errors))
    chans = tuple(c for c in pr.available_channels() if c in ("total", "s", "p", "d", "f"))
    series, warns = pr.build_series(pr.data, DosOptions(reference=ref, fwhm=fwhm, channels=chans, merge=True))
    op = Path(out)
    op.parent.mkdir(parents=True, exist_ok=True)
    write_series_csv(op, series)
    return {
        "data": {
            "inputs": [str(p) for p in paths],
            "n_datasets": len(pr.data),
            "n_series": len(series),
            "notes": _dedupe_warnings(list(pr.notes) + list(warns)),
        },
        "files": [_file_entry(op, "merged_pdos", tr("合并后的 PDOS 曲线"))],
        "warnings": _dedupe_warnings(list(pr.notes) + list(warns) + list(pr.errors)),
        "exit_code": 0,
    }


def run_band_center(patterns: list[str], ref: str = "fermi", fwhm: float = 0.1,
                    emin: float | None = None, emax: float | None = None,
                    out: str | Path = "band_center.dat") -> dict[str, Any]:
    paths = expand_dos_inputs(patterns)
    _ensure_not_input([out], paths)
    pr = DosProject()
    pr.add_files([str(p) for p in paths])
    if not pr.data:
        raise CLIError("no_input_found", tr("未成功读取任何 PDOS 数据：") + tr("；").join(pr.errors))
    chans = tuple(c for c in pr.available_channels() if c in ("total", "s", "p", "d", "f"))
    series, warns = pr.build_series(
        pr.data, DosOptions(reference=ref, fwhm=fwhm, channels=chans, merge=len(pr.data) > 1)
    )
    rows = pr.statistics(series, emin, emax)
    lines = [
        "=" * 62, f"{'Band Center (eV)':^62s}", "=" * 62,
        f"{'Orbital':10s}{'Spin':8s}{'All':>14s}{'Occupied(E<=0)':>18s}{'Width':>10s}",
    ]
    for r in rows:
        lines.append(f"{r['channel']:10s}{r['spin']:8s}{r['center']:14.6f}{r['occ_center']:18.6f}{r['width']:10.4f}")
    text = "\n".join(lines)
    op = Path(out)
    op.parent.mkdir(parents=True, exist_ok=True)
    op.write_text(text + "\n", encoding="utf-8")
    return {
        "data": {
            "inputs": [str(p) for p in paths],
            "statistics": rows,
            "notes": _dedupe_warnings(list(pr.notes) + list(warns)),
            "text": text,
        },
        "files": [_file_entry(op, "band_center", tr("能带中心报告文件"))],
        "warnings": _dedupe_warnings(list(pr.notes) + list(warns) + list(pr.errors)),
        "exit_code": 0,
    }


def run_template(mesh=(3, 3, 3), added_mos: int = 50, uks: bool = False, smear: bool = False,
                 dos: bool = True, gamma: bool = False, out: str | Path | None = None) -> dict[str, Any]:
    if gamma:
        text = cp2k_template_gamma(uks=uks, smear=smear, dos=dos)
    else:
        text = cp2k_template(mesh=tuple(mesh), added_mos=added_mos, uks=uks, smear=smear, dos=dos)
    files = []
    if out:
        op = Path(out)
        op.parent.mkdir(parents=True, exist_ok=True)
        op.write_text(text, encoding="utf-8")
        files.append(_file_entry(op, "cp2k_template", tr("CP2K 输入片段")))
    return {
        "data": {
            "mode": "gamma" if gamma else "kpoint",
            "mesh": None if gamma else list(mesh),
            "added_mos": None if gamma else int(added_mos),
            "uks": bool(uks),
            "smear": bool(smear),
            "dos": bool(dos),
            "text": text,
        },
        "files": files,
        "warnings": [],
        "exit_code": 0,
    }


def run_demo(folder: str | Path, uks: bool = False, metal: bool = False) -> dict[str, Any]:
    out_folder, *_ = generate_demo(folder, uks=uks, metal=metal)
    out_folder = Path(out_folder)
    cfg = out_folder / "cohp.in"
    cfg.write_text(
        "MOKP = cohp_mo-1_0.mokp\nKS_DIR = .\nPERIODIC = XYZ\nCOHP_BASIS = AO\nORBITAL_RESOLUTION = L\n"
        "FWHM_EV = 0.2\nEMIN_EV = -20\nEMAX_EV = 10\nEF_EV = auto\nBOND = 1 2 ORB\nBOND = 2 3 ALL\n"
        "AUTO_BONDS = 1.0 2.6\nOUTPUT_PREFIX = results/DEMO\n",
        encoding="utf-8",
    )
    files = [
        _file_entry(p, "demo_data", tr("合成演示文件 ({0})", p.name))
        for p in sorted(out_folder.iterdir()) if p.is_file()
    ]
    return {
        "data": {
            "folder": str(out_folder.resolve()),
            "config": str(cfg.resolve()),
            "uks": bool(uks),
            "metal": bool(metal),
        },
        "files": files,
        "warnings": [tr("这是合成紧束缚模型演示数据，不是 CP2K 计算结果")],
        "exit_code": 0,
    }
