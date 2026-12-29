"""Export tab-separated text tables ready for direct import into Origin."""
from __future__ import annotations

import math
from pathlib import Path

from .bonding import QLABEL
from .i18n import tr
from .mokp import MissingData
from .population import PDOSGroup


def _fmt_cell(val) -> str:
    if val is None:
        return ""
    if isinstance(val, str):
        return val
    try:
        x = float(val)
    except (TypeError, ValueError):
        return str(val)
    if not math.isfinite(x):
        return ""
    return f"{x:.8g}"


def write_origin(path, columns) -> Path:
    """Write an Origin-friendly UTF-8-BOM tab-separated text file.

    ``columns`` is a sequence of ``(long_name, unit, comment, values)`` tuples ordered X, Y, Y, ...
    The first three lines store long names, units, and comments; shorter columns are padded with
    empty cells and numeric values use ``%.8g``.
    """
    cols = list(columns)
    if not cols:
        raise ValueError(tr("至少需要一列数据"))
    long_names = [str(c[0]) for c in cols]
    units = [str(c[1]) for c in cols]
    comments = [str(c[2]) for c in cols]
    data_cols = [list(c[3]) for c in cols]
    nrows = max((len(c) for c in data_cols), default=0)

    lines = [
        "\t".join(long_names),
        "\t".join(units),
        "\t".join(comments),
    ]
    for i in range(nrows):
        row = [_fmt_cell(c[i]) if i < len(c) else "" for c in data_cols]
        lines.append("\t".join(row))

    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("\n".join(lines) + "\n", encoding="utf-8-sig")
    return p


def curves_for_origin(session, quantity: str = "cohp", sign: float = -1,
                      results=None, cumulative: bool = False) -> list[tuple[str, str, str, list[float]]]:
    """Build ``(long_name, unit, comment, values)`` columns for COHP/COOP/COBI curves."""
    if session.system is None or session.engine is None:
        raise ValueError(tr("session 尚未完成成键计算"))
    q = quantity.lower()
    if q not in session.engine.quantities:
        raise ValueError(tr("当前结果中不包含 {0}", q.upper()))

    grid = session.grid()
    res_list = session.results if results is None else list(results)
    spin_names = {0: "up", 1: "down"} if session.system.ns == 2 else {0: "total"}
    qname = QLABEL[q]
    prefix = ("−" if sign < 0 else "") + ("I" if cumulative else "") + qname
    unit_map = {
        ("cohp", False): "eV/eV", ("cohp", True): "eV",
        ("coop", False): "1/eV", ("coop", True): "e",
        ("cobi", False): "1/eV", ("cobi", True): "",
    }
    yunit = unit_map[(q, cumulative)]

    cols: list[tuple[str, str, str, list[float]]] = [
        ("E - E_ref", "eV", f"{session.eref_note} ({session.eref:.4f} eV)", grid.tolist())
    ]
    for r in res_list:
        if r.status in ("aliased", "nonperiodic"):
            continue
        _, cur = session.curves(r, q, cumulative=cumulative, grid=grid)
        for sp, y in cur.items():
            tag = spin_names[sp]
            comment = f"{r.bond.label} [{tag}] d={r.bond.length:.4f} A"
            cols.append((f"{prefix} {r.bond.label} ({tag})", yunit, comment, (float(sign) * y).tolist()))
    return cols


def pdos_for_origin(session, groups=None, method: str = "mulliken", include_tdos: bool = True,
                    occupied: bool = False) -> list[tuple[str, str, str, list[float]]]:
    """Build ``(long_name, unit, comment, values)`` columns for PDOS curves."""
    sysm = session.system
    if sysm is None:
        raise ValueError(tr("session 尚未加载体系数据"))
    if not sysm.has_S:
        raise MissingData(tr("需要重叠矩阵 S(k) 才能计算 PDOS"))

    if groups is None:
        by_el: dict[str, list[int]] = {}
        for a in sysm.d.atoms:
            by_el.setdefault(a.element, []).append(a.index)
        groups = [PDOSGroup(el, idxs, "l") for el, idxs in by_el.items()]

    grid, cur = session.pdos(groups, method=method, include_tdos=include_tdos, occupied=occupied)
    spin_names = {0: "up", 1: "down"} if sysm.ns == 2 else {0: "total"}
    cols: list[tuple[str, str, str, list[float]]] = [
        ("E - E_ref", "eV", f"{session.eref_note} ({session.eref:.4f} eV)", grid.tolist())
    ]
    for sp in cur:
        tag = spin_names[sp]
        for name, y in cur[sp].items():
            comment = f"{method} {tag}" + (" (occupied)" if occupied else "")
            cols.append((f"{name} ({tag})", "states/eV", comment, y.tolist()))
    return cols
