"""Command line interface.

  CP2K_BondDOS                         -> start the GUI
  CP2K_BondDOS inspect PATH [--json]   -> inspect folder/.mokp, checks, availability, suggested commands
  CP2K_BondDOS bonds PATH --dmin A --dmax B [--json] -> neighbour list and coordination shells
  CP2K_BondDOS cohp PATH_OR_CONFIG [options]         -> k-point or Gamma COHP/COOP/COBI, charges, PDOS, LOBSTER files
  CP2K_BondDOS env PATH                              -> coordination, bond strengths, distortion, band centres
  CP2K_BondDOS compare PATH PATH...                  -> the same bonds in several calculations
  CP2K_BondDOS pdos PATH [--group ...]               -> atom/orbital PDOS, band centres, charges
  CP2K_BondDOS charges PATH [--out FILE]             -> Mulliken/Löwdin charges (and UKS moments)
  CP2K_BondDOS dos PATH... [options]                 -> CP2K DOS/PDOS curves and band statistics
  CP2K_BondDOS merge_pdos PATH...                    -> merged_pdos.dat
  CP2K_BondDOS band_center PATH...                   -> band_center.dat
  CP2K_BondDOS gamma-check FOLDER                    -> check & diagonalise Gamma-only folder
  CP2K_BondDOS demo FOLDER                           -> synthetic MO_KP/KS test data
  CP2K_BondDOS template [--gamma --uks --smear ...]  -> what to add to the CP2K input
  CP2K_BondDOS describe                              -> machine-readable CLI description (always JSON)
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import re
import sys
import traceback
from pathlib import Path

from . import __version__
from .i18n import LANGUAGES, language, set_language, tr, tr_all


class _LazyAPI:
    """bonddos.api, imported on first use.

    The GUI start-up path goes through this module and must stay light: numpy and the analysis code are
    loaded behind the splash window (see gui/splash.py).
    """

    def __getattr__(self, name):
        from . import api as module
        return getattr(module, name)


api = _LazyAPI()


def _analysis():
    from . import analysis
    return analysis


_SUBCOMMANDS = (
    "inspect", "bonds", "cohp", "env", "compare", "charges", "pdos", "dos",
    "merge_pdos", "band_center", "template", "gamma-check", "demo", "describe",
)
_COHP_CONFIG_ALLOWED_FLAGS = {"--check", "--plot", "--json", "--limit", "--no-files", "--debug", "-h", "--help"}


class _ArgparseError(Exception):
    pass


class _JsonArgumentParser(argparse.ArgumentParser):
    """ArgumentParser subclass that raises instead of exiting in JSON mode."""

    json_mode: bool = False

    def error(self, message):
        if self.json_mode:
            raise _ArgparseError(message)
        super().error(message)


def _set_parser_json_mode(parser: argparse.ArgumentParser, enabled: bool) -> None:
    if isinstance(parser, _JsonArgumentParser):
        parser.json_mode = enabled
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for sub in action.choices.values():
                _set_parser_json_mode(sub, enabled)


def _configure_streams() -> None:
    """Prevent UnicodeEncodeError on non-UTF-8 piped stdout/stderr (e.g. Windows GBK)."""
    for name in ("stdout", "stderr"):
        stream = getattr(sys, name, None)
        if stream is None or not hasattr(stream, "reconfigure"):
            continue
        try:
            if hasattr(stream, "isatty") and stream.isatty():
                continue
            stream.reconfigure(errors="replace")
        except Exception:
            pass


def _detect_command(argv: list[str]) -> str | None:
    for tok in argv:
        if tok == "--":
            break
        if tok.startswith("-"):
            continue
        return tok if tok in _SUBCOMMANDS else None
    return None


def _json_flag_last(argv: list[str]) -> list[str]:
    """Accept --json / --debug before the subcommand too (`cp2k-bonddos --json inspect DIR`)."""
    n = next((i for i, tok in enumerate(argv) if not tok.startswith("-")), len(argv))
    front = [t for t in argv[:n] if t in ("--json", "--debug")]
    if n == len(argv) or not front:
        return argv
    return [t for t in argv[:n] if t not in front] + argv[n:n + 1] + front + argv[n + 1:]


def _split_lang(argv: list[str]) -> tuple[list[str], str | None]:
    """Take ``--lang en`` / ``--lang=en`` out of any position: the help texts depend on it, so it is needed first."""
    out, lang, i = [], None, 0
    while i < len(argv):
        t = argv[i]
        if t == "--lang" and i + 1 < len(argv):
            lang, i = argv[i + 1], i + 1
        elif t.startswith("--lang="):
            lang = t.split("=", 1)[1]
        else:
            out.append(t)
        i += 1
    return out, lang


def _fmt_check(value) -> str:
    return "nan" if value is None else f"{value:.3e}"


def _write_json(stream, payload: dict) -> None:
    enc = (getattr(stream, "encoding", None) or "").lower().replace("-", "")
    ensure_ascii = not enc.startswith("utf8")
    text = json.dumps(api.sanitize_json(payload), ensure_ascii=ensure_ascii, allow_nan=False)
    stream.write(text + "\n")
    if hasattr(stream, "flush"):
        stream.flush()


def _progress_fn(json_mode: bool):
    if json_mode:
        return None

    def _progress(f, text):
        if not sys.stderr.isatty():      # redirected to a log file / job script: no carriage-return spam
            return
        sys.stderr.write(f"\r[{f * 100:5.1f}%] {text[:60]:60s}")
        sys.stderr.flush()

    return _progress


# ------------------------------------------------------------------ plotting helpers

def _legend_outside(fig):
    """Put one de-duplicated legend to the right of the first panel (keeps the curves unobstructed)."""
    ax = fig.axes[0]
    handles, labels = ax.get_legend_handles_labels()
    for a in fig.axes:
        if a.get_legend() is not None:
            a.get_legend().remove()
    try:
        fig.tight_layout()    # redo the layout without the in-axes legend (a long one had shrunk the axes)
    except Exception:
        pass
    uniq = {}
    for h, lab in zip(handles, labels):
        uniq.setdefault(lab, h)
    if uniq:                  # placed outside; savefig(bbox_inches="tight") enlarges the canvas for it
        ncol = 1 if len(uniq) <= 14 else 2
        ax.legend(list(uniq.values()), list(uniq.keys()), loc="upper left", bbox_to_anchor=(1.01, 1.0),
                  frameon=False, fontsize=9, borderaxespad=0.0, ncol=ncol)


def _save_cohp_plots(sess, folder, prefix, max_bonds=8):
    """PNG per quantity (−COHP / COOP / COBI + integrals); symmetry-equivalent bonds are drawn once."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .bonding import QLABEL
    from .plotting import draw_cohp, PlotStyle, apply_rc
    apply_rc()
    st = sess.system.structure
    pick, seen = [], set()
    for r in sess.results:
        if r.status in ("aliased", "nonperiodic"):
            continue
        key = (r.bond.mode, tuple(sorted((st.symbol(r.bond.a), st.symbol(r.bond.b)))), round(r.bond.length, 2))
        if key not in seen:
            seen.add(key)
            pick.append(r)
    spin_name = {0: "up", 1: "down"} if sess.system.ns == 2 else {0: "total"}
    out = []
    for q in sess.engine.quantities:
        curves, cumul = [], []
        for r in pick[:max_bonds]:
            g, c = sess.curves(r, q)
            _, ci = sess.curves(r, q, cumulative=True)
            lab = f"{r.bond.label} ({r.bond.length:.2f} Å)"
            for sp in c:
                curves.append(dict(label=lab, x=g, y=c[sp], spin=spin_name[sp]))
                cumul.append(dict(label=lab, x=g, y=ci[sp], spin=spin_name[sp]))
        if not curves:
            continue
        fig = plt.figure(figsize=(6.4, 5.6), dpi=150)
        draw_cohp(fig, curves, cumul, PlotStyle(xmin=sess.settings.emin, xmax=sess.settings.emax), QLABEL[q], True, True)
        p = Path(folder) / f"{prefix}_{QLABEL[q]}.png"
        _legend_outside(fig)
        fig.savefig(p, dpi=200, bbox_inches="tight")
        plt.close(fig)
        out.append(p)
    return out


def _save_pdos_plot(sess, grid, cur, names, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plotting import draw_lines, PlotStyle, apply_rc
    apply_rc()
    sysm = sess.system
    spin_plot = {0: "alpha", 1: "beta"} if sysm.ns == 2 else {0: "none"}
    want = [w.strip() for w in (args.plot_channels or "").split(",") if w.strip()]

    def keep(n):
        if n == "TDOS":
            return args.tdos
        if not want:
            return True
        ch = n.split("·", 1)[1] if "·" in n else "total"
        return any(ch == w or (w != "total" and ch.startswith(w)) for w in want)

    series = [dict(label=n, x=grid, y=cur[sp][n], spin=spin_plot[sp]) for sp in cur for n in names if keep(n)]
    fig = plt.figure(figsize=(6.4, 4.2), dpi=150)
    draw_lines(fig, series, PlotStyle(xmin=args.emin, xmax=args.emax))
    _legend_outside(fig)
    fig.savefig(args.plot, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return Path(args.plot)


def _save_dos_plot(series, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plotting import draw_lines, PlotStyle, apply_rc
    apply_rc()
    fig = plt.figure(figsize=(6.4, 4.2), dpi=150)
    draw_lines(
        fig,
        [dict(label=re.sub(r"\[(alpha|beta)\]", "", f"{s.name}·{s.channel}"), x=s.x, y=s.y, spin=s.spin)
         for s in series],
        PlotStyle(xmin=args.emin, xmax=args.emax),
    )
    _legend_outside(fig)
    fig.savefig(args.plot, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return Path(args.plot)


# ------------------------------------------------------------------ cohp flag guard

def _explicit_cohp_flags(argv: list[str], parser: argparse.ArgumentParser) -> list[str]:
    """Return option flags explicitly passed to `cohp` (respecting option argument counts)."""
    try:
        idx = argv.index("cohp") + 1
    except ValueError:
        return []
    sub = None
    for act in parser._actions:
        if isinstance(act, argparse._SubParsersAction):
            sub = act.choices.get("cohp")
            break
    if sub is None:
        return []

    opt_nargs: dict[str, int | str | None] = {}
    for act in sub._actions:
        for opt in act.option_strings:
            opt_nargs[opt] = act.nargs

    found: list[str] = []
    i = idx
    while i < len(argv):
        tok = argv[i]
        if tok == "--":
            break
        if tok.startswith("-"):
            opt_name = tok.split("=", 1)[0]
            has_eq = "=" in tok
            if opt_name in opt_nargs:
                found.append(opt_name)
                nargs = opt_nargs[opt_name]
                if not has_eq:
                    if nargs == 0:
                        pass
                    elif isinstance(nargs, int):
                        i += nargs
                    elif nargs is None:
                        i += 1
                    elif nargs in ("+", "*"):
                        while i + 1 < len(argv) and not argv[i + 1].startswith("-"):
                            i += 1
        i += 1
    return found


# ------------------------------------------------------------------ describe builder

def _type_name(action: argparse.Action) -> str:
    if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction, argparse._CountAction)):
        return "bool"
    if action.type is int:
        return "int"
    if action.type is float:
        return "float"
    if action.type in (str, str.lower, str.upper):
        return "str"
    if callable(action.type):
        return getattr(action.type, "__name__", "str")
    return "str"


def _describe_payload(parser: argparse.ArgumentParser) -> dict:
    commands = []
    for action in parser._actions:
        if not isinstance(action, argparse._SubParsersAction):
            continue
        help_map = {ca.dest: ca.help for ca in action._choices_actions}
        for name, sub in action.choices.items():
            args_info = []
            for a in sub._actions:
                if isinstance(a, argparse._HelpAction):
                    continue
                is_pos = not a.option_strings
                default = None if a.default is argparse.SUPPRESS else a.default
                required = is_pos if a.nargs not in ("?", "*") else False
                if not is_pos:
                    required = bool(a.required)
                args_info.append({
                    "name": a.dest,
                    "flags": list(a.option_strings),
                    "positional": is_pos,
                    "required": required,
                    "type": _type_name(a),
                    "default": default,
                    "choices": list(a.choices) if a.choices is not None else None,
                    "nargs": a.nargs,
                    "repeatable": isinstance(a, argparse._AppendAction),
                    "help": a.help or "",
                })
            commands.append({
                "name": name,
                "help": help_map.get(name) or sub.description or "",
                "arguments": args_info,
            })
    return {
        "name": "CP2K BondDOS",
        "version": __version__,
        "schema": api.SCHEMA,
        "invocation": tr_all(api.INVOCATION),
        "commands": commands,
        "error_codes": tr_all(api.ERROR_CODES),
        "exit_codes": tr_all(api.EXIT_CODES),
        "conventions": tr_all(api.CONVENTIONS),
        "bond_status": tr_all(api.BOND_STATUS),
        "bond_syntax": tr_all(api.BOND_SYNTAX),
        "workflow": tr_all(api.WORKFLOW),
    }


# ------------------------------------------------------------------ command handlers

def cmd_inspect(args, json_mode=False, raw_argv=None, parser=None):
    res = api.inspect_path(args.path, ks_dir=args.ks_dir, periodic=args.periodic,
                           max_unocc_ev=args.max_unocc_ev, progress=_progress_fn(json_mode))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        d = res["data"]
        print(tr("路径: {0}", d['path']))
        print(tr("检测模式: {0}", d['mode']))
        counts = ", ".join(f"{k}={v}" for k, v in d["files"]["counts"].items())
        print(tr("文件计数: {0}", counts))
        if d["system"]:
            info = d["system"]
            print(tr("体系: {0}  原子 {1}  AO {2}  MO {3}  "
                  "k 点 {4} (网格 {5})  自旋 {6}  H: {7}", info['formula'], info['atoms'], info['nao'], info['nmo'], info['nkp'], info['mesh'], info['nspins'], info['h_source']))
            print(tr("能量零点: {0:.6f} eV ({1})", info['energy_zero_eV'], info['energy_zero_note']))
            for c in d["checks"]:
                print(f"  [{'OK' if c['ok'] else '!!'}] {c['name']}: {_fmt_check(c['value'])} {c['note'] if not c['ok'] else ''}")
        avail = ", ".join(f"{k}={tr('可') if v['available'] else tr('否')}" for k, v in d["available"].items())
        print(tr("可用分析: {0}", avail))
        for w in res["warnings"]:
            print(tr("  警告:"), w)
    return res


def cmd_bonds(args, json_mode=False, raw_argv=None, parser=None):
    res = api.list_bonds(args.path, dmin=args.dmin, dmax=args.dmax, elements=args.elements,
                         atoms=args.atoms, periodic=args.periodic)
    if not json_mode:
        d = res["data"]
        print(tr("体系: {0} ({1} 原子, 模式 {2})  范围 {3}–{4} Å  共 {5} 根键", d['formula'], d['n_atoms'], d['mode'], d['dmin'], d['dmax'], d['n_bonds']))
        for s in d["shells"]:
            print(tr("  壳层 {0:8s}  d≈{1:.4f} Å  重数 {2}", s['pair'], s['length_A_mean'], s['multiplicity']))
        for b in d["bonds"][:50]:
            print(f"{b['index']:4d}  {b['label']:28s}  d={b['length_A']:.4f} Å")
        if d["n_bonds"] > 50:
            print(tr("  ...（共 {0} 根，仅显示前 50 根）", d['n_bonds']))
    return res


def cmd_charges(args, json_mode=False, raw_argv=None, parser=None):
    res = api.compute_charges(args.path, out=args.out, ks_dir=args.ks_dir, periodic=args.periodic,
                              electrons=args.electrons, max_unocc_ev=args.max_unocc_ev,
                              progress=_progress_fn(json_mode))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        d = res["data"]
        print(tr("体系: {0}  自旋 {1}", d['formula'], d['nspins']))
        head = f"{'atom':>4s} {'el':>3s} {'Z_eff':>6s} {'Mulliken':>10s} {'Loewdin':>10s}"
        if d["nspins"] == 2:
            head += f" {'M_mom':>9s} {'L_mom':>9s}"
        print(head)
        for a in d["atoms"]:
            line = f"{a['atom']:4d} {a['element']:>3s} {a['z_eff']:6.2f} {a['mulliken_charge']:10.5f} {a['lowdin_charge']:10.5f}"
            if d["nspins"] == 2:
                line += f" {a['mulliken_moment']:9.5f} {a['lowdin_moment']:9.5f}"
            print(line)
        t = d["totals"]
        tot_line = f"{'SUM':>4s} {'':>3s} {t['z_eff_sum']:6.2f} {t['mulliken_charge_sum']:10.5f} {t['lowdin_charge_sum']:10.5f}"
        if d["nspins"] == 2:
            tot_line += f" {t['mulliken_moment_sum']:9.5f} {t['lowdin_moment_sum']:9.5f}"
        print(tot_line)
        for f in res["files"]:
            print(tr("电荷 ->"), f["path"])
        for w in res["warnings"]:
            print(tr("  警告:"), w)
    return res


def cmd_cohp(args, json_mode=False, raw_argv=None, parser=None):
    target = Path(args.config)
    if target.is_file() and api.is_config_file(target) and raw_argv is not None and parser is not None:
        bad = [fl for fl in _explicit_cohp_flags(raw_argv, parser) if fl not in _COHP_CONFIG_ALLOWED_FLAGS]
        if bad:
            raise api.CLIError(
                "usage",
                tr("使用配置文件 {0} 时不能同时指定选项: {1}", target.name, ', '.join(dict.fromkeys(bad))),
                hint=tr("配置文件模式下只允许 --check / --plot / --json / --limit / --no-files"),
            )

    res = api.run_cohp(
        args.config,
        bonds=args.bond,
        auto=tuple(args.auto) if args.auto is not None else None,
        elements=args.elements,
        orbitals=args.orbitals,
        resolution=args.resolution,
        basis=args.basis,
        gauge=args.gauge,
        spin=args.spin,
        mode=args.mode,
        fwhm=args.fwhm,
        emin=args.emin,
        emax=args.emax,
        de=args.de,
        ref=args.ref,
        electrons=args.electrons,
        periodic=args.periodic,
        ks_dir=args.ks_dir,
        ks_set=args.ks_set,
        max_unocc_ev=args.max_unocc_ev,
        out=args.out,
        prefix=args.prefix,
        no_files=args.no_files,
        no_lobster=args.no_lobster,
        origin=args.origin,
        limit=args.limit,
        check_only=args.check,
        plot=args.plot,
        plot_fn=_save_cohp_plots,
        progress=_progress_fn(json_mode),
    )

    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        sess = res.get("_session")
        info = res["data"]["system"]
        print(tr("体系: {0}  原子 {1}  AO {2}  MO {3}  "
              "k 点 {4} (网格 {5})  自旋 {6}  H: {7}", info['formula'], info['atoms'], info['nao'], info['nmo'], info['nkp'], info['mesh'], info['nspins'], info['H']))
        print(tr("能量零点: {0:.6f} eV ({1})", sess.eref, sess.eref_note))
        for c in sess.system.checks:
            print(f"  [{'OK' if c.ok else '!!'}] {c.name}: {c.value:.3e} {c.note if not c.ok else ''}")
        if sess.gauge.get("available"):
            print(tr("  相位约定检查: score(+)={0:.3g} score(−)={1:.3g} "
                  "{2}", sess.gauge['score_plus'], sess.gauge['score_minus'], tr('一致') if sess.gauge['consistent'] else tr('不一致!')))
        for w in info["mesh_messages"] + info["warnings"]:
            print(tr("  警告:"), w)
        if args.check:
            return res
        for w in sess.notes:
            if w not in info["warnings"]:
                print(tr("  警告:"), w)
        if sess.engine.gauge != "raw":
            print(tr("COHP 规范: {0}", sess.engine.gauge.upper()))
        for i, r in enumerate(sess.results, 1):
            I = r.integrals
            parts = [f"{k.upper()}={v['total']:.4f}" for k, v in I.items()]
            print(f"{i:4d} {r.bond.label:28s} d={r.bond.length:.4f} Å  {'  '.join(parts)}  {r.status}")
        print("\n" + res["data"]["summary"] + "\n")
        if not args.no_files:
            non_plot = [f for f in res["files"] if f["kind"] != "plot_png"]
            print(tr("已写出 {0} 个文件到 {1}", len(non_plot), res.get('_out_dir')))
            for f in res["files"]:
                if f["kind"] == "plot_png":
                    print(tr("图片 ->"), f["path"])
    return res


def _num(v, fmt):
    return format("–", ">" + fmt.lstrip("+").split(".")[0]) if v is None else format(v, fmt)


def cmd_env(args, json_mode=False, raw_argv=None, parser=None):
    res = _analysis().run_env(args.path, elements=args.elements, tol=args.tol, basis=args.basis, gauge=args.gauge,
                              ref=args.ref, window=tuple(args.window), anion=args.anion, periodic=args.periodic,
                              ks_dir=args.ks_dir, out=args.out, progress=_progress_fn(json_mode))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        d = res["data"]
        print(tr("原子    配位             平均键长(Å)  −ICOHP平均(eV)  −ICOHP总和  ICOBI平均  有效配位数  不对称度  反键占比  畸变指数"))
        for r in d["environments"]:
            print(f"{r['element'] + str(r['atom']):7s} {r['polyhedron']:14s} {_num(r['distance_mean_A'], '9.4f')} "
                  f"{_num(r['minus_ICOHP_mean_eV'], '13.4f')} {_num(r['minus_ICOHP_sum_eV'], '12.4f')} "
                  f"{_num(r['ICOBI_mean'], '9.4f')} {_num(r['effective_CN'], '10.2f')} {_num(r['asymmetry'], '9.3f')} "
                  f"{_num(r['antibonding_share'], '9.3f')} {_num(r['distortion_index'], '9.4f')}")
        lo, hi = d["band_center_window_eV"]
        for c in d["band_centers"]:
            print(tr("{0} {1} 带中心 ({2}): {3} eV", c['element'], c['orbital'], c['spin'], _num(c['center_eV'], '.3f'))
                  + (tr("，减去 p 带中心 {0:.3f} eV", c['minus_p_center_eV']) if c.get("minus_p_center_eV") is not None else "")
                  + tr("（窗口 {0:g} 到 {1:g} eV）", lo, hi))
        for w in res["warnings"]:
            print(tr("  警告:"), w)
        for f in res["files"]:
            print(tr("表格 ->"), f["path"])
    return res


def cmd_compare(args, json_mode=False, raw_argv=None, parser=None):
    lo, hi = args.auto if args.auto else (None, None)
    res = _analysis().run_compare(args.paths, labels=args.labels, dmin=lo, dmax=hi, elements=args.elements,
                                  basis=args.basis, gauge=args.gauge, periodic=args.periodic, bin_width=args.bin,
                                  out=args.out, plot=args.plot, quantity=args.quantity,
                                  progress=_progress_fn(json_mode))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        for row in res["_comparison"].rows:
            print(tr("{0}  第 {1} 组", row.pair, row.shell))
            for c in row.cases:
                print(tr("    {0:20s} {1:4d} 根  d={2} Å  "
                      "−ICOHP={3} eV  ICOBI={4}  "
                      "与第一个之差 {5} eV / {6}", c.label, c.n_bonds, _num(c.length.mean, '7.4f'), _num(c.minus_icohp.mean, '8.4f'), _num(c.icobi.mean, '7.4f'), _num(c.diff.get('minus_icohp'), '+8.4f'), _num(c.diff.get('icobi'), '+7.4f')))
        for w in res["warnings"]:
            print(tr("  警告:"), w)
        for f in res["files"]:
            print(tr("输出 ->"), f["path"])
    return res


def cmd_bands(args, json_mode=False, raw_argv=None, parser=None):
    res = _analysis().run_bands(args.path, kpath=args.kpath, groups=args.group, bonds=args.bond, basis=args.basis,
                                method=args.method, spacing=args.spacing, ref=args.ref, periodic=args.periodic,
                                ks_dir=args.ks_dir, reference=args.compare, emin=args.emin, emax=args.emax,
                                out=None if args.no_files else args.out, prefix=args.prefix, plot=args.plot,
                                progress=_progress_fn(json_mode))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        d = res["data"]
        print(tr("能带: {0} 条，{1} 个点，路径 ", d['n_bands'], d['n_points']) + " – ".join(t["label"] for t in d["path"]))
        print(tr("能量零点: {0:.4f} eV（{1}）", d['energy_zero_eV'], d['energy_zero_note']))
        if d["estimated_error_eV"] is not None:
            print(tr("插值误差估计（占据能带）: {0:.3f} eV", d['estimated_error_eV']))
        for g in d["band_edges_on_path"]:
            print(tr("[{0}] 价带顶 {1:.3f} eV，在 {2}", g['spin'], round(g['vbm_eV'], 3) + 0.0, g['vbm_at'])
                  + (tr("；导带底 {0:.3f} eV，在 {1}；{2}带隙 "
                     "{3:.3f} eV（只看路径上的点）", g['cbm_eV'], g['cbm_at'], tr('直接') if g['direct'] else tr('间接'), g['gap_eV']) if g["gap_eV"] is not None else ""))
        if d["comparison_with_cp2k"]:
            c = d["comparison_with_cp2k"]
            print(tr("与 CP2K 自己的能带比较（占据能带，{0} 个点）: 最大差 {1:.4f} eV，均方根 {2:.4f} eV", c['n_points'], c['occupied_max_eV'], c['occupied_rms_eV']))
        for w in res["warnings"]:
            print(tr("  警告:"), w)
        for f in res["files"]:
            print(tr("输出 ->"), f["path"])
    return res


def cmd_pdos(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_pdos(
        args.mokp,
        group=args.group,
        resolution=args.resolution,
        method=args.method,
        fwhm=args.fwhm,
        emin=args.emin,
        emax=args.emax,
        de=args.de,
        ref=args.ref,
        periodic=args.periodic,
        occupied=args.occupied,
        tdos=args.tdos,
        out=args.out,
        stats=args.stats,
        charges=args.charges,
        plot=args.plot,
        plot_channels=args.plot_channels,
        gamma=getattr(args, "gamma", False),
        electrons=getattr(args, "electrons", None),
        max_unocc_ev=getattr(args, "max_unocc_ev", None),
        progress=_progress_fn(json_mode),
    )
    if args.plot:
        pp = _save_pdos_plot(res["_session"], res["_grid"], res["_cur"], res["_names"], args)
        res["files"].append(api._file_entry(pp, "plot_png", tr("PDOS 曲线图 PNG")))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        info = res["_session"].summary()
        print(tr("体系: {0}  AO {1}  MO {2}  k 点 {3} (网格 {4})  自旋 {5}", info['formula'], info['nao'], info['nmo'], info['nkp'], info['mesh'], info['nspins']))
        print(tr("能量零点: {0:.6f} eV ({1})", res['data']['energy_zero_eV'], res['data']['energy_zero_note']))
        for w in res["warnings"]:
            print(tr("  警告:"), w)
        print(tr("{0:24s}{1:>10s}{2:>10s}{3:>9s}{4:>12s}{5:>9s}   (能窗内，两自旋合计，离散态精确求和)", 'series', 'integral', 'center', 'width', 'occ_center', 'filling'))
        for r in res["data"]["series"]:
            print(f"{r['series']:24s}{r['integral']:10.4f}{r['center']:10.4f}{r['width']:9.4f}{r['occ_center']:12.4f}{r['filling']:9.4f}")
        for f in res["files"]:
            label, shown = {"pdos_csv": (tr("PDOS 曲线"), args.out), "stats_csv": (tr("能带统计"), args.stats),
                            "charges_csv": (tr("电荷"), args.charges), "plot_png": (tr("图片"), args.plot)}[f["kind"]]
            print(f"{label} ->", shown)
    return res


def cmd_dos(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_dos(
        args.files,
        ref=args.ref,
        fwhm=args.fwhm,
        channels=args.channels,
        merge=args.merge,
        occupied=args.occupied,
        scale=args.scale,
        emin=args.emin,
        emax=args.emax,
        out=args.out,
        stats=args.stats,
        plot=args.plot,
    )
    if args.plot:
        pp = _save_dos_plot(res["_series"], args)
        res["files"].append(api._file_entry(pp, "plot_png", tr("DOS/PDOS 曲线图 PNG")))
    if not json_mode:
        for e in res.get("_errors", []):
            print(tr("错误:"), e)
        for w in res["data"]["notes"]:
            print(tr("警告:"), w)
        print(f"{'name':20s}{'ch':>8s}{'spin':>7s}{'integral':>12s}{'center':>11s}{'width':>9s}{'occ_center':>12s}{'filling':>9s}")
        for r in res["data"]["statistics"]:
            print(f"{r['name']:20s}{r['channel']:>8s}{r['spin']:>7s}{r['integral']:12.4f}{r['center']:11.4f}"
                  f"{r['width']:9.4f}{r['occ_center']:12.4f}{r['filling']:9.4f}")
        for f in res["files"]:
            label, shown = {"dos_csv": (tr("曲线"), args.out), "stats_csv": (tr("统计"), args.stats),
                            "plot_png": (tr("图片"), args.plot)}[f["kind"]]
            print(f"{label} ->", shown)
    return res


def cmd_merge(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_merge_pdos(args.files, ref=args.ref, fwhm=args.fwhm, out=args.out)
    if not json_mode:
        print(tr("合并 {0} 组数据 -> {1}", res['data']['n_datasets'], args.out))
    return res


def cmd_band_center(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_band_center(args.files, ref=args.ref, fwhm=args.fwhm,
                              emin=args.emin, emax=args.emax, out=args.out)
    if not json_mode:
        print(res["data"]["text"])
    return res


def cmd_template(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_template(mesh=tuple(args.mesh), added_mos=args.added_mos, uks=args.uks,
                           smear=args.smear, dos=not args.no_dos, gamma=getattr(args, "gamma", False),
                           out=args.out)
    if not json_mode:
        if args.out:
            print(tr("CP2K 输入片段 ->"), args.out)
        else:
            sys.stdout.write(res["data"]["text"])
    return res


def cmd_gamma_check(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_gamma_check(args.folder, periodic=args.periodic, electrons=args.electrons,
                              max_unocc_ev=args.max_unocc_ev, progress=_progress_fn(json_mode))
    if not json_mode:
        if sys.stderr.isatty():
            sys.stderr.write("\n")
        info = res["data"]["system"]
        print(tr("Γ 点模式体系: {0}  原子 {1}  AO {2}  MO {3}  "
              "自旋 {4}  H: {5}", info['formula'], info['atoms'], info['nao'], info['nmo'], info['nspins'], info['H']))
        print(tr("能量零点: {0:.6f} eV ({1})", res['data']['energy_zero_eV'], res['data']['energy_zero_note']))
        for c in res["data"]["checks"]:
            print(f"  [{'OK' if c['ok'] else '!!'}] {c['name']}: {_fmt_check(c['value'])} {c['note']}")
        for w in info["warnings"]:
            print(tr("  警告:"), w)
    return res


def cmd_demo(args, json_mode=False, raw_argv=None, parser=None):
    res = api.run_demo(args.folder, uks=args.uks, metal=args.metal)
    if not json_mode:
        print(tr("演示数据 ->"), res["data"]["folder"])
    return res


def cmd_describe(args, json_mode=False, raw_argv=None, parser=None):
    return {"data": _describe_payload(parser), "files": [], "warnings": [], "exit_code": 0}


# ------------------------------------------------------------------ parser

def _add_common_flags(sp: argparse.ArgumentParser) -> None:
    sp.add_argument("--json", action="store_true", help=tr("输出单个严格 JSON 文档到 stdout"))
    sp.add_argument("--debug", action="store_true", help=tr("发生未预期错误时把 traceback 输出到 stderr"))


def build_parser():
    p = _JsonArgumentParser(prog="CP2K_BondDOS", description=f"CP2K BondDOS {__version__}")
    p.add_argument("--version", action="version", version=f"CP2K BondDOS {__version__}")
    p.add_argument("--lang", choices=sorted(LANGUAGES), help=tr("输出文字的语言（默认中文，或环境变量 BONDDOS_LANG）"))
    sub = p.add_subparsers(dest="cmd", parser_class=_JsonArgumentParser)

    ins = sub.add_parser("inspect", help=tr("探测文件夹或 .mokp 的模式、体系信息、检查结果、可用分析项与建议命令"))
    ins.add_argument("path", help=tr(".mokp 文件或 CP2K 输出文件夹"))
    ins.add_argument("--ks-dir", help=tr("显式指定 KS CSR 文件夹"))
    ins.add_argument("--periodic", default="XYZ")
    ins.add_argument("--max-unocc-ev", type=float, help=tr("Γ 点模式可选：只保留费米能以上该能量(eV)内的空轨道"))
    _add_common_flags(ins)
    ins.set_defaults(func=cmd_inspect)

    bd = sub.add_parser("bonds", help=tr("近邻搜索与键长分组（不读取电子矩阵，速度快）"))
    bd.add_argument("path", help=tr(".mokp 文件或含结构信息的 CP2K 输出文件夹"))
    bd.add_argument("--dmin", type=float, default=0.5, help=tr("最小键长 (Å)"))
    bd.add_argument("--dmax", type=float, default=3.0, help=tr("最大键长 (Å)"))
    bd.add_argument("--elements", nargs="+", metavar="EL", help=tr("限定元素符号（1 或 2 个，如 Mn O）"))
    bd.add_argument("--atoms", help=tr("限定至少一端属于这些原子编号/元素（如 1-4,7）"))
    bd.add_argument("--periodic", default="XYZ")
    _add_common_flags(bd)
    bd.set_defaults(func=cmd_bonds)

    ch = sub.add_parser("charges", help=tr("计算 Mulliken / Löwdin 电荷（UKS 含磁矩）与总和"))
    ch.add_argument("path", help=tr(".mokp 文件或 CP2K 输出文件夹"))
    ch.add_argument("--out", help=tr("可选：导出电荷表 CSV 路径"))
    ch.add_argument("--ks-dir", help=tr("显式指定 KS CSR 文件夹（可选）"))
    ch.add_argument("--periodic", default="XYZ")
    ch.add_argument("--electrons", help=tr("可选覆盖电子数（Γ 点模式支持 '11,9'）"))
    ch.add_argument("--max-unocc-ev", type=float, help=tr("Γ 点模式可选：只保留费米能以上该能量(eV)内的空轨道"))
    _add_common_flags(ch)
    ch.set_defaults(func=cmd_charges)

    # no abbreviations: the "no flags together with a config file" check compares full option names
    c = sub.add_parser("cohp", help=tr("k 点或 Γ 点 COHP/COOP/COBI 分析（接受 cohp.in、.mokp 或文件夹）"), allow_abbrev=False)
    c.add_argument("config", metavar="PATH_OR_CONFIG", help=tr("cohp.in 配置文件、.mokp 文件或输出文件夹"))
    c.add_argument("--check", action="store_true", help=tr("只检查数据"))
    c.add_argument("--plot", action="store_true", help=tr("同时保存 −COHP/COOP/COBI 曲线图（PNG，对称等价的键只画一根）"))
    c.add_argument("--bond", action="append", metavar="'a b [ALL|PAIR|R1 R2 R3] [ORB]'",
                   help=tr("键定义，可重复；如 --bond '1 2' 或 --bond '1 2 -1 0 0 ORB'"))
    c.add_argument("--auto", nargs=2, type=float, metavar=("DMIN", "DMAX"),
                   help=tr("自动搜索距离范围 [DMIN, DMAX] (Å) 内的键"))
    c.add_argument("--elements", nargs="+", metavar="EL", help=tr("配合 --auto 限定元素（1 或 2 个）"))
    c.add_argument("--orbitals", action="store_true", help=tr("对所有键进行轨道分解"))
    c.add_argument("--resolution", type=str.lower, default="l", choices=["none", "l", "lm", "shell", "ao"],
                   help=tr("轨道分解粒度"))
    c.add_argument("--basis", type=str.lower, default="ao", choices=["ao", "lowdin", "minimal"],
                   help=tr("表象：ao 直接用 CP2K 基组；minimal 投影到最小基组（最接近 LOBSTER）；lowdin 仅定性"))
    c.add_argument("--gauge", type=str.lower, default="ecov", choices=["ecov", "eref", "raw"],
                   help=tr("AO 表象 COHP 规范（默认 ecov）"))
    c.add_argument("--spin", type=str.lower, default="auto", choices=["auto", "up", "down", "both"], help=tr("自旋通道"))
    c.add_argument("--mode", type=str.upper, default=None, choices=["IMAGE", "PAIR"],
                   help=tr("默认键模式（k 点默认 IMAGE，Γ 点默认 PAIR）"))
    c.add_argument("--fwhm", type=float, default=0.2355, help=tr("展宽半高全宽 FWHM (eV)"))
    c.add_argument("--emin", type=float, default=-15.0, help=tr("能量网格下限 (eV)"))
    c.add_argument("--emax", type=float, default=10.0, help=tr("能量网格上限 (eV)"))
    c.add_argument("--de", type=float, default=0.01, help=tr("能量网格步长 (eV)"))
    c.add_argument("--ref", default="auto", help=tr("auto | hoco | midgap | fermi | 绝对能量(eV)"))
    c.add_argument("--electrons", help=tr("可选覆盖电子数（Γ 点模式支持 '11,9'）"))
    c.add_argument("--periodic", default="XYZ")
    c.add_argument("--ks-dir", help=tr("显式指定 KS CSR 文件夹"))
    c.add_argument("--ks-set", help=tr("多组 KS 文件时指定集合标签"))
    c.add_argument("--max-unocc-ev", type=float, help=tr("Γ 点模式可选：只保留费米能以上该能量(eV)内的空轨道"))
    c.add_argument("--out", default="./bonddos_out", help=tr("输出目录（默认 ./bonddos_out）"))
    c.add_argument("--prefix", default="CP2K", help=tr("输出文件名前缀（默认 CP2K）"))
    c.add_argument("--no-files", action="store_true", help=tr("只计算并返回 JSON，不写任何文件"))
    c.add_argument("--no-lobster", action="store_true", help=tr("不写出 *.lobster 和 POSCAR 文件"))
    c.add_argument("--origin", action="store_true", help=tr("另外写出可直接导入 Origin 的文本文件（*_origin_*.txt）"))
    c.add_argument("--limit", type=int, default=50, help=tr("JSON data.bonds 最多返回的条数（CSV 始终包含全部）"))
    _add_common_flags(c)
    c.set_defaults(func=cmd_cohp)

    ev = sub.add_parser("env", help=tr("每个原子的配位多面体、键强、畸变和有效配位数，以及 p、d 带中心"))
    ev.add_argument("path", help=tr(".mokp 文件或 CP2K 输出文件夹"))
    ev.add_argument("--elements", nargs="+", metavar="EL", help=tr("只看这些元素的原子"))
    ev.add_argument("--tol", type=float, default=0.25, help=tr("第一配位层最远可比最短键长多出的比例（默认 0.25）"))
    ev.add_argument("--window", nargs=2, type=float, default=[-10.0, 0.0], metavar=("EMIN", "EMAX"),
                    help=tr("计算带中心的能量窗口 (eV，相对能量零点，默认 -10 0)"))
    ev.add_argument("--anion", metavar="EL", help=tr("计算 p 带中心的元素（默认取电负性最大的非金属）"))
    ev.add_argument("--ref", default="auto", help=tr("auto | hoco | midgap | fermi | 绝对能量(eV)"))
    ev.add_argument("--ks-dir", help=tr("显式指定 KS CSR 文件夹"))
    ev.add_argument("--out", help=tr("可选：导出 CSV 表的路径"))

    cp = sub.add_parser("compare", help=tr("比较几个算例里同类键的键长、−ICOHP、ICOBI，并检查计算设置是否一致"))
    cp.add_argument("paths", nargs="+", metavar="PATH", help=tr("两个或更多算例的文件夹或 .mokp 文件，差值以第一个为准"))
    cp.add_argument("--labels", nargs="+", metavar="NAME", help=tr("各算例的名称（默认用文件夹名）"))
    cp.add_argument("--auto", nargs=2, type=float, metavar=("DMIN", "DMAX"),
                    help=tr("键长范围 (Å)；不给时按第一个算例自动决定，所有算例用同一范围"))
    cp.add_argument("--elements", nargs="+", metavar="EL", help=tr("限定元素（1 或 2 个）"))
    cp.add_argument("--bin", type=float, default=0.05, help=tr("键长相差不超过该值 (Å) 的键归为一组（默认 0.05）"))
    cp.add_argument("--quantity", default="minus_icohp", choices=["minus_icohp", "icobi", "icoop", "length"],
                    help=tr("图中画哪个量"))
    cp.add_argument("--out", help=tr("可选：导出 CSV 表的路径"))
    cp.add_argument("--plot", help=tr("可选：保存比较图的路径（PNG）"))
    for q, fn in ((ev, cmd_env), (cp, cmd_compare)):
        q.add_argument("--basis", type=str.lower, default="ao", choices=["ao", "lowdin", "minimal"],
                       help=tr("表象，同 cohp 命令"))
        q.add_argument("--gauge", type=str.lower, default="ecov", choices=["ecov", "eref", "raw"],
                       help=tr("AO 表象 COHP 规范（默认 ecov）"))
        q.add_argument("--periodic", default="XYZ")
        _add_common_flags(q)
        q.set_defaults(func=fn)

    bn = sub.add_parser("bands", help=tr("由 k 网格上的矩阵插值得到能带，带轨道成分和每条能带的 COHP（不用另外算能带）"))
    bn.add_argument("path", help=tr(".mokp 文件或 CP2K 输出文件夹（需要完整 k 网格的 KS 矩阵和重叠矩阵）"))
    bn.add_argument("--kpath", metavar="'G 0 0 0; X 0.5 0 0.5 | ...'",
                    help=tr("k 点路径，坐标以所算晶胞的倒格矢为单位，| 表示断开；不给时自动选标准路径（需要 seekpath）"))
    bn.add_argument("--group", action="append", metavar="'EL:ORB'", help=tr("画哪些轨道成分，可重复，如 --group Ni:d --group O:p"))
    bn.add_argument("--bond", action="append", metavar="'A-B DMIN DMAX'",
                    help=tr("对哪些键算每条能带的 COHP（范围内同类键求和），可重复，如 --bond 'Ni-O 1.8 2.3'"))
    bn.add_argument("--basis", type=str.lower, default="auto", choices=["auto", "ao", "lowdin", "minimal"],
                    help=tr("成分和 COHP 的表象，auto 优先用最小基组"))
    bn.add_argument("--method", default="auto", choices=["auto", "full", "minimal"],
                    help=tr("插值方法：full 用原基组（网格密时最准），minimal 用最小基组（网格疏时更稳），auto 取误差估计小的"))
    bn.add_argument("--spacing", type=float, default=0.03, help=tr("路径上相邻点的间距 (1/Å，默认 0.03)"))
    bn.add_argument("--compare", metavar="FILE.bs", help=tr("可选：CP2K &BAND_STRUCTURE 输出的文件，报告与它的差别"))
    bn.add_argument("--emin", type=float, default=-10.0, help=tr("图和表的能量下限 (eV)"))
    bn.add_argument("--emax", type=float, default=5.0, help=tr("图和表的能量上限 (eV)"))
    bn.add_argument("--ref", default="auto", help=tr("auto | hoco | midgap | fermi | 绝对能量(eV)"))
    bn.add_argument("--periodic", default="XYZ")
    bn.add_argument("--ks-dir", help=tr("显式指定 KS CSR 文件夹"))
    bn.add_argument("--out", default="./bonddos_out", help=tr("输出目录（默认 ./bonddos_out）"))
    bn.add_argument("--prefix", default="CP2K", help=tr("输出文件名前缀（默认 CP2K）"))
    bn.add_argument("--plot", action="store_true", help=tr("同时保存能带图（PNG）"))
    bn.add_argument("--no-files", action="store_true", help=tr("只计算并返回 JSON，不写任何文件"))
    _add_common_flags(bn)
    bn.set_defaults(func=cmd_bands)

    d = sub.add_parser("dos", help=tr("CP2K DOS/PDOS 曲线与能带中心（支持文件、文件夹与通配符）"))
    d.add_argument("files", nargs="+")
    d.add_argument("--ref", default="fermi", choices=["file", "fermi", "hoco", "absolute"])
    d.add_argument("--fwhm", type=float, default=0.1)
    d.add_argument("--channels", default="total,s,p,d,f")
    d.add_argument("--merge", action="store_true")
    d.add_argument("--occupied", action="store_true")
    d.add_argument("--scale", type=float, default=1.0,
                   help=tr("强度乘以该系数；CP2K 闭壳层(RKS)曲线每个轨道计 1 个态，要含两个自旋时用 2"))
    d.add_argument("--emin", type=float)
    d.add_argument("--emax", type=float)
    d.add_argument("--out")
    d.add_argument("--stats")
    d.add_argument("--plot")
    _add_common_flags(d)
    d.set_defaults(func=cmd_dos)

    a = sub.add_parser("pdos", help=tr("由 .mokp 或 Γ 点文件夹计算任意原子/原子组的 PDOS、能带中心和电荷"))
    a.add_argument("mokp", metavar="PATH", help=tr(".mokp 文件或 CP2K 输出文件夹（自动识别 Γ 点模式）"))
    a.add_argument("--group", action="append", metavar=tr("'名称: 选择'"),
                   help=tr("原子组，可重复；选择可写元素符号或编号区间，如 'Mn_surf: 1-4,9'。不给时每种元素一组"))
    a.add_argument("--resolution", default="l", choices=["total", "l", "lm", "shell"])
    a.add_argument("--method", default="mulliken", choices=["mulliken", "lowdin"])
    a.add_argument("--fwhm", type=float, default=0.1)
    a.add_argument("--emin", type=float, default=-15.0)
    a.add_argument("--emax", type=float, default=10.0)
    a.add_argument("--de", type=float, default=0.01)
    a.add_argument("--ref", default="auto", help=tr("auto | hoco | midgap | fermi | 绝对能量(eV)"))
    a.add_argument("--periodic", default="XYZ")
    a.add_argument("--occupied", action="store_true", help=tr("按占据数加权（电子/eV）"))
    a.add_argument("--tdos", action="store_true", help=tr("图中同时画总 DOS"))
    a.add_argument("--out", default="atom_pdos.csv")
    a.add_argument("--stats")
    a.add_argument("--charges")
    a.add_argument("--plot")
    a.add_argument("--plot-channels", metavar="total,d,...",
                   help=tr("图中只画这些通道（前缀匹配：d 包括 dxy…dx2-y2）；CSV 和统计不受影响"))
    a.add_argument("--gamma", action="store_true", help=tr("输入为无 &KPOINTS 的 Γ 点算例文件夹"))
    a.add_argument("--electrons", help=tr("Γ 点模式可选覆盖电子数（如 64 或 11,9）"))
    a.add_argument("--max-unocc-ev", type=float, help=tr("Γ 点模式可选：只保留费米能以上该能量(eV)内的空轨道"))
    _add_common_flags(a)
    a.set_defaults(func=cmd_pdos)

    m = sub.add_parser("merge_pdos", help=tr("合并 PDOS -> merged_pdos.dat"))
    m.add_argument("files", nargs="+")
    m.add_argument("--ref", default="fermi")
    m.add_argument("--fwhm", type=float, default=0.1)
    m.add_argument("--out", default="merged_pdos.dat")
    _add_common_flags(m)
    m.set_defaults(func=cmd_merge)

    b = sub.add_parser("band_center", help=tr("能带中心 -> band_center.dat"))
    b.add_argument("files", nargs="+")
    b.add_argument("--ref", default="fermi")
    b.add_argument("--fwhm", type=float, default=0.1)
    b.add_argument("--emin", type=float)
    b.add_argument("--emax", type=float)
    b.add_argument("--out", default="band_center.dat")
    _add_common_flags(b)
    b.set_defaults(func=cmd_band_center)

    t = sub.add_parser("template", help=tr("打印 CP2K 输入中需要加入的内容（&KPOINTS / ADDED_MOS / &MO_KP / &KS_CSR_WRITE）"))
    t.add_argument("--mesh", type=int, nargs=3, default=[3, 3, 3], metavar=("N1", "N2", "N3"))
    t.add_argument("--added-mos", type=int, default=50)
    t.add_argument("--uks", action="store_true")
    t.add_argument("--smear", action="store_true")
    t.add_argument("--no-dos", action="store_true", help=tr("不包含可选的 &DOS 段"))
    t.add_argument("--gamma", action="store_true", help=tr("打印无 &KPOINTS 的 Γ 点模式（含 OT）模板"))
    t.add_argument("--out")
    _add_common_flags(t)
    t.set_defaults(func=cmd_template)

    gc = sub.add_parser("gamma-check", help=tr("检查并自行对角化无 &KPOINTS 的 Γ 点计算文件夹"))
    gc.add_argument("folder", help=tr("含 S/KS CSR、MOLog、.inp/.out 的文件夹"))
    gc.add_argument("--periodic", default="XYZ")
    gc.add_argument("--electrons", help=tr("可选覆盖电子数（如 64 或 11,9）"))
    gc.add_argument("--max-unocc-ev", type=float, help=tr("可选：最多保留费米能以上 N eV 的空轨道"))
    _add_common_flags(gc)
    gc.set_defaults(func=cmd_gamma_check)

    e = sub.add_parser("demo", help=tr("生成合成演示数据"))
    e.add_argument("folder")
    e.add_argument("--uks", action="store_true")
    e.add_argument("--metal", action="store_true")
    _add_common_flags(e)
    e.set_defaults(func=cmd_demo)

    ds = sub.add_parser("describe", help=tr("输出机器可读的命令行自描述（始终为 JSON）"))
    _add_common_flags(ds)
    ds.set_defaults(func=cmd_describe)

    return p


def main(argv=None):
    argv, lang = _split_lang(list(sys.argv[1:] if argv is None else argv))
    if lang not in LANGUAGES:
        return _main(argv if lang is None else ["--lang", lang] + argv)        # argparse reports the unknown language
    before = language()
    set_language(lang)
    try:
        return _main(argv)
    finally:
        set_language(before)


def _main(argv):
    _configure_streams()
    if not argv:
        try:
            from .gui.splash import run_gui   # light module: shows the loading window first
        except ImportError:        # headless install (Linux server): no PySide6
            build_parser().print_help()
            print(tr("\n没有安装图形界面组件（PySide6）。无界面环境请直接使用上面的子命令；"
                  "需要界面时 pip install PySide6-Essentials"))
            return 0
        return run_gui()

    argv = _json_flag_last(argv)
    detected_cmd = _detect_command(argv)
    json_mode = ("--json" in argv) or (detected_cmd == "describe")
    debug_mode = "--debug" in argv
    orig_stdout = sys.stdout

    parser = build_parser()
    _set_parser_json_mode(parser, json_mode)

    try:
        args = parser.parse_args(argv)
    except _ArgparseError as exc:
        if json_mode:
            _write_json(
                orig_stdout,
                api.error_envelope(detected_cmd, "usage", str(exc),
                                   hint=tr("运行 `CP2K_BondDOS describe` 查看所有命令和参数")),
            )
            return 2
        raise

    if not getattr(args, "func", None):
        if json_mode:
            _write_json(
                orig_stdout,
                api.error_envelope(None, "usage", tr("缺少子命令"),
                                   hint=tr("运行 `CP2K_BondDOS describe` 查看可用子命令")),
            )
            return 2
        parser.print_help()
        return 1

    cmd_name = args.cmd
    if cmd_name == "describe":
        json_mode = True
    debug_mode = debug_mode or bool(getattr(args, "debug", False))

    try:
        if json_mode:
            with contextlib.redirect_stdout(io.StringIO()):
                res = args.func(args, json_mode=True, raw_argv=argv, parser=parser)
            _write_json(
                orig_stdout,
                api.success_envelope(cmd_name, res["data"], res.get("files"), res.get("warnings")),
            )
            return int(res.get("exit_code", 0))
        res = args.func(args, json_mode=False, raw_argv=argv, parser=parser)
        return int(res.get("exit_code", 0))
    except api.CLIError as exc:
        if json_mode:
            _write_json(orig_stdout, api.error_envelope(cmd_name, exc.code, exc.message, exc.hint))
        else:
            print(tr("\n错误: {0}", exc.message), file=sys.stderr)
            if exc.hint:
                print(tr("提示: {0}", exc.hint), file=sys.stderr)
        return exc.exit_code
    except OSError as exc:
        message = tr("文件读写失败: {0}", exc)
        hint = tr("请检查输出路径是否可写、是否为文件夹，以及文件是否正被 Excel 等程序打开")
        if json_mode:
            _write_json(orig_stdout, api.error_envelope(cmd_name, "invalid_value", message, hint))
        else:
            print(tr("\n错误: {0}\n提示: {1}", message, hint), file=sys.stderr)
        return 1
    except Exception as exc:  # pragma: no cover
        msg = f"{type(exc).__name__}: {exc}"
        if debug_mode:
            traceback.print_exc(file=sys.stderr)
        if json_mode:
            _write_json(orig_stdout, api.error_envelope(cmd_name, "internal", msg, hint=tr("可加 --debug 查看完整 traceback")))
        else:
            print(tr("\n错误: {0}", msg), file=sys.stderr)
        return 1
