"""Gamma-only (no &KPOINTS) CP2K loader and diagonalization engine (OT & diagonalization, no Qt)."""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .constants import HARTREE_EV
from .i18n import tr
from .kspace import CheckResult, KSystem
from .mokp import NO_KS, NO_KS_REBUILT, Atom, MOKPData, MOKPError, read_csr
from .structure import norm_symbol, read_structure_file

# CODATA 2018 Boltzmann constant in Hartree / K
KB_HA_PER_K = 3.1668115634556076e-6

_S_CSR_RE = re.compile(r"^(?P<prefix>.*?)(?<![A-Za-z])S_SPIN_(?P<spin>\d+)(?P<tail>.*)\.csr$", re.I)
_KS_CSR_RE = re.compile(r"^(?P<prefix>.*?)(?<![A-Za-z])KS_SPIN_(?P<spin>\d+)(?P<tail>.*)\.csr$", re.I)
_STEP_TAIL_RE = re.compile(r"-(\d+)_(\d+)$")
_MOLOG_STEP_RE = re.compile(r"^(?P<stem>.+)-(\d+)_(\d+)(?:_(\d+))?\.MOLog$", re.I)
_ORB_RE = re.compile(r"^(?:(\d+))?([spdfghi])(x|y|z|[+-]?\d+)?$", re.I)
_L_MAP = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4, "h": 5, "i": 6}
_P_M_MAP = {"y": -1, "z": 0, "x": 1, "py": -1, "pz": 0, "px": 1}


@dataclass
class GammaFiles:
    folder: Path
    s_file: Path | None = None
    ks_files: dict[int, Path] = field(default_factory=dict)  # 0-based spin -> Path
    molog_file: Path | None = None
    all_mologs: list[Path] = field(default_factory=list)
    struct_file: Path | None = None
    struct_error: str = ""
    out_file: Path | None = None

    def missing_required(self) -> list[str]:
        missing = []
        if self.s_file is None:
            missing.append(tr("重叠矩阵 S CSR 文件（*S_SPIN_1*.csr，需在 CP2K 中加 &S_CSR_WRITE）"))
        if 0 not in self.ks_files:
            missing.append(tr("Kohn-Sham 矩阵 KS CSR 文件（*KS_SPIN_1*.csr，需加 &KS_CSR_WRITE）"))
        if self.molog_file is None:
            missing.append(tr("轨道信息文件 *.MOLog（需加 &MO 并开 EIGENVALUES/OCCUPATION_NUMBERS/COEFFICIENTS）"))
        if self.struct_file is None:
            hint = tr("（{0}）", self.struct_error) if self.struct_error else ""
            missing.append(tr("含晶胞的结构文件（.inp / .restart / 含 Lattice 的 .xyz）{0}", hint))
        return missing


def _iter_key(tail: str) -> tuple[int, int]:
    m = _STEP_TAIL_RE.search(tail)
    return (int(m.group(1)), int(m.group(2))) if m else (-1, -1)


def _pick_molog(paths: list[Path]) -> Path | None:
    if not paths:
        return None
    converged = []
    stepped = []
    other = []
    for p in paths:
        m = _MOLOG_STEP_RE.match(p.name)
        if m:
            it, sub, scf = int(m.group(2)), int(m.group(3)), m.group(4)
            if scf is None:
                converged.append(((it, sub), p))
            else:
                stepped.append(((it, sub, int(scf)), p))
        else:
            other.append(p)
    if converged:
        converged.sort(key=lambda t: t[0])
        return converged[-1][1]
    if stepped:
        stepped.sort(key=lambda t: t[0])
        return stepped[-1][1]
    return sorted(other)[-1]


def discover_gamma_folder(path) -> GammaFiles:
    """Scan a directory (or parent of a file inside it) for Gamma-only CP2K outputs."""
    p = Path(path)
    folder = p if p.is_dir() else p.parent
    res = GammaFiles(folder=folder)
    if not folder.is_dir():
        return res

    files = sorted(x for x in folder.iterdir() if x.is_file())

    # 1. S CSR (exclude k-point _K_ and real-space _R_)
    s_cands = []
    ks_by_tag: dict[tuple[str, tuple[int, int]], dict[int, Path]] = {}
    for f in files:
        if f.suffix.lower() != ".csr":
            continue
        name = f.name
        if re.search(r"_K_\d+|_R_", name, re.I):
            continue
        ms = _S_CSR_RE.match(name)
        if ms and int(ms.group("spin")) == 1:
            s_cands.append((_iter_key(ms.group("tail")), f))
            continue
        mk = _KS_CSR_RE.match(name)
        if mk:
            sp = int(mk.group("spin")) - 1
            key = (mk.group("prefix"), _iter_key(mk.group("tail")))
            ks_by_tag.setdefault(key, {})[sp] = f

    if s_cands:
        s_cands.sort(key=lambda t: t[0])
        res.s_file = s_cands[-1][1]

    if ks_by_tag:
        # Prefer the set with most spins and latest iteration key
        best_key = max(ks_by_tag.keys(), key=lambda k: (len(ks_by_tag[k]), k[1], k[0]))
        res.ks_files = ks_by_tag[best_key]

    # 2. MOLog
    mologs = [f for f in files if f.suffix.lower() == ".molog"]
    res.all_mologs = mologs
    res.molog_file = _pick_molog(mologs)

    # 3. Structure (.inp -> .restart -> .xyz, must provide a valid 3x3 cell)
    struct_cands = (
        [f for f in files if f.suffix.lower() == ".inp"]
        + [f for f in files if f.suffix.lower() == ".restart"]
        + [f for f in files if f.suffix.lower() == ".xyz"]
    )
    for f in struct_cands:
        try:
            cell, atoms, _ = read_structure_file(f)
            if cell is not None and abs(float(np.linalg.det(cell))) > 1e-12 and atoms:
                res.struct_file = f
                res.struct_error = ""
                break
            res.struct_error = tr("{0} 缺少 3×3 晶胞矩阵", f.name)
        except Exception as exc:
            res.struct_error = f"{f.name}: {exc}"

    # 4. .out (prefer same stem as .inp)
    outs = [f for f in files if f.suffix.lower() == ".out"]
    if outs:
        if res.struct_file is not None:
            same_stem = [f for f in outs if f.stem == res.struct_file.stem]
            if same_stem:
                res.out_file = same_stem[0]
        if res.out_file is None:
            for f in outs:
                head = f.read_text(encoding="utf-8", errors="replace")[:4000]
                if "CP2K" in head or "GLOBAL|" in head:
                    res.out_file = f
                    break
            if res.out_file is None:
                res.out_file = outs[0]
    return res


@dataclass
class MOLogInfo:
    nao: int
    natom: int
    ao_atom: np.ndarray
    ao_shell: np.ndarray
    ao_l: np.ndarray
    ao_m: np.ndarray
    atom_elements: list[str]
    atom_first_ao: list[int]
    atom_last_ao: list[int]
    printed_evals: dict[int, list[float]] = field(default_factory=dict)  # spin0 -> list[Ha]
    fermi_ha: float | None = None


def _parse_orb_lm(label: str) -> tuple[int, int, int]:
    m = _ORB_RE.match(label.strip())
    if not m:
        return 1, 0, 0
    n_princ = int(m.group(1)) if m.group(1) else 1
    l = _L_MAP[m.group(2).lower()]
    tail = m.group(3)
    if l == 0 or not tail:
        mv = 0
    elif tail.lower() in _P_M_MAP:
        mv = _P_M_MAP[tail.lower()]
    else:
        mv = int(tail)
    return n_princ, l, mv


def parse_molog(path) -> MOLogInfo:
    """Extract AO->(atom, shell, l, m) mapping, printed eigenvalues, and E(Fermi) from a CP2K .MOLog."""
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    ao_rows = []
    collecting_ao = True
    prev_ao = 0
    cur_spin = 0
    printed_evals: dict[int, list[float]] = {}
    fermi_ha = None
    expect_evals = False
    after_header = False

    for raw in lines:
        s = raw.strip()
        if not s.startswith("MO|"):
            continue
        body = s[3:].strip()
        if not body:
            continue
        upper = body.upper()
        if "BETA EIGENVALUES" in upper:
            cur_spin = 1
            collecting_ao = False
            after_header = True
            expect_evals = False
            continue
        if "EIGENVALUES" in upper:
            after_header = True
            expect_evals = False
            continue
        if upper.startswith("E(FERMI):"):
            m_f = re.search(r"E\(Fermi\):\s*([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)", body, re.I)
            if m_f:
                fermi_ha = float(m_f.group(1).replace("D", "E"))
            continue

        toks = body.split()
        # AO row: <ao_idx:int> <atom_idx:int> <elem> <orb_label> <coeff...>
        if len(toks) >= 5 and toks[0].isdigit() and toks[1].isdigit() and _ORB_RE.match(toks[3]):
            ao_i = int(toks[0])
            at_i = int(toks[1])
            el = toks[2]
            orb = toks[3]
            if collecting_ao:
                if ao_i <= prev_ao:
                    collecting_ao = False
                else:
                    prev_ao = ao_i
                    ao_rows.append((ao_i, at_i, el, orb))
            continue

        # Capture printed MO eigenvalue line (first float line right after integer MO indices)
        if after_header and all(t.isdigit() for t in toks):
            expect_evals = True
            continue
        if expect_evals:
            try:
                vals = [float(t.replace("D", "E")) for t in toks]
                if cur_spin not in printed_evals:
                    printed_evals[cur_spin] = vals
            except ValueError:
                pass
            expect_evals = False

    if not ao_rows:
        raise MOKPError(tr("{0}: 未解析到 AO 轨道系数行（请确认 &MO 中已设置 COEFFICIENTS T）", path.name))

    nao = len(ao_rows)
    ao_atom = np.zeros(nao, dtype=int)
    ao_shell = np.zeros(nao, dtype=int)
    ao_l = np.zeros(nao, dtype=int)
    ao_m = np.zeros(nao, dtype=int)

    natom = max(r[1] for r in ao_rows)
    atom_elements = [""] * natom
    atom_first = [nao + 1] * natom
    atom_last = [0] * natom

    cur_atom = -1
    cur_shell_key = None
    cur_shell_idx = 0

    for pos, (ao_i, at_i, el, orb) in enumerate(ao_rows):
        if ao_i != pos + 1:
            raise MOKPError(tr("{0}: AO 编号不连续（期望 {1}，实际 {2}）", path.name, pos + 1, ao_i))
        n_princ, l, mv = _parse_orb_lm(orb)
        ao_atom[pos] = at_i
        ao_l[pos] = l
        ao_m[pos] = mv
        if at_i != cur_atom:
            cur_atom = at_i
            cur_shell_idx = 1
            cur_shell_key = (n_princ, l)
        elif (n_princ, l) != cur_shell_key:
            cur_shell_idx += 1
            cur_shell_key = (n_princ, l)
        ao_shell[pos] = cur_shell_idx
        atom_elements[at_i - 1] = el
        atom_first[at_i - 1] = min(atom_first[at_i - 1], ao_i)
        atom_last[at_i - 1] = max(atom_last[at_i - 1], ao_i)

    return MOLogInfo(
        nao=nao,
        natom=natom,
        ao_atom=ao_atom,
        ao_shell=ao_shell,
        ao_l=ao_l,
        ao_m=ao_m,
        atom_elements=atom_elements,
        atom_first_ao=atom_first,
        atom_last_ao=atom_last,
        printed_evals=printed_evals,
        fermi_ha=fermi_ha,
    )


@dataclass
class GammaMeta:
    nspins: int
    electrons: list[float]          # len == nspins
    smear_temp_k: float | None = None
    fermi_out_ha: float | None = None
    z_eff_by_kind: dict[str, float] = field(default_factory=dict)
    multiplicity: int = 1
    charge: float = 0.0
    source_note: str = ""


def _parse_electrons_override(override, nspins: int, multiplicity: int) -> list[float]:
    if isinstance(override, (list, tuple)):
        vals = [float(x) for x in override]
        if len(vals) == nspins:
            return vals
        if len(vals) == 1 and nspins == 2:
            tot = vals[0]
            unp = max(0, multiplicity - 1)
            return [0.5 * (tot + unp), 0.5 * (tot - unp)]
        raise ValueError(tr("自旋数为 {0}，无法解析电子数 {1!r}", nspins, override))
    if isinstance(override, str):
        parts = [float(x) for x in re.split(r"[\s,;，]+", override.strip()) if x]
        return _parse_electrons_override(parts, nspins, multiplicity)
    tot = float(override)
    if nspins == 1:
        return [tot]
    unp = max(0, multiplicity - 1)
    return [0.5 * (tot + unp), 0.5 * (tot - unp)]


def parse_gamma_meta(out_path: Path | None, inp_path: Path | None, atoms: list[Atom],
                     nspins_hint: int = 1, electrons_override=None,
                     smear_temp_override: float | None = None) -> GammaMeta:
    """Read spin, electron counts, smearing temperature, and Z_eff from .out (with .inp fallback)."""
    nspins = nspins_hint
    multiplicity = 1
    charge = 0.0
    smear_temp_k: float | None = None
    fermi_out_ha: float | None = None
    z_eff_by_kind: dict[str, float] = {}
    electrons_out: list[float] = []

    if out_path is not None and out_path.is_file():
        lines = out_path.read_text(encoding="utf-8", errors="replace").splitlines()
        cur_kind = None
        cur_spin_block = None
        spin_elecs: dict[int, float] = {}
        single_elec: float | None = None
        for raw in lines:
            s = raw.strip()
            if "DFT| Number of spin states" in s:
                nspins = max(nspins, int(s.split()[-1]))
            elif "DFT| Multiplicity" in s:
                multiplicity = int(s.split()[-1])
            elif "DFT| Charge" in s:
                try:
                    charge = float(s.split()[-1])
                except ValueError:
                    pass
            elif s.startswith("Guess for atomic kind:"):
                cur_kind = s.split(":", 1)[1].strip()
            elif cur_kind and s.startswith("Total number of valence electrons"):
                try:
                    z_eff_by_kind[cur_kind] = float(s.split()[-1])
                except ValueError:
                    pass
                cur_kind = None
            elif s in ("Spin 1", "Spin 2"):
                cur_spin_block = int(s.split()[1]) - 1
            elif s.startswith("Number of electrons:"):
                val = float(s.split(":")[-1].strip())
                if cur_spin_block is not None:
                    spin_elecs[cur_spin_block] = val
                else:
                    single_elec = val
            elif s.startswith("Electronic temperature [K]:"):
                try:
                    smear_temp_k = float(s.split(":")[-1].strip())
                except ValueError:
                    pass
            elif s.startswith("Fermi energy:"):
                try:
                    fermi_out_ha = float(s.split(":")[-1].strip())
                except ValueError:
                    pass
        if nspins == 2 and 0 in spin_elecs and 1 in spin_elecs:
            electrons_out = [spin_elecs[0], spin_elecs[1]]
        elif single_elec is not None and nspins == 1:
            electrons_out = [single_elec]

    # .inp fallback for UKS, MULTIPLICITY, CHARGE, SMEAR, and POTENTIAL -q<Z>
    if inp_path is not None and inp_path.suffix.lower() in (".inp", ".restart") and inp_path.is_file():
        stack: list[str] = []
        cur_kind_inp = None
        smear_on = False
        for raw in inp_path.read_text(encoding="utf-8", errors="replace").splitlines():
            s = re.split(r"[!#]", raw, maxsplit=1)[0].strip()
            if not s:
                continue
            su = s.upper()
            if su.startswith("&END"):
                if stack and stack[-1] == "KIND":
                    cur_kind_inp = None
                if stack:
                    stack.pop()
                continue
            if su.startswith("&"):
                parts = su[1:].split()
                sec = parts[0]
                stack.append(sec)
                if sec == "KIND" and len(s.split()) >= 2:
                    cur_kind_inp = s.split()[1]
                elif sec == "SMEAR":
                    smear_on = len(parts) == 1 or parts[1] in ("ON", "T", "TRUE", ".TRUE.")
                continue
            sec = stack[-1] if stack else ""
            toks = s.split()
            kw = toks[0].upper()
            if sec == "DFT":
                if kw in ("UKS", "LSD") and (len(toks) == 1 or toks[1].upper() in ("T", "TRUE", ".TRUE.", "YES", "ON")):
                    nspins = 2
                elif kw == "MULTIPLICITY" and len(toks) >= 2:
                    multiplicity = int(toks[1])
                elif kw == "CHARGE" and len(toks) >= 2:
                    charge = float(toks[1])
            elif sec == "SMEAR" and smear_on and smear_temp_k is None and kw == "ELECTRONIC_TEMPERATURE":
                try:
                    smear_temp_k = float(toks[-1])
                except ValueError:
                    pass
            elif sec == "KIND" and cur_kind_inp and kw == "POTENTIAL":
                mq = re.search(r"-q(\d+(?:\.\d+)?)", s, re.I)
                if mq and cur_kind_inp not in z_eff_by_kind:
                    z_eff_by_kind[cur_kind_inp] = float(mq.group(1))

    if smear_temp_override is not None:
        smear_temp_k = smear_temp_override if smear_temp_override > 0 else None

    if electrons_override is not None:
        electrons = _parse_electrons_override(electrons_override, nspins, multiplicity)
        note = tr("用户手动指定电子数")
    elif len(electrons_out) == nspins:
        electrons = electrons_out
        note = tr("来自 {0}", out_path.name) if out_path else tr("来自 .out")
    else:
        # Infer from z_eff_by_kind - charge
        z_map_norm = {norm_symbol(k): v for k, v in z_eff_by_kind.items()}
        missing_els = []
        tot_e = -charge
        for a in atoms:
            if a.element in z_eff_by_kind:
                tot_e += z_eff_by_kind[a.element]
            elif norm_symbol(a.element) in z_map_norm:
                tot_e += z_map_norm[norm_symbol(a.element)]
            else:
                missing_els.append(a.element)
        if missing_els:
            uniq = ", ".join(dict.fromkeys(missing_els))
            raise ValueError(
                tr("无法确定原子 {0} 的价电子数（未找到 CP2K .out，且 .inp 中缺少 POTENTIAL -qZ）："
                "请补充 .out 文件或手动填写「预期电子数」", uniq)
            )
        electrons = _parse_electrons_override(tot_e, nspins, multiplicity)
        note = tr("由 .inp 赝势价电子数与多重度推算")

    return GammaMeta(
        nspins=nspins,
        electrons=electrons,
        smear_temp_k=smear_temp_k,
        fermi_out_ha=fermi_out_ha,
        z_eff_by_kind=z_eff_by_kind,
        multiplicity=multiplicity,
        charge=charge,
        source_note=note,
    )


def solve_generalized_eigh(H: np.ndarray, S: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Solve H C = S C diag(eps) in real arithmetic using pure NumPy (no SciPy).

    Returns (eps_ha, C, warnings). C satisfies C.T @ S @ C = I.
    """
    H = 0.5 * (np.real(H) + np.real(H).T)
    S = 0.5 * (np.real(S) + np.real(S).T)
    nao = S.shape[0]
    warns = []
    if nao > 8000:
        est_gb = 4.0 * 8.0 * nao * nao / (1024 ** 3)
        warns.append(tr("AO 数量较大 (NAO={0})，单次稠密矩阵对角化约需 {1:.2f} GB 内存", nao, est_gb))

    try:
        L = np.linalg.cholesky(S)
        Linv = np.linalg.inv(L)
        H_orth = Linv @ H @ Linv.T
        H_orth = 0.5 * (H_orth + H_orth.T)
        eps, U = np.linalg.eigh(H_orth)
        C = Linv.T @ U
        return eps, C, warns
    except np.linalg.LinAlgError:
        w, V = np.linalg.eigh(S)
        if w.min() <= 0:
            raise MOKPError(tr("重叠矩阵 S 不是正定的（最小本征值 {0:.3e}），无法做广义本征值分解", w.min()))
        sih = (V / np.sqrt(w)) @ V.T
        H_orth = sih @ H @ sih
        H_orth = 0.5 * (H_orth + H_orth.T)
        eps, U = np.linalg.eigh(H_orth)
        C = sih @ U
        return eps, C, warns


def compute_occupations(eps_list: list[np.ndarray], electrons_per_spin: list[float],
                        nspins: int, smear_temp_k: float | None = None) -> tuple[list[np.ndarray], list[float | None]]:
    """Compute orbital occupations (in [0, g]) and Fermi levels (Hartree) per spin channel."""
    g = 2.0 if nspins == 1 else 1.0
    occs = []
    fermis: list[float | None] = []

    if smear_temp_k is not None and smear_temp_k > 0:
        kt = float(smear_temp_k) * KB_HA_PER_K
        for eps, nel in zip(eps_list, electrons_per_spin):
            if nel <= 0:
                occs.append(np.zeros_like(eps))
                fermis.append(float(eps[0]))
                continue
            if nel >= g * eps.size - 1e-12:
                occs.append(np.full_like(eps, g))
                fermis.append(float(eps[-1]))
                continue
            lo = float(eps.min()) - 50.0 * kt
            hi = float(eps.max()) + 50.0 * kt
            for _ in range(120):
                mid = 0.5 * (lo + hi)
                x = np.clip((eps - mid) / kt, -500.0, 500.0)
                n_cur = float(np.sum(g / (1.0 + np.exp(x))))
                if n_cur < nel:
                    lo = mid
                else:
                    hi = mid
            mu = 0.5 * (lo + hi)
            x = np.clip((eps - mu) / kt, -500.0, 500.0)
            occs.append(g / (1.0 + np.exp(x)))
            fermis.append(mu)
    else:
        for eps, nel in zip(eps_list, electrons_per_spin):
            occ = np.zeros_like(eps)
            rem = float(nel)
            for i in range(eps.size):
                if rem <= 1e-12:
                    break
                take = min(g, rem)
                occ[i] = take
                rem -= take
            occs.append(occ)
            fermis.append(None)
    return occs, fermis


def load_gamma_system(folder, periodic: str = "XYZ", electrons=None,
                      max_unocc_ev: float | None = None, smear_temp_k: float | None = None,
                      triangle: str = "FULL", progress=None) -> KSystem:
    """Load a Gamma-only CP2K folder (no &KPOINTS), solve HC=SCe, and return a compatible KSystem."""
    files = discover_gamma_folder(folder)
    missing = files.missing_required()
    if missing:
        raise MOKPError(tr("Γ 点目录缺少必要文件：\n• ") + "\n• ".join(missing))

    if progress:
        progress(0.05, tr("读取结构与 AO 映射"))

    cell, raw_atoms, _ = read_structure_file(files.struct_file)
    assert cell is not None
    mo_info = parse_molog(files.molog_file)
    if len(raw_atoms) != mo_info.natom:
        raise MOKPError(
            tr("结构原子数 ({0}) 与 {1} 原子数 ({2}) 不一致", len(raw_atoms), files.molog_file.name, mo_info.natom)
        )
    for idx, (at, el_mo) in enumerate(zip(raw_atoms, mo_info.atom_elements), 1):
        if norm_symbol(at.element) != norm_symbol(el_mo):
            raise MOKPError(
                tr("第 {0} 号原子元素不一致：结构文件为 {1}，MOLog 为 {2}", idx, at.element, el_mo)
            )

    nspins_detected = 2 if 1 in files.ks_files else 1
    meta = parse_gamma_meta(files.out_file, files.struct_file, raw_atoms, nspins_hint=nspins_detected,
                            electrons_override=electrons, smear_temp_override=smear_temp_k)
    if meta.nspins == 2 and 1 not in files.ks_files:
        raise MOKPError(tr("体系为自旋极化 (UKS)，但未找到 KS_SPIN_2 的 .csr 文件"))

    z_map_norm = {norm_symbol(k): v for k, v in meta.z_eff_by_kind.items()}
    atoms = []
    for i, a in enumerate(raw_atoms):
        zeff = meta.z_eff_by_kind.get(a.element, z_map_norm.get(norm_symbol(a.element), 0.0))
        atoms.append(Atom(
            index=i + 1,
            element=a.element,
            z_nuc=0,
            z_eff=float(zeff),
            pos=a.pos,
            first_ao=mo_info.atom_first_ao[i],
            last_ao=mo_info.atom_last_ao[i],
        ))

    nao = mo_info.nao
    if progress:
        progress(0.15, tr("读取重叠矩阵 S (NAO={0})", nao))
    S = read_csr(files.s_file, nao, triangle)

    H_mats = {}
    eps_list = []
    C_list = []
    solve_warns = []

    for s in range(meta.nspins):
        if progress:
            progress(0.25 + 0.25 * s, tr("读取 KS 矩阵自旋 {0}/{1}", s + 1, meta.nspins))
        Hs = read_csr(files.ks_files[s], nao, triangle)
        H_mats[(0, s)] = Hs
        if progress:
            msg = tr("广义本征值求解 HC=SCε (自旋 {0}/{1}, NAO={2})", s + 1, meta.nspins, nao)
            if nao >= 1500:
                msg += tr("，大体系请稍候…")
            progress(0.35 + 0.25 * s, msg)
        eps, C, warns = solve_generalized_eigh(Hs, S)
        eps_list.append(eps)
        C_list.append(C)
        solve_warns.extend(w for w in warns if w not in solve_warns)

    if progress:
        progress(0.85, tr("计算轨道占据与构造体系数据"))

    occ_list, fermi_ha_list = compute_occupations(eps_list, meta.electrons, meta.nspins, meta.smear_temp_k)

    # Optional virtual truncation (above E_ref + max_unocc_ev)
    nmo = nao
    if max_unocc_ev is not None and max_unocc_ev > 0:
        keep_counts = []
        for eps, occ, ef_s in zip(eps_list, occ_list, fermi_ha_list):
            if ef_s is not None:
                ref_ha = ef_s
            else:
                occ_idx = np.where(occ > 1e-6)[0]
                ref_ha = float(eps[occ_idx[-1]]) if occ_idx.size else float(eps[0])
            cutoff_ha = ref_ha + float(max_unocc_ev) / HARTREE_EV
            n_keep = int(np.sum(eps <= cutoff_ha))
            n_occ = int(np.sum(occ > 1e-12))
            keep_counts.append(max(n_keep, min(nao, n_occ + 1)))
        nmo = min(nao, max(keep_counts))

    mokp = MOKPData(
        path=str(files.folder),
        natom=len(atoms),
        nspins=meta.nspins,
        nao=nao,
        nkp=1,
        nmo=nmo,
        use_real_wfn=True,
        ao_export="OVERLAP_MATRIX",
        cell=cell,
        atoms=atoms,
        kpoints=np.array([[0.0, 0.0, 0.0]], dtype=float),
        weights=np.array([1.0], dtype=float),
        ao_atom=mo_info.ao_atom,
        ao_shell=mo_info.ao_shell,
        ao_l=mo_info.ao_l,
        ao_m=mo_info.ao_m,
    )
    for s in range(meta.nspins):
        mokp.eig[(0, s)] = eps_list[s][:nmo]
        mokp.occ[(0, s)] = occ_list[s][:nmo]
        mokp.coeff[(0, s)] = C_list[s][:, :nmo].astype(complex)
    mokp.overlap[0] = S.astype(complex)
    mokp.warnings.extend(solve_warns)
    if len(files.all_mologs) > 1:
        mokp.warnings.append(
            tr("目录中共检测到 {0} 个 .MOLog 文件，已自动选用最终文件 {1}", len(files.all_mologs), files.molog_file.name)
        )
    if not meta.z_eff_by_kind:
        mokp.warnings.append(tr("未能从 .out/.inp 读取赝势价电子数 Z_eff：电荷数值可能不准，建议附带 CP2K .out 文件"))

    system = KSystem(mokp, ks_files=None, triangle=triangle, periodic=periodic)
    system.H = H_mats
    system.h_source = tr("KS_CSR_WRITE (Γ 点自行对角化)")
    system.warnings = [
        w for w in system.warnings
        if w not in (tr(NO_KS), tr(NO_KS_REBUILT))
    ]
    system.is_gamma_only = True
    system.gamma_dir = str(files.folder)
    system.gamma_files = files
    system.gamma_meta = meta
    system.gamma_ref = {
        "fermi_out_ha": meta.fermi_out_ha,
        "fermi_molog_ha": mo_info.fermi_ha,
        "fermi_calc_ha": max(f for f in fermi_ha_list if f is not None) if any(f is not None for f in fermi_ha_list) else None,
        "molog_evals": mo_info.printed_evals,
        "electrons_note": meta.source_note,
    }
    if progress:
        progress(1.0, tr("Γ 点数据准备完成"))
    return system


def gamma_extra_checks(system: KSystem) -> list[CheckResult]:
    """Cross-check computed eigenvalues and Fermi level against CP2K .out / .MOLog."""
    ref = getattr(system, "gamma_ref", None) or {}
    checks: list[CheckResult] = []

    molog_ev = ref.get("molog_evals") or {}
    max_ev_diff = None
    for s, vals in molog_ev.items():
        if (0, s) in system.d.eig and vals:
            n = min(len(vals), system.nmo)
            diff = float(np.max(np.abs(system.d.eig[(0, s)][:n] - np.array(vals[:n]))))
            max_ev_diff = diff if max_ev_diff is None else max(max_ev_diff, diff)
    if max_ev_diff is not None:
        checks.append(CheckResult(tr("与 MOLog 本征值最大差 (Ha)"), max_ev_diff, max_ev_diff < 1e-5,
                                  tr("核对自行对角化与 CP2K 输出轨道能量的一致性")))

    ef_cp2k = ref.get("fermi_out_ha") if ref.get("fermi_out_ha") is not None else ref.get("fermi_molog_ha")
    ef_calc = ref.get("fermi_calc_ha")
    if ef_cp2k is not None:
        if ef_calc is not None:
            df = abs(float(ef_calc) - float(ef_cp2k))
            checks.append(CheckResult(tr("与 CP2K 费米能差 (Ha)"), df, df < 1e-4,
                                      tr("计算 {0:.6f} vs CP2K {1:.6f} Ha", ef_calc, ef_cp2k)))
        else:
            last_s = system.ns - 1
            occ_s = system.occ(0, last_s)
            occ_idx = np.where(occ_s > 0.5 * system.g)[0]
            if occ_idx.size:
                hoco_ha = float(system.d.eig[(0, last_s)][occ_idx[-1]])
                df = abs(hoco_ha - float(ef_cp2k))
                checks.append(CheckResult(tr("HOCO 与 MOLog E(Fermi) 差 (Ha)"), df, df < 1e-4,
                                          f"HOCO {hoco_ha:.6f} vs MOLog {ef_cp2k:.6f} Ha"))
    return checks
