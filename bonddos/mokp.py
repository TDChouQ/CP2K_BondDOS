"""Reader for CP2K ``&MO_KP`` (``.mokp``, CP2K_KPOINT_MO_DUMP) and KS CSR files.

Versions of the .mokp format: 2.0 (CP2K 2026.2); 2.1 (the overlap block holds the metric M(k) with
C† M C = 1, which differs from S(k) for ultrasoft/PAW data); 2.2 (optional spinor block for spin-orbit
coupling after the scalar data of each k point; skipped here with a warning).

Format facts (CP2K v2026.2 ``kpoint_mo_dump.F`` / DBCSR ``csr_write``)
* energies always Hartree; lengths Angstrom or Bohr (header); k in fractional reciprocal coordinates
* ATOM_LIST rows: id, element, Z_nuc, Z_eff, x, y, z, first_AO, last_AO
* AO_LIST rows (OVERLAP_MATRIX mode): ao, atom, atom_shell_index, l, m   (m = -l..l)
* sparse MO records: ``mo_index ao_index value`` with format (2I6,1X,ES..)
* S(k) is written once per k (independent of spin); imaginary parts only for complex wfn
* KS CSR (k-space, REAL_SPACE F): ``row col re [im]`` (2I8, 2E23.14), 1-based, no header
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .constants import BOHR_ANG
from .i18n import N_, tr


NO_OVERLAP = N_("MO_KP 未使用 AO_EXPORT_TYPE OVERLAP_MATRIX：没有 S(k)，COOP/COBI/Mulliken 和 PDOS 不可用")
NO_KS = N_("未提供 KS_CSR 文件且 NMO<NAO：COHP 不可用（COOP/COBI/电荷/PDOS 仍可计算）")
NO_KS_REBUILT = N_("未提供 KS 文件，H(k) 由 S·C·ε·C†·S 重建（仅当 NMO=NAO 时严格成立）")


class MOKPError(ValueError):
    pass


class MissingData(ValueError):
    """The loaded files lack the matrix that the requested quantity needs."""


class MOKPNotFound(MOKPError):
    """There is no .mokp file at the given path."""


class SeveralKSSets(MOKPError):
    """The KS folder holds several sets of files and none can be chosen automatically."""


MOKP_TESTED = (2, 1)          # newest .mokp format version whose layout is supported completely


@dataclass(eq=False)
class Atom:
    index: int          # 1-based
    element: str
    z_nuc: int
    z_eff: float
    pos: np.ndarray     # Angstrom (raw printed coordinates)
    first_ao: int       # 1-based inclusive
    last_ao: int

    @property
    def label(self):
        return f"{self.element}{self.index}"

    @property
    def ao_slice(self):
        return slice(self.first_ao - 1, self.last_ao)


@dataclass(eq=False)
class MOKPData:
    path: str
    natom: int
    nspins: int
    nao: int
    nkp: int
    nmo: int
    use_real_wfn: bool
    ao_export: str
    cell: np.ndarray                    # 3x3 Angstrom, rows = lattice vectors a, b, c
    atoms: list
    kpoints: np.ndarray                 # (nkp, 3) fractional
    weights: np.ndarray                 # (nkp,)
    ao_atom: np.ndarray                 # (nao,) 1-based atom index
    ao_shell: np.ndarray                # (nao,) shell index within atom (1-based)
    ao_l: np.ndarray
    ao_m: np.ndarray
    eig: dict = field(default_factory=dict)     # (ik, is) -> (nmo,) Hartree, 0-based keys
    occ: dict = field(default_factory=dict)     # (ik, is) -> (nmo,)
    coeff: dict = field(default_factory=dict)   # (ik, is) -> (nao, nmo) complex
    overlap: dict = field(default_factory=dict) # ik -> (nao, nao) complex
    sparse_threshold: float = 0.0
    warnings: list = field(default_factory=list)

    @property
    def has_overlap(self):
        return len(self.overlap) == self.nkp

    def atom_of(self, i):
        return self.atoms[i - 1]

    def electrons(self):
        return float(sum(self.weights[k] * self.occ[(k, s)].sum() for (k, s) in self.occ))

    def degeneracy(self):
        """Spin degeneracy of one channel: 2 for restricted, 1 for UKS."""
        return 2.0 if self.nspins == 1 else 1.0


# Fortran ES/E edit descriptors drop the exponent letter when the exponent needs three digits
# (e.g. Fermi-smeared occupations such as ``2.91755220991368-102``).
_BARE_EXP = re.compile(r"(?<=[0-9.])([+-]\d{2,4})(?![0-9.])")


def _to_floats(text):
    """Whitespace separated Fortran reals -> 1-D float array (handles D exponents and ``1.0-102``)."""
    toks = text.split()
    try:
        return np.array(toks, dtype=float)
    except ValueError:
        text = text.replace("D", "E").replace("d", "e")
        try:
            return np.array(text.split(), dtype=float)
        except ValueError:
            return np.array(_BARE_EXP.sub(r"E\1", text).split(), dtype=float)


def _floats(lines):
    return _to_floats(" ".join(lines))


def _sparse(lines, ncol_expected=3):
    """Parse (2I6,1X,ESw.d) sparse records robustly (indices may fuse above 99999)."""
    if not lines:
        return np.zeros((0, 3))
    toks = " ".join(lines).split()
    if len(toks) == 3 * len(lines):
        return _to_floats(" ".join(toks)).reshape(-1, 3)
    out = np.empty((len(lines), 3))
    for i, ln in enumerate(lines):
        p = ln.split()
        if len(p) == 3:
            out[i] = [float(p[0]), float(p[1]), _to_floats(p[2])[0]]
        else:  # fixed width fallback
            out[i] = [float(ln[0:6]), float(ln[6:12]), _to_floats(ln[12:])[0]]
    return out


def read_mokp(path, progress=None, keep_coefficients=True) -> MOKPData:
    """Parse a .mokp file. ``progress(fraction, text)`` is called occasionally."""
    path = Path(path)
    size = max(1, path.stat().st_size)
    header = {}
    cell_rows = []
    atoms = []
    kpts = []
    ao_rows = []
    blocks = {}
    overlaps = {}
    section = None
    buf = []
    cur_k = cur_s = None
    sub = None
    seen_end = False
    length_unit = "bohr"
    read_bytes = 0
    last_report = 0.0
    nao = None
    nmo = None
    tmp = {}

    def flush_sub():
        nonlocal buf, sub
        if sub is None:
            buf = []
            return
        if section == "kspin":
            if sub == "eig":
                tmp["eig"] = _floats(buf)
            elif sub == "occ":
                tmp["occ"] = _floats(buf)
            elif sub == "cre":
                tmp["cre"] = _sparse(buf)
            elif sub == "cim":
                tmp["cim"] = _sparse(buf)
        elif section == "ovl":
            if sub == "sre":
                tmp["sre"] = _sparse(buf)
            elif sub == "sim":
                tmp["sim"] = _sparse(buf)
        buf = []
        sub = None

    in_spinors = False
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            read_bytes += len(line)
            if progress and read_bytes / size - last_report > 0.02:
                last_report = read_bytes / size
                progress(min(0.99, last_report), tr("读取 MO_KP 文件"))
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                t = s[1:].strip()
                tu = t.upper()
                if tu.startswith("BEGIN_SPINOR"):         # format 2.2: spin-orbit spinors, not supported
                    header["spinors"] = in_spinors = True
                    continue
                if tu.startswith("END_SPINOR"):
                    in_spinors = False
                    continue
                if in_spinors and not tu.startswith(("BEGIN_KPOINT_SPIN", "BEGIN_OVERLAP", "END_OF_FILE")):
                    continue
                in_spinors = False
                if tu.startswith("CP2K_KPOINT_MO_DUMP"):
                    header["version"] = t
                    continue
                if tu.startswith("ALL ENERGIES"):
                    length_unit = "angstrom" if "ANGSTROM" in tu else "bohr"
                    continue
                if tu.startswith("DIMENSIONS"):
                    nums = [int(x) for x in re.findall(r"-?\d+", t.split("=", 1)[1])]
                    header["natom"], header["nspins"], header["nao"], header["nkp"] = nums[:4]
                    nao = header["nao"]
                    continue
                if tu.startswith("NMO"):
                    header["nmo"] = int(t.split("=", 1)[1])
                    nmo = header["nmo"]
                    continue
                if tu.startswith("USE_REAL_WFN"):
                    header["use_real"] = "T" in t.split("=", 1)[1].upper()
                    continue
                if tu.startswith("AO_EXPORT_TYPE"):
                    header["ao_export"] = t.split("=", 1)[1].strip().upper()
                    continue
                if tu.startswith("SPARSE_THRESHOLD"):
                    header["thresh"] = float(t.split("=", 1)[1].replace("D", "E"))
                    continue
                if tu.startswith("CELL_VECTORS"):
                    section = "cell"
                    continue
                if tu.startswith("ATOM_LIST"):
                    section = "atoms"
                    continue
                if tu.startswith("KPOINT_LIST"):
                    section = "kpts"
                    continue
                if tu.startswith("AO_LIST"):
                    section = "aolist"
                    continue
                if tu.startswith("GTO_BASIS"):
                    section = "gto"
                    continue
                if tu.startswith("BEGIN_KPOINT_SPIN"):
                    nums = [int(x) for x in re.findall(r"\d+", t.split("=", 1)[1])]
                    cur_k, cur_s = nums[0] - 1, nums[1] - 1
                    section = "kspin"
                    tmp.clear()
                    continue
                if tu.startswith("END_KPOINT_SPIN"):
                    flush_sub()
                    if "eig" not in tmp or "occ" not in tmp:
                        raise MOKPError(tr("k 点 {0} 自旋 {1} 缺少本征值或占据数", cur_k + 1, cur_s + 1))
                    key = (cur_k, cur_s)
                    if key in blocks:
                        raise MOKPError(tr("k 点 {0} 自旋 {1} 重复出现：文件可能包含多次输出，请只保留最后一次", cur_k + 1, cur_s + 1))
                    if keep_coefficients:
                        c = np.zeros((nao, nmo), dtype=complex)
                        cre = tmp.get("cre", np.zeros((0, 3)))
                        if cre.size:
                            mo = cre[:, 0].astype(int) - 1
                            ao = cre[:, 1].astype(int) - 1
                            c[ao, mo] = cre[:, 2]
                        cim = tmp.get("cim")
                        if cim is not None and cim.size:
                            mo = cim[:, 0].astype(int) - 1
                            ao = cim[:, 1].astype(int) - 1
                            c[ao, mo] += 1j * cim[:, 2]
                    else:
                        c = None
                    blocks[key] = (tmp["eig"][:nmo], tmp["occ"][:nmo], c)
                    tmp.clear()
                    section = None
                    continue
                if tu.startswith("BEGIN_OVERLAP"):
                    cur_k = int(re.findall(r"\d+", t.split("=", 1)[1])[0]) - 1
                    section = "ovl"
                    tmp.clear()
                    continue
                if tu.startswith("END_OVERLAP"):
                    flush_sub()
                    smat = np.zeros((nao, nao), dtype=complex)
                    sre = tmp.get("sre", np.zeros((0, 3)))
                    if sre.size:
                        smat[sre[:, 0].astype(int) - 1, sre[:, 1].astype(int) - 1] = sre[:, 2]
                    sim = tmp.get("sim")
                    if sim is not None and sim.size:
                        smat[sim[:, 0].astype(int) - 1, sim[:, 1].astype(int) - 1] += 1j * sim[:, 2]
                    overlaps[cur_k] = smat
                    tmp.clear()
                    section = None
                    continue
                if tu.startswith("EIGENVALUES"):
                    flush_sub(); sub = "eig"; continue
                if tu.startswith("OCCUPATIONS"):
                    flush_sub(); sub = "occ"; continue
                if tu.startswith("MO_COEFF_RE"):
                    flush_sub(); sub = "cre"; continue
                if tu.startswith("MO_COEFF_IM"):
                    flush_sub(); sub = "cim"; continue
                if tu.startswith("OVERLAP_RE"):
                    flush_sub(); sub = "sre"; continue
                if tu.startswith("OVERLAP_IM"):
                    flush_sub(); sub = "sim"; continue
                if tu.startswith("END_OF_FILE"):
                    seen_end = True
                    section = None
                    continue
                continue
            # data line
            if in_spinors:
                continue
            if section == "cell":
                cell_rows.append([float(x) for x in s.split()[:3]])
                if len(cell_rows) == 3:
                    section = None
            elif section == "atoms":
                p = s.split()
                atoms.append(p)
            elif section == "kpts":
                p = s.split()
                kpts.append([float(x) for x in p[1:5]])
            elif section == "aolist":
                ao_rows.append([int(x) for x in s.split()[:5]])
            elif section in ("kspin", "ovl") and sub is not None:
                buf.append(s)
    if "nao" not in header:
        raise MOKPError(tr("不是有效的 CP2K MO_KP 文件（缺少 DIMENSIONS 行）"))
    if not seen_end:
        raise MOKPError(tr("MO_KP 文件不完整（缺少 END_OF_FILE），计算可能未正常结束或文件被截断"))
    scale = 1.0 if length_unit == "angstrom" else BOHR_ANG
    cell = np.array(cell_rows, float) * scale
    at = []
    for p in atoms:
        at.append(Atom(index=int(p[0]), element=p[1], z_nuc=int(p[2]), z_eff=float(p[3]),
                       pos=np.array([float(p[4]), float(p[5]), float(p[6])]) * scale,
                       first_ao=int(p[7]), last_ao=int(p[8])))
    if len(at) != header["natom"]:
        raise MOKPError(tr("ATOM_LIST 行数 {0} 与 natom={1} 不符", len(at), header['natom']))
    kp = np.array(kpts, float)
    if kp.shape[0] != header["nkp"]:
        raise MOKPError(tr("KPOINT_LIST 行数 {0} 与 nkp={1} 不符", kp.shape[0], header['nkp']))
    nao = header["nao"]
    ao_atom = np.zeros(nao, int)
    ao_shell = np.zeros(nao, int)
    ao_l = np.zeros(nao, int)
    ao_m = np.zeros(nao, int)
    if ao_rows:
        a = np.array(ao_rows, int)
        idx = a[:, 0] - 1
        ao_atom[idx], ao_shell[idx], ao_l[idx], ao_m[idx] = a[:, 1], a[:, 2], a[:, 3], a[:, 4]
    else:
        for atm in at:
            ao_atom[atm.first_ao - 1:atm.last_ao] = atm.index
    wts = kp[:, 3].copy()
    if wts.size and abs(wts.sum() - 1.0) < 1e-6:
        wts /= wts.sum()                 # weights are printed with 9 digits only
    data = MOKPData(path=str(path), natom=header["natom"], nspins=header["nspins"], nao=nao, nkp=header["nkp"],
                    nmo=header.get("nmo", 0), use_real_wfn=header.get("use_real", False),
                    ao_export=header.get("ao_export", "?"), cell=cell, atoms=at, kpoints=kp[:, :3],
                    weights=wts, ao_atom=ao_atom, ao_shell=ao_shell, ao_l=ao_l, ao_m=ao_m,
                    sparse_threshold=header.get("thresh", 0.0))
    for (k, s), (e, o, c) in blocks.items():
        data.eig[(k, s)] = e
        data.occ[(k, s)] = o
        if c is not None:
            data.coeff[(k, s)] = c
    data.overlap = overlaps
    missing = [(k + 1, s + 1) for k in range(data.nkp) for s in range(data.nspins) if (k, s) not in data.eig]
    if missing:
        raise MOKPError(tr("缺少 k/自旋数据块: {0}{1}", missing[:6], ' ...' if len(missing) > 6 else ''))
    ver = re.search(r"VERSION\s+(\d+)\.(\d+)", header.get("version", "").upper())
    if ver and (int(ver[1]), int(ver[2])) > MOKP_TESTED:
        data.warnings.append(tr("这个 .mokp 的格式版本是 {0}.{1}，比本软件支持的 {2}.{3} 新，"
                             "没有用这种文件测试过：请先看检查结果是否全部通过，并留意软件更新", ver[1], ver[2], MOKP_TESTED[0], MOKP_TESTED[1]))
    if header.get("spinors"):
        data.warnings.append(tr("文件里有自旋轨道耦合（SOC）的旋量数据，本软件还不支持，已跳过：下面所有结果只用不含 SOC 的标量轨道，"
                             "不能当作含 SOC 的结果"))
    if data.ao_export != "OVERLAP_MATRIX":
        data.warnings.append(tr(NO_OVERLAP))
    elif not data.has_overlap:
        raise MOKPError(tr("AO_EXPORT_TYPE=OVERLAP_MATRIX 但缺少部分 k 点的重叠矩阵"))
    if progress:
        progress(1.0, tr("MO_KP 读取完成"))
    return data


def read_mokp_structure(path) -> tuple[np.ndarray, list[Atom]]:
    """Lightweight reader that extracts only cell vectors (Å) and ATOM_LIST from a .mokp file."""
    path = Path(path)
    if not path.is_file():
        raise MOKPNotFound(tr("找不到 MO_KP 文件: {0}", path))
    header = {}
    cell_rows = []
    atoms = []
    section = None
    length_unit = "bohr"

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                tu = s[1:].strip().upper()
                if tu.startswith("ALL ENERGIES"):
                    length_unit = "angstrom" if "ANGSTROM" in tu else "bohr"
                elif tu.startswith("DIMENSIONS"):
                    nums = [int(x) for x in re.findall(r"-?\d+", tu.split("=", 1)[1])]
                    header["natom"] = nums[0]
                elif tu.startswith("CELL_VECTORS"):
                    section = "cell"
                elif tu.startswith("ATOM_LIST"):
                    section = "atoms"
                elif tu.startswith(("KPOINT_LIST", "AO_LIST", "GTO_BASIS", "BEGIN_KPOINT_SPIN", "END_OF_FILE")):
                    section = None
                    if "natom" in header and len(cell_rows) == 3 and len(atoms) == header["natom"]:
                        break
                else:
                    section = None
                continue
            if section == "cell":
                cell_rows.append([float(x) for x in s.split()[:3]])
                if len(cell_rows) == 3:
                    section = None
            elif section == "atoms":
                atoms.append(s.split())
                if "natom" in header and len(atoms) == header["natom"]:
                    section = None
                    if len(cell_rows) == 3:
                        break

    if "natom" not in header:
        raise MOKPError(tr("不是有效的 CP2K MO_KP 文件（缺少 DIMENSIONS 行）"))
    if len(cell_rows) != 3:
        raise MOKPError(tr("MO_KP 文件缺少完整的 CELL_VECTORS"))
    if len(atoms) != header["natom"]:
        raise MOKPError(tr("ATOM_LIST 行数 {0} 与 natom={1} 不符", len(atoms), header['natom']))

    scale = 1.0 if length_unit == "angstrom" else BOHR_ANG
    cell = np.array(cell_rows, dtype=float) * scale
    at = []
    for p in atoms:
        at.append(Atom(index=int(p[0]), element=p[1], z_nuc=int(p[2]), z_eff=float(p[3]),
                       pos=np.array([float(p[4]), float(p[5]), float(p[6])], dtype=float) * scale,
                       first_ao=int(p[7]), last_ao=int(p[8])))
    return cell, at


# ---------------------------------------------------------------- KS CSR files

_KS_RE = re.compile(r"^(?P<prefix>.*?)KS_SPIN_(?P<spin>\d+)_K_(?P<k>\d+)(?P<suffix>.*)\.csr$", re.I)


def find_ks_sets(folder):
    """Group KS CSR files by (prefix, suffix). Returns {set_label: {(ispin0, ik0): Path}}."""
    folder = Path(folder)
    sets = {}
    if not folder.is_dir():
        return sets
    for p in sorted(folder.iterdir()):
        m = _KS_RE.match(p.name)
        if not m:
            continue
        label = f"{m.group('prefix')}KS_SPIN_*_K_*{m.group('suffix')}.csr"
        sets.setdefault(label, {})[(int(m.group("spin")) - 1, int(m.group("k")) - 1)] = p
    return sets


def diagnose_ks_folder(folder):
    """Hints for a folder in which no usable ``*KS_SPIN_<s>_K_<k>*.csr`` file was found."""
    folder = Path(folder)
    if not folder.is_dir():
        return [tr("KS 文件夹不存在: {0}", folder)]
    names = [p.name for p in folder.iterdir() if p.is_file()]
    csr = [n for n in names if n.lower().endswith(".csr")]
    if any(re.search(r"KS_SPIN_\d+-", n, re.I) for n in csr):
        return [tr("找到的是没有 k 点标记的 KS 文件（…KS_SPIN_1-1_0.csr）：CP2K 输入里没有 &KPOINTS。"
                "只算 Γ 点也必须写 &KPOINTS / SCHEME GAMMA，否则不会输出 .mokp 和逐 k 点的 KS 矩阵")]
    if any(re.search(r"KS_SPIN_\d+_R_", n, re.I) for n in csr):
        return [tr("找到的是实空间 KS 矩阵（KS_CSR_WRITE 的 REAL_SPACE T）：请改为 REAL_SPACE F 输出 H(k)")]
    if csr:
        return [tr("文件夹里的 .csr 文件名不含 KS_SPIN_<s>_K_<k>，无法识别为 KS_CSR_WRITE 的 k 空间输出")]
    return [tr("KS 文件夹里没有 .csr 文件：请在 CP2K 输入的 &DFT/&PRINT 中加入 &KS_CSR_WRITE ON 段")]


_CSR_BLOCK = 4 << 20          # characters of text parsed at a time


def read_csr(path, nao, triangle="FULL") -> np.ndarray:
    """Read a DBCSR text CSR dump into a dense (nao, nao) matrix (Hartree).

    Complex for files with an imaginary column, real for files without one (Gamma point).  The text is parsed
    in blocks, so the peak memory stays close to the size of the matrix itself.
    """
    path = Path(path)
    m = None
    ncol = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        while True:
            block = fh.readlines(_CSR_BLOCK)
            if not block:
                break
            lines = [ln for ln in block if ln.strip() and not ln.lstrip().startswith(("#", "!"))]
            if not lines:
                continue
            if m is None:
                ncol = len(lines[0].split())
                if ncol not in (3, 4):
                    raise MOKPError(tr("{0}: 每行应为 3 或 4 列（行 列 实部 [虚部]），实际 {1} 列；不支持 BINARY T", path.name, ncol))
                m = np.zeros((nao, nao), dtype=complex if ncol == 4 else float)
            arr = _to_floats(" ".join(lines))
            if arr.size != ncol * len(lines):
                raise MOKPError(tr("{0}: 列数不一致，文件可能被截断", path.name))
            arr = arr.reshape(-1, ncol)
            r = arr[:, 0].astype(int) - 1
            c = arr[:, 1].astype(int) - 1
            if r.min() < 0 or c.min() < 0 or r.max() >= nao or c.max() >= nao:
                raise MOKPError(tr("{0}: 矩阵索引超出 AO 数 {1}，KS 文件与 MO_KP 不是同一体系？", path.name, nao))
            m[r, c] = arr[:, 2] + 1j * arr[:, 3] if ncol == 4 else arr[:, 2]
    if m is None:
        raise MOKPError(tr("{0}: 空文件", path.name))
    upper = triangle.upper() == "UPPER"
    if not upper and nao > 1:
        # UPPER_TRIANGULAR T that was not declared: strictly lower triangle empty, upper triangle not
        upper = not any(m[i, :i].any() for i in range(1, nao)) and any(m[i, i + 1:].any() for i in range(nao - 1))
    if upper:
        for i in range(1, nao):
            m[i, :i] = m[:i, i].conj()
    return m
