"""Pure-math 3D crystal structure scene builder, camera projection, picker, and file parsers (no Qt)."""
from __future__ import annotations

import itertools
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .constants import BOHR_ANG
from .i18n import tr
from .mokp import Atom, read_mokp_structure

DEFAULT_RADIUS = 1.20
DEFAULT_COLOR = (180, 180, 180)

# Non-metals and metalloids (excluded from metal-metal bond suppression).
NONMETALS_AND_METALLOIDS = frozenset({
    "H", "He",
    "B", "C", "N", "O", "F", "Ne",
    "Si", "P", "S", "Cl", "Ar",
    "Ge", "As", "Se", "Br", "Kr",
    "Sb", "Te", "I", "Xe",
    "At", "Rn",
})

# Covalent radii in Angstrom from Cordero et al., Dalton Trans. 2008, 2832-2838
# (low-spin values for Mn/Fe/Co, sp3 for C; covering H-Rn plus common actinides).
COVALENT_RADII: dict[str, float] = {
    "H": 0.31, "He": 0.28,
    "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32,
    "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20,
    "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38,
    "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
    "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87,
    "Lu": 1.87, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36,
    "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Po": 1.40, "At": 1.50, "Rn": 1.50,
    "Fr": 2.60, "Ra": 2.21, "Ac": 2.15, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
    "Am": 1.80, "Cm": 1.69,
}

# Jmol / CPK RGB color palette covering H-Rn plus common actinides.
CPK_COLORS: dict[str, tuple[int, int, int]] = {
    "H": (255, 255, 255), "He": (217, 255, 255),
    "Li": (204, 128, 255), "Be": (194, 255, 0), "B": (255, 181, 181), "C": (110, 110, 110),
    "N": (48, 80, 248), "O": (235, 30, 30), "F": (144, 224, 80), "Ne": (179, 227, 245),
    "Na": (171, 92, 242), "Mg": (138, 255, 0), "Al": (191, 166, 166), "Si": (240, 200, 160),
    "P": (255, 128, 0), "S": (245, 225, 48), "Cl": (31, 240, 31), "Ar": (128, 209, 227),
    "K": (143, 64, 212), "Ca": (61, 255, 0), "Sc": (230, 230, 230), "Ti": (191, 194, 199),
    "V": (166, 166, 171), "Cr": (138, 153, 199), "Mn": (156, 122, 199), "Fe": (224, 102, 51),
    "Co": (240, 144, 160), "Ni": (80, 208, 80), "Cu": (200, 128, 51), "Zn": (125, 128, 176),
    "Ga": (194, 143, 143), "Ge": (102, 143, 143), "As": (189, 128, 227), "Se": (255, 161, 0),
    "Br": (166, 41, 41), "Kr": (92, 184, 209),
    "Rb": (112, 46, 176), "Sr": (0, 255, 0), "Y": (148, 255, 255), "Zr": (148, 224, 224),
    "Nb": (115, 194, 201), "Mo": (84, 181, 181), "Tc": (59, 158, 158), "Ru": (36, 143, 143),
    "Rh": (10, 125, 140), "Pd": (0, 105, 133), "Ag": (192, 192, 192), "Cd": (255, 217, 143),
    "In": (166, 117, 115), "Sn": (102, 128, 128), "Sb": (158, 99, 181), "Te": (212, 122, 0),
    "I": (148, 0, 148), "Xe": (66, 158, 176),
    "Cs": (87, 23, 143), "Ba": (0, 201, 0), "La": (112, 212, 255), "Ce": (255, 255, 199),
    "Pr": (217, 255, 199), "Nd": (199, 255, 199), "Pm": (163, 255, 199), "Sm": (143, 255, 199),
    "Eu": (97, 255, 199), "Gd": (69, 255, 199), "Tb": (48, 255, 199), "Dy": (31, 255, 199),
    "Ho": (0, 255, 156), "Er": (0, 230, 117), "Tm": (0, 212, 82), "Yb": (0, 191, 56),
    "Lu": (0, 171, 36), "Hf": (77, 194, 255), "Ta": (77, 166, 255), "W": (33, 148, 214),
    "Re": (38, 125, 171), "Os": (38, 102, 150), "Ir": (23, 84, 135), "Pt": (208, 208, 224),
    "Au": (255, 209, 35), "Hg": (184, 184, 208), "Tl": (166, 84, 77), "Pb": (87, 89, 97),
    "Bi": (158, 79, 181), "Po": (171, 92, 0), "At": (117, 79, 69), "Rn": (66, 130, 150),
    "Fr": (66, 0, 102), "Ra": (0, 125, 0), "Ac": (112, 171, 250), "Th": (0, 186, 255),
    "Pa": (0, 161, 255), "U": (0, 143, 255), "Np": (0, 128, 255), "Pu": (0, 107, 255),
    "Am": (84, 92, 242), "Cm": (120, 92, 227),
}


def norm_symbol(element: str) -> str:
    """Normalize CP2K KIND / element tag like 'Mn1', 'O_surf', 'FE' -> 'Mn', 'O', 'Fe'."""
    head = str(element).strip().split("_", 1)[0]
    m = re.match(r"([A-Za-z]+)", head)
    if not m:
        return ""
    s = m.group(1)
    if len(s) >= 2 and s[0].upper() + s[1].lower() in COVALENT_RADII:
        return s[0].upper() + s[1].lower()
    if s[0].upper() in COVALENT_RADII:
        return s[0].upper()
    return s[0].upper() + s[1:].lower()


def is_metal(element: str) -> bool:
    sym = norm_symbol(element)
    return sym in COVALENT_RADII and sym not in NONMETALS_AND_METALLOIDS


def covalent_radius(element: str) -> float:
    return COVALENT_RADII.get(norm_symbol(element), DEFAULT_RADIUS)


def element_color(element: str) -> tuple[int, int, int]:
    return CPK_COLORS.get(norm_symbol(element), DEFAULT_COLOR)


@dataclass(frozen=True)
class SceneAtom:
    index: int                      # 1-based CP2K atom index
    element: str
    pos: np.ndarray                 # Cartesian Angstrom
    frac: np.ndarray                # fractional in wrapped [0, 1) cell frame + cell_shift (zeros if no cell)
    shift: tuple[int, int, int]     # raw-frame lattice shift: pos == raw_pos + shift @ cell
    cell_shift: tuple[int, int, int]  # (0,0,0) for home cell atoms
    is_image: bool
    radius: float
    color: tuple[int, int, int]

    @property
    def label(self) -> str:
        return f"{self.element}{self.index}"


@dataclass(frozen=True)
class SceneBond:
    a: int          # 0-based index into StructureScene.atoms (a < b)
    b: int
    length: float   # Angstrom


@dataclass
class StructureScene:
    cell: np.ndarray
    periodic: tuple[bool, bool, bool]
    atoms: list[SceneAtom]
    bonds: list[SceneBond]
    n_home: int
    wrap_shifts: np.ndarray         # (n_home, 3) int: home_frac = raw_frac + wrap_shifts
    has_cell: bool = True
    _lookup: dict[tuple[int, tuple[int, int, int]], int] = field(default_factory=dict, repr=False)
    _positions: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)), repr=False)
    _radii: np.ndarray = field(default_factory=lambda: np.zeros(0), repr=False)

    def __post_init__(self):
        self._lookup = {(a.index, a.shift): i for i, a in enumerate(self.atoms)}
        if self.atoms:
            self._positions = np.array([a.pos for a in self.atoms], dtype=float)
            self._radii = np.array([a.radius for a in self.atoms], dtype=float)
        else:
            self._positions = np.zeros((0, 3), dtype=float)
            self._radii = np.zeros(0, dtype=float)

    @property
    def positions(self) -> np.ndarray:
        return self._positions

    @property
    def radii(self) -> np.ndarray:
        return self._radii

    def find_atom(self, index: int, shift: tuple[int, int, int]) -> int | None:
        return self._lookup.get((int(index), tuple(int(x) for x in shift)))


def _spatial_grid_pairs(pos_a: np.ndarray, rad_a: np.ndarray, metal_a: np.ndarray,
                        pos_b: np.ndarray, rad_b: np.ndarray, metal_b: np.ndarray,
                        bond_scale: float, metal_metal_bonds: bool,
                        d_min: float = 0.4) -> list[tuple[int, int, float]]:
    """Find (i, j, dist) with d_min <= dist < bond_scale * (r_i + r_j), optionally excluding metal-metal."""
    if len(pos_a) == 0 or len(pos_b) == 0:
        return []
    max_d = float((np.max(rad_a) + np.max(rad_b)) * bond_scale)
    cell_size = max(max_d, 0.5)
    inv_h = 1.0 / cell_size
    bins_b: dict[tuple[int, int, int], list[int]] = {}
    keys_b = np.floor(pos_b * inv_h).astype(int)
    for j, k in enumerate(keys_b):
        key = (int(k[0]), int(k[1]), int(k[2]))
        bins_b.setdefault(key, []).append(j)

    keys_a = np.floor(pos_a * inv_h).astype(int)
    pairs = []
    offsets = list(itertools.product((-1, 0, 1), repeat=3))
    for i, k in enumerate(keys_a):
        kx, ky, kz = int(k[0]), int(k[1]), int(k[2])
        cand = []
        for dx, dy, dz in offsets:
            hit = bins_b.get((kx + dx, ky + dy, kz + dz))
            if hit:
                cand.extend(hit)
        if not cand:
            continue
        c_arr = np.asarray(cand, dtype=int)
        diff = pos_b[c_arr] - pos_a[i]
        d2 = np.einsum("ij,ij->i", diff, diff)
        thresh = (rad_a[i] + rad_b[c_arr]) * bond_scale
        mask = (d2 >= d_min * d_min) & (d2 < thresh * thresh)
        if not metal_metal_bonds and bool(metal_a[i]):
            mask &= ~metal_b[c_arr]
        for idx in np.where(mask)[0]:
            j = int(c_arr[idx])
            pairs.append((i, j, float(math.sqrt(d2[idx]))))
    return pairs


def build_scene(cell, atoms, periodic=(True, True, True), bond_scale=1.15,
                image_tol=0.02, metal_metal_bonds=False) -> StructureScene:
    """Build 3D scene with wrapped home atoms (in exact input order), boundary/bonded images, and home-touching bonds."""
    n_home = len(atoms)
    if cell is None:
        cell_arr = np.zeros((3, 3), dtype=float)
        has_cell = False
    else:
        cell_arr = np.asarray(cell, dtype=float)
        has_cell = cell_arr.shape == (3, 3) and abs(float(np.linalg.det(cell_arr))) > 1e-12
    per = tuple(bool(x) for x in periodic) if has_cell else (False, False, False)

    if n_home == 0:
        return StructureScene(cell=cell_arr, periodic=per, atoms=[], bonds=[], n_home=0,
                              wrap_shifts=np.zeros((0, 3), dtype=int), has_cell=has_cell)

    raw_pos = np.array([np.asarray(a.pos, dtype=float) for a in atoms], dtype=float)
    radii = np.array([covalent_radius(a.element) for a in atoms], dtype=float)
    metals = np.array([is_metal(a.element) for a in atoms], dtype=bool)
    colors = [element_color(a.element) for a in atoms]

    if has_cell:
        inv_cell = np.linalg.inv(cell_arr)
        frac_raw = raw_pos @ inv_cell
    else:
        inv_cell = None
        frac_raw = np.zeros((n_home, 3), dtype=float)

    wrap_shifts = np.zeros((n_home, 3), dtype=int)
    for ax in range(3):
        if per[ax]:
            wrap_shifts[:, ax] = -np.floor(frac_raw[:, ax] + 1e-9).astype(int)

    frac_cell = frac_raw + wrap_shifts
    home_pos = raw_pos + wrap_shifts @ cell_arr if has_cell else raw_pos.copy()

    home_atoms = [
        SceneAtom(
            index=int(atoms[i].index),
            element=str(atoms[i].element),
            pos=home_pos[i],
            frac=frac_cell[i],
            shift=(int(wrap_shifts[i, 0]), int(wrap_shifts[i, 1]), int(wrap_shifts[i, 2])),
            cell_shift=(0, 0, 0),
            is_image=False,
            radius=float(radii[i]),
            color=colors[i],
        )
        for i in range(n_home)
    ]

    image_keys: set[tuple[int, tuple[int, int, int]]] = set()

    # 1. Boundary images (atoms near cell faces/edges/corners within image_tol)
    if has_cell and any(per):
        for i in range(n_home):
            ax_opts = []
            for ax in range(3):
                opts = [0]
                if per[ax]:
                    f = frac_cell[i, ax]
                    if f <= image_tol:
                        opts.append(1)
                    if f >= 1.0 - image_tol:
                        opts.append(-1)
                ax_opts.append(opts)
            for cs in itertools.product(*ax_opts):
                if cs != (0, 0, 0):
                    image_keys.add((i, cs))

    # 2. Periodic images bonded to any home atom
    if has_cell and any(per) and inv_cell is not None:
        max_d = 2.0 * float(np.max(radii)) * float(bond_scale)
        n_rep = [
            min(4, int(math.ceil(max_d * float(np.linalg.norm(inv_cell[:, ax])))) + 1) if per[ax] else 0
            for ax in range(3)
        ]
        bb_min = home_pos.min(axis=0) - (max_d + 1e-5)
        bb_max = home_pos.max(axis=0) + (max_d + 1e-5)

        cand_pos_list = []
        cand_meta = []
        for cs in itertools.product(*(range(-r, r + 1) for r in n_rep)):
            if cs == (0, 0, 0):
                continue
            shift_vec = np.asarray(cs, dtype=float) @ cell_arr
            shifted = home_pos + shift_vec
            mask = np.all((shifted >= bb_min) & (shifted <= bb_max), axis=1)
            for j in np.where(mask)[0]:
                cand_pos_list.append(shifted[j])
                cand_meta.append((int(j), cs))

        if cand_pos_list:
            cand_pos = np.asarray(cand_pos_list, dtype=float)
            cand_rad = np.array([radii[j] for j, _ in cand_meta], dtype=float)
            cand_met = np.array([metals[j] for j, _ in cand_meta], dtype=bool)
            for _, c_idx, _ in _spatial_grid_pairs(home_pos, radii, metals, cand_pos, cand_rad, cand_met,
                                                    bond_scale, metal_metal_bonds):
                image_keys.add(cand_meta[c_idx])

    sorted_images = sorted(image_keys, key=lambda item: (item[0], item[1]))
    image_atoms = []
    for i, cs in sorted_images:
        w = wrap_shifts[i]
        raw_shift = (int(w[0] + cs[0]), int(w[1] + cs[1]), int(w[2] + cs[2]))
        pos = home_pos[i] + np.asarray(cs, dtype=float) @ cell_arr
        frac = frac_cell[i] + np.asarray(cs, dtype=float)
        image_atoms.append(
            SceneAtom(
                index=int(atoms[i].index),
                element=str(atoms[i].element),
                pos=pos,
                frac=frac,
                shift=raw_shift,
                cell_shift=cs,
                is_image=True,
                radius=float(radii[i]),
                color=colors[i],
            )
        )

    scene_atoms = home_atoms + image_atoms
    all_pos = np.array([a.pos for a in scene_atoms], dtype=float)
    all_rad = np.array([a.radius for a in scene_atoms], dtype=float)
    all_met = np.array([is_metal(a.element) for a in scene_atoms], dtype=bool)

    # Only keep bonds with at least one home endpoint (no image-image clutter)
    seen_bonds: set[tuple[int, int]] = set()
    bonds: list[SceneBond] = []
    for i, j, dist in _spatial_grid_pairs(home_pos, radii, metals, all_pos, all_rad, all_met,
                                          bond_scale, metal_metal_bonds):
        u, v = (i, j) if i < j else (j, i)
        if u == v or (u, v) in seen_bonds:
            continue
        seen_bonds.add((u, v))
        bonds.append(SceneBond(u, v, dist))
    bonds.sort(key=lambda b: (b.a, b.b))

    return StructureScene(
        cell=cell_arr,
        periodic=per,
        atoms=scene_atoms,
        bonds=bonds,
        n_home=n_home,
        wrap_shifts=wrap_shifts,
        has_cell=has_cell,
    )


def compress_indices(indices) -> str:
    """Format 1-based atom indices compactly, e.g. [1, 2, 3, 4, 9] -> '1-4,9'."""
    vals = sorted({int(i) for i in indices if int(i) > 0})
    if not vals:
        return ""
    parts = []
    start = end = vals[0]
    for v in vals[1:]:
        if v == end + 1:
            end = v
        else:
            if end >= start + 2:
                parts.append(f"{start}-{end}")
            elif end == start + 1:
                parts.append(f"{start},{end}")
            else:
                parts.append(str(start))
            start = end = v
    if end >= start + 2:
        parts.append(f"{start}-{end}")
    elif end == start + 1:
        parts.append(f"{start},{end}")
    else:
        parts.append(str(start))
    return ",".join(parts)


def cp2k_list(indices) -> str:
    """Format 1-based atom indices in CP2K LIST syntax, e.g. [1, 2, 3, 4, 9] -> 'LIST 1..4 9'."""
    vals = sorted({int(i) for i in indices if int(i) > 0})
    if not vals:
        return ""
    parts = []
    start = end = vals[0]
    for v in vals[1:]:
        if v == end + 1:
            end = v
        else:
            if end >= start + 2:
                parts.append(f"{start}..{end}")
            elif end == start + 1:
                parts.append(f"{start} {end}")
            else:
                parts.append(str(start))
            start = end = v
    if end >= start + 2:
        parts.append(f"{start}..{end}")
    elif end == start + 1:
        parts.append(f"{start} {end}")
    else:
        parts.append(str(start))
    return "LIST " + " ".join(parts)


def bond_text(a: int, shift_a: tuple[int, int, int], b: int, shift_b: tuple[int, int, int],
              structure=None) -> str:
    """Format a bond definition matching CP2K_BondDOS BondRequest.parse & bonding.py conventions."""
    a = int(a)
    b = int(b)
    r = (int(shift_b[0]) - int(shift_a[0]),
         int(shift_b[1]) - int(shift_a[1]),
         int(shift_b[2]) - int(shift_a[2]))
    if a == b and r == (0, 0, 0):
        raise ValueError(tr("同一原子 R=(0,0,0) 不是化学键"))
    if structure is not None:
        try:
            nearest = structure.nearest(a, b, all_equivalent=True)
            if len(nearest) == 1 and tuple(nearest[0][0]) == r:
                return f"{a} {b}"
        except Exception:
            pass
    return f"{a} {b} {r[0]} {r[1]} {r[2]}"


def atom_distance(p1, p2) -> float:
    return float(np.linalg.norm(np.asarray(p2, dtype=float) - np.asarray(p1, dtype=float)))


def bond_angle(p1, p2, p3) -> float:
    """Angle p1-p2-p3 in degrees [0, 180]."""
    v1 = np.asarray(p1, dtype=float) - np.asarray(p2, dtype=float)
    v2 = np.asarray(p3, dtype=float) - np.asarray(p2, dtype=float)
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 < 1e-12 or n2 < 1e-12:
        return 0.0
    cos_a = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return math.degrees(math.acos(cos_a))


def dihedral_angle(p1, p2, p3, p4) -> float:
    """Signed dihedral angle p1-p2-p3-p4 in degrees [-180, 180]."""
    p1 = np.asarray(p1, dtype=float)
    p2 = np.asarray(p2, dtype=float)
    p3 = np.asarray(p3, dtype=float)
    p4 = np.asarray(p4, dtype=float)
    b0 = -(p2 - p1)
    b1 = p3 - p2
    b2 = p4 - p3
    n_b1 = float(np.linalg.norm(b1))
    if n_b1 < 1e-12:
        return 0.0
    b1 /= n_b1
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    if float(np.linalg.norm(v)) < 1e-12 or float(np.linalg.norm(w)) < 1e-12:
        return 0.0
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return math.degrees(math.atan2(y, x))


# ------------------------------------------------------------------ generic structure readers

def _strip_cp2k_comment(line: str) -> str:
    in_sq = in_dq = False
    out = []
    for ch in line:
        if ch == "'" and not in_dq:
            in_sq = not in_sq
        elif ch == '"' and not in_sq:
            in_dq = not in_dq
        elif ch in ("!", "#") and not in_sq and not in_dq:
            break
        out.append(ch)
    return "".join(out).strip()


def _cell_from_abc(abc: list[float], angles_deg: list[float]) -> np.ndarray:
    a, b, c = [float(x) for x in abc]
    alpha, beta, gamma = [math.radians(float(x)) for x in angles_deg]
    ca, cb, cg = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sg = math.sin(gamma)
    if abs(sg) < 1e-12:
        raise ValueError(tr("晶胞 γ 角非法"))
    va = [a, 0.0, 0.0]
    vb = [b * cg, b * sg, 0.0]
    cx = c * cb
    cy = c * (ca - cb * cg) / sg
    cz2 = max(0.0, c * c - cx * cx - cy * cy)
    vc = [cx, cy, math.sqrt(cz2)]
    return np.array([va, vb, vc], dtype=float)


def _unit_scale(token: str, default: float = 1.0) -> float:
    t = token.strip("[]").lower()
    if "bohr" in t or t == "au":
        return BOHR_ANG
    if "angstrom" in t or "ang" in t:
        return 1.0
    return default


def read_xyz(path) -> tuple[np.ndarray | None, list[Atom], tuple[bool, bool, bool]]:
    """Read standard or extended XYZ file; preserves exact atom order (1-based)."""
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 2:
        raise ValueError(tr("{0}: XYZ 文件行数不足", path.name))
    try:
        natom = int(lines[0].strip().split()[0])
    except Exception as exc:
        raise ValueError(tr("{0}: 首行不是原子数", path.name)) from exc
    comment = lines[1]
    cell = None
    periodic = (False, False, False)
    m_lat = re.search(r'Lattice\s*=\s*"([^"]+)"', comment, re.I)
    if m_lat:
        nums = [float(x) for x in m_lat.group(1).split()]
        if len(nums) == 9:
            cell = np.array(nums, dtype=float).reshape(3, 3)
            periodic = (True, True, True)
    m_pbc = re.search(r'pbc\s*=\s*"([^"]+)"', comment, re.I)
    if m_pbc and cell is not None:
        toks = [t.upper() in ("T", "TRUE", "1", "YES") for t in m_pbc.group(1).split()]
        if len(toks) == 3:
            periodic = tuple(toks)

    atoms: list[Atom] = []
    for line in lines[2:]:
        s = line.strip()
        if not s:
            continue
        p = s.split()
        if len(p) < 4:
            continue
        el = p[0]
        pos = np.array([float(p[1]), float(p[2]), float(p[3])], dtype=float)
        atoms.append(Atom(index=len(atoms) + 1, element=el, z_nuc=0, z_eff=0.0, pos=pos, first_ao=1, last_ao=1))
        if len(atoms) == natom:
            break
    if len(atoms) != natom:
        raise ValueError(tr("{0}: 期望 {1} 个原子，实际读取到 {2} 个", path.name, natom, len(atoms)))
    return cell, atoms, periodic


def read_cp2k_inp(path) -> tuple[np.ndarray | None, list[Atom], tuple[bool, bool, bool]]:
    """Read CP2K .inp or .restart (&SUBSYS / &CELL / &COORD / &TOPOLOGY) in exact atom order."""
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    stack: list[str] = []
    cell_vecs: dict[str, np.ndarray] = {}
    cell_abc: list[float] | None = None
    cell_angles: list[float] = [90.0, 90.0, 90.0]
    cell_unit = 1.0
    periodic = (True, True, True)
    coord_scaled = False
    coord_unit = 1.0
    raw_coords: list[tuple[str, np.ndarray]] = []
    topo_file: str | None = None

    for raw in lines:
        s = _strip_cp2k_comment(raw)
        if not s:
            continue
        su = s.upper()
        if su.startswith("&END"):
            if stack:
                stack.pop()
            continue
        if su.startswith("&"):
            sec = su[1:].split()[0]
            stack.append(sec)
            continue

        sec = stack[-1] if stack else ""
        if sec == "CELL":
            toks = s.split()
            kw = toks[0].upper()
            if kw in ("A", "B", "C"):
                vals = [t for t in toks[1:] if not t.startswith("[")]
                sc = next((_unit_scale(t, cell_unit) for t in toks[1:] if t.startswith("[")), cell_unit)
                cell_vecs[kw] = np.array([float(vals[0]), float(vals[1]), float(vals[2])], dtype=float) * sc
            elif kw == "ABC":
                vals = [t for t in toks[1:] if not t.startswith("[")]
                sc = next((_unit_scale(t, cell_unit) for t in toks[1:] if t.startswith("[")), cell_unit)
                cell_abc = [float(vals[0]) * sc, float(vals[1]) * sc, float(vals[2]) * sc]
            elif kw == "ALPHA_BETA_GAMMA":
                vals = [t for t in toks[1:] if not t.startswith("[")]
                cell_angles = [float(vals[0]), float(vals[1]), float(vals[2])]
            elif kw == "UNIT" and len(toks) >= 2:
                cell_unit = _unit_scale(toks[1], 1.0)
            elif kw == "PERIODIC" and len(toks) >= 2:
                pt = toks[1].upper()
                if pt in ("NONE", "0"):
                    periodic = (False, False, False)
                else:
                    periodic = tuple(ax in pt for ax in "XYZ")
        elif sec == "COORD":
            toks = s.split()
            kw = toks[0].upper()
            if kw == "SCALED":
                coord_scaled = True if len(toks) == 1 else toks[1].upper() in ("T", "TRUE", ".TRUE.", "YES", "1")
            elif kw == "UNIT" and len(toks) >= 2:
                coord_unit = _unit_scale(toks[1], 1.0)
            elif len(toks) >= 4:
                try:
                    pos = np.array([float(toks[1]), float(toks[2]), float(toks[3])], dtype=float)
                    raw_coords.append((toks[0], pos))
                except ValueError:
                    pass
        elif sec == "TOPOLOGY":
            toks = s.split(None, 1)
            kw = toks[0].upper()
            if kw == "COORD_FILE_NAME" and len(toks) >= 2:
                topo_file = toks[1].strip().strip("'\"")

    cell = None
    if all(k in cell_vecs for k in ("A", "B", "C")):
        cell = np.vstack([cell_vecs["A"], cell_vecs["B"], cell_vecs["C"]])
    elif cell_abc is not None:
        cell = _cell_from_abc(cell_abc, cell_angles)

    if raw_coords:
        atoms = []
        for idx, (el, vec) in enumerate(raw_coords, 1):
            if coord_scaled:
                if cell is None:
                    raise ValueError(tr("{0}: 使用了 SCALED 坐标但未定义 &CELL", path.name))
                pos = vec @ cell
            else:
                pos = vec * coord_unit
            atoms.append(Atom(index=idx, element=el, z_nuc=0, z_eff=0.0, pos=pos, first_ao=1, last_ao=1))
        return cell, atoms, periodic

    if topo_file:
        ext = Path(topo_file)
        if not ext.is_absolute():
            ext = path.parent / ext
        if not ext.is_file():
            raise ValueError(tr("{0}: &TOPOLOGY 指定的坐标文件不存在: {1}", path.name, ext))
        xyz_cell, xyz_atoms, xyz_per = read_xyz(ext)
        if cell is None:
            cell = xyz_cell
            periodic = xyz_per
        return cell, xyz_atoms, periodic

    raise ValueError(tr("{0}: 未找到 &COORD 或可用的 &TOPOLOGY COORD_FILE_NAME", path.name))


def read_structure_file(path) -> tuple[np.ndarray | None, list[Atom], tuple[bool, bool, bool]]:
    """Read .mokp / .xyz / .inp / .restart structure preserving exact 1-based atom order."""
    p = Path(path)
    suf = p.suffix.lower()
    if suf == ".mokp":
        cell, atoms = read_mokp_structure(p)
        return cell, atoms, (True, True, True)
    if suf == ".xyz":
        return read_xyz(p)
    if suf in (".inp", ".restart"):
        return read_cp2k_inp(p)
    raise ValueError(tr("不支持的结构文件格式: {0}（支持 .mokp / .xyz / .inp / .restart）", p.suffix))


# ------------------------------------------------------------------ camera

def _rot_axis_angle(axis: np.ndarray, angle: float) -> np.ndarray:
    n = float(np.linalg.norm(axis))
    if n < 1e-12 or abs(angle) < 1e-12:
        return np.eye(3, dtype=float)
    u = axis / n
    c = math.cos(angle)
    s = math.sin(angle)
    ux, uy, uz = u
    K = np.array([[0.0, -uz, uy], [uz, 0.0, -ux], [-uy, ux, 0.0]], dtype=float)
    return c * np.eye(3) + s * K + (1.0 - c) * np.outer(u, u)


def _basis_from_view(forward: np.ndarray, up_hint: np.ndarray) -> np.ndarray:
    """Build 3x3 rotation matrix whose rows are screen Right (+X), Up (+Y), Out-of-screen (+Z)."""
    f = np.asarray(forward, dtype=float)
    fn = float(np.linalg.norm(f))
    if fn < 1e-12:
        return np.eye(3, dtype=float)
    z_axis = -f / fn
    up = np.asarray(up_hint, dtype=float)
    if float(np.linalg.norm(np.cross(up, z_axis))) < 1e-6:
        up = np.array([0.0, 1.0, 0.0]) if abs(z_axis[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
    x_axis = np.cross(up, z_axis)
    x_axis /= float(np.linalg.norm(x_axis))
    y_axis = np.cross(z_axis, x_axis)
    return np.vstack([x_axis, y_axis, z_axis])


class Camera:
    """Orthographic 3D camera with trackball rotation, pan, zoom, and hit-testing."""

    def __init__(self):
        self.rot = np.eye(3, dtype=float)
        self.center = np.zeros(3, dtype=float)
        self.scale = 30.0
        self.pan = np.zeros(2, dtype=float)
        self.reset_view()

    def reset_view(self, cell: np.ndarray | None = None, preset: str = "default"):
        self.pan = np.zeros(2, dtype=float)
        preset = (preset or "default").lower()
        if preset in ("a", "b", "c") and cell is not None and np.asarray(cell).shape == (3, 3):
            c = np.asarray(cell, dtype=float)
            if abs(float(np.linalg.det(c))) > 1e-12:
                idx = {"a": 0, "b": 1, "c": 2}[preset]
                fwd = -c[idx]
                up_hint = c[1] if preset == "c" else c[2]
                if preset == "c":
                    z = -fwd / max(float(np.linalg.norm(fwd)), 1e-12)
                    x = c[0] - np.dot(c[0], z) * z
                    if float(np.linalg.norm(x)) < 1e-8:
                        self.rot = _basis_from_view(fwd, up_hint)
                    else:
                        x /= float(np.linalg.norm(x))
                        y = np.cross(z, x)
                        self.rot = np.vstack([x, y, z])
                else:
                    self.rot = _basis_from_view(fwd, up_hint)
                return

        rx = _rot_axis_angle(np.array([1.0, 0.0, 0.0]), math.radians(22.0))
        ry = _rot_axis_angle(np.array([0.0, 1.0, 0.0]), math.radians(-30.0))
        rz = _rot_axis_angle(np.array([0.0, 0.0, 1.0]), math.radians(8.0))
        self.rot = rx @ ry @ rz

    def fit(self, points: np.ndarray, width: float, height: float, padding: float = 0.78,
            cell: np.ndarray | None = None):
        pts = np.asarray(points, dtype=float)
        fit_pts = pts
        if cell is not None and np.asarray(cell).shape == (3, 3):
            c = np.asarray(cell, dtype=float)
            if abs(float(np.linalg.det(c))) > 1e-12:
                corners = np.array(list(itertools.product((0.0, 1.0), repeat=3)), dtype=float) @ c
                fit_pts = np.vstack([pts, corners]) if len(pts) else corners
        if len(fit_pts) == 0:
            self.center = np.zeros(3, dtype=float)
            self.scale = 30.0
            self.pan = np.zeros(2, dtype=float)
            return
        self.center = 0.5 * (fit_pts.min(axis=0) + fit_pts.max(axis=0))
        rel = (fit_pts - self.center) @ self.rot.T
        span_x = max(float(rel[:, 0].max() - rel[:, 0].min()), 1.0)
        span_y = max(float(rel[:, 1].max() - rel[:, 1].min()), 1.0)
        w = max(float(width), 80.0)
        h = max(float(height), 80.0)
        self.scale = max(4.0, min(w * padding / span_x, h * padding / span_y))
        self.pan = np.zeros(2, dtype=float)

    def rotate_trackball(self, dx: float, dy: float, width: float, height: float):
        if abs(dx) < 1e-6 and abs(dy) < 1e-6:
            return
        span = max(min(float(width), float(height)), 100.0)
        angle = math.hypot(dx, dy) * (math.pi * 1.4 / span)
        axis = np.array([dy, dx, 0.0], dtype=float)
        R = _rot_axis_angle(axis, angle) @ self.rot
        u, _, vt = np.linalg.svd(R)
        R = u @ vt
        if np.linalg.det(R) < 0:
            u[:, -1] *= -1
            R = u @ vt
        self.rot = R

    def pan_by(self, dx: float, dy: float):
        self.pan[0] += float(dx)
        self.pan[1] += float(dy)

    def zoom_by(self, factor: float):
        self.scale = float(np.clip(self.scale * float(factor), 2.0, 500.0))

    def project(self, points: np.ndarray, width: float, height: float) -> np.ndarray:
        """Project (N, 3) Å coords -> (N, 3) [screen_x, screen_y, depth_z] (larger depth_z = closer)."""
        pts = np.asarray(points, dtype=float)
        if len(pts) == 0:
            return np.zeros((0, 3), dtype=float)
        cam = (pts - self.center) @ self.rot.T
        sx = 0.5 * float(width) + self.pan[0] + cam[:, 0] * self.scale
        sy = 0.5 * float(height) + self.pan[1] - cam[:, 1] * self.scale
        return np.column_stack([sx, sy, cam[:, 2]])

    def visual_radii_px(self, radii_ang: np.ndarray, atom_scale: float = 1.0,
                         radius_factor: float = 0.34) -> np.ndarray:
        r = np.asarray(radii_ang, dtype=float) * float(radius_factor) * float(atom_scale) * self.scale
        return np.maximum(3.5, r)

    def pick(self, x: float, y: float, points: np.ndarray, radii_ang: np.ndarray,
             width: float, height: float, atom_scale: float = 1.0,
             radius_factor: float = 0.34, mask: np.ndarray | None = None) -> int | None:
        """Return index of front-most atom hit at (x, y), or None."""
        if len(points) == 0:
            return None
        proj = self.project(points, width, height)
        rpx = self.visual_radii_px(radii_ang, atom_scale=atom_scale, radius_factor=radius_factor) + 1.5
        dx = proj[:, 0] - float(x)
        dy = proj[:, 1] - float(y)
        hits = (dx * dx + dy * dy) <= (rpx * rpx)
        if mask is not None:
            hits &= np.asarray(mask, dtype=bool)
        idx = np.where(hits)[0]
        if idx.size == 0:
            return None
        best = idx[int(np.argmax(proj[idx, 2]))]
        return int(best)
