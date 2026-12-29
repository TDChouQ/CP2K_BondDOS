"""Software 3D crystal structure viewer widget using QPainter (no OpenGL)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, Signal, QLineF, QPointF, QRectF
from PySide6.QtGui import (QBrush, QColor, QFont, QFontDatabase, QFontMetricsF, QImage, QPainter,
                           QPainterPath, QPen, QRadialGradient)
from PySide6.QtWidgets import QSizePolicy, QToolTip, QWidget

from ..i18n import tr
from ..structure import (Camera, StructureScene, atom_distance, bond_angle, dihedral_angle)
from .theme import ACCENT, SIDEBAR, TEXT, TEXT_3

_CELL_EDGES = (
    (0, 1), (0, 2), (0, 4),
    (1, 3), (1, 5), (2, 3),
    (2, 6), (3, 7), (4, 5),
    (4, 6), (5, 7), (6, 7),
)


def _blend(c: tuple[int, int, int], target: tuple[int, int, int], t: float) -> QColor:
    r = int(round(c[0] * (1.0 - t) + target[0] * t))
    g = int(round(c[1] * (1.0 - t) + target[1] * t))
    b = int(round(c[2] * (1.0 - t) + target[2] * t))
    return QColor(max(0, min(255, r)), max(0, min(255, g)), max(0, min(255, b)))


def _luminance(c: tuple[int, int, int]) -> float:
    return (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) / 255.0


_FONTS_CHECKED = False


def ensure_ui_fonts():
    """Ensure fallback UI/CJK fonts are registered under headless/offscreen QPA."""
    global _FONTS_CHECKED
    if _FONTS_CHECKED:
        return
    _FONTS_CHECKED = True
    try:
        if QFontDatabase.families():
            return
        for cand in (
            r"C:\Windows\Fonts\msyh.ttc",
            r"C:\Windows\Fonts\simhei.ttf",
            r"C:\Windows\Fonts\segoeui.ttf",
            "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        ):
            if Path(cand).is_file():
                QFontDatabase.addApplicationFont(cand)
                if QFontDatabase.families():
                    break
    except Exception:
        pass


class StructureView(QWidget):
    """Interactive orthographic 3D crystal structure widget with trackball rotation and atom picking."""

    selection_changed = Signal(list)
    status_message = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        ensure_ui_fonts()
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setMinimumSize(320, 280)

        self.scene: StructureScene | None = None
        self.camera = Camera()

        self._label_mode = "elem_idx"  # elem_idx | idx | none
        self._show_cell = True
        self._show_bonds = True
        self._show_images = True
        self._show_axes = True
        self._atom_scale = 1.0
        self._radius_factor = 0.34

        self._selected: list[int] = []  # scene atom indices in click order
        self._hover_idx: int | None = None
        self._highlight_pair: tuple[int, int] | None = None
        self._highlight_extra: tuple[np.ndarray, np.ndarray] | None = None

        self._press_pos = QPointF()
        self._last_pos = QPointF()
        self._press_btn = Qt.MouseButton.NoButton
        self._dragging = False
        self._needs_fit = True
        self._user_zoomed = False      # keep the zoom/pan chosen by the user when the widget is resized
        self._ui_font = QFont("Microsoft YaHei UI", 9)

    # ------------------------------------------------------------------ configuration
    def set_label_mode(self, mode: str):
        self._label_mode = mode
        self.update()

    def set_show_cell(self, show: bool):
        self._show_cell = bool(show)
        self.update()

    def set_show_bonds(self, show: bool):
        self._show_bonds = bool(show)
        self.update()

    def set_show_images(self, show: bool):
        self._show_images = bool(show)
        if not self._show_images and self.scene is not None:
            filtered = [i for i in self._selected if not self.scene.atoms[i].is_image]
            if len(filtered) != len(self._selected):
                self._selected = filtered
                self.selection_changed.emit(list(self._selected))
                self._emit_measurement()
        self.update()

    def set_show_axes(self, show: bool):
        self._show_axes = bool(show)
        self.update()

    def set_atom_scale(self, scale: float):
        self._atom_scale = max(0.35, min(2.2, float(scale)))
        self.update()

    # ------------------------------------------------------------------ scene & selection
    def set_scene(self, scene: StructureScene | None, reset_camera: bool = True):
        self.scene = scene
        self._selected = []
        self._hover_idx = None
        self._highlight_pair = None
        self._highlight_extra = None
        if reset_camera:
            self.camera.reset_view(scene.cell if scene else None, "default")
            self._needs_fit = True
        self._fit_if_needed()
        self.selection_changed.emit([])
        self._emit_measurement()
        self.update()

    def set_view_preset(self, preset: str):
        cell = self.scene.cell if self.scene else None
        self.camera.reset_view(cell, preset)
        self._needs_fit = True
        self._fit_if_needed()
        self.update()

    def reset_view(self):
        self.set_view_preset("default")

    def _fit_if_needed(self):
        if not self._needs_fit or self.scene is None:
            return
        w, h = self.width(), self.height()
        if w < 20 or h < 20:
            return
        pts = self.scene.positions
        if not self._show_images and self.scene.n_home > 0:
            pts = pts[:self.scene.n_home]
        self.camera.fit(pts, w, h, padding=0.76, cell=self.scene.cell if self._show_cell else None)
        self._needs_fit = False
        self._user_zoomed = False

    def selected_scene_indices(self) -> list[int]:
        return list(self._selected)

    def selected_atoms(self):
        if self.scene is None:
            return []
        return [self.scene.atoms[i] for i in self._selected if 0 <= i < len(self.scene.atoms)]

    def set_selected_scene_indices(self, indices: list[int], emit: bool = True):
        if self.scene is None:
            self._selected = []
        else:
            seen = set()
            clean = []
            n = len(self.scene.atoms)
            for idx in indices:
                i = int(idx)
                if 0 <= i < n and i not in seen:
                    if not self._show_images and self.scene.atoms[i].is_image:
                        continue
                    seen.add(i)
                    clean.append(i)
            self._selected = clean
        if emit:
            self.selection_changed.emit(list(self._selected))
        self._emit_measurement()
        self.update()

    def clear_selection(self, emit: bool = True):
        if not self._selected:
            return
        self._selected = []
        if emit:
            self.selection_changed.emit([])
        self._emit_measurement()
        self.update()

    def set_highlighted_bond_atoms(self, pair: tuple[int, int] | None,
                                   extra_pos: tuple[np.ndarray, np.ndarray] | None = None):
        self._highlight_pair = pair
        self._highlight_extra = extra_pos
        self.update()

    def _visible_mask(self) -> np.ndarray:
        if self.scene is None or not self.scene.atoms:
            return np.zeros(0, dtype=bool)
        if self._show_images:
            return np.ones(len(self.scene.atoms), dtype=bool)
        mask = np.zeros(len(self.scene.atoms), dtype=bool)
        mask[:self.scene.n_home] = True
        return mask

    def atom_screen_pos(self, scene_idx: int) -> tuple[float, float, float]:
        assert self.scene is not None
        self._fit_if_needed()
        proj = self.camera.project(self.scene.positions[scene_idx:scene_idx + 1], self.width(), self.height())[0]
        return float(proj[0]), float(proj[1]), float(proj[2])

    def pick_at(self, x: float, y: float) -> int | None:
        if self.scene is None or not self.scene.atoms:
            return None
        self._fit_if_needed()
        return self.camera.pick(
            x, y,
            self.scene.positions,
            self.scene.radii,
            self.width(),
            self.height(),
            atom_scale=self._atom_scale,
            radius_factor=self._radius_factor,
            mask=self._visible_mask(),
        )

    def _emit_measurement(self):
        atoms = self.selected_atoms()
        n = len(atoms)
        if n == 0:
            self.status_message.emit(tr("提示：左键拖动旋转 · 右/中键拖动平移 · 滚轮缩放 · 单击选原子 · 双击空白复位 · Esc 清空"))
        elif n == 1:
            a = atoms[0]
            img = tr(" · 晶格平移 ({0} {1} {2})", a.shift[0], a.shift[1], a.shift[2]) if a.is_image else ""
            self.status_message.emit(
                tr("已选 1 个原子：{0} (编号 {1}) · ({2:.3f}, {3:.3f}, {4:.3f}) Å{5}", a.label, a.index, a.pos[0], a.pos[1], a.pos[2], img)
            )
        elif n == 2:
            d = atom_distance(atoms[0].pos, atoms[1].pos)
            self.status_message.emit(tr("已选 2 个原子：{0} – {1} · 距离 = {2:.4f} Å", atoms[0].label, atoms[1].label, d))
        elif n == 3:
            ang = bond_angle(atoms[0].pos, atoms[1].pos, atoms[2].pos)
            self.status_message.emit(
                tr("已选 3 个原子：{0}–{1}–{2} · 键角 = {3:.2f}°", atoms[0].label, atoms[1].label, atoms[2].label, ang)
            )
        elif n == 4:
            dih = dihedral_angle(atoms[0].pos, atoms[1].pos, atoms[2].pos, atoms[3].pos)
            self.status_message.emit(
                tr("已选 4 个原子：{0}–{1}–{2}–{3} · 二面角 = {4:.2f}°", atoms[0].label, atoms[1].label, atoms[2].label, atoms[3].label, dih)
            )
        else:
            self.status_message.emit(tr("已选 {0} 个原子（镜像原子送入 PDOS 时按原胞编号计）", n))

    # ------------------------------------------------------------------ rendering
    def save_png(self, path: str, width: int | None = None, height: int | None = None) -> bool:
        w = int(width or max(self.width(), 640))
        h = int(height or max(self.height(), 480))
        img = QImage(w, h, QImage.Format.Format_ARGB32_Premultiplied)
        img.fill(QColor(SIDEBAR))
        p = QPainter(img)
        try:
            self._paint(p, w, h, fit_override=(width is not None or height is not None))
        finally:
            p.end()
        return img.save(str(path), "PNG")

    def paintEvent(self, event):
        p = QPainter(self)
        try:
            self._paint(p, self.width(), self.height())
        finally:
            p.end()

    def _paint(self, p: QPainter, w: int, h: int, fit_override: bool = False):
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        p.fillRect(0, 0, w, h, QColor(SIDEBAR))
        p.setFont(self._ui_font)

        if self.scene is None or not self.scene.atoms:
            p.setPen(QColor(TEXT_3))
            f = QFont(self._ui_font)
            f.setPointSize(10)
            p.setFont(f)
            p.drawText(QRectF(0, 0, w, h), Qt.AlignmentFlag.AlignCenter,
                       tr("尚未加载结构\n可在顶部读取 .mokp，或点击右侧「打开结构文件」"))
            return

        if fit_override:
            pts = self.scene.positions if self._show_images else self.scene.positions[:self.scene.n_home]
            self.camera.fit(pts, w, h, padding=0.76, cell=self.scene.cell if self._show_cell else None)
        else:
            self._fit_if_needed()

        scene = self.scene
        mask = self._visible_mask()
        vis_indices = np.where(mask)[0]
        n_visible = int(vis_indices.size)
        fast_drag = self._dragging and n_visible > 300

        proj = self.camera.project(scene.positions, w, h)
        r_px = self.camera.visual_radii_px(scene.radii, atom_scale=self._atom_scale,
                                           radius_factor=self._radius_factor)
        sel_order = {idx: pos + 1 for pos, idx in enumerate(self._selected)}
        hi_atoms = set(self._highlight_pair) if self._highlight_pair is not None else set()

        cell_pen = QPen(QColor("#475569"), 1.2)
        cell_pen.setCapStyle(Qt.PenCapStyle.RoundCap)

        # Depth cueing (up to 25% darker for atoms farther from viewer)
        depth_t = np.zeros(len(scene.atoms), dtype=float)
        if n_visible > 1:
            zv = proj[vis_indices, 2]
            z_min, z_max = float(zv.min()), float(zv.max())
            if z_max - z_min > 1e-6:
                depth_t = np.clip((z_max - proj[:, 2]) / (z_max - z_min), 0.0, 1.0)
        shaded_colors = []
        for idx_a, atom_a in enumerate(scene.atoms):
            dt = 0.25 * float(depth_t[idx_a])
            if dt > 0.0:
                c0 = atom_a.color
                shaded_colors.append((
                    int(round(c0[0] * (1.0 - dt) + 20 * dt)),
                    int(round(c0[1] * (1.0 - dt) + 26 * dt)),
                    int(round(c0[2] * (1.0 - dt) + 36 * dt)),
                ))
            else:
                shaded_colors.append(atom_a.color)

        if fast_drag:
            # Fast drag path for large systems (300..3000+ atoms): vectorized lines + sorted spheres
            if self._show_cell and scene.has_cell:
                corners_frac = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=float)
                c_proj = self.camera.project(corners_frac @ scene.cell, w, h)
                p.setOpacity(1.0)
                p.setPen(cell_pen)
                p.drawLines([
                    QLineF(float(c_proj[u, 0]), float(c_proj[u, 1]), float(c_proj[v, 0]), float(c_proj[v, 1]))
                    for u, v in _CELL_EDGES
                ])
            if self._show_bonds and scene.bonds:
                sw = max(1.5, min(6.0, 0.12 * self.camera.scale))
                b_pen = QPen(QColor("#8892a0"), sw)
                b_pen.setCapStyle(Qt.PenCapStyle.FlatCap)
                p.setOpacity(0.55)
                p.setPen(b_pen)
                lines = [
                    QLineF(float(proj[b.a, 0]), float(proj[b.a, 1]), float(proj[b.b, 0]), float(proj[b.b, 1]))
                    for b in scene.bonds if mask[b.a] and mask[b.b]
                ]
                if lines:
                    p.drawLines(lines)
            order = vis_indices[np.argsort(proj[vis_indices, 2], kind="mergesort")]
            brush_cache: dict[tuple[int, int, int], QBrush] = {}
            pen_cache: dict[tuple[int, int, int], QPen] = {}
            for idx_np in order:
                idx = int(idx_np)
                atom = scene.atoms[idx]
                col = atom.color
                br = brush_cache.get(col)
                if br is None:
                    br = QBrush(QColor(*col))
                    brush_cache[col] = br
                    pen_cache[col] = QPen(_blend(col, (15, 20, 28), 0.45), 0.8)
                p.setOpacity(0.42 if atom.is_image else 1.0)
                p.setBrush(br)
                p.setPen(pen_cache[col])
                r = float(r_px[idx])
                p.drawEllipse(QPointF(float(proj[idx, 0]), float(proj[idx, 1])), r, r)
            if self._show_axes and scene.has_cell:
                self._draw_axes_triad(p, w, h, scene.cell)
            p.setOpacity(1.0)
            return

        # Build unified depth-sorted draw queue: (z_key, kind, payload)
        draw_items = []

        # 1. Unit cell wireframe
        if self._show_cell and scene.has_cell:
            corners_frac = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=float)
            corners_pos = corners_frac @ scene.cell
            c_proj = self.camera.project(corners_pos, w, h)
            for u, v in _CELL_EDGES:
                zm = 0.5 * (float(c_proj[u, 2]) + float(c_proj[v, 2]))
                draw_items.append((zm, 0, ("cell", c_proj[u], c_proj[v])))

        # 2. Bonds (split at midpoint into two half-cylinders so depth sorting & dual colors stay clean)
        if self._show_bonds and scene.bonds:
            stick_w = max(2.0, min(14.0, 0.12 * self.camera.scale))
            for b in scene.bonds:
                ia, ib = b.a, b.b
                if not (mask[ia] and mask[ib]):
                    continue
                pa = scene.positions[ia]
                pb = scene.positions[ib]
                vec = pb - pa
                dist = float(np.linalg.norm(vec))
                if dist < 1e-6:
                    continue
                uvec = vec / dist
                trim_a = min(0.45 * dist, 0.76 * scene.radii[ia] * self._radius_factor * self._atom_scale)
                trim_b = min(0.45 * dist, 0.76 * scene.radii[ib] * self._radius_factor * self._atom_scale)
                qa = pa + uvec * trim_a
                qb = pb - uvec * trim_b
                pm = 0.5 * (qa + qb)
                seg_proj = self.camera.project(np.vstack([qa, pm, qb]), w, h)
                is_hi = (self._highlight_pair == (ia, ib) or self._highlight_pair == (ib, ia))
                any_img = scene.atoms[ia].is_image or scene.atoms[ib].is_image
                both_sel = (ia in sel_order and ib in sel_order)
                alpha = 0.95 if (is_hi or both_sel) else (0.45 if any_img else 1.0)
                z1 = 0.5 * (float(seg_proj[0, 2]) + float(seg_proj[1, 2])) - 0.02
                z2 = 0.5 * (float(seg_proj[1, 2]) + float(seg_proj[2, 2])) - 0.02
                draw_items.append((z1, 1, ("bond", seg_proj[0], seg_proj[1], shaded_colors[ia], stick_w, alpha, is_hi)))
                draw_items.append((z2, 1, ("bond", seg_proj[1], seg_proj[2], shaded_colors[ib], stick_w, alpha, is_hi)))

        # Optional COHP highlight bond if outside scene bond list
        if self._highlight_extra is not None:
            pa, pb = self._highlight_extra
            e_proj = self.camera.project(np.vstack([pa, pb]), w, h)
            zm = 0.5 * (float(e_proj[0, 2]) + float(e_proj[1, 2])) + 0.05
            draw_items.append((zm, 1, ("extra_hi", e_proj[0], e_proj[1])))

        # 3. Atoms
        for i in vis_indices:
            draw_items.append((float(proj[i, 2]), 2, ("atom", int(i))))

        draw_items.sort(key=lambda it: (it[0], it[1]))

        # Screen-space occupied rects for label collision avoidance on dense supercells
        label_boxes: list[QRectF] = []
        use_collision_filter = (n_visible > 20)
        base_pt = max(9.0, min(13.0, 0.45 * float(np.median(r_px[vis_indices])) if n_visible else 10.0))
        img_pt = max(8.0, base_pt - 1.5)
        lbl_font = QFont(self._ui_font)
        lbl_font.setPointSizeF(base_pt)
        lbl_font.setBold(True)
        img_font = QFont(self._ui_font)
        img_font.setPointSizeF(img_pt)
        img_font.setBold(True)
        fm_home = QFontMetricsF(lbl_font)
        fm_img = QFontMetricsF(img_font)

        for _, _, payload in draw_items:
            kind = payload[0]
            if kind == "cell":
                _, p1, p2 = payload
                p.setOpacity(1.0)
                p.setPen(cell_pen)
                p.drawLine(QPointF(float(p1[0]), float(p1[1])), QPointF(float(p2[0]), float(p2[1])))
            elif kind == "bond":
                _, p1, p2, col, sw, alpha, is_hi = payload
                x1, y1 = float(p1[0]), float(p1[1])
                x2, y2 = float(p2[0]), float(p2[1])
                p.setOpacity(alpha)
                if is_hi:
                    hi_pen = QPen(QColor(ACCENT), sw + 5.0)
                    hi_pen.setCapStyle(Qt.PenCapStyle.FlatCap)
                    p.setPen(hi_pen)
                    p.drawLine(QPointF(x1, y1), QPointF(x2, y2))
                edge_pen = QPen(_blend(col, (20, 25, 32), 0.45), sw + 1.4)
                edge_pen.setCapStyle(Qt.PenCapStyle.FlatCap)
                p.setPen(edge_pen)
                p.drawLine(QPointF(x1, y1), QPointF(x2, y2))
                body_pen = QPen(_blend(col, (240, 244, 248), 0.12), sw)
                body_pen.setCapStyle(Qt.PenCapStyle.FlatCap)
                p.setPen(body_pen)
                p.drawLine(QPointF(x1, y1), QPointF(x2, y2))
                if sw >= 3.2:
                    dx, dy = x2 - x1, y2 - y1
                    ln = math.hypot(dx, dy)
                    if ln > 1.0:
                        nx, ny = -dy / ln, dx / ln
                        if nx * (-0.5) + ny * (-0.7) < 0:
                            nx, ny = -nx, -ny
                        off = 0.20 * sw
                        hi_ridge = QPen(_blend(col, (255, 255, 255), 0.55), max(1.0, 0.26 * sw))
                        hi_ridge.setCapStyle(Qt.PenCapStyle.FlatCap)
                        p.setPen(hi_ridge)
                        p.drawLine(QPointF(x1 + nx * off, y1 + ny * off), QPointF(x2 + nx * off, y2 + ny * off))
            elif kind == "extra_hi":
                _, p1, p2 = payload
                p.setOpacity(0.95)
                pen = QPen(QColor(ACCENT), 4.2, Qt.PenStyle.DashLine)
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                p.setPen(pen)
                p.drawLine(QPointF(float(p1[0]), float(p1[1])), QPointF(float(p2[0]), float(p2[1])))
            elif kind == "atom":
                idx = payload[1]
                atom = scene.atoms[idx]
                sx, sy = float(proj[idx, 0]), float(proj[idx, 1])
                r = float(r_px[idx])
                is_sel = idx in sel_order
                is_hi = idx in hi_atoms
                is_hov = (idx == self._hover_idx)

                opacity = 1.0
                if atom.is_image:
                    opacity = 0.88 if (is_sel or is_hi or is_hov) else 0.42
                p.setOpacity(opacity)

                # Sphere (with depth-cued shading)
                acol = shaded_colors[idx]
                grad = QRadialGradient(sx - 0.32 * r, sy - 0.32 * r, 1.32 * r)
                grad.setColorAt(0.0, _blend(acol, (255, 255, 255), 0.78))
                grad.setColorAt(0.32, _blend(acol, (255, 255, 255), 0.20))
                grad.setColorAt(0.75, QColor(*acol))
                grad.setColorAt(1.0, _blend(acol, (15, 18, 25), 0.45))
                p.setBrush(QBrush(grad))
                p.setPen(QPen(_blend(acol, (15, 18, 25), 0.52), max(0.8, 0.055 * r)))
                p.drawEllipse(QPointF(sx, sy), r, r)

                # Selection / COHP highlight / Hover rings
                if is_hi:
                    p.setOpacity(1.0)
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.setPen(QPen(QColor(ACCENT), 2.8))
                    p.drawEllipse(QPointF(sx, sy), r + 4.2, r + 4.2)
                if is_sel:
                    p.setOpacity(1.0)
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.setPen(QPen(QColor(255, 255, 255, 225), 4.4))
                    p.drawEllipse(QPointF(sx, sy), r + 3.2, r + 3.2)
                    p.setPen(QPen(QColor("#f97316"), 2.6))
                    p.drawEllipse(QPointF(sx, sy), r + 3.2, r + 3.2)
                elif is_hov:
                    p.setOpacity(0.95)
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.setPen(QPen(QColor(ACCENT), 2.0, Qt.PenStyle.DashLine))
                    p.drawEllipse(QPointF(sx, sy), r + 2.5, r + 2.5)

                # Label attached to this atom (dark text + white translucent halo; prime for image atoms)
                if self._label_mode != "none":
                    show_lbl = (not atom.is_image) or is_sel or is_hi or is_hov or (scene.n_home <= 12)
                    if show_lbl and (r >= 6.0 or is_sel or is_hi):
                        base_txt = atom.label if self._label_mode == "elem_idx" else str(atom.index)
                        txt = f"{base_txt}'" if atom.is_image else base_txt
                        fnt = img_font if atom.is_image else lbl_font
                        fm_cur = fm_img if atom.is_image else fm_home
                        p.setFont(fnt)
                        tw = fm_cur.horizontalAdvance(txt)
                        th = fm_cur.height()
                        rect = QRectF(sx - tw * 0.5 - 3, sy - th * 0.5, tw + 6, th)
                        allow = True
                        if use_collision_filter and not (is_sel or is_hi or is_hov):
                            padded = rect.adjusted(-2.0, -2.0, 2.0, 2.0)
                            for prev in label_boxes:
                                if padded.intersects(prev):
                                    allow = False
                                    break
                        if allow:
                            label_boxes.append(rect)
                            p.setOpacity(0.98 if not atom.is_image or is_sel or is_hi else 0.78)
                            # 8-way white translucent halo for crisp legibility over any sphere color
                            p.setPen(QColor(255, 255, 255, 225))
                            for dx_o, dy_o in ((-1.1, 0), (1.1, 0), (0, -1.1), (0, 1.1),
                                                (-0.9, -0.9), (0.9, -0.9), (-0.9, 0.9), (0.9, 0.9)):
                                p.drawText(rect.translated(dx_o, dy_o), Qt.AlignmentFlag.AlignCenter, txt)
                            p.setPen(QColor("#64748b") if atom.is_image else QColor(TEXT))
                            p.drawText(rect, Qt.AlignmentFlag.AlignCenter, txt)

                # Selection click-order badge (always visible on top of sphere corner)
                if is_sel:
                    p.setOpacity(1.0)
                    badge_r = max(7.5, min(10.0, 0.38 * r))
                    bx = sx + 0.72 * r
                    by = sy - 0.72 * r
                    p.setBrush(QColor("#f97316"))
                    p.setPen(QPen(QColor("#ffffff"), 1.4))
                    p.drawEllipse(QPointF(bx, by), badge_r, badge_r)
                    bf = QFont(self._ui_font)
                    bf.setPointSizeF(7.8)
                    bf.setBold(True)
                    p.setFont(bf)
                    p.setPen(QColor("#ffffff"))
                    p.drawText(QRectF(bx - badge_r, by - badge_r, 2 * badge_r, 2 * badge_r),
                               Qt.AlignmentFlag.AlignCenter, str(sel_order[idx]))

        # Distance measurement line when 2 atoms are selected (offset label perpendicular to bond so atom labels stay clear)
        if len(self._selected) == 2:
            i0, i1 = self._selected
            p0, p1 = proj[i0], proj[i1]
            x0, y0 = float(p0[0]), float(p0[1])
            x1, y1 = float(p1[0]), float(p1[1])
            p.setOpacity(0.95)
            pen = QPen(QColor("#ea580c"), 2.0, Qt.PenStyle.DashLine)
            p.setPen(pen)
            p.drawLine(QPointF(x0, y0), QPointF(x1, y1))
            d = atom_distance(scene.atoms[i0].pos, scene.atoms[i1].pos)
            d_txt = f"{d:.4f} Å"
            mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
            dx, dy = x1 - x0, y1 - y0
            seg_len = math.hypot(dx, dy)
            if seg_len > 1.0:
                nx, ny = -dy / seg_len, dx / seg_len
                if ny > 0:
                    nx, ny = -nx, -ny
            else:
                nx, ny = 0.0, -1.0
            off_d = 22.0
            lx, ly = mx + nx * off_d, my + ny * off_d
            df = QFont(self._ui_font)
            df.setPointSizeF(9.0)
            df.setBold(True)
            p.setFont(df)
            dfm = QFontMetricsF(df)
            pill = QRectF(lx - 0.5 * dfm.horizontalAdvance(d_txt) - 6, ly - 0.5 * dfm.height() - 2,
                          dfm.horizontalAdvance(d_txt) + 12, dfm.height() + 4)
            p.setPen(QPen(QColor("#f97316"), 1.0, Qt.PenStyle.DotLine))
            p.drawLine(QPointF(mx, my), QPointF(lx, ly))
            p.setBrush(QColor(255, 255, 255, 240))
            p.setPen(QPen(QColor("#f97316"), 1.2))
            p.drawRoundedRect(pill, 4.0, 4.0)
            p.setPen(QColor("#c2410c"))
            p.drawText(pill, Qt.AlignmentFlag.AlignCenter, d_txt)

        # Bottom-left a/b/c coordinate triad
        if self._show_axes and scene.has_cell:
            self._draw_axes_triad(p, w, h, scene.cell)

        p.setOpacity(1.0)

    def _draw_axes_triad(self, p: QPainter, w: int, h: int, cell: np.ndarray):
        ox, oy = 52.0, float(h) - 50.0
        axis_len = 34.0
        axes = []
        colors = ("#dc2626", "#16a34a", "#2563eb")
        names = ("a", "b", "c")
        for k in range(3):
            v = cell[k]
            n = float(np.linalg.norm(v))
            if n < 1e-12:
                continue
            vc = self.camera.rot @ (v / n)
            axes.append((float(vc[2]), float(vc[0]), float(vc[1]), colors[k], names[k]))
        axes.sort(key=lambda t: t[0])

        p.setOpacity(0.92)
        p.setBrush(QColor(255, 255, 255, 190))
        p.setPen(QPen(QColor("#e2e8f0"), 1.0))
        p.drawEllipse(QPointF(ox, oy), axis_len + 10.0, axis_len + 10.0)

        af = QFont(self._ui_font)
        af.setPointSizeF(9.0)
        af.setBold(True)
        p.setFont(af)
        for _, vx, vy, col, name in axes:
            ex = ox + vx * axis_len
            ey = oy - vy * axis_len
            pen = QPen(QColor(col), 2.2)
            pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            p.setPen(pen)
            p.drawLine(QPointF(ox, oy), QPointF(ex, ey))
            # Arrowhead
            ang = math.atan2(ey - oy, ex - ox)
            ah = 6.5
            p.setBrush(QColor(col))
            path = QPainterPath()
            path.moveTo(ex, ey)
            path.lineTo(ex - ah * math.cos(ang - 0.45), ey - ah * math.sin(ang - 0.45))
            path.lineTo(ex - ah * math.cos(ang + 0.45), ey - ah * math.sin(ang + 0.45))
            path.closeSubpath()
            p.drawPath(path)
            lx = ox + vx * (axis_len + 11.0)
            ly = oy - vy * (axis_len + 11.0)
            p.setPen(QColor(col))
            p.drawText(QRectF(lx - 8, ly - 8, 16, 16), Qt.AlignmentFlag.AlignCenter, name)

    # ------------------------------------------------------------------ input events
    def resizeEvent(self, event):
        super().resizeEvent(event)
        # data can arrive before this page has its final size, so refit until the user zooms or pans
        if not self._user_zoomed:
            self._needs_fit = True
        self._fit_if_needed()

    def mousePressEvent(self, event):
        self.setFocus()
        self._press_pos = event.position()
        self._last_pos = event.position()
        self._press_btn = event.button()
        self._dragging = False
        event.accept()

    def mouseMoveEvent(self, event):
        pos = event.position()
        buttons = event.buttons()
        if buttons & (Qt.MouseButton.LeftButton | Qt.MouseButton.RightButton | Qt.MouseButton.MiddleButton):
            if not self._dragging and (pos - self._press_pos).manhattanLength() > 4.0:
                self._dragging = True
            if self._dragging and self.scene is not None:
                dx = pos.x() - self._last_pos.x()
                dy = pos.y() - self._last_pos.y()
                if buttons & Qt.MouseButton.LeftButton:
                    self.camera.rotate_trackball(dx, dy, self.width(), self.height())
                elif buttons & (Qt.MouseButton.RightButton | Qt.MouseButton.MiddleButton):
                    self.camera.pan_by(dx, dy)
                    self._user_zoomed = True
                self._last_pos = pos
                self.update()
            event.accept()
            return

        # Hover pick
        hit = self.pick_at(pos.x(), pos.y())
        if hit != self._hover_idx:
            self._hover_idx = hit
            if hit is not None and self.scene is not None:
                a = self.scene.atoms[hit]
                tip = tr("{0} · 编号 {1} · ({2:.3f}, {3:.3f}, {4:.3f}) Å", a.label, a.index, a.pos[0], a.pos[1], a.pos[2])
                if a.is_image:
                    tip += tr(" · 晶格平移 ({0} {1} {2})", a.shift[0], a.shift[1], a.shift[2])
                QToolTip.showText(event.globalPosition().toPoint(), tip, self)
            else:
                QToolTip.hideText()
            self.update()
        event.accept()

    def mouseReleaseEvent(self, event):
        pos = event.position()
        was_dragging = self._dragging
        self._dragging = False
        if event.button() == Qt.MouseButton.LeftButton and not was_dragging and self.scene is not None:
            hit = self.pick_at(pos.x(), pos.y())
            if hit is not None:
                if hit in self._selected:
                    self._selected.remove(hit)
                else:
                    self._selected.append(hit)
                self.selection_changed.emit(list(self._selected))
                self._emit_measurement()
        self._press_btn = Qt.MouseButton.NoButton
        self.update()
        event.accept()

    def mouseDoubleClickEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            if self.pick_at(pos.x(), pos.y()) is None:
                self.reset_view()
        event.accept()

    def wheelEvent(self, event):
        delta = event.angleDelta().y()
        if delta != 0:
            self.camera.zoom_by(1.12 ** (delta / 120.0))
            self._user_zoomed = True
            self.update()
        event.accept()

    def keyPressEvent(self, event):
        if event.key() == Qt.Key.Key_Escape:
            self.clear_selection()
            event.accept()
            return
        super().keyPressEvent(event)
