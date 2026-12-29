"""Page 4: Interactive 3D crystal structure viewer and atom picker."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QItemSelectionModel, QSize, Qt
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QButtonGroup, QCheckBox, QFileDialog, QFrame,
                               QHBoxLayout, QLabel, QLineEdit, QPushButton, QSlider, QSplitter, QVBoxLayout, QWidget)

from ..i18n import tr
from ..kspace import Structure
from ..structure import (StructureScene, atom_distance, bond_text, build_scene, compress_indices,
                         cp2k_list, norm_symbol, read_structure_file)
from .common import (card, combo, dspin, error_box, fit_table_columns, group, last_dir, make_flat,
                     make_table, remember_dir, set_role, set_row, side_panel)
from .icons import icon as ui_icon
from .loader import DataLoader, LoaderBar
from .structure_view import StructureView
from .theme import ACCENT, TEXT_2


def _fmt_frac(val: float) -> str:
    v = 0.0 if abs(float(val)) < 5e-5 else float(val)
    return f"{v:.4f}"


class StructurePage(QWidget):
    def __init__(self, loader: DataLoader, cohp_page, pop_page, log, status, parent=None):
        super().__init__(parent)
        self.loader = loader
        self.session = loader.session
        self.cohp_page = cohp_page
        self.pop_page = pop_page
        self.log = log
        self.status = status

        self._structure: Structure | None = None
        self._raw_cell: np.ndarray | None = None
        self._raw_atoms: list = []
        self._raw_periodic: tuple[bool, bool, bool] = (True, True, True)
        self._scene: StructureScene | None = None
        self._group_counter = 1
        self._syncing = False
        self._mismatch = False
        self._pending_bond = None
        self._highlight_dirty = False

        self.loader_bar = LoaderBar(loader, auto_detect_ks=False)

        # ---------------- left: view + toolbar
        self.view = StructureView()
        self.view.selection_changed.connect(self._on_view_selection_changed)
        self.measure_lbl = QLabel(tr("提示：左键拖动旋转 · 右/中键拖动平移 · 滚轮缩放 · 单击选原子 · 双击空白复位 · Esc 清空"))
        self.measure_lbl.setWordWrap(True)
        set_role(self.measure_lbl, "badge")
        self.view.status_message.connect(self.measure_lbl.setText)

        seg = QFrame()
        seg.setObjectName("segmented")
        seg.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        seg_lay = QHBoxLayout(seg)
        seg_lay.setContentsMargins(3, 3, 3, 3)
        seg_lay.setSpacing(2)
        self._preset_group = QButtonGroup(self)
        self._preset_group.setExclusive(True)
        self._preset_btns = {}
        for text, preset in ((tr("默认"), "default"), (tr("沿 a"), "a"), (tr("沿 b"), "b"), (tr("沿 c"), "c")):
            b = QPushButton(text)
            b.setCheckable(True)
            b.setChecked(preset == "default")
            b.clicked.connect(lambda _=False, pr=preset: self.view.set_view_preset(pr))
            self._preset_group.addButton(b)
            self._preset_btns[preset] = b
            seg_lay.addWidget(b)

        b_reset = make_flat(QPushButton(tr("复位")))
        b_reset.clicked.connect(lambda _=False: (self._preset_btns["default"].setChecked(True),
                                                 self.view.set_view_preset("default")))

        tb1 = QHBoxLayout()
        tb1.setSpacing(8)
        tb1.addWidget(seg)
        tb1.addWidget(b_reset)
        tb1.addSpacing(4)
        tb1.addWidget(QLabel(tr("标签")))
        self.lbl_mode = combo([(tr("元素+编号"), "elem_idx"), (tr("只编号"), "idx"), (tr("不显示"), "none")])
        self.lbl_mode.setMinimumWidth(118)
        self.lbl_mode.currentIndexChanged.connect(lambda: self.view.set_label_mode(self.lbl_mode.currentData()))
        tb1.addWidget(self.lbl_mode)
        b_png = QPushButton(tr("导出图片…"))
        b_png.setIcon(ui_icon("export", TEXT_2, 16))
        b_png.setIconSize(QSize(16, 16))
        b_png.clicked.connect(self.export_png)
        tb1.addStretch(1)
        tb1.addWidget(b_png)

        tb2 = QHBoxLayout()
        tb2.setSpacing(12)
        self.chk_cell = QCheckBox(tr("晶胞框"))
        self.chk_cell.setChecked(True)
        self.chk_cell.toggled.connect(self.view.set_show_cell)
        self.chk_bonds = QCheckBox(tr("键"))
        self.chk_bonds.setChecked(True)
        self.chk_bonds.toggled.connect(self.view.set_show_bonds)
        self.chk_images = QCheckBox(tr("镜像原子"))
        self.chk_images.setChecked(True)
        self.chk_images.toggled.connect(self.view.set_show_images)
        self.chk_axes = QCheckBox(tr("坐标轴"))
        self.chk_axes.setChecked(True)
        self.chk_axes.toggled.connect(self.view.set_show_axes)
        self.chk_metal = QCheckBox(tr("金属–金属键"))
        self.chk_metal.setChecked(False)
        self.chk_metal.toggled.connect(lambda _=False: self._rebuild_scene())
        for w in (self.chk_cell, self.chk_bonds, self.chk_images, self.chk_axes):
            tb2.addWidget(w)
        self.bond_scale = dspin(1.15, 0.90, 1.40, 0.05, 2)
        self.bond_scale.setMinimumWidth(78)
        self.bond_scale.setMaximumWidth(92)
        self.bond_scale.valueChanged.connect(lambda _=0.0: self._rebuild_scene())
        tb2.addWidget(QLabel(tr("原子大小")))
        self.size_slider = QSlider(Qt.Orientation.Horizontal)
        self.size_slider.setRange(40, 200)
        self.size_slider.setValue(100)
        self.size_slider.setMaximumWidth(110)
        self.size_slider.valueChanged.connect(lambda v: self.view.set_atom_scale(v / 100.0))
        tb2.addWidget(self.size_slider)
        tb2.addStretch(1)

        ll = QVBoxLayout()
        ll.setSpacing(8)
        ll.addLayout(tb1)
        ll.addLayout(tb2)
        ll.addWidget(self.view, 1)
        ll.addWidget(self.measure_lbl)
        left_pane = card(layout=ll, margins=(14, 12, 14, 12), spacing=8)

        # ---------------- right: data + actions + atom table
        self.info_lbl = QLabel(tr("可在顶部读取 .mokp，或打开 .mokp / .xyz / .inp 结构文件。"))
        self.info_lbl.setWordWrap(True)
        set_role(self.info_lbl, "hint")
        self.mismatch_lbl = QLabel("")
        self.mismatch_lbl.setWordWrap(True)
        set_role(self.mismatch_lbl, "error")
        self.mismatch_lbl.setVisible(False)
        b_open = QPushButton(tr("打开结构文件（.mokp / .xyz / .inp）…"))
        b_open.setIcon(ui_icon("folder", TEXT_2, 16))
        b_open.setIconSize(QSize(16, 16))
        b_open.clicked.connect(self.open_structure_file)
        dl = QVBoxLayout()
        dl.setSpacing(8)
        dl.addWidget(self.info_lbl)
        dl.addWidget(self.mismatch_lbl)
        dl.addWidget(b_open)
        crit = QHBoxLayout()
        crit.setSpacing(8)
        crit.addWidget(QLabel(tr("成键阈值")))
        crit.addWidget(self.bond_scale)
        crit.addSpacing(8)
        crit.addWidget(self.chk_metal)
        crit.addStretch(1)
        dl.addLayout(crit)

        self.sel_edit = QLineEdit()
        self.sel_edit.setReadOnly(True)
        self.sel_edit.setPlaceholderText(tr("点击左侧原子或下方列表"))
        self.b_copy = QPushButton(tr("复制"))
        self.b_copy.setEnabled(False)
        self.b_copy.clicked.connect(lambda: self._copy_text(self.sel_edit.text(), tr("原子编号")))

        self.cp2k_list_edit = QLineEdit()
        self.cp2k_list_edit.setReadOnly(True)
        self.cp2k_list_edit.setPlaceholderText(tr("LIST 1..4 9（用于 &LDOS / &KIND）"))
        self.b_copy_list = QPushButton(tr("复制"))
        self.b_copy_list.setEnabled(False)
        self.b_copy_list.clicked.connect(lambda: self._copy_text(self.cp2k_list_edit.text(), "CP2K LIST"))

        self.b_clear = make_flat(QPushButton(tr("清空")))
        self.b_clear.setEnabled(False)
        self.b_clear.clicked.connect(self.view.clear_selection)

        self.b_add_bond = QPushButton(tr("→ 加为 COHP 键"))
        self.b_add_bond.setObjectName("primary")
        self.b_add_bond.setEnabled(False)
        self.b_add_bond.clicked.connect(self.send_to_cohp)

        self.group_name = QLineEdit(tr("组1"))
        self.group_name.setMaximumWidth(95)
        self.b_add_group = QPushButton(tr("→ 加为 PDOS 原子组"))
        self.b_add_group.setEnabled(False)
        self.b_add_group.clicked.connect(self.send_to_pdos)

        al = QVBoxLayout()
        al.setSpacing(8)
        h1 = QHBoxLayout()
        h1.setSpacing(6)
        h1.addWidget(QLabel(tr("已选原子")))
        h1.addWidget(self.sel_edit, 1)
        h1.addWidget(self.b_copy)
        h1.addWidget(self.b_clear)
        al.addLayout(h1)
        h_list = QHBoxLayout()
        h_list.setSpacing(6)
        h_list.addWidget(QLabel("CP2K LIST"))
        h_list.addWidget(self.cp2k_list_edit, 1)
        h_list.addWidget(self.b_copy_list)
        al.addLayout(h_list)
        al.addWidget(self.b_add_bond)
        h2 = QHBoxLayout()
        h2.setSpacing(6)
        h2.addWidget(QLabel(tr("组名")))
        h2.addWidget(self.group_name)
        h2.addWidget(self.b_add_group, 1)
        al.addLayout(h2)

        self.elem_bar = QHBoxLayout()
        self.elem_bar.setContentsMargins(0, 0, 0, 0)
        self.elem_bar.setSpacing(6)
        self.elem_bar.addStretch(1)
        self.atom_table = make_table([tr("编号"), tr("元素"), "a", "b", "c"], stretch_last=False)
        self.atom_table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.atom_table.itemSelectionChanged.connect(self._on_table_selection_changed)

        tl = QVBoxLayout()
        tl.setSpacing(8)
        tl.addLayout(self.elem_bar)
        tl.addWidget(self.atom_table, 1)

        right_content = QWidget()
        rl = QVBoxLayout(right_content)
        rl.setContentsMargins(0, 0, 4, 0)
        rl.setSpacing(12)
        rl.addWidget(group(tr("结构数据"), dl))
        rl.addWidget(group(tr("选区与一键发送"), al))
        rl.addWidget(group(tr("原子列表（编号与文件顺序一致）"), tl), 1)
        right_pane = side_panel(right_content, min_width=360, max_width=400)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(left_pane)
        split.addWidget(right_pane)
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 0)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)
        lay.addWidget(self.loader_bar)
        lay.addWidget(split, 1)

    # ------------------------------------------------------------------ loading
    def on_loaded(self):
        if self.session.system is None:
            return
        st = self.session.system.structure
        raw_src = self.session.inputs.get("mokp") or self.session.inputs.get("gamma_dir") or ""
        name = Path(raw_src).name or tr("已加载体系")
        self._mismatch = False
        self.mismatch_lbl.setVisible(False)
        self._load_raw_structure(st.cell, st.atoms, st.periodic, name, structure_obj=st)

    def open_structure_file(self):
        p, _ = QFileDialog.getOpenFileName(
            self,
            tr("打开结构文件"),
            last_dir(),
            tr("结构文件 (*.mokp *.xyz *.inp *.restart);;MO_KP (*.mokp);;XYZ (*.xyz);;CP2K 输入 (*.inp *.restart);;所有文件 (*)"),
        )
        if not p:
            return
        remember_dir(p)
        try:
            cell, atoms, periodic = read_structure_file(p)
        except Exception as e:
            error_box(self, tr("读取结构失败"), str(e))
            return
        self.load_external_structure(cell, atoms, periodic, Path(p).name)

    def load_external_structure(self, cell, atoms, periodic, source_name: str):
        mismatch = False
        if self.session.system is not None:
            ref_atoms = self.session.system.d.atoms
            if len(atoms) != len(ref_atoms) or any(
                norm_symbol(a.element) != norm_symbol(b.element) for a, b in zip(atoms, ref_atoms)
            ):
                mismatch = True
        self._mismatch = mismatch
        if mismatch:
            msg = tr("该结构与已读入的 .mokp 原子顺序不一致，编号不能用于本次分析")
            self.mismatch_lbl.setText(f"⚠ {msg}")
            self.mismatch_lbl.setVisible(True)
            error_box(self, tr("原子顺序不一致"), msg)
        else:
            self.mismatch_lbl.setVisible(False)

        st_obj = None
        if cell is not None and np.asarray(cell).shape == (3, 3) and abs(float(np.linalg.det(cell))) > 1e-12:
            st_obj = Structure(cell, atoms, periodic)
        self._load_raw_structure(cell, atoms, periodic, source_name, structure_obj=st_obj)
        self.log(tr("[结构] 已打开 {0}（{1} 原子）", source_name, len(atoms)))
        self.status(tr("已加载结构：{0}（{1} 原子）", source_name, len(atoms)))

    def _load_raw_structure(self, cell, atoms, periodic, source_name: str, structure_obj: Structure | None = None):
        self._raw_cell = None if cell is None else np.asarray(cell, dtype=float)
        self._raw_atoms = list(atoms)
        self._raw_periodic = tuple(bool(x) for x in periodic)
        self._structure = structure_obj
        self._source_name = source_name
        self._pending_bond = None
        self._highlight_dirty = False

        # Default label density by atom count (B7)
        n_home = len(self._raw_atoms)
        if n_home > 300:
            target_mode = "none"
        elif n_home > 80:
            target_mode = "idx"
        else:
            target_mode = "elem_idx"
        idx_mode = self.lbl_mode.findData(target_mode)
        if idx_mode >= 0:
            self.lbl_mode.setCurrentIndex(idx_mode)

        self._rebuild_scene(reset_camera=True)

    def _rebuild_scene(self, reset_camera: bool = False):
        if not self._raw_atoms:
            return
        self._scene = build_scene(
            self._raw_cell,
            self._raw_atoms,
            self._raw_periodic,
            bond_scale=self.bond_scale.value(),
            metal_metal_bonds=self.chk_metal.isChecked(),
        )
        counts: dict[str, int] = {}
        for a in self._raw_atoms:
            counts[a.element] = counts.get(a.element, 0) + 1
        formula = " ".join(f"{el}{n}" for el, n in counts.items())
        n_img = len(self._scene.atoms) - self._scene.n_home
        extra = ""
        if self._scene.n_home > 300:
            extra = tr("<br><span style='color:{0}'>原子数超过 300，已默认隐藏标签（可在上方手动开启）</span>", TEXT_2)
        elif not self._scene.has_cell:
            extra = tr("<br><span style='color:{0}'>无晶胞信息：按孤立分子显示</span>", TEXT_2)
        gamma_tag = ""
        if self.session.system is not None and getattr(self.session.system, "is_gamma_only", False) and not self._mismatch:
            gamma_tag = tr(" · <span style='color:{0}'>Γ 点模式</span>", ACCENT)
        self.info_lbl.setText(
            tr("<b>{0}</b> · {1}{2}<br>"
            "原胞 {3} 原子，镜像 {4} 个，成键 {5} 根{6}", self._source_name, formula, gamma_tag, self._scene.n_home, n_img, len(self._scene.bonds), extra)
        )
        if reset_camera:
            self._fill_atom_table()
            self._rebuild_element_buttons(list(counts.keys()))
        self.view.set_scene(self._scene, reset_camera=reset_camera)
        self._update_action_buttons()

    def _fill_atom_table(self):
        self._syncing = True
        try:
            if self._scene is None:
                self.atom_table.setRowCount(0)
                return
            n = self._scene.n_home
            self.atom_table.setRowCount(n)
            has_cell = self._scene.has_cell
            for i in range(n):
                a = self._scene.atoms[i]
                coords = ([_fmt_frac(a.frac[0]), _fmt_frac(a.frac[1]), _fmt_frac(a.frac[2])]
                          if has_cell else ["—", "—", "—"])
                set_row(self.atom_table, i, [a.index, a.element, *coords], align_right_from=2)
            fit_table_columns(self.atom_table)
        finally:
            self._syncing = False

    def _rebuild_element_buttons(self, elements: list[str]):
        while self.elem_bar.count():
            it = self.elem_bar.takeAt(0)
            if it.widget() is not None:
                it.widget().deleteLater()
        if not elements:
            self.elem_bar.addStretch(1)
            return
        self.elem_bar.addWidget(QLabel(tr("全选:")))
        for el in elements[:8]:
            b = QPushButton(el)
            b.setProperty("chip", True)
            b.clicked.connect(lambda _=False, sym=el: self.select_element(sym))
            self.elem_bar.addWidget(b)
        self.elem_bar.addStretch(1)

    def select_element(self, element: str):
        if self._scene is None:
            return
        idx = [i for i in range(self._scene.n_home) if self._scene.atoms[i].element == element]
        self.view.set_selected_scene_indices(idx, emit=True)

    # ------------------------------------------------------------------ selection sync
    def _update_action_buttons(self):
        atoms = self.view.selected_atoms()
        home_indices = [a.index for a in atoms]
        self.sel_edit.setText(compress_indices(home_indices))
        self.cp2k_list_edit.setText(cp2k_list(home_indices))
        self.b_copy.setEnabled(bool(atoms))
        self.b_copy_list.setEnabled(bool(atoms))
        self.b_clear.setEnabled(bool(atoms))

        can_send = bool(atoms) and not self._mismatch and (self.session.system is not None)
        self.b_add_group.setEnabled(can_send)

        can_bond = False
        if can_send and len(atoms) == 2 and self._scene is not None and self._scene.has_cell:
            a0, a1 = atoms[0], atoms[1]
            same_zero = (a0.index == a1.index and a0.shift == a1.shift)
            can_bond = not same_zero
        elif len(atoms) == 2 and not self._mismatch and self.session.system is None:
            # Allow adding bond text even if user only opened a periodic .mokp via structure? No, COHP needs session
            can_bond = False
        self.b_add_bond.setEnabled(can_bond)

    def _on_view_selection_changed(self, scene_indices: list[int]):
        self._update_action_buttons()
        atoms = self.view.selected_atoms()
        if not self._syncing:
            self._syncing = True
            try:
                self.atom_table.clearSelection()
                sel_model = self.atom_table.selectionModel()
                model = self.atom_table.model()
                if sel_model is not None and model is not None and self._scene is not None:
                    rows = sorted({a.index - 1 for a in atoms if 1 <= a.index <= self._scene.n_home})
                    flags = QItemSelectionModel.SelectionFlag.Select | QItemSelectionModel.SelectionFlag.Rows
                    for r in rows:
                        sel_model.select(model.index(r, 0), flags)
            finally:
                self._syncing = False

    def _on_table_selection_changed(self):
        if self._syncing or self._scene is None:
            return
        rows = sorted({idx.row() for idx in self.atom_table.selectedIndexes()})
        self._syncing = True
        try:
            valid = [r for r in rows if 0 <= r < self._scene.n_home]
            self.view.set_selected_scene_indices(valid, emit=True)
        finally:
            self._syncing = False

    # ------------------------------------------------------------------ actions
    def _copy_text(self, txt: str, label: str):
        txt = txt.strip()
        if txt:
            QApplication.clipboard().setText(txt)
            self.status(tr("已复制{0}: {1}", label, txt))

    def copy_selection(self):
        self._copy_text(self.sel_edit.text(), tr("原子编号"))

    def send_to_cohp(self):
        if self._mismatch:
            return
        atoms = self.view.selected_atoms()
        if len(atoms) != 2:
            return
        a0, a1 = atoms[0], atoms[1]
        is_gamma = bool(self.session.system is not None and getattr(self.session.system, "is_gamma_only", False))
        if is_gamma:
            if a0.index == a1.index:
                error_box(self, tr("无法生成键定义"), tr("Γ 点模式使用 PAIR（同一原子编号不能和自身构成 PAIR 键）"))
                return
            txt = f"{a0.index} {a1.index} PAIR"
        else:
            try:
                txt = bond_text(a0.index, a0.shift, a1.index, a1.shift, structure=self._structure)
            except Exception as e:
                error_box(self, tr("无法生成键定义"), str(e))
                return
        dist = atom_distance(a0.pos, a1.pos)
        added = self.cohp_page.append_bond_text(txt)
        if added:
            self.log(tr("[结构→COHP] 添加键: {0} (d = {1:.4f} Å)", txt, dist))
            self.status(tr("已添加 COHP 键: {0}（键长 {1:.4f} Å）", txt, dist))
        else:
            self.status(tr("COHP 键已存在: {0}（键长 {1:.4f} Å）", txt, dist))

    def send_to_pdos(self):
        if self._mismatch:
            return
        atoms = self.view.selected_atoms()
        if not atoms:
            return
        sel_text = compress_indices([a.index for a in atoms])
        name = self.group_name.text().strip() or tr("组{0}", self._group_counter)
        line = f"{name}: {sel_text}"
        self.pop_page.append_group_line(line)
        self.log(tr("[结构→PDOS] 添加原子组: {0}", line))
        self.status(tr("已添加 PDOS 原子组: {0}", line))
        if name == tr("组{0}", self._group_counter):
            self._group_counter += 1
            self.group_name.setText(tr("组{0}", self._group_counter))

    def export_png(self):
        if self._scene is None:
            return
        p, _ = QFileDialog.getSaveFileName(self, tr("导出结构图片"), str(Path(last_dir()) / "structure.png"),
                                           "PNG (*.png)")
        if not p:
            return
        remember_dir(p)
        if self.view.save_png(p):
            self.status(tr("已导出结构图: {0}", p))
        else:
            error_box(self, tr("导出失败"), tr("无法写入文件: {0}", p))

    # ------------------------------------------------------------------ COHP result highlight
    def set_highlighted_bond(self, bond):
        self._pending_bond = bond
        self._highlight_dirty = True
        if not self.isVisible():
            return
        self._apply_highlight()

    def showEvent(self, event):
        super().showEvent(event)
        if self._highlight_dirty:
            self._apply_highlight()

    def _apply_highlight(self):
        self._highlight_dirty = False
        bond = self._pending_bond
        if bond is None or self._scene is None or self._structure is None:
            self.view.set_highlighted_bond_atoms(None)
            return
        if bond.mode == "PAIR":
            ia = bond.a - 1
            ib = bond.b - 1
            if 0 <= ia < self._scene.n_home and 0 <= ib < self._scene.n_home:
                self.view.set_highlighted_bond_atoms((ia, ib))
            else:
                self.view.set_highlighted_bond_atoms(None)
            return

        ia = bond.a - 1
        if not (0 <= ia < self._scene.n_home):
            self.view.set_highlighted_bond_atoms(None)
            return
        sa = self._scene.atoms[ia]
        target_shift = (
            sa.shift[0] + int(bond.r_raw[0]),
            sa.shift[1] + int(bond.r_raw[1]),
            sa.shift[2] + int(bond.r_raw[2]),
        )
        ib = self._scene.find_atom(bond.b, target_shift)
        if ib is not None:
            self.view.set_highlighted_bond_atoms((ia, ib))
            return

        ib_home = bond.b - 1
        if 0 <= ib_home < self._scene.n_home:
            sb = self._scene.atoms[ib_home]
            src_shift = (
                sb.shift[0] - int(bond.r_raw[0]),
                sb.shift[1] - int(bond.r_raw[1]),
                sb.shift[2] - int(bond.r_raw[2]),
            )
            ia_img = self._scene.find_atom(bond.a, src_shift)
            if ia_img is not None:
                self.view.set_highlighted_bond_atoms((ia_img, ib_home))
                return

        pb = sa.pos + self._structure.bond_vector(bond.a, bond.b, bond.r_raw)
        self.view.set_highlighted_bond_atoms((ia, ia), extra_pos=(sa.pos, pb))
