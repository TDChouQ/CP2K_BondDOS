"""Page 3: charges, gross populations and atom/orbital-resolved PDOS from MO_KP."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QSplitter, QLabel,
                               QPlainTextEdit, QCheckBox, QFileDialog, QTabWidget)

from ..dosanalysis import Series, DosProject, write_series_csv, write_stats_csv
from ..i18n import N_, tr
from ..kspace import parse_atom_selection
from ..plotting import draw_lines
from ..population import PDOSGroup, gross_populations
from .common import (PlotPanel, Worker, combo, make_table, set_row, fit_table_columns, fmt, group, form, card,
                     plot_table_splitter, side_panel, set_role, last_dir, remember_dir, error_box, dspin)
from .loader import DataLoader, LoaderBar

RES = [(N_("总和"), "total"), ("s/p/d/f", "l"), (N_("磁量子数 (px, dxy…)"), "lm"), (N_("基组壳层"), "shell")]
METHODS = [("Mulliken", "mulliken"), ("Löwdin", "lowdin")]


class PopPage(QWidget):
    pick_in_structure = Signal()

    def __init__(self, loader: DataLoader, log, status, parent=None):
        super().__init__(parent)
        self.loader = loader
        self.session = loader.session
        self.log = log
        self.status = status
        self.worker = None
        self.series = []
        self.loader_bar = LoaderBar(loader, auto_detect_ks=False)

        self.groups = QPlainTextEdit()
        self.groups.setPlaceholderText(tr("每行一组：名称: 原子选择\n例如\nW: W\nO_桥: 3,5,7-9\nFe1: 1"))
        self.groups.setMaximumHeight(130)
        b_each = QPushButton(tr("每种元素一组"))
        b_each.clicked.connect(self.fill_elements)
        b_pick = QPushButton(tr("在结构图中点选…"))
        b_pick.clicked.connect(self.pick_in_structure.emit)
        self.res = combo(RES, 1)
        self.method = combo(METHODS)
        self.tdos = QCheckBox(tr("同时绘制总 DOS"))
        self.tdos.setChecked(True)
        self.occ = QCheckBox(tr("按占据数加权（电子/eV）"))
        self.mirror = QCheckBox(tr("β 自旋向下镜像"))
        self.mirror.setChecked(True)
        self.smin = dspin(-10, -500, 500, 1, 2, " eV")
        self.smax = dspin(0, -500, 500, 1, 2, " eV")
        self.b_pdos = QPushButton(tr("计算原子 PDOS"))
        self.b_pdos.setObjectName("primary")
        self.b_pdos.clicked.connect(self.run_pdos)
        self.b_charge = QPushButton(tr("计算电荷与布居"))
        self.b_charge.clicked.connect(self.run_charges)
        b_csv = QPushButton(tr("导出 PDOS CSV…"))
        b_csv.clicked.connect(self.export_pdos)
        b_stat = QPushButton(tr("导出统计 CSV…"))
        b_stat.clicked.connect(self.export_stats)
        b_chg = QPushButton(tr("导出电荷 CSV…"))
        b_chg.clicked.connect(self.export_charges)

        gl = QVBoxLayout()
        gl.addWidget(self.groups)
        gh = QHBoxLayout()
        gh.addWidget(b_each)
        gh.addWidget(b_pick)
        gl.addLayout(gh)
        gl.addLayout(form((tr("轨道分解"), self.res), (tr("投影方法"), self.method), (tr("统计能区"), [self.smin, "~", self.smax])))
        for w in (self.tdos, self.occ, self.mirror):
            gl.addWidget(w)
        gl.addWidget(self.b_pdos)
        note = QLabel(tr("在顶部读取 .mokp 即可计算（无需 KS 矩阵）。能量网格、展宽和能量零点沿用“k 点成键”页的设置。"
                      "原子分辨 PDOS 直接由 MO_KP 的系数与 S(k) 投影得到，无需在 CP2K 中拆成单独 KIND。"))
        note.setWordWrap(True)
        set_role(note, "hint")
        gl.addWidget(note)
        cl = QVBoxLayout()
        cl.setSpacing(8)
        cl.addWidget(self.b_charge)
        h = QHBoxLayout()
        h.addWidget(b_chg)
        cl.addLayout(h)
        exp_row = QHBoxLayout()
        exp_row.setSpacing(8)
        exp_row.addWidget(b_csv, 1)
        exp_row.addWidget(b_stat, 1)
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 4, 0)
        ll.setSpacing(12)
        ll.addWidget(group(tr("原子 / 轨道分辨 PDOS（k 点）"), gl))
        ll.addWidget(group(tr("电荷与布居"), cl))
        ll.addWidget(card(layout=exp_row, margins=(16, 12, 16, 12), spacing=8))
        ll.addStretch(1)
        scroll = side_panel(left, min_width=360, max_width=400)

        self.plot = PlotPanel(hint=tr("读取 .mokp 并点击左侧「计算原子 PDOS」"))
        self.plot.redraw_cb = self.redraw
        self.stats = make_table([tr("名称"), tr("通道"), tr("自旋"), tr("积分"), tr("中心 ε (eV)"), tr("宽度"), tr("偏度"), tr("峰度"), tr("填充率"),
                                 tr("E≤0 中心"), tr("上边缘 (eV)")], stretch_last=False)
        self.charges = make_table([tr("原子"), tr("元素"), "Z_eff", tr("Mulliken 布居"), tr("Mulliken 电荷"), tr("Löwdin 布居"),
                                   tr("Löwdin 电荷"), tr("Mulliken 磁矩"), tr("Löwdin 磁矩")], stretch_last=False)
        self.gross = make_table([tr("原子"), tr("元素"), tr("壳层"), "l", tr("轨道"), tr("Mulliken (up/总)"), "Mulliken (down)", tr("合计")],
                                stretch_last=False)
        tabs = QTabWidget()
        tabs.addTab(self.stats, tr("PDOS 统计（能带中心等）"))
        tabs.addTab(self.charges, tr("原子电荷"))
        tabs.addTab(self.gross, tr("轨道布居 (GROSSPOP)"))
        self.tabs = tabs
        tabs_card = card(layout=tabs, margins=(12, 6, 12, 12), spacing=0)
        right = plot_table_splitter(self.plot, tabs_card)
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(scroll)
        split.addWidget(right)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)
        lay.addWidget(self.loader_bar)
        lay.addWidget(split, 1)

    def on_loaded(self):
        if not self.groups.toPlainText().strip():
            self.fill_elements()
        self.charges.setRowCount(0)
        self.gross.setRowCount(0)
        self.series = []
        self.stats.setRowCount(0)

    def append_group_line(self, line: str):
        line = line.strip()
        if not line:
            return
        cur = self.groups.toPlainText().rstrip()
        self.groups.setPlainText(f"{cur}\n{line}" if cur else line)

    def fill_elements(self):
        if self.session.system is None:
            return
        els = []
        for a in self.session.system.d.atoms:
            if a.element not in els:
                els.append(a.element)
        self.groups.setPlainText("\n".join(f"{e}: {e}" for e in els))

    def parse_groups(self):
        sysm = self.session.system
        out = []
        for line in self.groups.toPlainText().splitlines():
            line = line.strip()
            if not line:
                continue
            if ":" in line or "：" in line:
                name, sel = line.replace("：", ":").split(":", 1)
            else:
                name, sel = line, line
            atoms = parse_atom_selection(sel, len(sysm.d.atoms), sysm.structure)
            out.append(PDOSGroup(name.strip(), atoms, self.res.currentData()))
        if not out:
            raise ValueError(tr("请至少定义一组原子"))
        return out

    def _start(self, fn, done, text):
        if self.worker is not None and self.worker.isRunning():
            return
        self.worker = Worker(fn)
        self.worker.progressed.connect(self._on_progress)
        self.worker.done.connect(done)
        self.worker.failed.connect(self._failed)
        self.status(text)
        self.worker.start()

    def _on_progress(self, f, t):
        self.status(t)

    def _failed(self, m, tb):
        self.log(tr("[PDOS] 错误 {0}\n{1}", m, tb))
        error_box(self, tr("失败"), m, tb)

    def run_pdos(self):
        s = self.session
        if s.system is None:
            error_box(self, tr("尚未读取数据"), tr("请先读取 .mokp（本页顶部即可）"))
            return
        if not s.system.has_S:
            error_box(self, tr("缺少重叠矩阵"), tr("MO_KP 需使用 AO_EXPORT_TYPE OVERLAP_MATRIX"))
            return
        try:
            groups = self.parse_groups()
        except Exception as e:
            error_box(self, tr("原子组有误"), str(e))
            return
        method = self.method.currentData()
        tdos = self.tdos.isChecked()
        occ = self.occ.isChecked()

        def job(progress, cancel):
            s.update_reference()
            return s.pdos(groups, method, tdos, occ, progress)
        self._start(job, self._pdos_done, tr("正在计算原子 PDOS…"))

    def _pdos_done(self, res):
        g, cur = res
        s = self.session
        spin = {0: "none"} if s.system.ns == 1 else {0: "alpha", 1: "beta"}
        self.series = []
        for sp, d in cur.items():
            for name, y in d.items():
                ch = name.split("·", 1)[1] if "·" in name else "total"
                base = name.split("·", 1)[0]
                self.series.append(Series(name, spin[sp], g, y, "MO_KP", ch, base))
        self.status(tr("原子 PDOS 完成"))
        self.redraw()
        rows = DosProject.statistics(self.series, self.smin.value(), self.smax.value())
        self._rows = rows
        self.stats.setRowCount(len(rows))
        for i, r in enumerate(rows):
            set_row(self.stats, i, [r["name"], r["channel"], r["spin"], fmt(r["integral"], 3), fmt(r["center"]),
                                    fmt(r["width"]), fmt(r["skewness"], 3), fmt(r["kurtosis"], 3),
                                    fmt(r["filling"], 3), fmt(r["occ_center"]), fmt(r["upper_edge"])],
                    align_right_from=3)
        fit_table_columns(self.stats)
        self.tabs.setCurrentIndex(0)

    def redraw(self):
        if not self.series:
            return
        s = self.session.settings
        st = self.plot.style(s.emin, s.emax, self.mirror.isChecked())
        data = [dict(label=x.name, x=x.x, y=x.y, spin=x.spin, color_key=x.name) for x in self.series]
        draw_lines(self.plot.figure, data, st,
                   ylabel="PDOS (e/eV)" if self.occ.isChecked() else "PDOS (states/eV)", fermi=0.0)
        self.plot.draw()

    def run_charges(self):
        s = self.session
        if s.system is None:
            error_box(self, tr("尚未读取数据"), tr("请先读取 .mokp（本页顶部即可）"))
            return

        def job(progress, cancel):
            return s.compute_populations(progress)
        self._start(job, self._charges_done, tr("正在计算布居…"))

    def _charges_done(self, res):
        pm, pl = res
        sysm = self.session.system
        self.charges.setRowCount(len(sysm.d.atoms))
        for i, a in enumerate(sysm.d.atoms):
            vals = [a.index, a.element, fmt(a.z_eff, 1), fmt(pm.atom_pop[:, i].sum()), fmt(pm.charges[i]),
                    fmt(pl.atom_pop[:, i].sum()), fmt(pl.charges[i]),
                    fmt(pm.moments[i]) if pm.moments is not None else "—",
                    fmt(pl.moments[i]) if pl.moments is not None else "—"]
            set_row(self.charges, i, vals, align_right_from=2)
        fit_table_columns(self.charges)
        rows = gross_populations(sysm, pm)
        self.gross.setRowCount(len(rows))
        for i, r in enumerate(rows):
            set_row(self.gross, i, [r[0], r[1], r[2], r[3], r[4], fmt(r[5]), fmt(r[6]) if r[6] is not None else "—",
                                    fmt(r[7])], align_right_from=5)
        fit_table_columns(self.gross)
        self.tabs.setCurrentIndex(1)
        self.status(tr("布居分析完成"))
        self.log(tr("[电荷] Mulliken 电荷和 = {0:.5f}，Löwdin 电荷和 = {1:.5f}", pm.charges.sum(), pl.charges.sum()))

    def export_pdos(self):
        if not self.series:
            return
        p, _ = QFileDialog.getSaveFileName(self, tr("导出 PDOS"), str(Path(last_dir()) / "atom_pdos.csv"), "CSV (*.csv)")
        if p:
            remember_dir(p)
            write_series_csv(p, self.series)

    def export_stats(self):
        if not getattr(self, "_rows", None):
            return
        p, _ = QFileDialog.getSaveFileName(self, tr("导出统计"), str(Path(last_dir()) / "atom_pdos_stats.csv"), "CSV (*.csv)")
        if p:
            remember_dir(p)
            write_stats_csv(p, self._rows)

    def export_charges(self):
        s = self.session
        if s.pop_m is None:
            return
        p, _ = QFileDialog.getSaveFileName(self, tr("导出电荷"), str(Path(last_dir()) / "charges.csv"), "CSV (*.csv)")
        if not p:
            return
        remember_dir(p)
        import csv
        with open(p, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow([self.charges.horizontalHeaderItem(j).text() for j in range(self.charges.columnCount())])
            for i in range(self.charges.rowCount()):
                w.writerow([self.charges.item(i, j).text() for j in range(self.charges.columnCount())])
