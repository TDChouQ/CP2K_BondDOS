"""Page 2: k-point COHP / COOP / COBI from MO_KP + KS_CSR_WRITE."""
from __future__ import annotations

import html
from pathlib import Path

import numpy as np
from PySide6.QtCore import QItemSelectionModel, Qt, QTimer, Signal
from PySide6.QtWidgets import (QApplication, QComboBox, QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QLineEdit, QSplitter,
                               QFileDialog, QLabel, QCheckBox, QTextBrowser, QTableWidgetItem,
                               QProgressBar, QTabWidget, QAbstractItemView)

from ..bonding import QLABEL
from ..i18n import N_, tr
from ..mokp import find_ks_sets
from ..session import BondRequest, write_config, parse_config
from ..constants import FWHM_PER_SIGMA
from ..plotting import draw_cohp
from .common import (FitPopupComboBox, PlotPanel, Worker, dspin, combo, make_table, set_row, fit_table_columns,
                     fmt, group, form, card, plot_table_splitter, side_panel, set_role, make_flat, last_dir, remember_dir,
                     error_box, info_box)
from .loader import DataLoader, LoaderBar
from .theme import ACCENT, ERR, OK, WARN, summary_css

# "auto" exists only in the window: it is replaced by minimal or ao when a calculation starts.  Configuration files,
# the command line and the Python interface keep ao as their default, so old results stay reproducible.
BASES = [(N_("自动（优先最小基组）"), "auto"), (N_("最小基组（最接近 LOBSTER）"), "minimal"), (N_("直接 Gaussian AO"), "ao"),
         (N_("Löwdin 正交化（ICOHP 数值偏大，仅定性）"), "lowdin")]
GAUGES = [(N_("共价键能 E_cov：H − ½(ε_μ+ε_ν)S（默认，平移不变）"), "ecov"),
          (N_("相对能量零点：H − E_ref·S"), "eref"),
          (N_("原始 H（v1.0.0 的结果，依赖势能零点）"), "raw")]
RESOLUTIONS = [(N_("不分解"), "none"), (N_("按角动量 s/p/d/f"), "l"), (N_("按磁量子数 (px, dxy…)"), "lm"),
               (N_("按基组壳层"), "shell"), (N_("逐个 AO"), "ao")]
SPINS = [(N_("自动"), "auto"), (N_("只算 α/up"), "up"), (N_("只算 β/down"), "down")]
EREFS = [(N_("自动（绝缘体 HOCO；金属用占据数估计 E_F）"), "auto"), (N_("最高占据态 HOCO/VBM"), "hoco"),
         (N_("带隙中点"), "midgap"), (N_("占据数估计的费米能"), "fermi"), (N_("手动输入绝对能量 (eV)"), "manual")]
PERIODIC = ["XYZ", "XY", "XZ", "YZ", "X", "Y", "Z", "NONE"]


class CohpPage(QWidget):
    loaded = Signal()
    pick_in_structure = Signal()
    bond_highlighted = Signal(object)

    def __init__(self, loader: DataLoader, log, status, parent=None):
        super().__init__(parent)
        self.loader = loader
        self.session = loader.session
        self.log = log
        self.status = status
        self.worker = None
        self.run_after_load = False
        self._select_later = []
        self.fallback = ""                       # why "auto" did not use the minimal basis in the last run

        # ---------------- top shared loader + inputs
        self.loader_bar = LoaderBar(loader, auto_detect_ks=True, options_provider=self._load_options)
        self.mokp = self.loader_bar.mokp
        self.ksdir = self.loader_bar.ksdir
        self.ksset = FitPopupComboBox()
        self.loader.paths_changed.connect(lambda _m, _k: self.refresh_sets())
        self.periodic = combo(PERIODIC)
        self.triangle = combo([(tr("自动识别（完整矩阵或上三角）"), "FULL"), (tr("上三角 (UPPER_TRIANGULAR T)"), "UPPER")])
        self.electrons = QLineEdit()
        self.electrons.setPlaceholderText(tr("可选，用于核对"))
        b_demo = make_flat(QPushButton(tr("生成演示数据…")))
        b_demo.clicked.connect(self.make_demo)
        b_imp = make_flat(QPushButton(tr("导入 cohp.in…")))
        b_imp.clicked.connect(self.import_config)
        inp = form((tr("KS 文件组"), self.ksset), (tr("周期方向"), self.periodic),
                   (tr("CSR 存储"), self.triangle), (tr("预期电子数"), self.electrons))
        il = QVBoxLayout()
        il.setSpacing(8)
        il.addLayout(inp)
        h = QHBoxLayout()
        h.setSpacing(6)
        h.addWidget(b_imp)
        h.addWidget(b_demo)
        h.addStretch(1)
        il.addLayout(h)

        # ---------------- settings
        self.basis = combo(BASES)
        self.gauge = combo(GAUGES)
        self.basis.currentIndexChanged.connect(
            lambda: self.gauge.setEnabled(self.basis.currentData() in ("auto", "ao")))
        self.gauge.setToolTip(tr("只对直接 AO 表象的 COHP 有效；Löwdin 表象和最小基组本身与势能零点无关"))
        self.basis.setToolTip(tr("自动：能投影到最小基组就用最小基组，否则用直接 AO，并在日志里说明原因\n"
                              "最小基组：每个价轨道只留一个原子轨道，数值受基组影响小，定义最接近 LOBSTER；"
                              "轨道互相正交，没有 COOP。只支持 MOLOPT 系列基组\n"
                              "直接 AO：用 CP2K 的全部基函数，数值随基组变；要 COOP 或和 v1.x 的结果比较时选它"))
        self.q_cohp = QCheckBox("COHP")
        self.q_coop = QCheckBox("COOP")
        self.q_cobi = QCheckBox("COBI")
        for c in (self.q_cohp, self.q_coop, self.q_cobi):
            c.setChecked(True)
        self.resolution = combo(RESOLUTIONS, 1)
        self.spins = combo(SPINS)
        self.fwhm = dspin(0.2355, 0.001, 5, 0.05, 4, " eV")
        self.sigma_lbl = QLabel()
        set_role(self.sigma_lbl, "caption")
        self.fwhm.valueChanged.connect(lambda v: self.sigma_lbl.setText(f"σ = {v / FWHM_PER_SIGMA:.4f} eV"))
        self.fwhm.valueChanged.emit(self.fwhm.value())
        self.emin = dspin(-15, -500, 500, 1, 2, " eV")
        self.emax = dspin(10, -500, 500, 1, 2, " eV")
        self.de = dspin(0.01, 0.0005, 1, 0.005, 4, " eV")
        self.eref = combo(EREFS)
        self.eref_val = QLineEdit()
        self.eref_val.setPlaceholderText(tr("绝对能量 eV，如 CP2K 输出的 Fermi energy"))
        st = form((tr("COHP 表象"), self.basis), (tr("AO-COHP 规范"), self.gauge), (tr("计算的量"), [self.q_cohp, self.q_coop, self.q_cobi]),
                  (tr("轨道分解"), self.resolution), (tr("自旋"), self.spins), (tr("展宽 FWHM"), [self.fwhm, self.sigma_lbl]),
                  (tr("能窗"), [self.emin, "~", self.emax]), (tr("能量步长"), self.de), (tr("能量零点"), self.eref),
                  (tr("手动零点"), self.eref_val))

        # ---------------- bonds
        self.bond_edit = QLineEdit()
        self.bond_edit.setPlaceholderText(tr("例: 1 2 | 1 2 ALL | 1 2 -1 0 0 | 1 2 PAIR，末尾加 ORB 做轨道分解"))
        b_add = QPushButton(tr("添加"))
        b_add.clicked.connect(self.add_bond)
        self.bond_edit.returnPressed.connect(self.add_bond)
        self.bonds = make_table([tr("键定义")])
        self.bonds.setMaximumHeight(130)
        b_del = QPushButton(tr("删除所选"))
        b_del.clicked.connect(lambda: [self.bonds.removeRow(r.row()) for r in
                                       sorted(self.bonds.selectionModel().selectedRows(), key=lambda x: -x.row())])
        b_pick = QPushButton(tr("在结构图中点选…"))
        b_pick.clicked.connect(self.pick_in_structure.emit)
        self.auto = QCheckBox(tr("自动搜索距离范围内的所有键"))
        self.auto.setToolTip(tr("类似 LOBSTER 的 cohpGenerator"))
        self.dmin = dspin(1.0, 0, 20, 0.1, 2, " Å")
        self.dmax = dspin(3.0, 0, 20, 0.1, 2, " Å")
        self.el_a = QLineEdit()
        self.el_a.setPlaceholderText(tr("元素A 如 W（可空）"))
        self.el_b = QLineEdit()
        self.el_b.setPlaceholderText(tr("元素B 如 O（可空）"))
        self.auto_orb = QCheckBox(tr("自动键也做轨道分解"))
        bl = QVBoxLayout()
        h = QHBoxLayout()
        h.addWidget(self.bond_edit, 1)
        h.addWidget(b_add)
        h.addWidget(b_del)
        bl.addLayout(h)
        bl.addWidget(b_pick)
        bl.addWidget(self.bonds)
        bl.addWidget(self.auto)
        bl.addLayout(form((tr("距离"), [self.dmin, "~", self.dmax]), (tr("元素"), [self.el_a, "–", self.el_b])))
        bl.addWidget(self.auto_orb)
        hint = QLabel(tr("原子编号与 CP2K &COORD 顺序一致（从 1 开始）。平移 R 以 CP2K 打印的原始坐标为准；"
                      "“ALL” 列出所有等距最近镜像；“PAIR” 把 A–B 的全部周期镜像合计。"))
        hint.setWordWrap(True)
        set_role(hint, "hint")
        bl.addWidget(hint)
        self.gamma_pair_hint = QLabel(tr("当前数据为 Γ 点模式：所有键定义将自动按 PAIR 模式（A–B 全部周期镜像合计）计算。"))
        self.gamma_pair_hint.setWordWrap(True)
        set_role(self.gamma_pair_hint, "info")
        self.gamma_pair_hint.setVisible(False)
        bl.addWidget(self.gamma_pair_hint)

        self.b_run = QPushButton(tr("开始计算"))
        self.b_run.setObjectName("primary")
        self.b_run.clicked.connect(self.run)
        self.b_cancel = QPushButton(tr("取消"))
        self.b_cancel.clicked.connect(self.cancel)
        self.b_cancel.setEnabled(False)
        b_export = QPushButton(tr("导出全部结果…"))
        b_export.clicked.connect(self.export)
        b_save = make_flat(QPushButton(tr("另存 cohp.in…")))
        b_save.clicked.connect(self.save_config)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        self.progress.setVisible(False)
        rl = QVBoxLayout()
        rl.setSpacing(8)
        h = QHBoxLayout()
        h.setSpacing(8)
        h.addWidget(self.b_run, 1)
        h.addWidget(self.b_cancel)
        rl.addLayout(h)
        h = QHBoxLayout()
        h.setSpacing(6)
        h.addWidget(b_export, 1)
        h.addWidget(b_save)
        rl.addLayout(h)
        rl.addWidget(self.progress)

        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 4, 0)
        ll.setSpacing(12)
        ll.addWidget(group(tr("1 · 数据"), il))
        ll.addWidget(group(tr("2 · 分析设置"), st))
        ll.addWidget(group(tr("3 · 目标键"), bl))
        ll.addStretch(1)
        # The run buttons stay in view below the scrolling settings
        run_wrap = QWidget()
        rw = QVBoxLayout(run_wrap)
        rw.setContentsMargins(0, 0, 14, 0)
        rw.addWidget(card(layout=rl, margins=(16, 12, 16, 12), spacing=8))
        left_col = QWidget()
        lc = QVBoxLayout(left_col)
        lc.setContentsMargins(0, 0, 0, 0)
        lc.setSpacing(12)
        lc.addWidget(side_panel(left, min_width=360, max_width=400), 1)
        lc.addWidget(run_wrap)

        # ---------------- right
        self.summary = QTextBrowser()
        self.summary.setOpenExternalLinks(True)
        self.summary.document().setDocumentMargin(16)
        self.summary.document().setDefaultStyleSheet(summary_css())
        self.results = make_table(["#", tr("键"), tr("长度 (Å)"), "R", tr("模式"), "−ICOHP (eV)", "ICOOP", "ICOBI", tr("状态")],
                                  stretch_last=False)
        for col, tip in ((5, tr("A→B 与 B→A 两个方向之和，等于 LOBSTER 定义的 2 倍；导出的 .lobster 文件已换成单方向")),
                         (6, tr("A→B 与 B→A 两个方向之和，等于 LOBSTER 定义的 2 倍；导出的 .lobster 文件已换成单方向")),
                         (7, tr("键级，定义与 LOBSTER 相同，不需要换算"))):
            self.results.horizontalHeaderItem(col).setToolTip(tip)
        self.results.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.results.itemSelectionChanged.connect(self.on_select)
        self.results.setSortingEnabled(False)
        self.orbtable = make_table([tr("轨道 A"), tr("轨道 B"), tr("积分")], stretch_last=False)

        self.plot = PlotPanel(vertical_default=True, hint=tr("读取数据并计算后，在下表选择一根或多根键查看曲线"))
        self.plot.redraw_cb = self.redraw
        self.q_plot = combo([("COHP", "cohp"), ("COOP", "coop"), ("COBI", "cobi")])
        self.negate = QCheckBox(tr("−COHP（成键为正）"))
        self.negate.setChecked(True)
        self.show_int = QCheckBox(tr("积分曲线"))
        self.show_int.setChecked(True)
        self.sum_sel = QCheckBox(tr("所选键求和"))
        self.spin_plot = combo([(tr("全部自旋"), "all"), ("up/α", 0), ("down/β", 1), ("up+down", "sum")])
        self.channel = FitPopupComboBox()
        self.channel.addItem(tr("总贡献"), None)
        for w in (self.q_plot, self.spin_plot, self.channel):
            w.currentIndexChanged.connect(self.redraw)
        for w in (self.negate, self.show_int, self.sum_sel):
            w.toggled.connect(self.redraw)
        pc = QHBoxLayout()
        pc.setSpacing(12)
        for w in (QLabel(tr("绘制")), self.q_plot, self.negate, self.show_int, self.sum_sel, self.spin_plot):
            pc.addWidget(w)
        pc.addStretch(1)
        self.q_plot.setMinimumWidth(100)
        self.spin_plot.setMinimumWidth(104)
        self.channel.setMinimumWidth(104)
        self.plot.add_footer(QLabel(tr("轨道对")), self.channel)
        self.plot.set_header(pc)

        tabs = QTabWidget()
        tabs.addTab(self.summary, tr("数据概况与检查"))
        tabs.addTab(self.results, tr("成键结果"))
        tabs.addTab(self.orbtable, tr("轨道分解积分"))
        tabs.addTab(self._make_env_tab(), tr("配位环境"))
        tabs.addTab(self._make_text_tab(), tr("小结与方法段落"))
        self.tabs = tabs
        tabs_card = card(layout=tabs, margins=(12, 6, 12, 12), spacing=0)

        right = plot_table_splitter(self.plot, tabs_card)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(left_col)
        split.addWidget(right)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)
        lay.addWidget(self.loader_bar)
        lay.addWidget(split, 1)
        self.summary.setHtml(tr(WELCOME))

    # ------------------------------------------------------------------ coordination and text tabs
    def _make_env_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 8, 0, 0)
        self.env_run = QPushButton(tr("计算配位环境"))
        self.env_run.clicked.connect(self.run_env)
        self.env_tol = dspin(0.25, 0, 2, 0.05, 2)
        self.env_tol.setToolTip(tr("第一配位层最远可以比最短键长多出的比例；实际在这个范围内键长空隙最大的地方截断"))
        self.env_lo = dspin(-10, -100, 100, 1, 1, " eV")
        self.env_hi = dspin(0, -100, 100, 1, 1, " eV")
        for x in (self.env_lo, self.env_hi):
            x.setToolTip(tr("计算 p、d 带中心的能量窗口，相对能量零点"))
        self.env_csv = QPushButton(tr("导出 CSV…"))
        self.env_csv.setEnabled(False)
        self.env_csv.clicked.connect(self.export_env)
        h = QHBoxLayout()
        for x in (self.env_run, QLabel(tr("键长容差")), self.env_tol, QLabel(tr("带中心窗口")), self.env_lo, QLabel("~"), self.env_hi):
            h.addWidget(x)
        h.addStretch(1)
        h.addWidget(self.env_csv)
        lay.addLayout(h)
        heads = [(tr("原子"), ""), (tr("配位"), tr("由键角判断的多面体和配位数")), (tr("平均键长 (Å)"), ""),
                 (tr("−ICOHP 平均 (eV)"), tr("两个方向之和，LOBSTER 定义的 2 倍")), (tr("−ICOHP 总和"), ""), (tr("ICOBI 平均"), ""),
                 (tr("有效配位数"), tr("(ΣI)²/ΣI²，I = −ICOHP：n 根一样强的键得到 n，只有一根主要的键时接近 1")),
                 (tr("不对称度"), tr("|ΣI·e|/|ΣI|，e 是键的方向：0 对称，1 全在一侧")),
                 (tr("反键占比"), tr("占据态里反键部分占 COHP 绝对值的比例，各键平均")),
                 (tr("键角方差 (°²)"), tr("只对八面体和四面体（Robinson 等 1971）")), (tr("键长畸变"), tr("键长畸变指数（Baur 1974）"))]
        self.env_table = make_table([x for x, _ in heads], stretch_last=False)
        for i, (_, tip) in enumerate(heads):
            self.env_table.horizontalHeaderItem(i).setToolTip(tip)
        lay.addWidget(self.env_table, 1)
        self.env_note = QLabel("")
        self.env_note.setWordWrap(True)
        set_role(self.env_note, "hint")
        lay.addWidget(self.env_note)
        self.env_rows = []
        return w

    def _make_text_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 8, 0, 0)
        self.text_view = QTextBrowser()
        self.text_view.document().setDocumentMargin(12)
        self._texts = {"summary": "", "method": ""}
        h = QHBoxLayout()
        for name, key in ((tr("复制小结"), "summary"), (tr("复制方法段落"), "method")):
            b = QPushButton(name)
            b.clicked.connect(lambda _=False, k=key: self._copy(k))
            h.addWidget(b)
        h.addWidget(QLabel(tr("数字全部来自结果表和 CP2K 输入；【请填写】的地方请自己补上")))
        h.addStretch(1)
        lay.addLayout(h)
        lay.addWidget(self.text_view, 1)
        return w

    def _copy(self, key):
        QApplication.clipboard().setText(self._texts[key])
        self.status(tr("已复制") if self._texts[key] else tr("还没有内容，请先计算"))

    def fill_texts(self):
        from ..summary_text import method_text, summary_text
        try:
            self._texts = {"summary": summary_text(self.session), "method": method_text(self.session)}
        except Exception as e:                              # the numbers are fine without the text
            self._texts = {"summary": "", "method": ""}
            self.log(tr("[COHP] 小结没有生成: {0}", e))
        self.text_view.setPlainText(tr("结果小结\n\n") + self._texts["summary"] + tr("\n\n\n方法段落\n\n") + self._texts["method"])

    def run_env(self):
        if self.session.system is None:
            error_box(self, tr("尚未读取数据"), tr("请先点击“读取并检查数据”"))
            return
        lo, hi = self.env_lo.value(), self.env_hi.value()
        try:
            self._apply_settings()
            if hi <= lo:
                raise ValueError(tr("带中心窗口的上限必须大于下限"))
        except Exception as e:
            error_box(self, tr("设置有误"), str(e))
            return
        tol = self.env_tol.value()

        def job(progress, cancel):
            from ..analysis import band_center_rows, environment_rows
            from ..environment import environments
            return (environment_rows(environments(self.session, tol=tol)), *band_center_rows(self.session, (lo, hi)))
        self._start(job, self._env_done, tr("正在计算配位环境…"))

    def _env_done(self, res):
        rows, centers, notes = res
        self.env_rows = rows
        self.env_csv.setEnabled(True)
        self.env_table.setRowCount(len(rows))
        for i, r in enumerate(rows):
            set_row(self.env_table, i, [
                f"{r['element']}{r['atom']}", r["polyhedron"], fmt(r["distance_mean_A"]), fmt(r["minus_ICOHP_mean_eV"]),
                fmt(r["minus_ICOHP_sum_eV"]), fmt(r["ICOBI_mean"]), fmt(r["effective_CN"], 2), fmt(r["asymmetry"], 3),
                fmt(r["antibonding_share"], 3), fmt(r["angle_variance_deg2"], 2), fmt(r["distortion_index"])], align_right_from=2)
            tip = tr("近邻：") + tr("，").join(f"{self.session.system.structure.symbol(n['atom'])}{n['atom']} {n['distance_A']:.3f} Å"
                                    for n in r["neighbours"]) + "".join("\n" + n for n in r["notes"])
            for j in range(self.env_table.columnCount()):
                self.env_table.item(i, j).setToolTip(tip)
        fit_table_columns(self.env_table)
        parts = []
        for c in centers:
            if c["spin"] == "total" and c["center_eV"] is not None:
                d = c.get("minus_p_center_eV")
                parts.append(tr("{0} {1} 带中心 {2:.3f} eV", c['element'], c['orbital'], c['center_eV']) + (tr("（减去 p 带中心 {0:.3f} eV）", d) if d is not None else ""))
        self.env_note.setText(tr("；").join(parts + notes))
        self.status(tr("完成：{0} 个原子的配位环境", len(rows)))

    def export_env(self):
        p, _ = QFileDialog.getSaveFileName(self, tr("导出配位环境表"), str(Path(last_dir()) / "environment.csv"), "CSV (*.csv)")
        if not p:
            return
        from ..analysis import write_environment_csv
        remember_dir(p)
        try:
            write_environment_csv(p, self.env_rows)
            self.log(tr("[COHP] 已导出 {0}", p))
        except OSError as e:
            error_box(self, tr("保存失败"), str(e))

    # ------------------------------------------------------------------ work state
    def _state_widgets(self):
        return {"basis": self.basis, "gauge": self.gauge, "resolution": self.resolution, "spins": self.spins,
                "eref": self.eref, "triangle": self.triangle, "q_plot": self.q_plot, "spin_plot": self.spin_plot,
                "periodic": self.periodic, "q_cohp": self.q_cohp, "q_coop": self.q_coop, "q_cobi": self.q_cobi,
                "auto": self.auto, "auto_orb": self.auto_orb, "negate": self.negate, "show_int": self.show_int,
                "sum_sel": self.sum_sel, "fwhm": self.fwhm, "emin": self.emin, "emax": self.emax, "de": self.de,
                "dmin": self.dmin, "dmax": self.dmax, "env_tol": self.env_tol, "env_lo": self.env_lo,
                "env_hi": self.env_hi, "eref_val": self.eref_val, "electrons": self.electrons, "el_a": self.el_a,
                "el_b": self.el_b}

    def state(self):
        def get(w):
            if isinstance(w, QComboBox):
                return w.currentData() if w.currentData() is not None else w.currentText()
            return w.isChecked() if isinstance(w, QCheckBox) else w.text() if isinstance(w, QLineEdit) else w.value()
        return {**{k: get(w) for k, w in self._state_widgets().items()}, "bonds": self.bond_texts(),
                "ks_set": self.ksset.currentData(), "plot": self.plot.state(), "selected": sorted({i.row() for i in self.results.selectedIndexes()})}

    def set_state(self, s):
        for k, w in self._state_widgets().items():
            if k not in s:
                continue
            v = s[k]
            if isinstance(w, QComboBox):
                i = w.findData(v)
                w.setCurrentIndex(i if i >= 0 else max(0, w.findText(str(v))))
            elif isinstance(w, QCheckBox):
                w.setChecked(bool(v))
            elif isinstance(w, QLineEdit):
                w.setText(str(v))
            else:
                w.setValue(float(v))
        self.bonds.setRowCount(0)
        for t in s.get("bonds", []):
            self.append_bond_text(t)
        self.plot.set_state(s.get("plot"))
        self._select_later = [int(i) for i in s.get("selected", [])]

    # ------------------------------------------------------------------ inputs
    def _load_options(self):
        kset = self.ksset.currentData()
        ks_text = self.ksdir.text().strip()
        el = self.electrons.text().strip()
        try:
            electrons = float(el) if el else None
        except ValueError:
            electrons = None
        return {
            "ks_set": kset if (ks_text and kset is not None) else (False if ks_text and self.ksset.count() > 0 else None),
            "triangle": self.triangle.currentData(),
            "periodic": self.periodic.currentText(),
            "electrons": electrons,
            "before_load": self._apply_settings,
        }

    def pick_mokp(self):
        self.loader_bar.pick_mokp()

    def pick_ksdir(self):
        self.loader_bar.pick_ksdir()

    def refresh_sets(self):
        self.ksset.clear()
        d = self.ksdir.text().strip()
        if not d:
            return
        sets = find_ks_sets(d)
        for lab, files in sets.items():
            self.ksset.addItem(tr("{0}  ({1} 个文件)", lab, len(files)), lab)
        if not sets:
            self.ksset.addItem(tr("（未找到 KS_SPIN_*_K_*.csr）"), None)

    def _apply_settings(self):
        s = self.session.settings
        basis = self.basis.currentData()
        s.basis = "ao" if basis == "auto" else basis            # auto is decided in run(), after loading
        s.cohp_gauge = self.gauge.currentData()
        qs = [q for q, c in (("cohp", self.q_cohp), ("coop", self.q_coop), ("cobi", self.q_cobi)) if c.isChecked()]
        if not qs:
            raise ValueError(tr("请至少选择一种量（COHP/COOP/COBI）"))
        s.quantities = tuple(qs)
        s.resolution = self.resolution.currentData()
        s.spins = self.spins.currentData()
        s.fwhm = self.fwhm.value()
        s.emin, s.emax, s.de = self.emin.value(), self.emax.value(), self.de.value()
        if s.emax <= s.emin:
            raise ValueError(tr("能窗上限必须大于下限"))
        s.eref_mode = self.eref.currentData()
        if s.eref_mode == "manual":
            try:
                s.eref_value = float(self.eref_val.text())
            except ValueError:
                raise ValueError(tr("手动零点需要填写数值（绝对能量，eV）"))

    def _start(self, fn, done, busy_text):
        if self.worker is not None and self.worker.isRunning():
            return
        self.worker = Worker(fn)
        self.worker.progressed.connect(self._on_progress)
        self.worker.done.connect(done)
        self.worker.failed.connect(self._failed)
        self.worker.finished.connect(self._on_finished)
        self.b_run.setEnabled(False)
        self.b_cancel.setEnabled(True)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.status(busy_text)
        self.worker.start()

    def _on_progress(self, f, t):
        self.progress.setValue(int(f * 1000))
        self.status(t)

    def _on_finished(self):
        self.b_run.setEnabled(True)
        self.b_cancel.setEnabled(False)
        self.progress.setVisible(False)

    def _failed(self, msg, tb):
        self.progress.setValue(0)
        self.progress.setVisible(False)
        self.status(tr("出错"))
        self.log(tr("[COHP] 错误: {0}\n{1}", msg, tb))
        error_box(self, tr("处理失败"), msg, tb)

    def cancel(self):
        if self.worker is not None:
            self.worker.cancel()

    def load(self):
        self.loader_bar.trigger_load()

    def on_loaded(self, emit_signal: bool = False):
        self.progress.setValue(1000)
        self.status(tr("数据已读取"))
        is_gamma = bool(self.session.system is not None and getattr(self.session.system, "is_gamma_only", False))
        self.gamma_pair_hint.setVisible(is_gamma)
        self.show_summary()
        self.results.setRowCount(0)
        self.env_table.setRowCount(0)
        self.env_csv.setEnabled(False)
        self.env_note.setText("")
        self.text_view.clear()
        self._texts = {"summary": "", "method": ""}
        src = self.session.inputs.get("gamma_dir") if is_gamma else self.mokp.text()
        self.log(tr("[COHP] 已读取 {0}", src))
        if emit_signal:
            self.loaded.emit()
        if self.run_after_load:
            self.run_after_load = False
            QTimer.singleShot(0, self.run)

    def _loaded(self, _=True):
        self.on_loaded(emit_signal=True)

    def show_summary(self):
        s = self.session
        info = s.summary()
        rows = []
        tag = (tr(" <span style='color:{0};font-size:9.5pt'>[当前数据：Γ 点模式（无 &amp;KPOINTS，自行对角化）]</span>", ACCENT)
               if info.get("is_gamma_only") else "")
        rows.append(tr("<h3>{0} · {1} 原子{2}</h3>", html.escape(info['formula']), info['atoms'], tag))
        if info.get("is_gamma_only"):
            rows.append(tr("<p style='color:{0}'><b>当前数据：Γ 点模式</b>（自行求解 HC=SCε）；成键计算自动按 <b>PAIR</b>（A–B 全部周期镜像合计）处理。</p>", ACCENT))
        gap = "—" if info["gap"] is None else f"{info['gap']:.4f} eV"
        rows.append("<table cellpadding=3>")
        avail = []
        if s.system.has_H:
            avail.append("COHP")
        if s.system.has_S:
            avail += ["COOP", "COBI", tr("电荷"), tr("原子 PDOS")]
        avail_txt = tr("、").join(avail) if avail else tr("无（缺少 H 和 S）")
        if not s.system.has_H and s.system.has_S:
            avail_txt += tr(" <span style='color:{0}'>（缺 KS 矩阵，COHP 不可用）</span>", WARN)
        for k, v in [("AO / MO", f"{info['nao']} / {info['nmo']}"), (tr("k 点"), tr("{0}（网格 {1}，"
                     "{2}）", info['nkp'], info['mesh'], tr('完整等权网格') if info['full_mesh'] else tr('<b style=color:{0}>非完整网格</b>', ERR))),
                     (tr("自旋"), tr("限制性 (RKS)") if info["nspins"] == 1 else tr("非限制性 (UKS)")),
                     (tr("哈密顿量"), info["H"]), (tr("重叠矩阵 S(k)"), tr("有") if info["S"] else tr("无")),
                     (tr("可用分析"), avail_txt),
                     (tr("电子数 Σwf"), f"{info['electrons']:.6f}"),
                     (tr("VBM / CBM / 带隙"), f"{fmt(info['vbm'])} / {fmt(info['cbm'])} eV / {gap}"),
                     (tr("部分占据（金属/展宽）"), tr("是") if info["partial"] else tr("否")),
                     (tr("能量零点"), f"{info['eref']:.6f} eV — {html.escape(info['eref_note'])}")]:
            rows.append(f"<tr><td><b>{k}</b></td><td>{v}</td></tr>")
        rows.append(tr("</table><h4>数据一致性检查</h4><table cellpadding=3>"))
        for c in s.system.checks:
            mark = f"<span style='color:{OK}'>✔</span>" if c.ok else f"<span style='color:{ERR}'>✘</span>"
            note = "" if c.ok else f"<br><span style='color:{ERR}'>{html.escape(c.note)}</span>"
            rows.append(f"<tr><td>{mark}</td><td>{html.escape(c.name)}</td><td>{c.value:.3e}{note}</td></tr>")
        rows.append("</table>")
        g = s.gauge
        if g.get("available"):
            ok = g["consistent"]
            rows.append(tr("<p>{0} 周期镜像相位约定检查（重叠矩阵随距离衰减）："
                        "score(+)={1:.3g}，score(−)={2:.3g}"
                        "{3}</p>", '✔' if ok else '✘', g['score_plus'], g['score_minus'], '' if ok else tr('<br><b style=color:{0}>与预期相反，请勿使用 IMAGE 结果并联系开发者</b>', ERR)))
        else:
            rows.append(tr("<p>周期镜像相位检查：{0}</p>", html.escape(g.get('reason', tr('不可用')))))
        for w in info["warnings"] + info["mesh_messages"]:
            rows.append(f"<p style='color:{WARN}'>⚠ {html.escape(w)}</p>")
        self.summary.setHtml("\n".join(rows))
        self.tabs.setCurrentIndex(0)

    # ------------------------------------------------------------------ bonds
    def append_bond_text(self, text: str) -> bool:
        t = text.strip()
        if not t:
            return False
        BondRequest.parse(t)
        if t in self.bond_texts():
            return False
        r = self.bonds.rowCount()
        self.bonds.insertRow(r)
        self.bonds.setItem(r, 0, QTableWidgetItem(t))
        return True

    def add_bond(self):
        t = self.bond_edit.text().strip()
        if not t:
            return
        try:
            BondRequest.parse(t)
        except Exception as e:
            error_box(self, tr("键定义有误"), str(e))
            return
        r = self.bonds.rowCount()
        self.bonds.insertRow(r)
        self.bonds.setItem(r, 0, QTableWidgetItem(t))
        self.bond_edit.clear()

    def bond_texts(self):
        return [self.bonds.item(i, 0).text() for i in range(self.bonds.rowCount()) if self.bonds.item(i, 0)]

    def auto_spec(self):
        if not self.auto.isChecked():
            return None
        if self.dmax.value() <= self.dmin.value():
            raise ValueError(tr("自动搜索的最大距离必须大于最小距离"))
        ea = [x.strip() for x in self.el_a.text().replace("，", ",").split(",") if x.strip()]
        eb = [x.strip() for x in self.el_b.text().replace("，", ",").split(",") if x.strip()]
        return {"dmin": self.dmin.value(), "dmax": self.dmax.value(), "elements_a": ea or None,
                "elements_b": eb or None, "resolve": self.auto_orb.isChecked()}

    def run(self):
        if self.session.system is None:
            error_box(self, tr("尚未读取数据"), tr("请先点击“读取并检查数据”"))
            return
        try:
            self._apply_settings()
            is_gamma = bool(getattr(self.session.system, "is_gamma_only", False))
            reqs = [BondRequest.parse(t, "PAIR" if is_gamma else "IMAGE") for t in self.bond_texts()]
            auto = self.auto_spec()
            if is_gamma:
                for rq in reqs:
                    if rq.mode != "PAIR" and rq.r is None:
                        rq.mode = "PAIR"
                        rq.all_images = False
                if auto is not None:
                    st = self.session.system.structure
                    seen_pairs = {(rq.a, rq.b) for rq in reqs}
                    for a, b, _R, _d in st.neighbor_search(
                        auto.get("dmin", 0.0), auto["dmax"],
                        auto.get("elements_a"), auto.get("elements_b"),
                    ):
                        if a != b and (a, b) not in seen_pairs and (b, a) not in seen_pairs:
                            seen_pairs.add((a, b))
                            reqs.append(BondRequest(a, b, mode="PAIR", resolve=bool(auto.get("resolve"))))
                    auto = None
        except Exception as e:
            error_box(self, tr("设置有误"), str(e))
            return
        if not reqs and not auto:
            error_box(self, tr("没有目标键"), tr("请添加至少一根键，或勾选自动搜索"))
            return

        choose = self.basis.currentData() == "auto"

        def job(progress, cancel):
            s = self.session
            self.fallback = ""
            if choose and set(s.settings.quantities) != {"coop"}:            # COOP needs overlapping orbitals
                s.settings.basis, self.fallback = s.preferred_basis(progress)
            return s.compute(reqs, auto, progress, cancel)
        self._start(job, self._computed, tr("正在计算成键贡献…"))

    def _computed(self, results):
        self.progress.setValue(1000)
        self.status(tr("完成：{0} 根键", len(results)))
        mi = self.session.minimal_info
        how = (tr("最小基组 {0} 个轨道，漏掉的电子 {1:.2f}%", mi['n_orbitals'], mi['spilling'] * 100) if mi
               else tr("AO-COHP 规范 {0}", self.session.engine.gauge.upper()))
        self.log(tr("[COHP] 计算完成 {0} 根键；能量零点 {1:.4f} eV；{2}", len(results), self.session.eref, how))
        if self.fallback:
            self.log(tr("[COHP] 提示: {0}", tr("不能用最小基组（{0}），已改用直接 AO", self.fallback)))
        for note in self.session.run_notes:
            self.log(tr("[COHP] 提示: {0}", note))
        self.fill_results()
        self.fill_texts()
        self.tabs.setCurrentIndex(1)
        rows, self._select_later = [i for i in self._select_later if i < len(results)] or [0], []
        if results:
            self.results.clearSelection()
            mode = self.results.selectionModel()
            for i in rows:
                mode.select(self.results.model().index(i, 0), QItemSelectionModel.SelectionFlag.Select
                            | QItemSelectionModel.SelectionFlag.Rows)

    def fill_results(self):
        res = self.session.results
        self.results.setRowCount(len(res))
        for i, r in enumerate(res):
            b = r.bond
            I = r.integrals
            vals = [i + 1, b.label, f"{b.length:.4f}", " ".join(str(x) for x in b.r_raw) if b.mode == "IMAGE" else "—",
                    b.mode, fmt(-I["cohp"]["total"]) if "cohp" in I else "—",
                    fmt(I["coop"]["total"]) if "coop" in I else "—", fmt(I["cobi"]["total"]) if "cobi" in I else "—",
                    {"ok": "✔", "nyquist": "⚠ Nyquist", "gamma": tr("⚠ Γ叠加"), "aliased": tr("✘ 混叠"),
                     "nonperiodic": tr("✘ 非周期")}.get(r.status, r.status)]
            set_row(self.results, i, vals, align_right_from=2)
            tip = "\n".join([f"{QLABEL[q]}: " + ", ".join(f"{k}={v:.5f}" for k, v in d.items()) for q, d in I.items()]
                            + r.notes)
            for j in range(self.results.columnCount()):
                it = self.results.item(i, j)
                if it:
                    it.setToolTip(tip)
        fit_table_columns(self.results)

    def selected_results(self):
        rows = sorted({i.row() for i in self.results.selectedIndexes()})
        return [self.session.results[r] for r in rows if r < len(self.session.results)]

    def on_select(self):
        sel = self.selected_results()
        self.channel.blockSignals(True)
        self.channel.clear()
        self.channel.addItem(tr("总贡献"), None)
        if len(sel) == 1 and sel[0].channels_a:
            r = sel[0]
            q = self.q_plot.currentData()
            for ia, (na, _) in enumerate(r.channels_a):
                for ib, (nb, _) in enumerate(r.channels_b):
                    self.channel.addItem(f"{na} – {nb}", (ia, ib))
            self.fill_orbitals(r)
        else:
            self.orbtable.setRowCount(0)
        self.channel.blockSignals(False)
        self.bond_highlighted.emit(sel[0].bond if len(sel) == 1 else None)
        self.redraw()

    def fill_orbitals(self, r):
        q = self.q_plot.currentData()
        if q not in r.resolved_integrals:
            q = next(iter(r.resolved_integrals))
        rows = []
        for sp, M in r.resolved_integrals[q].items():
            for ia, (na, _) in enumerate(r.channels_a):
                for ib, (nb, _) in enumerate(r.channels_b):
                    rows.append((na, nb, sp, M[ia, ib]))
        agg = {}
        for na, nb, sp, v in rows:
            agg[(na, nb)] = agg.get((na, nb), 0.0) + v
        items = sorted(agg.items(), key=lambda kv: kv[1] if q == "cohp" else -kv[1])
        self.orbtable.setRowCount(len(items))
        self.orbtable.setHorizontalHeaderLabels([tr("轨道 A"), tr("轨道 B"), tr("I{0}（自旋求和）", QLABEL[q])])
        for i, ((na, nb), v) in enumerate(items):
            set_row(self.orbtable, i, [na, nb, fmt(v, 5)], align_right_from=2)
        fit_table_columns(self.orbtable)

    def redraw(self):
        sel = self.selected_results()
        s = self.session
        if not sel or s.engine is None:
            self.plot.figure.clear()
            self.plot.draw()
            return
        q = self.q_plot.currentData()
        if q not in s.engine.quantities:
            self.plot.figure.clear()
            ax = self.plot.figure.add_subplot(111)
            ax.text(0.5, 0.5, tr("{0} 未计算（COHP 需要 KS 文件；COOP/COBI 需要 S(k)）", QLABEL[q]), ha="center",
                    va="center", transform=ax.transAxes)
            self.plot.draw()
            return
        ch = self.channel.currentData()
        spin_sel = self.spin_plot.currentData()
        spin_name = {0: "up", 1: "down"} if s.system.ns == 2 else {0: None}
        curves, cumul = [], []
        try:
            if self.sum_sel.isChecked() and len(sel) > 1:
                g, c = s.sum_curves([r for r in sel if r.status not in ("aliased", "nonperiodic")], q)
                _, ci = s.sum_curves([r for r in sel if r.status not in ("aliased", "nonperiodic")], q, cumulative=True)
                groups = [("Σ selected", c, ci)]
            else:
                groups = []
                for r in sel[:12]:
                    if r.status in ("aliased", "nonperiodic"):
                        continue
                    use_ch = ch if (len(sel) == 1 and r.channels_a) else None
                    g, c = s.curves(r, q, channel=use_ch)
                    _, ci = s.curves(r, q, channel=use_ch, cumulative=True)
                    lab = r.bond.label + ("" if use_ch is None else f" {self.channel.currentText()}")
                    groups.append((lab, c, ci))
            for lab, c, ci in groups:
                if spin_sel == "sum" or s.system.ns == 1:
                    curves.append(dict(label=lab, x=g, y=sum(c.values()), spin="total"))
                    cumul.append(dict(label=lab, x=g, y=sum(ci.values()), spin="total"))
                else:
                    for sp in c:
                        if spin_sel != "all" and sp != spin_sel:
                            continue
                        curves.append(dict(label=lab, x=g, y=c[sp], spin=spin_name[sp]))
                        cumul.append(dict(label=lab, x=g, y=ci[sp], spin=spin_name[sp]))
            st = self.plot.style(s.settings.emin, s.settings.emax)
            draw_cohp(self.plot.figure, curves, cumul, st, QLABEL[q], self.negate.isChecked(),
                      self.show_int.isChecked())
        except Exception as e:
            self.log(tr("[COHP] 绘图失败: {0}", e))
        self.plot.draw()

    # ------------------------------------------------------------------ export / config
    def export(self):
        if self.session.system is None:
            return
        d = QFileDialog.getExistingDirectory(self, tr("选择导出文件夹"), last_dir())
        if not d:
            return
        remember_dir(d)

        self._export_dir = d

        def job(progress, cancel):
            return self.session.export(d, "CP2K", True, True, progress, origin=True)
        self._start(job, self._exported, tr("正在导出…"))

    def _exported(self, files):
        d = self._export_dir
        self.progress.setValue(1000)
        self.status(tr("已导出 {0} 个文件", len(files)))
        self.log(tr("[COHP] 导出:\n  ") + "\n  ".join(str(f) for f in files))
        info_box(self, tr("导出完成"), tr("已写出 {0} 个文件到\n{1}\n\n"
                                "包含 CSV 表格、JSON 报告，以及 COHPCAR/ICOHPLIST/COBICAR/ICOBILIST/"
                                "COOPCAR/ICOOPLIST/CHARGE/GROSSPOP/DOSCAR.lobster 与 POSCAR。\n"
                                "*_origin_*.txt 可直接拖进 Origin；*_summary.txt 是结果小结和方法段落。\n\n"
                                "CSV 和界面里的 COHP、COOP 是 A→B 与 B→A 两个方向之和；.lobster 文件按 LOBSTER 的"
                                "定义只算一个方向，数值是它们的一半。COBI 两者相同。", len(files), d))

    def save_config(self):
        if self.session.system is None:
            return
        p, _ = QFileDialog.getSaveFileName(self, tr("保存 cohp.in"), str(Path(last_dir()) / "cohp.in"), tr("cohp.in (*.in);;所有文件 (*)"))
        if p:
            try:
                self._apply_settings()
                auto = self.auto_spec()
                write_config(p, self.session, self.bond_texts(), auto)
                self.log(tr("[COHP] 配置已保存 {0}", p))
            except Exception as e:
                error_box(self, tr("保存失败"), str(e))

    def import_config(self):
        p, _ = QFileDialog.getOpenFileName(self, tr("导入 cohp.in"), last_dir(), tr("cohp.in (*.in);;所有文件 (*)"))
        if p:
            self.load_config(p)

    def load_config(self, p):
        try:
            cfg = parse_config(p)
        except Exception as e:
            error_box(self, tr("读取失败"), str(e))
            return
        base = Path(p).parent

        def rel(x):
            q = Path(x)
            return str(q if q.is_absolute() else (base / q).resolve())
        mokp_str = rel(cfg["MOKP"]) if "MOKP" in cfg else self.mokp.text()
        ks_str = rel(cfg["KS_DIR"]) if "KS_DIR" in cfg else ""
        self.loader.set_paths(mokp_str, ks_str)
        if ks_str and cfg.get("KS_PATTERN"):
            i = self.ksset.findData(cfg["KS_PATTERN"])
            if i >= 0:
                self.ksset.setCurrentIndex(i)
        if "PERIODIC" in cfg:
            self.periodic.setCurrentText(cfg["PERIODIC"].upper())
        self.basis.setCurrentIndex(max(0, self.basis.findData(cfg.get("COHP_BASIS", "AO").lower())))
        i = self.gauge.findData(cfg.get("COHP_GAUGE", "ECOV").lower())
        if i >= 0:
            self.gauge.setCurrentIndex(i)
        res = cfg.get("ORBITAL_RESOLUTION", "L").lower()
        i = self.resolution.findData(res)
        if i >= 0:
            self.resolution.setCurrentIndex(i)
        if "FWHM_EV" in cfg:
            self.fwhm.setValue(float(cfg["FWHM_EV"]))
        elif "SIGMA_EV" in cfg:
            self.fwhm.setValue(float(cfg["SIGMA_EV"]) * FWHM_PER_SIGMA)
        for key, w in (("EMIN_EV", self.emin), ("EMAX_EV", self.emax), ("DE_EV", self.de)):
            if key in cfg:
                w.setValue(float(cfg[key]))
        ef = cfg.get("EF_EV", "auto").lower()
        i = self.eref.findData(ef)
        if i >= 0:
            self.eref.setCurrentIndex(i)
        else:
            self.eref.setCurrentIndex(self.eref.findData("manual"))
            self.eref_val.setText(ef)
        self.bonds.setRowCount(0)
        for b in cfg["BOND"]:
            r = self.bonds.rowCount()
            self.bonds.insertRow(r)
            self.bonds.setItem(r, 0, QTableWidgetItem(b))
        if "AUTO_BONDS" in cfg:
            t = cfg["AUTO_BONDS"].split()
            self.auto.setChecked(True)
            self.dmin.setValue(float(t[0]))
            self.dmax.setValue(float(t[1]))
        self.log(tr("[COHP] 已导入配置 {0}（请点击“读取并检查数据”）", p))

    def make_demo(self):
        d = QFileDialog.getExistingDirectory(self, tr("选择一个空文件夹存放演示数据"), last_dir())
        if not d:
            return
        from ..demo import generate_demo
        folder = Path(d) / "BondDOS_demo"
        try:
            generate_demo(folder, uks=False)
        except Exception as e:
            error_box(self, tr("生成失败"), str(e))
            return
        self.loader.set_paths(str(folder / "cohp_mo-1_0.mokp"), str(folder))
        self.bonds.setRowCount(0)
        for t in ("1 2 ORB", "2 3 ALL", "1 2 PAIR"):
            r = self.bonds.rowCount()
            self.bonds.insertRow(r)
            self.bonds.setItem(r, 0, QTableWidgetItem(t))
        self.auto.setChecked(True)
        self.dmin.setValue(1.0)
        self.dmax.setValue(2.6)
        self.emin.setValue(-20)
        self.log(tr("[COHP] 已生成合成演示数据 {0}（不是 CP2K 计算结果）", folder))
        self.load()


WELCOME = N_("""
<h3>k 点 COHP / COOP / COBI 分析</h3>
<p>需要 CP2K 2026.2+ 单点计算的两类输出：</p>
<ol>
<li><b>&amp;MO_KP</b>（<code>AO_EXPORT_TYPE OVERLAP_MATRIX</code>，<code>NDIGITS 14</code>）→ <code>*.mokp</code></li>
<li><b>&amp;KS_CSR_WRITE</b>（<code>REAL_SPACE F</code>，<code>BINARY F</code>）→ <code>*KS_SPIN_s_K_k*.csr</code></li>
</ol>
<p>k 点需完整网格：<code>FULL_GRID T</code>、<code>SYMMETRY F</code>。没有 KS 文件时仍可算 COOP、COBI、电荷与原子 PDOS。</p>
<p>步骤：选择文件 → 读取并检查 → 添加键或勾选自动搜索 → 开始计算 → 在结果表中选键查看曲线 → 导出。</p>
<p>可点“生成演示数据”体验完整流程（合成模型，不是 CP2K 结果）。</p>
""")
