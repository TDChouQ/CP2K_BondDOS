"""Page: band structure from the k mesh, coloured by orbital weights or by COHP."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QFileDialog, QHBoxLayout, QLabel, QLineEdit, QPlainTextEdit, QProgressBar, QPushButton, QSplitter,
                               QTabWidget, QTextBrowser, QVBoxLayout, QWidget)

from .. import bands as bs
from ..i18n import N_, tr
from .common import (PlotPanel, Worker, card, combo, dspin, error_box, fit_table_columns, fmt, form, group, last_dir,
                     make_flat, make_table, plot_table_splitter, remember_dir, set_role, set_row, side_panel)
from .loader import DataLoader, LoaderBar

REPRESENTATIONS = [(N_("自动（优先最小基组）"), "auto"), (N_("最小基组"), "minimal"), (N_("AO（原基组）"), "ao"), ("Löwdin", "lowdin")]
METHODS = [(N_("自动"), "auto"), (N_("原基组插值"), "full"), (N_("最小基组插值"), "minimal")]


class BandsPage(QWidget):
    def __init__(self, loader: DataLoader, log, status, parent=None):
        super().__init__(parent)
        self.loader, self.session = loader, loader.session
        self.log, self.status = log, status
        self.worker = None
        self.bands = None
        self.reference = None
        self.loader_bar = LoaderBar(loader)

        self.path = QPlainTextEdit()
        self.path.setPlaceholderText(tr("留空时自动选标准路径。手动写：每行一个点，空一行表示断开\n例如\nG 0 0 0\nX 0.5 0 0.5"))
        self.path.setMaximumHeight(120)
        b_auto = QPushButton(tr("填入标准路径"))
        b_auto.clicked.connect(self.fill_path)
        b_clear = make_flat(QPushButton(tr("清空")))
        b_clear.clicked.connect(self.path.clear)
        self.spacing = dspin(0.03, 0.005, 0.5, 0.01, 3, " 1/Å")
        pl = QVBoxLayout()
        pl.setSpacing(8)
        pl.addWidget(self.path)
        h = QHBoxLayout()
        h.addWidget(b_auto, 1)
        h.addWidget(b_clear)
        pl.addLayout(h)
        pl.addLayout(form((tr("点的间距"), self.spacing)))

        self.groups = QLineEdit()
        self.groups.setPlaceholderText(tr("留空时自动选，例如 Ni:d, O:p"))
        self.bonds = QLineEdit()
        self.bonds.setPlaceholderText(tr("可空，例如 Ni-O 1.8 2.3"))
        self.bonds.setToolTip(tr("元素和键长范围 (Å)，范围内的同类键求和；多组用逗号隔开"))
        self.basis = combo(REPRESENTATIONS)
        self.method = combo(METHODS)
        self.method.setToolTip(tr("k 网格密时原基组最准，网格疏时最小基组更稳；自动会取误差估计小的一种"))
        sl = QVBoxLayout()
        sl.setSpacing(8)
        sl.addLayout(form((tr("轨道成分"), self.groups), (tr("COHP 的键"), self.bonds), (tr("成分的表象"), self.basis), (tr("插值方法"), self.method)))
        self.b_run = QPushButton(tr("计算能带"))
        self.b_run.setObjectName("primary")
        self.b_run.clicked.connect(self.run)
        self.b_export = QPushButton(tr("导出数据…"))
        self.b_export.clicked.connect(self.export)
        self.b_export.setEnabled(False)
        h = QHBoxLayout()
        h.addWidget(self.b_run, 1)
        h.addWidget(self.b_export)
        sl.addLayout(h)
        self.b_ref = make_flat(QPushButton(tr("叠加 CP2K 能带文件 (.bs)…")))
        self.b_ref.clicked.connect(self.pick_reference)
        sl.addWidget(self.b_ref)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        self.progress.setVisible(False)
        sl.addWidget(self.progress)
        hint = QLabel(tr("用已有的 k 网格计算就能画能带，不用另外算。需要完整 k 网格的 KS 矩阵和重叠矩阵；网格太疏时会提示。"))
        hint.setWordWrap(True)
        set_role(hint, "hint")
        sl.addWidget(hint)

        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 4, 0)
        ll.setSpacing(12)
        ll.addWidget(group(tr("1 · k 点路径"), pl))
        ll.addWidget(group(tr("2 · 成分与 COHP"), sl))
        ll.addStretch(1)

        self.plot = PlotPanel(hint=tr("读取数据后点“计算能带”"))
        self.plot.redraw_cb = self.redraw
        for w in (self.plot.fill, self.plot.vertical):
            w.setVisible(False)
        self.show_what = combo([(tr("轨道成分"), "weights"), (tr("只画线"), "none")])
        self.show_what.setMinimumWidth(170)
        self.show_what.currentIndexChanged.connect(self.redraw)
        self.emin = dspin(-10, -200, 200, 1, 1, " eV")
        self.emax = dspin(5, -200, 200, 1, 1, " eV")
        for w in (self.emin, self.emax):
            w.valueChanged.connect(self.redraw)
        head = QHBoxLayout()
        for w in (QLabel(tr("颜色")), self.show_what, QLabel(tr("能量")), self.emin, QLabel("~"), self.emax):
            head.addWidget(w)
        head.addStretch(1)
        self.plot.set_header(head)
        self.table = make_table([tr("自旋"), tr("价带顶 (eV)"), tr("价带顶位置"), tr("导带底 (eV)"), tr("导带底位置"), tr("带隙 (eV)"), tr("类型")], stretch_last=False)
        self.notes = QTextBrowser()
        self.notes.document().setDocumentMargin(12)
        self.tabs = QTabWidget()
        self.tabs.addTab(self.table, tr("带边（路径上）"))
        self.tabs.addTab(self.notes, tr("误差与提示"))
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(side_panel(left, min_width=360, max_width=400))
        split.addWidget(plot_table_splitter(self.plot, card(layout=self.tabs, margins=(12, 6, 12, 12), spacing=0)))
        split.setStretchFactor(1, 1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)
        lay.addWidget(self.loader_bar)
        lay.addWidget(split, 1)

    # ------------------------------------------------------------------ input
    def on_loaded(self):
        self.bands = self.reference = None
        self.b_export.setEnabled(False)
        self.table.setRowCount(0)
        self.notes.clear()
        self.redraw()

    def _segments(self):
        text = self.path.toPlainText().strip()
        if not text:
            return bs.auto_segments(self.session.system.structure)
        parts, cur = [], []
        for line in text.splitlines() + [""]:
            if line.strip():
                cur.append(line.strip())
            elif cur:
                parts.append("; ".join(cur))
                cur = []
        return bs.parse_path(" | ".join(parts)), ""

    def fill_path(self):
        if self.session.system is None:
            error_box(self, tr("尚未读取数据"), tr("请先读取 .mokp（本页顶部即可）"))
            return
        try:
            segs, note = bs.auto_segments(self.session.system.structure)
        except Exception as e:
            error_box(self, tr("找不到标准路径"), str(e))
            return
        self.path.setPlainText("\n\n".join("\n".join(f"{n} " + " ".join(f"{v:.6g}" for v in k) for n, k in s) for s in segs))
        self.status(note)

    def run(self):
        s = self.session
        if self.worker is not None and self.worker.isRunning():
            return
        if s.system is None:
            error_box(self, tr("尚未读取数据"), tr("请先读取 .mokp（本页顶部即可）"))
            return
        try:
            segs, note = self._segments()
            path = bs.make_path(s.system.structure.cell, segs, self.spacing.value(), note)
            split = lambda t: [x.strip() for x in t.replace("，", ",").replace("；", ",").split(",") if x.strip()]   # noqa: E731
            groups = split(self.groups.text()) or None
            bonds = {b: bs.select_bonds(s, b) for b in split(self.bonds.text())}
        except Exception as e:
            error_box(self, tr("设置有误"), str(e))
            return
        basis, method = self.basis.currentData(), self.method.currentData()

        def job(progress, cancel):
            from ..minimal import MinimalBasisError
            use, extra = basis, []
            if basis == "auto":
                try:
                    s.minimal_system()
                    use = "minimal"
                except MinimalBasisError as e:
                    use, extra = "ao", [tr("不能用最小基组（{0}），成分和 COHP 改用原来的基组", e)]
            res = bs.compute_bands(s, path, use, groups, bonds, method, progress)
            res.notes = extra + res.notes
            return res
        self.worker = Worker(job)
        self.worker.progressed.connect(lambda f, t: (self.progress.setValue(int(f * 1000)), self.status(t)))
        self.worker.done.connect(self._done)
        self.worker.failed.connect(self._failed)
        self.worker.finished.connect(lambda: (self.b_run.setEnabled(True), self.progress.setVisible(False)))
        self.b_run.setEnabled(False)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.status(tr("正在计算能带…"))
        self.worker.start()

    def _failed(self, msg, tb):
        self.status(tr("出错"))
        self.log(tr("[能带] 错误: {0}\n{1}", msg, tb))
        error_box(self, tr("能带计算失败"), msg.split(": ", 1)[-1], tb)

    def _done(self, res):
        self.bands = res
        self.b_export.setEnabled(True)
        self.show_what.blockSignals(True)
        cur = self.show_what.currentData()
        self.show_what.clear()
        for text, key in [(tr("轨道成分"), "weights"), *((f"−COHP {b}", f"cohp:{b}") for b in res.cohp), (tr("只画线"), "none")]:
            self.show_what.addItem(text, key)
        self.show_what.setCurrentIndex(max(0, self.show_what.findData(cur)))
        self.show_what.blockSignals(False)
        rows = bs.band_edges(res)
        self.table.setRowCount(len(rows))
        spin = {"total": "—", "up": "α", "down": "β"}
        for i, r in enumerate(rows):
            kind = "—" if r["gap_eV"] is None else (tr("直接") if r["direct"] else tr("间接"))
            set_row(self.table, i, [spin[r["spin"]], fmt(r["vbm_eV"], 3), r["vbm_at"], fmt(r["cbm_eV"], 3) if r["cbm_eV"] is not None
                                    else "—", r["cbm_at"] or "—", fmt(r["gap_eV"], 3) if r["gap_eV"] is not None else "—", kind])
        fit_table_columns(self.table)
        lines = []
        if res.error is not None:
            lines.append(tr("网格点之间占据能带的误差估计约 {0:.3f} eV（个别点可以到它的 4 倍）；网格点上与 CP2K 的本征值相同。", res.error))
        if any(n is None for n in res.n_occupied):
            lines.append(tr("有能带穿过费米能，没有列出带边。"))
        lines += [f"⚠ {n}" if n in res.warnings else n for n in res.notes]
        self.notes.setPlainText("\n\n".join(lines))
        self.tabs.setCurrentIndex(0 if rows else 1)
        self.log(tr("[能带] 完成：{0} 个点，插值方法 {1}，表象 {2}", len(res.path.x), res.method, res.basis))
        for n in res.notes:
            self.log(tr("[能带] 提示: {0}", n))
        warn = res.error is None or res.error > bs.ERROR_WARN
        self.status(tr("能带完成") + (tr("，但 k 网格偏疏，见下方“误差与提示”") if warn else ""))
        self.redraw()

    # ------------------------------------------------------------------ picture and files
    def pick_reference(self):
        if self.bands is None:
            error_box(self, tr("还没有能带"), tr("请先计算能带，再叠加 CP2K 的能带文件"))
            return
        p, _ = QFileDialog.getOpenFileName(self, tr("CP2K 能带文件"), last_dir(), tr("CP2K band structure (*.bs);;所有文件 (*)"))
        if p:
            remember_dir(p)
            self.load_reference(p)

    def load_reference(self, p):
        """Points of the file that lie on the present path are drawn as dots."""
        try:
            x, e = bs.reference_on_path(self.bands, bs.read_bs(p)[0])
        except (OSError, ValueError) as err:
            error_box(self, tr("不能叠加"), str(err))
            return
        self.reference = (x, e)
        self.log(tr("[能带] 叠加 {0}：{1} 个点在当前路径上", p, len(x)))
        self.redraw()

    def redraw(self, *_):
        fig = self.plot.figure
        fig.clear()
        if self.bands is not None and self.emax.value() > self.emin.value():
            st = self.plot.style(self.emin.value(), self.emax.value())
            what = self.show_what.currentData() or "weights"
            names = [what.split(":", 1)[1]] if what.startswith("cohp:") else None
            bs.draw_bands(fig, self.bands, st, what.split(":", 1)[0], names, self.reference)
        self.plot.draw()

    def export(self):
        if self.bands is None:
            return
        d = QFileDialog.getExistingDirectory(self, tr("选择导出文件夹"), last_dir())
        if not d:
            return
        remember_dir(d)
        try:
            files = bs.write_bands_csv(d, "CP2K", self.bands, self.emin.value(), self.emax.value())
        except OSError as e:
            error_box(self, tr("保存失败"), str(e))
            return
        self.log(tr("[能带] 已导出 ") + tr("，").join(str(Path(f).name) for f in files) + tr(" 到 {0}", d))
        self.status(tr("已导出 {0} 个文件到 {1}", len(files), d))

    # ------------------------------------------------------------------ work state
    def state(self):
        return {"path": self.path.toPlainText(), "spacing": self.spacing.value(), "groups": self.groups.text(),
                "bonds": self.bonds.text(), "basis": self.basis.currentData(), "method": self.method.currentData(),
                "emin": self.emin.value(), "emax": self.emax.value(),
                "plot": self.plot.state()}

    def set_state(self, s):
        self.path.setPlainText(s.get("path", ""))
        self.plot.set_state(s.get("plot"))
        self.groups.setText(s.get("groups", ""))
        self.bonds.setText(s.get("bonds", ""))
        for w, key in ((self.basis, "basis"), (self.method, "method")):
            w.setCurrentIndex(max(0, w.findData(s.get(key))))
        for w, key in ((self.spacing, "spacing"), (self.emin, "emin"), (self.emax, "emax")):
            if key in s:
                w.setValue(float(s[key]))
