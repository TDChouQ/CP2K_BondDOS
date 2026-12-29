"""Page: the same bonds in several calculations."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QFileDialog, QHBoxLayout, QLabel, QLineEdit, QProgressBar,
                               QPushButton, QSplitter, QTableWidgetItem, QTabWidget, QTextBrowser, QVBoxLayout, QWidget)

from ..i18n import N_, tr
from ..session import SessionSettings
from .cohp_page import BASES, GAUGES, PERIODIC
from .common import (PlotPanel, Worker, card, combo, dspin, error_box, fit_table_columns, fmt, form, group, last_dir,
                     make_flat, make_table, plot_table_splitter, remember_dir, set_role, set_row, side_panel)

QUANTITIES = [("−ICOHP", "minus_icohp"), ("ICOBI", "icobi"), ("ICOOP", "icoop"), (N_("键长"), "length")]


class ComparePage(QWidget):
    def __init__(self, log, status, parent=None):
        super().__init__(parent)
        self.log, self.status = log, status
        self.worker = None
        self.comparison = None

        self.cases = make_table([tr("名称（可双击修改）"), tr("文件夹")])
        self.cases.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked)
        self.cases.setMinimumHeight(170)
        b_add = QPushButton(tr("添加算例文件夹…"))
        b_add.clicked.connect(self.pick)
        b_del = QPushButton(tr("移除所选"))
        b_del.clicked.connect(self.remove_selected)
        b_clear = make_flat(QPushButton(tr("清空")))
        b_clear.clicked.connect(lambda: self.cases.setRowCount(0))
        cl = QVBoxLayout()
        cl.setSpacing(8)
        h = QHBoxLayout()
        h.addWidget(b_add, 1)
        h.addWidget(b_del)
        h.addWidget(b_clear)
        cl.addLayout(h)
        cl.addWidget(self.cases)
        hint = QLabel(tr("可以把多个算例文件夹一起拖进窗口。差值以第一个算例为准；所有算例用同一套分析设置和同一键长范围。"))
        hint.setWordWrap(True)
        set_role(hint, "hint")
        cl.addWidget(hint)

        self.basis = combo(BASES)
        self.gauge = combo(GAUGES)
        self.basis.currentIndexChanged.connect(
            lambda: self.gauge.setEnabled(self.basis.currentData() in ("auto", "ao")))
        self.periodic = combo(PERIODIC)
        self.auto = QCheckBox(tr("键长范围按第一个算例自动决定"))
        self.auto.setChecked(True)
        self.dmin = dspin(1.0, 0, 20, 0.1, 2, " Å")
        self.dmax = dspin(3.0, 0, 20, 0.1, 2, " Å")
        for w in (self.dmin, self.dmax):
            w.setEnabled(False)
            self.auto.toggled.connect(w.setDisabled)
        self.el_a = QLineEdit()
        self.el_a.setPlaceholderText(tr("元素A（可空）"))
        self.el_b = QLineEdit()
        self.el_b.setPlaceholderText(tr("元素B（可空）"))
        self.bin = dspin(0.05, 0.001, 1, 0.01, 3, " Å")
        self.bin.setToolTip(tr("键长相差不超过这个值的键归为一组"))
        sl = QVBoxLayout()
        sl.addWidget(self.auto)
        sl.addLayout(form((tr("键长"), [self.dmin, "~", self.dmax]), (tr("元素"), [self.el_a, "–", self.el_b]), (tr("分组间隔"), self.bin),
                          (tr("COHP 表象"), self.basis), (tr("AO-COHP 规范"), self.gauge), (tr("周期方向"), self.periodic)))
        self.b_run = QPushButton(tr("开始比较"))
        self.b_run.setObjectName("primary")
        self.b_run.clicked.connect(self.run)
        self.b_csv = QPushButton(tr("导出表格…"))
        self.b_csv.clicked.connect(self.export_csv)
        self.b_csv.setEnabled(False)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        self.progress.setVisible(False)
        h = QHBoxLayout()
        h.addWidget(self.b_run, 1)
        h.addWidget(self.b_csv)
        sl.addLayout(h)
        sl.addWidget(self.progress)

        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 4, 0)
        ll.setSpacing(12)
        ll.addWidget(group(tr("1 · 算例"), cl))
        ll.addWidget(group(tr("2 · 分析设置"), sl))
        ll.addStretch(1)

        self.plot = PlotPanel(hint=tr("添加两个或更多算例，点“开始比较”"))
        self.plot.redraw_cb = self.redraw
        for w in (self.plot.fill, self.plot.vertical, self.plot.ef_line):      # for curves only
            w.setVisible(False)
        self.quantity = combo(QUANTITIES)
        self.quantity.setMinimumWidth(120)
        self.quantity.currentIndexChanged.connect(self.redraw)
        head = QHBoxLayout()
        head.addWidget(QLabel(tr("绘制")))
        head.addWidget(self.quantity)
        head.addStretch(1)
        self.plot.set_header(head)
        self.table = make_table([tr("元素对"), tr("算例"), tr("键数"), tr("平均键长 (Å)"), "−ICOHP (eV)", "ICOBI", "Δ−ICOHP", "ΔICOBI"],
                                stretch_last=False)
        for col in (4, 6):
            self.table.horizontalHeaderItem(col).setToolTip(tr("A→B 与 B→A 两个方向之和，等于 LOBSTER 定义的 2 倍"))
        self.notes = QTextBrowser()
        self.notes.document().setDocumentMargin(12)
        self.tabs = QTabWidget()
        self.tabs.addTab(self.table, tr("比较表"))
        self.tabs.addTab(self.notes, tr("设置差异与提示"))
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(side_panel(left, min_width=360, max_width=400))
        split.addWidget(plot_table_splitter(self.plot, card(layout=self.tabs, margins=(12, 6, 12, 12), spacing=0)))
        split.setStretchFactor(1, 1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(split)

    # ------------------------------------------------------------------ list of calculations
    def paths(self):
        return [self.cases.item(i, 1).text() for i in range(self.cases.rowCount())]

    def labels(self):
        return [self.cases.item(i, 0).text().strip() for i in range(self.cases.rowCount())]

    def add_paths(self, paths, labels=None):
        for i, p in enumerate(paths):
            p = str(Path(p))
            if p in self.paths():
                continue
            q = Path(p)
            lab = labels[i] if labels else (q.name if q.is_dir() else q.parent.name)
            if lab in self.labels():
                lab = f"{q.parent.name}/{lab}"
            r = self.cases.rowCount()
            self.cases.insertRow(r)
            self.cases.setItem(r, 0, QTableWidgetItem(lab))
            it = QTableWidgetItem(p)
            it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
            it.setToolTip(p)
            self.cases.setItem(r, 1, it)
        fit_table_columns(self.cases)

    def pick(self):
        d = QFileDialog.getExistingDirectory(self, tr("选择算例文件夹"), last_dir())
        if d:
            remember_dir(str(Path(d).parent))
            self.add_paths([d])

    def remove_selected(self):
        for r in sorted({i.row() for i in self.cases.selectedIndexes()}, reverse=True):
            self.cases.removeRow(r)

    # ------------------------------------------------------------------ run
    def run(self):
        if self.worker is not None and self.worker.isRunning():
            return
        paths, labels = self.paths(), self.labels()
        if len(paths) < 2:
            error_box(self, tr("算例太少"), tr("请至少添加两个算例文件夹"))
            return
        if not self.auto.isChecked() and self.dmax.value() <= self.dmin.value():
            error_box(self, tr("设置有误"), tr("键长上限必须大于下限"))
            return
        lo, hi = (None, None) if self.auto.isChecked() else (self.dmin.value(), self.dmax.value())
        els = [w.text().strip() for w in (self.el_a, self.el_b) if w.text().strip()] or None
        basis, gauge = self.basis.currentData(), self.gauge.currentData()
        per, width = self.periodic.currentText(), self.bin.value()

        def job(progress, cancel):
            from ..compare import compare_paths
            from ..minimal import MinimalBasisError

            def compare(b):
                return compare_paths(paths, labels, lo, hi, els, SessionSettings(basis=b, cohp_gauge=gauge), per, width, progress)
            if basis != "auto":
                return compare(basis)
            try:
                return compare("minimal")
            except MinimalBasisError as e:                      # every case has to use the same representation
                cmp = compare("ao")
                cmp.warnings.append(tr("不能用最小基组（{0}），已改用直接 AO", e))
                return cmp
        self.worker = Worker(job)
        self.worker.progressed.connect(lambda f, t: (self.progress.setValue(int(f * 1000)), self.status(t)))
        self.worker.done.connect(self._done)
        self.worker.failed.connect(self._failed)
        self.worker.finished.connect(lambda: (self.b_run.setEnabled(True), self.progress.setVisible(False)))
        self.b_run.setEnabled(False)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.status(tr("正在比较算例…"))
        self.worker.start()

    def _failed(self, msg, tb):
        self.status(tr("出错"))
        self.log(tr("[比较] 错误: {0}\n{1}", msg, tb))
        error_box(self, tr("比较失败"), msg, tb)

    def _done(self, cmp):
        self.comparison = cmp
        self.b_csv.setEnabled(True)
        c0 = cmp.cases[0]
        self.dmin.setValue(c0.dmin)
        self.dmax.setValue(c0.dmax)
        rows = [(row, c) for row in cmp.rows for c in row.cases if c.n_bonds]
        self.table.setRowCount(len(rows))
        for i, (row, c) in enumerate(rows):
            d = c.diff
            set_row(self.table, i, [row.pair, c.label, c.n_bonds, fmt(c.length.mean), fmt(c.minus_icohp.mean),
                                    fmt(c.icobi.mean), fmt(d.get("minus_icohp")), fmt(d.get("icobi"))], align_right_from=2)
        fit_table_columns(self.table)
        lines = [tr("键长范围 {0:g}–{1:g} Å。", c0.dmin, c0.dmax)]
        lines += [f"⚠ {w}" for w in cmp.warnings] or [tr("各算例的计算设置没有发现差别。")]
        lines += [tr("{0}：{1}", c.label, n) for c in cmp.cases for n in c.notes]
        self.notes.setPlainText("\n\n".join(lines))
        self.tabs.setTabText(1, tr("设置差异与提示（{0}）", len(cmp.warnings)) if cmp.warnings else tr("设置差异与提示"))
        self.log(tr("[比较] 完成：{0} 个算例，{1} 组键", len(cmp.cases), len(cmp.rows)))
        for w in cmp.warnings:
            self.log(tr("[比较] 提示: {0}", w))
        self.status(tr("完成：{0} 个算例", len(cmp.cases)) + (tr("，设置有 {0} 处差异，见下方提示", len(cmp.warnings)) if cmp.warnings else ""))
        self.redraw()

    def redraw(self):
        fig = self.plot.figure
        fig.clear()
        if self.comparison is not None and self.comparison.rows:
            st = self.plot.style()
            self.comparison.draw(fig, self.quantity.currentData(), st)
        self.plot.draw()

    def export_csv(self):
        p, _ = QFileDialog.getSaveFileName(self, tr("导出比较表"), str(Path(last_dir()) / "compare.csv"), "CSV (*.csv)")
        if p and self.comparison is not None:
            remember_dir(p)
            try:
                self.comparison.write_table(p)
                self.log(tr("[比较] 已导出 {0}", p))
            except OSError as e:
                error_box(self, tr("保存失败"), str(e))

    # ------------------------------------------------------------------ work state
    def state(self):
        return {"paths": self.paths(), "labels": self.labels(), "basis": self.basis.currentData(),
                "gauge": self.gauge.currentData(), "periodic": self.periodic.currentText(), "auto": self.auto.isChecked(),
                "dmin": self.dmin.value(), "dmax": self.dmax.value(), "el_a": self.el_a.text(), "el_b": self.el_b.text(),
                "bin": self.bin.value(), "quantity": self.quantity.currentData(), "plot": self.plot.state()}

    def set_state(self, s):
        self.cases.setRowCount(0)
        self.add_paths(s.get("paths", []), s.get("labels"))
        for w, key in ((self.basis, "basis"), (self.gauge, "gauge")):
            w.setCurrentIndex(max(0, w.findData(s.get(key))))
        self.periodic.setCurrentText(s.get("periodic", "XYZ"))
        self.quantity.setCurrentIndex(max(0, self.quantity.findData(s.get("quantity"))))
        self.plot.set_state(s.get("plot"))
        self.auto.setChecked(bool(s.get("auto", True)))
        for w, key in ((self.dmin, "dmin"), (self.dmax, "dmax"), (self.bin, "bin")):
            if key in s:
                w.setValue(float(s[key]))
        self.el_a.setText(s.get("el_a", ""))
        self.el_b.setText(s.get("el_b", ""))
