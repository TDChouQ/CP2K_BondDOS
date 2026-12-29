"""Page 5: Independent Gamma-only mode (no &KPOINTS, OT & diagonalization)."""
from __future__ import annotations

import html
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QFileDialog, QHBoxLayout, QLabel, QLineEdit, QProgressBar, QPushButton,
                               QSplitter, QTableWidgetItem, QTextBrowser, QVBoxLayout, QWidget)

from ..gamma import GammaFiles, discover_gamma_folder, parse_gamma_meta
from ..i18n import tr
from ..structure import read_structure_file
from .common import (Worker, card, combo, dspin, error_box, fit_table_columns, fmt, form, group,
                     last_dir, make_table, remember_dir, set_role, side_panel)
from .loader import DataLoader
from .theme import ACCENT, ERR, OK, WARN, summary_css

PERIODIC = ["XYZ", "XY", "XZ", "YZ", "X", "Y", "Z", "NONE"]


class GammaPage(QWidget):
    """Independent page for Gamma-only CP2K calculations without &KPOINTS."""

    open_page = Signal(int)  # 1=COHP, 2=PDOS, 3=Structure

    def __init__(self, loader: DataLoader, log, status, parent=None):
        super().__init__(parent)
        self.loader = loader
        self.session = loader.session
        self.log = log
        self.status = status
        self.worker: Worker | None = None
        self._files: GammaFiles | None = None

        intro = QLabel(
            tr("<b>适用场景</b>：不写 <code>&amp;KPOINTS</code> 的普通 Γ 点计算（包括 <b>OT</b> 与对角化，尤其大超胞）。"
            "CP2K 输入只需在 <code>&amp;DFT/&amp;PRINT</code> 中加入 <code>&amp;KS_CSR_WRITE</code>、<code>&amp;S_CSR_WRITE</code>、"
            "<code>&amp;MO</code>（对角化需加 <code>&amp;EACH / QS_SCF 0</code> + <code>ADD_LAST NUMERIC</code>）。"
            "<br><b>与 k 点流程的区别</b>：程序直接对 H、S 做广义本征值求解并自动填充分数/整数占据，之后 COHP 页、PDOS 页、"
            "结构页全部通用；因无多 k 点网格，COHP 键模式统一按 <b>PAIR</b>（A–B 全部周期镜像合计）处理。")
        )
        intro.setWordWrap(True)
        set_role(intro, "info")

        # ---------------- left controls
        self.folder_edit = QLineEdit()
        self.folder_edit.setPlaceholderText(tr("选择含 S_SPIN_1 / KS_SPIN_* / *.MOLog / .inp 的算例文件夹"))
        self.folder_edit.editingFinished.connect(self.scan_folder)
        b_browse = QPushButton(tr("选择文件夹…"))
        b_browse.clicked.connect(self.pick_folder)
        b_rescan = QPushButton(tr("重新扫描"))
        b_rescan.clicked.connect(self.scan_folder)

        self.files_table = make_table([tr("文件项"), tr("状态"), tr("识别结果")], stretch_last=True)
        self.files_table.setFixedHeight(190)
        self.files_table.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

        self.meta_lbl = QLabel(tr("请先选择 Γ 点算例文件夹。"))
        self.meta_lbl.setWordWrap(True)
        set_role(self.meta_lbl, "hint")

        self.electrons_edit = QLineEdit()
        self.electrons_edit.setPlaceholderText(tr("自动读取；缺失或需覆盖时可填如 64 或 11,9"))
        self.max_unocc = dspin(0.0, 0.0, 200.0, 1.0, 1, " eV")
        self.max_unocc.setSpecialValueText(tr("全部保留 (NAO)"))
        self.max_unocc.setToolTip(tr("0 表示保留全部 NAO 个空轨道；大于 0 时仅保留费米能以上该能量范围内的空轨道以节省内存"))
        self.periodic = combo(PERIODIC)
        self.triangle = combo([(tr("自动识别（完整或上三角）"), "FULL"), (tr("上三角 (UPPER_TRIANGULAR T)"), "UPPER")])

        self.b_run = QPushButton(tr("读取并对角化"))
        self.b_run.setObjectName("primary")
        self.b_run.clicked.connect(self.load_and_solve)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        self.progress.setVisible(False)

        fl = QVBoxLayout()
        fl.setSpacing(8)
        fl.addWidget(self.folder_edit)
        fh = QHBoxLayout()
        fh.setSpacing(8)
        fh.addWidget(b_browse, 1)
        fh.addWidget(b_rescan)
        fl.addLayout(fh)
        fl.addWidget(self.files_table)

        ol = QVBoxLayout()
        ol.setSpacing(8)
        ol.addWidget(self.meta_lbl)
        ol.addLayout(form(
            (tr("电子数覆盖"), self.electrons_edit),
            (tr("空轨道上限"), self.max_unocc),
            (tr("周期方向"), self.periodic),
            (tr("CSR 存储"), self.triangle),
        ))
        ol.addWidget(self.b_run)
        ol.addWidget(self.progress)

        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 4, 0)
        ll.setSpacing(12)
        ll.addWidget(group(tr("1 · Γ 点算例文件夹与文件检查"), fl))
        ll.addWidget(group(tr("2 · 电子数、空轨道与求解"), ol))
        ll.addStretch(1)
        scroll = side_panel(left, min_width=430, max_width=440)

        # ---------------- right summary + quick navigation
        self.summary = QTextBrowser()
        self.summary.setOpenExternalLinks(True)
        self.summary.document().setDocumentMargin(20)
        self.summary.document().setDefaultStyleSheet(summary_css())
        self.summary.setHtml(
            tr("<h3>Γ 点模式（无 k 点，含 OT 与对角化）</h3>"
            "<p>请在左侧选择算例文件夹并点击<b>「读取并对角化」</b>。读入成功后，即可使用：</p>"
            "<ul>"
            "<li><b>k 点成键 COHP</b>：以 PAIR 模式计算任意键的 COHP / COOP / COBI 并导出 LOBSTER 文件</li>"
            "<li><b>电荷与原子 PDOS</b>：计算任意原子组的 PDOS、能带中心、Mulliken/Löwdin 电荷与磁矩</li>"
            "<li><b>结构 / 选原子</b>：可视化结构并点选原子直接生成 PAIR 键或 PDOS 原子组</li>"
            "</ul>")
        )
        nav_row = QHBoxLayout()
        nav_row.setSpacing(8)
        b_go_cohp = QPushButton(tr("前往成键 COHP →"))
        b_go_cohp.clicked.connect(lambda: self.open_page.emit(1))
        b_go_pdos = QPushButton(tr("前往电荷与 PDOS →"))
        b_go_pdos.clicked.connect(lambda: self.open_page.emit(2))
        b_go_struct = QPushButton(tr("前往结构 →"))
        b_go_struct.clicked.connect(lambda: self.open_page.emit(3))
        for b in (b_go_cohp, b_go_pdos, b_go_struct):
            nav_row.addWidget(b)
        nav_row.addStretch(1)

        rl = QVBoxLayout()
        rl.setSpacing(12)
        rl.addWidget(self.summary, 1)
        rl.addLayout(nav_row)
        right = card(layout=rl, margins=(16, 12, 16, 16), spacing=10)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(scroll)
        split.addWidget(right)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)
        lay.addWidget(intro)
        lay.addWidget(split, 1)

    def pick_folder(self):
        d = QFileDialog.getExistingDirectory(self, tr("选择 Γ 点算例文件夹"), last_dir())
        if not d:
            return
        remember_dir(d)
        self.folder_edit.setText(d)
        self.scan_folder()

    def scan_folder(self):
        txt = self.folder_edit.text().strip()
        if not txt:
            return
        files = discover_gamma_folder(txt)
        self._files = files
        ks_list = ", ".join(f"Spin{s + 1}:{p.name}" for s, p in sorted(files.ks_files.items()))
        molog_detail = files.molog_file.name if files.molog_file else tr("未找到 *.MOLog")
        if files.molog_file and len(files.all_mologs) > 1:
            molog_detail += tr("（共 {0} 个，取最终文件）", len(files.all_mologs))
        rows = [
            (tr("重叠矩阵 S CSR"), files.s_file is not None, files.s_file.name if files.s_file else tr("缺失 *S_SPIN_1*.csr"), True),
            (tr("KS 矩阵 CSR"), 0 in files.ks_files, ks_list if ks_list else tr("缺失 *KS_SPIN_1*.csr"), True),
            (tr("轨道信息 MOLog"), files.molog_file is not None, molog_detail, True),
            (tr("结构文件"), files.struct_file is not None,
             files.struct_file.name if files.struct_file else (files.struct_error or tr("缺失含晶胞的结构文件")), True),
            (tr("CP2K 主输出 (.out)"), files.out_file is not None,
             files.out_file.name if files.out_file else tr("未找到（可选，无 .out 时由 .inp 或手动电子数推算）"), False),
        ]
        self.files_table.setRowCount(len(rows))
        for i, (label, ok, detail, required) in enumerate(rows):
            status_txt = tr("✔ 已识别") if ok else (tr("✘ 缺失") if required else tr("⚠ 可选"))
            color = QColor(OK) if ok else (QColor(ERR) if required else QColor(WARN))
            for j, val in enumerate((label, status_txt, detail)):
                it = QTableWidgetItem(val)
                it.setToolTip(val)
                if j == 1 or (not ok and required):
                    it.setForeground(color)
                self.files_table.setItem(i, j, it)
        fit_table_columns(self.files_table)

        # Preview electron count & spin metadata
        if files.struct_file is not None:
            try:
                _, atoms, _ = read_structure_file(files.struct_file)
                nspins_hint = 2 if 1 in files.ks_files else 1
                meta = parse_gamma_meta(files.out_file, files.struct_file, atoms, nspins_hint=nspins_hint)
                spin_str = tr("限制性 (RKS)") if meta.nspins == 1 else tr("非限制性 (UKS，多重度 {0})", meta.multiplicity)
                elec_str = f"{meta.electrons[0]:g}" if meta.nspins == 1 else f"α={meta.electrons[0]:g}, β={meta.electrons[1]:g}"
                smear_str = f" · Fermi-Dirac {meta.smear_temp_k:g} K" if meta.smear_temp_k else ""
                self.meta_lbl.setText(tr("自动识别：{0} · 电子数 {1}（{2}）{3}", spin_str, elec_str, meta.source_note, smear_str))
                set_role(self.meta_lbl, "hint")
            except Exception as e:
                self.meta_lbl.setText(f"⚠ {e}")
                set_role(self.meta_lbl, "error")
        else:
            self.meta_lbl.setText(tr("请补齐上方标红的缺失文件。"))
            set_role(self.meta_lbl, "error")

    def load_and_solve(self):
        if self.worker is not None and self.worker.isRunning():
            return
        folder = self.folder_edit.text().strip()
        if not folder:
            error_box(self, tr("缺少文件夹"), tr("请先选择 Γ 点算例文件夹"))
            return
        self.scan_folder()
        if self._files and self._files.missing_required():
            error_box(self, tr("缺少必要文件"), tr("目录缺少必要文件：\n• ") + "\n• ".join(self._files.missing_required()))
            return

        el_txt = self.electrons_edit.text().strip() or None
        max_unocc = self.max_unocc.value() if self.max_unocc.value() > 0 else None
        per = self.periodic.currentText()
        tri = self.triangle.currentData()

        def job(progress, cancel):
            self.session.load_gamma(folder, periodic=per, electrons=el_txt,
                                    max_unocc_ev=max_unocc, triangle=tri, progress=progress)
            return True

        self.worker = Worker(job)
        self.worker.progressed.connect(self._on_progress)
        self.worker.done.connect(lambda _: self._on_done(folder))
        self.worker.failed.connect(self._on_failed)
        self.worker.finished.connect(self._on_finished)
        self.b_run.setEnabled(False)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.status(tr("正在读取并对角化 Γ 点矩阵…"))
        self.worker.start()

    def _on_finished(self):
        self.b_run.setEnabled(True)
        self.progress.setVisible(False)

    def _on_progress(self, f: float, text: str):
        self.progress.setValue(int(max(0.0, min(1.0, f)) * 1000))
        self.status(text)

    def _on_done(self, folder: str):
        self.progress.setValue(1000)
        self.progress.setVisible(False)
        self.status(tr("Γ 点模式数据已读取"))
        self.show_summary()
        self.log(tr("[Γ 点模式] 已读取并对角化 {0}", folder))
        self.loader.notify_gamma_loaded(folder)

    def _on_failed(self, msg: str, tb: str):
        self.progress.setValue(0)
        self.progress.setVisible(False)
        self.status(tr("Γ 点读取失败"))
        self.log(tr("[Γ 点模式] 错误: {0}\n{1}", msg, tb))
        error_box(self, tr("Γ 点读取失败"), msg, tb)

    def show_summary(self):
        s = self.session
        info = s.summary()
        rows = [
            tr("<h3>{0} · {1} 原子"
            " <span style='color:{2};font-size:9.5pt'>[Γ 点模式（无 &amp;KPOINTS，自行对角化）]</span></h3>", html.escape(info['formula']), info['atoms'], ACCENT),
            "<table cellpadding=3>",
        ]
        gap = "—" if info["gap"] is None else f"{info['gap']:.4f} eV"
        for k, v in (
            ("AO / MO", f"{info['nao']} / {info['nmo']}"),
            (tr("自旋"), tr("限制性 (RKS)") if info["nspins"] == 1 else tr("非限制性 (UKS)")),
            (tr("哈密顿量"), info["H"]),
            (tr("电子数 Σwf"), f"{info['electrons']:.6f}"),
            (tr("VBM / CBM / 带隙"), f"{fmt(info['vbm'])} / {fmt(info['cbm'])} eV / {gap}"),
            (tr("部分占据（展宽）"), tr("是") if info["partial"] else tr("否")),
            (tr("能量零点"), f"{info['eref']:.6f} eV — {html.escape(info['eref_note'])}"),
            (tr("COHP 成键模式"), tr("PAIR（A–B 全部周期镜像合计）")),
        ):
            rows.append(f"<tr><td><b>{k}</b></td><td>{v}</td></tr>")
        rows.append(tr("</table><h4>数据一致性检查</h4><table cellpadding=3>"))
        for c in s.system.checks:
            mark = f"<span style='color:{OK}'>✔</span>" if c.ok else f"<span style='color:{ERR}'>✘</span>"
            note = "" if c.ok else f"<br><span style='color:{ERR}'>{html.escape(c.note)}</span>"
            rows.append(f"<tr><td>{mark}</td><td>{html.escape(c.name)}</td><td>{c.value:.3e}{note}</td></tr>")
        rows.append("</table>")
        for w in info["warnings"]:
            rows.append(f"<p style='color:{WARN}'>⚠ {html.escape(w)}</p>")
        self.summary.setHtml("\n".join(rows))
