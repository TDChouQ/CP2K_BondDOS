"""Page 5: Independent Gamma-only mode (no &KPOINTS, OT & diagonalization)."""
from __future__ import annotations

import html
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QFileDialog, QHBoxLayout, QLabel, QLineEdit, QProgressBar, QPushButton,
                               QScrollArea, QSplitter, QTableWidgetItem, QTextBrowser, QVBoxLayout, QWidget)

from ..gamma import GammaFiles, discover_gamma_folder, parse_gamma_meta
from ..structure import read_structure_file
from .common import Worker, combo, dspin, error_box, fmt, form, group, last_dir, make_table, remember_dir
from .loader import DataLoader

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
            "<b>适用场景</b>：不写 <code>&amp;KPOINTS</code> 的普通 Γ 点计算（包括 <b>OT</b> 与对角化，尤其大超胞）。"
            "CP2K 输入只需在 <code>&amp;DFT/&amp;PRINT</code> 中加入 <code>&amp;KS_CSR_WRITE</code>、<code>&amp;S_CSR_WRITE</code>、"
            "<code>&amp;MO</code>（对角化需加 <code>&amp;EACH / QS_SCF 0</code> + <code>ADD_LAST NUMERIC</code>）。"
            "<br><b>与 k 点流程的区别</b>：程序直接对 H、S 做广义本征值求解并自动填充分数/整数占据，之后 COHP 页、PDOS 页、"
            "结构页全部通用；因无多 k 点网格，COHP 键模式统一按 <b>PAIR</b>（A–B 全部周期镜像合计）处理。"
        )
        intro.setWordWrap(True)
        intro.setStyleSheet("color:#1f2937; background:#eef6fb; border:1px solid #bfdbfe; border-radius:6px; padding:8px;")

        # ---------------- left controls
        self.folder_edit = QLineEdit()
        self.folder_edit.setPlaceholderText("选择含 S_SPIN_1 / KS_SPIN_* / *.MOLog / .inp 的算例文件夹")
        self.folder_edit.editingFinished.connect(self.scan_folder)
        b_browse = QPushButton("选择文件夹…")
        b_browse.clicked.connect(self.pick_folder)
        b_rescan = QPushButton("重新扫描")
        b_rescan.clicked.connect(self.scan_folder)

        self.files_table = make_table(["文件项", "状态", "识别结果"], stretch_last=True)
        self.files_table.setMaximumHeight(195)

        self.meta_lbl = QLabel("请先选择 Γ 点算例文件夹。")
        self.meta_lbl.setWordWrap(True)
        self.meta_lbl.setStyleSheet("color:#4b5563;")

        self.electrons_edit = QLineEdit()
        self.electrons_edit.setPlaceholderText("自动读取；缺失或需覆盖时可填如 64 或 11,9")
        self.max_unocc = dspin(0.0, 0.0, 200.0, 1.0, 1, " eV")
        self.max_unocc.setSpecialValueText("全部保留 (NAO)")
        self.max_unocc.setToolTip("0 表示保留全部 NAO 个空轨道；大于 0 时仅保留费米能以上该能量范围内的空轨道以节省内存")
        self.periodic = combo(PERIODIC)
        self.triangle = combo([("自动识别（完整或上三角）", "FULL"), ("上三角 (UPPER_TRIANGULAR T)", "UPPER")])

        self.b_run = QPushButton("读取并对角化")
        self.b_run.setObjectName("primary")
        self.b_run.clicked.connect(self.load_and_solve)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setMaximumHeight(8)

        fl = QVBoxLayout()
        fh = QHBoxLayout()
        fh.addWidget(self.folder_edit, 1)
        fh.addWidget(b_browse)
        fh.addWidget(b_rescan)
        fl.addLayout(fh)
        fl.addWidget(self.files_table)

        ol = QVBoxLayout()
        ol.addWidget(self.meta_lbl)
        ol.addLayout(form(
            ("电子数覆盖", self.electrons_edit),
            ("空轨道上限", self.max_unocc),
            ("周期方向", self.periodic),
            ("CSR 存储", self.triangle),
        ))
        ol.addWidget(self.b_run)
        ol.addWidget(self.progress)

        left = QWidget()
        ll = QVBoxLayout(left)
        ll.addWidget(group("1 · Γ 点算例文件夹与文件检查", fl))
        ll.addWidget(group("2 · 电子数、空轨道与求解", ol))
        ll.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(left)
        scroll.setMinimumWidth(470)

        # ---------------- right summary + quick navigation
        self.summary = QTextBrowser()
        self.summary.setOpenExternalLinks(True)
        self.summary.setHtml(
            "<h3>Γ 点模式（无 k 点，含 OT 与对角化）</h3>"
            "<p>请在左侧选择算例文件夹并点击<b>「读取并对角化」</b>。读入成功后，即可使用：</p>"
            "<ul>"
            "<li><b>k 点成键 COHP</b>：以 PAIR 模式计算任意键的 COHP / COOP / COBI 并导出 LOBSTER 文件</li>"
            "<li><b>电荷与原子 PDOS</b>：计算任意原子组的 PDOS、能带中心、Mulliken/Löwdin 电荷与磁矩</li>"
            "<li><b>结构 / 选原子</b>：可视化结构并点选原子直接生成 PAIR 键或 PDOS 原子组</li>"
            "</ul>"
        )
        nav_row = QHBoxLayout()
        b_go_cohp = QPushButton("前往「k 点成键 COHP」→")
        b_go_cohp.clicked.connect(lambda: self.open_page.emit(1))
        b_go_pdos = QPushButton("前往「电荷与原子 PDOS」→")
        b_go_pdos.clicked.connect(lambda: self.open_page.emit(2))
        b_go_struct = QPushButton("前往「结构 / 选原子」→")
        b_go_struct.clicked.connect(lambda: self.open_page.emit(3))
        for b in (b_go_cohp, b_go_pdos, b_go_struct):
            nav_row.addWidget(b)
        nav_row.addStretch(1)

        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(self.summary, 1)
        rl.addLayout(nav_row)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(scroll)
        split.addWidget(right)
        split.setStretchFactor(1, 1)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(8, 8, 8, 8)
        lay.setSpacing(6)
        lay.addWidget(intro)
        lay.addWidget(split, 1)

    def pick_folder(self):
        d = QFileDialog.getExistingDirectory(self, "选择 Γ 点算例文件夹", last_dir())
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
        molog_detail = files.molog_file.name if files.molog_file else "未找到 *.MOLog"
        if files.molog_file and len(files.all_mologs) > 1:
            molog_detail += f"（共 {len(files.all_mologs)} 个，取最终文件）"
        rows = [
            ("重叠矩阵 S CSR", files.s_file is not None, files.s_file.name if files.s_file else "缺失 *S_SPIN_1*.csr", True),
            ("KS 矩阵 CSR", 0 in files.ks_files, ks_list if ks_list else "缺失 *KS_SPIN_1*.csr", True),
            ("轨道信息 MOLog", files.molog_file is not None, molog_detail, True),
            ("结构文件 (.inp/.restart/.xyz)", files.struct_file is not None,
             files.struct_file.name if files.struct_file else (files.struct_error or "缺失含晶胞的结构文件"), True),
            ("CP2K 主输出 (.out)", files.out_file is not None,
             files.out_file.name if files.out_file else "未找到（可选，无 .out 时由 .inp 或手动电子数推算）", False),
        ]
        self.files_table.setRowCount(len(rows))
        for i, (label, ok, detail, required) in enumerate(rows):
            status_txt = "✔ 已识别" if ok else ("✘ 缺失" if required else "⚠ 可选")
            color = QColor("#1a7f37") if ok else (QColor("#c0392b") if required else QColor("#b35900"))
            for j, val in enumerate((label, status_txt, detail)):
                it = QTableWidgetItem(val)
                if j == 1 or (not ok and required):
                    it.setForeground(color)
                self.files_table.setItem(i, j, it)

        # Preview electron count & spin metadata
        if files.struct_file is not None:
            try:
                _, atoms, _ = read_structure_file(files.struct_file)
                nspins_hint = 2 if 1 in files.ks_files else 1
                meta = parse_gamma_meta(files.out_file, files.struct_file, atoms, nspins_hint=nspins_hint)
                spin_str = "限制性 (RKS)" if meta.nspins == 1 else f"非限制性 (UKS，多重度 {meta.multiplicity})"
                elec_str = f"{meta.electrons[0]:g}" if meta.nspins == 1 else f"α={meta.electrons[0]:g}, β={meta.electrons[1]:g}"
                smear_str = f" · Fermi-Dirac {meta.smear_temp_k:g} K" if meta.smear_temp_k else ""
                self.meta_lbl.setText(f"自动识别：{spin_str} · 电子数 {elec_str}（{meta.source_note}）{smear_str}")
                self.meta_lbl.setStyleSheet("color:#1f2937;")
            except Exception as e:
                self.meta_lbl.setText(f"⚠ {e}")
                self.meta_lbl.setStyleSheet("color:#c0392b;")
        else:
            self.meta_lbl.setText("请补齐上方标红的缺失文件。")
            self.meta_lbl.setStyleSheet("color:#c0392b;")

    def load_and_solve(self):
        if self.worker is not None and self.worker.isRunning():
            return
        folder = self.folder_edit.text().strip()
        if not folder:
            error_box(self, "缺少文件夹", "请先选择 Γ 点算例文件夹")
            return
        self.scan_folder()
        if self._files and self._files.missing_required():
            error_box(self, "缺少必要文件", "目录缺少必要文件：\n• " + "\n• ".join(self._files.missing_required()))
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
        self.worker.finished.connect(lambda: self.b_run.setEnabled(True))
        self.b_run.setEnabled(False)
        self.status("正在读取并对角化 Γ 点矩阵…")
        self.worker.start()

    def _on_progress(self, f: float, text: str):
        self.progress.setValue(int(max(0.0, min(1.0, f)) * 1000))
        self.status(text)

    def _on_done(self, folder: str):
        self.progress.setValue(1000)
        self.status("Γ 点模式数据已读取")
        self.show_summary()
        self.log(f"[Γ 点模式] 已读取并对角化 {folder}")
        self.loader.notify_gamma_loaded(folder)

    def _on_failed(self, msg: str, tb: str):
        self.progress.setValue(0)
        self.status("Γ 点读取失败")
        self.log(f"[Γ 点模式] 错误: {msg}\n{tb}")
        error_box(self, "Γ 点读取失败", msg, tb)

    def show_summary(self):
        s = self.session
        info = s.summary()
        rows = [
            f"<h3>{html.escape(info['formula'])} · {info['atoms']} 原子"
            " <span style='color:#0f766e;font-size:10pt'>[Γ 点模式（无 &amp;KPOINTS，自行对角化）]</span></h3>",
            "<table cellpadding=3>",
        ]
        gap = "—" if info["gap"] is None else f"{info['gap']:.4f} eV"
        for k, v in (
            ("AO / MO", f"{info['nao']} / {info['nmo']}"),
            ("自旋", "限制性 (RKS)" if info["nspins"] == 1 else "非限制性 (UKS)"),
            ("哈密顿量", info["H"]),
            ("电子数 Σwf", f"{info['electrons']:.6f}"),
            ("VBM / CBM / 带隙", f"{fmt(info['vbm'])} / {fmt(info['cbm'])} eV / {gap}"),
            ("部分占据（展宽）", "是" if info["partial"] else "否"),
            ("能量零点", f"{info['eref']:.6f} eV — {html.escape(info['eref_note'])}"),
            ("COHP 成键模式", "PAIR（A–B 全部周期镜像合计）"),
        ):
            rows.append(f"<tr><td><b>{k}</b></td><td>{v}</td></tr>")
        rows.append("</table><h4>数据一致性检查</h4><table cellpadding=3>")
        for c in s.system.checks:
            mark = "<span style='color:#1a7f37'>✔</span>" if c.ok else "<span style='color:#c0392b'>✘</span>"
            note = "" if c.ok else f"<br><span style='color:#c0392b'>{html.escape(c.note)}</span>"
            rows.append(f"<tr><td>{mark}</td><td>{html.escape(c.name)}</td><td>{c.value:.3e}{note}</td></tr>")
        rows.append("</table>")
        for w in info["warnings"]:
            rows.append(f"<p style='color:#b35900'>⚠ {html.escape(w)}</p>")
        self.summary.setHtml("\n".join(rows))
