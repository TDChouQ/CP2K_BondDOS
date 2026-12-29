"""Shared .mokp / KS data loader and synchronized top LoaderBar widget."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtWidgets import QFileDialog, QFrame, QHBoxLayout, QLabel, QLineEdit, QProgressBar, QPushButton, QVBoxLayout

from ..i18n import tr
from ..mokp import find_ks_sets
from .common import Worker, error_box, last_dir, remember_dir, set_role


class DataLoader(QObject):
    """Shared controller that loads .mokp (and optional KS CSR) into BondSession for all pages."""

    paths_changed = Signal(str, str)
    busy_changed = Signal(bool, str)
    progressed = Signal(float, str)
    loaded = Signal()
    failed = Signal(str, str)
    gamma_mode_changed = Signal(str)

    def __init__(self, session, log, status, parent=None):
        super().__init__(parent)
        self.session = session
        self.log = log
        self.status = status
        self.mokp_path = ""
        self.ks_dir = ""
        self.worker: Worker | None = None

    def set_paths(self, mokp: str, ks_dir: str):
        m = str(mokp).strip()
        k = str(ks_dir).strip()
        if m != self.mokp_path or k != self.ks_dir:
            self.mokp_path = m
            self.ks_dir = k
            self.paths_changed.emit(m, k)

    def is_busy(self) -> bool:
        return self.worker is not None and self.worker.isRunning()

    def wait_idle(self, timeout_ms: int = 60000) -> bool:
        if self.worker is not None and self.worker.isRunning():
            return self.worker.wait(timeout_ms)
        return True

    def load(self, mokp: str, ks_dir: str = "", ks_set=None, triangle: str = "FULL",
             periodic: str = "XYZ", electrons: float | None = None,
             before_load=None, parent=None) -> bool:
        if self.is_busy():
            return False
        m = str(mokp).strip()
        k = str(ks_dir).strip()
        if not m or not Path(m).is_file():
            error_box(parent, tr("缺少文件"), tr("请选择有效的 MO_KP (.mokp) 文件"))
            return False
        if before_load is not None:
            try:
                before_load()
            except Exception as e:
                error_box(parent, tr("设置有误"), str(e))
                return False

        self.set_paths(m, k)
        ks_arg = k if (k and ks_set is not False) else None
        kset_arg = ks_set if isinstance(ks_set, str) else None

        def job(progress, cancel):
            self.session.load(m, ks_arg, kset_arg, triangle, periodic, electrons, progress)
            return True

        self.worker = Worker(job)
        self.worker.progressed.connect(self._on_progress)
        self.worker.done.connect(self._on_done)
        self.worker.failed.connect(lambda msg, tb: self._on_failed(msg, tb, parent))
        self.worker.finished.connect(self._on_finished)
        self.busy_changed.emit(True, tr("正在读取 MO_KP / KS 文件…"))
        self.status(tr("正在读取 MO_KP 文件…"))
        self.worker.start()
        return True

    def _on_progress(self, f: float, text: str):
        self.progressed.emit(f, text)
        self.status(text)

    def notify_gamma_loaded(self, folder: str):
        """Notify all pages that Gamma-only data is now active in the shared BondSession."""
        self.gamma_mode_changed.emit(str(folder))
        self.loaded.emit()

    def _on_done(self, _):
        self.progressed.emit(1.0, tr("数据已读取"))
        self.status(tr("数据已读取"))
        self.log(tr("[读取] 已读取 {0}", self.mokp_path) + (tr("（KS: {0}）", self.ks_dir) if self.ks_dir else tr("（未指定 KS 文件夹）")))
        self.gamma_mode_changed.emit("")
        self.loaded.emit()

    def _on_failed(self, msg: str, tb: str, parent):
        self.progressed.emit(0.0, tr("出错"))
        self.status(tr("读取失败"))
        self.log(tr("[读取] 错误: {0}\n{1}", msg, tb))
        self.failed.emit(msg, tb)
        error_box(parent, tr("读取失败"), msg, tb)

    def _on_finished(self):
        self.busy_changed.emit(False, "")


class LoaderBar(QFrame):
    """Synchronized compact card bar for picking and loading .mokp (and optional KS folder)."""

    def __init__(self, loader: DataLoader, auto_detect_ks: bool = False,
                 options_provider=None, parent=None):
        super().__init__(parent)
        self.setObjectName("card")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self.loader = loader
        self.auto_detect_ks = auto_detect_ks
        self.options_provider = options_provider
        self._syncing = False

        self.mokp = QLineEdit()
        self.mokp.setPlaceholderText(tr("选择 cohp_mo-1_0.mokp"))
        self.mokp.editingFinished.connect(self._push_paths)
        b_mokp = QPushButton(tr("浏览…"))
        b_mokp.clicked.connect(self.pick_mokp)

        self.ksdir = QLineEdit()
        self.ksdir.setPlaceholderText(tr("KS 文件夹（可选：只做 PDOS / 电荷 / 结构可留空）"))
        self.ksdir.editingFinished.connect(self._push_paths)
        b_ks = QPushButton(tr("浏览…"))
        b_ks.clicked.connect(self.pick_ksdir)

        self.b_load = QPushButton(tr("读取并检查") if auto_detect_ks else tr("读取"))
        self.b_load.setObjectName("primary")
        self.b_load.clicked.connect(self.trigger_load)

        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        self.progress.setVisible(False)

        self.gamma_banner = QLabel("")
        set_role(self.gamma_banner, "info")
        self.gamma_banner.setVisible(False)

        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        row.addWidget(QLabel("MO_KP"))
        row.addWidget(self.mokp, 3)
        row.addWidget(b_mokp)
        row.addSpacing(4)
        row.addWidget(QLabel(tr("KS 文件夹")))
        row.addWidget(self.ksdir, 2)
        row.addWidget(b_ks)
        row.addWidget(self.b_load)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 10, 14, 10)
        lay.setSpacing(6)
        lay.addLayout(row)
        lay.addWidget(self.progress)
        lay.addWidget(self.gamma_banner)

        self.loader.paths_changed.connect(self._on_paths_changed)
        self.loader.busy_changed.connect(self._on_busy_changed)
        self.loader.progressed.connect(self._on_progressed)
        self.loader.gamma_mode_changed.connect(self._on_gamma_mode_changed)
        self._on_paths_changed(self.loader.mokp_path, self.loader.ks_dir)

    def _on_gamma_mode_changed(self, folder: str):
        if folder:
            name = Path(folder).name or folder
            self.gamma_banner.setText(tr("当前为 Γ 点模式数据（来自 {0} 文件夹）；在此读取 .mokp 可切回原 k 点流程", name))
            self.gamma_banner.setVisible(True)
        else:
            self.gamma_banner.setVisible(False)

    def _push_paths(self):
        if self._syncing:
            return
        self.loader.set_paths(self.mokp.text(), self.ksdir.text())

    def _on_paths_changed(self, mokp: str, ks_dir: str):
        self._syncing = True
        try:
            if self.mokp.text() != mokp:
                self.mokp.setText(mokp)
            if self.ksdir.text() != ks_dir:
                self.ksdir.setText(ks_dir)
        finally:
            self._syncing = False

    def _on_busy_changed(self, busy: bool, _text: str):
        self.b_load.setEnabled(not busy)
        self.progress.setVisible(bool(busy))
        if busy:
            self.progress.setValue(0)

    def _on_progressed(self, f: float, _text: str):
        self.progress.setValue(int(max(0.0, min(1.0, f)) * 1000))

    def pick_mokp(self):
        p, _ = QFileDialog.getOpenFileName(self, tr("选择 MO_KP 文件"), last_dir(), tr("MO_KP (*.mokp);;所有文件 (*)"))
        if not p:
            return
        remember_dir(p)
        ks = self.ksdir.text().strip()
        if self.auto_detect_ks and not ks:
            parent_dir = str(Path(p).parent)
            if find_ks_sets(parent_dir):
                ks = parent_dir
        self.loader.set_paths(p, ks)

    def pick_ksdir(self):
        d = QFileDialog.getExistingDirectory(self, tr("选择 KS CSR 文件夹"), last_dir())
        if not d:
            return
        remember_dir(d)
        self.loader.set_paths(self.mokp.text(), d)

    def trigger_load(self):
        self._push_paths()
        opts = self.options_provider() if self.options_provider is not None else {}
        self.loader.load(
            self.mokp.text(),
            self.ksdir.text(),
            ks_set=opts.get("ks_set"),
            triangle=opts.get("triangle", "FULL"),
            periodic=opts.get("periodic", "XYZ"),
            electrons=opts.get("electrons"),
            before_load=opts.get("before_load"),
            parent=self.window(),
        )
