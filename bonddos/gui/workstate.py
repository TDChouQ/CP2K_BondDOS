"""Open folders and files from anywhere (drop, recent list) and save / restore the state of the work."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtWidgets import QFileDialog

from .. import __version__
from ..i18n import N_, tr
from . import common

FILTER = N_("BondDOS 工作文件 (*.bonddos.json);;所有文件 (*)")
MAX_RECENT = 10


def recent():
    """Recently opened folders and files that still exist, newest first."""
    try:
        items = json.loads(common.settings().value("recent", "[]") or "[]")
    except (TypeError, ValueError):
        items = []
    return [p for p in items if isinstance(p, str) and Path(p).exists()]


def add_recent(path):
    p = str(Path(path))
    common.settings().setValue("recent", json.dumps(([p] + [x for x in recent() if x != p])[:MAX_RECENT], ensure_ascii=False))


class WorkState:
    """Actions of the main window; ``w`` is the MainWindow."""

    def __init__(self, w):
        self.w = w

    # ------------------------------------------------------------------ open
    def open_paths(self, paths):
        """Files and folders dropped onto the window: several calculations go to the comparison page."""
        paths = [Path(p) for p in paths]
        folders = [p for p in paths if p.is_dir() or p.suffix.lower() == ".mokp"]
        if len(folders) > 1:
            self.w.compare.add_paths(folders)
            self.w.show_page(self.w.compare)
            return True
        dos = [p for p in paths if p.suffix.lower() in (".dos", ".pdos")]
        if dos:
            self.w.dos._add([str(p) for p in dos])
            self.w.show_page(self.w.dos)
            return True
        return any([self.open_path(p) for p in paths[:1]])

    def open_path(self, path):
        from ..api import CLIError, is_config_file, resolve_input
        p, w = Path(path), self.w
        if p.is_file() and p.name.lower().endswith(".json"):
            return self.load(p)
        if p.is_file() and is_config_file(p):
            w.cohp.load_config(p)
            w.show_page(w.cohp)
            return True
        try:
            r = resolve_input(p, allow_dos_only=True)
        except CLIError as e:
            common.error_box(w, tr("打不开"), e.message + (f"\n\n{e.hint}" if e.hint else ""))
            return False
        common.remember_dir(p)
        if r.mode == "dos_only":
            files = [p] if p.is_file() else r.scanned["dos"] + r.scanned["pdos"]
            w.dos._add([str(f) for f in files])
            w.show_page(w.dos)
        elif r.mode == "gamma":
            w.gamma.folder_edit.setText(str(r.folder))
            w.show_page(w.gamma)
            w.gamma.load_and_solve()
        else:
            w.loader.set_paths(str(r.mokp), str(r.ks_dir) if r.ks_dir else "")
            if w.stack.currentWidget() not in (w.cohp, w.pop, w.structure, w.bands):
                w.show_page(w.cohp)
            w.cohp.load()
        return True

    def pick_folder(self):
        d = QFileDialog.getExistingDirectory(self.w, tr("打开算例文件夹"), common.last_dir())
        if d:
            self.open_path(d)

    # ------------------------------------------------------------------ state of the work
    def state(self):
        w = self.w
        s = w.session
        gamma = bool(s.system is not None and getattr(s.system, "is_gamma_only", False))
        return {"program": "CP2K BondDOS", "version": __version__, "kind": "work state",
                "page": w.stack.currentIndex(),
                "data": {"mode": "gamma", "folder": str(s.inputs.get("gamma_dir", ""))} if gamma else
                        {"mode": "kpoint", "mokp": w.loader.mokp_path, "ks_dir": w.loader.ks_dir},
                "loaded": s.system is not None, "computed": bool(s.results),
                "dos_files": list(dict.fromkeys(d.path for d in w.dos.project.data)),
                "cohp": w.cohp.state(), "bands": w.bands.state(), "compare": w.compare.state()}

    def save(self):
        p, _ = QFileDialog.getSaveFileName(self.w, tr("保存工作状态"), str(Path(common.last_dir()) / "work.bonddos.json"), tr(FILTER))
        if not p:
            return
        try:
            Path(p).write_text(json.dumps(self.state(), ensure_ascii=False, indent=1), encoding="utf-8")
        except OSError as e:
            common.error_box(self.w, tr("保存失败"), str(e))
            return
        add_recent(p)
        self.w.log(tr("[工作状态] 已保存 {0}", p))
        self.w.status(tr("工作状态已保存（只记录文件位置和设置，不含计算结果）"))

    def pick_state(self):
        p, _ = QFileDialog.getOpenFileName(self.w, tr("打开工作状态"), common.last_dir(), tr(FILTER))
        if p:
            self.load(p)

    def load(self, path):
        w = self.w
        try:
            s = json.loads(Path(path).read_text(encoding="utf-8-sig"))
            if s.get("kind") != "work state":
                raise ValueError(tr("不是 BondDOS 的工作文件"))
        except (OSError, ValueError, AttributeError) as e:
            common.error_box(w, tr("打不开工作文件"), str(e))
            return False
        if not self.restore(s):
            return False
        add_recent(path)
        w.log(tr("[工作状态] 已打开 {0}", path))
        return True

    def restore(self, s):
        """Restore the settings, read the data again and repeat the calculation if there was one."""
        w = self.w
        try:
            d = s["data"]
            files = [f for f in s.get("dos_files", []) if Path(f).is_file()]
            if files:
                w.dos._add(files)
            w.cohp.set_state(s["cohp"])
            w.compare.set_state(s["compare"])
            w.bands.set_state(s.get("bands", {}))
        except (ValueError, KeyError, TypeError, AttributeError) as e:
            common.error_box(w, tr("打不开工作文件"), str(e))
            return False
        src = Path(d.get("folder") if d.get("mode") == "gamma" else d.get("mokp") or "")
        if s.get("loaded") and not src.exists():
            common.error_box(w, tr("找不到数据"), tr("工作文件记录的数据不在原来的位置：\n{0}\n设置已恢复，请重新选择数据。", src))
        elif s.get("loaded"):
            w.cohp.run_after_load = bool(s.get("computed"))
            if d["mode"] == "gamma":
                w.gamma.folder_edit.setText(str(src))
                w.gamma.load_and_solve()
            else:
                w.loader.set_paths(d["mokp"], d.get("ks_dir", ""))
                if s["cohp"].get("ks_set"):
                    w.cohp.ksset.setCurrentIndex(max(0, w.cohp.ksset.findData(s["cohp"]["ks_set"])))
                w.cohp.load()
        w.nav.setCurrentRow(min(int(s.get("page", 0)), w.stack.count() - 1))
        return True
