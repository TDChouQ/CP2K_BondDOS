"""Interface language: the English table is complete, and nothing Chinese is left in English output."""
import ast
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from bonddos import APP_TITLE, cli, i18n

ROOT = Path(__file__).resolve().parents[1]
CJK = re.compile(r"[\u3000-\u303f\u4e00-\u9fff\uff00-\uffef]")
MNO = ROOT / "tests" / "fixtures" / "real_cp2k_2026.2" / "MnO_fm_uks_3x3x3_smear"
# Chinese that is meant to stay: separators accepted in input, and the paragraph written in both languages
INPUT_SEPARATORS = {"，", "；", "：", " 和 ", r"[;；\n]+", r"[\s,;，]+", r"[,\s;，]+"}
BILINGUAL = {("summary_text.py", "method_text"), ("summary_text.py", "_ask"), ("splash.py", "render_static_splash")}


@pytest.fixture
def english():
    i18n.set_language("en")
    yield
    i18n.set_language("zh")


def source_texts():
    """(texts given to tr / N_ / said, Chinese literals given to none of them)"""
    marked, bare = set(), []
    for p in sorted((ROOT / "bonddos").rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"))
        skip = set()
        for n in ast.walk(tree):
            if isinstance(n, (ast.Module, ast.ClassDef, ast.FunctionDef)):
                if n.body and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant):
                    skip.add(n.body[0].value)
                if (p.name, getattr(n, "name", "")) in BILINGUAL:
                    skip.update(ast.walk(n))
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("tr", "N_", "said"):
                a = n.args[1 if n.func.id == "said" else 0]
                if isinstance(a, ast.Constant):
                    marked.add(a.value)
                    skip.add(a)
        for n in ast.walk(tree):
            if isinstance(n, ast.Constant) and isinstance(n.value, str) and n not in skip and CJK.search(n.value) \
                    and n.value not in INPUT_SEPARATORS | {APP_TITLE, "中文", "把界面换成中文"}:
                bare.append(f"{p.name}:{n.lineno}: {n.value[:40]}")
    return {t for t in marked if CJK.search(t)} | {APP_TITLE}, bare


def test_every_text_has_an_english_version():
    marked, bare = source_texts()
    assert bare == []
    table = i18n.table()
    assert set(table) == marked
    fields = lambda s: sorted(re.findall(r"\{\d[^{}]*\}", s))      # noqa: E731
    for zh, en in table.items():
        assert en and not CJK.search(en), en
        assert fields(zh) == fields(en), zh
        assert " & " not in en, en                                   # Qt would turn it into a shortcut mark


def test_tr_and_said():
    zh = "体系中未找到 {0} 元素的 d 轨道"
    assert i18n.tr(zh, "Al") == "体系中未找到 Al 元素的 d 轨道" and i18n.said(i18n.tr(zh, "Al"), zh)
    i18n.set_language("en_US")
    try:
        t = i18n.tr(zh, "Al")
        assert i18n.language() == "en" and "Al" in t and not CJK.search(t)
        assert i18n.said("x " + t, zh) and not i18n.said("something else", zh)
        assert i18n.tr_all({"a": [i18n.N_("成功")]}) == {"a": ["Success"]}
        with pytest.raises(ValueError):
            i18n.set_language("fr")
    finally:
        i18n.set_language("zh")


@pytest.mark.parametrize("args", [
    ["describe"], ["inspect", str(MNO), "--json"], ["bonds", str(MNO), "--dmax", "2.4"], ["charges", str(MNO)],
    ["cohp", str(MNO), "--auto", "2.0", "2.4", "--basis", "minimal", "--out", "OUT"], ["env", str(MNO)],
    ["cohp", str(MNO), "--auto", "2.0", "2.4", "--gauge", "raw", "--no-files", "--json"],
    ["compare", str(MNO), str(MNO.parent / "graphene_3x3x1_smear")], ["template", "--gamma"],
    ["cohp", str(MNO), "--auto", "9", "2", "--json"], ["inspect", "no_such_folder"]])
def test_command_line_in_english(args, tmp_path, capsys):
    args = [str(tmp_path / "out") if a == "OUT" else a for a in args]
    cli.main(args[:1] + ["--lang", "en"] + args[1:])
    res = capsys.readouterr()
    assert not CJK.search(res.out + res.err), CJK.search(res.out + res.err)
    assert len(res.out + res.err) > 20 and i18n.language() == "zh"
    for f in tmp_path.rglob("*"):
        if f.is_file() and f.suffix in (".csv", ".json", ".txt", ".lobster"):
            assert not CJK.search(f.read_text(encoding="utf-8-sig")), f.name


def test_environment_variable_and_help():
    env = {**os.environ, "BONDDOS_LANG": "en", "PYTHONIOENCODING": "utf-8"}
    out = subprocess.run([sys.executable, "main.py", "cohp", "-h"], cwd=ROOT, env=env, capture_output=True, encoding="utf-8")
    assert out.returncode == 0 and "minimal basis" in out.stdout and not CJK.search(out.stdout)


# ------------------------------------------------------------------ window
def widget_texts(window):
    from PySide6.QtWidgets import (QAbstractButton, QComboBox, QLabel, QLineEdit, QListWidget, QPlainTextEdit, QTableWidget,
                                   QTabWidget, QTextEdit, QWidget)
    out = [window.windowTitle()]
    for w in window.findChildren(QWidget):
        out += [w.toolTip(), w.statusTip()]
        if isinstance(w, (QAbstractButton, QLabel)):
            out.append(w.text())
        if isinstance(w, (QLineEdit, QPlainTextEdit, QTextEdit)):
            out += [w.placeholderText(), w.text() if isinstance(w, QLineEdit) else w.toPlainText()]
        if isinstance(w, QComboBox):
            out += [w.itemText(i) for i in range(w.count())]
        if isinstance(w, QListWidget):
            out += [w.item(i).text() for i in range(w.count())]
        if isinstance(w, QTabWidget):
            out += [w.tabText(i) for i in range(w.count())]
        if isinstance(w, QTableWidget):
            heads = [w.horizontalHeaderItem(i) for i in range(w.columnCount())]
            cells = [w.item(r, c) for r in range(w.rowCount()) for c in range(w.columnCount())]
            out += [t for i in heads + cells if i is not None for t in (i.text(), i.toolTip())]
        out += [a.text() for a in w.actions()]
    return out


def test_window_switches_to_english_and_back(monkeypatch, tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtCore import QSettings
    from bonddos.gui import common
    from test_gui_pages import wait
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    for name in ("common", "app", "workstate"):
        mod = __import__(f"bonddos.gui.{name}", fromlist=["x"])
        if hasattr(mod, "settings"):
            monkeypatch.setattr(mod, "settings", lambda: QSettings(str(tmp_path / "s.ini"), QSettings.Format.IniFormat))
    from bonddos.gui.app import MainWindow
    zh = MainWindow()
    zh.show()
    zh.work.open_path(MNO)
    wait(app, lambda: zh.session.system is not None and not zh.is_busy())
    zh.cohp.bonds.setRowCount(0)
    zh.cohp.append_bond_text("1 2")
    zh.cohp.run()
    wait(app, lambda: zh.session.results and not zh.is_busy())
    try:
        en = zh.change_language("en", ask=False)
        assert common.settings().value("language") == "en" and app.main_window is en and not zh.isVisible()
        wait(app, lambda: en.session.results and not en.is_busy())
        for i in range(10):
            app.processEvents()
        en.log_view.clear()                                   # keeps the Chinese lines from before the change
        texts = [t for t in widget_texts(en) if t and t not in ("中文", "把界面换成中文")]
        assert len(texts) > 300 and [t for t in texts if CJK.search(t)] == []
        assert en.session.results[0].integrals["cohp"]["total"] == zh.session.results[0].integrals["cohp"]["total"]
        back = en.change_language("zh", ask=False)
        wait(app, lambda: back.session.results and not back.is_busy())
        assert back.lang_btn.text() == "English" and "成键" in back.nav.item(1).text()
        back.close()
    finally:
        i18n.set_language("zh")
    assert json.loads((ROOT / "bonddos" / "data" / "en.json").read_text(encoding="utf-8"))
