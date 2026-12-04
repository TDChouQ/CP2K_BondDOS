"""Loading window, launcher imports and the background-task notice used by the tray icon."""
import os
import subprocess
import sys
import time

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_splash_module_is_light():
    """The launcher must not pull in matplotlib/numpy before the loading window is shown."""
    code = ("import sys; import bonddos.gui.splash; "
            "bad=[m for m in ('matplotlib','numpy','bonddos.gui.common') if m in sys.modules]; "
            "print(','.join(bad))")
    out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True,
                         env={**os.environ, "QT_QPA_PLATFORM": "offscreen"}, timeout=120)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == ""


def test_loading_splash_paints(tmp_path):
    from PySide6.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from bonddos.gui.splash import LoadingSplash, render_static_splash, SPLASH_W, SPLASH_H
    s = LoadingSplash(animate=False)
    s.set_message("测试")
    for ph in (0.0, 1.7, 5.3):
        s.phase = ph
        img = s.grab().toImage()
        assert img.width() == SPLASH_W and img.height() == SPLASH_H
    s.finish()
    out = tmp_path / "splash.png"
    render_static_splash(str(out))
    assert out.stat().st_size > 1000


def test_background_import_ok():
    from bonddos.gui.splash import _import_heavy
    state = {}
    _import_heavy(state)
    assert "error" not in state


def test_worker_reports_task_finished():
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    from bonddos.gui.common import Worker, task_events
    got = []
    task_events().finished.connect(lambda sec, ok: got.append((sec, ok)))

    def job(progress, cancel):
        progress(0.5, "half")
        return 1

    def bad(progress, cancel):
        raise RuntimeError("x")

    for fn in (job, bad):
        w = Worker(fn)
        w.start()
        w.wait(5000)
        t0 = time.time()
        while len(got) < (1 if fn is job else 2) and time.time() - t0 < 5:
            app.processEvents()
    assert [ok for _, ok in got] == [True, False]


def test_main_window_without_tray_offscreen():
    from PySide6.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from bonddos.gui.app import MainWindow
    w = MainWindow()
    assert w.tray is None          # offscreen: no system tray, no crash
    w._on_task_finished(10.0, True)
    w.close()
