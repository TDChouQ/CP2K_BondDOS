"""Tests for update checking (pure stdlib logic + offscreen GUI).

Pure tests run without PySide6; GUI tests skip when PySide6 is absent.
No test may access the network.
"""
from __future__ import annotations

import io
import json
import os
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request

import pytest

from bonddos import __version__, update

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class _FakeResp:
    def __init__(self, body: bytes = b"", url: str = ""):
        self._buf = io.BytesIO(body)
        self._url = url

    def read(self, n: int = -1) -> bytes:
        return self._buf.read(n)

    def geturl(self) -> str:
        return self._url

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


# ---------------------------------------------------------------------------
# Pure tests (no Qt / PySide6 required)
# ---------------------------------------------------------------------------

def test_parse_version_and_compare():
    assert update.parse_version("v1.10.0") == (1, 10, 0)
    assert update.parse_version("1.5") == (1, 5, 0)
    assert update.parse_version("1.5.0") == (1, 5, 0)
    assert update.parse_version(" v2.0.3 ") == (2, 0, 3)
    assert update.parse_version("v1.10.0") > update.parse_version("v1.9.0")
    assert update.parse_version("1.5") == update.parse_version("1.5.0")

    for bad in (None, "", "abc", "1", "v1", "v1.2.3.4", "v1.5.0-beta", "V1.5.0", "1.2.x", 123):
        assert update.parse_version(bad) is None

    assert update.is_newer("v1.10.0", "1.9.0") is True
    assert update.is_newer("1.5", "1.5.0") is False
    assert update.is_newer("1.4.9", "1.5.0") is False
    assert update.is_newer("bad", "1.5.0") is False
    assert update.is_newer("1.6.0", "bad") is False
    assert update.is_newer(None, "1.5.0") is False


def test_update_module_has_no_qt_or_numpy():
    code = (
        "import sys; import bonddos.update; "
        "bad=[m for m in ('PySide6','PyQt5','PyQt6','numpy','matplotlib','bonddos.api') if m in sys.modules]; "
        "print(','.join(bad))"
    )
    out = subprocess.run(
        [sys.executable, "-c", code],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == ""


def test_fetch_latest_api_success(monkeypatch):
    seen_headers = {}

    payload = {
        "tag_name": "v1.6.0",
        "html_url": "https://github.com/TDChouQ/CP2K_BondDOS/releases/tag/v1.6.0",
        "body": "## 更新\n- 新功能",
        "draft": False,
        "prerelease": False,
        "assets": [
            {"name": "other.zip", "browser_download_url": "https://github.com/TDChouQ/CP2K_BondDOS/releases/download/v1.6.0/other.zip"},
            {"name": "CP2K_BondDOS.exe", "browser_download_url": "https://github.com/TDChouQ/CP2K_BondDOS/releases/download/v1.6.0/CP2K_BondDOS.exe"},
        ],
    }

    def fake_urlopen(req, timeout=0):
        seen_headers.update({k.lower(): v for k, v in req.header_items()})
        assert req.full_url == update.LATEST_API
        return _FakeResp(json.dumps(payload).encode("utf-8"), req.full_url)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    info = update.fetch_latest(timeout=3.0)
    assert info is not None
    assert info.version == "1.6.0"
    assert info.page_url == payload["html_url"]
    assert info.download_url == payload["assets"][1]["browser_download_url"]
    assert info.notes == payload["body"]
    assert seen_headers.get("accept") == "application/vnd.github+json"
    assert seen_headers.get("user-agent") == "CP2K-BondDOS"
    assert set(seen_headers.keys()) <= {"accept", "user-agent"}


def test_fetch_latest_api_failure_falls_back_to_redirect(monkeypatch):
    calls = []

    def fake_urlopen(req, timeout=0):
        calls.append(req.full_url)
        if req.full_url == update.LATEST_API:
            raise urllib.error.HTTPError(req.full_url, 403, "rate limit", {}, None)
        return _FakeResp(b"", url="https://github.com/TDChouQ/CP2K_BondDOS/releases/tag/v1.7.0")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    info = update.fetch_latest()
    assert calls == [update.LATEST_API, update.LATEST_PAGE]
    assert info is not None
    assert info.version == "1.7.0"
    assert info.page_url == "https://github.com/TDChouQ/CP2K_BondDOS/releases/tag/v1.7.0"
    assert info.download_url is None
    assert info.notes == ""


def test_fetch_latest_both_fail_raises_update_error(monkeypatch):
    def fake_urlopen(req, timeout=0):
        raise RuntimeError("boom")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    with pytest.raises(update.UpdateError) as exc_info:
        update.fetch_latest()
    assert str(exc_info.value)


def test_fetch_latest_malformed_json_and_oversized_fallback(monkeypatch):
    # Invalid JSON -> fallback succeeds
    def fake_bad_json(req, timeout=0):
        if req.full_url == update.LATEST_API:
            return _FakeResp(b"{not json", req.full_url)
        return _FakeResp(b"", url="https://github.com/TDChouQ/CP2K_BondDOS/releases/tag/v1.8.0")

    monkeypatch.setattr(urllib.request, "urlopen", fake_bad_json)
    info = update.fetch_latest()
    assert info is not None and info.version == "1.8.0"

    # Non-dict JSON -> both fail -> UpdateError
    def fake_list_json(req, timeout=0):
        if req.full_url == update.LATEST_API:
            return _FakeResp(b"[]", req.full_url)
        return _FakeResp(b"", url="https://github.com/TDChouQ/CP2K_BondDOS/releases")

    monkeypatch.setattr(urllib.request, "urlopen", fake_list_json)
    with pytest.raises(update.UpdateError):
        update.fetch_latest()

    # Oversized (> 1 MiB) -> falls back
    def fake_huge(req, timeout=0):
        if req.full_url == update.LATEST_API:
            return _FakeResp(b"x" * (update.MAX_BODY_BYTES + 10), req.full_url)
        return _FakeResp(b"", url="https://github.com/TDChouQ/CP2K_BondDOS/releases/tag/v1.8.1")

    monkeypatch.setattr(urllib.request, "urlopen", fake_huge)
    info = update.fetch_latest()
    assert info is not None and info.version == "1.8.1"


def test_fetch_latest_rejects_foreign_urls(monkeypatch):
    payload = {
        "tag_name": "v1.6.0",
        "html_url": "https://evil.example/fake",
        "body": "notes",
        "assets": [
            {"name": "CP2K_BondDOS.exe", "browser_download_url": "https://evil.example/CP2K_BondDOS.exe"},
        ],
    }

    def fake_urlopen(req, timeout=0):
        return _FakeResp(json.dumps(payload).encode("utf-8"), req.full_url)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    info = update.fetch_latest()
    assert info is not None
    assert info.page_url == update.RELEASES_PAGE
    assert info.download_url is None


def test_fetch_latest_ignores_prerelease_and_draft(monkeypatch):
    for flag in ("prerelease", "draft"):
        calls = []
        payload = {"tag_name": "v2.0.0", flag: True}

        def fake_urlopen(req, timeout=0, _p=payload):
            calls.append(req.full_url)
            return _FakeResp(json.dumps(_p).encode("utf-8"), req.full_url)

        monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
        assert update.fetch_latest() is None
        assert calls == [update.LATEST_API]


# ---------------------------------------------------------------------------
# GUI tests (skip cleanly without PySide6)
# ---------------------------------------------------------------------------

def _gui_setup(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication
    from bonddos.gui import common, update_bar

    app = QApplication.instance() or QApplication([])
    ini = str(tmp_path / "settings.ini")
    monkeypatch.setattr(common, "settings", lambda: QSettings(ini, QSettings.Format.IniFormat))
    common.DIALOG_LOG.clear()
    return app, common, update_bar


def _wait_until(app, pred, timeout=3.0):
    t0 = time.monotonic()
    while not pred() and time.monotonic() - t0 < timeout:
        app.processEvents()
        time.sleep(0.01)
    assert pred(), "timed out waiting for condition"


def test_gui_newer_shows_bar_and_equal_older_do_not(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    w = MainWindow()
    try:
        assert w.update_bar.isHidden()

        newer = update.ReleaseInfo(
            version="9.0.0",
            page_url="https://github.com/TDChouQ/CP2K_BondDOS/releases/tag/v9.0.0",
            download_url="https://github.com/TDChouQ/CP2K_BondDOS/releases/download/v9.0.0/CP2K_BondDOS.exe",
            notes="- 改进",
        )
        w._on_update_found(newer, manual=False)
        assert not w.update_bar.isHidden()
        assert w.update_bar.label.text() == f"发现新版本 v9.0.0（当前 v{__version__}）"

        # Close button hides bar without skipping
        w.update_bar.btn_close.click()
        assert w.update_bar.isHidden()
        assert not update_bar.is_version_skipped("9.0.0")

        # Equal and older do not show the bar
        same = update.ReleaseInfo(version=__version__, page_url=update.RELEASES_PAGE)
        older = update.ReleaseInfo(version="0.1.0", page_url=update.RELEASES_PAGE)
        w._on_update_found(same, manual=False)
        assert w.update_bar.isHidden()
        w._on_update_found(older, manual=False)
        assert w.update_bar.isHidden()
        assert common.DIALOG_LOG == []
    finally:
        w.close()


def test_gui_skip_and_later_version_and_cache(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    called = []
    monkeypatch.setattr(update, "fetch_latest", lambda timeout=8.0: called.append(1))

    # Cached newer version shows immediately without network request
    r_900 = update.ReleaseInfo(version="9.0.0", page_url=update.RELEASES_PAGE, notes="hi")
    update_bar.save_cached_release(r_900)
    update_bar.record_check_success()

    w1 = MainWindow()
    try:
        assert not w1.update_bar.isHidden()
        assert "v9.0.0" in w1.update_bar.label.text()
        assert called == []
        # Skip 9.0.0
        w1.update_bar.btn_skip.click()
        assert w1.update_bar.isHidden()
        assert update_bar.is_version_skipped("9.0.0")
    finally:
        w1.close()

    # Next start: 9.0.0 stays hidden
    w2 = MainWindow()
    try:
        assert w2.update_bar.isHidden()
        # Automatic check with same skipped version does not show bar
        w2._on_update_found(r_900, manual=False)
        assert w2.update_bar.isHidden()
        # Manual check ignores skipped version and shows bar
        w2._on_update_found(r_900, manual=True)
        assert not w2.update_bar.isHidden()
        # Later newer version shows automatically even though 9.0.0 was skipped
        w2.update_bar.hide()
        r_910 = update.ReleaseInfo(version="9.1.0", page_url=update.RELEASES_PAGE)
        w2._on_update_found(r_910, manual=False)
        assert not w2.update_bar.isHidden()
        assert "v9.1.0" in w2.update_bar.label.text()
    finally:
        w2.close()

    # Running version caught up -> cached version is dropped
    update_bar.save_cached_release(update.ReleaseInfo(version=__version__, page_url=update.RELEASES_PAGE))
    assert update_bar.load_cached_release(__version__) is None
    assert common.settings().value("update/cached_version", "") == ""


def test_gui_throttle_and_auto_switch_off(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    calls = []
    monkeypatch.setattr(update, "fetch_latest", lambda timeout=8.0: (calls.append(1), None)[1])
    monkeypatch.setattr("bonddos.gui.app.auto_check_disabled", lambda: not update_bar.is_auto_check_enabled())

    w = MainWindow()
    try:
        # Recent success -> throttled (no network call)
        update_bar.record_check_success(time.time() - 60)
        w._maybe_auto_check()
        assert calls == []

        # Future timestamp counts as expired -> triggers check
        update_bar.record_check_success(time.time() + 3600)
        assert update_bar.is_check_due()
        w._maybe_auto_check()
        _wait_until(app, lambda: not w.update_checker.is_running() and len(calls) == 1)

        # Older than 24 h -> triggers check
        update_bar.record_check_success(time.time() - 25 * 3600)
        w._maybe_auto_check()
        _wait_until(app, lambda: not w.update_checker.is_running() and len(calls) == 2)

        # User turns off auto-check -> does not check
        w.act_auto_check.setChecked(False)
        assert not update_bar.is_auto_check_enabled()
        update_bar.record_check_success(time.time() - 25 * 3600)
        w._maybe_auto_check()
        assert len(calls) == 2
    finally:
        w.close()


def test_gui_cached_version_respects_switch_and_stays_out_of_tray(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    notified = []
    monkeypatch.setattr(MainWindow, "_notify_update_tray", lambda self, info: notified.append(info.version))
    update_bar.save_cached_release(update.ReleaseInfo(version="9.0.0", page_url=update.RELEASES_PAGE))
    for enabled in (True, False):
        update_bar.set_auto_check_enabled(enabled)
        w = MainWindow()
        try:
            assert w.update_bar.isHidden() is (not enabled)
        finally:
            w.close()
    assert notified == []


def test_gui_manual_request_during_automatic_check_is_answered(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    gate = threading.Event()
    calls = []

    def slow_fetch(timeout=8.0):
        calls.append(1)
        gate.wait(5.0)
        return update.ReleaseInfo(version=__version__, page_url=update.RELEASES_PAGE)

    monkeypatch.setattr(update, "fetch_latest", slow_fetch)
    w = MainWindow()
    try:
        assert w.update_checker.start(manual=False) is True
        w.check_updates_manual()
        gate.set()
        _wait_until(app, lambda: len(common.DIALOG_LOG) == 1)
        assert "已是最新版本" in common.DIALOG_LOG[0][2]
        assert calls == [1]
        # the next automatic check is silent again
        w.update_checker.start(manual=False)
        _wait_until(app, lambda: len(calls) == 2 and w.update_btn.isEnabled())
        assert len(common.DIALOG_LOG) == 1
    finally:
        w.close()


def test_gui_manual_no_update_and_failure_dialogs(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    w = MainWindow()
    try:
        # Manual check ignores 24 h throttle
        update_bar.record_check_success(time.time())
        monkeypatch.setattr(update, "fetch_latest", lambda timeout=8.0: update.ReleaseInfo(
            version=__version__, page_url=update.RELEASES_PAGE
        ))
        w.check_updates_manual()
        _wait_until(app, lambda: w.update_btn.isEnabled() and len(common.DIALOG_LOG) == 1)
        kind, title, text = common.DIALOG_LOG[-1]
        assert kind == "info"
        assert "已是最新版本" in text
        assert "已是最新版本" in w.statusBar().currentMessage()
        assert w.update_btn.text() == "检查更新"

        # Manual failure shows error_box with releases page URL
        def fail(timeout=8.0):
            raise update.UpdateError("连接 GitHub 超时")

        monkeypatch.setattr(update, "fetch_latest", fail)
        w.check_updates_manual()
        _wait_until(app, lambda: w.update_btn.isEnabled() and len(common.DIALOG_LOG) == 2)
        kind, title, text = common.DIALOG_LOG[-1]
        assert kind == "warning"
        assert "连接 GitHub 超时" in text
        assert f"也可以打开发布页查看：{update.RELEASES_PAGE}" in text

        # Automatic failure is silent (log line only, no dialog)
        common.DIALOG_LOG.clear()
        w._on_update_failed("网络错误", manual=False)
        assert common.DIALOG_LOG == []
        assert "检查更新失败：网络错误" in w.log_view.toPlainText()
    finally:
        w.close()


def test_gui_close_during_slow_check_does_not_block(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    gate = threading.Event()
    finished = threading.Event()

    def slow_fetch(timeout=8.0):
        gate.wait(5.0)
        finished.set()
        return update.ReleaseInfo(version="9.9.9", page_url=update.RELEASES_PAGE)

    monkeypatch.setattr(update, "fetch_latest", slow_fetch)
    w = MainWindow()
    w.check_updates_manual()
    assert not w.update_btn.isEnabled()
    assert w.update_btn.text() == "正在检查…"

    t0 = time.monotonic()
    w.close()
    elapsed = time.monotonic() - t0
    assert elapsed < 1.0, f"close() blocked for {elapsed:.2f}s"

    # Let the background thread complete after close: must not crash
    gate.set()
    assert finished.wait(3.0)
    app.processEvents()
    assert w.update_bar.isHidden()


def test_gui_notes_dialog_blocks_remote_resources(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from PySide6.QtCore import QUrl

    info = update.ReleaseInfo(
        version="9.0.0",
        page_url=update.RELEASES_PAGE,
        notes="# Title\n![img](https://evil.example/a.png)\n[link](https://github.com/TDChouQ/CP2K_BondDOS)",
    )
    dlg = update_bar.ReleaseNotesDialog(info)
    assert dlg.browser.isReadOnly()
    assert dlg.browser.loadResource(2, QUrl("https://evil.example/a.png")) is None
    dlg.close()


def test_gui_tray_notification_once_per_version(tmp_path, monkeypatch):
    app, common, update_bar = _gui_setup(tmp_path, monkeypatch)
    from bonddos.gui.app import MainWindow

    shown = []

    class _FakeTray:
        def showMessage(self, title, msg, icon, ms):
            shown.append((title, msg))

        def hide(self):
            pass

    w = MainWindow()
    try:
        w.tray = _FakeTray()
        r = update.ReleaseInfo(version="9.0.0", page_url=update.RELEASES_PAGE)
        w._notify_update_tray(r)
        w._notify_update_tray(r)
        assert len(shown) == 1
        assert shown[0][0] == "CP2K BondDOS · 有新版本"
        assert "v9.0.0" in shown[0][1]
    finally:
        w.close()
