"""Update checker thread, settings helpers, notification bar, and release notes dialog."""
from __future__ import annotations

import os
import sys
import threading
import time
from typing import Callable

from PySide6.QtCore import QObject, QSize, Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTextBrowser,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import __version__, update
from ..i18n import N_, tr
from . import common
from .icons import icon as ui_icon
from .theme import TEXT_2

AUTO_CHECK_DELAY_MS = 3000
CHECK_INTERVAL_SEC = 24 * 3600.0

_KEY_AUTO = "update/auto_check"
_KEY_LAST_CHECK = "update/last_check"
_KEY_SKIPPED = "update/skipped_version"
_KEY_CACHED_VER = "update/cached_version"
_KEY_CACHED_PAGE = "update/cached_page_url"
_KEY_CACHED_DL = "update/cached_download_url"
_KEY_CACHED_NOTES = "update/cached_notes"

EXE_DOWNLOAD_HINT = N_("已在浏览器打开下载页，下载后关闭本程序，用新的 exe 替换旧的即可")


def _read_bool(s, key: str, default: bool) -> bool:
    v = s.value(key, default)
    if isinstance(v, bool):
        return v
    if isinstance(v, str):
        return v.strip().lower() not in ("false", "0", "no", "")
    if v is None:
        return default
    return bool(v)


def is_auto_check_enabled() -> bool:
    return _read_bool(common.settings(), _KEY_AUTO, True)


def set_auto_check_enabled(enabled: bool) -> None:
    common.settings().setValue(_KEY_AUTO, bool(enabled))


def auto_check_disabled() -> bool:
    """Return True when automatic network update checks must not run."""
    if os.environ.get("BONDDOS_NO_UPDATE_CHECK") == "1":
        return True
    app = QApplication.instance()
    if app is not None and app.platformName() == "offscreen":
        return True
    return not is_auto_check_enabled()


def is_check_due(now: float | None = None) -> bool:
    """Return True when no check succeeded in the last 24 h (future timestamps count as expired)."""
    if now is None:
        now = time.time()
    raw = common.settings().value(_KEY_LAST_CHECK, 0.0)
    try:
        last = float(raw)
    except (TypeError, ValueError):
        return True
    if last <= 0.0 or last > now:
        return True
    return (now - last) >= CHECK_INTERVAL_SEC


def record_check_success(now: float | None = None) -> None:
    common.settings().setValue(_KEY_LAST_CHECK, float(time.time() if now is None else now))


def skipped_version() -> str:
    raw = common.settings().value(_KEY_SKIPPED, "")
    return str(raw).strip() if raw is not None else ""


def set_skipped_version(version: str) -> None:
    common.settings().setValue(_KEY_SKIPPED, update.normalize_version(version))


def is_version_skipped(version: str) -> bool:
    sk = update.parse_version(skipped_version())
    cur = update.parse_version(version)
    return sk is not None and cur is not None and sk == cur


def save_cached_release(info: update.ReleaseInfo) -> None:
    s = common.settings()
    s.setValue(_KEY_CACHED_VER, update.normalize_version(info.version))
    s.setValue(_KEY_CACHED_PAGE, update.safe_repo_url(info.page_url, update.RELEASES_PAGE) or update.RELEASES_PAGE)
    s.setValue(_KEY_CACHED_DL, update.safe_repo_url(info.download_url, None) or "")
    s.setValue(_KEY_CACHED_NOTES, info.notes or "")


def clear_cached_release() -> None:
    s = common.settings()
    for key in (_KEY_CACHED_VER, _KEY_CACHED_PAGE, _KEY_CACHED_DL, _KEY_CACHED_NOTES):
        s.remove(key)


def load_cached_release(current_version: str = __version__) -> update.ReleaseInfo | None:
    """Return a stored newer release (even if skipped), or drop stale cache entries."""
    s = common.settings()
    raw_ver = s.value(_KEY_CACHED_VER, "")
    ver = str(raw_ver).strip() if raw_ver is not None else ""
    if not ver:
        return None
    if not update.is_newer(ver, current_version):
        clear_cached_release()
        return None
    page_raw = str(s.value(_KEY_CACHED_PAGE, "") or "")
    dl_raw = str(s.value(_KEY_CACHED_DL, "") or "")
    notes_raw = s.value(_KEY_CACHED_NOTES, "")
    page_url = update.safe_repo_url(page_raw, update.RELEASES_PAGE) or update.RELEASES_PAGE
    download_url = update.safe_repo_url(dl_raw, None) if dl_raw else None
    notes = notes_raw if isinstance(notes_raw, str) else ""
    return update.ReleaseInfo(
        version=update.normalize_version(ver),
        page_url=page_url,
        download_url=download_url,
        notes=notes,
    )


def is_packaged_windows_exe() -> bool:
    return bool(getattr(sys, "frozen", False)) and sys.platform == "win32"


def open_in_browser(url: str) -> bool:
    parsed = QUrl(url)
    if parsed.scheme().lower() not in ("http", "https"):
        return False
    return QDesktopServices.openUrl(parsed)


class UpdateChecker(QObject):
    """Run ``bonddos.update.fetch_latest`` on a daemon thread without touching ``common.Worker``."""

    started = Signal(bool)       # manual
    found = Signal(object, bool) # ReleaseInfo | None, manual
    failed = Signal(str, bool)   # Chinese message, manual

    def __init__(self, parent: QObject | None = None, timeout: float = 8.0):
        super().__init__(parent)
        self._timeout = timeout
        self._lock = threading.Lock()
        self._running = False
        self._manual = False
        self._alive = True

    def is_running(self) -> bool:
        with self._lock:
            return self._running

    def shutdown(self) -> None:
        """Prevent any late thread result from emitting signals into a closing window."""
        with self._lock:
            self._alive = False

    def start(self, manual: bool = False) -> bool:
        """Launch a check if none is already running. Returns True if started.

        A manual request made during an automatic check turns that check into a manual one,
        so the user still gets an answer.
        """
        with self._lock:
            if self._running or not self._alive:
                self._manual = self._manual or manual
                return False
            self._running = True
            self._manual = manual
        try:
            self.started.emit(manual)
        except RuntimeError:
            pass
        t = threading.Thread(target=self._run, name="bonddos-update-check", daemon=True)
        t.start()
        return True

    def _run(self) -> None:
        info: update.ReleaseInfo | None = None
        err: str | None = None
        try:
            info = update.fetch_latest(timeout=self._timeout)
        except update.UpdateError as exc:
            err = str(exc) or tr("无法连接 GitHub 获取更新信息")
        except Exception:
            err = tr("无法连接 GitHub 获取更新信息")
        finally:
            with self._lock:
                self._running = False
                alive = self._alive
                manual = self._manual

        if not alive:
            return
        try:
            if err is not None:
                self.failed.emit(err, manual)
            else:
                self.found.emit(info, manual)
        except RuntimeError:
            # Parent/receiver was destroyed while the network call was in flight.
            pass


class _SafeNotesBrowser(QTextBrowser):
    """Read-only Markdown viewer that never loads remote resources."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.setReadOnly(True)
        self.setOpenLinks(False)
        self.anchorClicked.connect(self._on_anchor)

    def loadResource(self, resource_type: int, name: QUrl):  # noqa: N802
        return None

    def _on_anchor(self, url: QUrl) -> None:
        if url.scheme().lower() in ("http", "https"):
            open_in_browser(url.toString())


class ReleaseNotesDialog(QDialog):
    """Dialog displaying release notes Markdown in a plain-text-safe browser."""

    def __init__(self, info: update.ReleaseInfo, parent: QWidget | None = None):
        super().__init__(parent)
        ver = update.normalize_version(info.version)
        self.setWindowTitle(tr("更新内容 · v{0}", ver))
        self.resize(620, 440)
        self.browser = _SafeNotesBrowser(self)
        self.browser.document().setDocumentMargin(20)
        common.show_markdown(self.browser, info.notes)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        buttons.button(QDialogButtonBox.StandardButton.Close).setText(tr("关闭"))
        open_btn = QPushButton(tr("打开发布页"), self)
        open_btn.clicked.connect(lambda: open_in_browser(info.page_url))
        buttons.addButton(open_btn, QDialogButtonBox.ButtonRole.ActionRole)
        buttons.rejected.connect(self.reject)
        buttons.accepted.connect(self.accept)

        lay = QVBoxLayout(self)
        lay.addWidget(self.browser, 1)
        lay.addWidget(buttons)


class UpdateBar(QWidget):
    """Non-modal banner shown above the page stack when a newer release is available."""

    def __init__(self, on_status: Callable[[str], None] | None = None, parent: QWidget | None = None):
        super().__init__(parent)
        self.setObjectName("updateBar")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self._on_status = on_status
        self.current_release: update.ReleaseInfo | None = None

        self.label = QLabel("", self)
        self.btn_download = QPushButton(tr("下载新版本"), self)
        self.btn_download.setObjectName("primary")
        self.btn_notes = QPushButton(tr("更新内容"), self)
        self.btn_skip = QPushButton(tr("跳过此版本"), self)
        common.make_flat(self.btn_skip)
        self.btn_close = QToolButton(self)
        self.btn_close.setIcon(ui_icon("close", TEXT_2, 16))
        self.btn_close.setIconSize(QSize(16, 16))
        self.btn_close.setToolTip(tr("本次隐藏"))

        self.btn_download.clicked.connect(self._on_download)
        self.btn_notes.clicked.connect(self._on_notes)
        self.btn_skip.clicked.connect(self._on_skip)
        self.btn_close.clicked.connect(self.hide)

        lay = QHBoxLayout(self)
        lay.setContentsMargins(20, 8, 12, 8)
        lay.setSpacing(8)
        lay.addWidget(self.label)
        lay.addStretch(1)
        lay.addWidget(self.btn_download)
        lay.addWidget(self.btn_notes)
        lay.addWidget(self.btn_skip)
        lay.addWidget(self.btn_close)

        self.hide()

    def show_release(self, info: update.ReleaseInfo, current_version: str = __version__) -> None:
        self.current_release = info
        ver = update.normalize_version(info.version)
        cur = update.normalize_version(current_version)
        self.label.setText(tr("发现新版本 v{0}（当前 v{1}）", ver, cur))
        self.show()

    def _on_download(self) -> None:
        info = self.current_release
        if info is None:
            return
        if is_packaged_windows_exe():
            target = info.download_url or info.page_url
            open_in_browser(target)
            if self._on_status is not None:
                self._on_status(tr(EXE_DOWNLOAD_HINT))
        else:
            open_in_browser(info.page_url)

    def _on_notes(self) -> None:
        info = self.current_release
        if info is None:
            return
        if not info.notes.strip():
            open_in_browser(info.page_url)
            return
        dlg = ReleaseNotesDialog(info, self)
        dlg.exec()

    def _on_skip(self) -> None:
        info = self.current_release
        if info is not None:
            set_skipped_version(info.version)
        self.hide()
