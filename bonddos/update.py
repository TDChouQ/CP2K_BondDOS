"""Check GitHub Releases for a newer version (standard library only).

No Qt, numpy, or bonddos.api imports are allowed here so the module stays light
and testable in CLI-only environments.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
import re
import socket
import urllib.error
import urllib.parse
import urllib.request

from . import __version__
from .i18n import tr

REPO = "TDChouQ/CP2K_BondDOS"
RELEASES_PAGE = f"https://github.com/{REPO}/releases"
LATEST_PAGE = f"https://github.com/{REPO}/releases/latest"
LATEST_API = f"https://api.github.com/repos/{REPO}/releases/latest"
ASSET_NAME = "CP2K_BondDOS.exe"
MAX_BODY_BYTES = 1024 * 1024  # 1 MiB

_ALLOWED_PREFIX = f"https://github.com/{REPO}/"
_TAG_PREFIX = f"https://github.com/{REPO}/releases/tag/"
_VERSION_RE = re.compile(r"v?(\d+)\.(\d+)(?:\.(\d+))?")
_USER_AGENT = "CP2K-BondDOS"


class UpdateError(Exception):
    """Raised when checking for updates fails; message is user-facing Chinese."""


@dataclass(frozen=True)
class ReleaseInfo:
    version: str
    page_url: str
    download_url: str | None = None
    notes: str = ""


def parse_version(text: str | None) -> tuple[int, int, int] | None:
    """Parse ``v?X.Y[.Z]`` into a 3-tuple of ints, or ``None`` if invalid."""
    if not isinstance(text, str):
        return None
    m = _VERSION_RE.fullmatch(text.strip())
    if not m:
        return None
    major, minor, patch = m.groups()
    return (int(major), int(minor), int(patch) if patch is not None else 0)


def normalize_version(text: str) -> str:
    """Strip a single leading ``v`` and surrounding whitespace."""
    s = text.strip()
    return s[1:] if s.startswith("v") else s


def is_newer(latest: str | None, current: str | None = __version__) -> bool:
    """Return True iff both versions parse and ``latest`` > ``current``."""
    a = parse_version(latest)
    b = parse_version(current)
    return a is not None and b is not None and a > b


def safe_repo_url(url: str | None, fallback: str | None) -> str | None:
    """Allow only URLs inside this repository on github.com."""
    if isinstance(url, str) and url.startswith(_ALLOWED_PREFIX):
        return url
    return fallback


def _short_error_reason(exc: BaseException) -> str:
    if isinstance(exc, urllib.error.HTTPError):
        if exc.code == 403:
            return tr("GitHub 访问频率受限")
        if exc.code == 404:
            return tr("未找到已发布的版本")
        return tr("GitHub 返回 HTTP {0}", exc.code)
    if isinstance(exc, (socket.timeout, TimeoutError)):
        return tr("连接 GitHub 超时")
    if isinstance(exc, urllib.error.URLError) and isinstance(exc.reason, (socket.timeout, TimeoutError)):
        return tr("连接 GitHub 超时")
    return tr("无法连接 GitHub 获取更新信息")


def _fetch_api(timeout: float) -> ReleaseInfo | None:
    req = urllib.request.Request(
        LATEST_API,
        headers={
            "Accept": "application/vnd.github+json",
            "User-Agent": _USER_AGENT,
        },
        method="GET",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read(MAX_BODY_BYTES + 1)
    if len(raw) > MAX_BODY_BYTES:
        raise ValueError("response too large")
    data = json.loads(raw.decode("utf-8"))
    if not isinstance(data, dict):
        raise ValueError("unexpected JSON root")

    if data.get("draft") is True or data.get("prerelease") is True:
        return None

    tag = data.get("tag_name")
    if parse_version(tag) is None:
        raise ValueError("invalid tag_name")

    page_url = safe_repo_url(data.get("html_url"), RELEASES_PAGE)
    assert page_url is not None

    download_url: str | None = None
    assets = data.get("assets")
    if isinstance(assets, list):
        for asset in assets:
            if isinstance(asset, dict) and asset.get("name") == ASSET_NAME:
                download_url = safe_repo_url(asset.get("browser_download_url"), None)
                break

    body = data.get("body")
    notes = body if isinstance(body, str) else ""
    return ReleaseInfo(
        version=normalize_version(tag),
        page_url=page_url,
        download_url=download_url,
        notes=notes,
    )


def _fetch_redirect(timeout: float) -> ReleaseInfo:
    req = urllib.request.Request(
        LATEST_PAGE,
        headers={"User-Agent": _USER_AGENT},
        method="GET",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        final_url = resp.geturl()
    if not isinstance(final_url, str) or not final_url.startswith(_TAG_PREFIX):
        raise ValueError("no tag in redirect URL")

    raw_tag = final_url[len(_TAG_PREFIX):].split("?", 1)[0].split("#", 1)[0].rstrip("/")
    tag = urllib.parse.unquote(raw_tag)
    if parse_version(tag) is None:
        raise ValueError("invalid redirect tag")

    clean_url = final_url.split("?", 1)[0].split("#", 1)[0]
    page_url = safe_repo_url(clean_url, RELEASES_PAGE)
    assert page_url is not None
    return ReleaseInfo(version=normalize_version(tag), page_url=page_url, download_url=None, notes="")


def fetch_latest(timeout: float = 8.0) -> ReleaseInfo | None:
    """Fetch the latest non-draft, non-prerelease GitHub release.

    Returns ``None`` when the latest API release is a draft or pre-release.
    Raises ``UpdateError`` (and no other exception type) if both API and
    redirect fallback fail.
    """
    api_err: BaseException | None = None
    try:
        return _fetch_api(timeout)
    except Exception as exc:
        api_err = exc

    try:
        return _fetch_redirect(timeout)
    except Exception as fb_exc:
        reason = _short_error_reason(api_err if api_err is not None else fb_exc)
        raise UpdateError(reason) from None
