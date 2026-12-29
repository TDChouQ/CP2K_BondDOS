"""Interface language.

The source text is Chinese.  ``tr(text, *args)`` returns it unchanged, or its English version from
``data/en.json``; the arguments fill the numbered fields ``{0}``, ``{1:.2f}`` ... of either version.
``N_`` only marks a constant for the table; it is translated by ``tr`` where the constant is used.
The library and the command line start in Chinese (``BONDDOS_LANG=en`` or ``--lang en`` changes it),
the graphical interface keeps its own setting.
"""
from __future__ import annotations

import json
import os
import re
from functools import lru_cache
from pathlib import Path

LANGUAGES = {"zh": "中文", "en": "English"}
_lang = "zh"


@lru_cache(maxsize=1)
def table() -> dict[str, str]:
    """Chinese source text -> English text."""
    return json.loads((Path(__file__).parent / "data" / "en.json").read_text(encoding="utf-8"))


def language() -> str:
    return _lang


def set_language(lang: str) -> None:
    global _lang
    code = str(lang).strip().lower().replace("-", "_").split("_")[0]
    if code not in LANGUAGES:
        raise ValueError(f"unknown language: {lang!r} (zh | en)")
    _lang = code


def N_(text: str) -> str:
    return text


def tr(text: str, *args) -> str:
    if _lang != "zh":
        text = table().get(text, text)
    return text.format(*args) if args else text


def tr_all(obj):
    """tr() on every text in a nested dict / list / tuple of constants (keys are left alone)."""
    if isinstance(obj, str):
        return tr(obj)
    if isinstance(obj, dict):
        return {k: tr_all(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return type(obj)(tr_all(v) for v in obj)
    return obj


def said(message, text: str) -> bool:
    """Whether ``message`` contains ``tr(text, ...)`` for any arguments, in the current language."""
    parts = re.split(r"\{\d[^{}]*\}", tr(text))
    return re.search(".*?".join(map(re.escape, parts)), str(message), re.S) is not None


if os.environ.get("BONDDOS_LANG"):
    try:
        set_language(os.environ["BONDDOS_LANG"])
    except ValueError:
        pass                                               # an unknown value must not stop the program
