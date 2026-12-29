"""Pytest configuration for offscreen Qt GUI tests and modal dialog suppression."""
import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("BONDDOS_NO_DIALOG", "1")
os.environ.setdefault("BONDDOS_NO_UPDATE_CHECK", "1")

import pytest  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@pytest.fixture
def no_unexpected_dialogs():
    pytest.importorskip("PySide6")   # CLI-only installs (CI) have no Qt: skip GUI tests
    from bonddos.gui import common
    common.DIALOG_LOG.clear()
    errors, hook = [], sys.excepthook                 # an exception in a Qt slot is only printed: make it fail the test
    sys.excepthook = lambda *exc: (errors.append(repr(exc[1])), hook(*exc))
    yield common.DIALOG_LOG
    sys.excepthook = hook
    assert errors == [], f"Exceptions in Qt slots: {errors}"
    assert common.DIALOG_LOG == [], f"Unexpected modal dialogs during test: {common.DIALOG_LOG}"
