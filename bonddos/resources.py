"""Where the documents, icons and examples are: next to the source, inside the exe, or in an installed package."""
import sys
from pathlib import Path


def resource_path(rel: str) -> Path:
    base = getattr(sys, "_MEIPASS", None)                    # PyInstaller
    if base:
        return Path(base) / rel
    here = Path(__file__).resolve().parent
    installed = here / "_files" / rel                        # pip: see [tool.setuptools] in pyproject.toml
    return installed if installed.exists() else here.parent / rel
