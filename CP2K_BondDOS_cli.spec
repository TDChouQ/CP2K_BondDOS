# -*- mode: python ; coding: utf-8 -*-
# PyInstaller spec for the command-line-only build (Linux / macOS, also works on Windows):
#   python -m PyInstaller --noconfirm CP2K_BondDOS_cli.spec   ->  dist/cp2k-bonddos
from PyInstaller.utils.hooks import collect_all

block_cipher = None

# seekpath (standard k paths of the band plots) reads text files of its package; spglib brings its own library
sk_datas, sk_bins, sk_hidden = [], [], []
for _name in ("seekpath", "spglib"):
    _d, _b, _h = collect_all(_name)
    sk_datas += _d
    sk_bins += _b
    sk_hidden += _h

excludes = ["tkinter", "scipy", "pandas", "IPython", "jupyter", "pytest", "PyQt5", "PyQt6", "PySide2", "PySide6",
            "bonddos.gui"]

a = Analysis(["main.py"], pathex=["."], binaries=sk_bins,
             datas=[("LICENSE", "."), ("bonddos/data", "bonddos/data")] + sk_datas,
             hiddenimports=["matplotlib.backends.backend_agg"] + sk_hidden,
             hookspath=[], runtime_hooks=[], excludes=excludes, cipher=block_cipher, noarchive=False)
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)
exe = EXE(pyz, a.scripts, a.binaries, a.zipfiles, a.datas, [], name="cp2k-bonddos", debug=False,
          bootloader_ignore_signals=False, strip=False, upx=False, runtime_tmpdir=None, console=True)
