# -*- mode: python ; coding: utf-8 -*-
# PyInstaller spec: python -m PyInstaller --noconfirm CP2K_BondDOS.spec
from PyInstaller.utils.hooks import collect_all

block_cipher = None

# seekpath (standard k paths of the band plots) reads text files of its package; spglib brings its own library
sk_datas, sk_bins, sk_hidden = [], [], []
for _name in ("seekpath", "spglib"):
    _d, _b, _h = collect_all(_name)
    sk_datas += _d
    sk_bins += _b
    sk_hidden += _h

datas = [
    ("LICENSE", "."), ("bonddos/data", "bonddos/data"),
    ("assets/app_icon.ico", "assets"),
    ("assets/app_icon.png", "assets"),
    ("assets/ui/*.png", "assets/ui"),
    ("docs/方法说明.md", "docs"),
    ("docs/CP2K输入设置.md", "docs"),
    ("docs/使用教程.md", "docs"),
    ("docs/en/*.md", "docs/en"),
    ("examples/cp2k_input", "examples/cp2k_input"),
    ("examples/WO3_gamma_pdos", "examples/WO3_gamma_pdos"),
]

excludes = ["tkinter", "scipy", "pandas", "IPython", "jupyter", "pytest", "PyQt5", "PyQt6", "PySide2",
            "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.QtQml", "PySide6.QtQuick",
            "PySide6.Qt3DCore", "PySide6.QtMultimedia", "PySide6.QtCharts", "PySide6.QtDataVisualization"]

a = Analysis(["main.py"], pathex=["."], binaries=sk_bins, datas=datas + sk_datas,
             hiddenimports=["matplotlib.backends.backend_qtagg", "matplotlib.backends.backend_pdf",
                            "matplotlib.backends.backend_svg"] + sk_hidden,
             hookspath=[], runtime_hooks=[], excludes=excludes, noarchive=False)
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)
# Static image shown by the bootloader while the one-file exe unpacks; the program closes it
# as soon as its animated loading window is up (bonddos/gui/splash.py). Regenerate the PNG with
#   python -c "from bonddos.gui.splash import render_static_splash; render_static_splash('assets/splash.png')"
splash = Splash("assets/splash.png", binaries=a.binaries, datas=a.datas,
                text_pos=None, minify_script=True, always_on_top=False)
exe = EXE(pyz, a.scripts, splash, splash.binaries, a.binaries, a.zipfiles, a.datas, [],
          name="CP2K_BondDOS", debug=False, strip=False, upx=False, runtime_tmpdir=None,
          console=False, icon="assets/app_icon.ico", version=None)
