"""Unified light design tokens, Qt stylesheet (QSS), palette, and document HTML CSS."""
from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtGui import QColor, QFont, QPalette
from PySide6.QtWidgets import QApplication

# ---------------------------------------------------------------------------
# Color tokens (single source of truth)
# ---------------------------------------------------------------------------
BG = "#F4F6F9"
SURFACE = "#FFFFFF"
SIDEBAR = "#FBFCFD"
BORDER = "#E1E7EE"
BORDER_STRONG = "#C9D3DE"
ROW_LINE = "#EDF1F5"
NAV_HOVER = "#EEF2F6"
SCROLL_HOVER = "#A9B6C4"

TEXT = "#1B2733"
TEXT_2 = "#5B6B7C"
TEXT_3 = "#8A98A8"

ACCENT = "#0E7C86"
ACCENT_HOVER = "#0B6A73"
ACCENT_PRESS = "#095860"
ACCENT_SOFT = "#E4F3F4"
ACCENT_BORDER = "#B8DFE2"

OK = "#1A7F5A"
WARN = "#B45309"
WARN_SOFT = "#FEF5E7"
WARN_BORDER = "#F3D5A3"
ERR = "#C0362C"
ERR_SOFT = "#FDECEA"
ERR_BORDER = "#F1BCB7"

DISABLED_BG = "#F1F4F7"
DISABLED_TEXT = "#98A4B3"
BUTTON_HOVER = "#F2F5F8"
BUTTON_PRESS = "#E7EDF3"
PRIMARY_DISABLED = "#9CC8CC"

FONT_FAMILY_QSS = '"Microsoft YaHei UI", "Segoe UI"'
FONT_MONO_QSS = '"Cascadia Mono", "Consolas", "Courier New", monospace'


def _resource_path(rel: str) -> Path:
    base = getattr(sys, "_MEIPASS", None)
    if base:
        return Path(base) / rel
    return Path(__file__).resolve().parents[2] / rel


def _ui_icon_url(name: str) -> str:
    """Return a quoted forward-slash QSS url(...) if the PNG exists, else ''."""
    p = _resource_path(f"assets/ui/{name}.png")
    if not p.is_file():
        return ""
    posix = p.resolve().as_posix()
    return f'url("{posix}")'


def build_qss() -> str:
    chev_down = _ui_icon_url("chevron_down")
    chev_up = _ui_icon_url("chevron_up")
    chev_down_dis = _ui_icon_url("chevron_down_disabled")
    tick = _ui_icon_url("tick")
    minus = _ui_icon_url("minus")

    combo_arrow_rule = (
        f"QComboBox::down-arrow {{ image: {chev_down}; width: 12px; height: 12px; }}"
        if chev_down else
        f"QComboBox::down-arrow {{ width: 0px; height: 0px; border-left: 4px solid transparent;"
        f" border-right: 4px solid transparent; border-top: 5px solid {TEXT_2}; }}"
    )
    combo_arrow_dis_rule = (
        f"QComboBox::down-arrow:disabled {{ image: {chev_down_dis}; }}"
        if chev_down_dis else
        f"QComboBox::down-arrow:disabled {{ border-top-color: {DISABLED_TEXT}; }}"
    )
    spin_up_rule = (
        f"QDoubleSpinBox::up-arrow, QSpinBox::up-arrow {{ image: {chev_up}; width: 10px; height: 10px; }}"
        if chev_up else
        f"QDoubleSpinBox::up-arrow, QSpinBox::up-arrow {{ width: 0px; height: 0px;"
        f" border-left: 3px solid transparent; border-right: 3px solid transparent; border-bottom: 4px solid {TEXT_2}; }}"
    )
    spin_down_rule = (
        f"QDoubleSpinBox::down-arrow, QSpinBox::down-arrow {{ image: {chev_down}; width: 10px; height: 10px; }}"
        if chev_down else
        f"QDoubleSpinBox::down-arrow, QSpinBox::down-arrow {{ width: 0px; height: 0px;"
        f" border-left: 3px solid transparent; border-right: 3px solid transparent; border-top: 4px solid {TEXT_2}; }}"
    )
    spin_down_dis_rule = (
        f"QDoubleSpinBox::down-arrow:disabled, QSpinBox::down-arrow:disabled {{ image: {chev_down_dis}; }}"
        if chev_down_dis else ""
    )
    check_tick_rule = f"image: {tick};" if tick else ""
    check_minus_rule = f"image: {minus};" if minus else ""

    return f"""
/* ---------- Base ---------- */
* {{
    font-family: {FONT_FAMILY_QSS};
}}
QMainWindow, QDialog {{
    background: {BG};
    color: {TEXT};
    font-size: 9.5pt;
}}
QWidget {{
    color: {TEXT};
    font-size: 9.5pt;
}}
QWidget#workspace, QWidget#rightCol {{
    background: {BG};
}}
QLabel, QCheckBox, QRadioButton {{
    background: transparent;
}}

/* ---------- Label roles ---------- */
QLabel[role="hint"] {{
    color: {TEXT_2};
    font-size: 8.8pt;
}}
QLabel[role="caption"] {{
    color: {TEXT_3};
    font-size: 8.5pt;
}}
QLabel[role="info"] {{
    color: {ACCENT};
    background: {ACCENT_SOFT};
    border: 1px solid {ACCENT_BORDER};
    border-radius: 6px;
    padding: 6px 10px;
    font-size: 9pt;
}}
QLabel[role="warn"] {{
    color: {WARN};
    background: {WARN_SOFT};
    border: 1px solid {WARN_BORDER};
    border-radius: 6px;
    padding: 6px 10px;
    font-size: 9pt;
}}
QLabel[role="error"] {{
    color: {ERR};
    background: {ERR_SOFT};
    border: 1px solid {ERR_BORDER};
    border-radius: 6px;
    padding: 6px 10px;
    font-size: 9pt;
}}
QLabel[role="badge"] {{
    color: {TEXT_2};
    background: {BG};
    border: 1px solid {BORDER};
    border-radius: 6px;
    padding: 5px 10px;
    font-size: 8.8pt;
}}
QLabel[role="pageTitle"] {{
    color: {TEXT};
    font-size: 15pt;
    font-weight: 600;
}}
QLabel[role="pageDesc"] {{
    color: {TEXT_2};
    font-size: 9.2pt;
}}
QLabel[role="cardTitle"] {{
    color: {TEXT};
    font-size: 10.5pt;
    font-weight: 600;
}}
QLabel[role="coords"] {{
    color: {TEXT_3};
    font-family: {FONT_MONO_QSS};
    font-size: 8.6pt;
    padding: 0 6px;
}}
QLabel[role="plotHint"] {{
    color: {TEXT_3};
    font-size: 10pt;
    background: transparent;
}}

/* ---------- Sidebar ---------- */
QWidget#side {{
    background: {SIDEBAR};
    border-right: 1px solid {BORDER};
}}
QWidget#sideFooter {{
    background: transparent;
    border-top: 1px solid {BORDER};
}}
QListWidget#nav {{
    background: transparent;
    border: none;
    outline: 0;
    padding: 0px;
}}
QListWidget#nav::item {{
    background: transparent;
    border: none;
}}

/* ---------- Status bar & Update bar ---------- */
QStatusBar {{
    background: {BG};
    color: {TEXT_2};
    border-top: 1px solid {BORDER};
    font-size: 8.8pt;
    padding: 2px 12px;
}}
QStatusBar::item {{
    border: none;
}}
QWidget#updateBar {{
    background: {ACCENT_SOFT};
    border-bottom: 1px solid {ACCENT_BORDER};
}}
QWidget#updateBar QLabel {{
    background: transparent;
    color: {TEXT};
    font-weight: 600;
    font-size: 9.2pt;
}}
QWidget#updateBar QToolButton {{
    background: transparent;
    border: none;
    border-radius: 6px;
    padding: 4px;
}}
QWidget#updateBar QToolButton:hover {{
    background: #D0E9EC;
}}

/* ---------- Cards ---------- */
QFrame#card, QFrame[card="true"] {{
    background: {SURFACE};
    border: 1px solid {BORDER};
    border-radius: 10px;
}}
QFrame#floatingPopup {{
    background: {SURFACE};
    border: 1px solid {BORDER_STRONG};
    border-radius: 8px;
}}
QFrame#segmented {{
    background: {BG};
    border: 1px solid {BORDER};
    border-radius: 7px;
}}
QFrame#segmented QPushButton {{
    background: transparent;
    border: none;
    border-radius: 5px;
    color: {TEXT_2};
    min-height: 24px;
    height: 24px;
    padding: 0 10px;
    font-weight: 500;
}}
QFrame#segmented QPushButton:hover {{
    background: {NAV_HOVER};
    color: {TEXT};
}}
QFrame#segmented QPushButton:checked {{
    background: {SURFACE};
    color: {ACCENT};
    border: 1px solid {BORDER};
    font-weight: 600;
}}

/* ---------- Buttons ---------- */
QPushButton {{
    background: {SURFACE};
    border: 1px solid {BORDER_STRONG};
    border-radius: 6px;
    color: {TEXT};
    min-height: 28px;
    padding: 0 12px;
    font-weight: 500;
}}
QPushButton:hover {{
    background: {BUTTON_HOVER};
    border-color: #B4C1CF;
}}
QPushButton:pressed {{
    background: {BUTTON_PRESS};
}}
QPushButton:focus {{
    border-color: {ACCENT};
}}
QPushButton:disabled {{
    background: {DISABLED_BG};
    color: {DISABLED_TEXT};
    border-color: {BORDER};
}}
QPushButton#primary {{
    background: {ACCENT};
    border: 1px solid {ACCENT};
    color: #FFFFFF;
    font-weight: 600;
}}
QPushButton#primary:hover {{
    background: {ACCENT_HOVER};
    border-color: {ACCENT_HOVER};
}}
QPushButton#primary:pressed {{
    background: {ACCENT_PRESS};
    border-color: {ACCENT_PRESS};
}}
QPushButton#primary:disabled {{
    background: {PRIMARY_DISABLED};
    border-color: {PRIMARY_DISABLED};
    color: #FFFFFF;
}}
QPushButton[flat="true"], QToolButton[flat="true"] {{
    background: transparent;
    border: 1px solid transparent;
    border-radius: 6px;
    color: {TEXT_2};
    min-height: 28px;
    padding: 0 10px;
    font-weight: 500;
}}
QPushButton[flat="true"]:hover, QToolButton[flat="true"]:hover {{
    background: {NAV_HOVER};
    color: {TEXT};
}}
QPushButton[flat="true"]:pressed, QToolButton[flat="true"]:pressed {{
    background: #E2E8F0;
    color: {TEXT};
}}
QPushButton[flat="true"]:disabled, QToolButton[flat="true"]:disabled {{
    background: transparent;
    color: {DISABLED_TEXT};
}}
QToolButton#updateBtn {{
    background: transparent;
    border: 1px solid transparent;
    border-radius: 6px;
    color: {TEXT_2};
    min-height: 28px;
    padding: 0 22px 0 8px;
    font-size: 9pt;
    font-weight: 500;
}}
QToolButton#updateBtn:hover {{
    background: {NAV_HOVER};
    color: {TEXT};
}}
QToolButton#updateBtn:disabled {{
    color: {DISABLED_TEXT};
}}
QToolButton#updateBtn::menu-button {{
    border: none;
    background: transparent;
    width: 18px;
    border-radius: 0 6px 6px 0;
}}
QToolButton#updateBtn::menu-button:hover {{
    background: #E2E8F0;
}}
QToolButton#updateBtn::menu-arrow {{
    {f"image: {chev_down}; width: 10px; height: 10px;" if chev_down else "width: 8px; height: 8px;"}
}}
QToolButton[toolIcon="true"] {{
    background: transparent;
    border: 1px solid transparent;
    border-radius: 6px;
    min-width: 28px;
    min-height: 28px;
    max-width: 28px;
    max-height: 28px;
    padding: 0px;
}}
QToolButton[toolIcon="true"]:hover {{
    background: {NAV_HOVER};
}}
QToolButton[toolIcon="true"]:checked {{
    background: {ACCENT_SOFT};
    border-color: {ACCENT_BORDER};
}}
QPushButton[chip="true"] {{
    min-height: 24px;
    padding: 0 9px;
    font-size: 8.8pt;
    border-radius: 6px;
}}

/* ---------- Inputs ---------- */
QLineEdit, QComboBox, QDoubleSpinBox, QSpinBox {{
    background: {SURFACE};
    border: 1px solid {BORDER_STRONG};
    border-radius: 6px;
    color: {TEXT};
    min-height: 28px;
    padding: 0 8px;
    selection-background-color: {ACCENT_SOFT};
    selection-color: {TEXT};
}}
QLineEdit:focus, QComboBox:focus, QDoubleSpinBox:focus, QSpinBox:focus, QPlainTextEdit:focus {{
    border-color: {ACCENT};
}}
QLineEdit:disabled, QComboBox:disabled, QDoubleSpinBox:disabled, QSpinBox:disabled, QPlainTextEdit:disabled {{
    background: {DISABLED_BG};
    color: {DISABLED_TEXT};
    border-color: {BORDER};
}}
QPlainTextEdit {{
    background: {SURFACE};
    border: 1px solid {BORDER_STRONG};
    border-radius: 6px;
    color: {TEXT};
    padding: 6px 8px;
    selection-background-color: {ACCENT_SOFT};
    selection-color: {TEXT};
}}
QPlainTextEdit#logView {{
    background: transparent;
    border: none;
    border-radius: 0px;
    padding: 0px;
    font-family: {FONT_MONO_QSS};
    font-size: 9pt;
    color: {TEXT};
}}
QTextBrowser {{
    background: transparent;
    border: none;
    selection-background-color: {ACCENT_SOFT};
    selection-color: {TEXT};
}}

/* ---------- ComboBox ---------- */
QComboBox {{
    padding-right: 2px;
}}
QComboBox:hover:!disabled {{
    border-color: #B4C1CF;
}}
QComboBox::drop-down {{
    subcontrol-origin: padding;
    subcontrol-position: center right;
    width: 24px;
    border: none;
    background: transparent;
}}
{combo_arrow_rule}
{combo_arrow_dis_rule}
QComboBox QAbstractItemView {{
    background: {SURFACE};
    border: 1px solid {BORDER_STRONG};
    border-radius: 6px;
    padding: 4px;
    color: {TEXT};
    outline: 0;
    selection-background-color: {ACCENT_SOFT};
    selection-color: {TEXT};
}}
QComboBox QAbstractItemView::item {{
    min-height: 28px;
    padding: 2px 8px;
    border-radius: 4px;
}}
QComboBox QAbstractItemView::item:selected {{
    background: {ACCENT_SOFT};
    color: {TEXT};
}}
QComboBox QAbstractItemView::item:hover {{
    background: {NAV_HOVER};
}}

/* ---------- SpinBox ---------- */
QDoubleSpinBox, QSpinBox {{
    padding-right: 22px;
}}
QDoubleSpinBox:hover:!disabled, QSpinBox:hover:!disabled {{
    border-color: #B4C1CF;
}}
QDoubleSpinBox::up-button, QSpinBox::up-button {{
    subcontrol-origin: border;
    subcontrol-position: top right;
    width: 20px;
    border: none;
    background: transparent;
    border-top-right-radius: 5px;
    margin: 1px 1px 0 0;
}}
QDoubleSpinBox::down-button, QSpinBox::down-button {{
    subcontrol-origin: border;
    subcontrol-position: bottom right;
    width: 20px;
    border: none;
    background: transparent;
    border-bottom-right-radius: 5px;
    margin: 0 1px 1px 0;
}}
QDoubleSpinBox::up-button:hover, QSpinBox::up-button:hover,
QDoubleSpinBox::down-button:hover, QSpinBox::down-button:hover {{
    background: {NAV_HOVER};
}}
QDoubleSpinBox::up-button:pressed, QSpinBox::up-button:pressed,
QDoubleSpinBox::down-button:pressed, QSpinBox::down-button:pressed {{
    background: #DFE6EE;
}}
{spin_up_rule}
{spin_down_rule}
{spin_down_dis_rule}

/* ---------- CheckBox & RadioButton ---------- */
QCheckBox, QRadioButton {{
    spacing: 7px;
    color: {TEXT};
    min-height: 22px;
}}
QCheckBox:disabled, QRadioButton:disabled {{
    color: {DISABLED_TEXT};
}}
QCheckBox::indicator, QListWidget#fileList::indicator {{
    width: 16px;
    height: 16px;
    border: 1.5px solid {BORDER_STRONG};
    border-radius: 4px;
    background: {SURFACE};
}}
QCheckBox::indicator:hover:!disabled {{
    border-color: {ACCENT};
}}
QCheckBox::indicator:checked, QListWidget#fileList::indicator:checked {{
    background: {ACCENT};
    border-color: {ACCENT};
    {check_tick_rule}
}}
QCheckBox::indicator:checked:hover:!disabled {{
    background: {ACCENT_HOVER};
    border-color: {ACCENT_HOVER};
}}
QCheckBox::indicator:indeterminate {{
    background: {ACCENT};
    border-color: {ACCENT};
    {check_minus_rule}
}}
QCheckBox::indicator:disabled {{
    background: {DISABLED_BG};
    border-color: {BORDER};
}}

/* ---------- Slider ---------- */
QSlider::groove:horizontal {{
    height: 4px;
    background: {BORDER};
    border-radius: 2px;
}}
QSlider::sub-page:horizontal {{
    background: {ACCENT};
    border-radius: 2px;
}}
QSlider::handle:horizontal {{
    width: 14px;
    height: 14px;
    margin: -5px 0;
    border-radius: 7px;
    background: {ACCENT};
    border: 2px solid {SURFACE};
}}
QSlider::handle:horizontal:hover {{
    background: {ACCENT_HOVER};
}}

/* ---------- ScrollBars ---------- */
QScrollArea {{
    background: transparent;
    border: none;
}}
QScrollArea > QWidget > QWidget {{
    background: transparent;
}}
QScrollBar:vertical {{
    background: transparent;
    width: 10px;
    margin: 2px 0;
    border: none;
}}
QScrollBar:horizontal {{
    background: transparent;
    height: 10px;
    margin: 0 2px;
    border: none;
}}
QScrollBar::handle:vertical {{
    background: {BORDER_STRONG};
    min-height: 28px;
    border-radius: 3px;
    margin: 0 2px;
}}
QScrollBar::handle:horizontal {{
    background: {BORDER_STRONG};
    min-width: 28px;
    border-radius: 3px;
    margin: 2px 0;
}}
QScrollBar::handle:vertical:hover, QScrollBar::handle:horizontal:hover {{
    background: {SCROLL_HOVER};
}}
QScrollBar::add-line, QScrollBar::sub-line,
QScrollBar::add-page, QScrollBar::sub-page {{
    background: none;
    border: none;
    width: 0px;
    height: 0px;
}}
QAbstractScrollArea::corner {{
    background: transparent;
    border: none;
}}

/* ---------- Tables & Lists ---------- */
QTableWidget, QTableView {{
    background: {SURFACE};
    border: none;
    color: {TEXT};
    outline: 0;
    gridline-color: {ROW_LINE};
    selection-background-color: {ACCENT_SOFT};
    selection-color: {TEXT};
}}
QTableWidget::item, QTableView::item {{
    padding: 0 8px;
    border: none;
    border-bottom: 1px solid {ROW_LINE};
}}
QTableWidget::item:selected, QTableView::item:selected {{
    background: {ACCENT_SOFT};
    color: {TEXT};
}}
QTableWidget::item:focus, QTableView::item:focus {{
    outline: none;
    border: none;
    border-bottom: 1px solid {ROW_LINE};
}}
QHeaderView {{
    background: {SURFACE};
    border: none;
}}
QHeaderView::section {{
    background: {SURFACE};
    color: {TEXT_2};
    font-weight: 600;
    font-size: 9pt;
    border: none;
    border-bottom: 1px solid {BORDER};
    padding: 6px 11px;
}}
QListWidget#fileList {{
    background: {SURFACE};
    border: 1px solid {BORDER};
    border-radius: 6px;
    outline: 0;
    padding: 2px;
}}
QListWidget#fileList::item {{
    padding: 4px 6px;
    border-radius: 4px;
    color: {TEXT};
}}
QListWidget#fileList::item:hover {{
    background: {NAV_HOVER};
}}
QListWidget#fileList::item:selected {{
    background: {ACCENT_SOFT};
    color: {TEXT};
}}

/* ---------- Tabs ---------- */
QTabWidget::pane {{
    border: none;
    border-top: 1px solid {BORDER};
    background: {SURFACE};
    margin-top: -1px;
}}
QTabBar {{
    background: transparent;
}}
QTabBar::tab {{
    background: transparent;
    color: {TEXT_2};
    border: none;
    border-bottom: 2px solid transparent;
    padding: 8px 14px;
    margin-right: 4px;
    font-weight: 500;
}}
QTabBar::tab:hover:!selected {{
    color: {TEXT};
}}
QTabBar::tab:selected {{
    color: {ACCENT};
    border-bottom: 2px solid {ACCENT};
    font-weight: 600;
}}

/* ---------- ProgressBar ---------- */
QProgressBar {{
    background: {BORDER};
    border: none;
    border-radius: 2px;
    max-height: 4px;
    min-height: 4px;
}}
QProgressBar::chunk {{
    background: {ACCENT};
    border-radius: 2px;
}}

/* ---------- Splitter ---------- */
QSplitter::handle {{
    background: transparent;
}}
QSplitter::handle:horizontal {{
    width: 8px;
    border-left: 3px solid transparent;
    border-right: 3px solid transparent;
}}
QSplitter::handle:vertical {{
    height: 8px;
    border-top: 3px solid transparent;
    border-bottom: 3px solid transparent;
}}
QSplitter::handle:horizontal:hover, QSplitter::handle:vertical:hover {{
    background: {BORDER_STRONG};
}}

/* ---------- Menus & ToolTips ---------- */
QMenu {{
    background: {SURFACE};
    border: 1px solid {BORDER_STRONG};
    border-radius: 8px;
    padding: 4px;
    color: {TEXT};
}}
QMenu::item {{
    padding: 6px 20px 6px 12px;
    border-radius: 5px;
}}
QMenu::item:selected {{
    background: {ACCENT_SOFT};
    color: {TEXT};
}}
QMenu::separator {{
    height: 1px;
    background: {BORDER};
    margin: 4px 8px;
}}
QToolTip {{
    background: {SURFACE};
    color: {TEXT};
    border: 1px solid {BORDER_STRONG};
    border-radius: 5px;
    padding: 4px 8px;
    font-size: 8.8pt;
}}
"""


QSS = build_qss()


def build_palette() -> QPalette:
    pal = QPalette()
    bg = QColor(BG)
    surf = QColor(SURFACE)
    txt = QColor(TEXT)
    txt2 = QColor(TEXT_2)
    dis = QColor(DISABLED_TEXT)
    acc = QColor(ACCENT)
    acc_soft = QColor(ACCENT_SOFT)

    pal.setColor(QPalette.ColorRole.Window, bg)
    pal.setColor(QPalette.ColorRole.WindowText, txt)
    pal.setColor(QPalette.ColorRole.Base, surf)
    pal.setColor(QPalette.ColorRole.AlternateBase, QColor(BG))
    pal.setColor(QPalette.ColorRole.ToolTipBase, surf)
    pal.setColor(QPalette.ColorRole.ToolTipText, txt)
    pal.setColor(QPalette.ColorRole.Text, txt)
    pal.setColor(QPalette.ColorRole.Button, surf)
    pal.setColor(QPalette.ColorRole.ButtonText, txt)
    pal.setColor(QPalette.ColorRole.BrightText, QColor("#FFFFFF"))
    pal.setColor(QPalette.ColorRole.Highlight, acc_soft)
    pal.setColor(QPalette.ColorRole.HighlightedText, txt)
    pal.setColor(QPalette.ColorRole.Link, acc)
    pal.setColor(QPalette.ColorRole.LinkVisited, QColor(ACCENT_PRESS))
    pal.setColor(QPalette.ColorRole.PlaceholderText, QColor(TEXT_3))

    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.WindowText, dis)
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text, dis)
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText, dis)
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Highlight, QColor(BORDER))
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.HighlightedText, txt2)
    return pal


def apply_theme(app: QApplication) -> None:
    """Apply Fusion style, matching QPalette, base font, and the QSS stylesheet."""
    app.setStyle("Fusion")
    f = QFont("Microsoft YaHei UI")
    f.setPointSizeF(9.5)
    app.setFont(f)
    app.setPalette(build_palette())
    global QSS
    QSS = build_qss()
    app.setStyleSheet(QSS)


def summary_css() -> str:
    """CSS for in-page HTML summaries (COHP overview, Gamma overview)."""
    return f"""
body {{
    color: {TEXT};
    font-family: "Microsoft YaHei UI", "Segoe UI";
    font-size: 9.4pt;
    line-height: 145%;
}}
h3 {{
    color: {TEXT};
    font-size: 11.5pt;
    font-weight: 600;
    margin-top: 2px;
    margin-bottom: 8px;
}}
h4 {{
    color: {TEXT_2};
    font-size: 9.6pt;
    font-weight: 600;
    margin-top: 14px;
    margin-bottom: 6px;
}}
p, li {{
    line-height: 145%;
    margin-top: 4px;
    margin-bottom: 5px;
}}
code {{
    font-family: "Cascadia Mono", "Consolas", monospace;
    font-size: 8.8pt;
    background-color: {BG};
    color: {TEXT};
}}
table {{
    border-collapse: collapse;
    margin-top: 6px;
    margin-bottom: 10px;
}}
td {{
    border-bottom: 1px solid {ROW_LINE};
    padding: 5px 10px 5px 4px;
    vertical-align: top;
}}
th {{
    color: {TEXT_2};
    font-weight: 600;
    border-bottom: 1px solid {BORDER};
    padding: 5px 10px 5px 4px;
    text-align: left;
}}
"""
