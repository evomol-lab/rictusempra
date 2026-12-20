"""Colours and Qt styling."""
from __future__ import annotations

from PySide6.QtGui import QColor, QPalette

# Qualitative palette (Okabe-Ito first, then a tab20-like extension); the most
# populated microstates get the most distinguishable colours.
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#7F3C8D",
           "#F0E442", "#3969AC", "#E73F74", "#11A579", "#F2B701", "#80BA5A", "#A5AA99",
           "#008695", "#CF1C90", "#4B4B8F", "#F97B72", "#66C5CC", "#B497E7"]
OTHER = "#9A9A9A"
CHARGE_COLORS = {-3: "#08306B", -2: "#2171B5", -1: "#6BAED6", 0: "#5E5E5E",
                 1: "#FC9272", 2: "#EF3B2C", 3: "#99000D"}
PH_LINE = "#E41A1C"
DARK = False
FG = "#222222"
MUTED = "#666666"
GRID = 0.15


def charge_color(q: int) -> str:
    return CHARGE_COLORS.get(max(-3, min(3, q)), "#000000")


def node_colors(thermo, top: int = len(PALETTE)) -> dict[int, str]:
    order = list(reversed(thermo.pop.max(axis=0).argsort()))
    cols = {}
    for r, i in enumerate(order):
        cols[int(i)] = PALETTE[r] if r < top else OTHER
    return cols


def qcolor(hex_: str, alpha: int = 255) -> QColor:
    c = QColor(hex_)
    c.setAlpha(alpha)
    return c


STYLE = """
QWidget { font-size: 10pt; }
QGroupBox { font-weight: 600; border: 1px solid palette(mid); border-radius: 6px; margin-top: 10px; padding-top: 6px; }
QGroupBox::title { subcontrol-origin: margin; left: 8px; padding: 0 4px; }
QPushButton#primary { background: #0B5CAD; color: white; font-weight: 600; padding: 7px 14px; border-radius: 5px; }
QPushButton#primary:hover { background: #0A4F94; }
QPushButton#primary:disabled { background: #8AA7C4; }
QLabel#h1 { font-size: 15pt; font-weight: 700; }
QLabel#muted { color: palette(placeholder-text); }
QLabel#metric { font-size: 13pt; font-weight: 700; }
QFrame#card { border: 1px solid palette(mid); border-radius: 8px; background: palette(base); }
QTabBar::tab { padding: 6px 12px; }
"""


def apply_palette(app, dark: bool | None = None):
    global DARK, FG, MUTED
    from PySide6.QtCore import Qt
    app.setStyle("Fusion")
    import os
    if dark is None and os.environ.get("RICTUSEMPRA_THEME") in ("light", "dark"):
        dark = os.environ["RICTUSEMPRA_THEME"] == "dark"
    if dark is None:
        try:
            dark = app.styleHints().colorScheme() == Qt.ColorScheme.Dark
        except Exception:
            dark = False
    DARK = bool(dark)
    FG, MUTED = ("#E6E6E6", "#A8A8A8") if DARK else ("#222222", "#666666")
    import pyqtgraph as pg
    pg.setConfigOptions(antialias=True, background=None, foreground=FG)
    if dark:
        p = QPalette()
        p.setColor(QPalette.Window, QColor(37, 39, 43))
        p.setColor(QPalette.WindowText, QColor(230, 230, 230))
        p.setColor(QPalette.Base, QColor(28, 30, 33))
        p.setColor(QPalette.AlternateBase, QColor(45, 47, 52))
        p.setColor(QPalette.Text, QColor(230, 230, 230))
        p.setColor(QPalette.Button, QColor(50, 52, 57))
        p.setColor(QPalette.ButtonText, QColor(230, 230, 230))
        p.setColor(QPalette.Highlight, QColor(11, 92, 173))
        p.setColor(QPalette.HighlightedText, QColor(255, 255, 255))
        p.setColor(QPalette.ToolTipBase, QColor(50, 52, 57))
        p.setColor(QPalette.ToolTipText, QColor(230, 230, 230))
        p.setColor(QPalette.Mid, QColor(70, 72, 78))
        app.setPalette(p)
    else:
        try:  # Qt >= 6.8: stop the platform dark scheme from leaking into Fusion
            app.styleHints().setColorScheme(Qt.ColorScheme.Light)
        except Exception:
            pass
        p = QPalette()
        p.setColor(QPalette.Window, QColor(244, 245, 247))
        p.setColor(QPalette.WindowText, QColor(34, 34, 34))
        p.setColor(QPalette.Base, QColor(255, 255, 255))
        p.setColor(QPalette.AlternateBase, QColor(238, 240, 243))
        p.setColor(QPalette.Text, QColor(34, 34, 34))
        p.setColor(QPalette.PlaceholderText, QColor(110, 110, 110))
        p.setColor(QPalette.Button, QColor(232, 234, 238))
        p.setColor(QPalette.ButtonText, QColor(34, 34, 34))
        p.setColor(QPalette.Highlight, QColor(11, 92, 173))
        p.setColor(QPalette.HighlightedText, QColor(255, 255, 255))
        p.setColor(QPalette.ToolTipBase, QColor(255, 255, 240))
        p.setColor(QPalette.ToolTipText, QColor(34, 34, 34))
        p.setColor(QPalette.Mid, QColor(200, 203, 208))
        app.setPalette(p)
    app.setStyleSheet(STYLE + ("QSvgWidget#mol { background: white; border-radius: 8px; }"))
