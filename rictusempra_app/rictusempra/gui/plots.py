"""Interactive speciation plots (pyqtgraph).

All plots share one draggable pH cursor; dragging it emits ``phChanged`` and
the main window propagates the value to every view (no recomputation - the
populations are analytic functions of pH once the free energies are known).
"""
from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont

from . import theme
from .theme import OTHER, PH_LINE, charge_color, qcolor


def _style_axes(pw: pg.PlotWidget, ylab: str, yrange=(0, 100)):
    pi = pw.getPlotItem()
    pi.showGrid(x=True, y=True, alpha=0.15)
    pi.setLabel("bottom", "pH")
    pi.setLabel("left", ylab)
    pi.setXRange(0, 14, padding=0.01)
    if yrange:
        pi.setYRange(*yrange, padding=0.02)
    pi.getViewBox().setMouseEnabled(x=True, y=False)
    pi.getViewBox().setLimits(xMin=-0.5, xMax=14.5)
    for ax in ("bottom", "left"):
        pi.getAxis(ax).setTickFont(QFont("Segoe UI", 9))


class _PHPlot(pg.PlotWidget):
    phChanged = Signal(float)
    hovered = Signal(int)          # node index (or -1)
    clicked = Signal(int)

    def __init__(self, ylab: str, yrange=(0, 100), parent=None):
        super().__init__(parent=parent)
        _style_axes(self, ylab, yrange)
        self.ph_line = pg.InfiniteLine(7.4, angle=90, movable=True,
                                       pen=pg.mkPen(PH_LINE, width=2, style=Qt.DashLine),
                                       hoverPen=pg.mkPen(PH_LINE, width=3),
                                       label="pH {value:.2f}",
                                       labelOpts={"position": 0.96, "color": PH_LINE, "fill": (255, 255, 255, 200)})
        self.ph_line.setZValue(50)
        self.ph_line.sigPositionChanged.connect(self._line_moved)
        self.addItem(self.ph_line, ignoreBounds=True)
        self.tip = pg.TextItem("", anchor=(0, 1), color="k", fill=(255, 255, 255, 230),
                               border=pg.mkPen("#888"))
        self.tip.setZValue(100)
        self.tip.hide()
        self.addItem(self.tip, ignoreBounds=True)
        self.scene().sigMouseMoved.connect(self._mouse_moved)
        self.scene().sigMouseClicked.connect(self._mouse_clicked)
        self._lock = False
        self.res = None

    def _line_moved(self):
        if self._lock:
            return
        v = float(np.clip(self.ph_line.value(), 0, 14))
        self.phChanged.emit(v)

    def set_ph(self, ph: float):
        self._lock = True
        self.ph_line.setValue(ph)
        self._lock = False

    def _mouse_moved(self, pos):
        if self.res is None or not self.sceneBoundingRect().contains(pos):
            self.tip.hide()
            return
        p = self.getPlotItem().vb.mapSceneToView(pos)
        txt, node = self.describe(float(p.x()), float(p.y()))
        if not txt:
            self.tip.hide()
            self.hovered.emit(-1)
            return
        self.tip.setHtml(txt)
        self.tip.setPos(p.x(), p.y())
        self.tip.show()
        self.hovered.emit(node)

    def _mouse_clicked(self, ev):
        if self.res is None:
            return
        p = self.getPlotItem().vb.mapSceneToView(ev.scenePos())
        _, node = self.describe(float(p.x()), float(p.y()))
        if node >= 0:
            self.clicked.emit(node)

    def describe(self, x, y):  # pragma: no cover - overridden
        return "", -1


class SpeciationPlot(_PHPlot):
    """Microstate populations vs pH (lines + 90% bands, or stacked areas)."""

    def __init__(self, parent=None):
        super().__init__("População (%)", (0, 100), parent)
        self.mode = "lines"
        self.show_bands = True
        self.top_n = 10
        self.colors = {}
        self.legend = self.getPlotItem().addLegend(offset=(-10, 10), labelTextSize="9pt")
        self.highlight = -1
        self.focus = -1            # curve that gets the uncertainty band

    def set_result(self, res, colors):
        self.res, self.colors = res, colors
        self.redraw()

    def redraw(self):
        pi = self.getPlotItem()
        for it in list(pi.items):
            if it not in (self.ph_line, self.tip):
                pi.removeItem(it)
        self.legend.clear()
        if self.res is None:
            return
        th = self.res.thermo
        ph = th.ph
        order = list(reversed(th.pop.max(axis=0).argsort()))
        shown = [i for i in order[: self.top_n] if th.pop[:, i].max() > 0.005]
        rest = [i for i in order if i not in shown]
        if self.mode == "stacked":
            # stacked by charge then free energy, so charge blocks stay contiguous
            seq = sorted(shown, key=lambda i: (-self.res.net.nodes[i].charge, th.g[i]))
            base = np.zeros_like(ph)
            series = [(i, th.pop[:, i] * 100) for i in seq]
            if rest:
                series.append((-1, th.pop[:, rest].sum(axis=1) * 100))
            for i, y in series:
                top = base + y
                c = self.colors.get(i, OTHER) if i >= 0 else OTHER
                lo_c = pg.PlotDataItem(ph, base, pen=pg.mkPen(None))
                hi_c = pg.PlotDataItem(ph, top, pen=pg.mkPen(qcolor(c), width=1))
                fill = pg.FillBetweenItem(lo_c, hi_c, brush=qcolor(c, 170))
                self.addItem(lo_c); self.addItem(hi_c); self.addItem(fill)
                name = self.res.net.nodes[i].label if i >= 0 else "outros"
                self.legend.addItem(hi_c, self._legend_name(i))
                base = top
        else:
            focus = self.highlight if self.highlight >= 0 else self.focus
            for i in shown:
                c = self.colors.get(i, OTHER)
                width = 4 if i == self.highlight else 2.2
                if self.show_bands and i == focus:
                    lo = pg.PlotDataItem(ph, th.pop_lo[:, i] * 100, pen=pg.mkPen(None))
                    hi = pg.PlotDataItem(ph, th.pop_hi[:, i] * 100, pen=pg.mkPen(None))
                    self.addItem(lo); self.addItem(hi)
                    self.addItem(pg.FillBetweenItem(lo, hi, brush=qcolor(c, 70)))
                cur = pg.PlotDataItem(ph, th.pop[:, i] * 100, pen=pg.mkPen(qcolor(c), width=width))
                self.addItem(cur)
                self.legend.addItem(cur, self._legend_name(i))
            if rest and th.pop[:, rest].sum(axis=1).max() > 0.005:
                y = th.pop[:, rest].sum(axis=1) * 100
                cur = pg.PlotDataItem(ph, y, pen=pg.mkPen(OTHER, width=1.5, style=Qt.DotLine))
                self.addItem(cur)
                self.legend.addItem(cur, f"outros ({len(rest)})")
        # macro pKa ticks
        for _, pk in th.macro_pkas():
            if 0 <= pk <= 14:
                tick = pg.InfiniteLine(pk, angle=90, pen=pg.mkPen("#888", width=1, style=Qt.DotLine),
                                       label=f"{pk:.2f}", labelOpts={"position": 0.04, "color": theme.MUTED})
                self.addItem(tick, ignoreBounds=True)

    def _legend_name(self, i):
        if i < 0:
            return "outros"
        n = self.res.net.nodes[i]
        return f"{n.label}  (q={n.charge:+d})"

    def describe(self, x, y):
        th = self.res.thermo
        if not (0 <= x <= 14):
            return "", -1
        k = int(np.clip(np.searchsorted(th.ph, x), 0, len(th.ph) - 1))
        p = th.pop[k] * 100
        if self.mode == "stacked":
            th_seq = sorted(range(len(p)), key=lambda i: (-self.res.net.nodes[i].charge, th.g[i]))
            acc = 0.0
            node = -1
            for i in th_seq:
                acc += p[i]
                if y <= acc:
                    node = i
                    break
        else:
            node = int(np.argmin(np.abs(p - y)))
            if abs(p[node] - y) > 6:
                node = -1
        if node < 0:
            return "", -1
        n = self.res.net.nodes[node]
        lo, hi = th.pop_lo[k, node] * 100, th.pop_hi[k, node] * 100
        txt = (f"<b>{n.label}</b> &nbsp; carga {n.charge:+d}<br>pH {th.ph[k]:.2f}: "
               f"<b>{p[node]:.1f}%</b> &nbsp;<span style='color:#666'>(90%: {lo:.1f}–{hi:.1f})</span>"
               f"<br><span style='font-family:Consolas;font-size:8pt'>{n.smiles}</span>")
        return txt, node


class ChargePlot(_PHPlot):
    """Net-charge state fractions + mean charge (right axis) + pI."""

    def __init__(self, parent=None):
        super().__init__("Fração por carga líquida (%)", (0, 100), parent)
        self.legend = self.getPlotItem().addLegend(offset=(-10, 10), labelTextSize="9pt")
        pi = self.getPlotItem()
        self.vb2 = pg.ViewBox()
        pi.showAxis("right")
        pi.scene().addItem(self.vb2)
        pi.getAxis("right").linkToView(self.vb2)
        pi.getAxis("right").setLabel("Carga média ⟨z⟩")
        self.vb2.setXLink(pi)
        pi.vb.sigResized.connect(lambda: self.vb2.setGeometry(pi.vb.sceneBoundingRect()))

    def set_result(self, res, colors=None):
        self.res = res
        pi = self.getPlotItem()
        for it in list(pi.items):
            if it not in (self.ph_line, self.tip):
                pi.removeItem(it)
        self.vb2.clear()
        self.legend.clear()
        th = res.thermo
        for q, y in th.charge_fractions().items():
            if y.max() < 0.005:
                continue
            cur = pg.PlotDataItem(th.ph, y * 100, pen=pg.mkPen(charge_color(q), width=2.5))
            self.addItem(cur)
            self.legend.addItem(cur, f"z = {q:+d}")
        z = th.mean_charge()
        zl = pg.PlotDataItem(th.ph, z, pen=pg.mkPen(theme.FG, width=2, style=Qt.DashDotLine))
        self.vb2.addItem(zl)
        self.legend.addItem(zl, "⟨z⟩")
        zmin, zmax = float(z.min()), float(z.max())
        self.vb2.setYRange(min(zmin, -0.5) - 0.2, max(zmax, 0.5) + 0.2)
        pI = th.isoelectric_point()
        if pI is not None:
            self.addItem(pg.InfiniteLine(pI, angle=90, pen=pg.mkPen("#2CA02C", width=1.5),
                                         label=f"pI {pI:.2f}", labelOpts={"position": 0.9, "color": "#2CA02C"}),
                         ignoreBounds=True)

    def describe(self, x, y):
        th = self.res.thermo
        if not (0 <= x <= 14):
            return "", -1
        k = int(np.clip(np.searchsorted(th.ph, x), 0, len(th.ph) - 1))
        rows = [f"<b>pH {th.ph[k]:.2f}</b> &nbsp; ⟨z⟩ = {th.mean_charge()[k]:+.2f}"]
        for q, f in th.charge_fractions().items():
            if f[k] > 0.001:
                rows.append(f"z={q:+d}: {f[k] * 100:.1f}%")
        return "<br>".join(rows), -1


class SitePlot(_PHPlot):
    """Coupled per-site protonation fraction (solid) vs. independent-site
    Henderson-Hasselbalch with the site's apparent pKa (dashed)."""

    def __init__(self, parent=None):
        super().__init__("Fração protonada do sítio (%)", (0, 100), parent)
        self.legend = self.getPlotItem().addLegend(offset=(-10, 10), labelTextSize="9pt")
        self.site_colors = {}

    def set_result(self, res, colors=None):
        from .theme import PALETTE
        self.res = res
        pi = self.getPlotItem()
        for it in list(pi.items):
            if it not in (self.ph_line, self.tip):
                pi.removeItem(it)
        self.legend.clear()
        th = res.thermo
        self.apparent = {}
        for k, a in enumerate(res.net.site_atoms):
            c = PALETTE[k % len(PALETTE)]
            self.site_colors[a] = c
            f = th.site_fraction_protonated(a)
            cur = pg.PlotDataItem(th.ph, f * 100, pen=pg.mkPen(c, width=2.5))
            self.addItem(cur)
            lab = res.net.site_labels.get(a, str(a))
            # apparent pKa where the coupled curve crosses 50%
            s = np.sign(f - 0.5)
            cr = np.where(np.diff(s) != 0)[0]
            if len(cr):
                j = cr[0]
                pk = float(th.ph[j] + (0.5 - f[j]) * (th.ph[j + 1] - th.ph[j]) / (f[j + 1] - f[j]))
                self.apparent[a] = pk
                hh = 1.0 / (1.0 + 10 ** (th.ph - pk))
                self.addItem(pg.PlotDataItem(th.ph, hh * 100, pen=pg.mkPen(c, width=1, style=Qt.DashLine)))
                lab += f"  pKa_app {pk:.2f}"
            self.legend.addItem(cur, lab)

    def describe(self, x, y):
        th = self.res.thermo
        if not (0 <= x <= 14):
            return "", -1
        k = int(np.clip(np.searchsorted(th.ph, x), 0, len(th.ph) - 1))
        rows = [f"<b>pH {th.ph[k]:.2f}</b>"]
        for a in self.res.net.site_atoms:
            f = th.site_fraction_protonated(a)[k]
            rows.append(f"{self.res.net.site_labels.get(a)}: {f * 100:.1f}% protonado")
        return "<br>".join(rows), -1


class TautomerPlot(_PHPlot):
    def __init__(self, parent=None):
        super().__init__("Tautômero (% das formas neutras)", (0, 100), parent)
        self.legend = self.getPlotItem().addLegend(offset=(-10, 10), labelTextSize="9pt")

    def set_result(self, res, colors=None):
        from .theme import PALETTE
        self.res = res
        pi = self.getPlotItem()
        for it in list(pi.items):
            if it not in (self.ph_line, self.tip):
                pi.removeItem(it)
        self.legend.clear()
        th = res.thermo
        for t, f in th.tautomer_fractions().items():
            c = PALETTE[t % len(PALETTE)]
            cur = pg.PlotDataItem(th.ph, f * 100, pen=pg.mkPen(c, width=2.5))
            self.addItem(cur)
            self.legend.addItem(cur, f"T{t + 1}")

    def describe(self, x, y):
        from rdkit import Chem
        th = self.res.thermo
        k = int(np.clip(np.searchsorted(th.ph, x), 0, len(th.ph) - 1))
        rows = [f"<b>pH {th.ph[k]:.2f}</b>"]
        for t, f in th.tautomer_fractions().items():
            rows.append(f"T{t + 1}: {f[k] * 100:.1f}% &nbsp;<span style='font-family:Consolas;font-size:8pt'>"
                        f"{Chem.MolToSmiles(self.res.net.tautomers[t])}</span>")
        return "<br>".join(rows), -1


class LogDPlot(_PHPlot):
    def __init__(self, parent=None):
        super().__init__("logD (octanol/água)", None, parent)

    def set_result(self, res, colors=None):
        self.res = res
        pi = self.getPlotItem()
        for it in list(pi.items):
            if it not in (self.ph_line, self.tip):
                pi.removeItem(it)
        th = res.thermo
        y = th.logd(res.logp)
        self.addItem(pg.PlotDataItem(th.ph, y, pen=pg.mkPen("#0B5CAD", width=2.5)))
        self.addItem(pg.InfiniteLine(res.logp, angle=0, pen=pg.mkPen(theme.MUTED, style=Qt.DotLine),
                                     label=f"logP {res.logp:.2f}", labelOpts={"position": 0.05}),
                     ignoreBounds=True)
        self.getPlotItem().setYRange(float(min(y.min(), res.logp - 1)), float(res.logp + 0.5))

    def describe(self, x, y):
        th = self.res.thermo
        k = int(np.clip(np.searchsorted(th.ph, x), 0, len(th.ph) - 1))
        return f"pH {th.ph[k]:.2f}: logD = {th.logd(self.res.logp)[k]:.2f}", -1
