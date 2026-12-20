"""Microstate network graph: columns = protons removed, node area = population."""
from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QFont, QPainter, QPen
from PySide6.QtWidgets import (QGraphicsEllipseItem, QGraphicsLineItem, QGraphicsScene,
                               QGraphicsSimpleTextItem, QGraphicsView)

from . import theme
from .theme import OTHER, qcolor


class _Node(QGraphicsEllipseItem):
    def __init__(self, idx, view):
        super().__init__()
        self.idx, self.view = idx, view
        self.setAcceptHoverEvents(True)
        self.setCursor(Qt.PointingHandCursor)
        self.setZValue(10)

    def hoverEnterEvent(self, ev):
        self.view.nodeHovered.emit(self.idx)
        super().hoverEnterEvent(ev)

    def mousePressEvent(self, ev):
        self.view.nodeClicked.emit(self.idx)
        super().mousePressEvent(ev)


class NetworkView(QGraphicsView):
    nodeHovered = Signal(int)
    nodeClicked = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setScene(QGraphicsScene(self))
        self.setRenderHint(QPainter.Antialiasing)
        self.setDragMode(QGraphicsView.ScrollHandDrag)
        self.res = None
        self.items: dict[int, _Node] = {}
        self.pos: dict[int, QPointF] = {}
        self.colors = {}
        self.min_pop = 1e-4

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        if self.res is not None and not getattr(self, "_user_zoom", False):
            self.fitInView(self.scene().sceneRect(), Qt.KeepAspectRatio)

    def showEvent(self, ev):
        super().showEvent(ev)
        if self.res is not None and not getattr(self, "_user_zoom", False):
            self.fitInView(self.scene().sceneRect(), Qt.KeepAspectRatio)

    def wheelEvent(self, ev):
        self._user_zoom = True
        f = 1.15 if ev.angleDelta().y() > 0 else 1 / 1.15
        self.scale(f, f)

    def set_result(self, res, colors):
        self.res, self.colors = res, colors
        self._user_zoom = False
        sc = self.scene()
        sc.clear()
        self.items.clear()
        th = res.thermo
        relevant = [n.idx for n in res.net.nodes if th.pop[:, n.idx].max() >= self.min_pop]
        rel = set(relevant)
        max_h = max(n.n_h for n in res.net.nodes)
        cols: dict[int, list[int]] = {}
        for i in relevant:
            cols.setdefault(max_h - res.net.nodes[i].n_h, []).append(i)
        dx, dy = 150.0, 92.0
        for c, members in cols.items():
            members.sort(key=lambda i: (res.net.nodes[i].charge, th.g[i]))
            for r, i in enumerate(members):
                self.pos[i] = QPointF(c * dx, (r - (len(members) - 1) / 2) * dy)
            lab = QGraphicsSimpleTextItem(f"−{c} H⁺" if c else "mais protonado")
            lab.setFont(QFont("Segoe UI", 10, QFont.Bold))
            lab.setBrush(QColor(theme.MUTED))
            lab.setPos(c * dx - 30, -(max(len(m) for m in cols.values()) / 2 + 0.6) * dy)
            sc.addItem(lab)
        for e in res.net.edges:
            if e.i not in rel or e.j not in rel:
                continue
            a, b = self.pos[e.i], self.pos[e.j]
            if e.kind == "prot":
                pen = QPen(QColor("#9AA5B1"), 1.6)
            else:
                pen = QPen(QColor("#C77CFF"), 1.4, Qt.DashLine)
            ln = QGraphicsLineItem(a.x(), a.y(), b.x(), b.y())
            ln.setPen(pen)
            ln.setZValue(1)
            sc.addItem(ln)
            v = th.edge_pka.get((e.i, e.j))
            if v is not None and e.kind == "prot":
                t = QGraphicsSimpleTextItem(f"{v:.1f}")
                t.setFont(QFont("Segoe UI", 9))
                t.setBrush(QColor(theme.MUTED))
                # label at 30 % from the protonated end: avoids collisions where edges cross
                pa, pb = (a, b) if res.net.nodes[e.i].n_h >= res.net.nodes[e.j].n_h else (b, a)
                mid = pa + (pb - pa) * 0.30
                t.setPos(mid.x() - 10, mid.y() - 16)
                t.setZValue(2)
                sc.addItem(t)
        for i in relevant:
            n = res.net.nodes[i]
            it = _Node(i, self)
            it.setToolTip(f"{n.label}  q={n.charge:+d}\n{n.smiles}")
            sc.addItem(it)
            self.items[i] = it
            t = QGraphicsSimpleTextItem(n.label)
            t.setFont(QFont("Segoe UI", 10, QFont.Bold))
            t.setBrush(QColor(theme.FG))
            p = self.pos[i]
            t.setPos(p.x() - 10, p.y() + 34)
            sc.addItem(t)
        sc.setSceneRect(sc.itemsBoundingRect().adjusted(-60, -60, 60, 60))
        self.set_ph(7.4)
        self.fitInView(sc.sceneRect(), Qt.KeepAspectRatio)

    def set_ph(self, ph: float, selected: int = -1):
        if self.res is None:
            return
        p = self.res.thermo.populations_at(ph)
        for i, it in self.items.items():
            r = 7 + 28 * math.sqrt(max(p[i], 0.0))
            c = self.pos[i]
            it.setRect(QRectF(c.x() - r, c.y() - r, 2 * r, 2 * r))
            col = self.colors.get(i, OTHER)
            it.setBrush(QBrush(qcolor(col, 220 if p[i] > 0.01 else 90)))
            it.setPen(QPen(QColor(theme.FG) if i == selected else QColor("#ffffff"), 3 if i == selected else 1.5))
            it.setToolTip(f"{self.res.net.nodes[i].label}  q={self.res.net.nodes[i].charge:+d}  "
                          f"{p[i] * 100:.1f}% @ pH {ph:.2f}\n{self.res.net.nodes[i].smiles}")
