"""2D depictions (RDKit SVG -> Qt)."""
from __future__ import annotations

from functools import lru_cache

from PySide6.QtCore import QByteArray, QSize, Qt
from PySide6.QtGui import QImage, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtSvgWidgets import QSvgWidget
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D


def _hex_to_rgb(h: str):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))


def mol_svg(mol: Chem.Mol, w: int = 360, h: int = 280, highlight: dict | None = None,
            notes: dict | None = None, template: Chem.Mol | None = None) -> str:
    m = Chem.Mol(mol)
    if template is not None and template.GetNumConformers():
        try:
            rdDepictor.GenerateDepictionMatching2DStructure(m, template)
        except Exception:
            rdDepictor.Compute2DCoords(m)
    else:
        rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    o = d.drawOptions()
    o.addStereoAnnotation = False
    o.clearBackground = True
    o.setBackgroundColour((1, 1, 1, 1))
    o.padding = 0.08
    o.annotationFontScale = 0.7
    o.additionalAtomLabelPadding = 0.12
    o.bondLineWidth = 2
    if notes:
        for idx, txt in notes.items():
            m.GetAtomWithIdx(idx).SetProp("atomNote", txt)
    hl, cols = [], {}
    if highlight:
        for idx, col in highlight.items():
            hl.append(idx)
            r, g, b = _hex_to_rgb(col)
            cols[idx] = (0.62 + 0.38 * r, 0.62 + 0.38 * g, 0.62 + 0.38 * b)   # opaque tint (QtSvg has no alpha hex)
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=hl, highlightAtomColors=cols,
                                       highlightBonds=[], highlightAtomRadii={i: 0.38 for i in hl})
    d.FinishDrawing()
    return d.GetDrawingText()


class MolWidget(QSvgWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("mol")
        self.setMinimumSize(220, 180)
        self.setAttribute(Qt.WA_StyledBackground, True)

    def show_mol(self, mol, **kw):
        if mol is None:
            self.load(QByteArray())
            return
        self.load(QByteArray(mol_svg(mol, **kw).encode()))
        r = self.renderer()
        r.setAspectRatioMode(Qt.KeepAspectRatio)

    def sizeHint(self):
        return QSize(360, 280)


@lru_cache(maxsize=512)
def _pixmap_cached(smiles: str, w: int, h: int) -> QImage:
    m = Chem.MolFromSmiles(smiles)
    svg = mol_svg(m, w, h) if m is not None else ""
    img = QImage(w, h, QImage.Format_ARGB32)
    img.fill(Qt.white)
    if svg:
        rend = QSvgRenderer(QByteArray(svg.encode()))
        p = QPainter(img)
        rend.render(p)
        p.end()
    return img


def mol_pixmap(smiles: str, w: int = 180, h: int = 130) -> QPixmap:
    return QPixmap.fromImage(_pixmap_cached(smiles, w, h))
