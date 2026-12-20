"""Manuscript figures from the real GUI (light theme).

  python tests/make_figures.py <tag> <smiles> [--xtb] [--pdb file --lig RES:CH:NUM] [--ph 7.4]
Saves reports/fig/<tag>_window.png and <tag>_<tab>.png (tab area only).
"""
import argparse
import sys
import time
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication

from rictusempra.gui.main_window import MainWindow
from rictusempra.gui.theme import apply_palette

ap = argparse.ArgumentParser()
ap.add_argument("tag"); ap.add_argument("smiles")
ap.add_argument("--xtb", action="store_true"); ap.add_argument("--pdb"); ap.add_argument("--lig")
ap.add_argument("--ph", type=float, default=7.4)
ap.add_argument("--tabs", default="Microespécies,Carga e pI,Sítios,Tautômeros,Rede,Tabela,3D,Proteína")
a = ap.parse_args()
out = Path(__file__).resolve().parents[1] / "reports" / "fig"
out.mkdir(parents=True, exist_ok=True)

app = QApplication(sys.argv[:1])
apply_palette(app, dark=False)
w = MainWindow()
w.ed_smiles.setText(a.smiles); w.ed_name.setText(a.tag)
w.cb_xtb.setChecked(a.xtb)
if a.pdb:
    from rictusempra.protein import environment as env
    w.ed_pdb.setText(a.pdb)
    w.cmb_lig.clear(); w.cmb_lig.addItems(env.list_ligands(env.parse_pdb(Path(a.pdb).read_text())))
    if a.lig:
        w.cmb_lig.setCurrentText(a.lig)
    w.cb_protein.setChecked(True)
w.resize(1560, 960); w.show()
t0 = time.time()
want = a.tabs.split(",")


def pump(n):
    for _ in range(n):
        app.processEvents(); time.sleep(0.1)


def poll():
    if w.res is not None and w.res.name == a.tag and w.b_calc.isEnabled():
        w.set_ph(a.ph, force=True); pump(5)
        w.grab().save(str(out / f"{a.tag}_window.png"))
        for k in range(w.tabs.count()):
            name = w.tabs.tabText(k)
            if name not in want:
                continue
            w.tabs.setCurrentIndex(k); pump(30 if name == "3D" else 4)
            w.tabs.currentWidget().grab().save(str(out / f"{a.tag}_{name.replace(' ', '_')}.png"))
        w.tabs.setCurrentIndex(0); pump(3)
        print("OK", a.tag); app.quit(); return
    if time.time() - t0 > 600:
        print("TIMEOUT", w.log.toPlainText()[-1500:]); app.quit(); return
    QTimer.singleShot(400, poll)


QTimer.singleShot(1500, lambda: (w.calculate(), poll()))
app.exec()
