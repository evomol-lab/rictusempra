import sys
import time
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QTimer
from rictusempra.gui.theme import apply_palette
from rictusempra.gui.main_window import MainWindow
out = Path(__file__).parent / "shots"
app = QApplication(sys.argv); apply_palette(app)
w = MainWindow()
pdb = str(Path(__file__).parent / "data" / "3ert_nowat.pdb")
w.ed_smiles.setText("CC/C(=C(\c1ccc(O)cc1)c1ccc(OCCN(C)C)cc1)c1ccccc1"); w.ed_name.setText("4-OH-tamoxifeno@ERa")
w.ed_pdb.setText(pdb)
from rictusempra.protein import environment as env
w.cmb_lig.addItems(env.list_ligands(env.parse_pdb(Path(pdb).read_text())))
w.cb_protein.setChecked(True)
w.resize(1600, 980); w.show()
t0 = time.time()
def poll():
    if w.res is not None and w.res.in_protein and w.b_calc.isEnabled():
        for k in range(w.tabs.count()):
            name = w.tabs.tabText(k)
            if name not in ("Microespécies", "Sítios", "3D", "Proteína"):
                continue
            w.tabs.setCurrentIndex(k)
            for _ in range(30 if name == "3D" else 3):
                app.processEvents(); time.sleep(0.1)
            w.grab().save(str(out / f"prot_{k}_{name}.png"))
        print("OK"); app.quit(); return
    if time.time() - t0 > 280:
        print("TIMEOUT", w.log.toPlainText()[-2000:]); app.quit(); return
    QTimer.singleShot(300, poll)
QTimer.singleShot(1500, lambda: (w.calculate(), poll()))
app.exec()
