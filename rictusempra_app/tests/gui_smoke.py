"""GUI smoke test: run a calculation, grab every tab to PNG."""
import sys
import time
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QTimer
from rictusempra.gui.theme import apply_palette
from rictusempra.gui.main_window import MainWindow

smiles = sys.argv[1] if len(sys.argv) > 1 else "C1=C(NC=N1)CC(C(=O)O)N"
tag = sys.argv[2] if len(sys.argv) > 2 else "his"
out = Path(__file__).parent / "shots"
app = QApplication(sys.argv)
apply_palette(app)
w = MainWindow()
w.ed_smiles.setText(smiles); w.ed_name.setText(tag)
w.resize(1600, 980); w.show()
state = {"t0": time.time(), "fired": False}

def poll():
    if w.res is not None and w.res.name == tag and w.b_calc.isEnabled():
        for k in range(w.tabs.count()):
            w.tabs.setCurrentIndex(k); app.processEvents(); time.sleep(0.2); app.processEvents()
            w.grab().save(str(out / f"{tag}_{k}_{w.tabs.tabText(k)}.png"))
        w.tabs.setCurrentIndex(0); w.set_ph(2.0); app.processEvents()
        w.grab().save(str(out / f"{tag}_ph2.png"))
        print("OK", len(w.res.net.nodes), w.log.toPlainText()[-400:])
        app.quit(); return
    if time.time() - state["t0"] > 240:
        print("TIMEOUT", w.log.toPlainText()[-2000:]); app.quit(); return
    QTimer.singleShot(300, poll)

QTimer.singleShot(1500, lambda: (w.calculate(), poll()))
app.exec()
