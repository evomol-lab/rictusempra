# PyInstaller spec — standalone Windows build of Rictusempra 2
#   .venv\Scripts\pyinstaller rictusempra.spec --noconfirm
# Output: dist\Rictusempra\Rictusempra.exe  (GUI; "Rictusempra.exe predict ..." runs the CLI)
import glob
import os

import pkasolver
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

ROOT = os.path.abspath(".")
pk = os.path.dirname(pkasolver.__file__)

datas = [
    ("rictusempra/gui/assets", "rictusempra/gui/assets"),
    (os.path.join(pk, "trained_model_without_epik"), "pkasolver/trained_model_without_epik"),
]
if os.path.exists("rictusempra/data"):
    datas.append(("rictusempra/data", "rictusempra/data"))
# GFN2-xTB binary + parameter files (LGPL-3) -> found by predict.xtb.find_xtb() under _MEIPASS
for xdir in glob.glob("third_party/xtb/xtb-*"):
    datas.append((xdir, os.path.join("xtb", os.path.basename(xdir))))
datas += collect_data_files("propka") + collect_data_files("pdb2pqr") + collect_data_files("pkasolver")
datas += collect_data_files("rdkit")

hidden = (collect_submodules("pkasolver") + collect_submodules("propka") + collect_submodules("pdb2pqr")
          + collect_submodules("torch_geometric") + ["pyqtgraph.graphicsItems", "scipy.optimize"])

a = Analysis(["run_rictusempra.py"], pathex=[ROOT], datas=datas, hiddenimports=hidden,
             excludes=["streamlit", "matplotlib.tests", "tkinter", "IPython", "notebook"],
             module_collection_mode={"torch_geometric": "pyz+py", "pkasolver": "pyz+py"},
             noarchive=False)
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="Rictusempra", console=False,
          icon=None, upx=False)
cli = EXE(pyz, a.scripts, [], exclude_binaries=True, name="rictusempra-cli", console=True, upx=False)
coll = COLLECT(exe, cli, a.binaries, a.datas, name="Rictusempra", upx=False)
