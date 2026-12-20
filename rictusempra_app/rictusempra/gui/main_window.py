"""Rictusempra desktop - main window."""
from __future__ import annotations

import csv
import json
import traceback
import urllib.request
from pathlib import Path

import numpy as np
from PySide6.QtCore import QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QIcon, QKeySequence, QPixmap
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QCheckBox, QComboBox, QDockWidget,
                               QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGridLayout,
                               QGroupBox, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMainWindow,
                               QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QSlider,
                               QSpinBox, QSplitter, QTableWidget, QTableWidgetItem, QTabWidget,
                               QToolBar, QVBoxLayout, QWidget)
from rdkit import Chem

from .. import __version__
from .. import pipeline
from ..protein import environment as envmod
from .mol2d import MolWidget, mol_pixmap
from .network_view import NetworkView
from .plots import ChargePlot, LogDPlot, SitePlot, SpeciationPlot, TautomerPlot
from .theme import OTHER, node_colors

DEFAULT_SMILES = "C1=C(NC=N1)CC(C(=O)O)N"   # DL-histidine (paper default)


# ---------------------------------------------------------------------------
# background worker
# ---------------------------------------------------------------------------

class _Worker(QObject):
    progress = Signal(str, float)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn):
        super().__init__()
        self.fn = fn

    def run(self):
        try:
            self.done.emit(self.fn(lambda m, f: self.progress.emit(m, f)))
        except Exception:
            self.failed.emit(traceback.format_exc())


def run_in_thread(owner, fn, on_done, on_fail, on_progress=None):
    th = QThread(owner)
    wk = _Worker(fn)
    wk.moveToThread(th)
    th.started.connect(wk.run)
    wk.done.connect(on_done)
    wk.failed.connect(on_fail)
    if on_progress:
        wk.progress.connect(on_progress)
    wk.done.connect(th.quit)
    wk.failed.connect(th.quit)
    th.finished.connect(wk.deleteLater)
    th._worker = wk          # keep alive
    th.start()
    return th


def pubchem_smiles(cid: int) -> str | None:
    url = (f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/"
           "IsomericSMILES,SMILES,CanonicalSMILES/JSON")
    with urllib.request.urlopen(url, timeout=15) as r:
        props = json.loads(r.read().decode())["PropertyTable"]["Properties"][0]
    return props.get("IsomericSMILES") or props.get("SMILES") or props.get("CanonicalSMILES")


# ---------------------------------------------------------------------------
# main window
# ---------------------------------------------------------------------------

class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"Rictusempra {__version__} — microestados, pKa e tautomeria")
        icon = Path(__file__).resolve().parent / "assets" / "icon.png"
        if icon.exists():
            self.setWindowIcon(QIcon(str(icon)))
        self.resize(1500, 920)
        self.res = None
        self.colors = {}
        self.ph = 7.4
        self.selected = -1
        self.complex = None
        self.batch_results = []
        self._threads = []
        self._3d_cache = {}
        self.settings = QSettings("EvoMol-Lab", "Rictusempra")

        self._build_input_dock()
        self._build_toolbar()
        self._build_center()
        self._build_menu()
        self.statusBar().showMessage("Pronto. Digite um SMILES e clique em Calcular.")
        self._ph_timer = QTimer(self, singleShot=True, interval=40)
        self._ph_timer.timeout.connect(self._apply_ph_heavy)
        QTimer.singleShot(200, self.calculate)

    # ------------------------------------------------------------------ UI
    def _build_input_dock(self):
        dock = QDockWidget("Entrada e métodos", self)
        dock.setFeatures(QDockWidget.DockWidgetMovable | QDockWidget.DockWidgetFloatable)
        w = QWidget()
        lay = QVBoxLayout(w)

        g_in = QGroupBox("Molécula")
        f = QFormLayout(g_in)
        self.ed_smiles = QLineEdit(DEFAULT_SMILES)
        self.ed_smiles.setPlaceholderText("SMILES")
        self.ed_smiles.returnPressed.connect(self.calculate)
        self.ed_name = QLineEdit("DL-histidina")
        row = QHBoxLayout()
        self.ed_cid = QSpinBox()
        self.ed_cid.setRange(1, 999999999)
        self.ed_cid.setValue(773)
        b_cid = QPushButton("PubChem")
        b_cid.setToolTip("Busca o SMILES pelo CID na PubChem (requer internet)")
        b_cid.clicked.connect(self.load_cid)
        row.addWidget(self.ed_cid, 1)
        row.addWidget(b_cid)
        f.addRow("SMILES", self.ed_smiles)
        f.addRow("Nome", self.ed_name)
        f.addRow("CID", row)
        b_file = QPushButton("Abrir SDF/MOL/SMI…")
        b_file.clicked.connect(self.open_molecule_file)
        f.addRow(b_file)
        lay.addWidget(g_in)

        g_m = QGroupBox("Métodos")
        fm = QFormLayout(g_m)
        self.cb_gnn = QCheckBox("GNN pkasolver (todas as arestas)")
        self.cb_gnn.setChecked(True)
        self.cb_xtb = QCheckBox("Semiempírico GFN2-xTB / ALPB(água)")
        self.cb_xtb.setToolTip("Ciclo de transferência de próton com H₂O/H₃O⁺/OH⁻, calibrado por classe de sítio.\n"
                               "Também fornece as energias tautoméricas.")
        self.sp_conf = QSpinBox()
        self.sp_conf.setRange(1, 50)
        self.sp_conf.setValue(8)
        self.sp_taut = QSpinBox()
        self.sp_taut.setRange(1, 20)
        self.sp_taut.setValue(6)
        self.sp_sites = QSpinBox()
        self.sp_sites.setRange(1, 12)
        self.sp_sites.setValue(8)
        self.cb_keto = QCheckBox("incluir ceto-enol / enamina-imina")
        fm.addRow(self.cb_gnn)
        fm.addRow(self.cb_xtb)
        fm.addRow("Confôrmeros (xTB)", self.sp_conf)
        fm.addRow("Máx. tautômeros", self.sp_taut)
        fm.addRow("Máx. sítios", self.sp_sites)
        fm.addRow(self.cb_keto)
        lay.addWidget(g_m)

        g_p = QGroupBox("Contexto proteico (opcional)")
        fp = QFormLayout(g_p)
        self.cb_protein = QCheckBox("Calcular dentro do sítio da proteína")
        rowp = QHBoxLayout()
        self.ed_pdb = QLineEdit()
        self.ed_pdb.setPlaceholderText("complexo.pdb ou receptor.pdb")
        b_pdb = QPushButton("…")
        b_pdb.setFixedWidth(32)
        b_pdb.clicked.connect(self.choose_pdb)
        rowp.addWidget(self.ed_pdb, 1)
        rowp.addWidget(b_pdb)
        self.cmb_lig = QComboBox()
        rowl = QHBoxLayout()
        self.ed_pose = QLineEdit()
        self.ed_pose.setPlaceholderText("pose do ligante .sdf/.mol2 (docking)")
        b_pose = QPushButton("…")
        b_pose.setFixedWidth(32)
        b_pose.clicked.connect(self.choose_pose)
        rowl.addWidget(self.ed_pose, 1)
        rowl.addWidget(b_pose)
        self.cb_propka = QCheckBox("Usar PROPKA quando reconhecer o grupo")
        self.cb_propka.setChecked(True)
        fp.addRow(self.cb_protein)
        fp.addRow("PDB", rowp)
        fp.addRow("Ligante (HETATM)", self.cmb_lig)
        fp.addRow("ou pose", rowl)
        fp.addRow(self.cb_propka)
        lay.addWidget(g_p)

        self.b_calc = QPushButton("Calcular")
        self.b_calc.setObjectName("primary")
        self.b_calc.setShortcut(QKeySequence("Ctrl+Return"))
        self.b_calc.clicked.connect(self.calculate)
        lay.addWidget(self.b_calc)
        self.progress = QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(6)
        lay.addWidget(self.progress)
        self.lb_prog = QLabel("")
        self.lb_prog.setObjectName("muted")
        self.lb_prog.setWordWrap(True)
        lay.addWidget(self.lb_prog)
        lay.addStretch(1)
        dock.setWidget(w)
        dock.setMinimumWidth(330)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)

    def _build_toolbar(self):
        tb = QToolBar("pH")
        tb.setMovable(False)
        self.addToolBar(Qt.TopToolBarArea, tb)
        tb.addWidget(QLabel("  pH "))
        self.sl_ph = QSlider(Qt.Horizontal)
        self.sl_ph.setRange(0, 1400)
        self.sl_ph.setValue(740)
        self.sl_ph.setMinimumWidth(420)
        self.sl_ph.valueChanged.connect(lambda v: self.set_ph(v / 100.0, source="slider"))
        tb.addWidget(self.sl_ph)
        self.sp_ph = QDoubleSpinBox()
        self.sp_ph.setRange(0.0, 14.0)
        self.sp_ph.setDecimals(2)
        self.sp_ph.setSingleStep(0.1)
        self.sp_ph.setValue(7.4)
        self.sp_ph.valueChanged.connect(lambda v: self.set_ph(v, source="spin"))
        tb.addWidget(self.sp_ph)
        for lab, v in (("estômago 1.5", 1.5), ("lisossomo 4.8", 4.8), ("citosol 7.2", 7.2), ("plasma 7.4", 7.4),
                       ("intestino 8.0", 8.0)):
            a = QAction(lab, self)
            a.triggered.connect(lambda _=False, x=v: self.set_ph(x))
            tb.addAction(a)
        tb.addSeparator()
        self.cmb_mode = QComboBox()
        self.cmb_mode.addItems(["Curvas + incerteza", "Curvas", "Áreas empilhadas"])
        self.cmb_mode.currentIndexChanged.connect(self._mode_changed)
        tb.addWidget(QLabel(" Visualização "))
        tb.addWidget(self.cmb_mode)
        self.sp_top = QSpinBox()
        self.sp_top.setRange(1, 40)
        self.sp_top.setValue(10)
        self.sp_top.setPrefix("top ")
        self.sp_top.valueChanged.connect(self._mode_changed)
        tb.addWidget(self.sp_top)

    def _card(self):
        fr = QFrame()
        fr.setObjectName("card")
        return fr

    def _build_center(self):
        split = QSplitter(Qt.Horizontal)
        # ---- left: summary card ----
        left = QWidget()
        ll = QVBoxLayout(left)
        card = self._card()
        cl = QVBoxLayout(card)
        self.lb_title = QLabel("—")
        self.lb_title.setObjectName("h1")
        self.lb_title.setWordWrap(True)
        cl.addWidget(self.lb_title)
        self.lb_env = QLabel("")
        self.lb_env.setObjectName("muted")
        cl.addWidget(self.lb_env)
        self.mol_major = MolWidget()
        self.mol_major.setMinimumHeight(250)
        cl.addWidget(self.mol_major, 1)
        self.lb_major = QLabel("")
        self.lb_major.setWordWrap(True)
        self.lb_major.setTextInteractionFlags(Qt.TextSelectableByMouse)
        cl.addWidget(self.lb_major)
        grid = QGridLayout()
        self.metrics = {}
        for k, (key, lab) in enumerate((("pop", "população"), ("z", "carga média ⟨z⟩"),
                                        ("pI", "ponto isoelétrico"), ("logd", "logD"))):
            v = QLabel("—")
            v.setObjectName("metric")
            t = QLabel(lab)
            t.setObjectName("muted")
            grid.addWidget(v, 0, k)
            grid.addWidget(t, 1, k)
            self.metrics[key] = v
        cl.addLayout(grid)
        ll.addWidget(card, 3)
        card2 = self._card()
        c2 = QVBoxLayout(card2)
        hdr = QLabel("pKa macroscópicos")
        hdr.setStyleSheet("font-weight:600")
        c2.addWidget(hdr)
        self.lb_macro = QLabel("—")
        self.lb_macro.setWordWrap(True)
        self.lb_macro.setTextInteractionFlags(Qt.TextSelectableByMouse)
        c2.addWidget(self.lb_macro)
        self.lb_info = QLabel("")
        self.lb_info.setObjectName("muted")
        self.lb_info.setWordWrap(True)
        c2.addWidget(self.lb_info)
        ll.addWidget(card2, 1)
        split.addWidget(left)

        # ---- right: tabs ----
        self.tabs = QTabWidget()
        self.p_spec = SpeciationPlot()
        self.p_charge = ChargePlot()
        self.p_site = SitePlot()
        self.p_taut = TautomerPlot()
        self.p_logd = LogDPlot()
        for p in (self.p_spec, self.p_charge, self.p_site, self.p_taut, self.p_logd):
            p.phChanged.connect(self.set_ph)
        self.p_spec.clicked.connect(self.select_node)
        self.tabs.addTab(self.p_spec, "Microespécies")
        self.tabs.addTab(self.p_charge, "Carga e pI")
        sites_w = QSplitter(Qt.Vertical)
        sites_w.addWidget(self.p_site)
        self.tbl_sites = QTableWidget()
        sites_w.addWidget(self.tbl_sites)
        sites_w.setSizes([500, 220])
        self.tabs.addTab(sites_w, "Sítios")
        self.tabs.addTab(self.p_taut, "Tautômeros")
        self.netview = NetworkView()
        self.netview.nodeClicked.connect(self.select_node)
        self.tabs.addTab(self.netview, "Rede")
        self.tbl_ms = QTableWidget()
        self.tbl_ms.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl_ms.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl_ms.itemSelectionChanged.connect(self._ms_table_selected)
        self.tabs.addTab(self.tbl_ms, "Tabela")
        from .viewer3d import Viewer3D
        self.viewer = Viewer3D()
        self.tabs.addTab(self.viewer, "3D")
        self.tabs.addTab(self.p_logd, "logD")
        prot_w = QSplitter(Qt.Vertical)
        self.tbl_env = QTableWidget()
        self.tbl_res = QTableWidget()
        prot_w.addWidget(self.tbl_env)
        prot_w.addWidget(self.tbl_res)
        self.tabs.addTab(prot_w, "Proteína")
        self.tabs.addTab(self._build_batch_tab(), "Lote")
        self.tabs.currentChanged.connect(lambda _: self._apply_ph_heavy())
        split.addWidget(self.tabs)
        split.setSizes([430, 1050])

        outer = QSplitter(Qt.Vertical)
        outer.addWidget(split)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(2000)
        outer.addWidget(self.log)
        outer.setSizes([820, 90])
        self.setCentralWidget(outer)

    def _build_batch_tab(self):
        w = QWidget()
        l = QVBoxLayout(w)
        row = QHBoxLayout()
        b1 = QPushButton("Carregar lista (SDF/SMI/CSV)…")
        b1.clicked.connect(self.batch_load)
        self.b_batch = QPushButton("Calcular lote")
        self.b_batch.setObjectName("primary")
        self.b_batch.clicked.connect(self.batch_run)
        b3 = QPushButton("Exportar SDF protonado…")
        b3.clicked.connect(self.batch_export)
        self.sp_thr = QDoubleSpinBox()
        self.sp_thr.setRange(0.1, 100)
        self.sp_thr.setValue(10.0)
        self.sp_thr.setSuffix(" % mín.")
        self.sp_thr.setToolTip("Exporta todos os microestados com população ≥ este valor no pH atual")
        for x in (b1, self.b_batch, b3, self.sp_thr):
            row.addWidget(x)
        row.addStretch(1)
        l.addLayout(row)
        self.tbl_batch = QTableWidget(0, 8)
        self.tbl_batch.setHorizontalHeaderLabels(["Nome", "SMILES", "Microespécie majoritária", "%", "z",
                                                  "pKa macro", "pI", "logD"])
        self.tbl_batch.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.tbl_batch.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl_batch.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl_batch.cellDoubleClicked.connect(self.batch_open)
        l.addWidget(self.tbl_batch)
        self.batch_items = []
        return w

    def _build_menu(self):
        mb = self.menuBar()
        m = mb.addMenu("&Arquivo")
        for lab, fn, sc in (("Abrir molécula…", self.open_molecule_file, "Ctrl+O"),
                            ("Exportar microestados (SDF)…", self.export_sdf, "Ctrl+S"),
                            ("Exportar varredura de pH (CSV)…", self.export_csv, None),
                            ("Exportar gráfico atual (PNG/SVG)…", self.export_plot, None),
                            ("Exportar complexo protonado (PDB)…", self.export_complex, None)):
            a = QAction(lab, self)
            if sc:
                a.setShortcut(QKeySequence(sc))
            a.triggered.connect(fn)
            m.addAction(a)
        m.addSeparator()
        q = QAction("Sair", self)
        q.triggered.connect(self.close)
        m.addAction(q)
        h = mb.addMenu("A&juda")
        a = QAction("Método…", self)
        a.triggered.connect(self.show_about)
        h.addAction(a)

    # ------------------------------------------------------------- inputs
    def log_msg(self, s: str):
        self.log.appendPlainText(s)

    def load_cid(self):
        try:
            smi = pubchem_smiles(int(self.ed_cid.value()))
        except Exception as exc:
            QMessageBox.warning(self, "PubChem", f"Falha ao buscar CID: {exc}")
            return
        if smi:
            self.ed_smiles.setText(smi)
            self.ed_name.setText(f"CID {self.ed_cid.value()}")
            self.calculate()

    def open_molecule_file(self):
        fn, _ = QFileDialog.getOpenFileName(self, "Abrir molécula", "", "Moléculas (*.sdf *.mol *.mol2 *.smi *.txt)")
        if not fn:
            return
        if fn.lower().endswith((".smi", ".txt")):
            line = next((l for l in Path(fn).read_text().splitlines() if l.strip()), "")
            parts = line.split()
            self.ed_smiles.setText(parts[0])
            self.ed_name.setText(parts[1] if len(parts) > 1 else Path(fn).stem)
        else:
            m = envmod.ligand_from_file(fn)
            self.ed_smiles.setText(Chem.MolToSmiles(m))
            self.ed_name.setText(m.GetProp("_Name") if m.HasProp("_Name") and m.GetProp("_Name") else Path(fn).stem)
        self.calculate()

    def choose_pdb(self):
        fn, _ = QFileDialog.getOpenFileName(self, "PDB do complexo/receptor", "", "PDB (*.pdb *.ent)")
        if not fn:
            return
        self.ed_pdb.setText(fn)
        atoms = envmod.parse_pdb(Path(fn).read_text(errors="replace"))
        self.cmb_lig.clear()
        self.cmb_lig.addItems(envmod.list_ligands(atoms))
        self.cb_protein.setChecked(True)

    def choose_pose(self):
        fn, _ = QFileDialog.getOpenFileName(self, "Pose do ligante", "", "Ligante (*.sdf *.mol *.mol2 *.pdb)")
        if fn:
            self.ed_pose.setText(fn)
            self.cb_protein.setChecked(True)

    def _options(self) -> pipeline.Options:
        return pipeline.Options(use_gnn=self.cb_gnn.isChecked(), use_xtb=self.cb_xtb.isChecked(),
                                xtb_conformers=self.sp_conf.value(), max_tautomers=self.sp_taut.value(),
                                max_sites=self.sp_sites.value(), keto_enol=self.cb_keto.isChecked(),
                                use_propka=self.cb_propka.isChecked(), env_ph=self.ph)

    # ---------------------------------------------------------- calculate
    def calculate(self):
        smi = self.ed_smiles.text().strip()
        opts = self._options()
        name = self.ed_name.text().strip()
        cx = None
        if self.cb_protein.isChecked() and self.ed_pdb.text().strip():
            try:
                cx = envmod.load_complex(self.ed_pdb.text().strip(), ligand=self.cmb_lig.currentText() or None,
                                         template_smiles=smi or None, ligand_file=self.ed_pose.text().strip() or None)
            except Exception as exc:
                QMessageBox.warning(self, "Complexo", f"Não foi possível preparar o complexo:\n{exc}")
                return
            opts.complex = cx
            mol_in = cx.pose
        else:
            if Chem.MolFromSmiles(smi) is None:
                QMessageBox.warning(self, "SMILES", "SMILES inválido.")
                return
            mol_in = smi
        self.b_calc.setEnabled(False)
        self.progress.setValue(0)
        self.log_msg(f"▶ {name or smi}  |  GNN={opts.use_gnn} xTB={opts.use_xtb} proteína={cx is not None}")

        def job(cb):
            r = pipeline.run(mol_in, opts, name=name, progress=cb)
            r._complex = cx
            return r

        th = run_in_thread(self, job, self._calc_done, self._calc_failed, self._calc_progress)
        self._threads.append(th)

    def _calc_progress(self, msg, f):
        self.progress.setValue(int(100 * f))
        self.lb_prog.setText(msg)

    def _calc_failed(self, tb):
        self.b_calc.setEnabled(True)
        self.lb_prog.setText("Erro — veja o log.")
        self.log_msg(tb)

    def _calc_done(self, res):
        self.b_calc.setEnabled(True)
        self.res = res
        self.complex = res._complex
        self._3d_cache.clear()
        self.selected = -1
        self.colors = node_colors(res.thermo)
        t = res.timings
        self.log_msg(f"   {len(res.net.nodes)} microestados, {len(res.net.edges)} arestas, "
                     f"{len(res.net.tautomers)} tautômero(s); resíduo de ciclo {res.thermo.residual_rms:.2f}; "
                     + ", ".join(f"{k} {v:.1f}s" for k, v in t.items()))
        for n in res.notes:
            self.log_msg("   ⚠ " + n)
        for p in (self.p_spec, self.p_charge, self.p_site, self.p_taut, self.p_logd):
            p.set_result(res, self.colors)
        self.netview.set_result(res, self.colors)
        self._fill_ms_table()
        self._fill_sites_table()
        self._fill_protein_tables()
        self.set_ph(self.ph, force=True)

    # --------------------------------------------------------------- pH
    def set_ph(self, ph: float, source: str = "", force: bool = False):
        ph = float(np.clip(round(ph, 2), 0.0, 14.0))
        if abs(ph - self.ph) < 1e-9 and not force:
            return
        self.ph = ph
        if source != "slider":
            self.sl_ph.blockSignals(True)
            self.sl_ph.setValue(int(round(ph * 100)))
            self.sl_ph.blockSignals(False)
        if source != "spin":
            self.sp_ph.blockSignals(True)
            self.sp_ph.setValue(ph)
            self.sp_ph.blockSignals(False)
        for p in (self.p_spec, self.p_charge, self.p_site, self.p_taut, self.p_logd):
            p.set_ph(ph)
        if self.res is not None:
            major = int(np.argmax(self.res.thermo.populations_at(ph)))
            if self.selected < 0 and major != self.p_spec.focus:
                self.p_spec.focus = major
                self.p_spec.redraw()
            self._update_summary()
            self._ph_timer.start()

    def _apply_ph_heavy(self):
        if self.res is None:
            return
        self.netview.set_ph(self.ph, self.selected)
        self._update_ms_table_values()
        if self.tabs.currentWidget() is self.viewer:
            self._update_3d()

    def _mode_changed(self):
        i = self.cmb_mode.currentIndex()
        self.p_spec.mode = "stacked" if i == 2 else "lines"
        self.p_spec.show_bands = i == 0
        self.p_spec.top_n = self.sp_top.value()
        self.p_spec.redraw()

    # ---------------------------------------------------------- summary
    def _update_summary(self):
        r = self.res
        th = r.thermo
        pop = th.populations_at(self.ph)
        node = self.selected if self.selected >= 0 else int(np.argmax(pop))
        n = r.net.nodes[node]
        lo, hi = th.band_at(self.ph)
        is_major = node == int(np.argmax(pop))
        self.lb_title.setText(r.name)
        envtxt = "no sítio da proteína" if r.in_protein else "em água"
        self.lb_env.setText(f"{envtxt} · {' + '.join(r.methods)}")
        notes = {}
        hl = {}
        for a in r.net.site_atoms:
            f = th.site_fraction_protonated(a)
            k = int(np.clip(np.searchsorted(th.ph, self.ph), 0, len(th.ph) - 1))
            notes[a] = f"{f[k] * 100:.0f}%"
            hl[a] = self.colors.get(node, OTHER)
        self.mol_major.show_mol(n.mol, w=420, h=300, notes=notes, highlight=hl)
        star = "★ majoritária" if is_major else "selecionada"
        self.lb_major.setText(f"<b>{n.label}</b> ({star}) · carga {n.charge:+d}<br>"
                              f"<span style='font-family:Consolas'>{n.smiles}</span>")
        self.metrics["pop"].setText(f"{pop[node] * 100:.1f}%")
        self.metrics["pop"].setToolTip(f"intervalo 90%: {lo[node] * 100:.1f}–{hi[node] * 100:.1f}%")
        k = int(np.clip(np.searchsorted(th.ph, self.ph), 0, len(th.ph) - 1))
        self.metrics["z"].setText(f"{th.mean_charge()[k]:+.2f}")
        pI = th.isoelectric_point()
        self.metrics["pI"].setText(f"{pI:.2f}" if pI is not None else "—")
        self.metrics["logd"].setText(f"{th.logd(r.logp)[k]:.2f}")
        mk = th.macro_pkas()
        unc = th.macro_pka_uncertainty()
        parts = []
        for j, (nh, pk) in enumerate(mk):
            u = f" ± {unc[j]:.2f}" if j < len(unc) else ""
            water = ""
            if r.water is not None:
                wk = r.water.macro_pkas()
                if j < len(wk):
                    water = f" <span style='color:#888'>(água {wk[j][1]:.2f}, Δ {pk - wk[j][1]:+.2f})</span>"
            parts.append(f"pKa{j + 1} = <b>{pk:.2f}</b>{u}{water}")
        self.lb_macro.setText("<br>".join(parts) if parts else "sem transições")
        self.lb_info.setText(f"{len(r.net.nodes)} microestados · {len(r.net.tautomers)} tautômero(s) · "
                             f"{len(r.net.site_atoms)} sítios · inconsistência de ciclos {th.residual_rms:.2f} log")

    # --------------------------------------------------------- tables
    def _relevant_nodes(self):
        th = self.res.thermo
        return [i for i in reversed(th.pop.max(axis=0).argsort()) if th.pop[:, i].max() >= 1e-4]

    def _fill_ms_table(self):
        r = self.res
        rows = self._relevant_nodes()
        self._ms_rows = rows
        t = self.tbl_ms
        t.blockSignals(True)
        t.clear()
        cols = ["", "Microestado", "Estrutura", "SMILES", "Carga", "nH", "G (log₁₀)", "% no pH", "IC 90%", "Tautômero"]
        t.setColumnCount(len(cols))
        t.setRowCount(len(rows))
        t.setHorizontalHeaderLabels(cols)
        for row, i in enumerate(rows):
            n = r.net.nodes[i]
            sw = QTableWidgetItem("")
            sw.setBackground(QColor(self.colors.get(i, OTHER)))
            t.setItem(row, 0, sw)
            t.setItem(row, 1, QTableWidgetItem(n.label))
            img = QTableWidgetItem()
            img.setData(Qt.DecorationRole, mol_pixmap(n.smiles, 170, 120))
            t.setItem(row, 2, img)
            t.setItem(row, 3, QTableWidgetItem(n.smiles))
            t.setItem(row, 4, QTableWidgetItem(f"{n.charge:+d}"))
            t.setItem(row, 5, QTableWidgetItem(str(n.n_h)))
            t.setItem(row, 6, QTableWidgetItem(f"{r.thermo.g[i]:.2f}"))
            t.setItem(row, 9, QTableWidgetItem(", ".join(sorted({f"T{x[0] + 1}" for x in n.reps}))))
            t.setRowHeight(row, 124)
        t.setColumnWidth(0, 10)
        t.setColumnWidth(2, 176)
        t.setColumnWidth(3, 300)
        t.blockSignals(False)
        self._update_ms_table_values()

    def _update_ms_table_values(self):
        if self.res is None or not hasattr(self, "_ms_rows"):
            return
        th = self.res.thermo
        p = th.populations_at(self.ph)
        lo, hi = th.band_at(self.ph) if self.tabs.currentWidget() is self.tbl_ms else (None, None)
        for row, i in enumerate(self._ms_rows):
            it = QTableWidgetItem(f"{p[i] * 100:.2f}")
            it.setData(Qt.UserRole, float(p[i]))
            if p[i] == p.max():
                it.setBackground(QColor(255, 215, 0, 90))
            self.tbl_ms.setItem(row, 7, it)
            if lo is not None:
                self.tbl_ms.setItem(row, 8, QTableWidgetItem(f"{lo[i] * 100:.1f}–{hi[i] * 100:.1f}"))

    def _ms_table_selected(self):
        rows = {i.row() for i in self.tbl_ms.selectedItems()}
        if rows:
            self.select_node(self._ms_rows[min(rows)])

    def select_node(self, i: int):
        self.selected = i
        self._update_summary()
        self.netview.set_ph(self.ph, i)
        self.p_spec.highlight = i
        self.p_spec.redraw()
        if self.tabs.currentWidget() is self.viewer:
            self._update_3d()

    def _fill_sites_table(self):
        r = self.res
        t = self.tbl_sites
        t.clear()
        cols = ["Sítio", "Tipo", "pKa aparente", "μ intrínseco (T1)"]
        if r.in_protein:
            cols += ["pKa aparente (água)", "ΔpKa ambiente", "fonte"]
        t.setColumnCount(len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.setRowCount(len(r.net.site_atoms))
        envs = {e.atom_idx: e for e in r.envs}
        sm = getattr(r.thermo, "site_model", None)
        for row, a in enumerate(r.net.site_atoms):
            t.setItem(row, 0, QTableWidgetItem(r.net.site_labels.get(a, str(a))))
            kind = next((s.kind for ss in r.net.sites.values() for s in ss if s.atom_idx == a), "")
            t.setItem(row, 1, QTableWidgetItem("ácido" if kind == "acid" else "base"))
            app = self.p_site.apparent.get(a)
            t.setItem(row, 2, QTableWidgetItem(f"{app:.2f}" if app is not None else "fora de 0–14"))
            if sm is not None:
                sites0 = r.net.sites.get(0, [])
                k = next((k for k, s in enumerate(sites0) if s.atom_idx == a), None)
                if k is not None:
                    mu = r.thermo.theta[sm.index[("mu", 0, k)]]
                    t.setItem(row, 3, QTableWidgetItem(f"{abs(mu):.2f}"))
            if r.in_protein:
                fw = r.water.site_fraction_protonated(a)
                s = np.sign(fw - 0.5)
                cr = np.where(np.diff(s) != 0)[0]
                t.setItem(row, 4, QTableWidgetItem(f"{r.water.ph[cr[0]]:.2f}" if len(cr) else "—"))
                e = envs.get(a)
                if e:
                    t.setItem(row, 5, QTableWidgetItem(f"{e.total:+.2f}"))
                    t.setItem(row, 6, QTableWidgetItem(
                        f"{e.source}: dessolv {e.desolv:+.2f}, Coulomb {e.coulomb:+.2f}, lig.H {e.hbond:+.2f}, "
                        f"enterramento {e.burial:.2f}"))
        t.resizeColumnsToContents()

    def _fill_protein_tables(self):
        r = self.res
        t = self.tbl_env
        t.clear()
        if not r.in_protein:
            t.setRowCount(0)
            t.setColumnCount(1)
            t.setHorizontalHeaderLabels(["Ative 'Contexto proteico' e forneça um PDB para calcular no sítio."])
            self.tbl_res.setRowCount(0)
            return
        cols = ["Sítio", "ΔpKa total", "Fonte", "Enterramento", "Dessolvatação", "Coulomb", "Lig. H", "Contatos"]
        t.setColumnCount(len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.setRowCount(len(r.envs))
        for row, e in enumerate(r.envs):
            vals = [e.label, f"{e.total:+.2f}", e.source, f"{e.burial:.2f}", f"{e.desolv:+.2f}",
                    f"{e.coulomb:+.2f}", f"{e.hbond:+.2f}", "; ".join(e.contacts[:6])]
            for c, v in enumerate(vals):
                t.setItem(row, c, QTableWidgetItem(v))
        t.resizeColumnsToContents()
        tr = self.tbl_res
        tr.clear()
        if r.propka is None:
            tr.setRowCount(0)
            return
        conf = r._complex.pose.GetConformer()
        lig_xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(r._complex.pose.GetNumAtoms())])
        rows = []
        for g in r.propka.residues:
            d = float(np.min(np.linalg.norm(lig_xyz - g["xyz"], axis=1)))
            if d < 10:
                rows.append((d, g))
        rows.sort(key=lambda x: x[0])
        cols = ["Resíduo (PROPKA, com ligante)", "pKa", "pKa modelo", "Δ", "dist. ao ligante (Å)", f"carga @ pH {self.ph:.1f}"]
        tr.setColumnCount(len(cols))
        tr.setHorizontalHeaderLabels(cols)
        tr.setRowCount(len(rows))
        for row, (d, g) in enumerate(rows):
            acid = g["type"] in ("ASP", "GLU", "CYS", "TYR", "C-")
            q = -1 / (1 + 10 ** (g["pka"] - self.ph)) if acid else 1 / (1 + 10 ** (self.ph - g["pka"]))
            for c, v in enumerate([g["res"], f"{g['pka']:.2f}", f"{g['model']:.2f}", f"{g['pka'] - g['model']:+.2f}",
                                   f"{d:.1f}", f"{q:+.2f}"]):
                tr.setItem(row, c, QTableWidgetItem(v))
        tr.resizeColumnsToContents()

    # --------------------------------------------------------------- 3D
    def _node_sdf(self, i: int) -> str:
        key = (i, self.complex is not None)
        if key in self._3d_cache:
            return self._3d_cache[key]
        m = pipeline.microstate_in_pose(self.res, i) if self.complex is not None else None
        m = m or pipeline.embed_3d(self.res.net.nodes[i].mol)
        sdf = Chem.MolToMolBlock(m) if m is not None else ""
        self._3d_cache[key] = sdf
        return sdf

    def _update_3d(self):
        r = self.res
        pop = r.thermo.populations_at(self.ph)
        i = self.selected if self.selected >= 0 else int(np.argmax(pop))
        n = r.net.nodes[i]
        label = f"{n.label}  q={n.charge:+d}  {pop[i] * 100:.1f}% @ pH {self.ph:.2f}"
        sdf = self._node_sdf(i)
        if self.complex is not None:
            prot = "\n".join(l for l in self.complex.pdb_text.splitlines() if l.startswith("ATOM"))
            if getattr(self, "_pocket", (None,))[0] is not self.complex:
                conf = self.complex.pose.GetConformer()
                lx = np.array([list(conf.GetAtomPosition(k)) for k in range(self.complex.pose.GetNumAtoms())])
                seen = {}
                for at in self.complex.protein:
                    if np.min(np.linalg.norm(lx - at.xyz, axis=1)) < 4.5:
                        seen[(at.chain or "A", at.resnum)] = f"{at.resname}{at.resnum}"
                self._pocket = (self.complex, [[c, r, lab] for (c, r), lab in seen.items()])
            self.viewer.show_complex(prot, sdf, label, self._pocket[1])
        else:
            self.viewer.show_ligand(sdf, label)

    # ------------------------------------------------------------ export
    def export_sdf(self):
        if self.res is None:
            return
        fn, _ = QFileDialog.getSaveFileName(self, "Exportar microestados", f"{self.res.name}_pH{self.ph:.1f}.sdf",
                                            "SDF (*.sdf)")
        if not fn:
            return
        pop = self.res.thermo.populations_at(self.ph)
        thr = self.sp_thr.value() / 100
        nodes = [i for i in np.argsort(pop)[::-1] if pop[i] >= thr] or [int(np.argmax(pop))]
        pipeline.write_sdf(self.res, nodes, self.ph, fn, use_pose=self.complex is not None)
        self.log_msg(f"SDF: {len(nodes)} microestado(s) com ≥{thr * 100:.0f}% em pH {self.ph:.2f} → {fn}")

    def export_csv(self):
        if self.res is None:
            return
        fn, _ = QFileDialog.getSaveFileName(self, "Varredura de pH", f"{self.res.name}_sweep.csv", "CSV (*.csv)")
        if fn:
            self.res.thermo.sweep_table(0.1).to_csv(fn, index=False)
            self.log_msg(f"CSV → {fn}")

    def export_plot(self):
        w = self.tabs.currentWidget()
        import pyqtgraph.exporters as ex
        if not hasattr(w, "getPlotItem"):
            QMessageBox.information(self, "Exportar", "Selecione uma aba com gráfico.")
            return
        fn, flt = QFileDialog.getSaveFileName(self, "Exportar gráfico", "grafico.png", "PNG (*.png);;SVG (*.svg)")
        if not fn:
            return
        if fn.lower().endswith(".svg"):
            ex.SVGExporter(w.getPlotItem()).export(fn)
        else:
            e = ex.ImageExporter(w.getPlotItem())
            e.parameters()["width"] = 2400
            e.export(fn)
        self.log_msg(f"Gráfico → {fn}")

    def export_complex(self):
        if self.res is None or self.complex is None:
            QMessageBox.information(self, "Complexo", "Calcule primeiro com o contexto proteico.")
            return
        fn, _ = QFileDialog.getSaveFileName(self, "Complexo protonado", f"{self.res.name}_complex_pH{self.ph:.1f}.pdb",
                                            "PDB (*.pdb)")
        if not fn:
            return
        i = int(np.argmax(self.res.thermo.populations_at(self.ph)))
        lig = pipeline.microstate_in_pose(self.res, i)
        from ..protein.protonate import protonated_complex_pdb
        txt, msg = protonated_complex_pdb(self.complex, lig, self.ph)
        Path(fn).write_text(txt)
        self.log_msg(f"Complexo → {fn}  ({msg})")

    # ------------------------------------------------------------- batch
    def batch_load(self):
        fn, _ = QFileDialog.getOpenFileName(self, "Lista de ligantes", "", "Moléculas (*.sdf *.smi *.txt *.csv)")
        if not fn:
            return
        items = []
        if fn.lower().endswith(".sdf"):
            for k, m in enumerate(Chem.SDMolSupplier(fn)):
                if m is not None:
                    nm = m.GetProp("_Name") if m.HasProp("_Name") and m.GetProp("_Name") else f"mol{k + 1}"
                    items.append((nm, Chem.MolToSmiles(m)))
        else:
            with open(fn, newline="") as fh:
                for k, row in enumerate(csv.reader(fh, delimiter="," if fn.endswith(".csv") else " ")):
                    row = [c for c in row if c.strip()]
                    if not row or Chem.MolFromSmiles(row[0]) is None:
                        continue
                    items.append((row[1] if len(row) > 1 else f"mol{k + 1}", row[0]))
        self.batch_items = items
        self.batch_results = [None] * len(items)
        t = self.tbl_batch
        t.setRowCount(len(items))
        for r, (nm, smi) in enumerate(items):
            t.setItem(r, 0, QTableWidgetItem(nm))
            t.setItem(r, 1, QTableWidgetItem(smi))
        self.log_msg(f"Lote: {len(items)} moléculas carregadas de {fn}")

    def batch_run(self):
        if not self.batch_items:
            return
        opts = self._options()
        ph = self.ph
        items = list(self.batch_items)
        self.b_batch.setEnabled(False)

        def job(cb):
            out = []
            for k, (nm, smi) in enumerate(items):
                cb(f"Lote {k + 1}/{len(items)}: {nm}", k / len(items))
                try:
                    r = pipeline.run(smi, opts, name=nm)
                    r._complex = None
                    out.append(r)
                except Exception as exc:
                    out.append(exc)
            return out

        def done(results):
            self.b_batch.setEnabled(True)
            self.batch_results = results
            self._batch_fill(ph)
            self.progress.setValue(100)
            self.lb_prog.setText("Lote concluído")

        th = run_in_thread(self, job, done, self._calc_failed, self._calc_progress)
        self._threads.append(th)

    def _batch_fill(self, ph):
        t = self.tbl_batch
        for row, r in enumerate(self.batch_results):
            if r is None:
                continue
            if isinstance(r, Exception):
                t.setItem(row, 2, QTableWidgetItem(f"erro: {r}"))
                continue
            p = r.thermo.populations_at(ph)
            i = int(np.argmax(p))
            k = int(np.clip(np.searchsorted(r.thermo.ph, ph), 0, len(r.thermo.ph) - 1))
            pI = r.thermo.isoelectric_point()
            vals = [r.net.nodes[i].smiles, f"{p[i] * 100:.1f}", f"{r.thermo.mean_charge()[k]:+.2f}",
                    ", ".join(f"{pk:.2f}" for _, pk in r.thermo.macro_pkas() if 0 <= pk <= 14),
                    f"{pI:.2f}" if pI else "—", f"{r.thermo.logd(r.logp)[k]:.2f}"]
            for c, v in enumerate(vals, start=2):
                t.setItem(row, c, QTableWidgetItem(v))
        t.resizeColumnsToContents()

    def batch_open(self, row, col):
        if row < len(self.batch_results) and self.batch_results[row] is not None \
                and not isinstance(self.batch_results[row], Exception):
            self._calc_done(self.batch_results[row])
            self.tabs.setCurrentIndex(0)

    def batch_export(self):
        res = [r for r in self.batch_results if r is not None and not isinstance(r, Exception)]
        if not res:
            return
        fn, _ = QFileDialog.getSaveFileName(self, "SDF protonado do lote", f"lote_pH{self.ph:.1f}.sdf", "SDF (*.sdf)")
        if not fn:
            return
        thr = self.sp_thr.value() / 100
        w = Chem.SDWriter(fn)
        n = 0
        import tempfile
        import os
        for r in res:
            pop = r.thermo.populations_at(self.ph)
            nodes = [i for i in np.argsort(pop)[::-1] if pop[i] >= thr] or [int(np.argmax(pop))]
            with tempfile.NamedTemporaryFile(suffix=".sdf", delete=False) as tf:
                tmp = tf.name
            pipeline.write_sdf(r, nodes, self.ph, tmp)
            for m in Chem.SDMolSupplier(tmp, removeHs=False):
                if m is not None:
                    w.write(m)
                    n += 1
            os.remove(tmp)
        w.close()
        self.log_msg(f"Lote → {fn} ({n} estruturas)")

    # ------------------------------------------------------------- about
    def show_about(self):
        cal = pipeline.calibration()
        meta = cal.meta if cal else {}
        QMessageBox.about(self, "Rictusempra — método", f"""<h3>Rictusempra {__version__}</h3>
<p><b>Rede de microestados acoplada</b>: protômeros × tautômeros prototrópicos; nós invariantes a ressonância
(grafo + posições de H + carga), de modo que tautômeros compartilham os íons conjugados.</p>
<p><b>Preditores por aresta</b>: pkasolver GNN em <i>todas</i> as arestas; GFN2-xTB/ALPB(água) com ciclo
HA + OH⁻ → A⁻ + H₂O ou BH⁺ + H₂O → B + H₃O⁺, calibrado linearmente por classe de sítio; energias tautoméricas xTB.</p>
<p><b>Termodinâmica</b>: modelo de sítios acoplados (G_T + Σμ + ΣW), ajustado por mínimos quadrados ponderados,
com reponderação autoconsistente do GNN pela relevância populacional das arestas; Monte Carlo para bandas de 90%.</p>
<p><b>Proteína</b>: PROPKA 3 + modelo empírico (dessolvatação, Coulomb com cargas fracionárias no pH, ligações H).</p>
<p>Calibração: {json.dumps(meta) if meta else 'não treinada'}</p>
<p>EvoMol-Lab · BioME · UFRN</p>""")
