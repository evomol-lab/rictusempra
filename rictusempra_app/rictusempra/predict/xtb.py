"""Semiempirical (GFN2-xTB / ALPB water) micro-pKa and tautomer energies.

Proton bookkeeping uses explicit water species instead of an absolute proton
solvation free energy, choosing the isocoulombic-like reaction that keeps the
charge on both sides for better continuum-error cancellation:

  cationic acid   BH+ + H2O  ->  B   + H3O+      pKa_raw = dG/(RT ln10) - log[H2O]
  neutral/anionic HA  + OH-  ->  A-  + H2O       pKa_raw = dG/(RT ln10) + pKw + log[H2O]

pKa_raw is then mapped to experiment with a per-class linear calibration
(pKa = a_c * pKa_raw + b_c) fitted on the Baltruschat/IUPAC data
(``scripts/train_calibration.py``).  Tautomer edges use dE/(RT ln10) directly.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

HARTREE_KCAL = 627.509474
RT_LN10 = 1.364346          # kcal/mol at 298.15 K
LOG_H2O = 1.7436            # log10(55.5 M)
PKW = 14.0
TAUT_SIGMA = 1.6            # log units (~2.2 kcal/mol) for raw xTB tautomer energies

_ENERGY_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh")
_GSOLV_RE = re.compile(r"Gsolv\s+(-?\d+\.\d+)\s+Eh")
_TOTAL_FREE_RE = re.compile(r"TOTAL FREE ENERGY\s+(-?\d+\.\d+)\s+Eh")


def find_xtb() -> str | None:
    env = os.environ.get("RICTUSEMPRA_XTB")
    if env and Path(env).exists():
        return env
    roots = []
    if getattr(sys, "frozen", False):
        roots.append(Path(getattr(sys, "_MEIPASS", Path(sys.executable).parent)))
    here = Path(__file__).resolve()
    roots += [here.parents[2], here.parents[2] / "third_party"]
    for root in roots:
        for cand in root.glob("**/xtb.exe" if os.name == "nt" else "**/bin/xtb"):
            return str(cand)
    return shutil.which("xtb")


def available() -> bool:
    return find_xtb() is not None


@dataclass
class XTBSettings:
    gfn: int = 2
    solvent: str = "water"
    n_conformers: int = 8       # RDKit ETKDG conformers generated
    n_xtb: int = 1              # lowest-MMFF conformers re-optimised with xTB
    opt_level: str = "normal"
    thermo: bool = False        # add RRHO free energy via --ohess (slow)
    threads_per_job: int = 1

    def tag(self) -> str:
        return f"gfn{self.gfn}|{self.solvent}|c{self.n_conformers}/{self.n_xtb}|{self.opt_level}|{'G' if self.thermo else 'E'}"


# ---------------------------------------------------------------------------
# cache
# ---------------------------------------------------------------------------

def _cache_path() -> Path:
    base = Path(os.environ.get("LOCALAPPDATA", Path.home())) / "Rictusempra"
    base.mkdir(parents=True, exist_ok=True)
    return base / "xtb_cache.sqlite"


class _Cache:
    def __init__(self, path: Path | None = None):
        self.path = str(path or _cache_path())
        self.lock = threading.Lock()
        with sqlite3.connect(self.path) as c:
            c.execute("CREATE TABLE IF NOT EXISTS e (k TEXT PRIMARY KEY, v TEXT)")

    def get(self, k):
        with self.lock, sqlite3.connect(self.path) as c:
            r = c.execute("SELECT v FROM e WHERE k=?", (k,)).fetchone()
        return json.loads(r[0]) if r else None

    def put(self, k, v):
        with self.lock, sqlite3.connect(self.path) as c:
            c.execute("INSERT OR REPLACE INTO e VALUES (?,?)", (k, json.dumps(v)))


_CACHE: _Cache | None = None


def cache() -> _Cache:
    global _CACHE
    if _CACHE is None:
        _CACHE = _Cache()
    return _CACHE


# ---------------------------------------------------------------------------
# single-species calculation
# ---------------------------------------------------------------------------

def _conformers(mol: Chem.Mol, n: int, keep: int) -> list[Chem.Mol]:
    mh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    params.pruneRmsThresh = 0.4
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=max(1, n), params=params))
    if not cids:
        if AllChem.EmbedMolecule(mh, useRandomCoords=True, randomSeed=0xF00D) != 0:
            raise RuntimeError("3D embedding failed")
        cids = [0]
    energies = []
    try:
        props = AllChem.MMFFGetMoleculeProperties(mh)
        for cid in cids:
            ff = AllChem.MMFFGetMoleculeForceField(mh, props, confId=cid)
            ff.Minimize(maxIts=500)
            energies.append(ff.CalcEnergy())
    except Exception:
        for cid in cids:
            try:
                ff = AllChem.UFFGetMoleculeForceField(mh, confId=cid)
                ff.Minimize(maxIts=500)
                energies.append(ff.CalcEnergy())
            except Exception:
                energies.append(0.0)
    order = [c for _, c in sorted(zip(energies, cids))][:keep]
    out = []
    for cid in order:
        m = Chem.Mol(mh, confId=cid)
        conf = mh.GetConformer(cid)
        m.RemoveAllConformers()
        m.AddConformer(Chem.Conformer(conf), assignId=True)
        out.append(m)
    return out


def _write_xyz(m: Chem.Mol, path: Path):
    conf = m.GetConformer()
    lines = [str(m.GetNumAtoms()), "rictusempra"]
    for a in m.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        lines.append(f"{a.GetSymbol():2s} {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}")
    path.write_text("\n".join(lines) + "\n")


def _read_xyz_into(m: Chem.Mol, path: Path) -> Chem.Mol:
    rows = path.read_text().splitlines()[2:]
    conf = m.GetConformer()
    for i, row in enumerate(rows[: m.GetNumAtoms()]):
        x, y, z = map(float, row.split()[1:4])
        conf.SetAtomPosition(i, (x, y, z))
    return m


def run_xtb(m3d: Chem.Mol, charge: int, st: XTBSettings, xtb: str) -> tuple[float, Chem.Mol]:
    with tempfile.TemporaryDirectory(prefix="rxtb_") as td:
        td = Path(td)
        _write_xyz(m3d, td / "in.xyz")
        cmd = [xtb, "in.xyz", "--gfn", str(st.gfn), "--chrg", str(charge), "--uhf", "0",
               "--ohess" if st.thermo else "--opt", st.opt_level]
        if st.solvent:
            cmd += ["--alpb", st.solvent]
        env = dict(os.environ, OMP_NUM_THREADS=str(st.threads_per_job), OMP_STACKSIZE="500M",
                   MKL_NUM_THREADS=str(st.threads_per_job))
        flags = 0x08000000 if os.name == "nt" else 0   # CREATE_NO_WINDOW
        p = subprocess.run(cmd, cwd=td, capture_output=True, text=True, env=env, timeout=1800,
                           encoding="utf-8", errors="replace",
                           creationflags=flags)
        out = p.stdout
        if "normal termination" not in out and "normal termination" not in p.stderr:
            raise RuntimeError(f"xtb failed: {p.stderr[-400:]}")
        e = _TOTAL_FREE_RE.findall(out) if st.thermo else []
        e = e or _ENERGY_RE.findall(out)
        if not e:
            raise RuntimeError("xtb energy not found")
        mo = Chem.Mol(m3d)
        if (td / "xtbopt.xyz").exists():
            mo = _read_xyz_into(mo, td / "xtbopt.xyz")
        return float(e[-1]), mo


def species_energy(mol: Chem.Mol, st: XTBSettings | None = None, key: str | None = None,
                   want_geometry: bool = False):
    """Lowest xTB energy (Eh) over a small conformer ensemble; cached."""
    st = st or XTBSettings()
    xtb = find_xtb()
    if xtb is None:
        raise RuntimeError("xtb executable not found")
    from ..core.microstates import net_charge, state_key
    k = hashlib.sha1(f"{key or state_key(mol)}|{st.tag()}".encode()).hexdigest()
    hit = cache().get(k)
    if hit is not None and not want_geometry:
        return hit["E"]
    q = net_charge(mol)
    best_e, best_m = None, None
    for c in _conformers(mol, st.n_conformers, st.n_xtb):
        try:
            e, m = run_xtb(c, q, st, xtb)
        except Exception:
            continue
        if best_e is None or e < best_e:
            best_e, best_m = e, m
    if best_e is None:
        raise RuntimeError("all xtb runs failed")
    cache().put(k, {"E": best_e})
    return (best_e, best_m) if want_geometry else best_e


_REF = {"water": "O", "hydronium": "[OH3+]", "hydroxide": "[OH-]"}


def reference_energies(st: XTBSettings | None = None) -> dict[str, float]:
    st = st or XTBSettings()
    out = {}
    for name, smi in _REF.items():
        m = Chem.MolFromSmiles(smi)
        out[name] = species_energy(m, XTBSettings(st.gfn, st.solvent, 1, 1, st.opt_level, st.thermo),
                                   key=f"REF:{name}")
    return out


def raw_pka(e_prot: float, e_deprot: float, q_prot: int, ref: dict[str, float]) -> tuple[float, str]:
    """Uncalibrated pKa from the water-mediated proton-transfer reaction."""
    if q_prot >= 1:
        dg = (e_deprot + ref["hydronium"] - e_prot - ref["water"]) * HARTREE_KCAL
        return dg / RT_LN10 - LOG_H2O, "H3O+"
    dg = (e_deprot + ref["water"] - e_prot - ref["hydroxide"]) * HARTREE_KCAL
    return dg / RT_LN10 + PKW + LOG_H2O, "OH-"


# ---------------------------------------------------------------------------
# network annotation
# ---------------------------------------------------------------------------

def _ml_scale(cls_name: str) -> float:
    from ..core.sites import CLASS_BY_NAME
    sc = CLASS_BY_NAME.get(cls_name)
    return sc.ml_scale if sc else 1.0


def annotate_network(net, st: XTBSettings | None = None, calibration=None, nodes: list[int] | None = None,
                     max_workers: int | None = None, progress=None) -> dict:
    """Run xTB on the requested nodes and add ``xtb`` measurements to edges."""
    from ..core.microstates import Measurement
    st = st or XTBSettings()
    ref = reference_energies(st)
    todo = list(range(len(net.nodes))) if nodes is None else sorted(set(nodes))
    energies: dict[int, float] = {}
    workers = max_workers or max(1, (os.cpu_count() or 2) - 2)

    def job(i):
        n = net.nodes[i]
        try:
            return i, species_energy(n.mol, st, key=n.key)
        except Exception:
            return i, None

    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for i, e in ex.map(job, todo):
            done += 1
            if progress:
                progress(done, len(todo))
            if e is not None:
                energies[i] = e

    n_edges = 0
    for e in net.edges:
        if e.i not in energies or e.j not in energies:
            continue
        if e.kind == "prot":
            raw, refname = raw_pka(energies[e.i], energies[e.j], net.nodes[e.i].charge, ref)
            if calibration is not None:
                val, sig = calibration.correct_xtb(e.site_class, refname, raw)
            else:
                val, sig = 0.45 * raw + 3.0, 2.0     # generic fallback before training
            e.measurements.append(Measurement("xtb", float(val), float(sig) * _ml_scale(e.site_class)))
            e.xtb_raw = raw
        else:
            dg = (energies[e.j] - energies[e.i]) * HARTREE_KCAL / RT_LN10
            e.measurements.append(Measurement("xtb", float(dg), TAUT_SIGMA))
        n_edges += 1
    return {"energies": energies, "ref": ref, "n_edges": n_edges}
