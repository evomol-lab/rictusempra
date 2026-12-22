"""Web back end (used by RictusempraGUI.py, the Flask interface).

Two roles, both independent of Qt:

* ``run_job(job_dir)`` runs one calculation (single molecule or batch) in its own
  process. It reads ``job.json``, reports progress on stdout as
  ``@@progress <fraction> <message>`` lines, and writes for every molecule a
  pickle of the pipeline Result (``results/<k>.pkl``, used for the exports) and
  a JSON summary for the browser (``results/<k>.json``). Populations are sent on
  the full pH grid, so the browser moves the pH cursor without recomputing, as
  the desktop version does.
* rendering and export helpers that the server calls on a stored Result: 2D
  SVG depictions, 3D mol blocks, the pocket view, SDF / CSV / protonated PDB.
"""
from __future__ import annotations

import io
import json
import os
import pickle
import re
import sys
import time
import traceback
from pathlib import Path

import numpy as np

# Same qualitative palette as the desktop version (gui/theme.py), without Qt.
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#7F3C8D",
           "#F0E442", "#3969AC", "#E73F74", "#11A579", "#F2B701", "#80BA5A", "#A5AA99",
           "#008695", "#CF1C90", "#4B4B8F", "#F97B72", "#66C5CC", "#B497E7"]
OTHER = "#9A9A9A"
RELEVANT = 1e-4          # microstates below this population at every pH are left out of the views
BATCH_STRIDE = 2         # batch tables use every 2nd point of the 0.05 pH grid

# The pipeline reports in Portuguese (shared with the desktop version); the web
# interface is in English, like the other EvoMol-Lab web tools.
_TRANSLATIONS = [
    (r"^Enumerando protômeros × tautômeros$", "Enumerating protomers × tautomers"),
    (r"^GNN \(pkasolver\) em todas as arestas$", "pkasolver GNN on every protonation edge"),
    (r"^GFN2-xTB/ALPB\(água\): (\d+)/(\d+) microestados$", r"GFN2-xTB/ALPB (water): \1/\2 microstates"),
    (r"^Resolvendo rede em água \(referência\)$", "Solving the network in water (reference)"),
    (r"^PROPKA no complexo$", "PROPKA on the complex"),
    (r"^Deslocamentos ambientais dos sítios$", "Protein-environment shifts of the sites"),
    (r"^Mínimos quadrados na rede \+ Monte Carlo$", "Network least squares + Monte Carlo"),
    (r"^Pronto$", "Done"),
    (r"^Nenhum grupo ionizável na faixa de pKa −4…18\.$", "No ionisable group in the pKa window −4 to 18."),
    (r"^pkasolver/torch indisponível – GNN ignorado \((.*)\)\.$", r"pkasolver/torch unavailable: GNN skipped (\1)."),
    (r"^xTB aplicado aos (\d+) microestados mais relevantes de (\d+)\.$",
     r"xTB was applied to the \1 most relevant of \2 microstates."),
    (r"^Sem calibração xTB treinada – usando ajuste genérico\.$", "No trained xTB calibration: a generic fit was used."),
    (r"^Executável xtb não encontrado – camada semiempírica ignorada\.$",
     "The xtb executable was not found: the semiempirical layer was skipped."),
    (r"^Preditores inconsistentes nos ciclos \(RMS (.*)\); veja as faixas de incerteza\.$",
     r"The predictors disagree around thermodynamic cycles (RMS \1); see the uncertainty bands."),
    (r"^GFN2-xTB/ALPB ciclo com H₂O/H₃O⁺/OH⁻$", "GFN2-xTB/ALPB cycle with H₂O/H₃O⁺/OH⁻"),
    (r"^priors empíricos por classe$", "empirical priors per site class"),
    (r"^ambiente proteico \(PROPKA \+ modelo empírico\)$", "protein environment (PROPKA + empirical model)"),
    (r"^pdb2pqr indisponível \((.*)\); receptor sem H$", r"pdb2pqr unavailable (\1); receptor written without H"),
    (r"^receptor protonado por PDB2PQR/PROPKA em pH (.*)$", r"receptor protonated by PDB2PQR/PROPKA at pH \1"),
    (r"^PDB2PQR falhou \((.*)\); receptor exportado sem H$", r"PDB2PQR failed (\1); receptor written without H"),
]
_TRANSLATIONS = [(re.compile(a), b) for a, b in _TRANSLATIONS]


def tr(msg: str) -> str:
    for rx, rep in _TRANSLATIONS:
        if rx.search(msg):
            return rx.sub(rep, msg)
    return msg


def _f(x, nd=4):
    """JSON-friendly float (None for nan/inf)."""
    if x is None:
        return None
    x = float(x)
    return round(x, nd) if np.isfinite(x) else None


def _arr(a, nd=5):
    return [round(float(v), nd) for v in np.asarray(a, float)]


def node_colors(thermo) -> dict[int, str]:
    order = list(reversed(thermo.pop.max(axis=0).argsort()))
    return {int(i): (PALETTE[r] if r < len(PALETTE) else OTHER) for r, i in enumerate(order)}


def crossing(ph: np.ndarray, f: np.ndarray, level: float = 0.5) -> float | None:
    """First pH where f crosses ``level`` (linear interpolation), as the desktop SitePlot."""
    s = np.sign(f - level)
    cr = np.where(np.diff(s) != 0)[0]
    if not len(cr):
        return None
    j = cr[0]
    if f[j + 1] == f[j]:
        return float(ph[j])
    return float(ph[j] + (level - f[j]) * (ph[j + 1] - ph[j]) / (f[j + 1] - f[j]))


# ---------------------------------------------------------------------------
# summary for the browser
# ---------------------------------------------------------------------------

def summarize(res) -> dict:
    th, net = res.thermo, res.net
    ph = th.ph
    colors = node_colors(th)
    pmax = th.pop.max(axis=0)
    relevant = [int(i) for i in reversed(pmax.argsort()) if pmax[i] >= RELEVANT]
    rel = set(relevant)
    rest = [i for i in range(len(net.nodes)) if i not in rel]

    nodes = []
    for i in relevant:
        n = net.nodes[i]
        nodes.append({
            "idx": i, "label": n.label, "smiles": n.smiles, "charge": int(n.charge), "n_h": int(n.n_h),
            "g": _f(th.g[i], 3), "color": colors.get(i, OTHER),
            "tautomers": ", ".join(sorted({f"T{x[0] + 1}" for x in n.reps})) or f"T{n.tautomer + 1}",
            "pop": _arr(th.pop[:, i]), "lo": _arr(th.pop_lo[:, i]), "hi": _arr(th.pop_hi[:, i]),
        })

    macro = []
    unc = th.macro_pka_uncertainty()
    water = res.water.macro_pkas() if res.water is not None else []
    for j, (nh, pk) in enumerate(th.macro_pkas()):
        macro.append({"n_h": int(nh), "pka": _f(pk, 3), "unc": _f(unc[j], 3) if j < len(unc) else None,
                      "water": _f(water[j][1], 3) if j < len(water) else None})

    envs = {e.atom_idx: e for e in res.envs}
    sm = getattr(th, "site_model", None)
    kinds = {}
    for ss in net.sites.values():
        for s in ss:
            kinds.setdefault(s.atom_idx, s.kind)
    sites = []
    for k, a in enumerate(net.site_atoms):
        f = th.site_fraction_protonated(a)
        site = {"atom": int(a), "label": net.site_labels.get(a, str(a)), "kind": kinds.get(a, ""),
                "color": PALETTE[k % len(PALETTE)], "frac": _arr(f), "apparent": _f(crossing(ph, f), 3),
                "mu": None, "water_apparent": None, "env": None}
        if sm is not None:
            sites0 = net.sites.get(0, [])
            kk = next((kk for kk, s in enumerate(sites0) if s.atom_idx == a), None)
            if kk is not None and ("mu", 0, kk) in sm.index:
                site["mu"] = _f(abs(th.theta[sm.index[("mu", 0, kk)]]), 3)
        if res.water is not None:
            site["water_apparent"] = _f(crossing(res.water.ph, res.water.site_fraction_protonated(a)), 3)
        e = envs.get(a)
        if e is not None:
            site["env"] = _env_dict(e)
        sites.append(site)

    tauts = []
    from rdkit import Chem
    for t, f in th.tautomer_fractions().items():
        tauts.append({"t": int(t), "label": f"T{t + 1}", "smiles": Chem.MolToSmiles(net.tautomers[t]),
                      "color": PALETTE[t % len(PALETTE)], "frac": _arr(f)})

    edges = []
    for e in net.edges:
        if e.i in rel and e.j in rel:
            v = th.edge_pka.get((e.i, e.j))
            edges.append({"i": int(e.i), "j": int(e.j), "kind": e.kind, "pka": _f(v, 2)})

    out = {
        "name": res.name, "smiles": res.smiles, "in_protein": res.in_protein,
        "methods": [tr(m) for m in res.methods], "notes": [tr(n) for n in res.notes],
        "timings": {k: _f(v, 2) for k, v in res.timings.items()},
        "logp": _f(res.logp, 3),
        "ph": _arr(ph, 3),
        "stats": {"n_nodes": len(net.nodes), "n_edges": len(net.edges), "n_tautomers": len(net.tautomers),
                  "n_sites": len(net.site_atoms), "n_shown": len(relevant), "residual_rms": _f(th.residual_rms, 3)},
        "nodes": nodes,
        "others": _arr(th.pop[:, rest].sum(axis=1)) if rest else None,
        "n_others": len(rest),
        "max_h": int(max(n.n_h for n in net.nodes)),
        "charge": {str(q): _arr(y) for q, y in th.charge_fractions().items() if y.max() >= 0.005},
        "mean_charge": _arr(th.mean_charge(), 4),
        "pI": _f(th.isoelectric_point(), 3),
        "macro": macro,
        "sites": sites,
        "tautomers": tauts,
        "logd": _arr(th.logd(res.logp), 4),
        "edges": edges,
        "envs": [_env_dict(e) for e in res.envs],
        "residues": _propka_residues(res),
        "complex": None,
    }
    cx = getattr(res, "_complex", None)
    if cx is not None:
        out["complex"] = {"ligand": cx.ligand_id}
    return out


def _env_dict(e) -> dict:
    return {"label": e.label, "kind": e.kind, "total": _f(e.total, 3), "source": e.source,
            "burial": _f(e.burial, 3), "desolv": _f(e.desolv, 3), "coulomb": _f(e.coulomb, 3),
            "hbond": _f(e.hbond, 3), "propka": _f(e.propka, 3), "contacts": list(e.contacts[:6])}


def _propka_residues(res) -> list[dict]:
    cx = getattr(res, "_complex", None)
    if res.propka is None or cx is None:
        return []
    conf = cx.pose.GetConformer()
    lig = np.array([list(conf.GetAtomPosition(i)) for i in range(cx.pose.GetNumAtoms())])
    rows = []
    for g in res.propka.residues:
        d = float(np.min(np.linalg.norm(lig - g["xyz"], axis=1)))
        if d < 10:
            rows.append({"res": g["res"], "type": g["type"], "pka": _f(g["pka"], 2), "model": _f(g["model"], 2),
                         "dist": _f(d, 1),
                         "acid": g["type"] in ("ASP", "GLU", "CYS", "TYR", "C-")})
    rows.sort(key=lambda r: r["dist"])
    return rows


def batch_row(res, name: str, smiles: str) -> dict:
    th = res.thermo
    sl = slice(None, None, BATCH_STRIDE)
    pop = th.pop[sl]
    major = pop.argmax(axis=1)
    uniq = sorted(set(int(i) for i in major))
    pI = th.isoelectric_point()
    return {"name": name, "smiles": smiles, "ok": True,
            "major_smiles": {str(i): res.net.nodes[i].smiles for i in uniq},
            "major": [int(i) for i in major], "major_pop": _arr(pop.max(axis=1), 4),
            "mean_charge": _arr(th.mean_charge()[sl], 3), "logd": _arr(th.logd(res.logp)[sl], 3),
            "macro": [_f(pk, 2) for _, pk in th.macro_pkas() if 0 <= pk <= 14],
            "pI": _f(pI, 2) if pI is not None else None}


# ---------------------------------------------------------------------------
# job runner
# ---------------------------------------------------------------------------

def _progress(frac: float, msg: str):
    print(f"@@progress {frac:.4f} {tr(msg)}", flush=True)


def options_from(spec: dict):
    from . import pipeline
    o = spec.get("options", {})
    return pipeline.Options(use_gnn=bool(o.get("use_gnn", True)), use_xtb=bool(o.get("use_xtb", False)),
                            xtb_conformers=int(o.get("xtb_conformers", 8)),
                            max_tautomers=int(o.get("max_tautomers", 6)), max_sites=int(o.get("max_sites", 8)),
                            keto_enol=bool(o.get("keto_enol", False)), use_propka=bool(o.get("use_propka", True)),
                            env_ph=float(o.get("env_ph", 7.4)))


def read_batch(path: str) -> list[tuple[str, str]]:
    """(name, SMILES) pairs from SDF, SMI/TXT (SMILES [name]) or CSV (SMILES,name)."""
    import csv
    from rdkit import Chem
    items = []
    if path.lower().endswith((".sdf", ".sd")):
        for k, m in enumerate(Chem.SDMolSupplier(path)):
            if m is not None:
                nm = m.GetProp("_Name") if m.HasProp("_Name") and m.GetProp("_Name").strip() else f"mol{k + 1}"
                items.append((nm, Chem.MolToSmiles(m)))
        return items
    with open(path, newline="", errors="replace") as fh:
        is_csv = path.lower().endswith(".csv")
        for k, line in enumerate(fh):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            row = next(csv.reader([line])) if is_csv else line.split(None, 1)
            row = [c.strip() for c in row if c.strip()]
            if not row or Chem.MolFromSmiles(row[0]) is None:
                continue
            items.append((row[1] if len(row) > 1 else f"mol{k + 1}", row[0]))
    return items


def _save(job: Path, k: int, res, summary: dict):
    rd = job / "results"
    rd.mkdir(exist_ok=True)
    with open(rd / f"{k}.pkl", "wb") as fh:
        pickle.dump(res, fh, protocol=pickle.HIGHEST_PROTOCOL)
    with open(rd / f"{k}.json", "w") as fh:
        json.dump(summary, fh, separators=(",", ":"))


def _status(job: Path, state: str, error: str | None = None):
    with open(job / "status.json", "w") as fh:
        json.dump({"state": state, "error": error, "finished": time.time()}, fh)


def run_job(job_dir: str) -> int:
    import warnings
    warnings.filterwarnings("ignore")
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    job = Path(job_dir)
    spec = json.loads((job / "job.json").read_text())
    try:
        from rdkit import Chem
        from . import pipeline
        opts = options_from(spec)
        if spec["action"] == "batch":
            items = read_batch(str(job / "input" / spec["batch_file"]))
            if not items:
                raise ValueError("No valid molecule was found in the list.")
            print(f"Batch of {len(items)} molecules", flush=True)
            rows = []
            for k, (nm, smi) in enumerate(items):
                _progress(k / len(items), f"Molecule {k + 1}/{len(items)}: {nm}")
                try:
                    r = pipeline.run(smi, opts, name=nm)
                    r._complex = None
                    _save(job, k, r, summarize(r))
                    rows.append(batch_row(r, nm, smi))
                    print(f"  {nm}: {len(r.net.nodes)} microstates, macro pKa "
                          + ", ".join(f"{pk:.2f}" for _, pk in r.thermo.macro_pkas()), flush=True)
                except Exception as exc:
                    rows.append({"name": nm, "smiles": smi, "ok": False, "error": f"{type(exc).__name__}: {exc}"})
                    print(f"  {nm}: failed ({type(exc).__name__}: {exc})", flush=True)
            ph = None
            for k, row in enumerate(rows):
                if row["ok"]:
                    ph = json.loads((job / "results" / f"{k}.json").read_text())["ph"][::BATCH_STRIDE]
                    break
            with open(job / "batch.json", "w") as fh:
                json.dump({"ph": ph, "items": rows}, fh, separators=(",", ":"))
            _progress(1.0, "Pronto")
        else:
            cx = None
            name = spec.get("name") or ""
            smiles = spec.get("smiles") or None
            prot = spec.get("protein")
            if prot:
                from .protein import environment as env
                inp = job / "input"
                cx = env.load_complex(str(inp / prot["pdb"]), ligand=prot.get("ligand") or None,
                                      template_smiles=smiles,
                                      ligand_file=str(inp / prot["pose"]) if prot.get("pose") else None)
                opts.complex = cx
                mol_in = cx.pose
                print(f"Complex: {prot['pdb']}, ligand {cx.ligand_id}, {len(cx.protein)} receptor atoms", flush=True)
            else:
                if not smiles or Chem.MolFromSmiles(smiles) is None:
                    raise ValueError("Invalid SMILES.")
                mol_in = smiles
            print(f"Molecule: {name or smiles}", flush=True)
            print(f"Methods: GNN={opts.use_gnn} xTB={opts.use_xtb} tautomers<={opts.max_tautomers} "
                  f"sites<={opts.max_sites} keto-enol={opts.keto_enol} protein={cx is not None}", flush=True)
            r = pipeline.run(mol_in, opts, name=name, progress=lambda m, f: _progress(f, m))
            r._complex = cx
            th = r.thermo
            print(f"{len(r.net.nodes)} microstates, {len(r.net.edges)} edges, {len(r.net.tautomers)} tautomer(s); "
                  f"cycle residual {th.residual_rms:.2f}; "
                  + ", ".join(f"{k} {v:.1f}s" for k, v in r.timings.items()), flush=True)
            for n in r.notes:
                print("  note: " + tr(n), flush=True)
            _save(job, 0, r, summarize(r))
        _status(job, "done")
        return 0
    except Exception as exc:
        traceback.print_exc()
        _status(job, "failed", f"{type(exc).__name__}: {exc}")
        return 1


# ---------------------------------------------------------------------------
# helpers on a stored Result
# ---------------------------------------------------------------------------

def load_result(job_dir: str, k: int):
    with open(Path(job_dir) / "results" / f"{k}.pkl", "rb") as fh:
        return pickle.load(fh)


def ph_index(th, ph: float) -> int:
    return int(np.clip(np.searchsorted(th.ph, ph), 0, len(th.ph) - 1))


def _hex_to_rgb(h: str):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))


def mol_svg(mol, w: int = 360, h: int = 280, highlight: dict | None = None, notes: dict | None = None) -> str:
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D
    m = Chem.Mol(mol)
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
    for idx, col in (highlight or {}).items():
        hl.append(idx)
        r, g, b = _hex_to_rgb(col)
        cols[idx] = (0.62 + 0.38 * r, 0.62 + 0.38 * g, 0.62 + 0.38 * b)
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=hl, highlightAtomColors=cols,
                                       highlightBonds=[], highlightAtomRadii={i: 0.38 for i in hl})
    d.FinishDrawing()
    return d.GetDrawingText()


def node_svg(res, node: int, ph: float | None, w: int, h: int) -> str:
    """Depiction of a microstate; with ph, site atoms carry their % protonation (summary card)."""
    n = res.net.nodes[node]
    if ph is None:
        return mol_svg(n.mol, w, h)
    th = res.thermo
    k = ph_index(th, ph)
    col = node_colors(th).get(node, OTHER)
    notes, hl = {}, {}
    for a in res.net.site_atoms:
        notes[a] = f"{th.site_fraction_protonated(a)[k] * 100:.0f}%"
        hl[a] = col
    return mol_svg(n.mol, w, h, highlight=hl, notes=notes)


def node_molblock(res, node: int) -> str:
    from rdkit import Chem
    from . import pipeline
    m = pipeline.microstate_in_pose(res, node) if getattr(res, "_complex", None) is not None else None
    m = m or pipeline.embed_3d(res.net.nodes[node].mol)
    return Chem.MolToMolBlock(m) if m is not None else ""


def pocket_view(res) -> dict:
    cx = res._complex
    prot = "\n".join(l for l in cx.pdb_text.splitlines() if l.startswith("ATOM"))
    conf = cx.pose.GetConformer()
    lx = np.array([list(conf.GetAtomPosition(k)) for k in range(cx.pose.GetNumAtoms())])
    seen = {}
    for at in cx.protein:
        if np.min(np.linalg.norm(lx - at.xyz, axis=1)) < 4.5:
            seen[(at.chain or "A", at.resnum)] = f"{at.resname}{at.resnum}"
    return {"pdb": prot, "pocket": [[c, r, lab] for (c, r), lab in seen.items()]}


def select_nodes(res, ph: float, min_pop_pct: float) -> list[int]:
    pop = res.thermo.populations_at(ph)
    thr = min_pop_pct / 100.0
    return [int(i) for i in np.argsort(pop)[::-1] if pop[i] >= thr] or [int(np.argmax(pop))]


def sdf_text(results: list, ph: float, min_pop_pct: float) -> tuple[str, int]:
    """Microstates with population >= threshold at ph, for one or many results."""
    import tempfile
    from rdkit import Chem
    from . import pipeline
    out = io.StringIO()
    w = Chem.SDWriter(out)
    n = 0
    for res in results:
        nodes = select_nodes(res, ph, min_pop_pct)
        fd, tmp = tempfile.mkstemp(suffix=".sdf")
        os.close(fd)
        try:
            pipeline.write_sdf(res, nodes, ph, tmp, use_pose=getattr(res, "_complex", None) is not None)
            for m in Chem.SDMolSupplier(tmp, removeHs=False):
                if m is not None:
                    w.write(m)
                    n += 1
        finally:
            os.remove(tmp)
    w.close()
    return out.getvalue(), n


def microstates_csv(res, ph: float) -> str:
    import csv
    th = res.thermo
    pop = th.populations_at(ph)
    lo, hi = th.band_at(ph)
    out = io.StringIO()
    wr = csv.writer(out)
    wr.writerow(["microstate", "smiles", "charge", "n_H", "G_log10", f"percent_pH_{ph:.2f}", "ci90_low",
                 "ci90_high", "tautomers"])
    for i in np.argsort(pop)[::-1]:
        n = res.net.nodes[i]
        if th.pop[:, i].max() < RELEVANT:
            continue
        wr.writerow([n.label, n.smiles, n.charge, n.n_h, f"{th.g[i]:.3f}", f"{pop[i] * 100:.3f}",
                     f"{lo[i] * 100:.2f}", f"{hi[i] * 100:.2f}",
                     " ".join(sorted({f"T{x[0] + 1}" for x in n.reps}))])
    return out.getvalue()


def complex_pdb(res, ph: float) -> tuple[str, str]:
    from . import pipeline
    from .protein.protonate import protonated_complex_pdb
    i = int(np.argmax(res.thermo.populations_at(ph)))
    lig = pipeline.microstate_in_pose(res, i)
    txt, msg = protonated_complex_pdb(res._complex, lig, ph)
    return txt.replace(f"REMARK   1 {msg}", f"REMARK   1 {tr(msg)}", 1), tr(msg)


if __name__ == "__main__":
    sys.exit(run_job(sys.argv[1]))
