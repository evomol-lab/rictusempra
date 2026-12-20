"""Command-line interface.

  python -m rictusempra predict "SMILES" --ph 7.4 [--xtb] [--sdf out.sdf] [--csv sweep.csv]
  python -m rictusempra batch ligands.smi --ph 7.4 --sdf protonated.sdf [--min-pop 10]
  python -m rictusempra pocket complex.pdb --ligand OHT:A:600 --smiles "..." --ph 7.4
"""
from __future__ import annotations

import argparse
import sys

import numpy as np


def _report(res, ph):
    th = res.thermo
    p = th.populations_at(ph)
    lo, hi = th.band_at(ph)
    print(f"# {res.name}   ({'protein pocket' if res.in_protein else 'water'}; {' + '.join(res.methods)})")
    print(f"  microstates {len(res.net.nodes)}, tautomers {len(res.net.tautomers)}, sites {len(res.net.site_atoms)}, "
          f"cycle inconsistency {th.residual_rms:.2f}")
    unc = th.macro_pka_uncertainty()
    print("  macro pKa: " + ", ".join(f"{pk:.2f}±{u:.2f}" for (_, pk), u in zip(th.macro_pkas(), unc)))
    pI = th.isoelectric_point()
    if pI is not None:
        print(f"  pI {pI:.2f}")
    print(f"  populations at pH {ph:.2f}:")
    for i in np.argsort(p)[::-1][:8]:
        if p[i] < 0.001:
            break
        n = res.net.nodes[i]
        print(f"    {n.label:4s} {p[i] * 100:6.2f}%  [{lo[i] * 100:5.1f}-{hi[i] * 100:5.1f}]  z={n.charge:+d}  {n.smiles}")
    for nt in res.notes:
        print("  note:", nt)


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    import warnings
    warnings.filterwarnings("ignore", category=FutureWarning)
    from . import pipeline
    ap = argparse.ArgumentParser(prog="rictusempra")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("predict", "batch", "pocket"):
        s = sub.add_parser(name)
        s.add_argument("input")
        s.add_argument("--ph", type=float, default=7.4)
        s.add_argument("--xtb", action="store_true", help="add the GFN2-xTB/ALPB layer")
        s.add_argument("--no-gnn", action="store_true")
        s.add_argument("--tautomers", type=int, default=6)
        s.add_argument("--keto-enol", action="store_true")
        s.add_argument("--sdf")
        s.add_argument("--csv")
        s.add_argument("--min-pop", type=float, default=10.0, help="%% threshold for SDF export")
        if name == "pocket":
            s.add_argument("--ligand", help="RES:CHAIN:NUM of the HETATM ligand")
            s.add_argument("--pose", help="ligand pose file (sdf/mol2) instead of HETATM")
            s.add_argument("--smiles", help="template SMILES for bond orders")
            s.add_argument("--no-propka", action="store_true")
            s.add_argument("--pdb-out", help="write protonated complex PDB")
    a = ap.parse_args(argv)
    opts = pipeline.Options(use_gnn=not a.no_gnn, use_xtb=a.xtb, max_tautomers=a.tautomers, keto_enol=a.keto_enol,
                            env_ph=a.ph)

    def export(res):
        if a.sdf:
            p = res.thermo.populations_at(a.ph)
            nodes = [i for i in np.argsort(p)[::-1] if p[i] * 100 >= a.min_pop] or [int(np.argmax(p))]
            pipeline.write_sdf(res, nodes, a.ph, a.sdf, use_pose=res.in_protein)
        if a.csv:
            res.thermo.sweep_table(0.1).to_csv(a.csv, index=False)

    if a.cmd == "predict":
        res = pipeline.run(a.input, opts)
        _report(res, a.ph)
        export(res)
    elif a.cmd == "batch":
        from rdkit import Chem
        mols = []
        if a.input.lower().endswith(".sdf"):
            for k, m in enumerate(Chem.SDMolSupplier(a.input)):
                if m is not None:
                    mols.append((m.GetProp("_Name") if m.HasProp("_Name") else f"mol{k + 1}", Chem.MolToSmiles(m)))
        else:
            for k, line in enumerate(open(a.input)):
                parts = line.split()
                if parts and Chem.MolFromSmiles(parts[0]) is not None:
                    mols.append((parts[1] if len(parts) > 1 else f"mol{k + 1}", parts[0]))
        w = Chem.SDWriter(a.sdf) if a.sdf else None
        for nm, smi in mols:
            res = pipeline.run(smi, opts, name=nm)
            _report(res, a.ph)
            if w is not None:
                import tempfile, os
                p = res.thermo.populations_at(a.ph)
                nodes = [i for i in np.argsort(p)[::-1] if p[i] * 100 >= a.min_pop] or [int(np.argmax(p))]
                fd, tmp = tempfile.mkstemp(suffix=".sdf"); os.close(fd)
                pipeline.write_sdf(res, nodes, a.ph, tmp)
                for m in Chem.SDMolSupplier(tmp, removeHs=False):
                    if m is not None:
                        w.write(m)
                os.remove(tmp)
        if w is not None:
            w.close()
    else:
        from .protein import environment as env
        cx = env.load_complex(a.input, a.ligand, a.smiles, a.pose)
        opts.complex = cx
        opts.use_propka = not a.no_propka
        res = pipeline.run(cx.pose, opts, name=cx.ligand_id)
        res._complex = cx
        print("  water reference macro pKa: " + ", ".join(f"{pk:.2f}" for _, pk in res.water.macro_pkas()))
        for e in res.envs:
            print(f"  site {e.label}: dpKa {e.total:+.2f} ({e.source}; desolv {e.desolv:+.2f} coul {e.coulomb:+.2f} "
                  f"hb {e.hbond:+.2f} burial {e.burial:.2f})")
        _report(res, a.ph)
        export(res)
        if a.pdb_out:
            from .protein.protonate import protonated_complex_pdb
            i = int(np.argmax(res.thermo.populations_at(a.ph)))
            txt, msg = protonated_complex_pdb(cx, pipeline.microstate_in_pose(res, i), a.ph)
            open(a.pdb_out, "w").write(txt)
            print("  complex:", msg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
