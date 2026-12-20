"""Write a protonated complex: receptor via PDB2PQR/PROPKA at the working pH +
ligand microstate (with H) at its pose."""
from __future__ import annotations

import io
import tempfile
from pathlib import Path

from rdkit import Chem


def _write_protein(protein) -> str:
    out = io.StringIO()
    for k, a in enumerate(protein, 1):
        out.write(f"ATOM  {k:5d} {a.name:<4s} {a.resname:>3s} {a.chain or 'A'}{a.resnum:4d}{a.icode or ' '}"
                  f"   {a.xyz[0]:8.3f}{a.xyz[1]:8.3f}{a.xyz[2]:8.3f}  1.00  0.00          {a.element:>2s}\n")
    out.write("END\n")
    return out.getvalue()


def protonate_receptor(protein, ph: float) -> tuple[str, str]:
    """Return (pdb_text, message). Falls back to the input heavy atoms on failure."""
    atoms = [a for a in protein if a.record == "ATOM"]
    by_res: dict = {}
    for a in atoms:
        by_res.setdefault((a.chain, a.resnum, a.icode), set()).add(a.name)
    broken = {k for k, names in by_res.items() if not {"N", "CA", "C"} <= names}
    raw = _write_protein([a for a in atoms if (a.chain, a.resnum, a.icode) not in broken])
    try:
        from pdb2pqr.main import build_main_parser, main_driver
    except Exception as exc:  # pragma: no cover
        return raw, f"pdb2pqr indisponível ({exc}); receptor sem H"
    with tempfile.TemporaryDirectory(prefix="rp2q_") as td:
        src, pqr, pdb = (str(Path(td) / x) for x in ("in.pdb", "out.pqr", "out.pdb"))
        Path(src).write_text(raw)
        args = build_main_parser().parse_args(
            ["--ff=AMBER", "--ffout=AMBER", "--titration-state-method=propka", f"--with-ph={ph:.2f}",
             "--pdb-output", pdb, "--keep-chain", src, pqr])
        try:
            import logging
            logging.getLogger("pdb2pqr").setLevel(logging.ERROR)
            logging.getLogger("propka").setLevel(logging.ERROR)
            main_driver(args)
            return Path(pdb).read_text(), f"receptor protonado por PDB2PQR/PROPKA em pH {ph:.2f}"
        except Exception as exc:
            return raw, f"PDB2PQR falhou ({type(exc).__name__}); receptor exportado sem H"


def ligand_pdb_block(lig: Chem.Mol, resname: str = "LIG", chain: str = "L", resnum: int = 999) -> str:
    m = Chem.Mol(lig)
    counts = {}
    for a in m.GetAtoms():
        el = a.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f"{el}{counts[el]}"[:4].ljust(4))
        info.SetResidueName(resname)
        info.SetChainId(chain)
        info.SetResidueNumber(resnum)
        info.SetIsHeteroAtom(True)
        a.SetMonomerInfo(info)
    blk = Chem.MolToPDBBlock(m, flavor=4)
    return "\n".join(l for l in blk.splitlines() if l.startswith(("HETATM", "CONECT")))


def protonated_complex_pdb(cx, ligand: Chem.Mol, ph: float) -> tuple[str, str]:
    rec, msg = protonate_receptor(cx.protein, ph)
    rec_lines = [l for l in rec.splitlines() if l.startswith(("ATOM", "HETATM", "TER"))]
    header = [f"REMARK   1 RICTUSEMPRA protonated complex at pH {ph:.2f}", f"REMARK   1 {msg}",
              f"REMARK   1 ligand microstate: {Chem.MolToSmiles(Chem.RemoveHs(ligand))}"]
    return "\n".join(header + rec_lines + ["TER", ligand_pdb_block(ligand), "END"]) + "\n", msg
