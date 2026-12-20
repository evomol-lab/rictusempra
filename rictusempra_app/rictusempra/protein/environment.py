"""Protein-environment pKa shifts for the ligand's titratable sites.

Two layers:

1. **PROPKA 3** (Olsson et al. 2011; Sondergaard et al. 2011) is run on the
   complex.  For ligand groups PROPKA recognises (amines, carboxylates,
   aromatic N, guanidines/amidines ...) its Delta pKa = pKa_complex -
   pKa_model is used directly.  PROPKA also returns the residues' pKa in
   presence of the ligand (ligand <-> protein coupling).
2. An **empirical PROPKA-like model** covers every site (phenols, sulfonamides,
   tetrazoles... which PROPKA ignores):
     * desolvation  ~ +/- D * burial                (acids up, bases down)
     * Coulomb with fractional residue charges at the working pH, screened by
       a burial-dependent dielectric
     * hydrogen-bond stabilisation of the ionised form by donors (acids) or
       acceptors (bases) within 3.2 A.
The resulting Delta pKa enters the microstate network as an additive shift on
every protonation edge of the site, so tautomer/protomer populations inside
the pocket stay thermodynamically consistent.
"""
from __future__ import annotations

import io
import os
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

COULOMB = 332.0636        # kcal A / (mol e^2)
RT_LN10 = 1.364346
DESOLV_MAX = 2.0          # log units at full burial
HBOND_DPKA = 0.8
HBOND_CUT = 3.2
BURIAL_N_MIN, BURIAL_N_MAX, BURIAL_R = 300, 650, 15.0

ACID_RES = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2"), "CYS": ("SG",), "TYR": ("OH",),
            "C-": ("OXT",)}
BASE_RES = {"LYS": ("NZ",), "ARG": ("NH1", "NH2", "NE"), "HIS": ("ND1", "NE2"), "N+": ("N",)}
DEFAULT_RES_PKA = {"ASP": 3.8, "GLU": 4.5, "CYS": 9.0, "TYR": 10.0, "LYS": 10.5, "ARG": 12.5,
                   "HIS": 6.5, "C-": 3.2, "N+": 8.0}
DONOR_ATOMS = {("*", "N"), ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"), ("LYS", "NZ"),
               ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"), ("HIS", "ND1"), ("HIS", "NE2"),
               ("ASN", "ND2"), ("GLN", "NE2"), ("TRP", "NE1"), ("HOH", "O")}
ACCEPTOR_ATOMS = {("*", "O"), ("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"),
                  ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"), ("ASN", "OD1"), ("GLN", "OE1"),
                  ("HIS", "ND1"), ("HIS", "NE2"), ("HOH", "O"), ("MET", "SD")}


@dataclass
class PDBAtom:
    record: str
    name: str
    resname: str
    chain: str
    resnum: int
    icode: str
    xyz: np.ndarray
    element: str
    altloc: str = ""

    @property
    def res_id(self) -> str:
        return f"{self.resname} {self.chain}{self.resnum}{self.icode}".strip()


def parse_pdb(text: str) -> list[PDBAtom]:
    atoms = []
    for line in text.splitlines():
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        alt = line[16:17].strip()
        if alt not in ("", "A", "1"):
            continue
        try:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError:
            continue
        name = line[12:16].strip()
        el = line[76:78].strip() or "".join(c for c in name if c.isalpha())[:1]
        atoms.append(PDBAtom(rec, name, line[17:20].strip(), line[21:22].strip(),
                             int(line[22:26]), line[26:27].strip(), xyz, el.upper(), alt))
    return atoms


def list_ligands(atoms: list[PDBAtom]) -> list[str]:
    seen = []
    skip = {"HOH", "WAT", "NA", "CL", "K", "MG", "ZN", "CA", "SO4", "PO4", "GOL", "EDO", "DMS", "ACT"}
    for a in atoms:
        if a.record == "HETATM" and a.resname not in skip:
            rid = f"{a.resname}:{a.chain}:{a.resnum}"
            if rid not in seen:
                seen.append(rid)
    return seen


# ---------------------------------------------------------------------------
# ligand pose handling
# ---------------------------------------------------------------------------

def ligand_from_complex(pdb_text: str, ligand_id: str, template_smiles: str | None) -> Chem.Mol:
    """Extract ``RES:CHAIN:NUM`` as an RDKit mol with bond orders from a template."""
    resn, chain, num = ligand_id.split(":")
    lines = [l for l in pdb_text.splitlines()
             if l.startswith("HETATM") and l[17:20].strip() == resn and l[21:22].strip() == chain
             and l[22:26].strip() == num and l[16:17].strip() in ("", "A", "1")]
    block = "\n".join(lines) + "\nEND\n"
    pose = Chem.MolFromPDBBlock(block, removeHs=True, sanitize=False, proximityBonding=True)
    if pose is None:
        raise ValueError("could not read ligand atoms")
    if template_smiles:
        tmpl = Chem.MolFromSmiles(template_smiles)
        pose = AllChem.AssignBondOrdersFromTemplate(tmpl, pose)
    else:
        from rdkit.Chem import rdDetermineBonds
        pose = Chem.RWMol(pose)
        mh = Chem.AddHs(pose, addCoords=True)
        rdDetermineBonds.DetermineBondOrders(mh, charge=0)
        pose = Chem.RemoveHs(mh)
    Chem.SanitizeMol(pose)
    return pose


def ligand_from_file(path: str) -> Chem.Mol:
    p = path.lower()
    if p.endswith((".sdf", ".mol", ".sd")):
        m = next(iter(Chem.SDMolSupplier(path, removeHs=False)))
    elif p.endswith(".mol2"):
        m = Chem.MolFromMol2File(path, removeHs=False)
    elif p.endswith(".pdb"):
        m = Chem.MolFromPDBFile(path, removeHs=False)
    else:
        raise ValueError("ligand pose must be .sdf/.mol/.mol2/.pdb")
    if m is None:
        raise ValueError("could not read ligand pose")
    return Chem.RemoveHs(m)


def map_pose_to_parent(pose: Chem.Mol, parent: Chem.Mol) -> dict[int, int]:
    """parent atom index -> pose atom index (heavy atoms, charge/H agnostic)."""
    def skeleton(m):
        rw = Chem.RWMol(m)
        for a in rw.GetAtoms():
            a.SetFormalCharge(0)
            a.SetNoImplicit(False)
            a.SetNumExplicitHs(0)
            a.SetIsAromatic(False)
        for b in rw.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        q = rw.GetMol()
        q.UpdatePropertyCache(strict=False)
        return q
    sp, sl = skeleton(parent), skeleton(pose)
    match = sl.GetSubstructMatch(sp)
    if not match:
        raise ValueError("ligand pose does not match the molecule")
    return {i: j for i, j in enumerate(match)}


# ---------------------------------------------------------------------------
# PROPKA
# ---------------------------------------------------------------------------

@dataclass
class PropkaResult:
    residues: list[dict] = field(default_factory=list)   # protein groups
    ligand: list[dict] = field(default_factory=list)     # ligand groups (xyz, dpka...)
    error: str | None = None


def write_complex_pdb(protein: list[PDBAtom], pose: Chem.Mol, resname: str = "LIG") -> str:
    out = io.StringIO()
    k = 1
    for a in protein:
        out.write(f"{a.record:<6s}{k:5d} {a.name:<4s} {a.resname:>3s} {a.chain or 'A'}{a.resnum:4d}{a.icode or ' '}"
                  f"   {a.xyz[0]:8.3f}{a.xyz[1]:8.3f}{a.xyz[2]:8.3f}  1.00  0.00          {a.element:>2s}\n")
        k += 1
    conf = pose.GetConformer()
    counts: dict[str, int] = {}
    for at in pose.GetAtoms():
        el = at.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        nm = f"{el}{counts[el]}"[:4]
        p = conf.GetAtomPosition(at.GetIdx())
        out.write(f"HETATM{k:5d} {nm:<4s} {resname:>3s} L 999    {p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {el:>2s}\n")
        k += 1
    out.write("END\n")
    return out.getvalue()


def run_propka(complex_pdb: str) -> PropkaResult:
    try:
        import propka.run as pr
    except Exception as exc:  # pragma: no cover
        return PropkaResult(error=f"PROPKA not available: {exc}")
    with tempfile.TemporaryDirectory(prefix="rpk_") as td:
        f = Path(td) / "complex.pdb"
        f.write_text(complex_pdb)
        cwd = os.getcwd()
        try:
            os.chdir(td)
            import logging
            logging.getLogger("propka").setLevel(logging.ERROR)
            mol = pr.single(str(f), optargs=["--quiet"], write_pka=False)
        except Exception as exc:
            return PropkaResult(error=f"PROPKA failed: {exc}")
        finally:
            os.chdir(cwd)
    res = PropkaResult()
    conf = mol.conformations["AVR"]
    for g in conf.groups:
        if not g.titratable and g.atom.type != "hetatm":
            continue
        d = {"type": g.residue_type, "res": f"{g.atom.res_name} {g.atom.chain_id}{g.atom.res_num}",
             "atom": g.atom.name, "pka": float(g.pka_value), "model": float(g.model_pka),
             "buried": float(g.buried), "xyz": np.array([g.atom.x, g.atom.y, g.atom.z])}
        if g.atom.type == "hetatm":
            res.ligand.append(d)
        elif g.residue_type in DEFAULT_RES_PKA or g.residue_type in ("N+", "C-"):
            res.residues.append(d)
    return res


# ---------------------------------------------------------------------------
# empirical environment model
# ---------------------------------------------------------------------------

@dataclass
class SiteEnvironment:
    atom_idx: int
    label: str
    kind: str
    burial: float
    desolv: float
    coulomb: float
    hbond: float
    propka: float | None
    contacts: list[str]

    @property
    def total(self) -> float:
        return self.propka if self.propka is not None else self.desolv + self.coulomb + self.hbond

    @property
    def source(self) -> str:
        return "PROPKA" if self.propka is not None else "empirical"


def _residue_charges(protein: list[PDBAtom], ph: float, propka: PropkaResult | None):
    pka_by_res = {}
    if propka is not None:
        for r in propka.residues:
            pka_by_res[(r["res"].split()[0], r["res"].split()[1])] = r["pka"]
    charges = []   # (xyz, q, label)
    by_res: dict[tuple, list[PDBAtom]] = {}
    for a in protein:
        by_res.setdefault((a.resname, a.chain, a.resnum), []).append(a)
    for (rn, ch, num), atoms in by_res.items():
        key = (rn, f"{ch}{num}")
        if rn in ACID_RES:
            pts = [a.xyz for a in atoms if a.name in ACID_RES[rn]]
            if pts:
                pka = pka_by_res.get(key, DEFAULT_RES_PKA[rn])
                charges.append((np.mean(pts, axis=0), -1.0 / (1.0 + 10 ** (pka - ph)), f"{rn} {ch}{num}"))
        elif rn in BASE_RES:
            pts = [a.xyz for a in atoms if a.name in BASE_RES[rn]]
            if pts:
                pka = pka_by_res.get(key, DEFAULT_RES_PKA[rn])
                charges.append((np.mean(pts, axis=0), 1.0 / (1.0 + 10 ** (ph - pka)), f"{rn} {ch}{num}"))
    return charges


def site_environments(net, pose: Chem.Mol, protein: list[PDBAtom], ph: float = 7.4,
                      use_propka: bool = True, propka: PropkaResult | None = None) -> list[SiteEnvironment]:
    mapping = map_pose_to_parent(pose, net.parent)
    conf = pose.GetConformer()
    prot_xyz = np.array([a.xyz for a in protein if a.element != "H" and a.resname not in ("HOH", "WAT")])
    heavy = [a for a in protein if a.element != "H"]
    charges = _residue_charges(protein, ph, propka)
    kinds = {}
    for t, sites in net.sites.items():
        for s in sites:
            kinds.setdefault(s.atom_idx, s.kind)
    out = []
    for atom in net.site_atoms:
        kind = kinds.get(atom, "acid")
        p = np.array(conf.GetAtomPosition(mapping[atom]))
        d = np.linalg.norm(prot_xyz - p, axis=1)
        n15 = int(np.sum(d < BURIAL_R))
        burial = float(np.clip((n15 - BURIAL_N_MIN) / (BURIAL_N_MAX - BURIAL_N_MIN), 0.0, 1.0))
        q_ion = -1.0 if kind == "acid" else 1.0
        desolv = (DESOLV_MAX if kind == "acid" else -DESOLV_MAX) * burial
        eps = 4.0 + 76.0 * (1.0 - burial) ** 2
        dg = 0.0
        contacts = []
        for xyz, q, lab in charges:
            r = float(np.linalg.norm(xyz - p))
            if r < 2.5 or r > 12.0 or abs(q) < 0.05:
                continue
            e = COULOMB * q_ion * q / (eps * r)
            dg += e
            if abs(e / RT_LN10) > 0.2:
                contacts.append(f"{lab} ({r:.1f} A, {'-' if q < 0 else '+'})")
        coul = (dg / RT_LN10) if kind == "acid" else (-dg / RT_LN10)
        hb = 0.0
        partners = DONOR_ATOMS if kind == "acid" else ACCEPTOR_ATOMS
        for a in heavy:
            if a.element not in ("N", "O", "S"):
                continue
            if ((a.resname, a.name) in partners) or (("*", a.name) in partners and a.record == "ATOM"):
                r = float(np.linalg.norm(a.xyz - p))
                if r < HBOND_CUT:
                    hb += (-HBOND_DPKA if kind == "acid" else HBOND_DPKA) * (1.0 - max(0.0, r - 2.6) / 0.6)
                    contacts.append(f"H-bond {a.res_id}:{a.name} ({r:.1f} A)")
        hb = float(np.clip(hb, -2.4, 2.4))
        pk = None
        if use_propka and propka is not None:
            for g in propka.ligand:
                if np.linalg.norm(g["xyz"] - p) < 0.3:
                    pk = g["pka"] - g["model"]
        out.append(SiteEnvironment(atom, net.site_labels.get(atom, str(atom)), kind, burial,
                                   desolv, coul, hb, pk, contacts))
    return out


def apply_environment(net, envs: list[SiteEnvironment]):
    shift = {e.atom_idx: e.total for e in envs}
    for e in net.edges:
        if e.kind == "prot":
            e.env_shift = shift.get(e.atom_idx, 0.0)


@dataclass
class ComplexSetup:
    protein: list[PDBAtom]
    pose: Chem.Mol
    ligand_id: str
    pdb_text: str


def load_complex(pdb_path: str, ligand: str | None = None, template_smiles: str | None = None,
                 ligand_file: str | None = None) -> ComplexSetup:
    text = Path(pdb_path).read_text(errors="replace")
    atoms = parse_pdb(text)
    if ligand_file:
        pose = ligand_from_file(ligand_file)
        protein = [a for a in atoms if a.record == "ATOM" or a.resname in ("HOH",)]
        lid = "pose:file"
    else:
        ligs = list_ligands(atoms)
        if not ligs:
            raise ValueError("no HETATM ligand found in the PDB")
        lid = ligand or ligs[0]
        pose = ligand_from_complex(text, lid, template_smiles)
        resn, ch, num = lid.split(":")
        protein = [a for a in atoms if not (a.resname == resn and a.chain == ch and str(a.resnum) == num)
                   and (a.record == "ATOM")]
    return ComplexSetup(protein, pose, lid, text)
