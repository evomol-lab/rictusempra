"""Ionizable-site perception.

Every site is an atom of the *neutral parent* (a given tautomer) that can
either lose a proton (``acid``: HA -> A-) or gain one (``base``: B -> BH+).
Each class carries an empirical prior pKa used (i) to discard sites that can
never titrate inside the working window and (ii) as a weak fallback
measurement when no predictor covers an edge of the microstate network.

The classes are also the keys of the semiempirical (xTB) linear calibration,
so their names are part of the stored calibration file - do not rename them
without retraining.
"""
from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem


@dataclass(frozen=True)
class SiteClass:
    name: str
    kind: str          # "acid" or "base"
    smarts: str        # "|"-separated; mapped atom (:1) is the titratable atom
    prior_pka: float
    label: str
    prior_sigma: float = 6.0   # width of the intrinsic-pKa prior (log units)
    ml_scale: float = 1.0      # >1 inflates GNN/xTB sigmas where the training data do not cover the class


# Order matters: the first class that claims an atom wins, so the more
# specific patterns come first.
SITE_CLASSES: list[SiteClass] = [
    # ---------------- acids (neutral form carries the proton) ----------------
    SiteClass("sulfonic_acid", "acid", "[OX2H1:1][SX4](=O)(=O)", -1.5, "Sulfonic acid"),
    SiteClass("sulfate_ester", "acid", "[OX2H1:1][SX4](=O)(=O)O", -2.0, "Sulfate monoester"),
    SiteClass("phosph_acid", "acid", "[OX2H1:1][PX4]=O", 2.0, "Phosphate / phosphonate OH"),
    SiteClass("acyl_sulfonamide", "acid", "[NX3H1:1](C=O)[SX4](=O)=O", 4.5, "Acyl sulfonamide NH"),
    SiteClass("tetrazole", "acid", "[nH1:1]1nnnc1|[nH1:1]1nncn1|[nH1:1]1ncnn1", 4.9, "Tetrazole NH"),
    SiteClass("carboxylic_acid", "acid", "[OX2H1:1][CX3]=[OX1]", 4.2, "Carboxylic acid"),
    SiteClass("hydroxamic_acid", "acid", "[OX2H1:1][NX3][CX3]=O", 9.0, "Hydroxamic acid"),
    SiteClass("thiophenol", "acid", "[SX2H1:1]c", 6.6, "Thiophenol"),
    SiteClass("thiol", "acid", "[SX2H1:1][CX4]", 10.0, "Thiol"),
    SiteClass("sulfonamide", "acid", "[NX3;H1,H2:1][SX4](=O)(=O)", 10.0, "Sulfonamide NH"),
    SiteClass("imide", "acid", "[NX3H1:1]([CX3]=O)[CX3]=O", 9.5, "Imide NH"),
    SiteClass("lactam_aromatic", "acid", "[nH1:1]c(=O)|[nH1:1]c=[SX1]", 9.5, "Uracil/lactam-like NH"),
    SiteClass("triazole", "acid", "[nH1:1]1nncc1|[nH1:1]1cncn1|[nH1:1]1ncnc1", 9.5, "Triazole NH"),
    SiteClass("vinylogous_acid", "acid", "[OX2H1:1][CX3]=[CX3][CX3]=O", 5.0, "Vinylogous acid (enol-one)"),
    SiteClass("phenol", "acid", "[OX2H1:1]c", 9.8, "Phenol / hydroxy-heteroarene"),
    SiteClass("enol", "acid", "[OX2H1:1][CX3]=[CX3]", 10.5, "Enol"),
    SiteClass("oxime", "acid", "[OX2H1:1][NX2]=C", 11.0, "Oxime"),
    # Non-activated imidazole N-H (histidine-like, pKa ~14.4) and benzimidazole N-H (~12.8).
    # The Baltruschat azole N-H examples are almost all activated (EWG) azoles, so the GNN and
    # the xTB calibration are pulled to ~9-10 here; a tight literature prior anchors these sites.
    SiteClass("imidazole_nh", "acid", "[nH1:1]1[c;!$(c-[$([N+](=O)[O-]),$(C=O),$(C#N),$(S(=O)=O),$(C(F)(F)F),F,Cl,Br,I]);R1]n[c;!$(c-[$([N+](=O)[O-]),$(C=O),$(C#N),$(S(=O)=O),$(C(F)(F)F),F,Cl,Br,I]);R1][c;!$(c-[$([N+](=O)[O-]),$(C=O),$(C#N),$(S(=O)=O),$(C(F)(F)F),F,Cl,Br,I]);R1]1", 14.4,
              "Imidazole NH (acid, non-activated)", prior_sigma=0.8, ml_scale=3.0),
    SiteClass("benzimidazole_nh", "acid", "[nH1:1]1[c;!$(c-[$([N+](=O)[O-]),$(C=O),$(C#N),$(S(=O)=O),$(C(F)(F)F),F,Cl,Br,I])]nc2ccccc12", 12.8,
              "Benzimidazole NH (acid)", prior_sigma=1.0, ml_scale=2.5),
    SiteClass("pyrazole_nh", "acid", "[nH1:1]1nccc1|[nH1:1]1ncc2ccccc12|[nH1:1]1nc2ccccc2c1", 14.0,
              "Pyrazole/indazole NH (acid)"),
    SiteClass("azole_nh", "acid", "[nH1:1]1ccnc1|[nH1:1]1cncc1", 14.4, "Imidazole/pyrazole NH (acid)"),
    # ---------------- bases (neutral form lacks the proton) ------------------
    SiteClass("guanidine", "base", "[NX2:1]=[CX3]([NX3])[NX3]", 13.0, "Guanidine"),
    SiteClass("amidine", "base", "[NX2;!a:1]=[CX3;!a]([#6,#1])[NX3;!$(N-C=O)]", 11.5, "Amidine"),
    SiteClass("aryl_imine", "base", "[NX2H1:1]=c", 11.0, "Exocyclic imine on (hetero)arene (amidine-like)"),
    SiteClass("imidazole", "base", "[nX2:1]1c[nX3]cc1|[nX2:1]1cc[nX3]c1", 6.8, "Imidazole-like N"),
    SiteClass("benzimidazole", "base", "[nX2:1]1c[nX3]c2ccccc12", 5.5, "Benzimidazole N"),
    SiteClass("pyrazole", "base", "[nX2:1]1[nX3]ccc1", 2.5, "Pyrazole N"),
    SiteClass("thiazole_oxazole", "base", "[nX2:1]1c[s,o]cc1|[nX2:1]1cc[s,o]c1", 2.0, "Thiazole/oxazole N"),
    SiteClass("pyridine", "base", "[nX2;r6:1]", 5.0, "Pyridine-like N"),
    SiteClass("imine", "base", "[NX2;!a;!$(N-[O,N]);!$(N=C-N):1]=[CX3]", 7.0, "Imine"),
    SiteClass("aliphatic_amine", "base",
              "[NX3;H0,H1,H2;!$(N-a);!$(N-[#6]=[O,S,N]);!$(N-[#6]#N);!$(N-[S,P]=O);"
              "!$(N-[N,O,S]);!$(N-C(F)(F)F);!$(N-[#6]=[#6]-[#6]=O):1]", 9.8, "Aliphatic amine"),
    SiteClass("hydrazine_hydroxylamine", "base",
              "[NX3;!$(N-a);!$(N-C=[O,S,N]);!$(N-S=O);$(N-[N,O]):1]", 6.0, "Hydrazine / hydroxylamine N"),
    SiteClass("aniline", "base",
              "[NX3;H0,H1,H2;$(N-a);!$(N-[#6]=[O,S,N]);!$(N-[S,P]=O);!$(N-a:[n]);!$(N(-a)-a):1]",
              4.6, "Aniline N"),
]

_COMPILED: list[tuple[SiteClass, list[Chem.Mol]]] = [
    (sc, [Chem.MolFromSmarts(s) for s in sc.smarts.split("|")]) for sc in SITE_CLASSES
]
CLASS_BY_NAME = {sc.name: sc for sc in SITE_CLASSES}


@dataclass
class Site:
    atom_idx: int
    cls: SiteClass

    @property
    def kind(self) -> str:
        return self.cls.kind


def _mapped_atom(patt: Chem.Mol) -> int:
    for a in patt.GetAtoms():
        if a.GetAtomMapNum() == 1:
            return a.GetIdx()
    return 0


def find_sites(neutral_mol: Chem.Mol, prior_window: tuple[float, float] = (-4.0, 18.0)) -> list[Site]:
    """Detect ionizable sites on a neutral tautomer (atom indices preserved)."""
    claimed: dict[int, Site] = {}
    for sc, patts in _COMPILED:
        if not (prior_window[0] <= sc.prior_pka <= prior_window[1]):
            continue
        for patt in patts:
            m_idx = _mapped_atom(patt)
            for match in neutral_mol.GetSubstructMatches(patt, uniquify=False):
                a = match[m_idx]
                if a not in claimed:
                    claimed[a] = Site(a, sc)
    return [claimed[k] for k in sorted(claimed)]


def classify_edge(prot: Chem.Mol, deprot: Chem.Mol, atom_idx: int) -> str:
    """Return the site-class name for a protonation edge (prot -> deprot at atom).

    Classification is done on whichever form is neutral at the reaction centre
    (acids on the protonated form, bases on the deprotonated form) so that the
    same chemical site gets the same class whatever the rest of the molecule's
    charge is.
    """
    a_p = prot.GetAtomWithIdx(atom_idx)
    probe = deprot if a_p.GetFormalCharge() > 0 else prot
    probe = Chem.Mol(probe)
    # neutralise every *other* charged centre so SMARTS behave as on parents
    rw = Chem.RWMol(probe)
    for at in rw.GetAtoms():
        if at.GetIdx() == atom_idx:
            continue
        q = at.GetFormalCharge()
        if q > 0 and at.GetTotalNumHs() > 0 and at.GetSymbol() in ("N", "O", "S"):
            at.SetFormalCharge(0)
            at.SetNumExplicitHs(max(0, at.GetTotalNumHs() - 1))
            at.SetNoImplicit(True)
        elif q < 0 and at.GetSymbol() in ("N", "O", "S"):
            at.SetFormalCharge(0)
            at.SetNumExplicitHs(at.GetTotalNumHs() + 1)
            at.SetNoImplicit(True)
    try:
        Chem.SanitizeMol(rw)
        probe = rw.GetMol()
    except Exception:
        pass
    for sc, patts in _COMPILED:
        for patt in patts:
            m_idx = _mapped_atom(patt)
            for match in probe.GetSubstructMatches(patt, uniquify=False):
                if match[m_idx] == atom_idx:
                    return sc.name
    return "generic_acid" if a_p.GetFormalCharge() <= 0 else "generic_base"
