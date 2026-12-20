"""Coupled protomer x tautomer microstate network.

Nodes are chemically distinct microstates (resonance-invariant identity), edges
are either

* ``prot`` edges: HA <-> A + H+ at one atom (micro-pKa measurements), or
* ``taut`` edges: same proton count and charge, different tautomer
  (tautomeric free energies, only measurable by the semiempirical engine).

Because ionised forms of different tautomers collapse onto the same node
(e.g. both imidazole tautomers share one imidazolium cation), tautomeric
ratios are *implied* by micro-pKa differences through thermodynamic cycles:
pK_T = pKa(T1) - pKa(T2). This is what couples tautomerism to pKa.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from .sites import Site, classify_edge, find_sites


# --------------------------------------------------------------------------
# small chemistry helpers
# --------------------------------------------------------------------------

def total_h(mol: Chem.Mol) -> int:
    return sum(a.GetTotalNumHs() for a in mol.GetAtoms())


def net_charge(mol: Chem.Mol) -> int:
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def _toggle(mol: Chem.Mol, idx: int, add_h: bool) -> Chem.Mol | None:
    rw = Chem.RWMol(mol)
    at = rw.GetAtomWithIdx(idx)
    nh = at.GetTotalNumHs()
    if not add_h and nh == 0:
        return None
    at.SetFormalCharge(at.GetFormalCharge() + (1 if add_h else -1))
    at.SetNumExplicitHs(nh + (1 if add_h else -1))
    at.SetNoImplicit(True)
    try:
        m = rw.GetMol()
        Chem.SanitizeMol(m)
        return m
    except Exception:
        return None


def protonate(mol: Chem.Mol, idx: int) -> Chem.Mol | None:
    return _toggle(mol, idx, True)


def deprotonate(mol: Chem.Mol, idx: int) -> Chem.Mol | None:
    return _toggle(mol, idx, False)


def n_charged_atoms(mol: Chem.Mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetFormalCharge())


def state_key(mol: Chem.Mol) -> str:
    """Resonance-invariant identity of a microstate.

    Two Lewis structures are the same microstate iff they have the same
    heavy-atom graph, the same number of H on every atom and the same net
    charge (bond orders / formal-charge placement are resonance artefacts:
    2-pyridone == 2-oxidopyridinium, carboxylate O/O', amidinium N/N').
    Different tautomers move H atoms, so they stay distinct.
    """
    rw = Chem.RWMol()
    for a in mol.GetAtoms():
        na = Chem.Atom(a.GetAtomicNum())
        na.SetIsotope(a.GetIsotope())
        na.SetNoImplicit(True)
        na.SetNumExplicitHs(a.GetTotalNumHs())
        rw.AddAtom(na)
    for b in mol.GetBonds():
        rw.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    return f"{Chem.MolToSmiles(m, canonical=True, allHsExplicit=True)}|{net_charge(mol):+d}"


def prepare_parent(smiles_or_mol) -> Chem.Mol:
    """Largest fragment, neutralised, sanitised (stereo kept)."""
    mol = Chem.MolFromSmiles(smiles_or_mol) if isinstance(smiles_or_mol, str) else Chem.Mol(smiles_or_mol)
    if mol is None:
        raise ValueError("Invalid molecule / SMILES")
    mol = Chem.RemoveHs(mol)
    mol = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(mol)
    mol = rdMolStandardize.Uncharger(canonicalOrder=True).uncharge(mol)
    Chem.SanitizeMol(mol)
    return mol


def _carbon_h_signature(mol: Chem.Mol) -> tuple[int, ...]:
    return tuple(a.GetTotalNumHs() if a.GetAtomicNum() == 6 else -1 for a in mol.GetAtoms())


def _n_aromatic_rings(mol: Chem.Mol) -> int:
    ri = mol.GetRingInfo()
    return sum(1 for ring in ri.AtomRings() if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring))


def enumerate_tautomers(mol: Chem.Mol, max_tautomers: int = 6, keto_enol: bool = False) -> list[Chem.Mol]:
    """Prototropic tautomers that preserve atom ordering.

    By default only heteroatom-to-heteroatom proton shifts are kept
    (imidazole/triazole/tetrazole NH, lactam-lactim, pyridone-hydroxypyridine,
    amidine, thione-thiol, nucleobases...).  Shifts that move a proton on/off
    carbon (keto-enol, enamine-imine) are excluded unless ``keto_enol`` - they
    rarely matter in water and are poorly ranked by heuristics.  Tautomers that
    lose aromatic rings relative to the parent are discarded as well.
    """
    if max_tautomers <= 1:
        return [mol]
    params = rdMolStandardize.CleanupParameters()
    params.maxTautomers = 256
    params.tautomerRemoveSp3Stereo = False
    params.tautomerRemoveBondStereo = False
    params.tautomerRemoveIsotopicHs = False
    te = rdMolStandardize.TautomerEnumerator(params)
    try:
        res = te.Enumerate(mol)
        tauts = list(res.tautomers)
    except Exception:
        return [mol]
    canon = te.Canonicalize(mol)
    scored = sorted(tauts, key=lambda t: -te.ScoreTautomer(t))
    chosen: list[Chem.Mol] = []
    seen: set[str] = set()
    csig = _carbon_h_signature(mol)
    n_arom = _n_aromatic_rings(mol)
    for t in [mol, canon] + scored:
        s = Chem.MolToSmiles(t)
        if s in seen:
            continue
        # tautomer enumeration preserves atom ordering - required downstream
        if t.GetNumAtoms() != mol.GetNumAtoms():
            continue
        if chosen and not keto_enol and _carbon_h_signature(t) != csig:
            continue
        if chosen and _n_aromatic_rings(t) < n_arom - (1 if keto_enol else 0):
            # allow pyridone-type rings: RDKit perceives 2-pyridone as aromatic
            continue
        seen.add(s)
        chosen.append(Chem.Mol(t))
        if len(chosen) >= max_tautomers:
            break
    return chosen


# --------------------------------------------------------------------------
# network data structures
# --------------------------------------------------------------------------

@dataclass
class Measurement:
    source: str      # "pkasolver", "xtb", "prior", "propka" ...
    value: float     # g_j - g_i  in log10 units (pKa for prot edges)
    sigma: float


@dataclass
class Microstate:
    idx: int
    key: str
    smiles: str
    mol: Chem.Mol
    n_h: int
    charge: int
    tautomer: int
    label: str = ""
    reps: list = field(default_factory=list)   # [(tautomer, bits)] Lewis representations

    @property
    def formula_charge(self) -> str:
        return f"{self.charge:+d}" if self.charge else "0"


@dataclass
class Edge:
    kind: str            # "prot" or "taut"
    i: int               # protonated node (prot) / reference tautomer (taut)
    j: int               # deprotonated node (prot) / other tautomer (taut)
    atom_idx: int = -1
    prot_mol: Chem.Mol | None = None
    deprot_mol: Chem.Mol | None = None
    site_class: str = ""
    measurements: list[Measurement] = field(default_factory=list)
    env_shift: float = 0.0   # protein-environment Delta pKa (prot edges)
    tautomer: int = -1       # tautomer family the edge was generated in
    bits_i: tuple = ()
    bits_j: tuple = ()
    relevance: float = 1.0   # self-consistent population overlap (0..1)


@dataclass
class MicrostateNetwork:
    parent: Chem.Mol
    tautomers: list[Chem.Mol]
    sites: dict[int, list[Site]]          # tautomer -> sites
    nodes: list[Microstate]
    edges: list[Edge]
    site_atoms: list[int]                 # union of titratable atoms
    site_labels: dict[int, str]

    def node_by_key(self) -> dict[str, int]:
        return {n.key: n.idx for n in self.nodes}

    def site_protonated(self, node: int, atom: int) -> bool:
        a = self.nodes[node].mol.GetAtomWithIdx(atom)
        return a.GetTotalNumHs() >= self._max_h[atom]

    def finalize(self):
        self._max_h = {a: max(n.mol.GetAtomWithIdx(a).GetTotalNumHs() for n in self.nodes)
                       for a in self.site_atoms}


def build_network(smiles_or_mol, max_tautomers: int = 6, max_sites: int = 8,
                  window: tuple[float, float] = (-4.0, 18.0),
                  keto_enol: bool = False) -> MicrostateNetwork:
    parent = prepare_parent(smiles_or_mol)
    tauts = enumerate_tautomers(parent, max_tautomers, keto_enol)

    nodes: list[Microstate] = []
    key_to_node: dict[str, int] = {}
    edges: dict[tuple[int, int], Edge] = {}
    sites_by_t: dict[int, list[Site]] = {}
    site_labels: dict[int, str] = {}
    # (tautomer, assignment) -> node
    assign_node: dict[tuple[int, tuple[int, ...]], int] = {}

    def add_node(mol: Chem.Mol, t: int, bits: tuple | None = None) -> int:
        k = state_key(mol)
        if k in key_to_node:
            n = nodes[key_to_node[k]]
            if bits is not None and (t, bits) not in n.reps:
                n.reps.append((t, bits))
            # keep the least charge-separated Lewis structure as representative
            if n_charged_atoms(mol) < n_charged_atoms(n.mol):
                n.mol, n.smiles, n.tautomer = mol, Chem.MolToSmiles(mol), t
            return n.idx
        n = Microstate(len(nodes), k, Chem.MolToSmiles(mol), mol, total_h(mol), net_charge(mol), t)
        if bits is not None:
            n.reps.append((t, bits))
        nodes.append(n)
        key_to_node[k] = n.idx
        return n.idx

    for t, taut in enumerate(tauts):
        sites = find_sites(taut, window)
        if len(sites) > max_sites:
            # keep the sites whose prior pKa is closest to the working window centre
            sites = sorted(sites, key=lambda s: abs(s.cls.prior_pka - 7.0))[:max_sites]
            sites = sorted(sites, key=lambda s: s.atom_idx)
        sites_by_t[t] = sites
        for s in sites:
            site_labels.setdefault(s.atom_idx, f"{s.cls.label} ({taut.GetAtomWithIdx(s.atom_idx).GetSymbol()}{s.atom_idx + 1})")

        # assignment bit = 1 means "ionised relative to the neutral parent"
        mols: dict[tuple[int, ...], Chem.Mol] = {}
        for bits in itertools.product((0, 1), repeat=len(sites)):
            m = taut
            ok = True
            for b, s in zip(bits, sites):
                if not b:
                    continue
                m = deprotonate(m, s.atom_idx) if s.kind == "acid" else protonate(m, s.atom_idx)
                if m is None:
                    ok = False
                    break
            if not ok:
                continue
            mols[bits] = m
            assign_node[(t, bits)] = add_node(m, t, bits)

        # protonation edges: flip one site
        for bits, m in mols.items():
            for k, s in enumerate(sites):
                if bits[k]:
                    continue
                nb = list(bits)
                nb[k] = 1
                nb = tuple(nb)
                if nb not in mols:
                    continue
                m2 = mols[nb]
                if s.kind == "acid":
                    prot, deprot, bp, bd = m, m2, bits, nb
                else:
                    prot, deprot, bp, bd = m2, m, nb, bits
                i, j = assign_node[(t, bp)], assign_node[(t, bd)]
                if i == j or (i, j) in edges:
                    continue
                edges[(i, j)] = Edge("prot", i, j, s.atom_idx, prot, deprot,
                                     classify_edge(prot, deprot, s.atom_idx),
                                     tautomer=t, bits_i=bp, bits_j=bd)

    # tautomer edges: same (n_h, charge), different tautomer origin
    groups: dict[tuple[int, int], list[int]] = {}
    for n in nodes:
        groups.setdefault((n.n_h, n.charge), []).append(n.idx)
    for g in groups.values():
        for a, b in itertools.combinations(g, 2):
            ta = {r[0] for r in nodes[a].reps}
            tb = {r[0] for r in nodes[b].reps}
            if ta != tb:
                edges.setdefault((a, b), Edge("taut", a, b))

    site_atoms = sorted({s.atom_idx for ss in sites_by_t.values() for s in ss})
    net = MicrostateNetwork(parent, tauts, sites_by_t, nodes, list(edges.values()), site_atoms, site_labels)
    net.finalize()
    # human labels: M1..Mn ordered by proton count (most protonated first)
    order = sorted(nodes, key=lambda n: (-n.n_h, n.tautomer, n.smiles))
    for r, n in enumerate(order, start=1):
        n.label = f"M{r}"
    return net
