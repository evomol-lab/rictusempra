"""End-to-end calculation pipeline (GUI-independent; used by GUI, CLI and batch)."""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen

from .core.microstates import MicrostateNetwork, build_network
from .core.thermo import ThermoResult, solve
from .predict.calibration import Calibration


@dataclass
class Options:
    use_gnn: bool = True
    use_xtb: bool = False
    xtb_conformers: int = 8
    xtb_reopt: int = 1
    max_xtb_nodes: int = 48
    max_tautomers: int = 6
    max_sites: int = 8
    keto_enol: bool = False
    # protein context
    complex: object | None = None        # protein.environment.ComplexSetup
    use_propka: bool = True
    env_ph: float = 7.4
    n_samples: int = 300


@dataclass
class Result:
    name: str
    smiles: str
    net: MicrostateNetwork
    thermo: ThermoResult
    water: ThermoResult | None = None     # free-ligand reference when in a protein
    envs: list = field(default_factory=list)
    propka: object | None = None
    logp: float = 0.0
    timings: dict = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    methods: list[str] = field(default_factory=list)

    @property
    def in_protein(self) -> bool:
        return self.water is not None


_CAL: Calibration | None | bool = False


def calibration() -> Calibration | None:
    global _CAL
    if _CAL is False:
        _CAL = Calibration.load()
    return _CAL


def _select_xtb_nodes(net: MicrostateNetwork, opts: Options) -> list[int]:
    n = len(net.nodes)
    if n <= opts.max_xtb_nodes:
        return list(range(n))
    pre = solve(net, n_samples=1, ph_step=0.25)
    score = pre.pop.max(axis=0)
    keep = set(np.argsort(score)[::-1][: opts.max_xtb_nodes // 2])
    for e in net.edges:                      # neighbours of relevant states
        if e.i in keep or e.j in keep:
            if score[e.i] > 1e-4 or score[e.j] > 1e-4:
                keep.update((e.i, e.j))
    ranked = sorted(keep, key=lambda i: -score[i])[: opts.max_xtb_nodes]
    return sorted(ranked)


def run(mol_or_smiles, opts: Options | None = None, name: str = "",
        progress: Callable[[str, float], None] | None = None) -> Result:
    opts = opts or Options()
    say = progress or (lambda msg, f: None)
    t0 = time.time()
    timings = {}
    notes, methods = [], []
    cal = calibration()

    say("Enumerando protômeros × tautômeros", 0.02)
    net = build_network(mol_or_smiles, opts.max_tautomers, opts.max_sites, keto_enol=opts.keto_enol)
    timings["network"] = time.time() - t0
    if not net.site_atoms:
        notes.append("Nenhum grupo ionizável na faixa de pKa −4…18.")

    if opts.use_gnn and net.edges:
        from .predict import gnn
        if gnn.available():
            say("GNN (pkasolver) em todas as arestas", 0.10)
            t = time.time()
            gnn.annotate_network(net, cal)
            timings["gnn"] = time.time() - t
            methods.append("pkasolver GNN")
        else:
            notes.append(f"pkasolver/torch indisponível – GNN ignorado ({gnn.IMPORT_ERROR}).")

    if opts.use_xtb and net.edges:
        from .predict import xtb
        if xtb.available():
            nodes = _select_xtb_nodes(net, opts)
            st = xtb.XTBSettings(n_conformers=opts.xtb_conformers, n_xtb=opts.xtb_reopt)
            t = time.time()
            xtb.annotate_network(net, st, cal, nodes,
                                 progress=lambda d, n: say(f"GFN2-xTB/ALPB(água): {d}/{n} microestados",
                                                           0.15 + 0.6 * d / max(n, 1)))
            timings["xtb"] = time.time() - t
            methods.append("GFN2-xTB/ALPB ciclo com H₂O/H₃O⁺/OH⁻")
            if len(nodes) < len(net.nodes):
                notes.append(f"xTB aplicado aos {len(nodes)} microestados mais relevantes de {len(net.nodes)}.")
            if cal is None:
                notes.append("Sem calibração xTB treinada – usando ajuste genérico.")
        else:
            notes.append("Executável xtb não encontrado – camada semiempírica ignorada.")

    if not methods:
        methods.append("priors empíricos por classe")

    water = None
    envs, pk = [], None
    if opts.complex is not None:
        say("Resolvendo rede em água (referência)", 0.78)
        water = solve(net, n_samples=max(50, opts.n_samples // 3), use_env=False)
        from .protein import environment as env
        cx = opts.complex
        if opts.use_propka:
            say("PROPKA no complexo", 0.82)
            t = time.time()
            pk = env.run_propka(env.write_complex_pdb(cx.protein, cx.pose))
            timings["propka"] = time.time() - t
            if pk.error:
                notes.append(pk.error)
                pk = None
        say("Deslocamentos ambientais dos sítios", 0.9)
        envs = env.site_environments(net, cx.pose, cx.protein, opts.env_ph, opts.use_propka, pk)
        env.apply_environment(net, envs)
        methods.append("ambiente proteico (PROPKA + modelo empírico)")

    say("Mínimos quadrados na rede + Monte Carlo", 0.95)
    t = time.time()
    thermo = solve(net, n_samples=opts.n_samples)
    timings["solve"] = time.time() - t
    if thermo.residual_rms > 1.5:
        notes.append(f"Preditores inconsistentes nos ciclos (RMS {thermo.residual_rms:.1f}); "
                     "veja as faixas de incerteza.")

    neutral = [n for n in net.nodes if n.charge == 0]
    ref = max(neutral, key=lambda n: thermo.pop[:, n.idx].max()) if neutral else net.nodes[0]
    logp = float(Crippen.MolLogP(ref.mol))
    timings["total"] = time.time() - t0
    say("Pronto", 1.0)
    return Result(name or Chem.MolToSmiles(net.parent), Chem.MolToSmiles(net.parent), net, thermo,
                  water, envs, pk, logp, timings, notes, methods)


# ---------------------------------------------------------------------------
# structures for export
# ---------------------------------------------------------------------------

def embed_3d(mol: Chem.Mol, seed: int = 0xF00D) -> Chem.Mol | None:
    mh = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if AllChem.EmbedMolecule(mh, p) != 0 and AllChem.EmbedMolecule(mh, useRandomCoords=True, randomSeed=seed) != 0:
        return None
    try:
        AllChem.MMFFOptimizeMolecule(mh)
    except Exception:
        try:
            AllChem.UFFOptimizeMolecule(mh)
        except Exception:
            pass
    return mh


def microstate_in_pose(res: Result, node: int) -> Chem.Mol | None:
    """Return the microstate with the docked/crystal heavy-atom coordinates + H."""
    cx = getattr(res, "_complex", None)
    if cx is None:
        return None
    from .protein.environment import map_pose_to_parent
    ms = res.net.nodes[node].mol
    mapping = map_pose_to_parent(cx.pose, res.net.parent)
    m = Chem.Mol(ms)
    conf = Chem.Conformer(m.GetNumAtoms())
    pconf = cx.pose.GetConformer()
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, pconf.GetAtomPosition(mapping[i]))
    m.RemoveAllConformers()
    m.AddConformer(conf, assignId=True)
    return Chem.AddHs(m, addCoords=True)


def write_sdf(res: Result, nodes: list[int], ph: float, path: str, use_pose: bool = False):
    pop = res.thermo.populations_at(ph)
    w = Chem.SDWriter(path)
    for i in nodes:
        n = res.net.nodes[i]
        m = microstate_in_pose(res, i) if use_pose else None
        m = m or embed_3d(n.mol)
        if m is None:
            continue
        m.SetProp("_Name", f"{res.name}_{n.label}")
        m.SetProp("RICTUSEMPRA_microstate", n.label)
        m.SetProp("SMILES", n.smiles)
        m.SetProp("net_charge", str(n.charge))
        m.SetProp(f"population_pH_{ph:.2f}", f"{pop[i]:.6f}")
        m.SetProp("free_energy_log10", f"{res.thermo.g[i]:.3f}")
        m.SetProp("environment", "protein" if res.in_protein else "water")
        w.write(m)
    w.close()
