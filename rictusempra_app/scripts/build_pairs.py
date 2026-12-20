"""Build the micro-pKa training/benchmark pairs and annotate them with GNN + xTB.

Sources (all experimental, site-resolved via the Marvin reaction centre):
  * Baltruschat combined training set  (5994)  -> calibration of xTB per class
  * Novartis external test set          (280)  -> external benchmark
  * AvLiLuMoVe external test set        (123)  -> external benchmark
pkasolver was fine-tuned on the training set, so GNN metrics are only
meaningful on the two external sets.

Usage:
  python scripts/build_pairs.py --per-class 160 --workers 14
Outputs data/pairs.pkl (list of dicts) - resumable thanks to the xTB cache.
"""
from __future__ import annotations

import argparse
import pickle
import random
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from rdkit import Chem, RDLogger  # noqa: E402

from rictusempra.core.microstates import net_charge  # noqa: E402
from rictusempra.core.sites import classify_edge  # noqa: E402

RDLogger.DisableLog("rdApp.*")

DATA = ROOT.parent / "repo_original" / "pkasolver" / "data" / "Baltruschat"
SETS = {
    "train": DATA / "combined_training_datasets_unique.sdf",
    "novartis": DATA / "novartis_cleaned_mono_unique_notraindata.sdf",
    "avlilumove": DATA / "AvLiLuMoVe_cleaned_mono_unique_notraindata.sdf",
}


def load_pairs(name: str, path: Path) -> list[dict]:
    from pkasolver.chem import create_conjugate
    out = []
    for k, mol in enumerate(Chem.SDMolSupplier(str(path), removeHs=True)):
        if mol is None:
            continue
        p = mol.GetPropsAsDict()
        try:
            idx = int(p["marvin_atom"])
            pka = float(p["pKa"])
            conj = create_conjugate(mol, idx, pka)
        except Exception:
            continue
        if mol.GetAtomWithIdx(idx).GetFormalCharge() > conj.GetAtomWithIdx(idx).GetFormalCharge():
            prot, deprot = mol, conj
        else:
            prot, deprot = conj, mol
        out.append({
            "set": name, "rid": f"{name}:{k}", "idx": idx, "pka": pka,
            "marvin_pka": float(p.get("marvin_pKa", "nan")),
            "prot": prot.ToBinary(), "deprot": deprot.ToBinary(),
            "q_prot": net_charge(prot),
            "cls": classify_edge(prot, deprot, idx),
            "smiles": Chem.MolToSmiles(prot),
        })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-class", type=int, default=160, help="max training pairs per site class for xTB")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--out", default=str(ROOT / "data" / "pairs.pkl"))
    ap.add_argument("--no-xtb", action="store_true")
    args = ap.parse_args()

    pairs = []
    for name, path in SETS.items():
        pp = load_pairs(name, path)
        print(f"{name}: {len(pp)} pairs", flush=True)
        pairs += pp

    # ---- stratified subset of the training set for xTB ----
    random.seed(1)
    by_cls = defaultdict(list)
    for r in pairs:
        if r["set"] == "train":
            by_cls[(r["cls"], r["q_prot"] >= 1)].append(r)
    for r in pairs:
        r["xtb_selected"] = r["set"] != "train"
    for key, rows in sorted(by_cls.items()):
        random.shuffle(rows)
        for r in rows[: args.per_class]:
            r["xtb_selected"] = True
        print(f"  class {key[0]:22s} cationic={key[1]!s:5s} n={len(rows):5d} -> xtb {min(len(rows), args.per_class)}")

    # ---- GNN on all pairs ----
    from rictusempra.predict import gnn
    t = time.time()
    mols = [(Chem.Mol(r["prot"]), Chem.Mol(r["deprot"]), r["idx"]) for r in pairs]
    mean, std = gnn.get_model().predict(mols)
    for r, m, s in zip(pairs, mean, std):
        r["gnn"], r["gnn_std"] = float(m), float(s)
    print(f"GNN done in {time.time() - t:.0f}s", flush=True)

    # ---- xTB ----
    if not args.no_xtb:
        from rictusempra.predict import xtb
        st = xtb.XTBSettings()
        ref = xtb.reference_energies(st)
        sel = [r for r in pairs if r["xtb_selected"]]
        species = {}
        for r in sel:
            for tag in ("prot", "deprot"):
                m = Chem.Mol(r[tag])
                from rictusempra.core.microstates import state_key
                species.setdefault(state_key(m), m)
        keys = list(species)
        print(f"xTB on {len(keys)} unique species for {len(sel)} pairs", flush=True)
        energies = {}
        t = time.time()

        def job(k):
            try:
                return k, xtb.species_energy(species[k], st, key=k)
            except Exception:
                return k, None

        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            for n, (k, e) in enumerate(ex.map(job, keys), 1):
                energies[k] = e
                if n % 100 == 0:
                    el = time.time() - t
                    print(f"  {n}/{len(keys)}  {el / 60:.1f} min  eta {el / n * (len(keys) - n) / 60:.1f} min", flush=True)
        from rictusempra.core.microstates import state_key
        for r in sel:
            ep = energies.get(state_key(Chem.Mol(r["prot"])))
            ed = energies.get(state_key(Chem.Mol(r["deprot"])))
            if ep is None or ed is None:
                continue
            r["xtb_raw"], r["xtb_ref"] = xtb.raw_pka(ep, ed, r["q_prot"], ref)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "wb") as fh:
        pickle.dump(pairs, fh)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
