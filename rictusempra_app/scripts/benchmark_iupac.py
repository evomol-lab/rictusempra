"""Macro-pKa benchmark on the IUPAC Digitized pKa Dataset (CC-BY 4.0).

Compares, molecule by molecule, the experimental macroscopic pKa values in
0-14 with:
  * seq   : pkasolver's original sequential algorithm (what Rictusempra v1 used)
  * net   : Rictusempra v2 microstate network, GNN edges only
  * netx  : Rictusempra v2 network, GNN + calibrated GFN2-xTB  (subset)
Only molecules absent from the pkasolver training/test sets (InChIKey
connectivity block) are used.  Predicted and experimental values are paired
by optimal assignment (no reuse); unmatched experimental values count as
misses.

  python scripts/benchmark_iupac.py --n 300 --xtb-n 120 --workers 14
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import random
import sys
import tempfile
import time
import types
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
RDLogger.DisableLog("rdApp.*")
IUPAC = ROOT / "third_party" / "dl_iupac" / "iupac_high-confidence_v2_4.csv"
BALT = ROOT.parent / "repo_original" / "pkasolver" / "data" / "Baltruschat"


def ik14(m):
    try:
        return Chem.MolToInchiKey(m)[:14]
    except Exception:
        return None


def load_iupac(n: int, seed: int = 3) -> list[dict]:
    df = pd.read_csv(IUPAC)
    df = df[df["assessment"].isin(["Reliable", "Approximate"])]
    df["T"] = pd.to_numeric(df["T"], errors="coerce")
    df["pka_value"] = pd.to_numeric(df["pka_value"], errors="coerce")
    df = df[df["pka_value"].notna()]
    df = df[(df["T"] >= 20) & (df["T"] <= 30)]
    df = df[df["cosolvent"].isna()] if "cosolvent" in df else df
    known = set()
    for f in BALT.glob("*.sdf"):
        for m in Chem.SDMolSupplier(str(f)):
            if m is not None:
                known.add(ik14(m))
    mols = []
    for smi, g in df.groupby("SMILES"):
        m = Chem.MolFromSmiles(smi)
        if m is None or "." in smi:
            continue
        if not (5 <= m.GetNumHeavyAtoms() <= 45):
            continue
        if any(a.GetSymbol() not in ("C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I") for a in m.GetAtoms()):
            continue
        if ik14(m) in known:
            continue
        # one value per pKa index (median over reports)
        vals = g.groupby("pka_type")["pka_value"].median().values
        vals = sorted(float(v) for v in vals if 0.0 <= v <= 14.0)
        if not vals:
            continue
        mols.append({"smiles": smi, "exp": vals, "name": str(g["original_IUPAC_names"].iloc[0])[:60]})
    random.seed(seed)
    mono = [x for x in mols if len(x["exp"]) == 1]
    poly = [x for x in mols if len(x["exp"]) > 1]
    random.shuffle(mono)
    random.shuffle(poly)
    pick = poly[: n // 2] + mono[: n - min(len(poly), n // 2)]
    print(f"IUPAC candidates: {len(mols)} ({len(poly)} polyprotic) -> using {len(pick)}")
    return pick


def match(pred: list[float], exp: list[float]):
    pred = [p for p in pred if -2 <= p <= 16]
    if not pred:
        return [], len(exp)
    C = np.abs(np.subtract.outer(np.array(exp), np.array(pred)))
    r, c = linear_sum_assignment(C)
    errs = [float(pred[j] - exp[i]) for i, j in zip(r, c)]
    return errs, len(exp) - len(r)


# ---------------------------------------------------------------------------
def pkasolver_sequential(smiles: str, qm) -> list[float]:
    """pkasolver.query.calculate_microstate_pka_values (v1 behaviour)."""
    sys.modules.setdefault("cairosvg", types.ModuleType("cairosvg"))
    from pkasolver.query import calculate_microstate_pka_values
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as td:
        os.chdir(td)
        try:
            import contextlib, io
            with contextlib.redirect_stdout(io.StringIO()):
                states = calculate_microstate_pka_values(Chem.MolFromSmiles(smiles), query_model=qm)
            return sorted(float(s.pka) for s in states)
        except Exception:
            return []
        finally:
            os.chdir(cwd)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--xtb-n", type=int, default=120)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--skip-seq", action="store_true")
    ap.add_argument("--reuse-seq", action="store_true", help="take 'seq' from a previous reports/iupac_rows.pkl")
    args = ap.parse_args()

    from rictusempra import pipeline
    mols = load_iupac(args.n)
    old_seq = {}
    if args.reuse_seq and (ROOT / "reports" / "iupac_rows.pkl").exists():
        old_seq = {r["smiles"]: r["seq"] for r in pickle.load(open(ROOT / "reports" / "iupac_rows.pkl", "rb")) if "seq" in r}
        args.skip_seq = True
    out_rows = []
    qm = None
    if not args.skip_seq:
        sys.modules.setdefault("cairosvg", types.ModuleType("cairosvg"))
        from pkasolver.query import QueryModel
        qm = QueryModel()
    t0 = time.time()
    for k, m in enumerate(mols):
        row = {"smiles": m["smiles"], "name": m["name"], "exp": m["exp"]}
        try:
            r = pipeline.run(m["smiles"], pipeline.Options(use_gnn=True, use_xtb=False, n_samples=1))
            row["net"] = [p for _, p in r.thermo.macro_pkas()]
        except Exception as exc:
            row["net"] = []
            row["net_err"] = str(exc)
        if m["smiles"] in old_seq:
            row["seq"] = old_seq[m["smiles"]]
        if qm is not None:
            row["seq"] = pkasolver_sequential(m["smiles"], qm)
        if k < args.xtb_n:
            try:
                r = pipeline.run(m["smiles"], pipeline.Options(use_gnn=True, use_xtb=True, n_samples=1))
                row["netx"] = [p for _, p in r.thermo.macro_pkas()]
            except Exception as exc:
                row["netx_err"] = str(exc)
        out_rows.append(row)
        if (k + 1) % 10 == 0:
            print(f"  {k + 1}/{len(mols)}  {(time.time() - t0) / 60:.1f} min", flush=True)

    rep = ROOT / "reports"
    rep.mkdir(exist_ok=True)
    pickle.dump(out_rows, open(rep / "iupac_rows.pkl", "wb"))

    def summarize(key, rows):
        errs, miss, nexp, extra = [], 0, 0, 0
        for r in rows:
            if key not in r:
                continue
            e, mi = match(r[key], r["exp"])
            errs += e
            miss += mi
            nexp += len(r["exp"])
            extra += max(0, sum(1 for p in r[key] if 0 <= p <= 14) - len(e))
        e = np.abs(np.array(errs))
        if not len(e):
            return None
        return {"n_exp": nexp, "matched": len(e), "missed": miss, "extra_pred_0_14": extra, "MAE": float(e.mean()),
                "RMSE": float(np.sqrt(np.mean(e ** 2))), "within_1": float(np.mean(e < 1)),
                "within_2": float(np.mean(e < 2))}

    summary = {}
    sub_x = [r for r in out_rows if "netx" in r]
    for label, rows in (("all", out_rows), ("mono", [r for r in out_rows if len(r["exp"]) == 1]),
                        ("poly", [r for r in out_rows if len(r["exp"]) > 1]), ("xtb_subset", sub_x)):
        summary[label] = {k: summarize(k, rows) for k in ("seq", "net", "netx")}
    (rep / "benchmark_iupac.json").write_text(json.dumps(summary, indent=1))
    for label, d in summary.items():
        print(f"\n== {label} ==")
        for k, v in d.items():
            if v:
                print(f"  {k:5s} matched {v['matched']}/{v['n_exp']} MAE={v['MAE']:.2f} RMSE={v['RMSE']:.2f} "
                      f"<1: {v['within_1']:.0%} <2: {v['within_2']:.0%}  extra(0-14)={v['extra_pred_0_14']}")


if __name__ == "__main__":
    main()
