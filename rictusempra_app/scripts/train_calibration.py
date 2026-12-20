"""Fit the per-class xTB calibration and benchmark the micro-pKa predictors.

  python scripts/train_calibration.py         (reads data/pairs.pkl)

* xTB: pKa_exp = a_c * pKa_raw + b_c for every (site class, water reference)
  with >= MIN_N training pairs, Huber loss, shrunk towards the per-reference
  global fit; uncertainty = 5-fold cross-validated RMSE.
* GNN: per-class residual statistics on the *external* sets only (pkasolver
  was fine-tuned on the training set).
* Benchmark on Novartis + AvLiLuMoVe: GNN, xTB-calibrated and their
  inverse-variance consensus (the same combination the network solver does).
"""
from __future__ import annotations

import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.linear_model import HuberRegressor
from sklearn.model_selection import KFold

ROOT = Path(__file__).resolve().parents[1]
MIN_N = 12
SHRINK_K = 15.0


def fit_line(x, y):
    h = HuberRegressor(epsilon=1.5, alpha=1e-3, max_iter=500).fit(x[:, None], y)
    return float(h.coef_[0]), float(h.intercept_)


def cv_rmse(x, y, shrink_to=None, k=5):
    if len(x) < 10:
        a, b = fit_line(x, y)
        return float(np.sqrt(np.mean((a * x + b - y) ** 2)))
    errs = []
    for tr, te in KFold(min(k, len(x)), shuffle=True, random_state=0).split(x):
        a, b = fit_line(x[tr], y[tr])
        if shrink_to is not None:
            w = len(tr) / (len(tr) + SHRINK_K)
            a, b = w * a + (1 - w) * shrink_to[0], w * b + (1 - w) * shrink_to[1]
        errs.append(a * x[te] + b - y[te])
    e = np.concatenate(errs)
    return float(np.sqrt(np.mean(e ** 2)))


def metrics(pred, exp):
    pred, exp = np.asarray(pred), np.asarray(exp)
    m = np.isfinite(pred)
    e = pred[m] - exp[m]
    ss = np.sum((exp[m] - exp[m].mean()) ** 2)
    return {"n": int(m.sum()), "MAE": float(np.mean(np.abs(e))), "RMSE": float(np.sqrt(np.mean(e ** 2))),
            "R2": float(1 - np.sum(e ** 2) / ss) if ss > 0 else float("nan"),
            "frac_<1": float(np.mean(np.abs(e) < 1.0))}


def main():
    pairs = pickle.load(open(ROOT / "data" / "pairs.pkl", "rb"))
    train = [r for r in pairs if r["set"] == "train" and np.isfinite(r.get("xtb_raw", np.nan))]
    ext = [r for r in pairs if r["set"] != "train"]
    print(f"train pairs with xTB: {len(train)}; external pairs: {len(ext)}")

    # ---------------- xTB calibration ----------------
    cal = {"xtb": {}, "gnn": {}, "meta": {}}
    glob = {}
    for ref in ("H3O+", "OH-"):
        rows = [r for r in train if r["xtb_ref"] == ref]
        x = np.array([r["xtb_raw"] for r in rows]); y = np.array([r["pka"] for r in rows])
        a, b = fit_line(x, y)
        glob[ref] = (a, b)
        cal["xtb"][f"*|{ref}"] = {"a": a, "b": b, "rmse": cv_rmse(x, y), "n": len(rows)}
        print(f"global {ref:5s} n={len(rows):4d}  a={a:.3f} b={b:.2f}  cvRMSE={cal['xtb'][f'*|{ref}']['rmse']:.2f}")
    groups = defaultdict(list)
    for r in train:
        groups[(r["cls"], r["xtb_ref"])].append(r)
    for (cls, ref), rows in sorted(groups.items()):
        if len(rows) < MIN_N:
            continue
        x = np.array([r["xtb_raw"] for r in rows]); y = np.array([r["pka"] for r in rows])
        a, b = fit_line(x, y)
        w = len(rows) / (len(rows) + SHRINK_K)
        a, b = w * a + (1 - w) * glob[ref][0], w * b + (1 - w) * glob[ref][1]
        rm = cv_rmse(x, y, shrink_to=glob[ref])
        cal["xtb"][f"{cls}|{ref}"] = {"a": a, "b": b, "rmse": rm, "n": len(rows)}
        print(f"  {cls:24s} {ref:5s} n={len(rows):4d}  a={a:6.3f} b={b:6.2f}  cvRMSE={rm:.2f}")

    def xtb_cal(r):
        if not np.isfinite(r.get("xtb_raw", np.nan)):
            return np.nan, np.nan
        c = cal["xtb"].get(f"{r['cls']}|{r['xtb_ref']}") or cal["xtb"][f"*|{r['xtb_ref']}"]
        return c["a"] * r["xtb_raw"] + c["b"], c["rmse"]

    # ---------------- GNN statistics on external sets ----------------
    e_all = np.array([r["gnn"] - r["pka"] for r in ext])
    cal["gnn"]["*"] = {"bias": 0.0, "rmse": float(np.sqrt(np.mean(e_all ** 2))), "n": len(ext)}
    by = defaultdict(list)
    for r in ext:
        by[r["cls"]].append(r["gnn"] - r["pka"])
    for cls, es in by.items():
        if len(es) >= MIN_N:
            es = np.array(es)
            cal["gnn"][cls] = {"bias": 0.0, "rmse": float(np.sqrt(np.mean(es ** 2))), "n": len(es)}

    # ---------------- benchmark ----------------
    report = {}
    for name in ("novartis", "avlilumove", "external"):
        rows = ext if name == "external" else [r for r in ext if r["set"] == name]
        exp = [r["pka"] for r in rows]
        gnn = [r["gnn"] for r in rows]
        xc = [xtb_cal(r)[0] for r in rows]
        cons = []
        for r in rows:
            v, s = xtb_cal(r)
            sg = np.hypot(r["gnn_std"], cal["gnn"]["*"]["rmse"])
            if np.isfinite(v):
                w1, w2 = 1 / sg ** 2, 1 / s ** 2
                cons.append((w1 * r["gnn"] + w2 * v) / (w1 + w2))
            else:
                cons.append(r["gnn"])
        marvin = [r["marvin_pka"] for r in rows]
        report[name] = {"pkasolver_GNN": metrics(gnn, exp), "xTB_calibrated": metrics(xc, exp),
                        "consensus": metrics(cons, exp), "Marvin_(reference)": metrics(marvin, exp)}
        print(f"\n== {name} ==")
        for k, v in report[name].items():
            print(f"  {k:20s} n={v['n']:4d} MAE={v['MAE']:.2f} RMSE={v['RMSE']:.2f} R2={v['R2']:.2f} |err|<1: {v['frac_<1']:.0%}")
        if name == "external":
            ext_cons = cons
            ext_xc = xc
    cal["meta"] = {"train_pairs_xtb": len(train), "external_pairs": len(ext),
                   "level": "GFN2-xTB/ALPB(water), 8 ETKDG/MMFF conformers -> lowest re-optimised",
                   "external_consensus_RMSE": round(report["external"]["consensus"]["RMSE"], 2),
                   "external_gnn_RMSE": round(report["external"]["pkasolver_GNN"]["RMSE"], 2),
                   "external_xtb_RMSE": round(report["external"]["xTB_calibrated"]["RMSE"], 2)}
    out = ROOT / "rictusempra" / "data" / "calibration.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(cal, indent=1))
    rep = ROOT / "reports"
    rep.mkdir(exist_ok=True)
    (rep / "benchmark_pairs.json").write_text(json.dumps(report, indent=1))
    print("\nwrote", out)

    # ---------------- figures ----------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axs = plt.subplots(1, 3, figsize=(13, 4.3))
        exp = np.array([r["pka"] for r in ext])
        for ax, (lab, pred) in zip(axs, [("pkasolver GNN", [r["gnn"] for r in ext]),
                                         ("GFN2-xTB (calibrado)", ext_xc), ("Consenso", ext_cons)]):
            pred = np.array(pred, float)
            m = np.isfinite(pred)
            ax.scatter(exp[m], pred[m], s=10, alpha=0.6)
            ax.plot([-2, 16], [-2, 16], "k--", lw=1)
            ax.fill_between([-2, 16], [-3, 15], [-1, 17], color="0.85", zorder=0)
            mt = metrics(pred, exp)
            ax.set_title(f"{lab}\nMAE {mt['MAE']:.2f}  RMSE {mt['RMSE']:.2f}  R² {mt['R2']:.2f}")
            ax.set_xlabel("pKa experimental"); ax.set_ylabel("pKa previsto")
            ax.set_xlim(-1, 15); ax.set_ylim(-1, 15)
        fig.tight_layout()
        fig.savefig(rep / "benchmark_pairs.png", dpi=200)
        # calibration curves for main classes
        fig, axs = plt.subplots(2, 4, figsize=(15, 7))
        top = sorted(groups.items(), key=lambda kv: -len(kv[1]))[:8]
        for ax, ((cls, ref), rows) in zip(axs.ravel(), top):
            x = np.array([r["xtb_raw"] for r in rows]); y = np.array([r["pka"] for r in rows])
            c = cal["xtb"].get(f"{cls}|{ref}")
            ax.scatter(x, y, s=8, alpha=0.5)
            if c:
                xx = np.linspace(x.min(), x.max(), 10)
                ax.plot(xx, c["a"] * xx + c["b"], "r-")
                ax.set_title(f"{cls} ({ref})\nn={c['n']} a={c['a']:.2f} cvRMSE={c['rmse']:.2f}", fontsize=9)
            ax.set_xlabel("pKa bruto xTB"); ax.set_ylabel("pKa exp")
        fig.tight_layout()
        fig.savefig(rep / "xtb_calibration_classes.png", dpi=160)
    except Exception as exc:
        print("figures skipped:", exc)


if __name__ == "__main__":
    sys.exit(main())
