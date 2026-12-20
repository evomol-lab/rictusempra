"""Assemble manuscript figures into reports/fig/manuscript/ (run after tests/make_figures.py)."""
import json
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "reports" / "fig"
OUT = FIG / "manuscript"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "scripts"))

try:
    FONT = ImageFont.truetype("arialbd.ttf", 44)
except Exception:
    FONT = ImageFont.load_default()


def letter(img, txt):
    d = ImageDraw.Draw(img)
    d.text((14, 6), txt, fill=(0, 0, 0), font=FONT)
    return img


def side_by_side(paths, out, letters="ABCD", crops=None, height=900):
    ims = []
    for k, p in enumerate(paths):
        im = Image.open(p).convert("RGB")
        if crops and crops[k]:
            im = im.crop(crops[k])
        im = im.resize((int(im.width * height / im.height), height), Image.LANCZOS)
        pad = Image.new("RGB", (im.width + 20, height + 60), "white")
        pad.paste(im, (10, 55))
        ims.append(letter(pad, letters[k]))
    W = sum(i.width for i in ims)
    canvas = Image.new("RGB", (W, height + 60), "white")
    x = 0
    for i in ims:
        canvas.paste(i, (x, 0)); x += i.width
    canvas.save(out, dpi=(300, 300))


# ---------------- Figure 1: workflow schematic ----------------
def schematic():
    fig, ax = plt.subplots(figsize=(11, 5.0))
    ax.set_xlim(0, 11); ax.set_ylim(0, 5.6); ax.axis("off")
    C = {"in": "#E8F1FB", "net": "#FFF4E0", "ev": "#EAF7EE", "fit": "#F3E9FA", "out": "#FDECEC"}

    def box(x, y, w, h, title, lines, col):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.12",
                                    fc=col, ec="#555", lw=1.0))
        ax.text(x + w / 2, y + h - 0.22, title, ha="center", va="top", fontsize=10.5, weight="bold")
        ax.text(x + 0.12, y + h - 0.62, "\n".join(lines), ha="left", va="top", fontsize=8.6, linespacing=1.35)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14, lw=1.2, color="#444"))

    box(0.1, 3.3, 2.3, 2.1, "1  Input", ["SMILES / PubChem CID", "SDF / MOL / SMI batch", "Optional: protein-ligand", "complex (PDB) or pose"], C["in"])
    box(2.75, 3.3, 2.6, 2.1, "2  Microstate network", ["Site perception (SMARTS", "classes, priors)", "Prototropic tautomers", "Nodes = protomer x tautomer", "(resonance-invariant keys)"], C["net"])
    box(5.7, 3.3, 2.6, 2.1, "3  Edge evidence", ["pkasolver GNN (25 models)", "on every protonation edge", "GFN2-xTB/ALPB water cycle", "(H₂O/H₃O⁺/OH⁻), calibrated", "Tautomer energies (xTB)"], C["ev"])
    box(8.65, 3.3, 2.25, 2.1, "4  Protein context", ["PROPKA 3.5 ligand groups", "Burial / Coulomb / H-bond", "ΔpKa per site", "pdb2pqr receptor", "protonation"], C["ev"])
    box(2.75, 0.3, 5.55, 2.2, "5  Coupled-site thermodynamic model", [
        "g(t, b) = G_t + Σ μ_tk b_k + Σ W_tkl b_k b_l",
        "Weighted least squares + physical priors (cycle closure)",
        "Relevance re-weighting of off-path GNN edges",
        "P_i(pH) ∝ 10^-(g_i + ΔN_H·pH);  Monte Carlo 5-95 % bands"], C["fit"])
    box(8.65, 0.3, 2.25, 2.2, "6  Outputs (pH 0-14)", ["Microspecies curves", "Macro-pKa ± s.d., pI", "Site & tautomer fractions", "logD; SDF / CSV / PDB"], C["out"])
    arrow(2.4, 4.4, 2.75, 4.4); arrow(5.35, 4.4, 5.7, 4.4); arrow(8.3, 4.4, 8.65, 4.4)
    arrow(7.0, 3.3, 6.0, 2.5); arrow(9.75, 3.3, 7.9, 2.5); arrow(8.3, 1.4, 8.65, 1.4)
    fig.savefig(OUT / "Fig1_workflow.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 5: IUPAC benchmark ----------------
def iupac():
    from benchmark_iupac import match
    rows = pickle.load(open(ROOT / "reports" / "iupac_rows.pkl", "rb"))
    sub = {"Monoprotic": [r for r in rows if len(r["exp"]) == 1],
           "Polyprotic": [r for r in rows if len(r["exp"]) > 1],
           "xTB subset\n(polyprotic)": [r for r in rows if "netx" in r]}
    meth = [("seq", "v1: pkasolver sequential", "#9E9E9E"), ("net", "v2: network (GNN)", "#0072B2"),
            ("netx", "v2: network (GNN + xTB)", "#D55E00")]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    x = np.arange(len(sub))
    for mi, (k, lab, col) in enumerate(meth):
        mae, w1, ex = [], [], []
        for name, rs in sub.items():
            errs, extra, nexp = [], 0, 0
            have = [r for r in rs if k in r]
            for r in have:
                e, _ = match(r[k], r["exp"]); errs += e
                extra += max(0, sum(1 for p in r[k] if 0 <= p <= 14) - len(e)); nexp += len(r["exp"])
            e = np.abs(errs)
            mae.append(e.mean() if len(e) else np.nan); w1.append(100 * np.mean(e < 1) if len(e) else np.nan)
            ex.append(extra / max(len(have), 1) if have else np.nan)
        axes[0].bar(x + (mi - 1) * 0.26, mae, 0.25, color=col, label=lab)
        axes[1].bar(x + (mi - 1) * 0.26, ex, 0.25, color=col, label=lab)
        for xi, v in zip(x + (mi - 1) * 0.26, mae):
            if np.isfinite(v):
                axes[0].text(xi, v + 0.02, f"{v:.2f}", ha="center", fontsize=8)
    axes[0].set_ylabel("MAE of matched macro-pKa (log units)")
    axes[1].set_ylabel("Unmatched predictions in 0-14 per molecule")
    for a in axes:
        a.set_xticks(x); a.set_xticklabels(list(sub)); a.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8.5, loc="upper left")
    axes[0].set_ylim(0, 1.6)
    fig.tight_layout()
    fig.savefig(OUT / "Fig5_iupac_benchmark.png", dpi=300)
    plt.close(fig)


schematic()
iupac()
im = Image.open(FIG / "his_window.png").convert("RGB"); im.save(OUT / "Fig2_gui_histidine.png", dpi=(300, 300))
side_by_side([FIG / "his_Rede.png", FIG / "his_Sítios.png"], OUT / "Fig3_network_sites_histidine.png",
             crops=[(40, 220, 900, 690), None])
Image.open(ROOT / "reports" / "benchmark_pairs.png").convert("RGB").save(OUT / "Fig4_micro_pka_benchmark.png", dpi=(300, 300))
side_by_side([FIG / "cipro_Microespécies.png", FIG / "cipro_Carga_e_pI.png"], OUT / "Fig6_ciprofloxacin.png")
side_by_side([FIG / "oht_3D.png", FIG / "oht_Sítios.png"], OUT / "Fig7_tamoxifen_ERalpha.png",
             crops=[None, None])
print("\n".join(sorted(p.name for p in OUT.iterdir())))
