# Rictusempra 2

Standalone desktop app (PySide6/Qt) for predicting **microspecies distributions, coupled tautomerism/pKa and protonation states of small molecules**. It works in water (pH 0–14) or **inside a protein binding site** (PROPKA + an electrostatic/desolvation model). It succeeds the Streamlit app at <https://github.com/evomol-lab/rictusempra>.

## What changed from v1

| v1 (Streamlit) | v2 |
|---|---|
| One ligand at a time | Single molecule **or batch** (SMI/SDF/CSV) |
| pkasolver's sequential path; Henderson–Hasselbalch chaining | **Microstate network**: every protomer × tautomer is a node, and each protonation edge is predicted |
| Tautomers handled separately from pKa | Tautomers share conjugate ions, so pK_T = pKa₁ − pKa₂ falls out of the same free-energy model |
| Static curves | Interactive curves: a draggable pH line drives every plot, the 2D/3D structures and the tables; MC 5–95 % uncertainty bands |
| GNN only | GNN (pkasolver, 25 models) **+ GFN2-xTB/ALPB water-cycle** (BH⁺ + H₂O → B + H₃O⁺; HA + OH⁻ → A⁻ + H₂O), calibrated per site class on Baltruschat data |
| Water only | **Protein context**: complex PDB + ligand (HETATM or pose) → PROPKA 3.5 + empirical burial/Coulomb/H-bond shifts; receptor protonated with pdb2pqr/PROPKA; complex export |

## Method in short

1. **Network.** Titratable sites come from SMARTS classes (`core/sites.py`). Prototropic tautomers come from RDKit, filtered so that C–H counts are kept and aromatic rings are not lost. Each tautomer and protonation pattern is reduced to a resonance-invariant key (heavy-atom graph + H per atom + charge), so identical microstates merge.
2. **Edge evidence.**
   - pkasolver GNN on every protonation edge.
   - xTB water-cycle free energies, calibrated as pKa = a·raw + b per (class, reference ion) with Huber regression and shrinkage, using CV-RMSE as σ.
   - xTB tautomer energies.
3. **Thermodynamic model.** The free energy is fitted as a coupled-site (Ising-like) model, g = G_t + Σ μ_k b_k + Σ W_kl b_k b_l, by weighted least squares with physical priors. GNN edges far from populated states are down-weighted self-consistently. The fit guarantees thermodynamic cycle closure.
4. **Outputs.**
   - Microstate populations P_i(pH) ∝ 10^(−g_i − ΔN_H·pH) with Monte Carlo bands.
   - Macro-pKa values, pI and charge fractions.
   - Coupled per-site protonation, tautomer fractions and logD.
5. **Protein environment.** Each site receives ΔpKa = desolvation(burial) + Coulomb (residue charges at the chosen pH, ε depending on burial) + H-bond terms. PROPKA ligand-group shifts replace these where PROPKA recognises the group. The shift is applied to the network edges and the whole equilibrium is recomputed.

## Install and run (development)

```powershell
uv venv --python 3.12 .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python -m rictusempra            # GUI
.venv\Scripts\python -m rictusempra predict "NCC(=O)O" --ph 7.4 --xtb --sdf out.sdf --csv sweep.csv
.venv\Scripts\python -m rictusempra batch ligands.smi --csv batch.csv
.venv\Scripts\python -m rictusempra pocket complex.pdb --ligand OHT:A:600 --smiles "<SMILES>" --pdb-out complex_H.pdb
```

GFN2-xTB is looked up in the following order:

1. `RICTUSEMPRA_XTB`
2. `third_party/xtb/**/xtb.exe`
3. `PATH`

xTB results are cached in `%LOCALAPPDATA%\Rictusempra\xtb_cache.sqlite`.

## Retraining the calibration

```powershell
.venv\Scripts\python scripts\build_pairs.py --per-class 160 --workers 14     # GNN + xTB on Baltruschat pairs
.venv\Scripts\python scripts\train_calibration.py                             # -> rictusempra/data/calibration.json, reports/
.venv\Scripts\python scripts\benchmark_iupac.py --n 300 --xtb-n 120           # external IUPAC benchmark
```

## Standalone build

```powershell
.venv\Scripts\pyinstaller rictusempra.spec --noconfirm
```

This produces `dist\Rictusempra\Rictusempra.exe` (GUI) and `rictusempra-cli.exe`.

## Benchmarks

See `reports/` (`benchmark_pairs.json`, `benchmark_iupac.json` and their figures).

**1. Micro-pKa of single edges.** The external Baltruschat sets (Novartis + AvLiLuMoVe, n = 397) were not used for training.

| Method | MAE | RMSE | R² |
|---|---|---|---|
| pkasolver GNN | 0.72 | 0.97 | 0.84 |
| GFN2-xTB/ALPB water cycle, calibrated | 0.81 | 1.03 | 0.82 |
| **Consensus (GNN + xTB, inverse variance)** | **0.66** | **0.85** | **0.88** |
| Marvin (reference) | 0.76 | 1.08 | 0.80 |

**2. Macroscopic pKa.** These are molecules from the IUPAC Digitized pKa Dataset that are **absent from the training data** (InChIKey), with values in 0–14 and half of the molecules polyprotic. Experimental and predicted values were paired by optimal assignment. "Spurious" counts the predicted pKas in 0–14 that had no experimental partner.

| Set | v1 (pkasolver sequential) | v2 network (GNN) | v2 network (GNN + xTB) |
|---|---|---|---|
| All, 468 pKa | MAE 1.12 · RMSE 1.74 · spurious 393 | MAE 1.08 · RMSE 1.72 · spurious 289 | — |
| Monoprotic, 150 | 0.84 · 1.28 · 236 | 0.87 · 1.38 · 173 | — |
| Polyprotic, 318 | 1.27 · 1.92 · 157 | 1.18 · 1.86 · 116 | — |
| xTB subset (polyprotic, 167) | 1.23 · 1.83 · 90 | 1.08 · 1.74 · 61 | **1.02 · 1.53 · 42** (89 % within 2 units) |

Reference cases (exp.):

| Molecule | Experimental | v1 | v2 (GNN) |
|---|---|---|---|
| Histidine | 1.8 / 6.0 / 9.2 / ~14 | 3.4 / 4.6 / 6.7 / 8.1 / 9.7 | 3.7 / 6.3 / 8.4 / 15.0 |
| Imidazole | 7.0 / 14.4 | — | 7.2 / 14.1 |
| Ibuprofen | 4.9 | 4.8 | 4.8 |
| Ketamine | 7.5 | 7.4 | 7.5 |
| Propranolol | 9.5 | 9.5 | 9.6 |

## Limitations

- The pkasolver GNN was trained on mono-deprotonation steps of drug-like molecules. Edges between rare, highly charged microstates (for example the imidazole N–H acid of histidine, or zwitterions of amino acids) are out of domain. The network down-weights them, and xTB helps, but errors of 1–2 units remain for some polyprotic molecules.
- Keto–enol and enamine–imine tautomerism is off by default; enable it explicitly.
- Protein shifts are an empirical model (PROPKA-like), not free-energy perturbation. Use them to rank and inspect, not as quantitative predictions for strongly coupled pockets.

## Licences of bundled components

| Component | Licence |
|---|---|
| Rictusempra | MIT |
| pkasolver | MIT |
| GFN2-xTB | LGPL-3.0 |
| PROPKA 3 | LGPL-2.1 |
| pdb2pqr | BSD-3 |
| 3Dmol.js | BSD-3 |
| RDKit | BSD-3 |
| Qt/PySide6 | LGPL-3.0 |
| PyTorch | BSD-style |

The IUPAC Digitized pKa Dataset is CC-BY 4.0. The Baltruschat & Czodrowski data come from the pkasolver repository.
