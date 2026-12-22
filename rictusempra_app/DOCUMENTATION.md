# Rictusempra 2: documentation

Rictusempra predicts the **microspecies distribution, coupled tautomerism/pKa and protonation
states of small molecules**, in water (pH 0–14) or **inside a protein binding site**. Version 2
treats every protomer × tautomer as a node of one microstate network, so macroscopic pKa values,
tautomer ratios, site protonation, charge, pI and logD all come out of a single, thermodynamically
consistent free-energy model.

Rictusempra 2 has two interfaces over the same calculation code (`rictusempra/`):

* a **web interface** (`RictusempraGUI.py`, Flask), documented here, in the line of the other
  EvoMol-Lab web tools (Sauron, SlytheRINs, The Room of Conformations);
* a **desktop interface** (PySide6/Qt, `python -m rictusempra`) with the same functions.

Contents

1. [Quick start](#quick-start)
2. [Input](#input)
3. [Methods](#methods)
4. [Protein context](#protein-context)
5. [Results](#results)
6. [Batch](#batch)
7. [Downloads](#downloads)
8. [How the model works](#how-the-model-works)
9. [Benchmarks](#benchmarks)
10. [Limitations](#limitations)
11. [Command line](#command-line)
12. [Server settings](#server-settings)
13. [Licences and references](#licences-and-references)

---

## Quick start

```
pip install -r rictusempra_app/requirements-web.txt
pip install --no-build-isolation --no-deps ./pkasolver      # bundled copy, with the trained models
python rictusempra_app/RictusempraGUI.py                    # then open http://127.0.0.1:5070
```

1. **Molecule**: type a SMILES (or pick an example), fetch it from PubChem by CID, or open an
   SDF/MOL/MOL2/SMI file. For several molecules, switch to **Batch**.
2. **Methods**: the pkasolver GNN is on by default; add **GFN2-xTB** for a second, physics-based
   estimate of every edge (slower).
3. **Protein context** (optional): upload the complex PDB, pick the ligand (HETATM) or a docking
   pose.
4. Click **Calculate**. Progress and the log are shown while it runs; a calculation can be cancelled.

Results stay on the page; the address bar holds `?job=<id>`, so a reload (or the link) reopens them.

---

## Input

| Input | Notes |
|---|---|
| SMILES | Any valid SMILES. The protonation state you type does not matter: the molecule is neutralised and every relevant protomer and tautomer is enumerated. |
| PubChem CID | Looks up the isomeric SMILES on PubChem (needs internet on the server). |
| Molecule file | SDF/MOL/MOL2 (first molecule) or SMI (first line: `SMILES name`). Fills the SMILES and the name. |
| Batch list | SDF, SMI/TXT (`SMILES name` per line) or CSV (`SMILES,name`), or SMILES pasted in the text box. Lines that are not valid SMILES are skipped. |

---

## Methods

| Option | Default | What it does |
|---|---|---|
| pkasolver GNN on every edge | on | 25-model graph neural network ensemble (Mayr et al. 2022) evaluated on **every** protonation edge of the network, in any tautomer and charge context. The ensemble spread plus the model's external error give the edge uncertainty. |
| GFN2-xTB / ALPB (water) | off | Semiempirical free energies of every relevant microstate (8 ETKDG/MMFF conformers, lowest re-optimised with xTB), turned into micro-pKa values with an explicit-water proton-transfer cycle and calibrated per site class. Also gives tautomer energies. Takes from seconds to minutes; results are cached. |
| Conformers (xTB) | 8 | ETKDG conformers generated per microstate before the xTB optimisation. |
| Max. tautomers | 6 | Prototropic tautomers kept (C–H counts preserved, aromatic rings not lost). |
| Max. titratable sites | 8 | Sites kept when a molecule has more (closest to the working pKa window). |
| Keto–enol / enamine–imine | off | These tautomers are rarely relevant and enlarge the network. |

When neither predictor is available, empirical priors per site class are used and a note says so.

---

## Protein context

Turn on **Calculate inside the protein binding site** and upload:

* the **complex PDB**: the ligand is read from its HETATM records (pick it in the menu, listed as
  `RES:CHAIN:NUM`); the SMILES above is used as template for the bond orders (without it, bond
  orders are perceived from the geometry); or
* a **receptor PDB + a ligand pose** (SDF/MOL/MOL2/PDB, e.g. from docking).

Each titratable site receives ΔpKa = desolvation (from burial) + Coulomb (pocket residues with
fractional charges at the **working pH**, dielectric depending on burial) + hydrogen-bond terms.
Where PROPKA 3 recognises the ligand group, its shift replaces the empirical one (option *Use
PROPKA*). The shifts are applied to the network edges and the whole equilibrium is solved again;
the free-ligand (water) result is kept as reference, so the summary shows each macro pKa with its
water value and the difference.

The **Protein** tab lists the shift of every site with its components and contacts, and the
residues within 10 Å of the ligand with their PROPKA pKa (computed with the ligand present) and
their charge at the current pH. The **3D** tab shows the ligand microstate at its pose with the
pocket residues (within 4.5 Å) as sticks.

---

## Results

A **pH cursor** at the top drives every view; nothing is recomputed (populations are analytic
functions of pH once the free energies are known). Move it with the slider, type a value, use the
physiological presets, or **click or drag on any chart**.

**Summary card**: the major microspecies at the current pH (or the one you selected) with the
protonated fraction of every site written on the structure, its population with the 90 %
interval, the mean charge ⟨z⟩, the isoelectric point, logD and the macroscopic pKa values with
their Monte Carlo uncertainty. Click a curve, a network node or a table row to select a
microspecies; *Show the major microspecies* returns to the default.

| Tab | Content |
|---|---|
| Microspecies | Population of each microstate vs. pH: curves with the 5–95 % band of the selected (or major) one, plain curves, or stacked areas; the top *N* are shown and the rest are summed as "others". Dotted lines mark the macro pKa values. |
| Charge & pI | Fraction of each net charge, mean charge ⟨z⟩ (right axis) and the isoelectric point. |
| Sites | Protonated fraction of each site from the coupled model (solid) and the independent-site Henderson–Hasselbalch curve with the site's apparent pKa (dashed). The table gives the apparent pKa, the intrinsic μ of tautomer T1 and, in a protein, the water value and the environment shift. |
| Tautomers | Share of the neutral population carried by each tautomer family. |
| Network | Microstates in columns by protons removed, node area proportional to the population at the current pH; protonation edges labelled with the reconciled micro-pKa, tautomer edges dashed. Scroll to zoom, drag to pan, double-click to fit. |
| Table | Every microstate with ≥ 0.01 % at some pH: structure, SMILES, charge, number of H, free energy (log₁₀ units), population and 90 % interval at the current pH. |
| 3D | 3D structure of the selected (or major) microstate (RDKit ETKDG + MMFF), or the pose in the pocket. |
| logD | logD(pH) = logP + log₁₀(neutral fraction), logP from Crippen on the dominant neutral microstate. |
| Protein | See [Protein context](#protein-context). |
| Downloads | Exports (below) and the method, timing and calibration notes of the calculation. |

The **cycle inconsistency** is the RMS disagreement of the input predictions around the
thermodynamic cycles of the network; above 1.5 log units a note asks you to look at the
uncertainty bands.

---

## Batch

Switch **Molecule** to *Batch* and upload or paste a list. Every molecule is calculated with the same
methods (in water). The **Batch** tab shows, at the current pH, the major microspecies and its
population, the mean charge, the macro pKa values in 0–14, pI and logD. Click a row to open that
molecule in all the other tabs. Failed molecules are listed with their error.

---

## Downloads

| File | Content |
|---|---|
| Microstates (SDF) | Every microstate with at least the chosen population at the current pH, with 3D coordinates (the docked pose in a protein) and the properties `RICTUSEMPRA_microstate`, `SMILES`, `net_charge`, `population_pH_x`, `free_energy_log10`, `environment`. Ready for docking or MD set-up. |
| pH sweep (CSV) | Fraction of every microstate from pH 0 to 14 in steps of 0.1. |
| Microstate table (CSV) | The Table tab at the current pH. |
| Protonated complex (PDB) | Receptor protonated by PDB2PQR/PROPKA at the current pH plus the major ligand microstate (with hydrogens) at its pose. |
| Batch SDF / CSV | The microstates above the threshold of every molecule, and the batch table, at the current pH. |

Every chart can be saved as PNG (camera icon) or SVG (disk icon) from its tool bar.

---

## How the model works

1. **Network.** Titratable sites come from SMARTS classes (`core/sites.py`). Prototropic tautomers
   come from RDKit, filtered so that C–H counts are kept and aromatic rings are not lost. Each
   tautomer and protonation pattern is reduced to a resonance-invariant key (heavy-atom graph + H
   per atom + charge), so identical microstates merge and tautomers share their conjugate ions.
2. **Edge evidence.** The pkasolver GNN on every protonation edge; optionally xTB water-cycle free
   energies, calibrated as pKa = a·raw + b per (site class, reference ion) with Huber regression and
   shrinkage (cross-validated RMSE used as σ), and xTB tautomer energies.

   * cationic acids: BH⁺ + H₂O → B + H₃O⁺
   * neutral/anionic acids: HA + OH⁻ → A⁻ + H₂O
3. **Thermodynamic model.** The free energy is fitted as a coupled-site (Ising-like) model,
   g = G_t + Σ μ_k b_k + Σ W_kl b_k b_l, by weighted least squares with physical priors. GNN edges
   between unpopulated states are down-weighted self-consistently. The fit closes every
   thermodynamic cycle by construction.
4. **Outputs.** Microstate populations P_i(pH) ∝ 10^(−g_i − ΔN_H·pH) with Monte Carlo 5–95 % bands
   (300 samples of the fitted parameters); macro pKa values, pI and charge fractions; coupled site
   protonation, tautomer fractions and logD.
5. **Protein environment.** See [Protein context](#protein-context).

---

## Benchmarks

From the desktop version's reports (`rictusempra_app/reports/`).

**Micro-pKa of single edges**, external Baltruschat sets (Novartis + AvLiLuMoVe, n = 397), not
used for training:

| Method | MAE | RMSE | R² |
|---|---|---|---|
| pkasolver GNN | 0.72 | 0.97 | 0.84 |
| GFN2-xTB/ALPB water cycle, calibrated | 0.81 | 1.03 | 0.82 |
| **Consensus (GNN + xTB, inverse variance)** | **0.66** | **0.85** | **0.88** |
| Marvin (reference) | 0.76 | 1.08 | 0.80 |

**Macroscopic pKa**, IUPAC Digitized pKa Dataset molecules absent from the training data (values in
0–14, half polyprotic; experimental and predicted values paired by optimal assignment; "spurious"
counts predicted pKa values in 0–14 with no experimental partner):

| Set | v1 (pkasolver sequential) | v2 network (GNN) | v2 network (GNN + xTB) |
|---|---|---|---|
| All, 468 pKa | MAE 1.12 · RMSE 1.74 · spurious 393 | MAE 1.08 · RMSE 1.72 · spurious 289 | — |
| Polyprotic, 318 | 1.27 · 1.92 · 157 | 1.18 · 1.86 · 116 | — |
| xTB subset (polyprotic, 167) | 1.23 · 1.83 · 90 | 1.08 · 1.74 · 61 | **1.02 · 1.53 · 42** |

---

## Limitations

* The pkasolver GNN was trained on mono-deprotonation steps of drug-like molecules. Edges between
  rare, highly charged microstates (e.g. the imidazole N–H acid of histidine, or zwitterions of
  amino acids) are out of domain. The network down-weights them and xTB helps, but errors of 1–2
  units remain for some polyprotic molecules.
* Keto–enol and enamine–imine tautomerism is off by default.
* Protein shifts come from an empirical model (PROPKA-like), not free-energy perturbation: use them
  to rank and inspect, not as quantitative predictions for strongly coupled pockets.

---

## Command line

The calculation package also has a command line (no Qt needed):

```
cd rictusempra_app
python -m rictusempra predict "NCC(=O)O" --ph 7.4 --xtb --sdf out.sdf --csv sweep.csv
python -m rictusempra batch ligands.smi --ph 7.4 --sdf protonated.sdf --min-pop 10
python -m rictusempra pocket complex.pdb --ligand OHT:A:600 --smiles "<SMILES>" --pdb-out complex_H.pdb
```

---

## Server settings

| Variable | Default | Meaning |
|---|---|---|
| `RICTUSEMPRA_HOST` | `127.0.0.1` | Address to listen on (`0.0.0.0` in containers). |
| `RICTUSEMPRA_PORT` | `5070` | Port. |
| `RICTUSEMPRA_JOBS_DIR` | `./rictusempra_jobs` | Where every job (input, log, results) is stored. |
| `RICTUSEMPRA_JOB_RETENTION_DAYS` | `0` | Delete jobs older than this at start-up (0 keeps every job). |
| `RICTUSEMPRA_XTB` | — | Path to the `xtb` executable; otherwise `third_party/**/bin/xtb`, then the `PATH`. |
| `LOCALAPPDATA` | home folder | The xTB energy cache is `$LOCALAPPDATA/Rictusempra/xtb_cache.sqlite`. |

Behind a reverse proxy that serves the application under a path (e.g. `/rictusempra/`), the proxy
removes the path and sends it in the `X-Forwarded-Prefix` header; every link of the page follows it.

---

## Licences and references

| Component | Licence |
|---|---|
| Rictusempra | MIT |
| pkasolver | MIT |
| GFN2-xTB | LGPL-3.0 |
| PROPKA 3 | LGPL-2.1 |
| PDB2PQR | BSD-3 |
| RDKit | BSD-3 |
| 3Dmol.js | BSD-3 |
| Plotly.js | MIT |
| Flask | BSD-3 |
| PyTorch | BSD-style |

* Mayr F., Wieder M., Wieder O., Langer T. *Improving small molecule pKa prediction using transfer
  learning with graph neural networks.* Front. Chem. 2022, 10, 866585 (pkasolver).
* Bannwarth C., Ehlert S., Grimme S. *GFN2-xTB.* J. Chem. Theory Comput. 2019, 15, 1652–1671.
* Olsson M. H. M., Søndergaard C. R., Rostkowski M., Jensen J. H. *PROPKA3.* J. Chem. Theory
  Comput. 2011, 7, 525–537.
* Jurrus E. et al. *Improvements to the APBS biomolecular solvation software suite* (PDB2PQR).
  Protein Sci. 2018, 27, 112–128.
* Baltruschat M., Czodrowski P. *Machine learning meets pKa.* F1000Research 2020, 9, 113.
* IUPAC Digitized pKa Dataset (CC-BY 4.0).
