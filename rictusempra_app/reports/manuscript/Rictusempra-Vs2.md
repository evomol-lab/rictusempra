**Rictusempra 2: A Standalone Interactive Tool for Microstate-Resolved pKa, Coupled Tautomerism and Protein-Context Protonation State Prediction of Small Molecules**

Arthur Henrique Dantas de Azevedo^☨^, Laís de Carvalho Gonçalves^☨^, Leonardo Luiz de Sena Fernandes, Euzébio Guimarães Barbosa, João Paulo Matos Santos Lima\*.

*BioinfoMetrópole (BioMe), Digital Metropolis Institute (IMD), Universidade Federal do Rio Grande do Norte (UFRN), Natal, RN, 59078-900, Brazil*

*\*Corresponding author: BioinfoMetrópole (BioMe), Digital Metropolis Institute (IMD), Universidade Federal do Rio Grande do Norte (UFRN), Av. Capitão-Mor Gouveia, S/N - Lagoa Nova, CEP: 59078-900, Natal, RN, Brazil. E-mail: [jpmslima@imd.ufrn.br](mailto:jpmslima@imd.ufrn.br).*
^☨^*These authors contributed equally to this work.*

# Abstract

In computational chemistry and structural bioinformatics, the protonation state of a small molecule controls its charge, its tautomeric form and its electrostatic complementarity to a receptor. Most open tools assign this state molecule by molecule from a single sequence of deprotonation steps. They treat tautomers separately from acid–base equilibria and ignore the environment of the binding site. Here we present Rictusempra 2, an open-source, standalone desktop application (Qt/PySide6) that replaces this sequential approach with a thermodynamic microstate network. Every combination of protonation pattern and prototropic tautomer is a node of the network. Each protonation edge is evaluated by the pkasolver graph neural network (GNN) and, optionally, by a GFN2-xTB/ALPB semiempirical proton-transfer cycle with water (H₂O/H₃O⁺/OH⁻). The semiempirical cycle was calibrated per site class on experimental data. All evidence is reconciled in a coupled-site free-energy model that closes thermodynamic cycles by construction. The model yields microspecies populations, macroscopic pKa values with uncertainties, site-resolved protonation, tautomer fractions, the isoelectric point and logD over pH 0–14. A protein–ligand complex can be supplied: site-specific pKa shifts are then estimated with PROPKA 3 and an empirical burial/electrostatic model, and the equilibrium is recomputed inside the pocket. On 397 external micro-pKa values the GNN/xTB consensus reached a mean absolute error (MAE) of 0.66 (GNN alone 0.72; Marvin 0.76). On 300 molecules of the IUPAC Digitized pKa Dataset absent from the training data, the network reduced the macroscopic pKa MAE of polyprotic molecules from 1.27 (original sequential approach) to 1.18 with the GNN and to 1.02 with the semiempirical layer. It also reduced spurious predicted transitions. Rictusempra 2 runs offline as a single installable package and supports batch processing.

**Keywords:** Cheminformatics. Protonation State. Microstate pKa. Tautomerism. Semiempirical Methods. PROPKA. Molecular Visualization.

# BACKGROUND AND MOTIVATION

Accurate determination of small-molecule protonation states is a fundamental pillar of modern cheminformatics and computer-aided drug design (CADD). In biological systems most organic molecules carry ionizable functional groups, so their net charge and electronic distribution depend directly on the pH of the microenvironment (Berg et al., 2015). A common and risky practice in virtual screening is to use ligands in arbitrary or purely neutral ionization states, which can lead to spurious predictions of binding affinity and molecular behavior.

Electrostatic interactions are dominant components of the binding free energy between proteins and ligands. As shown by Kitchen et al. (2004), charge complementarity within the active site is essential for molecular recognition. If a ligand's protonation state is assigned incorrectly, the model will miss critical hydrogen bonds and ion–dipole interactions, and the docking results will lack biological validity (Sousa et al., 2013).

Polyfunctional molecules add a further difficulty: micro-pKa values. A micro-pKa describes the ionization of one site in a defined protonation and tautomeric context. The experimentally observed macroscopic pKa results from the combination of all such microscopic equilibria. Two consequences follow:

- **Equilibria are coupled.** Tautomerism and acid–base equilibria are not independent. Two tautomers of a neutral molecule usually share the same conjugate ions, so their ratio is fixed by the difference between the corresponding micro-pKa values.
- **The environment shifts pKa.** Desolvation and electrostatic interactions in a binding site can displace a ligand's pKa by several units relative to water, so the dominant species in solution is not necessarily the bound one.

Machine learning, specifically GNNs, has substantially improved micro-pKa prediction. pkasolver (Mayr et al., 2022) predicts the pKa of a single protonation step with high accuracy, after fine-tuning on the experimental set compiled by Baltruschat and Czodrowski (2020). The first version of Rictusempra exposed pkasolver and Dimorphite-DL (Ropp et al., 2019) through a Streamlit web interface. In that version, microspecies distributions were obtained by chaining Henderson–Hasselbalch equations along pkasolver's single sequential deprotonation path. That procedure produces exact results for monoprotic molecules. For polyprotic and tautomeric molecules, however, it fixes one path through a network of states that are in fact in simultaneous equilibrium. Predictions for states the GNN has never seen (for example zwitterions or highly charged species) are then propagated without any consistency check, and tautomers are handled separately from pKa.

Rictusempra 2 was developed to remove these limitations while keeping the tool accessible:

- **Thermodynamic model.** Macroscopic behavior is derived from a full microstate network with cycle closure.
- **Physics-based layer.** The GNN is complemented by a fast semiempirical estimate, GFN2-xTB with ALPB implicit water (Bannwarth et al., 2019; Ehlert et al., 2021), calibrated on experimental data.
- **Protein context.** Protonation can be computed inside a protein binding site, using PROPKA 3 (Olsson et al., 2011).
- **Standalone desktop GUI.** All analyses are interactive and linked, and the application runs offline without a server.

# METHODOLOGY AND IMPLEMENTATION

# 2.1 Architecture and Technology

Rictusempra 2 is a Python 3.12 desktop application. Its main technical components are:

- **Interface:** Qt 6 through PySide6 (The Qt Company, 2025). Interactive plots use pyqtgraph, and the 3D view embeds 3Dmol.js (Rego & Koes, 2015) in QtWebEngine with all scripts bundled locally, so no network connection is required.
- **Cheminformatics:** RDKit (Landrum, 2013) handles parsing, standardization, tautomer enumeration, depiction and 3D embedding.
- **Machine learning:** the pkasolver model ensemble runs on PyTorch and PyTorch Geometric (Paszke et al., 2019; Fey & Lenssen, 2019).
- **Semiempirical calculations:** the GFN2-xTB program is called as an external binary.
- **Protein tools:** PROPKA 3.5 and pdb2pqr (Jurrus et al., 2018) are used as libraries.

Heavy calculations run in a worker thread so that the interface remains responsive. Semiempirical energies are cached in a local SQLite database, keyed by the canonical microstate and the calculation settings. The same engine is exposed through a command-line interface (`predict`, `batch` and `pocket` subcommands) for scripted workflows. A PyInstaller specification produces a self-contained Windows distribution that includes the xTB binary and the GNN weights.

The workflow is summarized in Figure 1.

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig1_workflow.png){width="6.5in"}

**Figure 1**. Rictusempra 2 workflow.

1. A molecule (or a batch, or a protein–ligand complex) is standardized.
2. Its titratable sites and prototropic tautomers define a microstate network.
3. Each protonation edge receives independent estimates from the pkasolver GNN and from the calibrated GFN2-xTB/ALPB water cycle.
4. Optionally, site-specific shifts from the protein environment are added.
5. All evidence is reconciled by a coupled-site free-energy model.
6. The model yields pH-dependent populations and derived properties over pH 0–14.

# 2.2 Input Data Processing and Structure Preparation

Molecules can be entered as SMILES (Weininger, 1988), retrieved from PubChem by Compound Identifier (CID; Kim et al., 2016), or read from SDF/MOL/SMI files. Multi-record files and CSV tables are processed in batch mode. RDKit sanitizes each structure, keeps the largest fragment and neutralizes it (Landrum, 2013). Three-dimensional conformers are generated with ETKDG and optimized with MMFF94. For protein-context calculations the user provides a complex in PDB format and selects the ligand (HETATM residue) or supplies a docked pose. Bond orders of the bound ligand are assigned from a template SMILES, so the pose is mapped atom by atom onto the parent molecule.

# 2.3 Microstate Network and Coupled Tautomerism

Titratable sites are perceived by an ordered library of SMARTS patterns (about thirty acid and base classes). Each class carries an empirical prior pKa, for example carboxylic acids, phenols, imidazoles and aliphatic amines. These priors serve only as weak regularizers and to discard sites that cannot titrate between pH −4 and 18. Prototropic tautomers of the neutral parent are enumerated with RDKit. Tautomers that alter hydrogen counts on carbon (keto–enol, enamine–imine) or destroy aromatic rings are discarded by default; keto–enol tautomerism can be enabled explicitly.

Each microstate is identified by a resonance-invariant key: the heavy-atom connectivity, the number of hydrogens on each atom, and the net charge. As a result, two resonance forms of the same species collapse into one node. Different tautomers then automatically share their common conjugate acids and bases. This is the property that couples tautomerism to acid–base equilibria. For two tautomers A and B with a common anion,

pK~T~ = log([B]/[A]) = pKa(A) − pKa(B).

Two types of edges connect the nodes:

- **Protonation edges** link microstates that differ by one proton at one site.
- **Tautomer edges** link microstates with the same composition and charge.

For histidine, the network contains 16 microstates connected by 32 edges, spanning four sites and two imidazole tautomers (Figure 3A).

# 2.4 Machine-Learning Estimates on Every Edge

The original pkasolver workflow evaluates only one sequential deprotonation path. In Rictusempra 2, the 25-model pkasolver ensemble (Mayr et al., 2022) is evaluated on every protonation edge of the network in one batched pass. Each edge receives the ensemble mean as its estimate. Its uncertainty combines the ensemble standard deviation and the class-specific residual error measured on external data (Section 2.6).

Because the GNN was trained on drug-like molecules and mostly on populated protonation states, its estimates for rarely populated states (for example edges between doubly charged microstates) are less reliable. Rictusempra 2 therefore reweights these estimates self-consistently. After each solution of the model (Section 2.6), the relevance of every edge is computed: the highest population that both of its end states reach together at any pH. The uncertainty of GNN estimates on edges far from the populated path is then inflated by up to a factor of six. Four such iterations are performed.

# 2.5 Semiempirical Water Cycle

As an independent, physics-based estimate, each microstate can be optimized at the GFN2-xTB level with the ALPB implicit water model (Bannwarth et al., 2019; Ehlert et al., 2021). For each microstate, eight ETKDG/MMFF conformers are generated and ranked, and the lowest is reoptimized with xTB. The proton is transferred to or from explicit water species computed at the same level of theory, which avoids the poorly described absolute solvation free energy of the proton:

- **Cationic acids:** BH⁺ + H₂O → B + H₃O⁺, so that pKa~raw~ = ΔE/(RT ln 10) − log[H₂O].
- **Neutral or anionic acids:** HA + OH⁻ → A⁻ + H₂O, so that pKa~raw~ = ΔE/(RT ln 10) + 14 + log[H₂O].

Tautomer edges receive ΔE/(RT ln 10) with an uncertainty of 1.6 log units.

Raw values carry systematic, class-dependent errors. They were therefore calibrated with a linear model pKa = a·pKa~raw~ + b for each combination of site class and reference ion (H₃O⁺ or OH⁻). The calibration used 2,560 experimental pairs, sampled up to 160 per class, from the pkasolver training set (Baltruschat & Czodrowski, 2020; Mayr et al., 2022), covering 5,835 unique microstates. The fit used Huber regression with shrinkage of class parameters toward the global fit. The five-fold cross-validated root-mean-square error (RMSE) of each class, between 0.6 and 2.2 log units, is used as the uncertainty of the corresponding estimate.

# 2.6 Coupled-Site Thermodynamic Model

Independent edge estimates generally violate thermodynamic cycle closure: the sum of pKa values around a closed path of the network should be zero. Rictusempra 2 therefore does not use these estimates directly. Instead, it fits the free energy of every microstate (in pKa units) with a coupled-site model:

g(t, **b**) = G~t~ + Σ~k~ μ~tk~ b~k~ + Σ~k<l~ W~tkl~ b~k~ b~l~

where:

- t is the tautomer;
- b~k~ ∈ {0,1} indicates whether site k is ionized;
- μ~tk~ is the intrinsic pKa of site k;
- W~tkl~ is the interaction between sites k and l;
- G~t~ is the tautomer offset.

The parameters are obtained by weighted least squares against all edge estimates. Weak physical priors regularize the fit:

- μ is centred on the class prior pKa (σ = 6 log units), with a tighter prior for non-activated imidazole and benzimidazole N–H acids, which are poorly represented in the training data;
- W follows a screened Coulomb term, κ·q~k~q~l~/d~kl~, with d~kl~ the topological distance (σ = 1, or σ = 4 for sites within two bonds);
- G~t~ is centred on zero (σ = 6).

Cycle closure is guaranteed by construction. The weighted residual of the edge estimates is reported to the user as an "inconsistency" diagnostic.

Microstate populations at a given pH follow from

P~i~(pH) ∝ 10^−(g~i~\ +\ (N~i~\ −\ N~ref~)\ pH)^,

where N~i~ is the number of titratable protons in microstate i. Macroscopic pKa values are obtained between successive proton-count levels with a log-sum-exp over the microstates of each level. Uncertainty is propagated by Monte Carlo sampling (300 samples) of all edge estimates through the linear fit. This yields 5–95% bands for every population curve and a standard deviation for every macroscopic pKa.

Further quantities are derived from the same populations:

- coupled site-protonation curves;
- tautomer fractions;
- net-charge fractions and mean charge;
- the isoelectric point;
- logD = logP + log~10~ f~neutral~, with logP from the Crippen method.

# 2.7 Protein Environment

When a protein–ligand complex is supplied, Rictusempra 2 first solves the equilibrium in water. It then estimates a pKa shift for every ligand site:

- **PROPKA groups.** PROPKA 3.5 (Olsson et al., 2011) is run on the complex. Its ligand group shifts, relative to PROPKA's model values, are used when PROPKA recognizes the group.
- **Other sites.** For all other sites, a PROPKA-like empirical model sums three contributions:
  - desolvation, proportional to the burial of the site (estimated from the number of protein heavy atoms within 15 Å);
  - Coulomb interactions with titratable residues, weighted by their fractional charges at the chosen pH (from PROPKA residue pKa values), with a dielectric constant that decreases with burial;
  - hydrogen-bond terms for donors and acceptors within 3.2 Å.

The shifts are added to all edges of the corresponding site, and the full network is solved again. Shifts on edges therefore propagate consistently through coupled sites and tautomers. The receptor itself can be protonated at the same pH with pdb2pqr (AMBER naming, PROPKA titration; Jurrus et al., 2018), and the protonated complex can be exported in PDB format for docking or molecular dynamics.

# 2.8 Interface and Features

The main window (Figure 2) combines four areas:

- **Input and methods panel:** SMILES, name, PubChem CID, file input, choice of methods and the optional protein context.
- **pH control bar:** a slider, a numeric field and physiological presets (stomach 1.5, lysosome 4.8, cytosol 7.2, plasma 7.4, intestine 8.0).
- **Summary card:** the major (or selected) microspecies with per-site protonation percentages, its population, mean charge, isoelectric point and logD, and the macroscopic pKa values with uncertainties.
- **Tabbed analysis area.**

A single pH line is shared by all plots. Dragging it on any plot updates every view, including the 2D structure, the network, the 3D model and the tables. Hovering a curve shows the corresponding microstate, and clicking selects it throughout the interface.

The analysis tabs are:

1. **Microspecies:** population curves with uncertainty bands, as lines or stacked areas.
2. **Charge and pI:** net-charge fractions, mean charge and isoelectric point.
3. **Sites:** coupled per-site protonation curves compared with Henderson–Hasselbalch curves at the apparent pKa, plus a table of apparent and intrinsic pKa values.
4. **Tautomers:** tautomer fractions as a function of pH.
5. **Network:** the microstate graph, with node area proportional to population at the current pH (Figure 3A).
6. **Table:** all microstates, with structures, charges, populations and free energies.
7. **3D:** the selected microstate in solution or in the binding pocket.
8. **logD:** the pH profile of logD.
9. **Protein:** the decomposition of site shifts and the nearby PROPKA residues.
10. **Batch:** a table of results for multiple molecules.

The following can be exported:

- SDF files of all microstates above a population threshold, with populations and free energies stored as SD properties;
- CSV pH sweeps;
- plots as PNG or SVG;
- the protonated protein–ligand complex.

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig2_gui_histidine.png){width="6.6in"}

**Figure 2**. Rictusempra 2 main window for DL-histidine (PubChem CID 773) at pH 7.40, computed with the GNN and the GFN2-xTB layer.

- **Left:** input and method panel.
- **Centre:** major microspecies, the zwitterion with the Nτ–H imidazole tautomer, annotated with per-site protonation percentages, followed by its population, mean charge, isoelectric point, logD and the macroscopic pKa values (± standard deviation).
- **Right:** microspecies population curves over pH 0–14. The shaded band is the Monte Carlo 5–95% interval of the selected species. Dotted vertical lines mark the macroscopic pKa values, and the red dashed line is the draggable pH cursor shared by all views.

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig3_network_sites_histidine.png){width="6.6in"}

**Figure 3**. Microstate-level view of histidine.

- **(A) Microstate network.** Columns correspond to the number of protons removed from the fully protonated state. Node area is proportional to the population at pH 7.40. Edge labels are the fitted micro-pKa values, which are thermodynamically consistent by construction.
- **(B) Coupled site protonation curves.** Solid lines are the curves derived from the network. Dashed lines are Henderson–Hasselbalch curves at the same apparent pKa. The table below lists the apparent and intrinsic (μ) pKa of each site. Deviations between the solid and dashed curves reveal site–site coupling.

# 2.9 Benchmark Protocol

Two independent benchmarks were used.

- **Micro-pKa benchmark.** Single-edge micro-pKa predictions were evaluated on the two external sets distributed with pkasolver (Novartis, n = 280, and AvLiLuMoVe, n = 123; Baltruschat & Czodrowski, 2020; Mayr et al., 2022). Neither set was used for calibration, and 397 pairs could be processed.
- **Macroscopic pKa benchmark.** Macroscopic pKa values were evaluated on molecules from the IUPAC Digitized pKa Dataset, version 2.4, high-confidence subset ([IUPAC, 2023]{.mark}). Selection criteria:
  - assessment "Reliable" or "Approximate";
  - 20–30 °C, without cosolvent;
  - 5–45 heavy atoms, containing only C, H, N, O, S, P and halogens;
  - experimental values between 0 and 14.

  Molecules present in any pkasolver training or test set were excluded, by comparison of InChIKey connectivity blocks. From the 4,134 eligible molecules, 300 were drawn at random, half of them polyprotic (468 experimental values in total). Predicted and experimental values were paired by optimal (Hungarian) assignment. Predicted transitions in 0–14 without an experimental counterpart were counted separately as "unmatched".

Three methods were compared:

1. the pkasolver sequential algorithm used by Rictusempra v1;
2. the Rictusempra 2 network with GNN estimates only;
3. the network with GNN and calibrated xTB estimates, computed for the first 80 polyprotic molecules (167 experimental values) because of computational cost.

# VALIDATION AND BENCHMARKING

# 3.1 Micro-pKa: GNN, Semiempirical and Consensus Estimates

On the external micro-pKa sets, the GNN alone reached an MAE of 0.72 log units (RMSE 0.97, R² = 0.84). The calibrated GFN2-xTB water cycle reached 0.81 (RMSE 1.03, R² = 0.82), close to the GNN despite being an essentially physics-based estimate with only two parameters per class (Table 1, Figure 4). The two estimates are largely independent. Their inverse-variance consensus, which is what the network model uses, reduced the error to 0.66 (RMSE 0.85, R² = 0.88). This is lower than Marvin on the same pairs (0.76; RMSE 1.08). The gain was largest on the more diverse Novartis set (MAE 0.82 → 0.71).

**Table 1**. Micro-pKa benchmark on the external sets (not used for training or calibration). MAE and RMSE are in log units.

| Method | Novartis (n = 274) MAE / RMSE | AvLiLuMoVe (n = 123) MAE / RMSE | Combined (n = 397) MAE / RMSE / R² | \|error\| < 1 |
|---|---|---|---|---|
| pkasolver GNN | 0.82 / 1.06 | 0.51 / 0.74 | 0.72 / 0.97 / 0.84 | 73% |
| GFN2-xTB/ALPB, calibrated | 0.81 / 1.02 | 0.83 / 1.05 | 0.81 / 1.03 / 0.82 | 68% |
| **Consensus (GNN + xTB)** | **0.71 / 0.91** | 0.54 / 0.72 | **0.66 / 0.85 / 0.88** | **75%** |
| Marvin (reference) | 0.84 / 1.16 | 0.57 / 0.87 | 0.76 / 1.08 / 0.80 | 75% |

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig4_micro_pka_benchmark.png){width="6.6in"}

**Figure 4**. Predicted versus experimental micro-pKa values on the external sets (n = 397). From left to right: pkasolver GNN, calibrated GFN2-xTB/ALPB water cycle, and their inverse-variance consensus. The grey band marks ±1 log unit.

# 3.2 Macroscopic pKa on Unseen Molecules

Table 2 and Figure 5 summarize the IUPAC benchmark.

- **Polyprotic molecules.** The network model reduced the MAE of the original sequential algorithm from 1.27 to 1.18 with the GNN alone. With the semiempirical layer the MAE fell to 1.02 and the RMSE from 1.83 to 1.53, with 89% of values within two log units.
- **Monoprotic molecules.** Both approaches performed similarly (MAE 0.84 vs 0.87). The small loss reflects the regularizing priors and the fact that the network occasionally identifies additional weak sites.
- **Unmatched transitions.** The number of predicted transitions in pH 0–14 without an experimental partner fell from 393 to 289 with the network, and from 90 to 42 on the subset computed with xTB.

Unmatched predictions should be interpreted with care. The IUPAC compilation often reports only the values measured in a given study, so not every unmatched prediction is an error. However, the decrease shows that the network does not generate the artefactual intermediate transitions that the sequential path produces for zwitterionic and polyfunctional molecules.

**Table 2**. Macroscopic pKa on 300 IUPAC molecules absent from the training data (468 experimental values). Cells give MAE / RMSE in log units, followed by the number of unmatched predicted transitions in pH 0–14.

| Subset | v1: pkasolver sequential | v2: network, GNN | v2: network, GNN + xTB |
|---|---|---|---|
| All (468 values) | 1.12 / 1.74; 393 | 1.08 / 1.72; 289 | — |
| Monoprotic (150) | 0.84 / 1.28; 236 | 0.87 / 1.38; 173 | — |
| Polyprotic (318) | 1.27 / 1.92; 157 | 1.18 / 1.86; 116 | — |
| xTB subset, polyprotic (167) | 1.23 / 1.83; 90 | 1.08 / 1.74; 61 | **1.02 / 1.53; 42** |

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig5_iupac_benchmark.png){width="6.6in"}

**Figure 5**. Macroscopic pKa benchmark on IUPAC molecules not used in training.

- **Left:** MAE of matched pKa values.
- **Right:** unmatched predicted transitions in pH 0–14 per molecule.

The GNN + xTB variant was computed only for the polyprotic subset (see Section 2.9).

# 3.3 Drug Benchmark of the First Version

The three reference drugs of the first version were recomputed (Table 3). For these monoprotic molecules, the network reduces exactly to a single Henderson–Hasselbalch transition and reproduces the v1 values (MAE 0.09 log units with the GNN, compared with 0.22 for MarvinSketch and 0.56 for Rowan; Wagen & Wagen, 2024). Adding the xTB layer changes the individual values by 0.1–0.2 units (MAE 0.14) and reduces their standard deviation. This illustrates that, for well-represented monoprotic chemistry, the GNN alone is already accurate. The benefit of the semiempirical layer appears for polyprotic molecules and for chemistry outside the training domain (Section 3.2).

**Table 3**. Drug benchmark: experimental and predicted macroscopic pKa values. Rowan and Marvin values are those reported for the first version (target pH 7.40 for Rictusempra; pH 7.0–8.0 for Rowan; default settings for MarvinSketch).

| Molecule | Profile | Exp. | v1 | v2 GNN (±s.d.) | v2 GNN + xTB (±s.d.) | Rowan | Marvin |
|---|---|---|---|---|---|---|---|
| Ibuprofen | Acidic | 4.91 | 4.82 | 4.81 ± 0.75 | 4.68 ± 0.50 | 4.25 | 4.85 |
| Ketamine | Weak base | 7.50 | 7.41 | 7.46 ± 0.83 | 7.65 ± 0.65 | 8.27 | 7.16 |
| Propranolol | Basic | 9.42 | 9.54 | 9.55 ± 0.77 | 9.39 ± 0.62 | 9.17 | 9.67 |
| **MAE** | | | **0.10** | **0.09** | **0.14** | **0.56** | **0.22** |

# 3.4 Polyprotic and Tautomeric Reference Cases

**Histidine.** Experimental values: [1.8 (carboxyl) in water (Berg et al., 2015)]{.mark}; 6.05 (imidazolium) and 9.16 (ammonium) in the IUPAC dataset at 25 °C; [the imidazole N–H acid at ≈14]{.mark}.

- **v1 (sequential path):** five transitions (3.4, 4.6, 6.7, 8.1, 9.7). This sequence cannot be mapped onto the chemistry of the molecule.
- **v2, GNN only:** 3.7, 6.3, 8.4 and 15.0.
- **v2, with xTB:** 3.5, 5.1, 9.5 and 13.6.

In both v2 variants the predicted major species at pH 7.4 is the zwitterion. With the xTB layer it carries the Nτ–H (Nε2–H) imidazole tautomer, which is the tautomer known to predominate in water.

**Imidazole.** v2 gives 7.2 (GNN) or 6.7 (GNN + xTB), against 6.95 in the IUPAC dataset.

**Glycine.** The carboxyl pKa is overestimated (3.6–3.7 vs 2.35 in the IUPAC dataset). The GNN does not fully capture the effect of the α-ammonium group on the carboxylic acid; Section 5 discusses this limitation.

# EDUCATIONAL AND MEDICAL RELEVANCE

# 4.1 Educational Use

In biochemistry and medicinal chemistry courses, Rictusempra 2 turns abstract acid–base concepts into linked, manipulable visual models. Students usually compute ionization ratios with the Henderson–Hasselbalch equation but struggle to see how these ratios relate to structure (Berg et al., 2015). By dragging a single pH cursor, they can watch:

- the microspecies curves change;
- the protonation percentages on the 2D structure change;
- the size of the nodes in the microstate network change.

The Sites tab places coupled site curves next to ideal Henderson–Hasselbalch curves. This makes visible why the apparent pKa of a site in a polyprotic molecule differs from its intrinsic value, and why macroscopic pKa values are not site properties. The microstate network gives an intuitive representation of thermodynamic cycles, of zwitterion–neutral tautomerism and of the isoelectric point.

# 4.2 Medical and Research Applications

For researchers, Rictusempra 2 streamlines ligand preparation, which is often a bottleneck in computational drug discovery.

- **Pharmacokinetics.** The dominant charge state at physiological pH is a primary determinant of membrane permeation and distribution (Sousa et al., 2013). The pH-dependent logD profile and the charge-state fractions summarize this information directly.
- **Docking and molecular dynamics.** The SDF export provides every microstate above a chosen population threshold, with its population as an SD property, so that minor but relevant species (for example the second most populated microstate of a zwitterion) can be docked or simulated alongside the major one.
- **Binding sites.** The protein mode identifies sites whose protonation is expected to change upon binding and exports a consistently protonated complex. This is a prerequisite for meaningful docking scores and molecular dynamics simulations (Kitchen et al., 2004).
- **Compound libraries.** Batch mode and the command-line interface apply the same procedure to libraries of compounds.

# 4.3 Case Study: Ciprofloxacin in Water

Ciprofloxacin (PubChem CID 2764) is a fluoroquinolone with a carboxylic acid and a secondary piperazine amine. Its permeation through bacterial porins depends strongly on its charge state (Acharya et al., 2024). [Experimental macroscopic pKa values are ≈6.1 (carboxyl) and ≈8.7 (piperazine)]{.mark}.

In the first version, the sequential approach predicted a single transition at 7.45. The near-even split between zwitterion (46.9%) and anion (42.2%) at pH 7.40 was therefore attributed to one equilibrium.

With the GNN and xTB layers, Rictusempra 2 resolves the two transitions at 5.90 ± 0.63 and 7.79 ± 0.68 (Figure 6). At pH 7.40:

- the zwitterion (carboxylate/piperazinium) is the major microspecies (69%);
- the anion represents 28%;
- the cation represents 2%.

The predicted isoelectric point is 6.84. Uncharged neutral microspecies contribute little at pH 7.40 according to the model. The model also predicts a weakly basic transition at 2.2, protonation of the aryl-substituted piperazine nitrogen in the dication. This value is likely overestimated and has no clear experimental counterpart.

The charge-state plot shows a near-neutral net-charge window around pH 6–8, where the mean charge crosses zero. Exporting the zwitterion and the anion together, each with its population, provides an electrostatically realistic starting point for simulations of porin translocation.

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig6_ciprofloxacin.png){width="6.6in"}

**Figure 6**. Ciprofloxacin in water, computed with the GNN + GFN2-xTB layers.

- **(A) Microspecies populations over pH 0–14.** Transitions are at 2.21, 5.90 and 7.79. The shaded band is the 5–95% interval of the zwitterion (M6).
- **(B) Net-charge fractions and mean charge** (right axis). The isoelectric point is 6.84, and the pH cursor is at 7.40.

# 4.4 Case Study: 4-Hydroxytamoxifen in the Estrogen Receptor α Pocket

To illustrate the protein mode, we used the crystal structure of the estrogen receptor α ligand-binding domain in complex with 4-hydroxytamoxifen (PDB 3ERT, ligand OHT A600, waters removed; Shiau et al., 1998). In water, Rictusempra 2 predicts macroscopic pKa values of 9.22 and 10.19 for the dimethylaminoethyl amine and the phenol.

Inside the pocket the two sites behave differently (Figure 7, Table 4):

- **Phenol.** It is deeply buried (burial 0.78). It is hydrogen-bonded to Glu353 (2.6 Å) and close to Arg394 (4.1 Å). The empirical model assigns it a shift of +1.87, dominated by desolvation of the phenolate (+1.56) and by the Coulomb repulsion from Glu353, whose own PROPKA pKa rises to 5.69 in the complex.
- **Amine.** It is solvent-exposed at the mouth of the pocket and recognized by PROPKA, which gives a negligible shift (+0.03).

The macroscopic pKa values in the pocket become 9.37 and 11.67. At pH 7.4 the cationic, phenol-protonated species therefore represents 98.9% of the bound ligand. This is the expected binding mode, with a neutral phenol donating a hydrogen bond to Glu353. The complex can be exported with the receptor protonated by pdb2pqr/PROPKA at the same pH.

![](C:/Users/Administrador/Desktop/RICTUSEMPRA/rictusempra_app/reports/fig/manuscript/Fig7_tamoxifen_ERalpha.png){width="6.6in"}

**Figure 7**. 4-Hydroxytamoxifen bound to estrogen receptor α (PDB 3ERT) at pH 7.40.

- **(A) Interactive 3D view.** The major microspecies in the pocket (green carbons) is shown with the residues within 4.5 Å as labelled sticks.
- **(B) Coupled site protonation curves in the pocket.** The phenol remains protonated up to pH ≈ 11.

**Table 4**. Site pKa shifts of 4-hydroxytamoxifen in the estrogen receptor α pocket (PDB 3ERT). Contributions are in pKa units.

| Site | Source | Burial | Desolvation | Coulomb | H-bond | ΔpKa |
|---|---|---|---|---|---|---|
| Phenol O–H | Empirical | 0.78 | +1.56 | +0.55 | −0.23 | **+1.87** |
| Aliphatic amine | PROPKA | 0.28 | −0.55\* | +2.24\* | 0.00\* | **+0.03** |

\* Empirical decomposition shown for comparison; the PROPKA value is used.

# LIMITATIONS

- **Out-of-domain GNN errors.** The pkasolver GNN was trained on single protonation steps of drug-like molecules. Its estimates for unusual microstates remain the main source of error, even after reweighting. Carboxylic acids adjacent to ammonium groups (as in amino acids) are systematically overestimated by about one unit. Strongly coupled sites in small rings require the class-specific priors described above.
- **xTB calibration.** The semiempirical layer depends on the calibration. Classes with few training examples (for example pyrazole N–H and exocyclic imines) fall back to a generic calibration with larger uncertainty.
- **Tautomer free energies.** Tautomer free energies from implicit-solvent xTB are approximate. For 2-hydroxypyridine, for example, the model favours the hydroxy form, whereas the pyridone dominates in water.
- **Protein shifts.** Protein-environment shifts come from empirical models, PROPKA-like in spirit. They are intended for ranking sites and preparing structures, not as quantitative free-energy predictions, especially for buried sites strongly coupled to protein residues. A single pose is assumed, without protein relaxation.
- **Computational cost.** The semiempirical layer adds seconds to minutes per molecule, depending on the number of microstates, so it is optional.
- **Dimorphite-DL.** The rule-based Dimorphite-DL enumeration offered as the "Standard" method in the first version is not part of the desktop application. It remains available in the web version.

# CONCLUSION

Rictusempra 2 replaces the sequential, Henderson–Hasselbalch-chained treatment of protonation of its first version with a thermodynamically consistent microstate network. In this network, tautomerism and acid–base equilibria are solved together over pH 0–14.

- **Prediction.** Combining a graph neural network with a calibrated semiempirical water cycle improved micro-pKa accuracy on external data beyond either method alone and beyond a commercial reference. On unseen polyprotic molecules, it reduced both macroscopic pKa errors and spurious transitions.
- **Protein context.** The protein mode extends protonation-state assignment from solution to the binding site.
- **Interface.** A standalone desktop interface with linked views and explicit uncertainty bands makes these analyses accessible for research and teaching.

The calibration data, benchmark scripts and reports are distributed with the source code, so the results can be reproduced and the models retrained as new data become available.

# AVAILABILITY

The source code of Rictusempra is available on GitHub at https://github.com/evomol-lab/rictusempra. [Version 2 (desktop application, command-line interface, calibration and benchmark scripts) will be released in the same repository, together with a self-contained Windows distribution.]{.mark} The first version remains available at https://rictusempra.streamlit.app/.

Licensing:

- Rictusempra is distributed under the MIT license.
- The bundled third-party components keep their own licenses: GFN2-xTB (LGPL-3.0), PROPKA (LGPL-2.1), pdb2pqr (BSD), 3Dmol.js (BSD), RDKit (BSD), Qt for Python (LGPL-3.0), PyTorch (BSD-style) and pkasolver (MIT).

# REFERENCES

Acharya, A., Behera, P. K., & Kleinekathöfer, U. (2024). Molecular mechanism of ciprofloxacin translocation through the major diffusion channels of the ESKAPE pathogens *Klebsiella pneumoniae* and *Enterobacter cloacae*. *The Journal of Physical Chemistry B*, *128*(35), 8376–8387. https://doi.org/10.1021/acs.jpcb.4c03327

Baltruschat, M., & Czodrowski, P. (2020). Machine learning meets pKa. *F1000Research*, *9*, 113. https://doi.org/10.12688/f1000research.22090.2

Bannwarth, C., Ehlert, S., & Grimme, S. (2019). GFN2-xTB—An accurate and broadly parametrized self-consistent tight-binding quantum chemical method with multipole electrostatics and density-dependent dispersion contributions. *Journal of Chemical Theory and Computation*, *15*(3), 1652–1671. https://doi.org/10.1021/acs.jctc.8b01176

Berg, J. M., Tymoczko, J. L., & Stryer, L. (2015). *Biochemistry* (8th ed.). W. H. Freeman and Company.

Certara. (2024). *MarvinSketch* (Version 5.2) [Computer software]. https://marvinsketch.software.informer.com/

Ehlert, S., Stahn, M., Spicher, S., & Grimme, S. (2021). Robust and efficient implicit solvation model for fast semiempirical methods. *Journal of Chemical Theory and Computation*, *17*(7), 4250–4261. https://doi.org/10.1021/acs.jctc.1c00471

Fey, M., & Lenssen, J. E. (2019). *Fast graph representation learning with PyTorch Geometric*. arXiv. https://doi.org/10.48550/arXiv.1903.02428

[IUPAC. (2023). *IUPAC Digitized pKa Dataset* (Version 2.4) [Data set]. GitHub. https://github.com/IUPAC/Dissociation-Constants]{.mark}

Jurrus, E., Engel, D., Star, K., Monson, K., Brandi, J., Felberg, L. E., Brookes, D. H., Wilson, L., Chen, J., Liles, K., Chun, M., Li, P., Gohara, D. W., Dolinsky, T., Konecny, R., Koes, D. R., Nielsen, J. E., Head-Gordon, T., Geng, W., Krasny, R., Wei, G.-W., Holst, M. J., McCammon, J. A., & Baker, N. A. (2018). Improvements to the APBS biomolecular solvation software suite. *Protein Science*, *27*(1), 112–128. https://doi.org/10.1002/pro.3280

Kim, S., Thiessen, P. A., Bolton, E. E., Chen, J., Fu, G., Gindulyte, A., Han, L., He, J., He, S., Shoemaker, B. A., Wang, J., Yu, B., Zhang, J., & Bryant, S. H. (2016). PubChem Substance and Compound databases. *Nucleic Acids Research*, *44*(D1), D1202–D1213. https://doi.org/10.1093/nar/gkv951

Kitchen, D. B., Decornez, H., Furr, J. R., & Bajorath, J. (2004). Docking and scoring in virtual screening for drug discovery: Methods and applications. *Nature Reviews Drug Discovery*, *3*(11), 935–949. https://doi.org/10.1038/nrd1549

Landrum, G. (2013). *RDKit: Open-source cheminformatics* [Computer software]. http://www.rdkit.org

Mayr, F., Wieder, M., Wieder, O., & Langer, T. (2022). Improving small molecule pKa prediction using transfer learning with graph neural networks. *Frontiers in Chemistry*, *10*, 866585. https://doi.org/10.3389/fchem.2022.866585

National Center for Biotechnology Information. (2026a). *PubChem compound summary for CID 773, DL-histidine*. Retrieved May 20, 2026, from https://pubchem.ncbi.nlm.nih.gov/compound/DL-histidine

National Center for Biotechnology Information. (2026b). *PubChem compound summary for CID 2764, Ciprofloxacin*. Retrieved November 22, 2026, from https://pubchem.ncbi.nlm.nih.gov/compound/Ciprofloxacin

National Center for Biotechnology Information. (2026c). *PubChem compound summary for CID 3672, Ibuprofen, (+-)-*. Retrieved May 20, 2026, from https://pubchem.ncbi.nlm.nih.gov/compound/Ibuprofen

National Center for Biotechnology Information. (2026d). *PubChem compound summary for CID 3821, Ketamine*. Retrieved June 9, 2026, from https://pubchem.ncbi.nlm.nih.gov/compound/Ketamine

National Center for Biotechnology Information. (2026e). *PubChem compound summary for CID 4946, Propranolol*. Retrieved May 20, 2026, from https://pubchem.ncbi.nlm.nih.gov/compound/Propranolol

O'Boyle, N. M., Banck, M., James, C. A., Morley, C., Vandermeersch, T., & Hutchison, G. R. (2011). Open Babel: An open chemical toolbox. *Journal of Cheminformatics*, *3*, Article 33. https://doi.org/10.1186/1758-2946-3-33

Olsson, M. H. M., Søndergaard, C. R., Rostkowski, M., & Jensen, J. H. (2011). PROPKA3: Consistent treatment of internal and surface residues in empirical pKa predictions. *Journal of Chemical Theory and Computation*, *7*(2), 525–537. https://doi.org/10.1021/ct100578z

Paszke, A., Gross, S., Massa, F., Lerer, A., Bradbury, J., Chanan, G., Killeen, T., Lin, Z., Gimelshein, N., Antiga, L., Desmaison, A., Köpf, A., Yang, E., DeVito, Z., Raison, M., Tejani, A., Chilamkurthy, S., Steiner, B., Fang, L., . . . Chintala, S. (2019). PyTorch: An imperative style, high-performance deep learning library. *Advances in Neural Information Processing Systems*, *32*, 8024–8035.

Rego, N., & Koes, D. (2015). 3Dmol.js: Molecular visualization with WebGL. *Bioinformatics*, *31*(8), 1322–1324. https://doi.org/10.1093/bioinformatics/btu829

Ropp, P. J., Kaminsky, J. C., Yablonski, S., & Durrant, J. D. (2019). Dimorphite-DL: An open-source program for enumerating the ionization states of drug-like small molecules. *Journal of Cheminformatics*, *11*(1), Article 14. https://doi.org/10.1186/s13321-019-0336-9

Rowan Scientific. (n.d.). *Rowan*. Retrieved May 24, 2026, from https://www.rowansci.com

Shiau, A. K., Barstad, D., Loria, P. M., Cheng, L., Kushner, P. J., Agard, D. A., & Greene, G. L. (1998). The structural basis of estrogen receptor/coactivator recognition and the antagonism of this interaction by tamoxifen. *Cell*, *95*(7), 927–937. https://doi.org/10.1016/S0092-8674(00)81717-1

Sousa, S. F., Ribeiro, A. J., Coimbra, J. T., Fernandes, P. A., & Ramos, M. J. (2013). Protein-ligand docking in the new millennium—A retrospection of 10 years in the field. *Current Medicinal Chemistry*, *20*(18), 2296–2314. https://doi.org/10.2174/0929867311320180002

The Qt Company. (2025). *Qt for Python (PySide6)* [Computer software]. https://doc.qt.io/qtforpython-6/

Wagen, C., & Wagen, A. (2024). *Efficient and accurate pKa prediction enabled by pre-trained machine-learned interatomic potentials*. ChemRxiv. https://doi.org/10.26434/chemrxiv-2024-8489b

Weininger, D. (1988). SMILES, a chemical language and information system. 1. Introduction to methodology and encoding rules. *Journal of Chemical Information and Computer Sciences*, *28*(1), 31–36. https://doi.org/10.1021/ci00057a005

# FUNDING

This study was financed in part by the National Council for Scientific and Technological Development – CNPq (Grant nº 304208/2026-4 to E.G. Barbosa). A.H.D. Azevedo has a PIBIC scholarship from CNPq/UFRN. L.L.S. Fernandes received a scholarship from the Coordenação de Aperfeiçoamento de Pessoal de Nível Superior (CAPES) (Finance code: 001).

# ACKNOWLEDGMENTS

The authors are indebted to the High-Performance Computing Center (NPAD/UFRN) and the Multidisciplinary Bioinformatics Environment (BioME/UFRN) for providing computing resources.

# COMPETING INTERESTS

[The author(s) declare no competing interests.]{.mark}

# ARTIFICIAL INTELLIGENCE DISCLOSURE

[Claude (Anthropic) was used to develop and test the source code of version 2 (microstate network, semiempirical calibration, protein-environment module, graphical interface and benchmark scripts), to generate the figures from the application, and to draft the revised text of this manuscript. The authors reviewed all code, results and text and take full responsibility for them.]{.mark}
