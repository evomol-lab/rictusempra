# Rictusempra 2

**Microspecies, coupled tautomerism/pKa and protonation states of small molecules, in water or
inside a protein binding site**, with a web interface. Developed by the
[EvoMol-Lab](https://github.com/evomol-lab), BioME, UFRN, Brazil.

Every protomer × tautomer of the molecule is a node of one microstate network. The pkasolver graph
neural network (and, optionally, GFN2-xTB/ALPB water-cycle free energies) predicts every edge, and a
coupled-site thermodynamic model reconciles them. Results: microspecies populations vs. pH with
Monte Carlo uncertainty bands, macroscopic pKa, pI, charge, site protonation, tautomer ratios and
logD. In a protein pocket, PROPKA 3 plus an empirical desolvation / Coulomb / H-bond model shift
every site.

Source and documentation: <https://github.com/evomol-lab/rictusempra> (`rictusempra_app/`).

## Web interface

```
docker run --rm -p 5070:5070 evomol/rictusempra:2.0.0
```

Open <http://localhost:5070>. To keep the jobs (and the xTB energy cache) between runs, mount a folder:

```
docker run --rm -p 5070:5070 -v "$PWD/rictusempra_jobs":/opt/rictusempra/rictusempra_jobs evomol/rictusempra:2.0.0
```

Works the same with Podman (`podman run ... docker.io/evomol/rictusempra:2.0.0`).

## Command line

```
docker run --rm -v "$PWD":/data -w /data evomol/rictusempra:2.0.0 \
    python -m rictusempra predict "NCC(=O)O" --ph 7.4 --xtb --sdf out.sdf --csv sweep.csv
docker run --rm -v "$PWD":/data -w /data evomol/rictusempra:2.0.0 \
    python -m rictusempra batch ligands.smi --ph 7.4 --sdf protonated.sdf --min-pop 10
docker run --rm -v "$PWD":/data -w /data evomol/rictusempra:2.0.0 \
    python -m rictusempra pocket complex.pdb --ligand LIG:A:1 --smiles "<SMILES>" --pdb-out complex_H.pdb
```

## HPC (Apptainer)

```
apptainer build rictusempra.sif docker://evomol/rictusempra:2.0.0
mkdir -p rictusempra_jobs
apptainer run --bind rictusempra_jobs:/opt/rictusempra/rictusempra_jobs rictusempra.sif
```

## Settings

| Variable | Default in the image | Meaning |
|---|---|---|
| `RICTUSEMPRA_PORT` | `5070` | Port of the web interface. |
| `RICTUSEMPRA_JOBS_DIR` | `/opt/rictusempra/rictusempra_jobs` | Jobs (input, log, results) and the xTB cache. |
| `RICTUSEMPRA_JOB_RETENTION_DAYS` | `0` | Delete jobs older than this at start-up (0 keeps every job). |

Behind a reverse proxy under a path (e.g. `/rictusempra/`), send the path in the
`X-Forwarded-Prefix` header.

## Tags

* `2.0.0`, `latest`: first release of Rictusempra 2 (web interface). CPU only, linux/amd64.

## Licences

Rictusempra and pkasolver: MIT. Bundled GFN2-xTB 6.7.1: LGPL-3.0. PROPKA 3: LGPL-2.1.
PDB2PQR, RDKit, 3Dmol.js: BSD-3.
