# Haddadian Lab — TCR–pMHC Simulation & Analysis Toolkit

Molecular dynamics setup and trajectory-analysis tooling for a panel of **CD4<sup>+</sup> T-cell receptor (TCR)–peptide–MHC class II complexes** from a murine model.

![VMD](https://img.shields.io/badge/VMD-TCL%20scripts-1f77b4)
![NAMD](https://img.shields.io/badge/MD-NAMD%20%2F%20GaMD-2ca02c)
![Python](https://img.shields.io/badge/Python-3.11-3776ab)
![AmberTools](https://img.shields.io/badge/MM%2FGBSA-AmberTools-ff7f0e)
![Slurm](https://img.shields.io/badge/HPC-Slurm%20(Midway)-6a3d9a)

---

## Overview

This repository collects the simulation-setup and post-processing pipeline used to compare
conformational dynamics, interface behavior, and binding energetics across **11 CD4<sup>+</sup> TCR
clonotypes** engaging peptide–MHC II. Every script in this repository is written or adapted to
operate on that panel, indexed `06`–`16`.

### System conventions

All scripts assume a consistent five-chain TCR–pMHC architecture:

| Component | Chain | Segment ID | Role |
|-----------|:-----:|:----------:|------|
| MHC α      | `A` | `AP1` | Ligand side (pMHC) |
| MHC β      | `B` | `BP1` | Ligand side (pMHC) |
| TCR α      | `C` | `CP1` | Receptor side |
| TCR β      | `D` | `DP1` | Receptor side |
| Peptide    | `E` | `EP1` | Ligand side (pMHC) |

- **Receptor** = TCR α + β (`C`, `D`)
- **Ligand** = MHC α + β + peptide (`A`, `B`, `E`)
- TCR systems are referenced by zero-padded clonotype number (`06`, `07`, … `16`).

### Simulation protocol

| Stage | Engine | Description |
|-------|--------|-------------|
| Structure generation | AlphaFold 3 | Two seeds generated per TCR; the highest-confidence structure is carried forward |
| Minimization → equilibration | NAMD | Standard relaxation of the solvated complex |
| NPT equilibration | NAMD | Two sequential NPT stages |
| Production | GaMD | 200 ns Gaussian-accelerated MD, multiple independent trials per clonotype |

GaMD boost potentials are retained so that ensemble averages can be **reweighted** back to the
canonical ensemble during free-energy analysis.

---

## Repository structure

```
.
├── TCR_contact_analysis/   # Contact analysis: extraction, tables, maps, shared helpers
│   ├── CDR-pep_dis/        # CDR loop to peptide centre-of-geometry distances
│   └── trial_contact_combined/  # Contacts combined across trials (3 methodologies)
├── RMSD/                   # Chain-wise, domain, and interface RMSD, and its plotting
├── RMSF/                   # Per-residue Cα RMSF (full chain and interface), and its plotting
├── SASA/                   # Interface solvent-accessible surface area
├── Fit_Angle/              # TCR best-fit axis angle change by least-squares fitting
├── Rg/                     # Radius of gyration
├── FEL/                    # GaMD-reweighted 2D free energy landscapes
├── COLVARS/                # Colvars restraint definitions for biased simulations
│   └── convergence/        # GaMD boost potential and equilibration convergence
├── goldilocks/             # Interface-engagement (Goldilocks) analysis, numbered 01-03
├── dynetan/                # Dynamical network analysis (DyNetAn)
├── Rmd_scripts/            # R Markdown notebooks not yet filed under an analysis directory
└── MMGBSA_setup/           # GaMD-reweighted MM/GBSA workflow for Slurm
```

> `Rmd_scripts/` is a work in progress and is not yet documented script by script.

Directories with their own documentation: [`FEL/README.md`](FEL/README.md),
[`TCR_contact_analysis/README.md`](TCR_contact_analysis/README.md), and
[`MMGBSA_setup/MMGBSA_Free_Energy_Tutorial.md`](MMGBSA_setup/MMGBSA_Free_Energy_Tutorial.md).

---

## Analysis modules

### Contact analysis — `TCR_contact_analysis/`

Residue–residue contact occupancy across a trajectory. All four derived scripts follow the
mechanism and output format of `fResPair.tcl`, producing per-frame contacts, per-pair occupancies,
and per-residue contact totals.

| Script | Contact criterion |
|--------|-------------------|
| `fResPair.tcl` | Any atoms of the two selections as supplied *(original upstream script — not authored here)* |
| `fHeavyResPair.tcl` | Nearest heavy-atom residue pairs within a cutoff |
| `fPolarResPair.tcl` | N/O/S-to-N/O/S pairs within a cutoff (CHARMM/NAMD atom names) |
| `fhbondResPair.tcl` | Hydrogen bonds by distance **and** donor–H–acceptor angle |
| `fsaltbr.tcl` | Salt bridges within a cutoff (4.0 Å recommended) |

```tcl
source fHeavyResPair.tcl
fHeavyResPair "06_3_heavy" "(chain A or chain B)" "chain E" 4.5 0 5999
```

Outputs: `<prefix>_contact_all.dat`, `<prefix>_contact_AB.dat`, `<prefix>_contact_A.dat`,
`<prefix>_contact_B.dat`.

`CDR-pep_dis/run_cdr-p_dis.tcl` is a separate measurement in the same directory: centre-of-geometry
distances from each CDR loop to the peptide, for all 11 systems loaded in VMD in order `06`→`16`.
It writes six CSV files per clonotype, `<tcr>_TCR<a|b>_CDR<N>_peptide_COG_distance.csv`.

See
[`TCR_contact_analysis/README.md`](TCR_contact_analysis/README.md) for per-script arguments, the
atom sets used by each criterion, and known issues.

### RMSD — `RMSD/`

Scripts expect trajectories that are **already loaded, unwrapped, and backbone-aligned** in VMD,
in clonotype order `06`→`16`.

| Script | Scope |
|--------|-------|
| `run_rmsd_chain_wise.tcl` | Backbone RMSD per chain (`A`–`E`), no additional fitting |
| `run_rmsd_interface.tcl` | RMSD of the frame-0 interface (heavy atoms within 4.5 Å of the opposite partner) |
| `run_rmsd_domain.tcl` | Interface RMSD over fixed residue ranges — `wide` (Vα/Vβ sheets + MHC basin) or `sasa` (narrow contact patches / padded CDR sets) |

### RMSF — `RMSF/`

| Script | Scope |
|--------|-------|
| `run_rmsf_full_chain.tcl` | Per-residue Cα RMSF, reported separately for TCR α/β, MHC α/β, and peptide. Aligns each trajectory to its own frame 0 on the combined MHC backbone. |
| `run_rmsf_interface.tcl` | Per-residue RMSF restricted to the frame-0 interface (5.0 Å heavy-atom cutoff) |

> **Note:** `run_rmsf_full_chain.tcl` aligns frames **in place** and therefore modifies loaded
> coordinates. Reload trajectories before running unrelated analyses.

Outputs: `##_TCRa_RMSF.csv`, `##_TCRb_RMSF.csv`, `##_MHCa_RMSF.csv`, `##_MHCb_RMSF.csv`,
`##_peptide_RMSF.csv`, `##_all_chain_RMSF_long.csv`.

Two notebooks plot that output:

| Notebook | Reads |
|----------|-------|
| `RMSF_full_chain_plot.Rmd` | The five per-chain CSVs from `run_rmsf_full_chain.tcl` |
| `CDR_RMSF_plotting.Rmd` | `<tcr>_CDR_RMSF.csv`, the CDR-loop RMSF results |

### Interface SASA — `SASA/`

Both scripts compute per-frame solvent-accessible surface area restricted to the TCR–pMHC
interface with a 1.4 Å probe, and differ only in how that interface is defined.

| Script | Interface definition | Output |
|--------|----------------------|--------|
| `run_sasa_interface.tcl` | Dynamic — residues with heavy atoms within 4.5 Å across the receptor/ligand boundary, re-evaluated every frame | `<tcr>_<trial>_interface_SASA.csv` |
| `run_sasa_static_interface.tcl` | Static — fixed residue ranges per clonotype, with shared MHC α/β patches, the whole peptide, and per-TCR CDR ranges held constant across all frames | `TCR_<tcr>_<trial>_interface_SASA.csv` |

The static definition keeps the measured surface identical across the trajectory, so changes in SASA
reflect only conformational change rather than a moving selection.

### Axis-angle change — `Fit_Angle/`

`tcr_fit_angle_analysis.Rmd` plots the output described below.

`run_fit_angle.tcl` fits a least-squares axis through the TCR (chains `C`/`D`) and reports how far
that axis has rotated from its frame-0 orientation. Trajectories must already be loaded in VMD.
Writes one CSV per loaded molecule, `<name>_angle_change.csv`, with columns
`frame,time_ns,angle_change_deg`. Frame spacing is set by a variable at the top of the file and must
match the trajectory write frequency for `time_ns` to be meaningful.

### Radius of gyration — `Rg/`

`run_Rg.tcl` computes the radius of gyration from loaded trajectories. `Rg_plotting.Rmd` plots the
numbered panel from `RMSD/DI_trial1/Rg/`, and `MCC-TCR_Rg_plotting.Rmd` plots the four MCC TCRs
from `RMSD/MCC_100ns/Rg`.

### GaMD convergence — `COLVARS/convergence/`

`run_gen_stats.sh` and `run_prod_gen_stats.tcl` generate the per-trial statistics. Three notebooks
check that the GaMD boost potential and equilibration have converged; they read different stats
directories and are not variants of one another.

| Notebook | Reads |
|----------|-------|
| `gamd_boost_over_time.Rmd` | `convergence/trial3_prod_stats/` |
| `tcr_gamd_boost_over_time.Rmd` | `convergence/` |
| `gamd_equil_convergence.Rmd` | `trial4/stats/` |

### Free energy landscapes — `FEL/`

GaMD-reweighted two-dimensional free energy landscapes over five collective-variable pairs: CDR
loops vs peptide RMSD (seven landscapes per TCR), TCR vs MHC RMSD, TCR vs interface RMSD, interface
RMSD vs TCR–MHC interface COM distance, and TCR–pMHC crossing angle vs COM distance. Coordinates are
extracted in VMD, GaMD boost potentials are converted to per-frame weights, and `PyReweighting-2D`
recovers the canonical surface.

See [`FEL/README.md`](FEL/README.md) for the pipeline, directory layout, per-script reference, and
the placeholder paths that must be set before a run.

### Dynamical network analysis — `dynetan/`

Adapted from the Theoretical and Computational Biophysics Group's
[Dynamical Network Analysis](http://www.ks.uiuc.edu) package; all calculations retain their
original functionality, with selections and node definitions adapted to the TCR–pMHC system.

| Script | Purpose |
|--------|---------|
| `TCR_dynetan_traj_proc.py` | Trajectory preprocessing, node/contact construction, and network generation |
| `dna_generate_corr.py` | Generalized correlation matrices, community detection, and optimal-path analysis |

```bash
python TCR_dynetan_traj_proc.py 06 TCR_06_clean_autopsf.psf 06_1_gamd-npt_200ns.dcd
```

Results are written to `./<tcr_prefix>_dna/`.

---

### Colvars restraints — `COLVARS/`

Generates [Colvars](https://colvars.github.io/) restraint definitions for biased simulations,
anchoring the TCR–pMHC docking geometry at a chosen pair of contact residues. Both scripts run
headless and expect `<prefix>_<trial>_ionized.psf` alongside
`mini/<prefix>_<trial>_solvated_ionized_centered.pdb`.

| Script | Restraint |
|--------|-----------|
| `DI_restraint_colvars.tcl` | Four independent single-Cα positional restraints — MHC chain `A` resid 216, MHC chain `B` resid 221, and one user-specified residue on each of TCR chains `C` and `D`. Each Cα is held near its starting coordinate. |
| `restraint_COM_group_colvars.tcl` | The same four anchors as mass-weighted group centres of mass — centre residue ± 2 residues, heavy atoms only, `forceConstant = 0.5`, `width = 1.0`, `centers = 0.0`. |

```bash
vmd -dispdev text -e DI_restraint_colvars.tcl -args 06 C 222 D 263
```

Each writes `<prefix>_<trial>_DI_restraint.colvars` plus a verification PDB of the restrained atoms,
so the selection can be checked before launching a simulation. `restraint_COM_group_colvars.tcl`
takes the trial number from a variable at the top of the file rather than the command line.

---

## GaMD-reweighted MM/GBSA — `MMGBSA_setup/`

A configuration-driven workflow that, for every clonotype, computes:

1. **Full-chain TCR vs. pMHC MM/GBSA**, then GaMD reweighting, and
2. **Per-residue MM/GBSA decomposition** restricted to a fixed interface definition, with every
   residue contribution reweighted.

A new trial should require editing **only** its `config.yaml` — the scripts themselves are
trial-agnostic.

### Layout

```
MMGBSA_base_dir/
├── bin/
│   ├── preflight_trial.sh         # Validate a trial before submission
│   └── submit_trial.sh            # Submit the Slurm array + aggregation job
├── scripts/
│   ├── build_amber_topologies.py  # CHARMM/NAMD PSF → CHAMBER prmtop (complex/receptor/ligand)
│   ├── prepare_tcr.py             # Frame selection, interface discovery, GaMD weights
│   ├── run_one_tcr.sh             # Per-TCR driver: prepare → MMPBSA.py → reweight
│   ├── reweight_results.py        # GaMD reweighting of totals and per-residue terms
│   ├── reweight_full_final_results.py
│   ├── aggregate_trial.py         # Concatenate per-TCR reweighted results + QC
│   ├── validate_trial.py          # Required-path and CDR-table checks
│   ├── config_get.py              # Config lookup helper for shell/Slurm
│   └── common.py                  # Config loading, path templating, frame/time helpers
├── slurm/
│   ├── mmgbsa_array.sbatch        # One array task per TCR
│   └── aggregate.sbatch           # Cross-TCR aggregation
├── trials/trial1/
│   ├── config.yaml                # The single file to edit per trial
│   └── cdr_ranges.csv             # Per-clonotype CDR1/2/3 residue ranges
├── environment.yml
└── setup_mmgbsa_env.sh
```

Step-by-step instructions for running a trial are in
[`MMGBSA_Free_Energy_Tutorial.md`](MMGBSA_setup/MMGBSA_Free_Energy_Tutorial.md).

### Method summary

- **Topologies.** The original NAMD PSF is converted in full to a solvated CHAMBER `prmtop` using
  the same CHARMM parameter files as the simulation, then stripped into complex / receptor /
  ligand topologies with AmberTools' `ante-MMPBSA.py`. Converting the complete PSF (rather than
  slicing it in ParmEd) avoids dropping terminal H–N bonds. Atom counts and covalent bonds are
  validated in every written topology.
- **Frame selection.** Snapshots are drawn from the RMSD-stable window (default 50–200 ns) at a
  configurable spacing (default 1 ns).
- **Interface definition.** All six CDR loops, the complete peptide, and both partners of every
  TCR–pMHC heavy-atom contact within 4.5 Å occupied in ≥25 % of interface-discovery frames.
- **Reweighting.** GaMD boost potentials are parsed from the NAMD logs and matched to frames by
  step, then applied to both the total binding free energy and the per-residue decomposition.
- **Energy models.** Generalized Born (`igb = 5`, 0.15 M salt) by default, with Poisson–Boltzmann
  settings available in the same config. Entropy is not computed in this workflow.

### Usage

```bash
bash setup_mmgbsa_env.sh /path/to/mmgbsa/env/
```

```bash
bash bin/preflight_trial.sh trial1
```

```bash
bash bin/submit_trial.sh trial1
```

`submit_trial.sh` sizes a Slurm array from the `tcrs` list and submits one task per clonotype,
each running `scripts/run_one_tcr.sh` (prepare → full-chain MM/GBSA → interface decomposition →
GaMD reweighting). A dependent aggregation job then runs `scripts/aggregate_trial.py`, which
concatenates every TCR's reweighted summary, per-residue decomposition, and QC record into
`results/combined/`.

Before the first run, set `midway.account`, `midway.partition`, `midway.env_path`,
`charmm.files`, and the `paths.*` roots in `trials/trial1/config.yaml` — the committed trial
ships with `<placeholder>` values.

---

## Requirements

| Component | Used for |
|-----------|----------|
| **VMD** | All `.tcl` analysis — contacts, RMSD, RMSF, SASA, axis angle, FEL coordinate extraction, and Colvars generation |
| **NAMD** (GaMD-enabled) | Equilibration and production simulations |
| **Colvars** | Restraints produced by `COLVARS/` (bundled with NAMD) |
| **Python 3.11** | DyNetAn, FEL, and MM/GBSA tooling |
| **AmberTools** | CHAMBER topology conversion, `MMPBSA.py`, `ante-MMPBSA.py` |
| **MDAnalysis, ParmEd, NumPy, pandas, PyYAML** | Trajectory handling and workflow scripts |
| **NumPy, SciPy, Matplotlib** | FEL reweighting and figure generation |
| **DyNetAn, NetworkX, SciPy, NGLView** | Dynamical network analysis |
| **Slurm** | MM/GBSA job arrays (configured for UChicago Midway) |

The MM/GBSA Python environment is fully specified in
`MMGBSA_setup/MMGBSA_base_dir/environment.yml`.

---

## Attribution

- `TCR_contact_analysis/fResPair.tcl` is an upstream community script; it is **not** original work
  of this lab. The `fHeavyResPair`, `fPolarResPair`, `fhbondResPair`, and `fsaltbr` scripts are
  adaptations built on its mechanism.
- The `FEL/scripts/PyReweighting-2D-*.py` scripts are modified versions of **PyReweighting** from
  the **Miao Lab** ([github.com/MiaoLab20/pyreweighting](https://github.com/MiaoLab20/pyreweighting)),
  copyright 2014–2019 Yinglong Miao and William Sinko. Their licence requires citing Miao *et al.*
  (2014), *J. Chem. Theory Comput.* **10**(7): 2677–2689 — see
  [`FEL/README.md`](FEL/README.md#attribution).
- The `dynetan/` scripts are modifications of the Dynamical Network Analysis package from the
  **Theoretical and Computational Biophysics Group**, University of Illinois
  ([ks.uiuc.edu](http://www.ks.uiuc.edu)). All calculations and functionality remain as originally
  designed.
