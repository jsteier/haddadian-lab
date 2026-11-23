# MM/GBSA Free Energy Tutorial

The steps below are used to run MM/GBSA, which is typically performed on small ligand–protein
systems. For the TCR system, the **TCR is treated as the receptor** and the **pMHC as the ligand**,
which together form the full complex: TCR–pMHC. The workflow is configured to run two separate
calculations — MM/GBSA on the full complex, and a separate calculation on the residues in the
interface (interface residue decomposition), which helps give a better picture of where the free
energy comes from.

| Group | Chains | Segments |
|-------|:------:|----------|
| Complex | A + B + C + D + E | all |
| Receptor | C, D (TCR α/β) | `CP1`, `DP1` |
| Ligand | A, B, E (MHC α/β + peptide) | `AP1`, `BP1`, `EP1` |

---

## 1. Set up the base directory

Download `MMGBSA_base_dir` and put it where you would like to run the calculations from. It roughly
follows this structure:

```
MMGBSA_base_dir
│
├── setup_mmgbsa_env.sh
├── environment.yml
│
├── bin/
│     ├── preflight_trial.sh
│     └── submit_trial.sh
│
├── scripts/
│     ├── build_amber_topologies.py
│     ├── prepare_tcr.py
│     ├── run_one_tcr.sh
│     ├── reweight_results.py
│     ├── reweight_full_final_results.py
│     ├── aggregate_trial.py
│     ├── validate_trial.py
│     ├── config_get.py
│     └── common.py
│
├── param/
│     ├── par_all36m_prot.prm
│     └── toppar_water_ions_esmael.str
│
├── slurm/
│     ├── mmgbsa_array.sbatch
│     └── aggregate.sbatch
│
└── trials/
      └── <trial_name>/
            ├── config.yaml
            ├── cdr_ranges.csv
            ├── input/
            │     ├── dcds/
            │     ├── psfs/
            │     └── logs/
            │           ├── 06_1/
            │           ├── .../
            │           └── 16_1/
            ├── amber_topologies/     # created by step 5
            └── results/              # created by steps 6–8
```

> The example commands in steps 2–9 are written from inside `MMGBSA_base_dir`.
> Assume `<trial_name>` is the name of your desired trial.

---

## 2. Stage the trial inputs

Every trial requires the following inputs in your `trials/<trial_name>/input/` directory:

- GaMD production log files → `input/logs/<tcr>_1/*.log`
- A single concatenated trajectory (`.dcd`) → `input/dcds/`
- The matching CHARMM topology (`.psf`) → `input/psfs/`

---

## 3. Update the configuration

Inside the `trials/<trial_name>/` directory, `config.yaml` lets you update the parameters for
MM/GBSA as well as the partition and paths specific to your setup. This should be the only file you
need to edit for a new trial.

---

## 4. Access the Python environment

To create a new environment:

```bash
bash setup_mmgbsa_env.sh /desired/path/to/env/
```

To activate an environment created with `setup_mmgbsa_env.sh`:

```bash
export USE_CONDA_CACHE=0
module load python/miniforge-25.3.0
source activate /path/to/env/
```

---

## 5. Build the AMBER topologies

Since the calculation runs in AMBER, the CHARMM files are converted first.

```bash
python scripts/build_amber_topologies.py \
    --config trials/<trial_name>/config.yaml \
    --tcr 06
```

…and repeat for all desired TCRs, or pass `--all` in place of `--tcr` to build every TCR listed in
the config. Add `--force` to rebuild topologies that already exist.

---

## 6. Prepare the reweighting data

This corrects for the boost potential added by GaMD.

```bash
python scripts/prepare_tcr.py \
    --config trials/<trial_name>/config.yaml \
    --tcr 06
```

…and repeat for all desired TCRs.

---

## 7. Pre-flight check (optional)

Before running the full calculations, you can check that all required input files were successfully
created:

```bash
bash bin/preflight_trial.sh <trial_name>
```

---

## 8. Submit the trial

```bash
bash bin/submit_trial.sh <trial_name>
```

This submits two jobs:

1. **A Slurm array** with one task per TCR. Each task runs the full per-TCR pipeline — full-complex
   MM/GBSA, interface residue decomposition, and the GaMD reweighting of both.
2. **An aggregate job**, dependent on the array, which concatenates every TCR's reweighted results
   and QC records into a single set of tables.

When the run completes, per-TCR results are in `trials/<trial_name>/results/TCR_<tcr>/` and the
combined tables are in `trials/<trial_name>/results/combined/`.

---

## 9. Re-running the reweighting

If you see that your results have not been successfully reweighted, run:

```bash
python scripts/reweight_full_final_results.py \
    --trial trials/<trial_name> \
    --tcr 06
```

…and repeat for all desired TCRs, or pass `--all` in place of `--tcr` to run TCRs 06–16. If
`--trial` is omitted, the script falls back to the default trial path configured at the top of the
file.
