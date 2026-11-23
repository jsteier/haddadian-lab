# FEL — GaMD-Reweighted Free Energy Landscapes

Two-dimensional, GaMD-reweighted free energy landscapes (FELs) for the panel of 11 CD4<sup>+</sup>
TCR–pMHC systems (`06`–`16`). Collective variables are extracted from trajectories in VMD, GaMD
boost potentials are converted into per-frame weights, and `PyReweighting-2D` recovers the
canonical free energy surface, which is then rendered as a presentation figure.

---

## Landscapes

Five coordinate pairs are supported. The CDR-vs-peptide driver produces seven landscapes per TCR;
the rest produce one each.

| Driver | CV1 (x) | CV2 (y) |
|--------|---------|---------|
| `run_7_CDR_vs_peptide_FEL.sh` | Combined six-loop CDR RMSD, and each of CDR1/2/3 α and β separately | Peptide RMSD |
| `run_TCR_MHC_RMSD.sh` | Full TCR α+β backbone RMSD | Full MHC α+β backbone RMSD |
| `run_TCR_vs_Interface_RMSD.sh` | Full TCR backbone RMSD | Interface backbone RMSD |
| `run_interface_RMSD_vs_TCR_MHC_COM.sh` | Interface backbone RMSD | TCR-interface COM → MHC-interface COM distance (Å) |
| `run_crossing_angle_vs_TCR_pMHC_COM.sh` | Signed global TCR–pMHC crossing angle (degrees) | Full TCR COM → full pMHC COM distance (Å) |

All RMSD coordinates are backbone RMSDs measured after fitting each frame to the frame-0 MHC
backbone (`AP1` + `BP1`).

---

## Pipeline

```
1. setup_FEL_directories.sh   →  create the project tree under a chosen FEL root
2. calc_*.tcl   (in VMD)      →  write per-frame CV files to systems/<TCR>_<trial>/coordinates/
3. gamd_reweight*.sh          →  parse GaMD logs into systems/<TCR>_<trial>/inputs/weights.dat
4. run_*.sh                   →  PyReweighting-2D + smooth plot, into systems/<TCR>_<trial>/results/
```

Steps 2 and 3 are independent and may be done in either order, but both must finish for a given
system before step 4.

### Directory layout

`setup_FEL_directories.sh` creates this tree at the FEL root you pass it:

```
<FEL root>/
├── scripts/                       # this directory, copied in by the setup script
├── systems/
│   └── <TCR>_<trial>/             # 06_1 … 16_1
│       ├── inputs/
│       │   ├── weights.dat        # from gamd_reweight*.sh
│       │   └── gamd_logs/
│       ├── coordinates/           # from calc_*.tcl
│       ├── results/               # one subdirectory per landscape
│       ├── logs/
│       └── qc/
├── manifests/
│   └── system_directories.tsv     # generated index of the above
└── combined_results/
```

The repository holds only `scripts/`. The `systems/`, `manifests/`, and `combined_results/` trees
are generated per run and are not tracked here.

---

## Scripts

### Setup

| Script | Purpose |
|--------|---------|
| `setup_FEL_directories.sh` | Builds the project tree for TCRs 06–16 and writes the directory manifest. Usage: `bash setup_FEL_directories.sh /path/to/FEL <trial>` |

### Coordinate extraction (VMD/TCL)

Run these inside VMD with the matched PSF and DCD loaded. Each writes two-column `.dat` files into
`systems/<TCR>_<trial>/coordinates/`.

| Script | Produces |
|--------|----------|
| `calc_7_CDR_vs_peptide_RMSD.tcl` | `<TCR>_<trial>_combined_CDR_vs_peptide_RMSD.dat`, six `<TCR>_<trial>_CDR<N>_<alpha\|beta>_vs_peptide_RMSD.dat`, and a combined `<TCR>_<trial>_all_CDR_and_peptide_RMSD.csv` |
| `calc_TCR_vs_MHC_RMSD_all_11_loaded.tcl` | `<TCR>_<trial>_TCR_vs_MHC_RMSD.dat` |
| `calc_Full_TCR_RMSD_vs_Interface_RMSD_all_11.tcl` | `<TCR>_<trial>_Full_TCR_RMSD_vs_Interface_RMSD.dat` |
| `calc_Interface_RMSD_vs_TCR_MHC_Interface_COM_all_11.tcl` | `<TCR>_<trial>_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat` |
| `calc_global_crossing_angle_vs_TCR_pMHC_COM.tcl` | `<TCR>_<trial>_Crossing_Angle_vs_TCR_pMHC_COM.dat` |

`calc_7_CDR_vs_peptide_RMSD.tcl` is configured by editing four variables at the top of the file —
`tcr_id`, `trial_id`, `fel_root`, and `frame_step` — then sourcing it. The remaining `calc_*`
scripts operate on all 11 systems already loaded in VMD, in order `06`→`16`.

### GaMD reweighting

| Script | Use when |
|--------|----------|
| `gamd_reweight.sh` | Each consecutive GaMD log restarts its local `STEP` counter at 0. Logs must be supplied in the same chronological order as the DCD segments. |
| `gamd_reweight_4000frames.sh` | Same, but stops after collecting exactly 4,000 frame-matched records. |

Both write `systems/<TCR>_<trial>/inputs/weights.dat`, and take the logs as trailing arguments in
chronological order:

```bash
bash gamd_reweight.sh <FEL root> <TCR> <trial> <first local DCD step> <saved step interval> <log> [log ...]
```

For the 200 ns / 4000-frame trajectories, the step arguments are `25000` and `25000`.

### Landscape generation

Four of the five drivers take the FEL root as their first argument:

```bash
bash run_7_CDR_vs_peptide_FEL.sh        <FEL root> <TCR> <trial>
bash run_TCR_MHC_RMSD.sh                <FEL root> <TCR> <trial>
bash run_TCR_vs_Interface_RMSD.sh       <FEL root> <TCR> <trial>
bash run_interface_RMSD_vs_TCR_MHC_COM.sh <FEL root> <TCR> <trial>
```

`run_crossing_angle_vs_TCR_pMHC_COM.sh` is the exception. It takes `<trial>` and an optional TCR,
defaulting to all 11, and reads its project root from the `FEL_ROOT` placeholder near the top of the
file, which must be edited first:

```bash
bash run_crossing_angle_vs_TCR_pMHC_COM.sh 1        # all 11 TCRs
bash run_crossing_angle_vs_TCR_pMHC_COM.sh 1 06     # one TCR
```

Each driver checks that its coordinate file, `weights.dat`, the reweighting script, and the plotter
all exist before doing any work, and exits with a `Missing: <path>` message if one is absent.

| Script | Purpose |
|--------|---------|
| `PyReweighting-2D-RMSD-fixed.py` | Cumulant-expansion (CE2) 2D reweighting, producing the free energy surface as an `.xvg` |
| `PyReweighting-2D-RMSD-fixed-v2.py` | Newer variant, preferred automatically by the drivers that support it |
| `plot_single_smooth_fel.py` | Renders one smooth presentation figure from a PyReweighting `.xvg` |
| `plot_fel_triptych_like_sample.py` | Three-panel CDR figure assembled from existing CE2 `.xvg` files |
| `summarize_FEL_coordinate_ranges.py` | Scans all coordinate files to report global CV ranges, used to set shared axis limits |

### Format-only replotting

These re-render an existing final CE2 `.xvg` without recomputing anything, so figure formatting can
be changed without rerunning the reweighting.

| Script | Purpose |
|--------|---------|
| `replot_emax_format.sh` | Crossing-angle × COM landscape with finite bins at `EMAX` shown red and only genuinely absent/NaN bins shown white. Takes `<trial> [TCR]`, and reads the `FEL_ROOT` placeholder from the top of the file. |
| `replot_interface_com.sh` | Same treatment for the interface-RMSD × COM landscape. Takes `[TCR] [trial]` — note the reversed order — and derives the FEL root from its own location, so it needs no editing. |

---

## Usage

Create the project tree and populate `scripts/`:

```bash
bash setup_FEL_directories.sh /full/path/to/FEL 1
```

Extract coordinates for one system in VMD, then build its weights from that system's GaMD logs:

```bash
bash gamd_reweight.sh /full/path/to/FEL 06 1 25000 25000 /full/path/to/FEL/systems/06_1/inputs/gamd_logs/*.log
```

Determine the shared axis ranges across the whole panel, and set them in the driver:

```bash
python summarize_FEL_coordinate_ranges.py /full/path/to/FEL
```

Generate one landscape, then the rest of the panel:

```bash
bash run_7_CDR_vs_peptide_FEL.sh /full/path/to/FEL 06 1
```

```bash
for tcr in 06 07 08 09 10 11 12 13 14 15 16; do
    bash run_7_CDR_vs_peptide_FEL.sh /full/path/to/FEL "$tcr" 1
done
```

Run the drivers from `FEL/scripts` with `..` as the root if the repository checkout is itself the
FEL root.

---

## Notes

**Frames must correspond exactly.** Each coordinate file and its `weights.dat` must contain the same
frames in the same order. Matching row counts do **not** prove the timesteps are aligned — verify
the DCD write frequency against the GaMD log frequency. The drivers compare row counts and will
stop on a mismatch, but they cannot detect a misalignment that happens to have the right length.

**Generate all 11 coordinate files before plotting.** The drivers scan the whole panel to choose one
common x/y range, so that landscapes are directly comparable between clonotypes. Running a single
TCR in isolation produces a landscape on its own axes.

**Crossing angle uses a shared branch cut.** Because the crossing angle is periodic, pooled angle
values from all 11 TCRs are examined, the largest unsampled gap on the circle is located, the branch
cut is placed in the middle of that gap, and every TCR is rewrapped with that same cut. The chosen
value is recorded at the FEL root as `crossing_angle_branch_cut_trial<N>.txt`; the copy in this
repository is from trial 1. The rewrapped coordinates are written alongside the raw ones as
`<TCR>_<trial>_Crossing_Angle_vs_TCR_pMHC_COM_rewrapped.dat`.

**Optional plotter.** Several drivers prefer `plot_single_smooth_fel_sharp_edges.py` when it is
present and fall back to `plot_single_smooth_fel.py` otherwise. Only the fallback is in this
repository, so that is what currently runs; the drivers handle its absence by design.

**Raw and smoothed figures are both kept.** The unsmoothed PyReweighting output is retained as
`*_FES_CE2_raw.png` next to the smooth presentation figure `*_FES_CE2.png`.

**Paths are placeholders and must be set before use.** No script in this directory contains a real
filesystem path. Every project root ships as `/full/path/to/FEL`, so each of the following must be
edited before it will run:

| File | Variable |
|------|----------|
| `calc_7_CDR_vs_peptide_RMSD.tcl` | `fel_root` (also `tcr_id`, `trial_id`, `frame_step`) |
| `calc_TCR_vs_MHC_RMSD_all_11_loaded.tcl` | `fel_root` |
| `calc_Full_TCR_RMSD_vs_Interface_RMSD_all_11.tcl` | `FEL_ROOT` |
| `calc_Interface_RMSD_vs_TCR_MHC_Interface_COM_all_11.tcl` | `FEL_ROOT` |
| `calc_global_crossing_angle_vs_TCR_pMHC_COM.tcl` | `fel_root` |
| `run_crossing_angle_vs_TCR_pMHC_COM.sh` | `FEL_ROOT` |
| `replot_emax_format.sh` | `FEL_ROOT` |

The two shell scripts keep `${TRIAL}` inside their placeholder, so one edit serves every trial. The
four drivers that take the root as an argument, and `replot_interface_com.sh`, need no editing.

---

## Attribution

The `PyReweighting-2D-RMSD-fixed.py` and `PyReweighting-2D-RMSD-fixed-v2.py` scripts are **modified
versions of PyReweighting**, from the **Miao Lab**:

- Repository: <https://github.com/MiaoLab20/pyreweighting>
- Lab page: <https://www.med.unc.edu/pharm/miaolab/resources/pyreweighting/>

Copyright 2014–2019 Yinglong Miao and William Sinko. The upstream licence permits use and
modification **subject to citing** the following paper, so any work using these landscapes must
include it:

> Miao Y, Sinko W, Pierce L, Bucher D, Walker RC, McCammon JA (2014) Improved reweighting of
> accelerated molecular dynamics simulations for free energy calculation.
> *Journal of Chemical Theory and Computation* **10**(7): 2677–2689.

The copies here are adapted for the TCR–pMHC systems: the cumulant-expansion slice is corrected,
coordinate and weight row counts are validated, low-population and saturated bins are masked, and
hard-coded axis limits are removed. The reweighting method itself is unchanged from the original.
