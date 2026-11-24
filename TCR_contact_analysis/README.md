# TCR Contact Analysis

VMD/TCL scripts for measuring residue–residue contact occupancy across TCR–pMHC trajectories.
These have been adapted to measure contacts in CD4<sup>+</sup> TCR–pMHC systems.

> **Attribution:** `fResPair.tcl` is an upstream community script — I do not claim to have written
> it. The other four scripts are adaptations built on its mechanism and reproduce its output
> format, so results stay comparable across contact types.

---

## Scripts

| Script | Procedure name | Contact criterion |
|--------|----------------|-------------------|
| `fResPair.tcl` | `fResPair` | Any atoms of the two selections, exactly as supplied |
| `fHeavyResPair.tcl` | `fHeavyResPair` | Heavy atoms only — both selections are forced to `noh` |
| `fPolarResPair.tcl` | `fPolarResPair` | Nitrogen, oxygen, and sulfur atoms only |
| `fhbondResPair.tcl` | `fHbondResPair` | Hydrogen bonds, by distance **and** donor–H–acceptor angle |
| `fsaltbr.tcl` | `fSaltBridge` | Charged side-chain atom pairs (acidic ↔ basic) |

> Note that two procedure names differ from their filenames: `fsaltbr.tcl` defines `fSaltBridge`
> and `fhbondResPair.tcl` defines `fHbondResPair`. All five procedures have distinct names, so the
> scripts can be sourced into the same VMD session.

All scripts operate on the **top** molecule (`molinfo top`), so load and select the trajectory you
want before sourcing them.

---

## Usage

### `fResPair.tcl` — contacts between the selections as given

```tcl
source fResPair.tcl
fResPair <prefix> "<sel1>" "<sel2>" <cutoff> [startframe [endframe]]
```

This applies no atom filtering of its own; it measures contacts between whatever the two selections
contain. Cα–Cα contacts are obtained by restricting the selections at the call site:

```tcl
fResPair "06_1_CA" "(chain C or chain D) and name CA" "(chain A or chain B or chain E) and name CA" 8.0 0 3999
```

### `fHeavyResPair.tcl` — nearest heavy-atom pairs

```tcl
source fHeavyResPair.tcl
fHeavyResPair "06_3_heavy" "(chain A or chain B)" "chain E" 4.5 0 5999
```

Hydrogens are excluded automatically, so the selections can be written as plain chain selections.
The minimum heavy-atom distance is retained for each residue pair.

### `fPolarResPair.tcl` — polar (N/O/S) contacts

```tcl
source fPolarResPair.tcl
fPolarResPair "06_1" "(chain C D)" "(chain A B E)" 4.5 0 3999
```

A residue pair forms a polar contact in a frame when any N/O/S atom of residue A is within the
cutoff of any N/O/S atom of residue B; the minimum such distance is retained. Atoms are matched
against an explicit CHARMM/NAMD atom-name list rather than VMD's `element` field:

```
N  O  OXT  OT1  OT2  ND1  ND2  NE  NE1  NE2  NH1  NH2  NZ
OD1  OD2  OE1  OE2  OG  OG1  OH  SD  SG
```

### `fhbondResPair.tcl` — hydrogen bonds

```tcl
source fhbondResPair.tcl
fHbondResPair "06_1_hbond" "(chain C or chain D)" "(chain A or chain B or chain E)" 3.5 30 0 3999
```

Note the **extra `angle` argument** between the cutoff and the frame range — this is the
donor–H–acceptor angle cutoff in degrees. Hydrogen bonds are measured in both directions
(sel1 → sel2 and sel2 → sel1) via `measure hbonds`, so donors and acceptors on either side are
captured.

### `fsaltbr.tcl` — salt bridges

```tcl
source fsaltbr.tcl
fSaltBridge "06_1_saltbr" "(chain C or chain D)" "(chain A or chain B or chain E)" 4.0 0 3999
```

A cutoff of **4.0 Å** is recommended for heavy-atom salt bridges. Both acidic→basic and
basic→acidic directions are measured, using these side-chain atoms:

| Group | Residues and atoms |
|-------|--------------------|
| Acidic | `ASP` OD1/OD2, `GLU` OE1/OE2 |
| Basic | `LYS` NZ, `ARG` NH1/NH2/NE, `HSP` ND1/NE2 |

`HSP` is the CHARMM name for doubly-protonated histidine. Only side-chain groups are considered —
charged termini are not included.

---

## Output files

Every script writes plain-text `.dat` files prefixed with the name passed as the first argument.

| File | One line per | Contents |
|------|--------------|----------|
| `<prefix>_contact_all.dat` | contact, per frame | Frame number, contacting residues, minimum distance |
| `<prefix>_contact_AB.dat` | residue pair | Residue pair, number of frames in contact, percentage of analyzed trajectory |
| `<prefix>_contact_A.dat` | residue in selection 1 | Total contacts and percentage |
| `<prefix>_contact_B.dat` | residue in selection 2 | Total contacts and percentage |

Two exceptions:

- **`fHeavyResPair.tcl` writes only `<prefix>_contact_AB.dat`**, deliberately headerless to match
  the original `fResPair.tcl` format.
- **`fPolarResPair.tcl` inserts `polar` into its filenames**: `<prefix>_polar_contact_all.dat`,
  `_polar_contact_AB.dat`, `_polar_contact_A.dat`, `_polar_contact_B.dat`.

### Reading the percentages

In `_contact_AB.dat`, the percentage is frames-in-contact over frames-analyzed, so it is bounded by
100 %. In `_contact_A.dat` and `_contact_B.dat` it is contacts over frames, which **can exceed
100 %** — one residue may contact several partners in the same frame. Treat those two files as a
ranking of how engaged each residue is, not as an occupancy.

---

## Shared helpers

The notebooks in this directory depend on two shared libraries, kept alongside them as plain `.R`
files so that `source()` resolves without configuration:

| File | Provides |
|------|----------|
| `Color_Helper.R` | The `peptide_col`, `mhc_A_col` and `mhc_B_col` palettes used to colour residues by chain |
| `Contact_Time_Labeled.R` | `load_data_time`, `shape_data_time`, `plot_contact_hist`, `gen_LUT`, `gen_ruler`, `find_cdr`, `highlight_cdr`, `genLabel`, `load_data`, `shape_new_contact_all` |

**Source them in this order.** `Contact_Time_Labeled.R` reads `Color_Helper.R`'s palettes at source
time, not at call time, so loading it first fails with `object 'peptide_col' not found`:

```r
source("./Color_Helper.R")
source("./Contact_Time_Labeled.R")
```

`contact_table.Rmd` takes the directory from its `helper_dir` setting, which defaults to `.`.
Both resolve when the working directory is `TCR_contact_analysis/`.

> Two notebooks still in `Rmd_scripts/` — `contact_tables.Rmd` and
> `plot_many_trials_tutorial.Rmd` — source `./Color_Helper.R` relative to their own directory, so
> they need the path adjusting to `../TCR_contact_analysis/` or their own copy.
> `Rmd_scripts/Gen_Tally.Rmd` sources `Tally_Helper.R`, which is not in the repository.

---

## Downstream tables

`contact_table.Rmd` turns the `.dat` files above into per-system contact-occupancy tables,
counting how many residue pairs exceed a set of contact-time cutoffs, broken down by chain pair.
Set `side` to `"TCR"` or `"pMHC"` and point it at the directory holding the `*_contact_AB.dat`
files. See the notebook's own header for the configuration block.

`contact_map_plotting.Rmd` draws per-residue contact maps and histograms from the same `.dat`
files, using the shared `Contact_Time_Labeled.R` helpers.

`TCR-E-7-residue.Rmd` lists every residue in contact with one chosen peptide residue, per TCR,
with per-TCR tables and a contact-count summary. Set `target_chain`, `target_resid`,
`target_resname`, `data_dir` and `contact_file_pattern`; the output directory, captions and CSV
filenames are derived from them.

`trial_contact_combined/` holds three notebooks that combine contacts across trials by different
methodologies, kept separate for now rather than merged:

| Notebook | Lines |
|----------|------:|
| `tcr_contact_trial_combined.Rmd` | 873 |
| `multi_trial_TCR_contact_table.Rmd` | 581 |
| `combined_multitrial_tcr_contact.Rmd` | 388 |

`CDR-pep_dis/CDR-peptide_distance.Rmd` plots the centre-of-geometry distances produced by
`CDR-pep_dis/run_cdr-p_dis.tcl`.

---

## Chain conventions

| Component | Chain | Segment |
|-----------|:-----:|:-------:|
| MHC α / β | `A`, `B` | `AP1`, `BP1` |
| TCR α / β | `C`, `D` | `CP1`, `DP1` |
| Peptide | `E` | `EP1` |

For TCR-vs-pMHC contacts, selection 1 is normally the TCR (`chain C or chain D`) and selection 2
the pMHC (`chain A or chain B or chain E`).

---

## Frame ranges

`startframe` and `endframe` are optional, inclusive, and zero-indexed. Omitting them analyzes the
whole loaded trajectory:

```tcl
fHeavyResPair "06_3_heavy" "(chain A or chain B)" "chain E" 4.5          ;# all frames
fHeavyResPair "06_3_heavy" "(chain A or chain B)" "chain E" 4.5 500      ;# frame 500 to the end
fHeavyResPair "06_3_heavy" "(chain A or chain B)" "chain E" 4.5 500 1499 ;# frames 500-1499
```

A negative `startframe` is clamped to 0 and an `endframe` past the end of the trajectory is clamped
to the last frame; both print a notice.

### Changes from the original script

`fResPair.tcl` and `fhbondResPair.tcl` carried three defects inherited from the upstream script.
All three are now fixed, and the two files behave the same way as `fsaltbr.tcl`,
`fHeavyResPair.tcl`, and `fPolarResPair.tcl`.

1. **Procedure name collision.** `fhbondResPair.tcl` previously defined its procedure as
   `fResPair` — the same name as `fResPair.tcl`, but with an extra `angle` argument. Sourcing both
   into one VMD session left whichever was sourced last in effect. The hydrogen-bond procedure is
   now `fHbondResPair`, so all five scripts can be sourced together.

2. **Default end frame ran one frame past the end.** With no explicit `endframe`, both scripts set
   it to `numframes` instead of `numframes - 1`. Since the frame loop is inclusive, a 4000-frame
   trajectory was analyzed as frames 0–4000, and the `totframes` denominator used for occupancy
   percentages became 4001.

3. **An out-of-range `endframe` was not clamped.** Both scripts printed a notice saying the end
   frame had been corrected, then set `startframe` to 0 and left `endframe` untouched. Passing
   `10 99999` against a 4000-frame trajectory reported "changing to 4000" but actually ran frames
   0–99999, with a `totframes` of 100000.

**If you are comparing against previously generated data:** occupancy percentages in
`_contact_AB.dat` were computed with a denominator one frame too large whenever `endframe` was
omitted, so old values are understated by a factor of `numframes / (numframes + 1)`. Runs that
passed an explicit, in-range `endframe` were unaffected by all three defects.
