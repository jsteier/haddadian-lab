#!/bin/bash
# =============================================================================
# replot_CE2_emax_red_absent_white_formatted.sh
#
# Replots an existing crossing-angle x COM CE2 landscape with:
#   - finite bins at EMAX shown as RED
#   - only truly absent / NaN bins shown as WHITE
#   - original CE2 values and 0-EMAX scale unchanged
#
# Usage from FEL/scripts:
#   bash replot_CE2_emax_red_absent_white_formatted.sh 1 06
# =============================================================================

set -euo pipefail

TRIAL="${1:-1}"
TCR="${2:-06}"
EMAX=40

FEL_ROOT="/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial${TRIAL}/FEL"
RESULTS_DIR="${FEL_ROOT}/systems/${TCR}_${TRIAL}/results/Crossing_Angle_vs_TCR_pMHC_COM"

INPUT_XVG="${RESULTS_DIR}/${TCR}_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM_FES_CE2.xvg"
OUTPUT_PNG="${RESULTS_DIR}/${TCR}_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM_FES_CE2_emaxRed_absentWhite.png"

if [[ ! -f "${INPUT_XVG}" ]]; then
    echo "ERROR: CE2 XVG not found:"
    echo "  ${INPUT_XVG}"
    exit 1
fi

python - "${INPUT_XVG}" "${OUTPUT_PNG}" "${EMAX}" "${TCR}" "${TRIAL}" <<'PY'
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

xvg_file = sys.argv[1]
output_png = sys.argv[2]
emax = float(sys.argv[3])
tcr = sys.argv[4]
trial = sys.argv[5]

rows = []

with open(xvg_file, "r", encoding="utf-8") as handle:
    for line in handle:
        line = line.strip()

        if not line:
            continue

        if line.startswith("#") or line.startswith("@"):
            continue

        fields = line.split()

        if len(fields) < 3:
            continue

        try:
            x = float(fields[0])
            y = float(fields[1])
            z = float(fields[2])
        except ValueError:
            continue

        rows.append((x, y, z))

if not rows:
    raise RuntimeError(
        "No usable X/Y/free-energy rows were found in the CE2 XVG."
    )

rows = np.asarray(rows, dtype=float)

x_values = np.unique(rows[:, 0])
y_values = np.unique(rows[:, 1])

x_values.sort()
y_values.sort()

grid = np.full(
    (len(x_values), len(y_values)),
    np.nan,
    dtype=float,
)

x_index = {
    float(value): i
    for i, value in enumerate(x_values)
}

y_index = {
    float(value): i
    for i, value in enumerate(y_values)
}

for x, y, z in rows:
    grid[
        x_index[float(x)],
        y_index[float(y)],
    ] = z

# -------------------------------------------------------------------------
# DISPLAY RULE:
#
#   absent / NaN bin -> white
#   finite EMAX bin  -> red
#   finite lower bin -> normal jet color
#
# No extra mask is applied to EMAX.
# -------------------------------------------------------------------------

finite = np.isfinite(grid)

grid[finite] = np.clip(
    grid[finite],
    0.0,
    emax,
)

masked_grid = np.ma.masked_invalid(grid)

# Diagnostics
n_total = grid.size
n_absent = int(np.count_nonzero(~np.isfinite(grid)))
n_finite = int(np.count_nonzero(np.isfinite(grid)))
n_emax = int(
    np.count_nonzero(
        np.isfinite(grid)
        & np.isclose(grid, emax, atol=1.0e-8)
    )
)
n_below_emax = int(
    np.count_nonzero(
        np.isfinite(grid)
        & (grid < emax)
    )
)

print("")
print("CE2 display diagnostics")
print("-----------------------")
print(f"Total grid bins:        {n_total}")
print(f"Finite bins:            {n_finite}")
print(f"Finite bins below Emax: {n_below_emax}")
print(f"Finite Emax bins:       {n_emax}")
print(f"Absent / NaN bins:      {n_absent}")
print("")

# Axis extent
dx = float(np.median(np.diff(x_values))) if len(x_values) > 1 else 1.0
dy = float(np.median(np.diff(y_values))) if len(y_values) > 1 else 1.0

xmin = float(x_values[0])
xmax = float(x_values[-1] + dx)

ymin = float(y_values[0])
ymax = float(y_values[-1] + dy)

# Plot
cmap = plt.cm.jet.copy()
cmap.set_bad("white")

fig, ax = plt.subplots(figsize=(10.5, 8.3))
fig.patch.set_facecolor("white")
ax.set_facecolor("white")

image = ax.imshow(
    masked_grid.T,
    origin="lower",
    aspect="auto",
    extent=[
        xmin,
        xmax,
        ymin,
        ymax,
    ],
    interpolation="nearest",
    cmap=cmap,
    vmin=0.0,
    vmax=emax,
)

ax.set_xlabel(
    r"Crossing angle (deg)",
    fontsize=17,
)

ax.set_ylabel(
    r"TCR-pMHC COM distance ($\AA$)",
    fontsize=17,
)

ax.set_title(
    f"{tcr}_{trial}: Crossing Angle vs TCR-pMHC COM Distance",
    fontsize=19,
    pad=12,
)

ax.tick_params(
    axis="both",
    labelsize=13,
)

cbar = fig.colorbar(
    image,
    ax=ax,
    ticks=np.linspace(
        0.0,
        emax,
        5,
    ),
    fraction=0.046,
    pad=0.04,
)

cbar.set_label(
    "Relative free energy (kcal/mol)",
    fontsize=15,
)

cbar.ax.tick_params(
    labelsize=12,
)

fig.tight_layout()

fig.savefig(
    output_png,
    dpi=350,
    bbox_inches="tight",
    facecolor="white",
)

plt.close(fig)

print(f"Saved: {output_png}")
print("")
PY

echo
echo "DONE"
echo "Formatted CE2:"
echo "  ${OUTPUT_PNG}"

