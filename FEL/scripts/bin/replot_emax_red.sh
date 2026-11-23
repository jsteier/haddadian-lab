#!/bin/bash
# =============================================================================
# replot_CE2_emax_red_absent_white.sh
#
# Replots an existing CE2 XVG so that:
#
#   - absent / untested bins remain white
#   - finite bins at EMAX remain visible and appear red
#   - there is NO extra white mask placed over EMAX bins
#
# Usage:
#   bash replot_CE2_emax_red_absent_white.sh 1 06
#
# meaning:
#   TRIAL=1
#   TCR=06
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

python - "${INPUT_XVG}" "${OUTPUT_PNG}" "${EMAX}" <<'PY'
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

xvg_file = sys.argv[1]
out_png = sys.argv[2]
emax = float(sys.argv[3])

rows = []

with open(xvg_file, "r") as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("@"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        try:
            x = float(parts[0])
            y = float(parts[1])
            z = float(parts[2])
        except ValueError:
            continue
        rows.append((x, y, z))

if not rows:
    raise RuntimeError("No usable data found in CE2 XVG.")

rows = np.array(rows, dtype=float)

xvals = np.unique(rows[:, 0])
yvals = np.unique(rows[:, 1])

xvals.sort()
yvals.sort()

nx = len(xvals)
ny = len(yvals)

# Start with NaN everywhere.
# Any bin that never appears in the rectangular x-y grid will remain NaN
# and therefore be displayed as white.
grid = np.full((nx, ny), np.nan, dtype=float)

x_index = {v: i for i, v in enumerate(xvals)}
y_index = {v: i for i, v in enumerate(yvals)}

for x, y, z in rows:
    grid[x_index[x], y_index[y]] = z

# IMPORTANT:
#   - DO NOT replace NaN with EMAX
#   - DO NOT mask bins just because they equal EMAX
#
# Only clip finite values into [0, EMAX].
finite = np.isfinite(grid)
grid[finite] = np.clip(grid[finite], 0.0, emax)

# Mask only the truly absent / invalid bins.
masked = np.ma.masked_invalid(grid)

dx = np.median(np.diff(xvals)) if len(xvals) > 1 else 1.0
dy = np.median(np.diff(yvals)) if len(yvals) > 1 else 1.0

xmin = xvals[0]
xmax = xvals[-1] + dx
ymin = yvals[0]
ymax = yvals[-1] + dy

cmap = plt.cm.jet.copy()
cmap.set_bad("white")   # absent / NaN bins appear white

fig, ax = plt.subplots(figsize=(10, 8))
fig.patch.set_facecolor("white")
ax.set_facecolor("white")

im = ax.imshow(
    masked.T,
    origin="lower",
    aspect="auto",
    extent=[xmin, xmax, ymin, ymax],
    interpolation="nearest",
    cmap=cmap,
    vmin=0.0,
    vmax=emax
)

ax.set_xlabel("Rewrapped global docking crossing angle (deg)", fontsize=15)
ax.set_ylabel("Distance (A)", fontsize=15)
ax.set_title("Crossing Angle vs TCR-pMHC COM Distance", fontsize=18)

cbar = fig.colorbar(im, ax=ax)
cbar.set_label("Relative free energy (kcal/mol)", fontsize=14)

n_total = grid.size
n_absent = np.count_nonzero(~np.isfinite(grid))
n_present = np.count_nonzero(np.isfinite(grid))
n_emax = np.count_nonzero(np.isfinite(grid) & (np.abs(grid - emax) < 1e-8))

print(f"Total grid bins: {n_total}")
print(f"Present bins:    {n_present}")
print(f"Absent bins:     {n_absent}")
print(f"Finite EMAX bins:{n_emax}")

fig.tight_layout()
fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

print(f"Saved: {out_png}")
PY

echo
echo "Done:"
echo "  ${OUTPUT_PNG}"
