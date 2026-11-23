#!/bin/bash
# =============================================================================
# replot_interface_RMSD_vs_TCR_MHC_COM.sh
#
# PURPOSE
#   Make a prettier PNG from the EXISTING final interface-RMSD-vs-TCR-MHC-COM
#   FEL produced by run_interface_RMSD_vs_TCR_MHC_COM.sh.
#
# IMPORTANT
#   - Does NOT rerun PyReweighting.
#   - Does NOT modify weights.dat.
#   - Does NOT modify the .xvg file.
#   - Does NOT overwrite your original FEL outputs.
#   - Uses the SAME final CE2 FEL that your original workflow uses.
#
# FINAL FEL INPUT USED
#   ../systems/${TCR}_${TRIAL}/results/Interface_RMSD_vs_TCR_MHC_COM/
#       ${TCR}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_COM_FES_CE2.xvg
#
# USAGE
#   bash replot_interface_RMSD_vs_TCR_MHC_COM.sh 06 1
#
#   If no arguments are given, the defaults below are used.
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# USER CONTROLS
# -----------------------------------------------------------------------------

TCR="${1:-06}"
TRIAL="${2:-1}"

# Keep these identical across all TCRs for consistent comparison.
EMAX=40
CUTOFF=10

# Display-only settings. These DO NOT change the FEL calculation.
SMOOTH_SIGMA=0.55
UPSAMPLE=8
EDGE_SUPPORT=0.01
FILL_STEP=0.5

# Optional contour lines on top of the filled surface.
DRAW_CONTOUR_LINES="no"
LINE_STEP=5

# -----------------------------------------------------------------------------
# PATHS
# -----------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FEL_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
SYSTEM_DIR="${FEL_DIR}/systems/${TCR}_${TRIAL}"
RESULTS_DIR="${SYSTEM_DIR}/results/Interface_RMSD_vs_TCR_MHC_COM"

FINAL_PREFIX="${TCR}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_COM_FES_CE2"
FINAL_XVG="${RESULTS_DIR}/${FINAL_PREFIX}.xvg"

COORD_NAME="${TCR}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat"
COORD_FILE="$(find "${SYSTEM_DIR}" -type f -name "${COORD_NAME}" -print -quit)"

OUTPUT_DIR="${RESULTS_DIR}/formatted_FEL"
OUTPUT_PNG="${OUTPUT_DIR}/${FINAL_PREFIX}_formatted.png"

# -----------------------------------------------------------------------------
# CHECKS
# -----------------------------------------------------------------------------

if [[ ! -d "${SYSTEM_DIR}" ]]; then
    echo "ERROR: system directory not found:"
    echo "  ${SYSTEM_DIR}"
    exit 1
fi

if [[ ! -f "${FINAL_XVG}" ]]; then
    echo "ERROR: final CE2 XVG not found:"
    echo "  ${FINAL_XVG}"
    echo
    echo "This script expects the exact output naming from"
    echo "run_interface_RMSD_vs_TCR_MHC_COM.sh:"
    echo "  ${FINAL_PREFIX}.xvg"
    exit 1
fi

if [[ -z "${COORD_FILE}" ]]; then
    echo "ERROR: coordinate file not found:"
    echo "  ${COORD_NAME}"
    echo "under:"
    echo "  ${SYSTEM_DIR}"
    exit 1
fi

mkdir -p "${OUTPUT_DIR}"

echo "============================================================"
echo "Formatting existing final interface RMSD vs COM FEL"
echo "============================================================"
echo "TCR/trial : ${TCR}_${TRIAL}"
echo "Input XVG : ${FINAL_XVG}"
echo "Coords    : ${COORD_FILE}"
echo "Output    : ${OUTPUT_PNG}"
echo "Scale     : 0-${EMAX} kcal/mol"
echo "Cutoff    : ${CUTOFF}"
echo "============================================================"

# -----------------------------------------------------------------------------
# FORMAT EXISTING FEL ONLY
# -----------------------------------------------------------------------------

python - \
    "${FINAL_XVG}" \
    "${COORD_FILE}" \
    "${OUTPUT_PNG}" \
    "${EMAX}" \
    "${CUTOFF}" \
    "${SMOOTH_SIGMA}" \
    "${UPSAMPLE}" \
    "${EDGE_SUPPORT}" \
    "${FILL_STEP}" \
    "${DRAW_CONTOUR_LINES}" \
    "${LINE_STEP}" <<'PY'
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
from scipy.ndimage import gaussian_filter, zoom


# =============================================================================
# INPUTS
# =============================================================================

xvg_file = sys.argv[1]
coord_file = sys.argv[2]
output_png = sys.argv[3]

emax = float(sys.argv[4])
cutoff = int(sys.argv[5])

smooth_sigma = float(sys.argv[6])
upsample = int(sys.argv[7])
edge_support = float(sys.argv[8])

fill_step = float(sys.argv[9])
draw_contour_lines = sys.argv[10].lower() == "yes"
line_step = float(sys.argv[11])


# =============================================================================
# READ FINAL CE2 XVG
# =============================================================================

rows = []

with open(xvg_file, "r", encoding="utf-8") as handle:
    for line in handle:
        text = line.strip()

        if not text:
            continue
        if text.startswith("#") or text.startswith("@"):
            continue

        parts = text.split()
        if len(parts) < 3:
            continue

        try:
            x_val = float(parts[0])
            y_val = float(parts[1])
            z_val = float(parts[2])
        except ValueError:
            continue

        rows.append((x_val, y_val, z_val))

if not rows:
    raise RuntimeError(
        "No usable X/Y/PMF rows were found in the final CE2 XVG."
    )

rows = np.asarray(rows, dtype=float)

x_values = np.unique(rows[:, 0])
y_values = np.unique(rows[:, 1])

x_values.sort()
y_values.sort()

if len(x_values) < 2 or len(y_values) < 2:
    raise RuntimeError(
        "The XVG does not contain a full 2D grid."
    )

dx = float(np.median(np.diff(x_values)))
dy = float(np.median(np.diff(y_values)))

x_edges = np.concatenate([x_values, [x_values[-1] + dx]])
y_edges = np.concatenate([y_values, [y_values[-1] + dy]])

pmf = np.full((len(x_values), len(y_values)), np.nan, dtype=float)

x_lookup = {float(v): i for i, v in enumerate(x_values)}
y_lookup = {float(v): i for i, v in enumerate(y_values)}

for x_val, y_val, z_val in rows:
    pmf[x_lookup[float(x_val)], y_lookup[float(y_val)]] = z_val


# =============================================================================
# READ ORIGINAL 2-COLUMN COORDINATES
# =============================================================================

coords = np.loadtxt(coord_file, usecols=(0, 1), dtype=float)
coords = np.atleast_2d(coords)

if coords.shape[1] != 2:
    raise RuntimeError(
        "Coordinate file must contain exactly two numeric columns."
    )

if not np.all(np.isfinite(coords)):
    raise RuntimeError(
        "Coordinate file contains NaN or infinite values."
    )


# =============================================================================
# RECONSTRUCT OCCUPANCY ON THE SAME GRID
# =============================================================================

counts, _, _ = np.histogram2d(
    coords[:, 0],
    coords[:, 1],
    bins=(x_edges, y_edges),
)

if counts.shape != pmf.shape:
    raise RuntimeError(
        "Occupancy grid shape does not match PMF grid:\n"
        f"  occupancy shape = {counts.shape}\n"
        f"  PMF shape       = {pmf.shape}"
    )

sampled = counts >= cutoff

if not np.any(sampled):
    raise RuntimeError(
        "No bins meet the occupancy cutoff. "
        "Check that CUTOFF matches the original run."
    )


# =============================================================================
# PREPARE DISPLAY SURFACE
#
# Goal:
# - keep true background white
# - recover sampled border bins if they appear as NaN in the final XVG
# - smooth inside the basin only
# - create a higher-resolution display surface
# =============================================================================

display_pmf = pmf.copy()

# If a sampled bin is NaN, restore it to Emax for display only.
sampled_missing = sampled & ~np.isfinite(display_pmf)
display_pmf[sampled_missing] = emax

sampled_finite = sampled & np.isfinite(display_pmf)
display_pmf[sampled_finite] = np.clip(display_pmf[sampled_finite], 0.0, emax)

support_source = sampled_finite | sampled_missing

value_source = np.where(support_source, display_pmf, 0.0)
weight_source = support_source.astype(float)

if smooth_sigma > 0.0:
    numerator = gaussian_filter(
        value_source,
        sigma=smooth_sigma,
        mode="nearest",
    )
    denominator = gaussian_filter(
        weight_source,
        sigma=smooth_sigma,
        mode="nearest",
    )
else:
    numerator = value_source
    denominator = weight_source

smoothed = np.full_like(numerator, np.nan, dtype=float)
valid = denominator > 1.0e-12
smoothed[valid] = numerator[valid] / denominator[valid]
smoothed = np.clip(smoothed, 0.0, emax)

# High-resolution display-only surface
surface_high = zoom(
    smoothed,
    zoom=upsample,
    order=3,
    mode="nearest",
    prefilter=True,
)

support_high = zoom(
    denominator,
    zoom=upsample,
    order=1,
    mode="nearest",
    prefilter=False,
)

surface_high = np.clip(surface_high, 0.0, emax)

mask_high = (support_high < edge_support) | ~np.isfinite(surface_high)
surface_high = np.ma.array(surface_high, mask=mask_high)


# =============================================================================
# PLOT
# =============================================================================

x_min = float(x_edges[0])
x_max = float(x_edges[-1])
y_min = float(y_edges[0])
y_max = float(y_edges[-1])

x_high = np.linspace(x_min, x_max, surface_high.shape[0])
y_high = np.linspace(y_min, y_max, surface_high.shape[1])

X, Y = np.meshgrid(x_high, y_high, indexing="ij")

levels = np.arange(0.0, emax + fill_step, fill_step)
cmap = plt.cm.jet.copy()
cmap.set_bad("white")

fig, ax = plt.subplots(figsize=(10.8, 8.4))

filled = ax.contourf(
    X,
    Y,
    surface_high,
    levels=levels,
    cmap=cmap,
    vmin=0.0,
    vmax=emax,
    antialiased=True,
)

if draw_contour_lines:
    line_levels = np.arange(line_step, emax, line_step)
    ax.contour(
        X,
        Y,
        surface_high,
        levels=line_levels,
        colors="black",
        linewidths=0.45,
        alpha=0.28,
    )

ax.set_xlim(x_min, x_max)
ax.set_ylim(y_min, y_max)

ax.set_xlabel(r"Interface backbone RMSD ($\AA$)", fontsize=17)
ax.set_ylabel(r"TCR-MHC interface COM distance ($\AA$)", fontsize=17)
ax.set_title("Interface RMSD vs TCR-MHC Interface COM Distance", fontsize=20, pad=12)
ax.tick_params(axis="both", labelsize=13)

cbar = fig.colorbar(
    filled,
    ax=ax,
    ticks=np.linspace(0.0, emax, 5),
    fraction=0.046,
    pad=0.04,
)
cbar.set_label("Relative free energy (kcal/mol)", fontsize=16)
cbar.ax.tick_params(labelsize=13)

fig.tight_layout()
fig.savefig(output_png, dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig)


# =============================================================================
# SUMMARY
# =============================================================================

print("")
print("Formatted FEL complete.")
print(f"Original PMF grid:          {pmf.shape[0]} x {pmf.shape[1]}")
print(f"Coordinate frames:          {len(coords)}")
print(f"Bins meeting cutoff:        {int(np.sum(sampled))}")
print(f"Recovered Emax border bins: {int(np.sum(sampled_missing))}")
print(f"Display smoothing sigma:    {smooth_sigma}")
print(f"Display upsample factor:    {upsample}")
print(f"Display edge support:       {edge_support}")
print(f"Energy scale:               0-{emax} kcal/mol")
print(
    "Axis extent from XVG:      "
    f"X {x_min:.3f} to {x_max:.3f}; "
    f"Y {y_min:.3f} to {y_max:.3f}"
)
print(f"Saved:                      {output_png}")
print("")
print("Original PyReweighting outputs were not modified.")
PY

echo
echo "DONE"
echo "Formatted plot:"
echo "  ${OUTPUT_PNG}"

