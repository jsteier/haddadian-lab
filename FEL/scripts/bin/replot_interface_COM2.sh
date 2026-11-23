#!/bin/bash
# =============================================================================
# replot_interface_RMSD_vs_TCR_MHC_COM.sh
#
# FORMAT-ONLY REPLOT OF THE EXISTING FINAL CE2 FEL
#
# This version is intentionally simple:
#   - reads ONLY the existing final CE2 .xvg
#   - does NOT read the raw RMSD/COM coordinate file
#   - does NOT reconstruct occupancy
#   - does NOT apply an additional frame-count cutoff
#   - does NOT rerun or modify PyReweighting
#   - does NOT change the x/y range
#   - does NOT change the 0-40 kcal/mol energy scale
#
# It simply changes how the already-calculated CE2 surface is rendered.
#
# Run from the FEL/scripts directory:
#   bash replot_interface_RMSD_vs_TCR_MHC_COM.sh 06 1
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# USER INPUT
# -----------------------------------------------------------------------------

TCR="${1:-06}"
TRIAL="${2:-1}"

# Keep identical across every TCR.
EMAX=40

# Display-only controls.
# These affect appearance only, not the calculated free energies.
SMOOTH_SIGMA=0.55
UPSAMPLE=8
FILL_STEP=0.5

# Pixels exactly at the original maximum/background value are treated as white.
# A tiny numerical tolerance is used only to catch floating-point rounding.
BACKGROUND_TOL=0.000001

# -----------------------------------------------------------------------------
# PATHS
# -----------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FEL_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

SYSTEM_DIR="${FEL_DIR}/systems/${TCR}_${TRIAL}"
RESULTS_DIR="${SYSTEM_DIR}/results/Interface_RMSD_vs_TCR_MHC_COM"

FINAL_PREFIX="${TCR}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_COM_FES_CE2"
FINAL_XVG="${RESULTS_DIR}/${FINAL_PREFIX}.xvg"

OUTPUT_DIR="${RESULTS_DIR}/formatted_FEL"
OUTPUT_PNG="${OUTPUT_DIR}/${FINAL_PREFIX}_formatted.png"

# -----------------------------------------------------------------------------
# CHECK INPUT
# -----------------------------------------------------------------------------

if [[ ! -f "${FINAL_XVG}" ]]; then
    echo "ERROR: final CE2 XVG was not found:"
    echo "  ${FINAL_XVG}"
    exit 1
fi

mkdir -p "${OUTPUT_DIR}"

echo "============================================================"
echo "Replotting existing CE2 FEL"
echo "============================================================"
echo "TCR/trial : ${TCR}_${TRIAL}"
echo "Input     : ${FINAL_XVG}"
echo "Output    : ${OUTPUT_PNG}"
echo "Energy    : 0-${EMAX} kcal/mol"
echo
echo "No FEL calculation will be rerun or modified."
echo "============================================================"

# -----------------------------------------------------------------------------
# PLOT EXISTING XVG
# -----------------------------------------------------------------------------

python - \
    "${FINAL_XVG}" \
    "${OUTPUT_PNG}" \
    "${EMAX}" \
    "${SMOOTH_SIGMA}" \
    "${UPSAMPLE}" \
    "${FILL_STEP}" \
    "${BACKGROUND_TOL}" <<'PY'

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
from scipy.ndimage import gaussian_filter, zoom


# =============================================================================
# SETTINGS
# =============================================================================

xvg_file = sys.argv[1]
output_png = sys.argv[2]

emax = float(sys.argv[3])
smooth_sigma = float(sys.argv[4])
upsample = int(sys.argv[5])
fill_step = float(sys.argv[6])
background_tol = float(sys.argv[7])


# =============================================================================
# READ EXISTING CE2 XVG
# =============================================================================

rows = []

with open(xvg_file, "r", encoding="utf-8") as handle:
    for line in handle:
        line = line.strip()

        if not line:
            continue

        if line.startswith("#") or line.startswith("@"):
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
    raise RuntimeError(
        "No usable X/Y/free-energy rows were found in the CE2 XVG."
    )


rows = np.asarray(rows, dtype=float)

x_values = np.unique(rows[:, 0])
y_values = np.unique(rows[:, 1])

x_values.sort()
y_values.sort()

if len(x_values) < 2 or len(y_values) < 2:
    raise RuntimeError(
        "The CE2 XVG does not contain a complete 2D grid."
    )


# =============================================================================
# BUILD PMF GRID
# =============================================================================

pmf = np.full(
    (len(x_values), len(y_values)),
    np.nan,
    dtype=float,
)

x_lookup = {
    float(value): index
    for index, value in enumerate(x_values)
}

y_lookup = {
    float(value): index
    for index, value in enumerate(y_values)
}

for x, y, z in rows:
    pmf[
        x_lookup[float(x)],
        y_lookup[float(y)],
    ] = z


# =============================================================================
# BASIC DIAGNOSTICS
# =============================================================================

finite_original = np.isfinite(pmf)

if not np.any(finite_original):
    raise RuntimeError(
        "The CE2 XVG contains no finite free-energy values."
    )

finite_values = pmf[finite_original]

print("")
print("CE2 XVG diagnostics")
print("-------------------")
print(f"Grid size:              {pmf.shape[0]} x {pmf.shape[1]}")
print(f"Finite bins:            {int(np.sum(finite_original))}")
print(f"Minimum finite energy:  {np.min(finite_values):.6f}")
print(f"Maximum finite energy:  {np.max(finite_values):.6f}")


# =============================================================================
# DEFINE ONLY THE EXISTING BACKGROUND
#
# We do NOT reconstruct occupancy and do NOT impose a new cutoff.
#
# Background is:
#   1. NaN/non-finite values already present in the XVG, OR
#   2. values equal to the fixed EMAX/background plateau.
#
# Every finite value below EMAX is retained.
# =============================================================================

background = (
    ~np.isfinite(pmf)
    | (pmf >= (emax - background_tol))
)

basin = ~background

print(f"Background bins:        {int(np.sum(background))}")
print(f"Retained basin bins:    {int(np.sum(basin))}")

if not np.any(basin):
    raise RuntimeError(
        "\nEvery CE2 grid value is currently being classified as background.\n"
        "This means the final XVG itself does not contain finite values below "
        f"{emax} kcal/mol.\n"
        "Check the diagnostics printed above."
    )


# =============================================================================
# MASK-AWARE SMOOTHING
#
# Only the existing basin contributes to smoothing.
# White/background pixels do not act like zero-energy data.
# =============================================================================

values = np.where(
    basin,
    pmf,
    0.0,
)

weights = basin.astype(float)

if smooth_sigma > 0.0:
    smooth_values = gaussian_filter(
        values,
        sigma=smooth_sigma,
        mode="nearest",
    )

    smooth_weights = gaussian_filter(
        weights,
        sigma=smooth_sigma,
        mode="nearest",
    )
else:
    smooth_values = values
    smooth_weights = weights


smoothed = np.full_like(
    pmf,
    np.nan,
    dtype=float,
)

supported = smooth_weights > 1.0e-8

smoothed[supported] = (
    smooth_values[supported]
    / smooth_weights[supported]
)

smoothed = np.clip(
    smoothed,
    0.0,
    emax,
)


# =============================================================================
# HIGH-RESOLUTION DISPLAY
#
# This is rendering only.
# It does not change the stored PMF or the physical energy scale.
# =============================================================================

surface = zoom(
    smoothed,
    zoom=upsample,
    order=3,
    mode="nearest",
    prefilter=True,
)

support = zoom(
    smooth_weights,
    zoom=upsample,
    order=1,
    mode="nearest",
    prefilter=False,
)

surface = np.clip(
    surface,
    0.0,
    emax,
)

# Very permissive support mask:
# this keeps the smoothed basin border instead of aggressively cropping it.
display_mask = (
    (support <= 1.0e-8)
    | ~np.isfinite(surface)
)

surface = np.ma.array(
    surface,
    mask=display_mask,
)


# =============================================================================
# AXIS EXTENT
#
# Preserve the existing CE2 grid extent.
# =============================================================================

dx = float(
    np.median(
        np.diff(x_values)
    )
)

dy = float(
    np.median(
        np.diff(y_values)
    )
)

x_min = float(x_values[0])
x_max = float(x_values[-1] + dx)

y_min = float(y_values[0])
y_max = float(y_values[-1] + dy)


# =============================================================================
# PLOT
# =============================================================================

x_high = np.linspace(
    x_min,
    x_max,
    surface.shape[0],
)

y_high = np.linspace(
    y_min,
    y_max,
    surface.shape[1],
)

X, Y = np.meshgrid(
    x_high,
    y_high,
    indexing="ij",
)

levels = np.arange(
    0.0,
    emax + fill_step,
    fill_step,
)

cmap = plt.cm.jet.copy()
cmap.set_bad("white")

fig, ax = plt.subplots(
    figsize=(10.8, 8.4)
)

filled = ax.contourf(
    X,
    Y,
    surface,
    levels=levels,
    cmap=cmap,
    vmin=0.0,
    vmax=emax,
    antialiased=True,
)

# Keep the exact existing axis extent.
ax.set_xlim(
    x_min,
    x_max,
)

ax.set_ylim(
    y_min,
    y_max,
)

ax.set_xlabel(
    r"Interface backbone RMSD ($\AA$)",
    fontsize=17,
)

ax.set_ylabel(
    r"TCR-MHC interface COM distance ($\AA$)",
    fontsize=17,
)

ax.set_title(
    "Interface RMSD vs TCR-MHC Interface COM Distance",
    fontsize=20,
    pad=12,
)

ax.tick_params(
    axis="both",
    labelsize=13,
)

colorbar = fig.colorbar(
    filled,
    ax=ax,
    ticks=np.linspace(
        0.0,
        emax,
        5,
    ),
    fraction=0.046,
    pad=0.04,
)

colorbar.set_label(
    "Relative free energy (kcal/mol)",
    fontsize=16,
)

colorbar.ax.tick_params(
    labelsize=13,
)

fig.tight_layout()

fig.savefig(
    output_png,
    dpi=350,
    bbox_inches="tight",
    facecolor="white",
)

plt.close(fig)


# =============================================================================
# SUMMARY
# =============================================================================

print("")
print("Replot complete.")
print(f"Energy scale:           0-{emax} kcal/mol")
print(
    "Axis extent:           "
    f"X {x_min:.3f} to {x_max:.3f}; "
    f"Y {y_min:.3f} to {y_max:.3f}"
)
print(f"Smoothing sigma:        {smooth_sigma}")
print(f"Upsample factor:        {upsample}")
print(f"Saved:                  {output_png}")
print("")
print("The original CE2 XVG was not changed.")

PY

echo
echo "DONE"
echo "Formatted FEL:"
echo "  ${OUTPUT_PNG}"

