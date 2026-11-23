#!/bin/bash
# =============================================================================
# replot_interface_RMSD_vs_TCR_MHC_COM_fixed.sh
#
# FORMAT-ONLY REPLOT OF THE EXISTING FINAL CE2 FEL
#
# This script:
#   - reads ONLY the existing final CE2 .xvg
#   - does NOT rerun PyReweighting
#   - does NOT modify the .xvg
#   - does NOT change the axis extent
#   - does NOT change the 0-40 kcal/mol energy scale
#
# FIX IN THIS VERSION
#   High-resolution interpolation is performed on the weighted numerator and
#   support denominator SEPARATELY. NaN values are never passed into scipy.zoom,
#   so the whole interpolated surface cannot accidentally become NaN/blank.
#
# Run from FEL/scripts:
#   bash replot_interface_RMSD_vs_TCR_MHC_COM_fixed.sh 06 1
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
SMOOTH_SIGMA=0.87
UPSAMPLE=6

# Very permissive support threshold so the basin edge is not cropped harshly.
SUPPORT_THRESHOLD=0.0001

# Optional subtle contour lines.
DRAW_CONTOURS="no"
CONTOUR_STEP=2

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
OUTPUT_PNG="${OUTPUT_DIR}/${FINAL_PREFIX}_formatted_fixed.png"

if [[ ! -f "${FINAL_XVG}" ]]; then
    echo "ERROR: CE2 XVG not found:"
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
echo "============================================================"

python - \
    "${FINAL_XVG}" \
    "${OUTPUT_PNG}" \
    "${EMAX}" \
    "${SMOOTH_SIGMA}" \
    "${UPSAMPLE}" \
    "${SUPPORT_THRESHOLD}" \
    "${DRAW_CONTOURS}" \
    "${CONTOUR_STEP}" <<'PY'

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
support_threshold = float(sys.argv[6])
draw_contours = sys.argv[7].lower() == "yes"
contour_step = float(sys.argv[8])


# =============================================================================
# READ EXISTING CE2 XVG
# =============================================================================

rows = []

with open(xvg_file, "r", encoding="utf-8") as handle:
    for line in handle:
        text = line.strip()

        if not text:
            continue

        if text.startswith("#") or text.startswith("@"):
            continue

        fields = text.split()

        if len(fields) < 3:
            continue

        try:
            x = float(fields[0])
            y = float(fields[1])
            energy = float(fields[2])
        except ValueError:
            continue

        rows.append((x, y, energy))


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
# REBUILD THE EXISTING PMF GRID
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

for x, y, energy in rows:
    pmf[
        x_lookup[float(x)],
        y_lookup[float(y)],
    ] = energy


finite = np.isfinite(pmf)

if not np.any(finite):
    raise RuntimeError(
        "The CE2 XVG contains no finite PMF values."
    )

finite_values = pmf[finite]

print("")
print("CE2 input diagnostics")
print("---------------------")
print(f"Grid size:             {pmf.shape[0]} x {pmf.shape[1]}")
print(f"Finite bins:           {int(np.sum(finite))}")
print(f"Minimum energy:        {np.min(finite_values):.6f}")
print(f"Maximum energy:        {np.max(finite_values):.6f}")


# =============================================================================
# IDENTIFY THE EXISTING BASIN
#
# Background:
#   - NaN/non-finite values already present in the XVG
#   - values at the fixed 40 kcal/mol display ceiling
#
# Every finite value below 40 is retained.
# =============================================================================

background = (
    ~np.isfinite(pmf)
    | (pmf >= (emax - 1.0e-8))
)

basin = ~background

print(f"Background bins:       {int(np.sum(background))}")
print(f"Visible basin bins:    {int(np.sum(basin))}")

if not np.any(basin):
    raise RuntimeError(
        "No CE2 values below EMAX were found."
    )


# =============================================================================
# MASK-AWARE SMOOTHING
#
# IMPORTANT:
# We do NOT create a smoothed array containing NaNs and then interpolate it.
#
# Instead:
#   numerator   = smoothed energy contribution
#   denominator = smoothed basin support
#
# Both arrays contain only finite numbers.
# =============================================================================

value_source = np.where(
    basin,
    pmf,
    0.0,
)

weight_source = basin.astype(float)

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


# =============================================================================
# HIGH-RESOLUTION INTERPOLATION
#
# FIX:
# Upsample numerator and denominator separately.
# No NaN-containing array is passed into zoom().
# =============================================================================

numerator_high = zoom(
    numerator,
    zoom=upsample,
    order=3,
    mode="nearest",
    prefilter=True,
)

denominator_high = zoom(
    denominator,
    zoom=upsample,
    order=3,
    mode="nearest",
    prefilter=True,
)

# Numerical interpolation can produce tiny negative support values.
denominator_high = np.clip(
    denominator_high,
    0.0,
    None,
)

surface_high = np.full(
    numerator_high.shape,
    np.nan,
    dtype=float,
)

supported = denominator_high >= support_threshold

surface_high[supported] = (
    numerator_high[supported]
    / denominator_high[supported]
)

surface_high[supported] = np.clip(
    surface_high[supported],
    0.0,
    emax,
)

display_mask = (
    ~supported
    | ~np.isfinite(surface_high)
)

surface = np.ma.array(
    surface_high,
    mask=display_mask,
)

visible_pixels = int(
    np.count_nonzero(
        ~np.ma.getmaskarray(surface)
    )
)

masked_pixels = int(
    np.count_nonzero(
        np.ma.getmaskarray(surface)
    )
)

print(f"High-res visible pixels: {visible_pixels}")
print(f"High-res masked pixels:  {masked_pixels}")

if visible_pixels == 0:
    raise RuntimeError(
        "The high-resolution surface still contains no visible pixels. "
        "This should not occur with the weighted interpolation fix."
    )


# =============================================================================
# AXIS EXTENT
#
# Preserve the exact existing CE2 grid extent.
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
#
# imshow is used because it handles irregular masked FEL basins reliably.
# Bicubic interpolation is visual only.
# =============================================================================

cmap = plt.cm.jet.copy()
cmap.set_bad("white")

fig, ax = plt.subplots(
    figsize=(10.8, 8.4)
)

image = ax.imshow(
    surface.T,
    extent=[
        x_min,
        x_max,
        y_min,
        y_max,
    ],
    origin="lower",
    aspect="auto",
    interpolation="bicubic",
    cmap=cmap,
    vmin=0.0,
    vmax=emax,
)


# =============================================================================
# OPTIONAL CONTOUR LINES
# =============================================================================

if draw_contours:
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

    contour_levels = np.arange(
        contour_step,
        emax,
        contour_step,
    )

    try:
        ax.contour(
            x_high,
            y_high,
            surface.T,
            levels=contour_levels,
            colors="black",
            linewidths=0.30,
            alpha=0.20,
        )
    except (ValueError, TypeError):
        pass


# =============================================================================
# FORMATTING
# =============================================================================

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
print(f"Energy scale:          0-{emax} kcal/mol")
print(
    "Axis extent:          "
    f"X {x_min:.3f} to {x_max:.3f}; "
    f"Y {y_min:.3f} to {y_max:.3f}"
)
print(f"Smoothing sigma:       {smooth_sigma}")
print(f"Upsample factor:       {upsample}")
print(f"Support threshold:     {support_threshold}")
print(f"Saved:                 {output_png}")
print("")
print("The original CE2 XVG was not modified.")

PY

echo
echo "DONE"
echo "Formatted FEL:"
echo "  ${OUTPUT_PNG}"

