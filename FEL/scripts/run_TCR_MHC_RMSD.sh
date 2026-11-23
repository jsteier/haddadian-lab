#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# run_TCR_vs_MHC_FEL.sh
#
# Runs ONE GaMD CE2-reweighted FEL for one TCR:
#
#   x = full TCR alpha+beta backbone RMSD
#   y = full MHC alpha+beta backbone RMSD
#
# This uses the same PyReweighting + smooth-plotting workflow as the existing
# CDR-vs-peptide FEL pipeline.
#
# Usage:
#
#   bash run_TCR_vs_MHC_FEL.sh /full/path/to/FEL 06 1
#
# From FEL/scripts:
#
#   bash run_TCR_vs_MHC_FEL.sh .. 06 1
#
# To run all 11 after validating one:
#
#   for tcr in 06 07 08 09 10 11 12 13 14 15 16; do
#       bash run_TCR_vs_MHC_FEL.sh .. "$tcr" 1
#   done
# =============================================================================


# -----------------------------------------------------------------------------
# ARGUMENTS / PATHS
# -----------------------------------------------------------------------------

FEL_ROOT="${1:?Provide the FEL root directory.}"
TCR="${2:?Provide the TCR ID, such as 06.}"
TRIAL="${3:?Provide the trial ID, such as 1.}"

FEL_ROOT="$(
    cd "${FEL_ROOT}"
    pwd
)"

SCRIPT_DIR="${FEL_ROOT}/scripts"
SYSTEM_DIR="${FEL_ROOT}/systems/${TCR}_${TRIAL}"

INPUT_DIR="${SYSTEM_DIR}/inputs"
COORDINATE_DIR="${SYSTEM_DIR}/coordinates"
RESULT_DIR="${SYSTEM_DIR}/results/TCR_vs_MHC"
LOG_DIR="${SYSTEM_DIR}/logs"

PYREWEIGHTING_SCRIPT="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed.py"
SMOOTH_PLOTTER="${SCRIPT_DIR}/plot_single_smooth_fel.py"

INPUT_FILE="${COORDINATE_DIR}/${TCR}_${TRIAL}_TCR_vs_MHC_RMSD.dat"
WEIGHT_FILE="${INPUT_DIR}/weights.dat"

if [[ ! -f "${WEIGHT_FILE}" && -f "${INPUT_DIR}/weights_test.dat" ]]; then
    WEIGHT_FILE="${INPUT_DIR}/weights_test.dat"
fi


# -----------------------------------------------------------------------------
# ANALYSIS SETTINGS
# -----------------------------------------------------------------------------

TEMPERATURE=300

# Same pilot binning used in the current final FEL workflow.
DISC_X=0.30
DISC_Y=0.30

HISTOGRAM_CUTOFF=5

ENERGY_MIN=0
ENERGY_MAX=40

SMOOTH_SIGMA=1.5
SMOOTH_LEVELS=200
SMOOTH_SUPPORT_THRESHOLD=0.15


# -----------------------------------------------------------------------------
# SHARED AXIS LIMITS
#
# IMPORTANT:
# Use the SAME X/Y limits for all 11 TCRs in the final comparison.
#
# These are intentionally generous pilot values. The script prints the
# observed range. After all coordinate files have been generated, tighten
# these values to one common range that contains every TCR.
# -----------------------------------------------------------------------------

X_MIN=0
X_MAX=30

Y_MIN=0
Y_MAX=8


# -----------------------------------------------------------------------------
# VALIDATION
# -----------------------------------------------------------------------------

for required_file in \
    "${PYREWEIGHTING_SCRIPT}" \
    "${SMOOTH_PLOTTER}" \
    "${INPUT_FILE}" \
    "${WEIGHT_FILE}"
do
    if [[ ! -f "${required_file}" ]]; then
        echo "ERROR: Required file not found:"
        echo "  ${required_file}"
        exit 1
    fi
done

python - <<'PY'
import matplotlib
import numpy
import scipy
print("Python dependencies available.")
PY

mkdir -p \
    "${RESULT_DIR}" \
    "${LOG_DIR}"

coordinate_rows="$(
    grep -v '^[[:space:]]*#' "${INPUT_FILE}" |
    awk 'NF >= 2 {count++} END {print count+0}'
)"

weight_rows="$(
    awk 'NF >= 3 {count++} END {print count+0}' "${WEIGHT_FILE}"
)"

echo
echo "============================================================"
echo "TCR/trial       : ${TCR}_${TRIAL}"
echo "Coordinate rows : ${coordinate_rows}"
echo "Weight rows     : ${weight_rows}"
echo "============================================================"
echo

if [[ "${coordinate_rows}" -ne "${weight_rows}" ]]; then
    echo "ERROR: Coordinate and weight row counts differ."
    echo "They must represent exactly the same frames in the same order."
    exit 1
fi


# -----------------------------------------------------------------------------
# OBSERVED RANGE CHECK
# -----------------------------------------------------------------------------

read -r observed_x_min observed_x_max observed_y_min observed_y_max < <(
    grep -v '^[[:space:]]*#' "${INPUT_FILE}" |
    awk '
        NF >= 2 {
            if (n == 0 || $1 < xmin) xmin = $1
            if (n == 0 || $1 > xmax) xmax = $1
            if (n == 0 || $2 < ymin) ymin = $2
            if (n == 0 || $2 > ymax) ymax = $2
            n++
        }
        END {
            print xmin, xmax, ymin, ymax
        }
    '
)

echo "Observed TCR RMSD range : ${observed_x_min} to ${observed_x_max} A"
echo "Observed MHC RMSD range : ${observed_y_min} to ${observed_y_max} A"
echo "Configured x range      : ${X_MIN} to ${X_MAX} A"
echo "Configured y range      : ${Y_MIN} to ${Y_MAX} A"
echo

if ! awk \
    -v xmin="${observed_x_min}" \
    -v xmax="${observed_x_max}" \
    -v ymin="${observed_y_min}" \
    -v ymax="${observed_y_max}" \
    -v xlo="${X_MIN}" \
    -v xhi="${X_MAX}" \
    -v ylo="${Y_MIN}" \
    -v yhi="${Y_MAX}" \
    'BEGIN { if (xmin < xlo || xmax > xhi || ymin < ylo || ymax > yhi) exit 1 }'
then
    echo "ERROR: Observed RMSD values fall outside configured axes."
    echo "Increase X_MAX and/or Y_MAX near the top of this script."
    exit 1
fi


# -----------------------------------------------------------------------------
# RUN CE2 REWEIGHTING
# -----------------------------------------------------------------------------

LOG_FILE="${LOG_DIR}/${TCR}_${TRIAL}_TCR_vs_MHC_reweight.log"
FINAL_PREFIX="${TCR}_${TRIAL}_TCR_vs_MHC_FES_CE2"

(
    cd "${RESULT_DIR}"

    local_input="$(basename "${INPUT_FILE}")"

    ln -sfn \
        "${INPUT_FILE}" \
        "${local_input}"

    rm -f \
        "${FINAL_PREFIX}.png" \
        "${FINAL_PREFIX}_raw.png" \
        "${FINAL_PREFIX}.xvg"

    python "${PYREWEIGHTING_SCRIPT}" \
        -input "${local_input}" \
        -weight "${WEIGHT_FILE}" \
        -job amdweight_CE \
        -T "${TEMPERATURE}" \
        -cutoff "${HISTOGRAM_CUTOFF}" \
        -discX "${DISC_X}" \
        -discY "${DISC_Y}" \
        -Xdim "${X_MIN}" "${X_MAX}" \
        -Ydim "${Y_MIN}" "${Y_MAX}" \
        -Emax "${ENERGY_MAX}" \
        -title "${TCR}_${TRIAL} TCR RMSD vs MHC RMSD" \
        -xlab "Full TCR alpha+beta backbone RMSD (A)" \
        -ylab "Full MHC alpha+beta backbone RMSD (A)" |
        tee "${LOG_FILE}"

    CE2_SOURCE="pmf-c2-${local_input}.xvg"

    if [[ ! -f "${CE2_SOURCE}" ]]; then
        echo "ERROR: Expected CE2 PMF file was not created:"
        echo "  ${RESULT_DIR}/${CE2_SOURCE}"
        exit 1
    fi

    mv -f \
        "${CE2_SOURCE}" \
        "${FINAL_PREFIX}.xvg"

    if [[ ! -f "2D_Free_energy_surface.png" ]]; then
        echo "ERROR: PyReweighting did not create its raw FEL PNG."
        exit 1
    fi

    mv -f \
        "2D_Free_energy_surface.png" \
        "${FINAL_PREFIX}_raw.png"

    python "${SMOOTH_PLOTTER}" \
        --input "${FINAL_PREFIX}.xvg" \
        --output "${FINAL_PREFIX}.png" \
        --title "${TCR}_${TRIAL} TCR RMSD vs MHC RMSD" \
        --xlabel "Full TCR alpha+beta backbone RMSD (A)" \
        --ylabel "Full MHC alpha+beta backbone RMSD (A)" \
        --xmin "${X_MIN}" \
        --xmax "${X_MAX}" \
        --ymin "${Y_MIN}" \
        --ymax "${Y_MAX}" \
        --vmin "${ENERGY_MIN}" \
        --vmax "${ENERGY_MAX}" \
        --sigma "${SMOOTH_SIGMA}" \
        --levels "${SMOOTH_LEVELS}" \
        --support-threshold "${SMOOTH_SUPPORT_THRESHOLD}"

    if [[ ! -f "${FINAL_PREFIX}.png" ]]; then
        echo "ERROR: Final smooth FEL plot was not created."
        exit 1
    fi

    # Keep CE1/CE3 as QC if PyReweighting generated them.
    if [[ -f "pmf-c1-${local_input}.xvg" ]]; then
        mv -f \
            "pmf-c1-${local_input}.xvg" \
            "${TCR}_${TRIAL}_TCR_vs_MHC_FES_CE1_QC.xvg"
    fi

    if [[ -f "pmf-c3-${local_input}.xvg" ]]; then
        mv -f \
            "pmf-c3-${local_input}.xvg" \
            "${TCR}_${TRIAL}_TCR_vs_MHC_FES_CE3_QC.xvg"
    fi

    if [[ -f "weights.png" ]]; then
        mv -f \
            "weights.png" \
            "${FINAL_PREFIX}_weights.png"
    fi
)


# -----------------------------------------------------------------------------
# FINISH
# -----------------------------------------------------------------------------

echo
echo "============================================================"
echo "TCR-vs-MHC FEL COMPLETE"
echo "============================================================"
echo "TCR/trial : ${TCR}_${TRIAL}"
echo
echo "Smooth FEL:"
echo "  ${RESULT_DIR}/${FINAL_PREFIX}.png"
echo
echo "Raw QC FEL:"
echo "  ${RESULT_DIR}/${FINAL_PREFIX}_raw.png"
echo
echo "Numerical CE2 grid:"
echo "  ${RESULT_DIR}/${FINAL_PREFIX}.xvg"
echo "============================================================"
