#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# run_7_CDR_vs_peptide_FEL.sh
#
# Run seven CE2 GaMD-reweighted FEL calculations for one TCR and automatically
# create seven separate smooth individual PNG figures.
#
# The original unsmoothed PyReweighting PNG is retained as:
#   *_FES_CE2_raw.png
#
# The smooth presentation figure is saved as:
#   *_FES_CE2.png
#
# Usage:
#   bash run_7_CDR_vs_peptide_FEL.sh /full/path/to/FEL 06 1
#
# From FEL/scripts, this is typically:
#   bash run_7_CDR_vs_peptide_FEL.sh .. 06 1
# =============================================================================


# -----------------------------------------------------------------------------
# ARGUMENTS AND PROJECT PATHS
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
RESULTS_DIR="${SYSTEM_DIR}/results"
LOG_DIR="${SYSTEM_DIR}/logs"

PYREWEIGHTING_SCRIPT="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed.py"
SMOOTH_PLOTTER="${SCRIPT_DIR}/plot_single_smooth_fel.py"

WEIGHT_FILE="${INPUT_DIR}/weights.dat"

if [[ ! -f "${WEIGHT_FILE}" && -f "${INPUT_DIR}/weights_test.dat" ]]; then
    WEIGHT_FILE="${INPUT_DIR}/weights_test.dat"
fi


# -----------------------------------------------------------------------------
# ANALYSIS SETTINGS
# -----------------------------------------------------------------------------

TEMPERATURE=300

# Histogram bin widths used for the actual CE2 reweighting.
DISC_X=0.30
DISC_Y=0.30

# Minimum number of frames required in a 2D histogram bin.
HISTOGRAM_CUTOFF=5

# One shared CE2 color scale across every TCR and coordinate.
ENERGY_MIN=0
ENERGY_MAX=40

# Smooth plotting is for presentation only. The XVG numerical values are not
# modified. Sigma is expressed in grid-cell units.
SMOOTH_SIGMA=1.2
SMOOTH_LEVELS=200
SMOOTH_SUPPORT_THRESHOLD=0.12

# -------------------------------------------------------------------------
# IMPORTANT: copy your final shared axis values into this block.
#
# The same peptide y-axis is used for all plots.
# The same x-axis for a given coordinate type is used across all TCRs.
# -------------------------------------------------------------------------

Y_MIN=0
Y_MAX=5

declare -A X_MIN_BY_COORDINATE=(
    [combined_CDR]=0
    [CDR1_alpha]=0
    [CDR2_alpha]=0
    [CDR3_alpha]=0
    [CDR1_beta]=0
    [CDR2_beta]=0
    [CDR3_beta]=0
)

# Replace these defaults with the final values already chosen from your
# global range summary.
declare -A X_MAX_BY_COORDINATE=(
    [combined_CDR]=10.50
    [CDR1_alpha]=10.50
    [CDR2_alpha]=11.50
    [CDR3_alpha]=9.50
    [CDR1_beta]=13.00
    [CDR2_beta]=13.50
    [CDR3_beta]=12.00
)

declare -A DISPLAY_LABEL_BY_COORDINATE=(
    [combined_CDR]="Combined six-loop CDR"
    [CDR1_alpha]="CDR1 alpha"
    [CDR2_alpha]="CDR2 alpha"
    [CDR3_alpha]="CDR3 alpha"
    [CDR1_beta]="CDR1 beta"
    [CDR2_beta]="CDR2 beta"
    [CDR3_beta]="CDR3 beta"
)

COORDINATES=(
    combined_CDR
    CDR1_alpha
    CDR2_alpha
    CDR3_alpha
    CDR1_beta
    CDR2_beta
    CDR3_beta
)


# -----------------------------------------------------------------------------
# VALIDATION
# -----------------------------------------------------------------------------

for required_file in \
    "${PYREWEIGHTING_SCRIPT}" \
    "${SMOOTH_PLOTTER}" \
    "${WEIGHT_FILE}"
do
    if [[ ! -f "${required_file}" ]]; then
        echo "ERROR: Required file was not found:"
        echo "  ${required_file}"
        exit 1
    fi
done

for required_directory in \
    "${SYSTEM_DIR}" \
    "${INPUT_DIR}" \
    "${COORDINATE_DIR}"
do
    if [[ ! -d "${required_directory}" ]]; then
        echo "ERROR: Required directory was not found:"
        echo "  ${required_directory}"
        exit 1
    fi
done

# Confirm the active Python environment has all required packages.
python - <<'PY'
import matplotlib
import numpy
import scipy
print("Python dependencies available.")
PY

mkdir -p "${RESULTS_DIR}" "${LOG_DIR}"

weight_rows="$(
    awk 'NF >= 3 {count++} END {print count+0}' "${WEIGHT_FILE}"
)"

if [[ "${weight_rows}" -eq 0 ]]; then
    echo "ERROR: Weight file contains no usable rows:"
    echo "  ${WEIGHT_FILE}"
    exit 1
fi

echo "============================================================"
echo "TCR/trial        : ${TCR}_${TRIAL}"
echo "Weight file      : ${WEIGHT_FILE}"
echo "Weight rows      : ${weight_rows}"
echo "Histogram cutoff : ${HISTOGRAM_CUTOFF}"
echo "Bin size         : ${DISC_X} A x ${DISC_Y} A"
echo "Energy scale     : ${ENERGY_MIN} to ${ENERGY_MAX} kcal/mol"
echo "Smooth sigma     : ${SMOOTH_SIGMA} grid cells"
echo "============================================================"


# -----------------------------------------------------------------------------
# RUN ALL SEVEN LANDSCAPES
# -----------------------------------------------------------------------------

completed=0

for coordinate_name in "${COORDINATES[@]}"; do

    input_file="${COORDINATE_DIR}/${TCR}_${TRIAL}_${coordinate_name}_vs_peptide_RMSD.dat"
    result_dir="${RESULTS_DIR}/${coordinate_name}"
    log_file="${LOG_DIR}/${TCR}_${TRIAL}_${coordinate_name}_reweight.log"

    mkdir -p "${result_dir}"

    if [[ ! -f "${input_file}" ]]; then
        echo "ERROR: Coordinate file not found:"
        echo "  ${input_file}"
        exit 1
    fi

    coordinate_rows="$(
        grep -v '^[[:space:]]*#' "${input_file}" |
        awk 'NF >= 2 {count++} END {print count+0}'
    )"

    if [[ "${coordinate_rows}" -ne "${weight_rows}" ]]; then
        echo "ERROR: Row mismatch for ${coordinate_name}."
        echo "Coordinate rows: ${coordinate_rows}"
        echo "Weight rows:     ${weight_rows}"
        echo "The files must represent the same frames in the same order."
        exit 1
    fi

    read -r observed_x_min observed_x_max observed_y_min observed_y_max < <(
        grep -v '^[[:space:]]*#' "${input_file}" |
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

    x_min="${X_MIN_BY_COORDINATE[$coordinate_name]}"
    x_max="${X_MAX_BY_COORDINATE[$coordinate_name]}"
    display_label="${DISPLAY_LABEL_BY_COORDINATE[$coordinate_name]}"

    echo
    echo "------------------------------------------------------------"
    echo "Coordinate       : ${coordinate_name}"
    echo "Observed x range : ${observed_x_min} to ${observed_x_max} A"
    echo "Observed y range : ${observed_y_min} to ${observed_y_max} A"
    echo "Configured x     : ${x_min} to ${x_max} A"
    echo "Configured y     : ${Y_MIN} to ${Y_MAX} A"
    echo "------------------------------------------------------------"

    # Midway uses mawk, so keep this condition on one line.
    if ! awk \
        -v xmin="${observed_x_min}" \
        -v xmax="${observed_x_max}" \
        -v ymin="${observed_y_min}" \
        -v ymax="${observed_y_max}" \
        -v xlo="${x_min}" \
        -v xhi="${x_max}" \
        -v ylo="${Y_MIN}" \
        -v yhi="${Y_MAX}" \
        'BEGIN { if (xmin < xlo || xmax > xhi || ymin < ylo || ymax > yhi) exit 1 }'
    then
        echo "ERROR: Observed values fall outside the configured axes."
        echo "Update the shared X/Y limits near the top of this script."
        exit 1
    fi

    (
        cd "${result_dir}"

        local_input="$(basename "${input_file}")"
        ln -sfn "${input_file}" "${local_input}"

        final_prefix="${TCR}_${TRIAL}_${coordinate_name}_vs_peptide_FES_CE2"

        # Prevent a failed rerun from leaving a stale primary figure.
        rm -f \
            "${final_prefix}.png" \
            "${final_prefix}_raw.png" \
            "${final_prefix}.xvg"

        python "${PYREWEIGHTING_SCRIPT}" \
            -input "${local_input}" \
            -weight "${WEIGHT_FILE}" \
            -job amdweight_CE \
            -T "${TEMPERATURE}" \
            -cutoff "${HISTOGRAM_CUTOFF}" \
            -discX "${DISC_X}" \
            -discY "${DISC_Y}" \
            -Xdim "${x_min}" "${x_max}" \
            -Ydim "${Y_MIN}" "${Y_MAX}" \
            -Emax "${ENERGY_MAX}" \
            -title "${TCR}_${TRIAL} ${display_label} RMSD vs peptide RMSD" \
            -xlab "${display_label} backbone RMSD (A)" \
            -ylab "Peptide backbone RMSD (A)" |
            tee "${log_file}"

        ce2_source="pmf-c2-${local_input}.xvg"

        if [[ ! -f "${ce2_source}" ]]; then
            echo "ERROR: Expected CE2 PMF file was not created:"
            echo "  ${result_dir}/${ce2_source}"
            exit 1
        fi

        mv -f \
            "${ce2_source}" \
            "${final_prefix}.xvg"

        if [[ ! -f "2D_Free_energy_surface.png" ]]; then
            echo "ERROR: PyReweighting did not create its raw PNG."
            exit 1
        fi

        # Retain the original unsmoothed PyReweighting image for QC.
        mv -f \
            "2D_Free_energy_surface.png" \
            "${final_prefix}_raw.png"

        # Generate the smooth individual figure used as the primary PNG.
        python "${SMOOTH_PLOTTER}" \
            --input "${final_prefix}.xvg" \
            --output "${final_prefix}.png" \
            --title "${TCR}_${TRIAL} ${display_label} RMSD vs peptide RMSD" \
            --xlabel "${display_label} backbone RMSD (A)" \
            --ylabel "Peptide backbone RMSD (A)" \
            --xmin "${x_min}" \
            --xmax "${x_max}" \
            --ymin "${Y_MIN}" \
            --ymax "${Y_MAX}" \
            --vmin "${ENERGY_MIN}" \
            --vmax "${ENERGY_MAX}" \
            --sigma "${SMOOTH_SIGMA}" \
            --levels "${SMOOTH_LEVELS}" \
            --support-threshold "${SMOOTH_SUPPORT_THRESHOLD}"

        if [[ ! -f "${final_prefix}.png" ]]; then
            echo "ERROR: Smooth primary PNG was not created."
            exit 1
        fi

        # Retain CE1 and CE3 numerical grids as optional QC outputs.
        if [[ -f "pmf-c1-${local_input}.xvg" ]]; then
            mv -f \
                "pmf-c1-${local_input}.xvg" \
                "${TCR}_${TRIAL}_${coordinate_name}_vs_peptide_FES_CE1_QC.xvg"
        fi

        if [[ -f "pmf-c3-${local_input}.xvg" ]]; then
            mv -f \
                "pmf-c3-${local_input}.xvg" \
                "${TCR}_${TRIAL}_${coordinate_name}_vs_peptide_FES_CE3_QC.xvg"
        fi

        if [[ -f "weights.png" ]]; then
            mv -f \
                "weights.png" \
                "${final_prefix}_weights.png"
        fi

        echo "Final smooth plot:"
        echo "  ${result_dir}/${final_prefix}.png"
        echo "Raw QC plot:"
        echo "  ${result_dir}/${final_prefix}_raw.png"
    )

    completed=$((completed + 1))
done


# -----------------------------------------------------------------------------
# FINAL CHECK
# -----------------------------------------------------------------------------

final_png_count="$(
    find "${RESULTS_DIR}" \
        -type f \
        -name "${TCR}_${TRIAL}_*_vs_peptide_FES_CE2.png" |
    wc -l
)"

echo
echo "============================================================"
echo "Completed ${completed} of 7 FEL calculations for ${TCR}_${TRIAL}."
echo "Smooth primary PNG files found: ${final_png_count}"
echo
echo "Results:"
echo "  ${RESULTS_DIR}"
echo
echo "Logs:"
echo "  ${LOG_DIR}"
echo "============================================================"

if [[ "${final_png_count}" -ne 7 ]]; then
    echo "ERROR: Expected 7 final smooth PNG files."
    exit 1
fi
