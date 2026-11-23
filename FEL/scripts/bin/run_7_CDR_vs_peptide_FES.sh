#!/bin/bash
set -euo pipefail

# =============================================================================
# run_7_CDR_vs_peptide_FES.sh
#
# Run seven GaMD-reweighted landscapes for one TCR:
#   combined_CDR, CDR1_alpha, CDR2_alpha, CDR3_alpha,
#   CDR1_beta, CDR2_beta, CDR3_beta
#
# Usage:
#   bash run_7_CDR_vs_peptide_FES.sh /path/to/FEL 06 3
#
# Expected system layout:
#   FEL/systems/06_3/
#   ├── inputs/
#   │   └── weights.dat
#   ├── coordinates/
#   │   ├── 06_3_combined_CDR_vs_peptide_RMSD.dat
#   │   ├── 06_3_CDR1_alpha_vs_peptide_RMSD.dat
#   │   └── ...
#   ├── results/
#   └── logs/
# =============================================================================

FEL_ROOT=(/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL)
TCR="06"
TRIAL="${3:?Provide the trial ID, such as 3.}"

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

PY_SCRIPT="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed.py"
WEIGHT_FILE="${INPUT_DIR}/weights.dat"

# Backward-compatible fallback.
if [[ ! -f "${WEIGHT_FILE}" && -f "${INPUT_DIR}/weights_test.dat" ]]; then
    WEIGHT_FILE="${INPUT_DIR}/weights_test.dat"
fi

# -----------------------------------------------------------------------------
# COMMON ANALYSIS SETTINGS
# -----------------------------------------------------------------------------

TEMPERATURE=300

DISC_X=0.10
DISC_Y=0.10

# Minimum configurations per 2D bin.
HISTOGRAM_CUTOFF=5

# Maximum displayed relative free energy, kcal/mol.
ENERGY_MAX=10

# Peptide RMSD limits are shared by all seven plots and all TCRs.
Y_MIN=0
Y_MAX=5

# Use the same x-axis limits for a given landscape type across all TCRs.
# These are starting values. Run summarize_FEL_coordinate_ranges.py after
# generating every coordinate file, then update these values before the final
# production run.
declare -A X_MIN_BY_COORDINATE=(
    [combined_CDR]=0
    [CDR1_alpha]=0
    [CDR2_alpha]=0
    [CDR3_alpha]=0
    [CDR1_beta]=0
    [CDR2_beta]=0
    [CDR3_beta]=0
)

declare -A X_MAX_BY_COORDINATE=(
    [combined_CDR]=10.50
    [CDR1_alpha]=10.00
    [CDR2_alpha]=11.50
    [CDR3_alpha]=9.00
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

for required_path in \
    "${PY_SCRIPT}" \
    "${SYSTEM_DIR}" \
    "${INPUT_DIR}" \
    "${COORDINATE_DIR}"
do
    if [[ ! -e "${required_path}" ]]; then
        echo "ERROR: Required path does not exist:"
        echo "  ${required_path}"
        exit 1
    fi
done

if [[ ! -f "${WEIGHT_FILE}" ]]; then
    echo "ERROR: No weight file found."
    echo "Expected either:"
    echo "  ${INPUT_DIR}/weights.dat"
    echo "or:"
    echo "  ${INPUT_DIR}/weights_test.dat"
    exit 1
fi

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
echo "TCR/trial       : ${TCR}_${TRIAL}"
echo "Weight file     : ${WEIGHT_FILE}"
echo "Weight rows     : ${weight_rows}"
echo "Histogram cutoff: ${HISTOGRAM_CUTOFF}"
echo "Bin size        : ${DISC_X} A x ${DISC_Y} A"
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
        echo "Weight rows    : ${weight_rows}"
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

    echo ""
    echo "------------------------------------------------------------"
    echo "Coordinate      : ${coordinate_name}"
    echo "Observed x range: ${observed_x_min} to ${observed_x_max} A"
    echo "Observed y range: ${observed_y_min} to ${observed_y_max} A"
    echo "Configured x    : ${x_min} to ${x_max} A"
    echo "Configured y    : ${Y_MIN} to ${Y_MAX} A"
    echo "------------------------------------------------------------"

    awk \
        -v xmin="${observed_x_min}" \
        -v xmax="${observed_x_max}" \
        -v ymin="${observed_y_min}" \
        -v ymax="${observed_y_max}" \
        -v xlo="${x_min}" \
        -v xhi="${x_max}" \
        -v ylo="${Y_MIN}" \
        -v yhi="${Y_MAX}" \
        'BEGIN {
            if (
                xmin < xlo ||
                xmax > xhi ||
                ymin < ylo ||
                ymax > yhi
            ) {
                exit 1
            }
        }' || {
            echo "ERROR: Observed values fall outside the configured axes."
            echo "Update X_MIN_BY_COORDINATE/X_MAX_BY_COORDINATE or Y_MIN/Y_MAX."
            exit 1
        }

    (
        cd "${result_dir}"

        # PyReweighting builds output filenames from the input argument.
        # Use a local symbolic link so the generated filename contains no
        # directory separators.
        local_input="$(basename "${input_file}")"
        ln -sfn "${input_file}" "${local_input}"

        python "${PY_SCRIPT}" \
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

        pmf_source="pmf-c2-${local_input}.xvg"

        if [[ ! -f "${pmf_source}" ]]; then
            echo "ERROR: Expected CE2 PMF file was not created:"
            echo "  ${result_dir}/${pmf_source}"
            exit 1
        fi

        final_prefix="${TCR}_${TRIAL}_${coordinate_name}_vs_peptide_FES_CE2"

        mv -f \
            "${pmf_source}" \
            "${final_prefix}.xvg"

        mv -f \
            "2D_Free_energy_surface.png" \
            "${final_prefix}.png"

        if [[ -f "weights.png" ]]; then
            mv -f \
                "weights.png" \
                "${final_prefix}_weights.png"
        fi

        # Keep only the CE2 output as the primary result; retain CE1/CE3 for QC.
    )

    completed=$((completed + 1))
done

echo ""
echo "============================================================"
echo "Completed ${completed} of 7 landscapes for ${TCR}_${TRIAL}."
echo "Results:"
echo "  ${RESULTS_DIR}"
echo "Logs:"
echo "  ${LOG_DIR}"
echo "============================================================"
