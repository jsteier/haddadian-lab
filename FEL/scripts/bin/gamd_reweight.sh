#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# create_gamd_weights.sh
#
# Create a GaMD PyReweighting weights.dat file for one TCR.
#
# Usage:
#   bash create_gamd_weights.sh \
#       /full/path/to/FEL \
#       06 \
#       3 \
#       /full/path/to/log1.log \
#       /full/path/to/log2.log
#
# Output:
#   FEL/systems/06_3/inputs/weights.dat
#
# Expected NAMD "ACCELERATED MD" format used by your earlier workflow:
#   timestep = field 4
#   dV       = field 6, in kcal/mol
#
# The output columns are:
#   1. beta*dV
#   2. timestep
#   3. dV in kcal/mol
# =============================================================================


# -----------------------------------------------------------------------------
# USER-EDITABLE SETTINGS
# -----------------------------------------------------------------------------

TEMPERATURE=300

# Your RMSD coordinate files should contain this many analyzed frames.
EXPECTED_FRAMES=4000

# Your saved DCD contains every fifth frame from the pre-stride trajectory.
ORIGINAL_TO_SAVED_STRIDE=5

# Field positions in one "ACCELERATED MD" line.
TIMESTEP_FIELD=4
DV_FIELD=6

# Matching mode:
#
#   auto
#       Use all GaMD records when there are exactly EXPECTED_FRAMES records.
#       Use every fifth record when there are exactly
#       EXPECTED_FRAMES * ORIGINAL_TO_SAVED_STRIDE records.
#       Otherwise stop instead of guessing.
#
#   all
#       Use every ACCELERATED MD record.
#
#   every_n
#       Keep records 1, 1+stride, 1+2*stride, ...
#
#   timestep
#       Keep records whose timestep matches FIRST_SAVED_STEP plus integer
#       multiples of SAVED_STEP_INTERVAL.
#
MATCH_MODE="auto"

# These are used only when MATCH_MODE="timestep".
# Replace both values before using timestep mode.
FIRST_SAVED_STEP=0
SAVED_STEP_INTERVAL=0


# -----------------------------------------------------------------------------
# ARGUMENTS
# -----------------------------------------------------------------------------

if [[ $# -lt 4 ]]; then
    echo "Usage:"
    echo "  bash create_gamd_weights.sh FEL_ROOT TCR TRIAL LOG1 [LOG2 ...]"
    echo
    echo "Example:"
    echo "  bash create_gamd_weights.sh \\"
    echo "      /scratch/midway3/USER/FEL \\"
    echo "      06 \\"
    echo "      3 \\"
    echo "      /scratch/midway3/USER/logs/06_3_part1.log"
    exit 1
fi

FEL_ROOT="/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL/"
TCR="$1"
TRIAL="$2"
shift 3

LOGS=("$@")

SYSTEM_DIR="${FEL_ROOT}/systems/${TCR}_${TRIAL}"
INPUT_DIR="${SYSTEM_DIR}/inputs"
COORDINATE_DIR="${SYSTEM_DIR}/coordinates"
OUTPUT_FILE="${INPUT_DIR}/weights.dat"
QC_FILE="${INPUT_DIR}/weights_qc.txt"

mkdir -p "${INPUT_DIR}"


# -----------------------------------------------------------------------------
# VALIDATE INPUT LOGS
# -----------------------------------------------------------------------------

for log_file in "${LOGS[@]}"; do
    if [[ ! -f "${log_file}" ]]; then
        echo "ERROR: GaMD log file not found:"
        echo "  ${log_file}"
        exit 1
    fi
done

temporary_dir="$(mktemp -d)"
trap 'rm -rf "${temporary_dir}"' EXIT

all_records="${temporary_dir}/all_accelerated_md_records.txt"
selected_records="${temporary_dir}/selected_accelerated_md_records.txt"

grep -h "ACCELERATED MD" "${LOGS[@]}" > "${all_records}" || true

total_records="$(
    awk 'NF > 0 {count++} END {print count+0}' "${all_records}"
)"

if [[ "${total_records}" -eq 0 ]]; then
    echo "ERROR: No lines containing 'ACCELERATED MD' were found."
    exit 1
fi

echo "Found ${total_records} ACCELERATED MD records."


# -----------------------------------------------------------------------------
# SHOW THE ASSUMED FIELD LAYOUT
# -----------------------------------------------------------------------------

echo
echo "First ACCELERATED MD record, numbered by field:"
awk '
NR == 1 {
    for (i = 1; i <= NF; i++) {
        printf "  field %-3d %s\n", i, $i
    }
}
' "${all_records}"

echo
echo "Configured timestep field: ${TIMESTEP_FIELD}"
echo "Configured dV field:       ${DV_FIELD}"


# -----------------------------------------------------------------------------
# CHOOSE THE RECORD-MATCHING MODE
# -----------------------------------------------------------------------------

selected_mode="${MATCH_MODE}"

if [[ "${MATCH_MODE}" == "auto" ]]; then
    expected_prestride_records=$(
        (
            EXPECTED_FRAMES
            *
            ORIGINAL_TO_SAVED_STRIDE
        )
    )

    if [[ "${total_records}" -eq "${EXPECTED_FRAMES}" ]]; then
        selected_mode="all"

    elif [[ "${total_records}" -eq "${expected_prestride_records}" ]]; then
        selected_mode="every_n"

    else
        echo
        echo "ERROR: Automatic matching cannot safely determine which records"
        echo "correspond to the ${EXPECTED_FRAMES} saved DCD frames."
        echo
        echo "Total GaMD records: ${total_records}"
        echo "Expected direct count: ${EXPECTED_FRAMES}"
        echo "Expected pre-stride count: ${expected_prestride_records}"
        echo
        echo "Inspect the DCD and GaMD output frequencies, then set MATCH_MODE"
        echo "to 'all', 'every_n', or 'timestep' near the top of this script."
        exit 1
    fi
fi

case "${selected_mode}" in
    all)
        cp "${all_records}" "${selected_records}"
        ;;

    every_n)
        awk \
            -v stride="${ORIGINAL_TO_SAVED_STRIDE}" \
            '
            ((NR - 1) % stride) == 0 {
                print
            }
            ' \
            "${all_records}" \
            > "${selected_records}"
        ;;

    timestep)
        if [[ "${FIRST_SAVED_STEP}" -le 0 ]]; then
            echo "ERROR: Set FIRST_SAVED_STEP before using timestep mode."
            exit 1
        fi

        if [[ "${SAVED_STEP_INTERVAL}" -le 0 ]]; then
            echo "ERROR: Set SAVED_STEP_INTERVAL before using timestep mode."
            exit 1
        fi

        awk \
            -v timestep_field="${TIMESTEP_FIELD}" \
            -v first_step="${FIRST_SAVED_STEP}" \
            -v step_interval="${SAVED_STEP_INTERVAL}" \
            '
            {
                timestep = $timestep_field

                if (
                    timestep >= first_step &&
                    (timestep - first_step) % step_interval == 0
                ) {
                    print
                }
            }
            ' \
            "${all_records}" \
            > "${selected_records}"
        ;;

    *)
        echo "ERROR: Unknown MATCH_MODE: ${MATCH_MODE}"
        exit 1
        ;;
esac

selected_count="$(
    awk 'NF > 0 {count++} END {print count+0}' "${selected_records}"
)"

echo
echo "Selected mode:    ${selected_mode}"
echo "Selected records: ${selected_count}"


# -----------------------------------------------------------------------------
# CONVERT SELECTED RECORDS TO weights.dat
# -----------------------------------------------------------------------------

awk \
    -v temperature="${TEMPERATURE}" \
    -v timestep_field="${TIMESTEP_FIELD}" \
    -v dv_field="${DV_FIELD}" \
    '
    BEGIN {
        boltzmann = 0.001987
    }

    {
        timestep = $timestep_field
        dV = $dv_field

        if (
            timestep !~ /^[-+]?[0-9]+([.][0-9]+)?$/ ||
            dV !~ /^[-+]?[0-9]*([.][0-9]+)?([eE][-+]?[0-9]+)?$/
        ) {
            print \
                "ERROR: Non-numeric timestep or dV at selected record " NR \
                > "/dev/stderr"

            exit 2
        }

        beta_dV = dV / (boltzmann * temperature)

        printf "%.10f %.0f %.10f\n", beta_dV, timestep, dV
    }
    ' \
    "${selected_records}" \
    > "${OUTPUT_FILE}"


# -----------------------------------------------------------------------------
# VALIDATE OUTPUT
# -----------------------------------------------------------------------------

weight_rows="$(
    awk 'NF >= 3 {count++} END {print count+0}' "${OUTPUT_FILE}"
)"

if [[ "${weight_rows}" -ne "${EXPECTED_FRAMES}" ]]; then
    echo
    echo "ERROR: Created ${weight_rows} weight rows, but expected"
    echo "${EXPECTED_FRAMES} rows."
    echo
    echo "The incomplete output has been retained for inspection:"
    echo "  ${OUTPUT_FILE}"
    exit 1
fi

non_increasing_count="$(
    awk '
    NR > 1 && $2 <= previous {
        count++
    }

    {
        previous = $2
    }

    END {
        print count+0
    }
    ' "${OUTPUT_FILE}"
)"

if [[ "${non_increasing_count}" -ne 0 ]]; then
    echo
    echo "ERROR: The output contains ${non_increasing_count}"
    echo "non-increasing or duplicated timesteps."
    exit 1
fi

if grep -qiE 'nan|inf' "${OUTPUT_FILE}"; then
    echo "ERROR: weights.dat contains NaN or infinity."
    exit 1
fi


# -----------------------------------------------------------------------------
# COMPARE AGAINST THE COMBINED-CDR COORDINATE FILE
# -----------------------------------------------------------------------------

coordinate_file="${COORDINATE_DIR}/${TCR}_${TRIAL}_combined_CDR_vs_peptide_RMSD.dat"
coordinate_rows="not checked"

if [[ -f "${coordinate_file}" ]]; then
    coordinate_rows="$(
        grep -v '^[[:space:]]*#' "${coordinate_file}" |
        awk 'NF >= 2 {count++} END {print count+0}'
    )"

    if [[ "${coordinate_rows}" -ne "${weight_rows}" ]]; then
        echo
        echo "ERROR: Coordinate and weight row counts differ."
        echo "Coordinate rows: ${coordinate_rows}"
        echo "Weight rows:     ${weight_rows}"
        exit 1
    fi
else
    echo
    echo "WARNING: Combined-CDR coordinate file was not found:"
    echo "  ${coordinate_file}"
    echo "The weight file was created, but coordinate row count was not checked."
fi


# -----------------------------------------------------------------------------
# WRITE A QC SUMMARY
# -----------------------------------------------------------------------------

first_timestep="$(awk 'NR == 1 {print $2}' "${OUTPUT_FILE}")"
last_timestep="$(awk 'END {print $2}' "${OUTPUT_FILE}")"
first_dv="$(awk 'NR == 1 {print $3}' "${OUTPUT_FILE}")"
last_dv="$(awk 'END {print $3}' "${OUTPUT_FILE}")"

{
    echo "TCR: ${TCR}"
    echo "Trial: ${TRIAL}"
    echo "Temperature_K: ${TEMPERATURE}"
    echo "Match_mode_requested: ${MATCH_MODE}"
    echo "Match_mode_used: ${selected_mode}"
    echo "Original_to_saved_stride: ${ORIGINAL_TO_SAVED_STRIDE}"
    echo "Timestep_field: ${TIMESTEP_FIELD}"
    echo "dV_field: ${DV_FIELD}"
    echo "Total_ACCELERATED_MD_records: ${total_records}"
    echo "Selected_weight_rows: ${weight_rows}"
    echo "Coordinate_rows: ${coordinate_rows}"
    echo "First_timestep: ${first_timestep}"
    echo "Last_timestep: ${last_timestep}"
    echo "First_dV_kcal_per_mol: ${first_dv}"
    echo "Last_dV_kcal_per_mol: ${last_dv}"
    echo
    echo "Source_logs:"

    for log_file in "${LOGS[@]}"; do
        echo "  ${log_file}"
    done
} > "${QC_FILE}"


# -----------------------------------------------------------------------------
# FINISH
# -----------------------------------------------------------------------------

echo
echo "============================================================"
echo "weights.dat created successfully."
echo
echo "Output:"
echo "  ${OUTPUT_FILE}"
echo
echo "QC summary:"
echo "  ${QC_FILE}"
echo
echo "Weight rows:"
echo "  ${weight_rows}"
echo
echo "First timestep:"
echo "  ${first_timestep}"
echo
echo "Last timestep:"
echo "  ${last_timestep}"
echo "============================================================"

