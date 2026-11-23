#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# gamd_reweight_segmented_logs.sh
#
# Use this when each consecutive GaMD log restarts its local STEP counter at 0.
# The logs must be supplied in the same chronological order as the DCD segments.
#
# Usage:
#   bash gamd_reweight_segmented_logs.sh \
#       FEL_ROOT TCR TRIAL FIRST_LOCAL_DCD_STEP SAVED_STEP_INTERVAL \
#       LOG1 LOG2 ...
#
# Likely values for the current 200 ns / 4000-frame trajectory:
#   FIRST_LOCAL_DCD_STEP=25000
#   SAVED_STEP_INTERVAL=25000
#
# Output:
#   FEL_ROOT/systems/TCR_TRIAL/inputs/weights.dat
#
# Output columns:
#   beta*dV  global_timestep  dV
# =============================================================================

TEMPERATURE=300
EXPECTED_TOTAL_FRAMES=4000

if [[ $# -lt 6 ]]; then
    echo "Usage:"
    echo "  bash gamd_reweight_segmented_logs.sh \\"
    echo "      FEL_ROOT TCR TRIAL FIRST_LOCAL_DCD_STEP SAVED_STEP_INTERVAL \\"
    echo "      LOG1 [LOG2 ...]"
    exit 1
fi

FEL_ROOT="$1"
TCR="$2"
TRIAL="$3"
FIRST_LOCAL_DCD_STEP="$4"
SAVED_STEP_INTERVAL="$5"
shift 5

LOGS=("$@")

if ! [[ "${FIRST_LOCAL_DCD_STEP}" =~ ^[0-9]+$ ]]; then
    echo "ERROR: FIRST_LOCAL_DCD_STEP must be a nonnegative integer."
    exit 1
fi

if ! [[ "${SAVED_STEP_INTERVAL}" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: SAVED_STEP_INTERVAL must be a positive integer."
    exit 1
fi

SYSTEM_DIR="${FEL_ROOT}/systems/${TCR}_${TRIAL}"
INPUT_DIR="${SYSTEM_DIR}/inputs"
COORDINATE_DIR="${SYSTEM_DIR}/coordinates"

OUTPUT_FILE="${INPUT_DIR}/weights.dat"
QC_FILE="${INPUT_DIR}/weights_qc.txt"

mkdir -p "${INPUT_DIR}"

for log_file in "${LOGS[@]}"; do
    if [[ ! -f "${log_file}" ]]; then
        echo "ERROR: GaMD log file not found:"
        echo "  ${log_file}"
        exit 1
    fi
done

temporary_dir="$(mktemp -d)"
trap 'rm -rf "${temporary_dir}"' EXIT

all_selected="${temporary_dir}/all_selected_global.dat"
: > "${all_selected}"

qc_temp="${temporary_dir}/per_log_qc.txt"
: > "${qc_temp}"

global_offset=0
log_number=0

echo "Logs will be processed in this order:"
for log_file in "${LOGS[@]}"; do
    printf "  %s\n" "${log_file}"
done
echo

for log_file in "${LOGS[@]}"; do
    log_number=$((log_number + 1))

    raw_file="${temporary_dir}/raw_${log_number}.dat"
    unique_file="${temporary_dir}/unique_${log_number}.dat"
    selected_file="${temporary_dir}/selected_${log_number}.dat"
    conflict_file="${temporary_dir}/conflicts_${log_number}.txt"

    # Extract local STEP and dV from real numerical GaMD records.
    awk '
    function clean(value) {
        gsub(/[:,=]/, "", value)
        return value
    }
    function is_integer(value) {
        return value ~ /^[0-9]+$/
    }
    function is_number(value) {
        return value ~ /^[-+]?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/
    }
    {
        step_value = ""
        dv_value = ""

        for (i = 1; i <= NF; i++) {
            token = clean($i)

            if (token == "STEP" && i < NF) {
                step_value = clean($(i + 1))
            }

            if (token == "dV" && i < NF) {
                dv_value = clean($(i + 1))
            }
        }

        if (step_value != "" && dv_value != "" && is_integer(step_value) && is_number(dv_value)) {
            print step_value, dv_value
        }
    }
    ' "${log_file}" > "${raw_file}"

    raw_count="$(wc -l < "${raw_file}")"

    if [[ "${raw_count}" -eq 0 ]]; then
        echo "ERROR: No numerical STEP/dV records found in:"
        echo "  ${log_file}"
        exit 1
    fi

    # Deduplicate only within this one segment.
    awk -v conflict_file="${conflict_file}" '
    function abs(value) {
        return value < 0 ? -value : value
    }
    {
        step = $1
        dv_value = $2 + 0

        if (!(step in seen)) {
            seen[step] = 1
            saved_dv[step] = dv_value
            order[++count] = step
        } else if (abs(saved_dv[step] - dv_value) > 0.000001) {
            print step, saved_dv[step], dv_value >> conflict_file
            conflicts++
        }
    }
    END {
        if (conflicts > 0) {
            exit 2
        }

        for (j = 1; j <= count; j++) {
            step = order[j]
            print step, saved_dv[step]
        }
    }
    ' "${raw_file}" > "${unique_file}" || {
        echo "ERROR: Conflicting duplicate STEP/dV records occurred inside:"
        echo "  ${log_file}"
        cat "${conflict_file}" 2>/dev/null || true
        exit 1
    }

    if ! awk 'NR > 1 && $1 <= previous {exit 1} {previous = $1}' "${unique_file}"; then
        echo "ERROR: Local timesteps are not increasing inside:"
        echo "  ${log_file}"
        exit 1
    fi

    local_max_step="$(awk 'END {print $1}' "${unique_file}")"
    local_min_step="$(awk 'NR == 1 {print $1}' "${unique_file}")"
    unique_count="$(wc -l < "${unique_file}")"

    # Select the exact DCD-frame timesteps within this segment.
    awk \
        -v first="${FIRST_LOCAL_DCD_STEP}" \
        -v interval="${SAVED_STEP_INTERVAL}" \
        '$1 >= first && (($1 - first) % interval) == 0 {print}' \
        "${unique_file}" \
        > "${selected_file}"

    selected_count="$(wc -l < "${selected_file}")"

    if [[ "${selected_count}" -eq 0 ]]; then
        echo "ERROR: No matching DCD timesteps selected from:"
        echo "  ${log_file}"
        echo "Local range: ${local_min_step} to ${local_max_step}"
        exit 1
    fi

    # Convert local segment time to one continuous global timeline.
    awk -v offset="${global_offset}" '
    {
        global_step = offset + $1
        print global_step, $2
    }
    ' "${selected_file}" >> "${all_selected}"

    {
        echo "log_${log_number}: ${log_file}"
        echo "  raw_records: ${raw_count}"
        echo "  unique_records: ${unique_count}"
        echo "  local_min_step: ${local_min_step}"
        echo "  local_max_step: ${local_max_step}"
        echo "  global_offset_before_segment: ${global_offset}"
        echo "  selected_records: ${selected_count}"
    } >> "${qc_temp}"

    echo "Log ${log_number}: $(basename "${log_file}")"
    echo "  local STEP range: ${local_min_step} to ${local_max_step}"
    echo "  selected frames:  ${selected_count}"
    echo "  global offset:    ${global_offset}"

    # Each next segment begins after the duration represented by this log.
    global_offset=$((global_offset + local_max_step))
done

total_selected="$(wc -l < "${all_selected}")"

echo
echo "Total selected records: ${total_selected}"

if [[ "${total_selected}" -ne "${EXPECTED_TOTAL_FRAMES}" ]]; then
    echo "ERROR: Selected ${total_selected} records; expected ${EXPECTED_TOTAL_FRAMES}."
    echo "Review the per-log selected counts above."
    exit 1
fi

if ! awk 'NR > 1 && $1 <= previous {exit 1} {previous = $1}' "${all_selected}"; then
    echo "ERROR: Constructed global timesteps are duplicated or decreasing."
    exit 1
fi

# PyReweighting format: beta*dV, global timestep, dV.
awk -v temperature="${TEMPERATURE}" '
BEGIN {
    kB = 0.001987
}
{
    timestep = $1
    dV = $2
    beta_dV = dV / (kB * temperature)
    printf "%.10f %.0f %.10f\n", beta_dV, timestep, dV
}
' "${all_selected}" > "${OUTPUT_FILE}"

coordinate_file="${COORDINATE_DIR}/${TCR}_${TRIAL}_combined_CDR_vs_peptide_RMSD.dat"
coordinate_rows="not_checked"

if [[ -f "${coordinate_file}" ]]; then
    coordinate_rows="$(
        grep -v '^[[:space:]]*#' "${coordinate_file}" |
        awk 'NF >= 2 {count++} END {print count+0}'
    )"

    if [[ "${coordinate_rows}" -ne "${total_selected}" ]]; then
        echo "ERROR: Coordinate and weight row counts differ."
        echo "Coordinate rows: ${coordinate_rows}"
        echo "Weight rows:     ${total_selected}"
        exit 1
    fi
else
    echo "WARNING: Coordinate file not found:"
    echo "  ${coordinate_file}"
fi

{
    echo "TCR: ${TCR}"
    echo "Trial: ${TRIAL}"
    echo "Temperature_K: ${TEMPERATURE}"
    echo "Expected_total_frames: ${EXPECTED_TOTAL_FRAMES}"
    echo "First_local_DCD_step: ${FIRST_LOCAL_DCD_STEP}"
    echo "Saved_step_interval: ${SAVED_STEP_INTERVAL}"
    echo "Number_of_logs: ${#LOGS[@]}"
    echo "Selected_weight_rows: ${total_selected}"
    echo "Coordinate_rows: ${coordinate_rows}"
    echo
    cat "${qc_temp}"
} > "${QC_FILE}"

echo
echo "============================================================"
echo "weights.dat created successfully:"
echo "  ${OUTPUT_FILE}"
echo
echo "QC report:"
echo "  ${QC_FILE}"
echo "============================================================"
