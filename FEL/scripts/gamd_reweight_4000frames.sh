#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# gamd_reweight_segmented_stop4000.sh
#
# Process segmented GaMD logs in chronological order and stop after collecting
# exactly 4,000 frame-matched records.
#
# Use this only when the 4,000-frame DCD was created from the FIRST 4,000 saved
# frames across these same log/DCD segments in the same order.
#
# Usage:
#   bash gamd_reweight_segmented_stop4000.sh \
#       FEL_ROOT TCR TRIAL FIRST_LOCAL_DCD_STEP SAVED_STEP_INTERVAL \
#       LOG1 LOG2 ...
#
# Example:
#   bash gamd_reweight_segmented_stop4000.sh \
#       .. 06 1 25000 25000 \
#       /path/to/npt1.log /path/to/npt2.log ... /path/to/npt9.log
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
    echo "  bash gamd_reweight_segmented_stop4000.sh \\"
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
qc_temp="${temporary_dir}/per_log_qc.txt"

: > "${all_selected}"
: > "${qc_temp}"

global_offset=0
total_selected=0
log_number=0
stop_reached=0

echo "Logs will be processed in this order:"
for log_file in "${LOGS[@]}"; do
    printf "  %s\n" "${log_file}"
done
echo

for log_file in "${LOGS[@]}"; do
    if [[ "${total_selected}" -ge "${EXPECTED_TOTAL_FRAMES}" ]]; then
        stop_reached=1
        break
    fi

    log_number=$((log_number + 1))

    raw_file="${temporary_dir}/raw_${log_number}.dat"
    unique_file="${temporary_dir}/unique_${log_number}.dat"
    selected_file="${temporary_dir}/selected_${log_number}.dat"
    used_file="${temporary_dir}/used_${log_number}.dat"
    conflict_file="${temporary_dir}/conflicts_${log_number}.txt"

    # Extract numerical local STEP and dV values.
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

    # Deduplicate only within this segment.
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

    local_min_step="$(awk 'NR == 1 {print $1}' "${unique_file}")"
    local_max_step="$(awk 'END {print $1}' "${unique_file}")"
    unique_count="$(wc -l < "${unique_file}")"

    # Select exact local timesteps represented by saved DCD frames.
    awk \
        -v first="${FIRST_LOCAL_DCD_STEP}" \
        -v interval="${SAVED_STEP_INTERVAL}" \
        '$1 >= first && (($1 - first) % interval) == 0 {print}' \
        "${unique_file}" \
        > "${selected_file}"

    available_count="$(wc -l < "${selected_file}")"

    if [[ "${available_count}" -eq 0 ]]; then
        echo "ERROR: No matching DCD timesteps selected from:"
        echo "  ${log_file}"
        exit 1
    fi

    remaining=$((EXPECTED_TOTAL_FRAMES - total_selected))

    if [[ "${available_count}" -le "${remaining}" ]]; then
        rows_to_use="${available_count}"
    else
        rows_to_use="${remaining}"
    fi

    # Use only the number of rows still required to reach 4,000.
    awk -v limit="${rows_to_use}" 'NR <= limit {print}' \
        "${selected_file}" > "${used_file}"

    # Convert local segment timesteps to one continuous global sequence.
    awk -v offset="${global_offset}" '
    {
        print offset + $1, $2
    }
    ' "${used_file}" >> "${all_selected}"

    total_selected=$((total_selected + rows_to_use))
    discarded_count=$((available_count - rows_to_use))

    echo "Log ${log_number}: $(basename "${log_file}")"
    echo "  local STEP range:       ${local_min_step} to ${local_max_step}"
    echo "  matching frames found:  ${available_count}"
    echo "  frames actually used:   ${rows_to_use}"
    echo "  unused matching frames: ${discarded_count}"
    echo "  cumulative frames:      ${total_selected}"
    echo "  global offset:          ${global_offset}"

    {
        echo "log_${log_number}: ${log_file}"
        echo "  raw_records: ${raw_count}"
        echo "  unique_records: ${unique_count}"
        echo "  local_min_step: ${local_min_step}"
        echo "  local_max_step: ${local_max_step}"
        echo "  global_offset_before_segment: ${global_offset}"
        echo "  matching_frames_found: ${available_count}"
        echo "  frames_used: ${rows_to_use}"
        echo "  matching_frames_discarded: ${discarded_count}"
        echo "  cumulative_frames: ${total_selected}"
    } >> "${qc_temp}"

    # Advance by the full duration of this log segment.
    global_offset=$((global_offset + local_max_step))

    if [[ "${total_selected}" -eq "${EXPECTED_TOTAL_FRAMES}" ]]; then
        stop_reached=1
        echo
        echo "Reached ${EXPECTED_TOTAL_FRAMES} records; later logs will not be used."
        break
    fi
done

echo
echo "Total records retained: ${total_selected}"

if [[ "${total_selected}" -ne "${EXPECTED_TOTAL_FRAMES}" ]]; then
    echo "ERROR: Only ${total_selected} records were collected."
    echo "Expected ${EXPECTED_TOTAL_FRAMES}."
    exit 1
fi

if ! awk 'NR > 1 && $1 <= previous {exit 1} {previous = $1}' "${all_selected}"; then
    echo "ERROR: Constructed global timesteps are duplicated or decreasing."
    exit 1
fi

# Write PyReweighting format.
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

    if [[ "${coordinate_rows}" -ne "${EXPECTED_TOTAL_FRAMES}" ]]; then
        echo "ERROR: Coordinate file has ${coordinate_rows} rows."
        echo "Expected ${EXPECTED_TOTAL_FRAMES}."
        exit 1
    fi
else
    echo "WARNING: Combined-CDR coordinate file not found:"
    echo "  ${coordinate_file}"
fi

{
    echo "TCR: ${TCR}"
    echo "Trial: ${TRIAL}"
    echo "Temperature_K: ${TEMPERATURE}"
    echo "Expected_total_frames: ${EXPECTED_TOTAL_FRAMES}"
    echo "First_local_DCD_step: ${FIRST_LOCAL_DCD_STEP}"
    echo "Saved_step_interval: ${SAVED_STEP_INTERVAL}"
    echo "Logs_supplied: ${#LOGS[@]}"
    echo "Logs_processed: ${log_number}"
    echo "Stopped_at_frame_limit: ${stop_reached}"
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
echo
echo "Rows retained:"
echo "  ${total_selected}"
echo "============================================================"
