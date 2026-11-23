#!/bin/bash

# Extract GaMD boost-potential statistics for multiple TCRs
# Expected input naming:
#     TCR_06_1-gamd-equil.log
#     TCR_07_1-gamd-equil.log
#     ...

# Output:
#     stats/TCR_06_1/
#     stats/TCR_07_1/
#     ...


# settings
TCRS=(06 07 08 09 10 11 12 13 14 15 16)

# Trial(s) to analyze
# TRIALS=(1)
# TRIALS=(1 2 3)
TRIALS=(1)

# Number of MD steps represented by each reported GaMD statistic
STEP_INTERVAL=2500

# Directory containing the log files
INPUT_DIR="."

# Main output directory
OUTPUT_DIR="stats"


# create output directory
mkdir -p "${OUTPUT_DIR}"


# loop over all tcrs and trials

for tcr in "${TCRS[@]}"; do

    for trial in "${TRIALS[@]}"; do

        file="${INPUT_DIR}/TCR_${tcr}_${trial}-gamd-equil.log"
        outdir="${OUTPUT_DIR}/TCR_${tcr}_${trial}"

        echo "Processing TCR_${tcr}_${trial}"
        echo "Input:  ${file}"
        echo "Output: ${outdir}"

        # Check whether log file exists
        if [[ ! -f "${file}" ]]; then
            echo "WARNING: File not found:"
            echo "    ${file}"
            echo "Skipping TCR_${tcr}_${trial}"
            echo
            continue
        fi

        mkdir -p "${outdir}"


        # Extract boost-potential information

        for boost in "DIHED" "TOTAL"; do

            if [[ "${boost}" == "DIHED" ]]; then

                suffix="dihe"

                # Boost potential dV
                grep "ACCELERATED MD: STEP" "${file}" \
                    | awk '{print $4, $6}'  \
                    > "${outdir}/dV.dat"

            elif [[ "${boost}" == "TOTAL" ]]; then

                suffix="tot"

            fi


            # Vmax
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $8}' \
                > "${outdir}/vmax_${suffix}.dat"

            # Vmin
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $10}' \
                > "${outdir}/vmin_${suffix}.dat"

            # Vavg
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $12}' \
                > "${outdir}/vavg_${suffix}.dat"

            # Sigma
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $14}' \
                > "${outdir}/sigma_${suffix}.dat"

            # E-threshold energy
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $16}' \
                > "${outdir}/E_${suffix}.dat"

            # k0
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $18}' \
                > "${outdir}/k0_${suffix}.dat"

            # k
            grep "GAUSSIAN ACCELERATED MD: ${boost}" "${file}" \
                | awk -v step="${STEP_INTERVAL}" \
                '{print (NR-1)*step, $20}' \
                > "${outdir}/k_${suffix}.dat"

        done

        echo "Finished TCR_${tcr}_${trial}"
        echo

    done

done


