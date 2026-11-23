#!/bin/bash

# ============================================================
# run_prod_gen_stats.tcl
# Extract GaMD production boost-potential statistics
# from npt1.log ... npt8.log for all TCRs

# Expected production filenames:
#   TCR_06_1-npt1.log
#   TCR_06_1-npt2.log
#   ...
#   TCR_06_1-npt8.log

# Output:
#   stats_prod/TCR_06_1/
#   stats_prod/TCR_07_1/
#   ...

# Per TCR output files:

#   dV.dat
#   vmax_dihe.dat
#   vmin_dihe.dat
#   vavg_dihe.dat
#   sigma_dihe.dat
#   E_dihe.dat
#   k0_dihe.dat
#   k_dihe.dat
#   vmax_tot.dat
#   vmin_tot.dat
#   vavg_tot.dat
#   sigma_tot.dat
#   E_tot.dat
#   k0_tot.dat
#   k_tot.dat

# USER SETTINGS

# Directory containing the production log files
INPUT_DIR="."

# Output directory
OUTPUT_DIR="stats_prod"

# TCRs to analyze
TCRS=(06 07 08 09 10 11 12 13 14 15 16)

# Trial(s) to analyze
# Examples:
# TRIALS=(1)
# TRIALS=(1 2 3)
TRIALS=(1)

# Production segments to include
NPT_SEGMENTS=(1 2 3 4 5 6 7 8)

# GaMD output interval in MD steps
STEP_INTERVAL=2500


# CREATE MAIN OUTPUT DIRECTORY

mkdir -p "${OUTPUT_DIR}"


# LOOP OVER TCRs

for tcr in "${TCRS[@]}"; do

    # LOOP OVER TRIALS
    for trial in "${TRIALS[@]}"; do

        echo "Processing TCR_${tcr}_${trial} production"

        OUTDIR="${OUTPUT_DIR}/TCR_${tcr}_${trial}"

        mkdir -p "${OUTDIR}"


        # Build ordered list of production log files

        LOG_FILES=()

        for npt in "${NPT_SEGMENTS[@]}"; do

            logfile="${INPUT_DIR}/TCR_${tcr}_${trial}-gamd-npt${npt}.log"

            if [[ -f "${logfile}" ]]; then

                LOG_FILES+=("${logfile}")

                echo "Found: ${logfile}"

            else

                echo "WARNING: Missing ${logfile}"

            fi

        done


        # Make sure at least one production log was found

        if [[ "${#LOG_FILES[@]}" -eq 0 ]]; then

            echo
            echo "ERROR: No production logs found for TCR_${tcr}_${trial}"
            echo "Skipping."
            continue

        fi


        echo
        echo "Using ${#LOG_FILES[@]} production log file(s)."


        # BOOST POTENTIAL dV
        # ACCELERATED MD line:
        # $6 = instantaneous dV
        # npt1 -> npt8 are read in order, so NR continues
        # across the complete production trajectory.

        grep -h "ACCELERATED MD: STEP" "${LOG_FILES[@]}" \
            | awk -v step="${STEP_INTERVAL}" \
              '{print (NR-1)*step, $6}' \
            > "${OUTDIR}/dV.dat"


        # DIHEDRAL AND TOTAL GaMD PARAMETERS

        for boost in "DIHED" "TOTAL"; do


            # Output suffix

            if [[ "${boost}" == "DIHED" ]]; then

                suffix="dihe"

            elif [[ "${boost}" == "TOTAL" ]]; then

                suffix="tot"

            fi


            echo
            echo "Extracting ${boost} statistics..."


            # Vmax

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $8}' \
                > "${OUTDIR}/vmax_${suffix}.dat"


            # Vmin

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $10}' \
                > "${OUTDIR}/vmin_${suffix}.dat"


            # Vavg

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $12}' \
                > "${OUTDIR}/vavg_${suffix}.dat"


            # sigmaV

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $14}' \
                > "${OUTDIR}/sigma_${suffix}.dat"


            # E threshold

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $16}' \
                > "${OUTDIR}/E_${suffix}.dat"


            # k0

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $18}' \
                > "${OUTDIR}/k0_${suffix}.dat"


            # k

            grep -h "GAUSSIAN ACCELERATED MD: ${boost}" \
                "${LOG_FILES[@]}" \
                | awk -v step="${STEP_INTERVAL}" \
                  '{print (NR-1)*step, $20}' \
                > "${OUTDIR}/k_${suffix}.dat"

        done


        # OUTPUT CHECK

        echo "Output row counts"

        echo -n "dV:         "
        wc -l < "${OUTDIR}/dV.dat"

        echo -n "DIHED Vavg: "
        wc -l < "${OUTDIR}/vavg_dihe.dat"

        echo -n "TOTAL Vavg: "
        wc -l < "${OUTDIR}/vavg_tot.dat"


        echo
        echo "Finished TCR_${tcr}_${trial}"
        echo "Output: ${OUTDIR}"

    done

done


# FINISHED
