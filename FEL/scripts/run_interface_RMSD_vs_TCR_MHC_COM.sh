
#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# run_Interface_RMSD_vs_TCR_MHC_COM_FEL.sh
#
# CE2 GaMD FEL:
#
#   x = interface backbone RMSD
#   y = TCR-interface COM to MHC-interface COM distance
#
# Example from FEL/scripts:
#
#   bash run_Interface_RMSD_vs_TCR_MHC_COM_FEL.sh .. 06 1
#
# All 11:
#
#   for tcr in 06 07 08 09 10 11 12 13 14 15 16; do
#       bash run_Interface_RMSD_vs_TCR_MHC_COM_FEL.sh .. "$tcr" 1
#   done
#
# Generate all 11 coordinate files first. The wrapper scans all of them to use
# ONE COMMON x/y range across the entire TCR set.
# =============================================================================


FEL_ROOT="${1:?Provide FEL root directory.}"
TCR="${2:?Provide TCR ID, e.g. 06.}"
TRIAL="${3:?Provide trial ID, e.g. 1.}"

FEL_ROOT="$(cd "${FEL_ROOT}" && pwd)"

SCRIPT_DIR="${FEL_ROOT}/scripts"
SYSTEM_DIR="${FEL_ROOT}/systems/${TCR}_${TRIAL}"
INPUT_DIR="${SYSTEM_DIR}/inputs"
COORD_DIR="${SYSTEM_DIR}/coordinates"
RESULT_DIR="${SYSTEM_DIR}/results/Interface_RMSD_vs_TCR_MHC_COM"
LOG_DIR="${SYSTEM_DIR}/logs"

COORD_FILE="${COORD_DIR}/${TCR}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat"

WEIGHT_FILE="${INPUT_DIR}/weights.dat"

if [[ ! -f "${WEIGHT_FILE}" && -f "${INPUT_DIR}/weights_test.dat" ]]; then
    WEIGHT_FILE="${INPUT_DIR}/weights_test.dat"
fi


# -----------------------------------------------------------------------------
# EXISTING PROJECT SCRIPTS
# -----------------------------------------------------------------------------

if [[ -f "${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed-v2.py" ]]; then
    PYREWEIGHTING="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed-v2.py"
elif [[ -f "${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed.py" ]]; then
    PYREWEIGHTING="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed.py"
else
    echo "ERROR: PyReweighting 2D script not found in ${SCRIPT_DIR}"
    exit 1
fi

if [[ -f "${SCRIPT_DIR}/plot_single_smooth_fel_sharp_edges.py" ]]; then
    PLOTTER="${SCRIPT_DIR}/plot_single_smooth_fel_sharp_edges.py"
elif [[ -f "${SCRIPT_DIR}/plot_single_smooth_fel.py" ]]; then
    PLOTTER="${SCRIPT_DIR}/plot_single_smooth_fel.py"
else
    echo "ERROR: smooth FEL plotter not found in ${SCRIPT_DIR}"
    exit 1
fi


# -----------------------------------------------------------------------------
# SETTINGS
# -----------------------------------------------------------------------------

TEMPERATURE=300

DISC_X=0.30
DISC_Y=0.20

HISTOGRAM_CUTOFF=5

ENERGY_MIN=0
ENERGY_MAX=40

SMOOTH_SIGMA=0.8


# -----------------------------------------------------------------------------
# VALIDATE CURRENT SYSTEM
# -----------------------------------------------------------------------------

for required in \
    "${COORD_FILE}" \
    "${WEIGHT_FILE}" \
    "${PYREWEIGHTING}" \
    "${PLOTTER}"
do
    if [[ ! -f "${required}" ]]; then
        echo "ERROR: Missing required file:"
        echo "  ${required}"
        exit 1
    fi
done

mkdir -p "${RESULT_DIR}" "${LOG_DIR}"


coord_rows="$(
    grep -v '^[[:space:]]*#' "${COORD_FILE}" |
    awk 'NF >= 2 {n++} END {print n+0}'
)"

weight_rows="$(
    awk 'NF >= 3 {n++} END {print n+0}' "${WEIGHT_FILE}"
)"

echo
echo "Coordinate rows : ${coord_rows}"
echo "Weight rows     : ${weight_rows}"
echo

if [[ "${coord_rows}" -ne "${weight_rows}" ]]; then
    echo "ERROR: Coordinate rows and weight rows differ."
    echo "They must represent the same frames in the same order."
    exit 1
fi


# -----------------------------------------------------------------------------
# COMMON AXES FROM ALL 11 TCRs
# -----------------------------------------------------------------------------

TCR_LIST=(06 07 08 09 10 11 12 13 14 15 16)
ALL_COORD_FILES=()

for id in "${TCR_LIST[@]}"; do

    f="${FEL_ROOT}/systems/${id}_${TRIAL}/coordinates/${id}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat"

    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing coordinate file required for shared axes:"
        echo "  ${f}"
        echo
        echo "Generate all 11 coordinate files first."
        exit 1
    fi

    ALL_COORD_FILES+=("${f}")
done


read -r RAW_X_MIN RAW_X_MAX RAW_Y_MIN RAW_Y_MAX < <(
    awk '
        !/^[[:space:]]*#/ && NF >= 2 {
            if (!seen) {
                xmin=$1; xmax=$1; ymin=$2; ymax=$2; seen=1
            }
            if ($1 < xmin) xmin=$1
            if ($1 > xmax) xmax=$1
            if ($2 < ymin) ymin=$2
            if ($2 > ymax) ymax=$2
        }
        END {
            print xmin, xmax, ymin, ymax
        }
    ' "${ALL_COORD_FILES[@]}"
)


# Add one bin of padding and round outward.
X_MIN="$(
    awk -v x="${RAW_X_MIN}" -v d="${DISC_X}" \
        'BEGIN {
            z=(x-d)/d;
            i=int(z);
            if (z < 0 && z != i) i--;
            v=i*d;
            if (v < 0) v=0;
            print v
        }'
)"

X_MAX="$(
    awk -v x="${RAW_X_MAX}" -v d="${DISC_X}" \
        'BEGIN {
            z=(x+d)/d;
            i=int(z);
            if (z > i) i++;
            print i*d
        }'
)"

Y_MIN="$(
    awk -v x="${RAW_Y_MIN}" -v d="${DISC_Y}" \
        'BEGIN {
            z=(x-d)/d;
            i=int(z);
            if (z < 0 && z != i) i--;
            print i*d
        }'
)"

Y_MAX="$(
    awk -v x="${RAW_Y_MAX}" -v d="${DISC_Y}" \
        'BEGIN {
            z=(x+d)/d;
            i=int(z);
            if (z > i) i++;
            print i*d
        }'
)"


echo "Shared axes across all 11 TCRs:"
echo "  Interface RMSD : ${X_MIN} to ${X_MAX} A"
echo "  COM distance   : ${Y_MIN} to ${Y_MAX} A"
echo


# -----------------------------------------------------------------------------
# CE2 REWEIGHTING
# -----------------------------------------------------------------------------

FINAL_PREFIX="${TCR}_${TRIAL}_Interface_RMSD_vs_TCR_MHC_COM_FES_CE2"
LOG_FILE="${LOG_DIR}/${FINAL_PREFIX}.log"

(
    cd "${RESULT_DIR}"

    LOCAL_COORD="$(basename "${COORD_FILE}")"
    ln -sfn "${COORD_FILE}" "${LOCAL_COORD}"

    python "${PYREWEIGHTING}" \
        -input "${LOCAL_COORD}" \
        -weight "${WEIGHT_FILE}" \
        -job amdweight_CE \
        -T "${TEMPERATURE}" \
        -cutoff "${HISTOGRAM_CUTOFF}" \
        -discX "${DISC_X}" \
        -discY "${DISC_Y}" \
        -Xdim "${X_MIN}" "${X_MAX}" \
        -Ydim "${Y_MIN}" "${Y_MAX}" \
        -Emax "${ENERGY_MAX}" \
        -title "${TCR}_${TRIAL} Interface RMSD vs TCR-MHC Interface COM Distance" \
        -xlab "Interface backbone RMSD (A)" \
        -ylab "TCR-MHC interface COM distance (A)" \
        | tee "${LOG_FILE}"


    CE2_SOURCE="pmf-c2-${LOCAL_COORD}.xvg"

    if [[ ! -f "${CE2_SOURCE}" ]]; then
        echo "ERROR: CE2 PMF grid not created:"
        echo "  ${RESULT_DIR}/${CE2_SOURCE}"
        exit 1
    fi

    mv -f "${CE2_SOURCE}" "${FINAL_PREFIX}.xvg"

    if [[ -f "2D_Free_energy_surface.png" ]]; then
        mv -f \
            "2D_Free_energy_surface.png" \
            "${FINAL_PREFIX}_raw.png"
    fi


    # Final plot using the same sharp-edge/smooth plotter as the current FELs.
    python "${PLOTTER}" \
        --input "${FINAL_PREFIX}.xvg" \
        --output "${FINAL_PREFIX}.png" \
        --title "${TCR}_${TRIAL} Interface RMSD vs TCR-MHC Interface COM Distance" \
        --xlabel "Interface backbone RMSD (A)" \
        --ylabel "TCR-MHC interface COM distance (A)" \
        --xmin "${X_MIN}" \
        --xmax "${X_MAX}" \
        --ymin "${Y_MIN}" \
        --ymax "${Y_MAX}" \
        --vmin "${ENERGY_MIN}" \
        --vmax "${ENERGY_MAX}" \
        --sigma "${SMOOTH_SIGMA}"
)


echo
echo "============================================================"
echo "INTERFACE FEL COMPLETE"
echo "============================================================"
echo "TCR/trial : ${TCR}_${TRIAL}"
echo "Final PNG : ${RESULT_DIR}/${FINAL_PREFIX}.png"
echo "CE2 grid  : ${RESULT_DIR}/${FINAL_PREFIX}.xvg"
echo "============================================================"



