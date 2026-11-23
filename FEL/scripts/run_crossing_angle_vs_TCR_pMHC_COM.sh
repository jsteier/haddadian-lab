#!/bin/bash
# =============================================================================
# run_crossing_angle_vs_TCR_pMHC_COM_FEL.sh
#
# Builds the NEW 2D GaMD free-energy landscapes AFTER the VMD Tcl script has
# already created the two-column coordinate files.
#
# CV1 = signed global TCR-pMHC crossing angle (degrees)
# CV2 = full TCR COM to full pMHC COM distance (A)
#
# IMPORTANT
# ---------
# This script DOES NOT launch VMD and DOES NOT recalculate the CVs.
#
# It expects:
#
#   FEL/systems/<TCR>_<trial>/coordinates/
#       <TCR>_<trial>_Crossing_Angle_vs_TCR_pMHC_COM.dat
#
# and one trial-specific weights.dat somewhere under:
#
#   FEL/systems/<TCR>_<trial>/
#
# WHAT IS NEW
# -----------
# This version FIXES the periodic angle-wrapping problem:
#
#   - pooled angle data from all 11 TCRs are examined
#   - the largest unsampled angular gap on the circle is found
#   - the branch cut is placed in the middle of that gap
#   - every TCR is rewrapped using the SAME cut
#
# This prevents one physical basin from being split across -180 / +180.
#
# Usage from FEL/scripts:
#
#   # Run all 11 TCRs for trial 1
#   bash run_crossing_angle_vs_TCR_pMHC_COM_FEL.sh 1
#
#   # Run only TCR 06 for trial 1
#   bash run_crossing_angle_vs_TCR_pMHC_COM_FEL.sh 1 06
#
# =============================================================================

set -euo pipefail


# -----------------------------------------------------------------------------
# USER SETTINGS
# -----------------------------------------------------------------------------

TRIAL="${1:-1}"
ONLY_TCR="${2:-all}"

TCR_IDS=(06 07 08 09 10 11 12 13 14 15 16)

# Starting bin widths.
# Use the SAME values for every TCR.
ANGLE_BIN_DEG=2
COM_BIN_A=0.10

# GaMD / PyReweighting settings.
TEMPERATURE=300
CUTOFF=1
EMAX=40

# Use shared axes for all TCRs.
GLOBAL_AXES="yes"
PAD_BINS=0

# If a TCR still spans almost the whole circle after rewrapping,
# warn about it.
WRAP_WARNING_DEG=170


# -----------------------------------------------------------------------------
# PROJECT PATHS
# -----------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

FEL_ROOT="/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial${TRIAL}/FEL"

PYREWEIGHT="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed-v2.py"

BRANCH_INFO_FILE="${FEL_ROOT}/crossing_angle_branch_cut_trial${TRIAL}.txt"


if [[ ! -d "${FEL_ROOT}" ]]; then
    echo "ERROR: FEL root does not exist:"
    echo "  ${FEL_ROOT}"
    exit 1
fi

if [[ ! -f "${PYREWEIGHT}" ]]; then
    echo "ERROR: PyReweighting script not found:"
    echo "  ${PYREWEIGHT}"
    exit 1
fi


# -----------------------------------------------------------------------------
# CHOOSE TCRs TO RUN
# -----------------------------------------------------------------------------

if [[ "${ONLY_TCR}" == "all" ]]; then
    RUN_TCRS=("${TCR_IDS[@]}")
else
    RUN_TCRS=("${ONLY_TCR}")
fi


# -----------------------------------------------------------------------------
# HELPERS
# -----------------------------------------------------------------------------

coord_file_for() {
    local tcr="$1"
    echo "${FEL_ROOT}/systems/${tcr}_${TRIAL}/coordinates/${tcr}_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM.dat"
}

rewrapped_coord_file_for() {
    local tcr="$1"
    echo "${FEL_ROOT}/systems/${tcr}_${TRIAL}/coordinates/${tcr}_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM_rewrapped.dat"
}


find_weight_file() {
    local system_dir="$1"

    # Preferred conventional location.
    if [[ -f "${system_dir}/inputs/weights.dat" ]]; then
        echo "${system_dir}/inputs/weights.dat"
        return 0
    fi

    # Otherwise require one unique weights.dat under the system directory.
    mapfile -t matches < <(
        find "${system_dir}" \
            -type f \
            -name "weights.dat" \
            ! -path "*/results/*" \
            -print 2>/dev/null | sort
    )

    if [[ ${#matches[@]} -eq 1 ]]; then
        echo "${matches[0]}"
        return 0
    fi

    if [[ ${#matches[@]} -eq 0 ]]; then
        echo "ERROR: no weights.dat found under ${system_dir}" >&2
    else
        echo "ERROR: multiple weights.dat files found under ${system_dir}:" >&2
        printf '  %s\n' "${matches[@]}" >&2
    fi

    return 1
}


# -----------------------------------------------------------------------------
# VALIDATE ALL ORIGINAL COORDINATE FILES
# -----------------------------------------------------------------------------

echo "============================================================"
echo "Crossing angle vs TCR-pMHC COM FEL"
echo "============================================================"
echo "Trial:          ${TRIAL}"
echo "Angle bin:      ${ANGLE_BIN_DEG} deg"
echo "COM bin:        ${COM_BIN_A} A"
echo "Temperature:    ${TEMPERATURE} K"
echo "Cutoff:         ${CUTOFF}"
echo "Emax:           ${EMAX} kcal/mol"
echo "Global axes:    ${GLOBAL_AXES}"
echo "============================================================"
echo

echo "Checking all 11 original coordinate files..."

for tcr in "${TCR_IDS[@]}"; do
    coord_file="$(coord_file_for "${tcr}")"

    if [[ ! -f "${coord_file}" ]]; then
        echo "ERROR: missing coordinate file:"
        echo "  ${coord_file}"
        echo
        echo "Run the all-11-loaded Tcl coordinate script first."
        exit 1
    fi
done

echo "All 11 coordinate files found."
echo


# -----------------------------------------------------------------------------
# STEP 1: DETERMINE ONE POOLED BRANCH CUT FOR ALL TCRs
#
# Method:
#   - convert all angles to [0, 360)
#   - pool all 11 TCRs
#   - find the largest angular gap
#   - place the cut at the midpoint of that gap
#
# Then rewrap each angle so the discontinuity lies in the least-sampled region.
# -----------------------------------------------------------------------------

echo "Determining pooled branch cut from all 11 TCRs..."

read -r BRANCH_CUT_DEG GAP_START GAP_END GAP_SIZE < <(
    python - "${FEL_ROOT}" "${TRIAL}" "${TCR_IDS[@]}" <<'PY'
import os
import sys
import numpy as np

fel_root = sys.argv[1]
trial = sys.argv[2]
tcrs = sys.argv[3:]

angles = []

for tcr in tcrs:
    path = os.path.join(
        fel_root,
        "systems",
        f"{tcr}_{trial}",
        "coordinates",
        f"{tcr}_{trial}_Crossing_Angle_vs_TCR_pMHC_COM.dat",
    )
    data = np.loadtxt(path, usecols=(0,))
    data = np.atleast_1d(data)

    if len(data) == 0:
        raise RuntimeError(f"No angle values found in {path}")

    # Convert from (-180,180] style values to [0,360)
    a = np.mod(data, 360.0)
    angles.append(a)

angles = np.concatenate(angles)
angles = np.sort(angles)

if len(angles) < 2:
    raise RuntimeError("Not enough pooled angle values to determine a branch cut.")

# Circular gaps, including the wrap-around gap.
shifted = np.concatenate([angles[1:], [angles[0] + 360.0]])
gaps = shifted - angles

imax = int(np.argmax(gaps))
gap_start = float(angles[imax])
gap_end = float(shifted[imax])
gap_size = float(gaps[imax])

# Put branch cut in middle of largest unsampled gap.
cut = (gap_start + gap_end) / 2.0

# Wrap cut itself back into [0,360)
cut = cut % 360.0

print(f"{cut:.10f} {gap_start:.10f} {gap_end:.10f} {gap_size:.10f}")
PY
)

echo "Pooled largest angular gap:"
echo "  start = ${GAP_START} deg"
echo "  end   = ${GAP_END} deg"
echo "  size  = ${GAP_SIZE} deg"
echo
echo "Chosen shared branch cut:"
echo "  ${BRANCH_CUT_DEG} deg"
echo

cat > "${BRANCH_INFO_FILE}" <<EOF
Trial: ${TRIAL}
Branch cut (deg): ${BRANCH_CUT_DEG}
Largest pooled gap start (deg): ${GAP_START}
Largest pooled gap end (deg): ${GAP_END}
Largest pooled gap size (deg): ${GAP_SIZE}
EOF

echo "Saved branch-cut info to:"
echo "  ${BRANCH_INFO_FILE}"
echo


# -----------------------------------------------------------------------------
# STEP 2: CREATE REWRAPPED COORDINATE FILES FOR ALL 11 TCRs
#
# Rewrapping rule:
#   - convert original angle to [0,360)
#   - if angle < cut, add 360
#
# Result:
#   all sampling should lie in a mostly contiguous angular interval
#   that does NOT cross the discontinuity.
#
# We rewrite all 11 first so we can compute shared axes from the rewrapped data.
# -----------------------------------------------------------------------------

echo "Creating rewrapped coordinate files for all 11 TCRs..."

for tcr in "${TCR_IDS[@]}"; do

    INFILE="$(coord_file_for "${tcr}")"
    OUTFILE="$(rewrapped_coord_file_for "${tcr}")"

    python - "${INFILE}" "${OUTFILE}" "${BRANCH_CUT_DEG}" <<'PY'
import sys
import numpy as np

infile = sys.argv[1]
outfile = sys.argv[2]
cut = float(sys.argv[3])

data = np.loadtxt(infile, usecols=(0, 1))
data = np.atleast_2d(data)

if data.shape[1] != 2:
    raise RuntimeError(f"{infile} does not contain exactly 2 columns.")

angles = data[:, 0]
dist = data[:, 1]

# Original signed angle -> [0,360)
a = np.mod(angles, 360.0)

# Rewrap using the shared branch cut.
# This maps the angle into [cut, cut+360).
a[a < cut] += 360.0

out = np.column_stack([a, dist])

np.savetxt(outfile, out, fmt="%.6f")
PY

done

echo "All rewrapped coordinate files created."
echo


# -----------------------------------------------------------------------------
# STEP 3: CALCULATE SHARED AXES FROM THE REWRAPPED FILES
# -----------------------------------------------------------------------------

if [[ "${GLOBAL_AXES}" == "yes" ]]; then

    echo "Calculating shared X/Y limits from rewrapped files..."

    read -r XMIN XMAX YMIN YMAX RAW_XMIN RAW_XMAX RAW_YMIN RAW_YMAX < <(
        python - \
            "${FEL_ROOT}" \
            "${TRIAL}" \
            "${ANGLE_BIN_DEG}" \
            "${COM_BIN_A}" \
            "${PAD_BINS}" \
            "${TCR_IDS[@]}" <<'PY'
import math
import os
import sys
import numpy as np

fel_root = sys.argv[1]
trial = sys.argv[2]
dx = float(sys.argv[3])
dy = float(sys.argv[4])
pad_bins = int(sys.argv[5])
tcrs = sys.argv[6:]

all_x = []
all_y = []

for tcr in tcrs:
    path = os.path.join(
        fel_root,
        "systems",
        f"{tcr}_{trial}",
        "coordinates",
        f"{tcr}_{trial}_Crossing_Angle_vs_TCR_pMHC_COM_rewrapped.dat",
    )

    data = np.loadtxt(path, usecols=(0, 1))
    data = np.atleast_2d(data)

    if data.shape[1] != 2:
        raise RuntimeError(f"{path} does not contain exactly two columns.")

    if not np.all(np.isfinite(data)):
        raise RuntimeError(f"{path} contains NaN or infinite values.")

    all_x.append(data[:, 0])
    all_y.append(data[:, 1])

x = np.concatenate(all_x)
y = np.concatenate(all_y)

raw_xmin = float(np.min(x))
raw_xmax = float(np.max(x))
raw_ymin = float(np.min(y))
raw_ymax = float(np.max(y))

xmin = math.floor(raw_xmin / dx) * dx - pad_bins * dx
xmax = math.ceil(raw_xmax / dx) * dx + pad_bins * dx

ymin = math.floor(raw_ymin / dy) * dy - pad_bins * dy
ymax = math.ceil(raw_ymax / dy) * dy + pad_bins * dy

print(
    f"{xmin:.10g} {xmax:.10g} "
    f"{ymin:.10g} {ymax:.10g} "
    f"{raw_xmin:.10g} {raw_xmax:.10g} "
    f"{raw_ymin:.10g} {raw_ymax:.10g}"
)
PY
    )

    echo "Raw rewrapped range across all 11 TCRs:"
    echo "  angle: ${RAW_XMIN} to ${RAW_XMAX} deg"
    echo "  COM:   ${RAW_YMIN} to ${RAW_YMAX} A"
    echo
    echo "Shared FEL axis range:"
    echo "  X: ${XMIN} to ${XMAX} deg"
    echo "  Y: ${YMIN} to ${YMAX} A"
    echo

else
    XMIN=""
    XMAX=""
    YMIN=""
    YMAX=""
fi


# -----------------------------------------------------------------------------
# STEP 4: QC WARNING IF REWRAPPED RANGE IS STILL HUGE
# -----------------------------------------------------------------------------

python - "${RAW_XMIN:-0}" "${RAW_XMAX:-0}" "${WRAP_WARNING_DEG}" <<'PY'
import sys

xmin = float(sys.argv[1])
xmax = float(sys.argv[2])
limit = float(sys.argv[3])
span = xmax - xmin

if span > 2 * limit:
    print("WARNING:")
    print(f"  Rewrapped pooled angular span is still large: {span:.2f} deg")
    print("  This may mean the TCRs genuinely occupy very different docking")
    print("  orientations, not just a branch-cut artifact.")
    print()
PY


# -----------------------------------------------------------------------------
# STEP 5: RUN PYREWEIGHTING FOR EACH REQUESTED TCR USING REWRAPPED FILES
# -----------------------------------------------------------------------------

for TCR in "${RUN_TCRS[@]}"; do

    SYSTEM_DIR="${FEL_ROOT}/systems/${TCR}_${TRIAL}"
    COORD_SOURCE="$(rewrapped_coord_file_for "${TCR}")"
    RESULTS_DIR="${SYSTEM_DIR}/results/Crossing_Angle_vs_TCR_pMHC_COM"

    # Use a local filename so PyReweighting output names are clean.
    LOCAL_COORD="${TCR}_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM_rewrapped.dat"

    FINAL_BASE="${TCR}_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM_FES"

    FINAL_CE1="${FINAL_BASE}_CE1.xvg"
    FINAL_CE2="${FINAL_BASE}_CE2.xvg"
    FINAL_CE3="${FINAL_BASE}_CE3.xvg"
    FINAL_PNG="${FINAL_BASE}_CE2.png"

    echo
    echo "================================================================"
    echo "TCR ${TCR}  trial ${TRIAL}"
    echo "================================================================"

    if [[ ! -d "${SYSTEM_DIR}" ]]; then
        echo "ERROR: missing system directory:"
        echo "  ${SYSTEM_DIR}"
        exit 1
    fi

    if [[ ! -f "${COORD_SOURCE}" ]]; then
        echo "ERROR: missing rewrapped coordinate file:"
        echo "  ${COORD_SOURCE}"
        exit 1
    fi

    WEIGHT_FILE="$(find_weight_file "${SYSTEM_DIR}")"

    mkdir -p "${RESULTS_DIR}"

    cp -f "${COORD_SOURCE}" "${RESULTS_DIR}/${LOCAL_COORD}"

    COORD_ROWS="$(
        awk 'NF>=2 && $1 !~ /^#/ {n++} END {print n+0}' \
            "${RESULTS_DIR}/${LOCAL_COORD}"
    )"

    WEIGHT_ROWS="$(
        awk 'NF>=3 && $1 !~ /^#/ {n++} END {print n+0}' \
            "${WEIGHT_FILE}"
    )"

    echo "Coordinate rows : ${COORD_ROWS}"
    echo "Weight rows     : ${WEIGHT_ROWS}"
    echo "Weights         : ${WEIGHT_FILE}"

    if [[ "${COORD_ROWS}" -ne "${WEIGHT_ROWS}" ]]; then
        echo "ERROR: coordinate/weight row mismatch."
        exit 1
    fi

    awk '
        NR==1 {
            xmin=$1; xmax=$1;
            ymin=$2; ymax=$2
        }
        {
            if ($1<xmin) xmin=$1
            if ($1>xmax) xmax=$1
            if ($2<ymin) ymin=$2
            if ($2>ymax) ymax=$2
        }
        END {
            printf "Rewrapped coordinate range: angle %.3f to %.3f deg | COM %.3f to %.3f A\n",
                   xmin,xmax,ymin,ymax
        }
    ' "${RESULTS_DIR}/${LOCAL_COORD}"

    cd "${RESULTS_DIR}"

    rm -f \
        "pmf-c1-${LOCAL_COORD}.xvg" \
        "pmf-c2-${LOCAL_COORD}.xvg" \
        "pmf-c3-${LOCAL_COORD}.xvg" \
        "2D_Free_energy_surface.png" \
        "weights.png"

    echo
    echo "Running PyReweighting CE..."

    if [[ "${GLOBAL_AXES}" == "yes" ]]; then

        python "${PYREWEIGHT}" \
            -input "${LOCAL_COORD}" \
            -weight "${WEIGHT_FILE}" \
            -job amdweight_CE \
            -discX "${ANGLE_BIN_DEG}" \
            -discY "${COM_BIN_A}" \
            -Xdim "${XMIN}" "${XMAX}" \
            -Ydim "${YMIN}" "${YMAX}" \
            -cutoff "${CUTOFF}" \
            -T "${TEMPERATURE}" \
            -Emax "${EMAX}" \
            -title "Crossing Angle vs TCR-pMHC COM Distance" \
            -xlab "Rewrapped global docking crossing angle (deg)" \
            -ylab "Full TCR-pMHC COM distance (A)"

    else

        python "${PYREWEIGHT}" \
            -input "${LOCAL_COORD}" \
            -weight "${WEIGHT_FILE}" \
            -job amdweight_CE \
            -discX "${ANGLE_BIN_DEG}" \
            -discY "${COM_BIN_A}" \
            -cutoff "${CUTOFF}" \
            -T "${TEMPERATURE}" \
            -Emax "${EMAX}" \
            -title "Crossing Angle vs TCR-pMHC COM Distance" \
            -xlab "Rewrapped global docking crossing angle (deg)" \
            -ylab "Full TCR-pMHC COM distance (A)"

    fi

    # Preserve all CE outputs.
    if [[ -f "pmf-c1-${LOCAL_COORD}.xvg" ]]; then
        mv -f "pmf-c1-${LOCAL_COORD}.xvg" "${FINAL_CE1}"
    fi

    if [[ -f "pmf-c2-${LOCAL_COORD}.xvg" ]]; then
        mv -f "pmf-c2-${LOCAL_COORD}.xvg" "${FINAL_CE2}"
    else
        echo "ERROR: expected CE2 output was not produced."
        exit 1
    fi

    if [[ -f "pmf-c3-${LOCAL_COORD}.xvg" ]]; then
        mv -f "pmf-c3-${LOCAL_COORD}.xvg" "${FINAL_CE3}"
    fi

    # The original PyReweighting script leaves hist2 = pmf_c2 before plotting,
    # so the final PNG corresponds to CE2.
    if [[ -f "2D_Free_energy_surface.png" ]]; then
        mv -f "2D_Free_energy_surface.png" "${FINAL_PNG}"
    else
        echo "ERROR: PyReweighting did not produce 2D_Free_energy_surface.png"
        exit 1
    fi

    if [[ -f "weights.png" ]]; then
        mv -f "weights.png" "${FINAL_BASE}_weights.png"
    fi

    echo
    echo "Finished TCR ${TCR}:"
    echo "  ${RESULTS_DIR}/${FINAL_CE2}"
    echo "  ${RESULTS_DIR}/${FINAL_PNG}"

done


echo
echo "================================================================"
echo "ALL REQUESTED CROSSING-ANGLE / COM FELs COMPLETE"
echo "================================================================"
echo "Trial: ${TRIAL}"
echo "Shared branch cut: ${BRANCH_CUT_DEG} deg"
echo
echo "Final PNG pattern:"
echo "  FEL/systems/<TCR>_${TRIAL}/results/Crossing_Angle_vs_TCR_pMHC_COM/"
echo "  <TCR>_${TRIAL}_Crossing_Angle_vs_TCR_pMHC_COM_FES_CE2.png"
echo "================================================================"
