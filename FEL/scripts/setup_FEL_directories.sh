#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# setup_FEL_directories.sh
#
# Create a clean FEL project for TCR 06-16.
#
# Usage:
#   bash setup_FEL_directories.sh /full/path/to/FEL 3
#
# Arguments:
#   1 = FEL root directory
#   2 = trial ID; defaults to 3
# =============================================================================

if [[ $# -lt 1 ]]; then
    echo "Usage:"
    echo "  bash setup_FEL_directories.sh /full/path/to/FEL [trial]"
    exit 1
fi

FEL_ROOT=(../)
TRIAL=(1)

SCRIPT_SOURCE_DIR="$(
    cd "$(dirname "${BASH_SOURCE[0]}")"
    pwd
)"

TCRS=(
    06
    07
    08
    09
    10
    11
    12
    13
    14
    15
    16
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

mkdir -p \
    "${FEL_ROOT}/scripts" \
    "${FEL_ROOT}/systems" \
    "${FEL_ROOT}/manifests" \
    "${FEL_ROOT}/combined_results"

# -----------------------------------------------------------------------------
# Copy reusable scripts into the clean project
# -----------------------------------------------------------------------------

SCRIPTS_TO_COPY=(
    calc_7_CDR_vs_peptide_RMSD.tcl
    PyReweighting-2D-RMSD-fixed.py
    run_7_CDR_vs_peptide_FES.sh
    summarize_FEL_coordinate_ranges.py
)

for script_name in "${SCRIPTS_TO_COPY[@]}"; do
    source_path="${SCRIPT_SOURCE_DIR}/${script_name}"
    destination_path="${FEL_ROOT}/scripts/${script_name}"

    if [[ -f "${source_path}" ]]; then
        cp -f "${source_path}" "${destination_path}"
        echo "Copied: ${script_name}"
    else
        echo "WARNING: Reusable script was not found:"
        echo "  ${source_path}"
    fi
done

chmod +x \
    "${FEL_ROOT}/scripts/run_7_CDR_vs_peptide_FES.sh" \
    "${FEL_ROOT}/scripts/summarize_FEL_coordinate_ranges.py" \
    2>/dev/null || true

# -----------------------------------------------------------------------------
# Create manifest
# -----------------------------------------------------------------------------

manifest="${FEL_ROOT}/manifests/system_directories.tsv"

printf '%s\n' \
    $'tcr\ttrial\tsystem_dir\tweights_file\tcoordinate_dir\tresult_dir\tlog_dir' \
    > "${manifest}"

# -----------------------------------------------------------------------------
# Create one clean directory tree per TCR
# -----------------------------------------------------------------------------

for tcr in "${TCRS[@]}"; do
    system_dir="${FEL_ROOT}/systems/${tcr}_${TRIAL}"

    mkdir -p \
        "${system_dir}/inputs/gamd_logs" \
        "${system_dir}/coordinates" \
        "${system_dir}/logs" \
        "${system_dir}/qc"

    for coordinate_name in "${COORDINATES[@]}"; do
        mkdir -p "${system_dir}/results/${coordinate_name}"
    done

    cat > "${system_dir}/inputs/README.txt" <<README_EOF
System: ${tcr}_${TRIAL}

Required weight file:
  ${system_dir}/inputs/weights.dat

Expected weights.dat format:
  Column 1 = beta multiplied by the GaMD boost potential
  Column 2 = timestep
  Column 3 = GaMD boost potential in kcal/mol

The weight rows must correspond one-to-one with the DCD frames analyzed by:
  calc_7_CDR_vs_peptide_RMSD.tcl

The RMSD coordinate files and weights.dat must use:
  - the same first frame
  - the same last frame
  - the same frame stride
  - the same frame order

Original GaMD logs may be stored under:
  ${system_dir}/inputs/gamd_logs/

Do not assume every ACCELERATED MD line corresponds to one saved DCD frame.
Match the GaMD and DCD output timesteps before constructing weights.dat.
README_EOF

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${tcr}" \
        "${TRIAL}" \
        "${system_dir}" \
        "${system_dir}/inputs/weights.dat" \
        "${system_dir}/coordinates" \
        "${system_dir}/results" \
        "${system_dir}/logs" \
        >> "${manifest}"
done

# -----------------------------------------------------------------------------
# Write a project-level guide
# -----------------------------------------------------------------------------

guide="${FEL_ROOT}/README_DIRECTORY_LAYOUT.txt"

cat > "${guide}" <<GUIDE_EOF
FEL project root:
  ${FEL_ROOT}

Directory layout:

  scripts/
    calc_7_CDR_vs_peptide_RMSD.tcl
    PyReweighting-2D-RMSD-fixed.py
    run_7_CDR_vs_peptide_FES.sh
    summarize_FEL_coordinate_ranges.py

  systems/
    06_${TRIAL}/
      inputs/
        weights.dat
        gamd_logs/
      coordinates/
      results/
        combined_CDR/
        CDR1_alpha/
        CDR2_alpha/
        CDR3_alpha/
        CDR1_beta/
        CDR2_beta/
        CDR3_beta/
      logs/
      qc/

    07_${TRIAL}/
    ...
    16_${TRIAL}/

  manifests/
    system_directories.tsv

  combined_results/

Workflow:

  1. Edit:
       ${FEL_ROOT}/scripts/calc_7_CDR_vs_peptide_RMSD.tcl

     Set:
       tcr_id
       trial_id
       fel_root
       frame_step

  2. Load the matched PSF and DCD in VMD.

  3. Source the Tcl script.

  4. Put the matched GaMD weight file at:
       systems/TCR_trial/inputs/weights.dat

  5. After all coordinate files exist, run:
       python ${FEL_ROOT}/scripts/summarize_FEL_coordinate_ranges.py ${FEL_ROOT}

  6. Update the shared axis limits in:
       ${FEL_ROOT}/scripts/run_7_CDR_vs_peptide_FES.sh

  7. Test one system:
       bash ${FEL_ROOT}/scripts/run_7_CDR_vs_peptide_FES.sh ${FEL_ROOT} 06 ${TRIAL}

  8. Repeat for TCR 07 through TCR 16.
GUIDE_EOF

echo
echo "============================================================"
echo "FEL directory tree created successfully."
echo
echo "FEL root:"
echo "  ${FEL_ROOT}"
echo
echo "Manifest:"
echo "  ${manifest}"
echo
echo "Project guide:"
echo "  ${guide}"
echo
echo "Next file to edit:"
echo "  ${FEL_ROOT}/scripts/calc_7_CDR_vs_peptide_RMSD.tcl"
echo "============================================================"
