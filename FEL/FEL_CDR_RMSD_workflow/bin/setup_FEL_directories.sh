#!/bin/bash
set -euo pipefail

# =============================================================================
# setup_FEL_directories.sh
#
# Create a clean FEL project for TCR 06-16.
#
# Usage:
#   bash setup_FEL_directories.sh /scratch/.../FEL 3
#
# Arguments:
#   1 = FEL root directory
#   2 = trial ID; defaults to 3
# =============================================================================

FEL_ROOT=../"
#TRIAL="${2:-3}"
TRIAL=1

SCRIPT_SOURCE_DIR="$(
    cd "$(dirname "${BASH_SOURCE[0]}")"
    pwd
)"

TCRS=(
    06 07 08 09 10 11 12 13 14 15 16
)

mkdir -p \
    "${FEL_ROOT}/scripts" \
    "${FEL_ROOT}/manifests" \
    "${FEL_ROOT}/combined_results"

# Copy the reusable scripts into the clean project.
for script_name in \
    calc_7_CDR_vs_peptide_RMSD.tcl \
    PyReweighting-2D-RMSD-fixed.py \
    run_7_CDR_vs_peptide_FES.sh \
    summarize_FEL_coordinate_ranges.py
do
    if [[ -f "${SCRIPT_SOURCE_DIR}/${script_name}" ]]; then
        cp -f \
            "${SCRIPT_SOURCE_DIR}/${script_name}" \
            "${FEL_ROOT}/scripts/${script_name}"
    else
        echo "WARNING: ${script_name} was not found beside the setup script."
    fi
done

chmod +x \
    "${FEL_ROOT}/scripts/run_7_CDR_vs_peptide_FES.sh" \
    2>/dev/null || true

manifest="${FEL_ROOT}/manifests/system_directories.tsv"

printf \
    "tcr\ttrial\tsystem_dir\tweights_file\tcoordinate_dir\tresult_dir\tlog_dir\n" \
    > "${manifest}"

for tcr in "${TCRS[@]}"; do

    system_dir="${FEL_ROOT}/systems/${tcr}_${TRIAL}"

    mkdir -p \
        "${system_dir}/inputs/gamd_logs" \
        "${system_dir}/coordinates" \
        "${system_dir}/results/combined_CDR" \
        "${system_dir}/results/CDR1_alpha" \
        "${system_dir}/results/CDR2_alpha" \
        "${system_dir}/results/CDR3_alpha" \
        "${system_dir}/results/CDR1_beta" \
        "${system_dir}/results/CDR2_beta" \
        "${system_dir}/results/CDR3_beta" \
        "${system_dir}/logs" \
        "${system_dir}/qc"

    touch "${system_dir}/inputs/PUT_MATCHED_WEIGHTS_FILE_HERE.txt"

    cat > "${system_dir}/inputs/README.txt" <<EOF
System: ${tcr}_${TRIAL}

Required file:
  weights.dat

weights.dat must contain:
  column 1 = beta * boost potential
  column 2 = timestep
  column 3 = boost potential in kcal/mol

The weight rows must correspond one-to-one with the DCD frames used by the
Tcl RMSD script, after applying the same frame window and frame_step.

Original GaMD logs may be stored under:
  inputs/gamd_logs/

Do not assume that every ACCELERATED MD log line corresponds to a DCD frame.
Match the timesteps/output frequency before constructing weights.dat.
EOF

    printf \
        "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "${tcr}" \
        "${TRIAL}" \
        "${system_dir}" \
        "${system_dir}/inputs/weights.dat" \
        "${system_dir}/coordinates" \
        "${system_dir}/results" \
        "${system_dir}/logs" \
        >> "${manifest}"
done

cat > "${FEL_ROOT}/README_DIRECTORY_LAYOUT.txt" <<EOF
FEL project root:
  ${FEL_ROOT}

Layout:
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
        06_${TRIAL}_combined_CDR_vs_peptide_RMSD.dat
        06_${TRIAL}_CDR1_alpha_vs_peptide_RMSD.dat
        06_${TRIAL}_CDR2_alpha_vs_peptide_RMSD.dat
        06_${TRIAL}_CDR3_alpha_vs_peptide_RMSD.dat
        06_${TRIAL}_CDR1_beta_vs_peptide_RMSD.dat
        06_${TRIAL}_CDR2_beta_vs_peptide_RMSD.dat
        06_${TRIAL}_CDR3_beta_vs_peptide_RMSD.dat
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
  1. Edit scripts/calc_7_CDR_vs_peptide_RMSD.tcl:
       tcr_id
       trial_id
       fel_root
       frame_step

  2. Load the matched PSF/DCD in VMD and source the Tcl script.

  3. Put the matched GaMD weight file at:
       systems/<TCR>_<trial>/inputs/weights.dat

  4. After all coordinate files exist, run:
       python scripts/summarize_FEL_coordinate_ranges.py ${FEL_ROOT}

  5. Edit the common axis limits in:
       scripts/run_7_CDR_vs_peptide_FES.sh

  6. Run one system:
       bash scripts/run_7_CDR_vs_peptide_FES.sh ${FEL_ROOT} 06 ${TRIAL}

  7. Repeat for TCR 07-16 after the test run succeeds.
EOF

echo ""
echo "FEL directory tree created:"
echo "  ${FEL_ROOT}"
echo ""
echo "Manifest:"
echo "  ${manifest}"
echo ""
echo "Next, edit:"
echo "  ${FEL_ROOT}/scripts/calc_7_CDR_vs_peptide_RMSD.tcl"
