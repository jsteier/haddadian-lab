FEL project root:
  ../

Directory layout:

  scripts/
    calc_7_CDR_vs_peptide_RMSD.tcl
    PyReweighting-2D-RMSD-fixed.py
    run_7_CDR_vs_peptide_FES.sh
    summarize_FEL_coordinate_ranges.py

  systems/
    06_1/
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

    07_1/
    ...
    16_1/

  manifests/
    system_directories.tsv

  combined_results/

Workflow:

  1. Edit:
       ..//scripts/calc_7_CDR_vs_peptide_RMSD.tcl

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
       python ..//scripts/summarize_FEL_coordinate_ranges.py ../

  6. Update the shared axis limits in:
       ..//scripts/run_7_CDR_vs_peptide_FES.sh

  7. Test one system:
       bash ..//scripts/run_7_CDR_vs_peptide_FES.sh ../ 06 1

  8. Repeat for TCR 07 through TCR 16.
