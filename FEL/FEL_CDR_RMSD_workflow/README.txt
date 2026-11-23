FEL CDR RMSD WORKFLOW
=====================

This bundle creates seven GaMD-reweighted free-energy landscapes per TCR:

1. Combined six-loop CDR RMSD vs peptide RMSD
2. CDR1 alpha RMSD vs peptide RMSD
3. CDR2 alpha RMSD vs peptide RMSD
4. CDR3 alpha RMSD vs peptide RMSD
5. CDR1 beta RMSD vs peptide RMSD
6. CDR2 beta RMSD vs peptide RMSD
7. CDR3 beta RMSD vs peptide RMSD

All coordinates are backbone RMSDs after fitting each frame to the frame-0
MHC backbone (AP1 + BP1).

QUICK START
-----------

1. Create the project tree:

   bash setup_FEL_directories.sh /scratch/.../FEL 3

2. Edit the copied Tcl file:

   /scratch/.../FEL/scripts/calc_7_CDR_vs_peptide_RMSD.tcl

   Set:
     tcr_id
     trial_id
     fel_root
     frame_step

3. Load one matched PSF/DCD in VMD and run:

   source /scratch/.../FEL/scripts/calc_7_CDR_vs_peptide_RMSD.tcl

4. Put the matched weight file here:

   /scratch/.../FEL/systems/06_3/inputs/weights.dat

5. Repeat coordinate extraction for all TCRs.

6. Determine global axis ranges:

   python /scratch/.../FEL/scripts/summarize_FEL_coordinate_ranges.py        /scratch/.../FEL

7. Update the axis-limit arrays in:

   /scratch/.../FEL/scripts/run_7_CDR_vs_peptide_FES.sh

8. Test one TCR:

   bash /scratch/.../FEL/scripts/run_7_CDR_vs_peptide_FES.sh        /scratch/.../FEL 06 3

IMPORTANT
---------

The coordinate files and weights.dat must contain exactly the same frames in
the same order. Matching row counts alone do not prove that the timesteps are
aligned; verify the DCD and GaMD output frequencies.
