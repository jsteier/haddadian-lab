# =============================================================================
# run_rmsf_full_chain.tcl

# Calculates residue-level C-alpha RMSF separately for:
#   TCR alpha = CP1 / chain C
#   TCR beta  = DP1 / chain D
#   MHC alpha = AP1 / chain A
#   MHC beta  = BP1 / chain B
#   peptide   = EP1 / chain E

# for ALL 11 TCR systems already loaded into VMD.

# The script reads the molecule IDs from [molinfo list] and pairs them, in order, with:
#       06 07 08 09 10 11 12 13 14 15 16

# ALIGNMENT:
#   Each TCR trajectory is aligned independently to ITS OWN frame 0 using the
#   combined MHC backbone (AP1 + BP1). The transform is then applied to the
#   whole protein complex for that molecule.

# RMSF:
#   One C-alpha RMSF value is reported per residue.

# IMPORTANT:
#   This script modifies the coordinates of ALL loaded trajectories in memory
#   because it aligns the frames in place. Reload the trajectories before
#   unrelated analyses.

# USAGE:
#   1. Load all 11 PSF + DCD systems into VMD in order 06 -> 16.
#   2. Edit OUTPUT_DIR below if desired.

# OUTPUTS PER TCR:
#   ##_TCRa_RMSF.csv
#   ##_TCRb_RMSF.csv
#   ##_MHCa_RMSF.csv
#   ##_MHCb_RMSF.csv
#   ##_peptide_RMSF.csv
#   ##_all_chain_RMSF_long.csv

# =============================================================================


# USER SETTINGS

set OUTPUT_DIR "./RMSF_total"

# Analyze every frame.
# Increase only if you deliberately want to subsample.
set FRAME_STEP 1

# Expected TCR order corresponding to molecule load order.
set TCR_IDS {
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
}


# BIOLOGICAL CHAIN DEFINITIONS

# component_name  segname  chain
set COMPONENTS {
    {TCRa    CP1 C}
    {TCRb    DP1 D}
    {MHCa    AP1 A}
    {MHCb    BP1 B}
    {peptide EP1 E}
}

# Each trajectory is aligned to its own frame 0 using both MHC chains.
set ALIGN_SELECTION "protein and backbone and segname AP1 BP1"

# Entire protein complex receives the alignment transform.
set MOVE_SELECTION "protein and segname AP1 BP1 CP1 DP1 EP1"


# INITIAL VALIDATION

set MOLIDS [molinfo list]
set N_MOLS [llength $MOLIDS]
set N_TCRS [llength $TCR_IDS]

if {$N_MOLS != $N_TCRS} {
    puts ""
    puts "ERROR: Expected exactly $N_TCRS loaded molecules, but found $N_MOLS."
    puts ""
    puts "Expected TCR order:"
    puts "  $TCR_IDS"
    puts ""
    puts "Loaded molecule IDs:"
    puts "  $MOLIDS"
    puts ""
    puts "Load exactly 11 TCR systems in order 06 through 16 and rerun."
    error "Incorrect number of loaded molecules."
}

if {$FRAME_STEP < 1} {
    error "FRAME_STEP must be a positive integer."
}

file mkdir $OUTPUT_DIR



for {set system_index 0} {$system_index < $N_TCRS} {incr system_index} {

    set TCR_ID [lindex $TCR_IDS $system_index]
    set MOLID  [lindex $MOLIDS $system_index]

    set mol_name [molinfo $MOLID get name]
    set nframes  [molinfo $MOLID get numframes]

    puts "  TCR $TCR_ID -> molid $MOLID -> $mol_name -> $nframes frames"
}


# PROCESS EACH LOADED TCR

for {set system_index 0} {$system_index < $N_TCRS} {incr system_index} {

    set TCR_ID [lindex $TCR_IDS $system_index]
    set MOLID  [lindex $MOLIDS $system_index]

    set NFRAMES [molinfo $MOLID get numframes]
    set mol_name [molinfo $MOLID get name]

 

    if {$NFRAMES < 2} {
        puts "ERROR: TCR $TCR_ID / molid $MOLID has fewer than 2 frames."
        error "Trajectory too short for RMSF."
    }


    # CHECK ALIGNMENT SELECTION FOR THIS MOLECULE

    set ref_align [atomselect $MOLID $ALIGN_SELECTION frame 0]
    set n_ref_align [$ref_align num]

    if {$n_ref_align == 0} {
        $ref_align delete
        puts "ERROR: Empty alignment selection for TCR $TCR_ID."
        error "Alignment selection is empty."
    }

    set move_sel [atomselect $MOLID $MOVE_SELECTION]

    if {[$move_sel num] == 0} {
        $ref_align delete
        $move_sel delete
        puts "ERROR: Empty move selection for TCR $TCR_ID."
        error "Move selection is empty."
    }

    puts "Alignment reference atoms: $n_ref_align"


    # ALIGN ALL FRAMES OF THIS TCR TO ITS OWN FRAME 0

    puts "Aligning TCR $TCR_ID to its own frame 0 using MHC backbone..."

    for {set frame 0} {$frame < $NFRAMES} {incr frame} {

        $ref_align frame 0
        $ref_align update

        set mobile_align [atomselect $MOLID $ALIGN_SELECTION frame $frame]

        set n_mobile [$mobile_align num]

        if {$n_mobile != $n_ref_align} {
            $mobile_align delete
            $ref_align delete
            $move_sel delete

            puts "ERROR: Alignment atom-count mismatch."
            puts "TCR       : $TCR_ID"
            puts "Frame     : $frame"
            puts "Reference : $n_ref_align"
            puts "Mobile    : $n_mobile"

            error "Alignment atom-count mismatch."
        }

        set transform [measure fit $mobile_align $ref_align]

        $move_sel frame $frame
        $move_sel update
        $move_sel move $transform

        $mobile_align delete
    }

    puts "Alignment complete for TCR $TCR_ID."
    puts ""


    # OPEN COMBINED LONG-FORM OUTPUT FOR THIS TCR

    set long_path [file join \
        $OUTPUT_DIR \
        "${TCR_ID}_all_chain_RMSF_long.csv" \
    ]

    set long_out [open $long_path w]

    puts $long_out \
        "TCR,component,chain,segname,resid,resname,atom_name,rmsf_A"


    # CALCULATE RMSF FOR EACH CHAIN/COMPONENT

    foreach component_info $COMPONENTS {

        lassign $component_info component segname chain_id

        set selection_text \
            "protein and segname $segname and name CA"

        set sel [atomselect $MOLID $selection_text]

        set natoms [$sel num]

        puts "------------------------------------------------------------"
        puts "TCR       : $TCR_ID"
        puts "Component : $component"
        puts "Selection : $selection_text"

        if {$natoms == 0} {
            puts "WARNING: no CA atoms found for $component. Skipping."
            $sel delete
            continue
        }

        # One RMSF value per selected CA atom/residue.
        set rmsf_values [measure rmsf \
            $sel \
            first 0 \
            last [expr {$NFRAMES - 1}] \
            step $FRAME_STEP \
        ]

        set resids   [$sel get resid]
        set resnames [$sel get resname]
        set names    [$sel get name]

        if {[llength $rmsf_values] != $natoms} {
            $sel delete
            close $long_out
            $ref_align delete
            $move_sel delete

            puts "ERROR: RMSF output length mismatch for TCR $TCR_ID / $component."
            error "RMSF output length does not match selected atom count."
        }

        set output_path [file join \
            $OUTPUT_DIR \
            "${TCR_ID}_${component}_RMSF.csv" \
        ]

        set out [open $output_path w]

        puts $out \
            "TCR,component,chain,segname,resid,resname,atom_name,rmsf_A"

        for {set i 0} {$i < $natoms} {incr i} {

            set resid   [lindex $resids $i]
            set resname [lindex $resnames $i]
            set atom    [lindex $names $i]
            set rmsf    [lindex $rmsf_values $i]

            puts $out \
                "$TCR_ID,$component,$chain_id,$segname,$resid,$resname,$atom,$rmsf"

            puts $long_out \
                "$TCR_ID,$component,$chain_id,$segname,$resid,$resname,$atom,$rmsf"
        }

        close $out
        $sel delete

        puts "Residues analyzed : $natoms"
        puts "Saved             : $output_path"
    }


    # CLEAN UP THIS TCR

    close $long_out

    $ref_align delete
    $move_sel delete

    puts ""
    puts "Completed TCR $TCR_ID."
    puts "Combined output:"
    puts "  $long_path"
    puts ""
}


# FINAL SUMMARY

puts "============================================================"
puts "ALL 11 TCR RMSF CALCULATIONS COMPLETE"
puts "TCRs processed:"
puts "  $TCR_IDS"

puts "Per TCR, the following files were created:"
puts "  <TCR>_TCRa_RMSF.csv"
puts "  <TCR>_TCRb_RMSF.csv"
puts "  <TCR>_MHCa_RMSF.csv"
puts "  <TCR>_MHCb_RMSF.csv"
puts "  <TCR>_peptide_RMSF.csv"
puts "  <TCR>_all_chain_RMSF_long.csv"

puts "  All 11 loaded trajectories have been aligned in memory, reload them before unrelated trajectory analyses."
puts "============================================================"
                                                                                                                                                            1,1
