# =============================================================================
# calc_Interface_RMSD_vs_TCR_MHC_Interface_COM_all_11.tcl
#
# ONE 2D FEL coordinate file per TCR:
#
#   x = interface backbone RMSD (Angstrom)
#   y = distance between:
#         COM of TCR-side interface residues (CP1 + DP1)
#         COM of MHC-side interface residues (AP1 + BP1)
#
# INTERFACE RESIDUES ARE DEFINED ONCE FROM FRAME 0 AND THEN HELD FIXED.
#
# TCR-side interface:
#   - all CDR1/CDR2/CDR3 residues on TCR alpha and beta
#   - plus any TCR residue whose heavy atoms are within 4.5 A of MHC or peptide
#
# MHC-side interface:
#   - any MHC residue whose heavy atoms are within 4.5 A of TCR or peptide
#
# Peptide:
#   - all EP1 residues
#
# Interface RMSD:
#   backbone atoms (N, CA, C, O) from TCR interface + MHC interface + peptide
#
# COM distance:
#   mass-weighted COM of all heavy atoms in the TCR interface
#   versus mass-weighted COM of all heavy atoms in the MHC interface
#   (peptide excluded from both COMs)
#
# ALIGNMENT:
#   each frame is aligned to that system's own frame 0 using the full
#   MHC alpha+beta backbone (AP1 + BP1), matching the current FEL convention.
#
# EXPECTED VMD LOAD ORDER:
#   06 07 08 09 10 11 12 13 14 15 16
#
# OUTPUT:
#   FEL/systems/<TCR>_<trial>/coordinates/
#      <TCR>_<trial>_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat
#      <TCR>_<trial>_Interface_RMSD_vs_TCR_MHC_Interface_COM_QC.csv
#      <TCR>_<trial>_interface_residue_manifest.txt
#
# IMPORTANT:
#   The .dat file must have the same number/order of frames as weights.dat.
#   This script aligns coordinates IN MEMORY.
# =============================================================================


# -----------------------------------------------------------------------------
# USER SETTINGS
# -----------------------------------------------------------------------------

set FEL_ROOT "/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL/"
set TRIAL_ID "1"

set INTERFACE_CUTOFF 4.5
set FRAME_STEP 1

# Keep peptide in the interface RMSD coordinate.
# Peptide is never part of the TCR-vs-MHC COM distance.
set INCLUDE_PEPTIDE_IN_INTERFACE_RMSD 1

set TCR_IDS {
    06 07 08 09 10 11 12 13 14 15 16
}


# -----------------------------------------------------------------------------
# CDR DEFINITIONS
# order:
# a1s a1e a2s a2e a3s a3e b1s b1e b2s b2e b3s b3e
# -----------------------------------------------------------------------------

array set CDR {
    06 {47 51 69 73 108 121 49 53 71 76 113 127}
    07 {53 58 76 82 116 129 49 53 71 76 113 127}
    08 {47 51 69 73 107 118 45 49 67 72 109 121}
    09 {46 51 69 75 109 121 45 49 67 72 109 124}
    10 {47 53 71 78 112 125 44 48 66 71 108 123}
    11 {47 51 69 73 108 121 49 53 71 76 113 127}
    12 {47 51 69 73 108 121 49 53 71 76 113 127}
    13 {45 50 68 75 109 121 44 49 67 71 108 121}
    14 {47 51 69 73 108 121 49 53 71 76 113 127}
    15 {45 50 68 75 109 121 44 49 67 71 108 121}
    16 {47 51 69 73 108 119 44 49 67 71 108 119}
}


# -----------------------------------------------------------------------------
# HELPERS
# -----------------------------------------------------------------------------

proc unique_sorted_resids {values} {
    if {[llength $values] == 0} {
        return {}
    }
    return [lsort -integer -unique $values]
}

proc resid_clause {segname resid_list} {
    if {[llength $resid_list] == 0} {
        return "(segname $segname and resid -999999)"
    }
    return "(segname $segname and resid [join $resid_list { }])"
}

proc cdr_selection {cdr_values} {

    lassign $cdr_values \
        a1s a1e a2s a2e a3s a3e \
        b1s b1e b2s b2e b3s b3e

    set alpha \
        "(segname CP1 and ((resid $a1s to $a1e) or (resid $a2s to $a2e) or (resid $a3s to $a3e)))"

    set beta \
        "(segname DP1 and ((resid $b1s to $b1e) or (resid $b2s to $b2e) or (resid $b3s to $b3e)))"

    return "(($alpha) or ($beta))"
}


# -----------------------------------------------------------------------------
# VALIDATE MOLECULE COUNT
# -----------------------------------------------------------------------------

set MOLIDS [molinfo list]

if {[llength $MOLIDS] != [llength $TCR_IDS]} {

    puts ""
    puts "ERROR: Expected exactly [llength $TCR_IDS] loaded molecules."
    puts "Loaded molecule IDs : $MOLIDS"
    puts "Expected TCR order  : $TCR_IDS"
    puts ""

    error "Load exactly the 11 TCR systems in order 06 through 16."
}

if {$FRAME_STEP < 1} {
    error "FRAME_STEP must be >= 1."
}


# -----------------------------------------------------------------------------
# REPORT LOAD ORDER
# -----------------------------------------------------------------------------

puts ""
puts "============================================================"
puts "INTERFACE RMSD vs TCR-MHC INTERFACE COM DISTANCE"
puts "============================================================"
puts "Interface cutoff : $INTERFACE_CUTOFF A"
puts "Frame step       : $FRAME_STEP"
puts ""

for {set i 0} {$i < [llength $TCR_IDS]} {incr i} {
    set tcr [lindex $TCR_IDS $i]
    set mol [lindex $MOLIDS $i]
    puts "TCR $tcr -> molid $mol -> [molinfo $mol get name] -> [molinfo $mol get numframes] frames"
}

puts "============================================================"
puts ""


# -----------------------------------------------------------------------------
# PROCESS EACH TCR
# -----------------------------------------------------------------------------

for {set i 0} {$i < [llength $TCR_IDS]} {incr i} {

    set TCR_ID [lindex $TCR_IDS $i]
    set MOLID  [lindex $MOLIDS $i]
    set NFRAMES [molinfo $MOLID get numframes]

    if {$NFRAMES < 2} {
        error "TCR $TCR_ID has fewer than two frames."
    }

    puts ""
    puts "################################################################"
    puts "PROCESSING TCR $TCR_ID"
    puts "molid  : $MOLID"
    puts "frames : $NFRAMES"
    puts "################################################################"


    # -------------------------------------------------------------------------
    # FRAME-0 TCR INTERFACE RESIDUES
    # -------------------------------------------------------------------------

    set CDR_TEXT [cdr_selection $CDR($TCR_ID)]

    set cdr_alpha_sel [atomselect $MOLID \
        "($CDR_TEXT) and segname CP1" frame 0]

    set cdr_beta_sel [atomselect $MOLID \
        "($CDR_TEXT) and segname DP1" frame 0]

    set contact_alpha_sel [atomselect $MOLID \
        "same residue as ((segname CP1 and noh) and within $INTERFACE_CUTOFF of (segname AP1 BP1 EP1 and noh))" \
        frame 0]

    set contact_beta_sel [atomselect $MOLID \
        "same residue as ((segname DP1 and noh) and within $INTERFACE_CUTOFF of (segname AP1 BP1 EP1 and noh))" \
        frame 0]

    set TCR_ALPHA_RESIDS [unique_sorted_resids \
        [concat [$cdr_alpha_sel get resid] [$contact_alpha_sel get resid]]]

    set TCR_BETA_RESIDS [unique_sorted_resids \
        [concat [$cdr_beta_sel get resid] [$contact_beta_sel get resid]]]

    $cdr_alpha_sel delete
    $cdr_beta_sel delete
    $contact_alpha_sel delete
    $contact_beta_sel delete


    # -------------------------------------------------------------------------
    # FRAME-0 MHC INTERFACE RESIDUES
    # -------------------------------------------------------------------------

    set contact_mhca_sel [atomselect $MOLID \
        "same residue as ((segname AP1 and noh) and within $INTERFACE_CUTOFF of (segname CP1 DP1 EP1 and noh))" \
        frame 0]

    set contact_mhcb_sel [atomselect $MOLID \
        "same residue as ((segname BP1 and noh) and within $INTERFACE_CUTOFF of (segname CP1 DP1 EP1 and noh))" \
        frame 0]

    set MHC_ALPHA_RESIDS [unique_sorted_resids [$contact_mhca_sel get resid]]
    set MHC_BETA_RESIDS  [unique_sorted_resids [$contact_mhcb_sel get resid]]

    $contact_mhca_sel delete
    $contact_mhcb_sel delete


    # -------------------------------------------------------------------------
    # ALL PEPTIDE RESIDUES
    # -------------------------------------------------------------------------

    set peptide_sel [atomselect $MOLID "segname EP1" frame 0]
    set PEPTIDE_RESIDS [unique_sorted_resids [$peptide_sel get resid]]
    $peptide_sel delete


    if {[llength $TCR_ALPHA_RESIDS] == 0 && [llength $TCR_BETA_RESIDS] == 0} {
        error "TCR $TCR_ID: no TCR-side interface residues found."
    }

    if {[llength $MHC_ALPHA_RESIDS] == 0 && [llength $MHC_BETA_RESIDS] == 0} {
        error "TCR $TCR_ID: no MHC-side interface residues found."
    }


    # -------------------------------------------------------------------------
    # FIXED SELECTION STRINGS
    # -------------------------------------------------------------------------

    set TCRA_CLAUSE [resid_clause CP1 $TCR_ALPHA_RESIDS]
    set TCRB_CLAUSE [resid_clause DP1 $TCR_BETA_RESIDS]

    set MHCA_CLAUSE [resid_clause AP1 $MHC_ALPHA_RESIDS]
    set MHCB_CLAUSE [resid_clause BP1 $MHC_BETA_RESIDS]

    set PEPTIDE_CLAUSE [resid_clause EP1 $PEPTIDE_RESIDS]

    set TCR_INTERFACE_TEXT \
        "(($TCRA_CLAUSE) or ($TCRB_CLAUSE))"

    set MHC_INTERFACE_TEXT \
        "(($MHCA_CLAUSE) or ($MHCB_CLAUSE))"

    # COM coordinates use all heavy atoms in each side's interface.
    set TCR_COM_TEXT \
        "($TCR_INTERFACE_TEXT) and noh"

    set MHC_COM_TEXT \
        "($MHC_INTERFACE_TEXT) and noh"

    # Interface RMSD uses backbone atoms only.
    if {$INCLUDE_PEPTIDE_IN_INTERFACE_RMSD} {

        set INTERFACE_RMSD_TEXT \
            "((($TCR_INTERFACE_TEXT) or ($MHC_INTERFACE_TEXT) or ($PEPTIDE_CLAUSE)) and name N CA C O)"

    } else {

        set INTERFACE_RMSD_TEXT \
            "((($TCR_INTERFACE_TEXT) or ($MHC_INTERFACE_TEXT)) and name N CA C O)"
    }

    # Fit to the full MHC alpha+beta backbone.
    set ALIGN_TEXT \
        "segname AP1 BP1 and name N CA C O"

    # Apply the transform to the whole protein complex.
    set MOVE_TEXT \
        "segname AP1 BP1 CP1 DP1 EP1"


    # -------------------------------------------------------------------------
    # OUTPUT PATHS
    # -------------------------------------------------------------------------

    set SYSTEM_DIR [file join \
        $FEL_ROOT systems "${TCR_ID}_${TRIAL_ID}"]

    set COORD_DIR [file join \
        $SYSTEM_DIR coordinates]

    file mkdir $COORD_DIR

    set DAT_PATH [file join \
        $COORD_DIR \
        "${TCR_ID}_${TRIAL_ID}_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat"]

    set QC_PATH [file join \
        $COORD_DIR \
        "${TCR_ID}_${TRIAL_ID}_Interface_RMSD_vs_TCR_MHC_Interface_COM_QC.csv"]

    set MANIFEST_PATH [file join \
        $COORD_DIR \
        "${TCR_ID}_${TRIAL_ID}_interface_residue_manifest.txt"]


    # -------------------------------------------------------------------------
    # SAVE EXACT RESIDUES USED
    # -------------------------------------------------------------------------

    set manifest [open $MANIFEST_PATH w]

    puts $manifest "TCR: $TCR_ID"
    puts $manifest "Interface cutoff: $INTERFACE_CUTOFF A"
    puts $manifest ""
    puts $manifest "TCR alpha / CP1 interface residues:"
    puts $manifest "$TCR_ALPHA_RESIDS"
    puts $manifest ""
    puts $manifest "TCR beta / DP1 interface residues:"
    puts $manifest "$TCR_BETA_RESIDS"
    puts $manifest ""
    puts $manifest "MHC alpha / AP1 interface residues:"
    puts $manifest "$MHC_ALPHA_RESIDS"
    puts $manifest ""
    puts $manifest "MHC beta / BP1 interface residues:"
    puts $manifest "$MHC_BETA_RESIDS"
    puts $manifest ""
    puts $manifest "Peptide / EP1 residues:"
    puts $manifest "$PEPTIDE_RESIDS"
    puts $manifest ""
    puts $manifest "Interface RMSD selection:"
    puts $manifest "$INTERFACE_RMSD_TEXT"
    puts $manifest ""
    puts $manifest "TCR COM selection:"
    puts $manifest "$TCR_COM_TEXT"
    puts $manifest ""
    puts $manifest "MHC COM selection:"
    puts $manifest "$MHC_COM_TEXT"

    close $manifest


    # -------------------------------------------------------------------------
    # REFERENCE/MOBILE SELECTIONS
    # -------------------------------------------------------------------------

    set REF_ALIGN [atomselect $MOLID $ALIGN_TEXT frame 0]
    set REF_INTERFACE [atomselect $MOLID $INTERFACE_RMSD_TEXT frame 0]

    set MOBILE_ALIGN [atomselect $MOLID $ALIGN_TEXT]
    set MOBILE_INTERFACE [atomselect $MOLID $INTERFACE_RMSD_TEXT]

    set TCR_COM_SEL [atomselect $MOLID $TCR_COM_TEXT]
    set MHC_COM_SEL [atomselect $MOLID $MHC_COM_TEXT]

    set MOVE_SEL [atomselect $MOLID $MOVE_TEXT]

    if {[$REF_ALIGN num] < 3} {
        error "TCR $TCR_ID: alignment selection is too small."
    }

    if {[$REF_INTERFACE num] < 3} {
        error "TCR $TCR_ID: interface RMSD selection is too small."
    }

    if {[$TCR_COM_SEL num] == 0} {
        error "TCR $TCR_ID: TCR interface COM selection is empty."
    }

    if {[$MHC_COM_SEL num] == 0} {
        error "TCR $TCR_ID: MHC interface COM selection is empty."
    }

    puts ""
    puts "TCR alpha interface residues : $TCR_ALPHA_RESIDS"
    puts "TCR beta interface residues  : $TCR_BETA_RESIDS"
    puts "MHC alpha interface residues : $MHC_ALPHA_RESIDS"
    puts "MHC beta interface residues  : $MHC_BETA_RESIDS"
    puts "Peptide residues             : $PEPTIDE_RESIDS"
    puts ""
    puts "Interface RMSD atoms         : [$REF_INTERFACE num]"
    puts "TCR interface heavy atoms    : [$TCR_COM_SEL num]"
    puts "MHC interface heavy atoms    : [$MHC_COM_SEL num]"


    # -------------------------------------------------------------------------
    # OUTPUT FILES
    # -------------------------------------------------------------------------

    set dat_out [open $DAT_PATH w]
    puts $dat_out \
        "# Interface_backbone_RMSD_A TCR_to_MHC_interface_COM_distance_A"

    set qc_out [open $QC_PATH w]
    puts $qc_out \
        "frame,interface_backbone_RMSD_A,TCR_to_MHC_interface_COM_distance_A"


    # -------------------------------------------------------------------------
    # FRAME LOOP
    # -------------------------------------------------------------------------

    set ANALYZED_FRAMES 0

    for {set frame 0} {$frame < $NFRAMES} {incr frame $FRAME_STEP} {

        $MOBILE_ALIGN frame $frame
        $MOBILE_INTERFACE frame $frame
        $TCR_COM_SEL frame $frame
        $MHC_COM_SEL frame $frame
        $MOVE_SEL frame $frame

        # Align full MHC backbone to its own frame-0 MHC backbone.
        set transform [measure fit \
            $MOBILE_ALIGN \
            $REF_ALIGN \
            weight mass]

        $MOVE_SEL move $transform

        # CV1: fixed-interface backbone RMSD.
        set interface_rmsd [measure rmsd \
            $MOBILE_INTERFACE \
            $REF_INTERFACE]

        # CV2: mass-weighted COM distance between TCR-side and MHC-side interface.
        set tcr_com [measure center \
            $TCR_COM_SEL \
            weight mass]

        set mhc_com [measure center \
            $MHC_COM_SEL \
            weight mass]

        set dx [expr {[lindex $tcr_com 0] - [lindex $mhc_com 0]}]
        set dy [expr {[lindex $tcr_com 1] - [lindex $mhc_com 1]}]
        set dz [expr {[lindex $tcr_com 2] - [lindex $mhc_com 2]}]

        set com_distance [expr {sqrt($dx*$dx + $dy*$dy + $dz*$dz)}]

        puts $dat_out \
            "[format %.6f $interface_rmsd] [format %.6f $com_distance]"

        puts $qc_out \
            "$frame,[format %.6f $interface_rmsd],[format %.6f $com_distance]"

        incr ANALYZED_FRAMES
    }


    # -------------------------------------------------------------------------
    # CLEANUP
    # -------------------------------------------------------------------------

    close $dat_out
    close $qc_out

    $REF_ALIGN delete
    $REF_INTERFACE delete
    $MOBILE_ALIGN delete
    $MOBILE_INTERFACE delete
    $TCR_COM_SEL delete
    $MHC_COM_SEL delete
    $MOVE_SEL delete

    puts ""
    puts "TCR $TCR_ID COMPLETE"
    puts "Analyzed frames : $ANALYZED_FRAMES"
    puts "FEL input       : $DAT_PATH"
    puts "QC table        : $QC_PATH"
    puts "Manifest        : $MANIFEST_PATH"
}


puts ""
puts "============================================================"
puts "ALL 11 INTERFACE FEL COORDINATE FILES COMPLETE"
puts "============================================================"
puts "column 1 = interface backbone RMSD (A)"
puts "column 2 = TCR-interface to MHC-interface COM distance (A)"
puts "============================================================"
