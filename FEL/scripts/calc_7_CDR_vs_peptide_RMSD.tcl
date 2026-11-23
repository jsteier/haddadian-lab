# =============================================================================
# calc_7_CDR_vs_peptide_RMSD.tcl
#
# Creates seven two-column coordinate files for 2D free-energy landscapes:
#
#   1. Combined six-loop CDR backbone RMSD vs peptide backbone RMSD
#   2. CDR1 alpha backbone RMSD vs peptide backbone RMSD
#   3. CDR2 alpha backbone RMSD vs peptide backbone RMSD
#   4. CDR3 alpha backbone RMSD vs peptide backbone RMSD
#   5. CDR1 beta backbone RMSD vs peptide backbone RMSD
#   6. CDR2 beta backbone RMSD vs peptide backbone RMSD
#   7. CDR3 beta backbone RMSD vs peptide backbone RMSD
#
# Alignment:
#   Every analyzed frame is aligned to frame 0 using the MHC backbone
#   (AP1 + BP1). This preserves CDR and peptide motion relative to the
#   MHC platform.
#
# Segment definitions:
#   AP1 = MHC alpha
#   BP1 = MHC beta
#   CP1 = TCR alpha
#   DP1 = TCR beta
#   EP1 = peptide
#
# Load one matched PSF/DCD system in VMD, edit USER SETTINGS, and source this
# file. The script calculates all seven coordinates in one pass.
#
# IMPORTANT:
#   This script moves the protein coordinates in the currently loaded molecule
#   during alignment. Reload the trajectory before unrelated analyses.
# =============================================================================


# -----------------------------------------------------------------------------
# USER SETTINGS
# -----------------------------------------------------------------------------

set tcr_id "16"
set trial_id "1"

# Molecule currently marked as "top".
set molid [molinfo top]

# Root of the FEL project created by setup_FEL_directories.sh.
# Replace this with the actual absolute path.
set fel_root "/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL/"

# Analyze every frame. If changed, the GaMD weight file must be subsampled with
# exactly the same frame selection and frame order.
set frame_step 1

# TCR 07 alpha CDR3 was listed as both 116-129 and 116-130.
set tcr07_alpha_cdr3_end 129


# -----------------------------------------------------------------------------
# PER-TCR CDR DEFINITIONS
# -----------------------------------------------------------------------------

set cdr_ranges_by_tcr [dict create \
    06 [dict create \
        CDR1_alpha {CP1 47 51} CDR2_alpha {CP1 69 73} \
        CDR3_alpha {CP1 108 121} CDR1_beta {DP1 49 53} \
        CDR2_beta {DP1 71 76} CDR3_beta {DP1 113 127}] \
    07 [dict create \
        CDR1_alpha {CP1 53 58} CDR2_alpha {CP1 76 82} \
        CDR3_alpha [list CP1 116 $tcr07_alpha_cdr3_end] \
        CDR1_beta {DP1 49 53} CDR2_beta {DP1 71 76} \
        CDR3_beta {DP1 113 127}] \
    08 [dict create \
        CDR1_alpha {CP1 47 51} CDR2_alpha {CP1 69 73} \
        CDR3_alpha {CP1 107 118} CDR1_beta {DP1 45 49} \
        CDR2_beta {DP1 67 72} CDR3_beta {DP1 109 121}] \
    09 [dict create \
        CDR1_alpha {CP1 46 51} CDR2_alpha {CP1 69 75} \
        CDR3_alpha {CP1 109 121} CDR1_beta {DP1 45 49} \
        CDR2_beta {DP1 67 72} CDR3_beta {DP1 109 124}] \
    10 [dict create \
        CDR1_alpha {CP1 47 53} CDR2_alpha {CP1 71 78} \
        CDR3_alpha {CP1 112 125} CDR1_beta {DP1 44 48} \
        CDR2_beta {DP1 66 71} CDR3_beta {DP1 108 123}] \
    11 [dict create \
        CDR1_alpha {CP1 47 51} CDR2_alpha {CP1 69 73} \
        CDR3_alpha {CP1 108 121} CDR1_beta {DP1 49 53} \
        CDR2_beta {DP1 71 76} CDR3_beta {DP1 113 127}] \
    12 [dict create \
        CDR1_alpha {CP1 47 51} CDR2_alpha {CP1 69 73} \
        CDR3_alpha {CP1 108 121} CDR1_beta {DP1 49 53} \
        CDR2_beta {DP1 71 76} CDR3_beta {DP1 113 127}] \
    13 [dict create \
        CDR1_alpha {CP1 45 50} CDR2_alpha {CP1 68 75} \
        CDR3_alpha {CP1 109 121} CDR1_beta {DP1 44 49} \
        CDR2_beta {DP1 67 71} CDR3_beta {DP1 108 121}] \
    14 [dict create \
        CDR1_alpha {CP1 47 51} CDR2_alpha {CP1 69 73} \
        CDR3_alpha {CP1 108 121} CDR1_beta {DP1 49 53} \
        CDR2_beta {DP1 71 76} CDR3_beta {DP1 113 127}] \
    15 [dict create \
        CDR1_alpha {CP1 45 50} CDR2_alpha {CP1 68 75} \
        CDR3_alpha {CP1 109 121} CDR1_beta {DP1 44 49} \
        CDR2_beta {DP1 67 71} CDR3_beta {DP1 108 121}] \
    16 [dict create \
        CDR1_alpha {CP1 47 51} CDR2_alpha {CP1 69 73} \
        CDR3_alpha {CP1 108 119} CDR1_beta {DP1 44 49} \
        CDR2_beta {DP1 67 71} CDR3_beta {DP1 108 119}] \
]

set loop_order {
    CDR1_alpha
    CDR2_alpha
    CDR3_alpha
    CDR1_beta
    CDR2_beta
    CDR3_beta
}

set coordinate_order {
    combined_CDR
    CDR1_alpha
    CDR2_alpha
    CDR3_alpha
    CDR1_beta
    CDR2_beta
    CDR3_beta
}


# -----------------------------------------------------------------------------
# VALIDATION
# -----------------------------------------------------------------------------

if {$molid < 0} {
    error "No molecule is loaded in VMD."
}

if {![dict exists $cdr_ranges_by_tcr $tcr_id]} {
    error "No CDR definitions exist for TCR $tcr_id."
}

if {$frame_step < 1} {
    error "frame_step must be an integer greater than or equal to 1."
}

set nframes [molinfo $molid get numframes]

if {$nframes < 2} {
    error "The loaded molecule has fewer than two frames."
}

foreach segment {AP1 BP1 CP1 DP1 EP1} {
    set test_selection \
        [atomselect $molid "protein and segname $segment" frame 0]

    set atom_count [$test_selection num]
    $test_selection delete

    if {$atom_count == 0} {
        error "No protein atoms were found with segname $segment."
    }
}


# -----------------------------------------------------------------------------
# OUTPUT DIRECTORIES
# -----------------------------------------------------------------------------

set system_dir \
    [file join $fel_root systems "${tcr_id}_${trial_id}"]

set coordinate_dir \
    [file join $system_dir coordinates]

file mkdir $coordinate_dir

set wide_output_file \
    [file join \
        $coordinate_dir \
        "${tcr_id}_${trial_id}_all_CDR_and_peptide_RMSD.csv"]


# -----------------------------------------------------------------------------
# BUILD SELECTION STRINGS
# -----------------------------------------------------------------------------

set cdr_ranges [dict get $cdr_ranges_by_tcr $tcr_id]

set selection_text_by_coordinate [dict create]
set combined_terms {}

foreach loop_name $loop_order {

    lassign \
        [dict get $cdr_ranges $loop_name] \
        segment \
        first_resid \
        last_resid

    set loop_term \
        "(segname $segment and resid $first_resid to $last_resid)"

    lappend combined_terms $loop_term

    dict set \
        selection_text_by_coordinate \
        $loop_name \
        "protein and backbone and $loop_term"
}

set combined_union [join $combined_terms " or "]

dict set \
    selection_text_by_coordinate \
    combined_CDR \
    "protein and backbone and ($combined_union)"

set fit_text \
    "protein and backbone and segname AP1 BP1"

set peptide_text \
    "protein and backbone and segname EP1"

set move_text \
    "protein and segname AP1 BP1 CP1 DP1 EP1"


# -----------------------------------------------------------------------------
# CREATE REFERENCE AND MOBILE SELECTIONS
# -----------------------------------------------------------------------------

set reference_fit \
    [atomselect $molid $fit_text frame 0]

set mobile_fit \
    [atomselect $molid $fit_text]

set reference_peptide \
    [atomselect $molid $peptide_text frame 0]

set mobile_peptide \
    [atomselect $molid $peptide_text]

set move_selection \
    [atomselect $molid $move_text]

if {[$reference_fit num] < 3} {
    error "The MHC fitting selection contains fewer than three atoms."
}

if {[$reference_peptide num] == 0} {
    error "The peptide backbone selection contains zero atoms."
}

set reference_by_coordinate [dict create]
set mobile_by_coordinate [dict create]

foreach coordinate_name $coordinate_order {

    set selection_text \
        [dict get $selection_text_by_coordinate $coordinate_name]

    set reference_selection \
        [atomselect $molid $selection_text frame 0]

    set mobile_selection \
        [atomselect $molid $selection_text]

    if {[$reference_selection num] == 0} {
        error "$coordinate_name selected zero backbone atoms."
    }

    if {[$reference_selection num] != [$mobile_selection num]} {
        error "$coordinate_name reference/mobile atom counts differ."
    }

    dict set \
        reference_by_coordinate \
        $coordinate_name \
        $reference_selection

    dict set \
        mobile_by_coordinate \
        $coordinate_name \
        $mobile_selection
}


# -----------------------------------------------------------------------------
# OPEN SEVEN TWO-COLUMN OUTPUT FILES
# -----------------------------------------------------------------------------

set output_handle_by_coordinate [dict create]
set output_path_by_coordinate [dict create]

foreach coordinate_name $coordinate_order {

    set output_path \
        [file join \
            $coordinate_dir \
            "${tcr_id}_${trial_id}_${coordinate_name}_vs_peptide_RMSD.dat"]

    set output_handle [open $output_path w]

    puts $output_handle \
        "# ${coordinate_name}_backbone_RMSD_A Peptide_backbone_RMSD_A"

    dict set \
        output_handle_by_coordinate \
        $coordinate_name \
        $output_handle

    dict set \
        output_path_by_coordinate \
        $coordinate_name \
        $output_path
}

set wide_output_handle [open $wide_output_file w]

puts $wide_output_handle \
    "frame,combined_CDR_RMSD_A,CDR1_alpha_RMSD_A,CDR2_alpha_RMSD_A,CDR3_alpha_RMSD_A,CDR1_beta_RMSD_A,CDR2_beta_RMSD_A,CDR3_beta_RMSD_A,peptide_RMSD_A"


# -----------------------------------------------------------------------------
# REPORT SETTINGS
# -----------------------------------------------------------------------------

puts ""
puts "============================================================"
puts "TCR                 : $tcr_id"
puts "Trial               : $trial_id"
puts "Molecule ID         : $molid"
puts "Frames loaded       : $nframes"
puts "Frame step          : $frame_step"
puts "MHC fitting atoms   : [$reference_fit num]"
puts "Peptide atoms       : [$reference_peptide num]"
puts "Coordinate directory: $coordinate_dir"
puts "============================================================"

foreach coordinate_name $coordinate_order {

    set reference_selection \
        [dict get $reference_by_coordinate $coordinate_name]

    puts \
        [format \
            "  %-15s %d backbone atoms" \
            $coordinate_name \
            [$reference_selection num]]
}


# -----------------------------------------------------------------------------
# PROCESS THE TRAJECTORY ONCE
# -----------------------------------------------------------------------------

set analyzed_frames 0

for {set frame 0} {$frame < $nframes} {incr frame $frame_step} {

    $mobile_fit frame $frame
    $mobile_peptide frame $frame
    $move_selection frame $frame

    foreach coordinate_name $coordinate_order {
        set mobile_selection \
            [dict get $mobile_by_coordinate $coordinate_name]

        $mobile_selection frame $frame
    }

    # Align the complete complex to the frame-0 MHC backbone.
    set transformation \
        [measure fit $mobile_fit $reference_fit weight mass]

    $move_selection move $transformation

    # Peptide RMSD is shared by all seven landscapes.
    set peptide_rmsd \
        [measure rmsd $mobile_peptide $reference_peptide]

    set rmsd_by_coordinate [dict create]

    foreach coordinate_name $coordinate_order {

        set mobile_selection \
            [dict get $mobile_by_coordinate $coordinate_name]

        set reference_selection \
            [dict get $reference_by_coordinate $coordinate_name]

        set coordinate_rmsd \
            [measure rmsd $mobile_selection $reference_selection]

        dict set \
            rmsd_by_coordinate \
            $coordinate_name \
            $coordinate_rmsd

        set output_handle \
            [dict get $output_handle_by_coordinate $coordinate_name]

        puts $output_handle \
            "[format %.6f $coordinate_rmsd] [format %.6f $peptide_rmsd]"
    }

    puts $wide_output_handle \
        "$frame,\
[format %.6f [dict get $rmsd_by_coordinate combined_CDR]],\
[format %.6f [dict get $rmsd_by_coordinate CDR1_alpha]],\
[format %.6f [dict get $rmsd_by_coordinate CDR2_alpha]],\
[format %.6f [dict get $rmsd_by_coordinate CDR3_alpha]],\
[format %.6f [dict get $rmsd_by_coordinate CDR1_beta]],\
[format %.6f [dict get $rmsd_by_coordinate CDR2_beta]],\
[format %.6f [dict get $rmsd_by_coordinate CDR3_beta]],\
[format %.6f $peptide_rmsd]"

    incr analyzed_frames
}


# -----------------------------------------------------------------------------
# CLEAN UP
# -----------------------------------------------------------------------------

foreach coordinate_name $coordinate_order {

    set output_handle \
        [dict get $output_handle_by_coordinate $coordinate_name]

    close $output_handle

    set reference_selection \
        [dict get $reference_by_coordinate $coordinate_name]

    set mobile_selection \
        [dict get $mobile_by_coordinate $coordinate_name]

    $reference_selection delete
    $mobile_selection delete
}

close $wide_output_handle

$reference_fit delete
$mobile_fit delete
$reference_peptide delete
$mobile_peptide delete
$move_selection delete


# -----------------------------------------------------------------------------
# FINISH
# -----------------------------------------------------------------------------

puts ""
puts "============================================================"
puts "RMSD coordinate extraction complete."
puts "Analyzed frames: $analyzed_frames"
puts ""
puts "Seven PyReweighting input files:"
foreach coordinate_name $coordinate_order {
    puts "  [dict get $output_path_by_coordinate $coordinate_name]"
}
puts ""
puts "Wide QC table:"
puts "  $wide_output_file"
puts ""
puts "The matching GaMD weight file must contain exactly"
puts "$analyzed_frames rows representing the same frames in the same order."
puts "============================================================"
