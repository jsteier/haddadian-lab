# =============================================================================
# calc_TCR_vs_MHC_RMSD_all_11_loaded.tcl
#
# Creates ONE two-column FEL coordinate file per TCR:
#
#   column 1 = full TCR alpha+beta backbone RMSD (A)
#              CP1 + DP1, across the COMPLETE chains
#
#   column 2 = full MHC alpha+beta backbone RMSD (A)
#              AP1 + BP1, across the COMPLETE chains
#
# The peptide (EP1) is not included in either RMSD coordinate.
#
# ALIGNMENT
# ---------
# Every frame is aligned to that TCR system's own frame 0 using the complete
# MHC alpha+beta backbone (AP1 + BP1). This matches the alignment convention
# used in the previous CDR-vs-peptide FEL workflow.
#
# Therefore:
#   - MHC RMSD mainly reports internal MHC conformational deviation.
#   - TCR RMSD reports full-chain TCR alpha+beta deviation relative to the
#     MHC platform, including TCR motion relative to the MHC.
#
# ASSUMPTIONS
# -----------
# The 11 systems are already loaded in VMD in this order:
#
#   06, 07, 08, 09, 10, 11, 12, 13, 14, 15, 16
#
# Segment definitions:
#   AP1 = MHC alpha
#   BP1 = MHC beta
#   CP1 = TCR alpha
#   DP1 = TCR beta
#   EP1 = peptide
#
# OUTPUT
# ------
# For each TCR:
#
#   FEL/systems/<TCR>_<trial>/coordinates/
#       <TCR>_<trial>_TCR_vs_MHC_RMSD.dat
#
# and a QC CSV:
#
#       <TCR>_<trial>_TCR_vs_MHC_RMSD_QC.csv
#
# IMPORTANT
# ---------
# The .dat file contains exactly TWO numeric columns and is directly compatible
# with the current PyReweighting 2D workflow.
#
# The number/order of analyzed frames must match weights.dat exactly.
#
# This script aligns coordinates IN MEMORY. Reload the trajectories before
# unrelated analyses.
# =============================================================================


# -----------------------------------------------------------------------------
# USER SETTINGS
# -----------------------------------------------------------------------------

# Root of the existing FEL project.
set fel_root "/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL/"

# Current FEL trial.
set trial_id "1"

# Analyze every loaded DCD frame.
# Keep this at 1 if weights.dat has one row per DCD frame.
set frame_step 1

# Expected TCR order = VMD molecule load order.
set tcr_ids {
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


# -----------------------------------------------------------------------------
# SELECTIONS
# -----------------------------------------------------------------------------

# Full TCR alpha + beta CHAINS, using all backbone atoms across CP1 and DP1.
set tcr_text \
    "protein and backbone and segname CP1 DP1"

# Full MHC alpha + beta CHAINS, using all backbone atoms across AP1 and BP1.
set mhc_text \
    "protein and backbone and segname AP1 BP1"

# Apply each alignment transform to the complete protein complex.
set move_text \
    "protein and segname AP1 BP1 CP1 DP1 EP1"


# -----------------------------------------------------------------------------
# INITIAL VALIDATION
# -----------------------------------------------------------------------------

set molids [molinfo list]

if {[llength $molids] != [llength $tcr_ids]} {

    puts ""
    puts "ERROR: Expected exactly [llength $tcr_ids] loaded systems."
    puts "Loaded molecule IDs: $molids"
    puts "Expected TCR order : $tcr_ids"
    puts ""

    error "Load exactly TCRs 06-16 in the correct order and rerun."
}

if {$frame_step < 1} {
    error "frame_step must be an integer >= 1."
}


# -----------------------------------------------------------------------------
# REPORT THE LOAD-ORDER MAPPING BEFORE DOING ANYTHING
# -----------------------------------------------------------------------------

puts ""
puts "============================================================"
puts "TCR RMSD vs MHC RMSD FEL COORDINATE EXTRACTION"
puts "============================================================"
puts ""
puts "TCR coordinate:"
puts "  Full TCR alpha + beta backbone = CP1 + DP1"
puts ""
puts "MHC coordinate:"
puts "  Full MHC alpha + beta backbone = AP1 + BP1"
puts ""
puts "Alignment:"
puts "  Full MHC alpha + beta backbone -> each system's own frame 0"
puts ""
puts "VMD molecule mapping:"
puts ""

for {set i 0} {$i < [llength $tcr_ids]} {incr i} {

    set tcr_id [lindex $tcr_ids $i]
    set molid  [lindex $molids $i]

    puts "  TCR $tcr_id -> molid $molid -> [molinfo $molid get name] -> [molinfo $molid get numframes] frames"
}

puts ""
puts "============================================================"
puts ""


# -----------------------------------------------------------------------------
# PROCESS ALL 11 TCRs
# -----------------------------------------------------------------------------

for {set i 0} {$i < [llength $tcr_ids]} {incr i} {

    set tcr_id [lindex $tcr_ids $i]
    set molid  [lindex $molids $i]

    set nframes [molinfo $molid get numframes]

    if {$nframes < 2} {
        error "TCR $tcr_id / molid $molid has fewer than 2 frames."
    }

    puts ""
    puts "################################################################"
    puts "PROCESSING TCR $tcr_id"
    puts "molid        : $molid"
    puts "frames       : $nframes"
    puts "frame step   : $frame_step"
    puts "################################################################"
    puts ""


    # -------------------------------------------------------------------------
    # OUTPUT DIRECTORIES
    # -------------------------------------------------------------------------

    set system_dir \
        [file join $fel_root systems "${tcr_id}_${trial_id}"]

    set coordinate_dir \
        [file join $system_dir coordinates]

    file mkdir $coordinate_dir

    set dat_path \
        [file join \
            $coordinate_dir \
            "${tcr_id}_${trial_id}_TCR_vs_MHC_RMSD.dat"]

    set qc_path \
        [file join \
            $coordinate_dir \
            "${tcr_id}_${trial_id}_TCR_vs_MHC_RMSD_QC.csv"]


    # -------------------------------------------------------------------------
    # CREATE FRAME-0 REFERENCES
    # -------------------------------------------------------------------------

    set reference_mhc \
        [atomselect $molid $mhc_text frame 0]

    set reference_tcr \
        [atomselect $molid $tcr_text frame 0]

    set mobile_mhc \
        [atomselect $molid $mhc_text]

    set mobile_tcr \
        [atomselect $molid $tcr_text]

    set move_selection \
        [atomselect $molid $move_text]

    set n_mhc [$reference_mhc num]
    set n_tcr [$reference_tcr num]

    if {$n_mhc < 3} {
        error "TCR $tcr_id: MHC backbone selection contains fewer than 3 atoms."
    }

    if {$n_tcr < 3} {
        error "TCR $tcr_id: TCR backbone selection contains fewer than 3 atoms."
    }

    if {$n_mhc != [$mobile_mhc num]} {
        error "TCR $tcr_id: MHC reference/mobile atom counts differ."
    }

    if {$n_tcr != [$mobile_tcr num]} {
        error "TCR $tcr_id: TCR reference/mobile atom counts differ."
    }


    # -------------------------------------------------------------------------
    # OPEN OUTPUT FILES
    # -------------------------------------------------------------------------

    set dat_out [open $dat_path w]

    puts $dat_out \
        "# Full_TCR_alpha_beta_backbone_RMSD_A Full_MHC_alpha_beta_backbone_RMSD_A"

    set qc_out [open $qc_path w]

    puts $qc_out \
        "frame,TCR_alpha_beta_backbone_RMSD_A,MHC_alpha_beta_backbone_RMSD_A"


    # -------------------------------------------------------------------------
    # REPORT SELECTION SIZE
    # -------------------------------------------------------------------------

    puts "Full TCR alpha+beta backbone atoms : $n_tcr"
    puts "Full MHC alpha+beta backbone atoms : $n_mhc"
    puts "Output                            : $dat_path"
    puts ""


    # -------------------------------------------------------------------------
    # PROCESS THE TRAJECTORY
    # -------------------------------------------------------------------------

    set analyzed_frames 0

    for {set frame 0} {$frame < $nframes} {incr frame $frame_step} {

        $mobile_mhc frame $frame
        $mobile_tcr frame $frame
        $move_selection frame $frame

        # Fit the complete MHC alpha+beta backbone to its frame-0 reference.
        # Mass weighting matches the previous FEL extraction convention.
        set transformation \
            [measure fit $mobile_mhc $reference_mhc weight mass]

        # Apply the MHC-derived transformation to the entire complex.
        $move_selection move $transformation

        # Full TCR alpha+beta backbone RMSD.
        set tcr_rmsd \
            [measure rmsd $mobile_tcr $reference_tcr]

        # Full MHC alpha+beta backbone RMSD after the MHC fit.
        set mhc_rmsd \
            [measure rmsd $mobile_mhc $reference_mhc]

        puts $dat_out \
            "[format %.6f $tcr_rmsd] [format %.6f $mhc_rmsd]"

        puts $qc_out \
            "$frame,[format %.6f $tcr_rmsd],[format %.6f $mhc_rmsd]"

        incr analyzed_frames
    }


    # -------------------------------------------------------------------------
    # CLEAN UP THIS SYSTEM
    # -------------------------------------------------------------------------

    close $dat_out
    close $qc_out

    $reference_mhc delete
    $reference_tcr delete
    $mobile_mhc delete
    $mobile_tcr delete
    $move_selection delete

    puts ""
    puts "TCR $tcr_id complete."
    puts "Analyzed frames : $analyzed_frames"
    puts "FEL input       : $dat_path"
    puts "QC table        : $qc_path"
    puts ""
    puts "weights.dat for TCR $tcr_id must also contain exactly"
    puts "$analyzed_frames rows representing the same frames in the same order."
}


# -----------------------------------------------------------------------------
# FINAL SUMMARY
# -----------------------------------------------------------------------------

puts ""
puts "============================================================"
puts "ALL TCR-vs-MHC RMSD COORDINATE FILES COMPLETE"
puts "============================================================"
puts ""
puts "Each .dat file contains:"
puts "  column 1 = full TCR alpha+beta backbone RMSD (A)"
puts "  column 2 = full MHC alpha+beta backbone RMSD (A)"
puts ""
puts "The next step is CE2 GaMD reweighting with the matched weights.dat file."
puts "============================================================"
