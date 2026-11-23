# =============================================================================
# calc_Crossing_Angle_vs_TCR_pMHC_COM_all_11_loaded.tcl
#
# Creates ONE two-column FEL coordinate file per already-loaded TCR system:
#
#   column 1 = signed global TCR-pMHC docking crossing angle (degrees)
#   column 2 = full TCR-to-full pMHC center-of-mass distance (A)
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
# CROSSING-ANGLE DEFINITION
# -------------------------
# For each frame:
#
#   TCR axis = COM(TCR beta backbone) - COM(TCR alpha backbone)
#              DP1 - CP1
#
#   MHC axis = COM(MHC beta backbone) - COM(MHC alpha backbone)
#              BP1 - AP1
#
#   docking normal = COM(full TCR) - COM(full pMHC)
#
# where:
#
#   full TCR COM  = CP1 + DP1, all protein atoms
#   full pMHC COM = AP1 + BP1 + EP1, all protein atoms
#
# The TCR and MHC alpha->beta axes are projected into the plane perpendicular
# to the instantaneous TCR-pMHC docking normal. A signed atan2 angle is then
# calculated in that plane.
#
# This removes gross TCR/pMHC tilt from the crossing-angle coordinate while
# preserving in-plane docking rotation.
#
# IMPORTANT ABOUT ALIGNMENT
# -------------------------
# Unlike the previous RMSD Tcl workflow, this script DOES NOT align or move
# coordinates in memory.
#
# Both CVs are defined entirely from relative vectors and are invariant to
# global translation and rotation.
#
# Therefore:
#   - no MHC-to-frame-0 alignment is needed
#   - loaded trajectories are not modified
#   - you do NOT need to reload them after this analysis
#
# OUTPUT
# ------
# For each TCR:
#
#   FEL/systems/<TCR>_<trial>/coordinates/
#       <TCR>_<trial>_Crossing_Angle_vs_TCR_pMHC_COM.dat
#
# and a QC CSV:
#
#       <TCR>_<trial>_Crossing_Angle_vs_TCR_pMHC_COM_QC.csv
#
# The .dat file contains exactly TWO numeric columns and is directly compatible
# with the current PyReweighting 2D workflow.
#
# The number/order of analyzed frames must match weights.dat exactly.
# =============================================================================


# -----------------------------------------------------------------------------
# USER SETTINGS
# -----------------------------------------------------------------------------

# Root of the existing FEL project.
set fel_root "/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL"

# Current FEL trial.
set trial_id "1"

# Analyze every loaded DCD frame.
# Keep this at 1 if weights.dat has one row per DCD frame.
set frame_step 1

# Time per saved trajectory frame, used only in the QC CSV.
# 4000 frames over 200 ns -> 0.05 ns/frame.
set frame_dt_ns 0.05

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

# Backbone COMs used to construct the crossing-angle axes.

set tcra_axis_text \
    "protein and backbone and segname CP1"

set tcrb_axis_text \
    "protein and backbone and segname DP1"

set mhca_axis_text \
    "protein and backbone and segname AP1"

set mhcb_axis_text \
    "protein and backbone and segname BP1"


# Full-complex COM selections used for CV2 and for the docking-plane normal.
#
# NOTE:
#   - TCR COM includes the COMPLETE CP1 + DP1 chains.
#   - pMHC COM includes the COMPLETE AP1 + BP1 chains PLUS peptide EP1.
#   - all protein atoms are used here, not backbone only.

set tcr_com_text \
    "protein and segname CP1 DP1"

set pmhc_com_text \
    "protein and segname AP1 BP1 EP1"


# -----------------------------------------------------------------------------
# HELPER PROCEDURES
# -----------------------------------------------------------------------------

proc mass_com {sel label} {

    if {[$sel num] == 0} {
        error "Selection '$label' contains zero atoms."
    }

    return [measure center $sel weight mass]
}


proc safe_normalize {v label} {

    set len [veclength $v]

    if {$len < 1.0e-10} {
        error "Cannot normalize '$label': vector length is nearly zero."
    }

    return [vecscale [expr {1.0 / $len}] $v]
}


proc project_to_plane {v normal} {

    # Remove the component of v parallel to the plane normal.

    set parallel \
        [vecscale [vecdot $v $normal] $normal]

    return [vecsub $v $parallel]
}


proc clamp {x lo hi} {

    if {$x < $lo} {
        return $lo
    }

    if {$x > $hi} {
        return $hi
    }

    return $x
}


# -----------------------------------------------------------------------------
# INITIAL VALIDATION
# -----------------------------------------------------------------------------

set molids [molinfo list]

set n_mols [llength $molids]
set n_tcrs [llength $tcr_ids]


puts ""
puts "============================================================"
puts "Global crossing angle vs full TCR-pMHC COM analysis"
puts "============================================================"
puts "Loaded VMD molecules: $n_mols"
puts "Expected TCR systems: $n_tcrs"
puts ""


if {$n_mols != $n_tcrs} {

    puts "ERROR:"
    puts "  This script expects exactly $n_tcrs loaded molecules."
    puts "  Current molecule IDs: $molids"
    puts ""
    puts "  Expected load order:"
    puts "  $tcr_ids"
    puts ""
    puts "Start from a clean VMD session containing only these 11 systems."

    error "Unexpected number of loaded molecules."
}


if {$frame_step < 1} {
    error "frame_step must be >= 1."
}


puts "VMD molecule IDs:"
puts "  $molids"
puts ""

puts "TCR mapping:"

for {set i 0} {$i < $n_tcrs} {incr i} {

    puts "  [lindex $tcr_ids $i] -> molid [lindex $molids $i]"
}

puts ""


# -----------------------------------------------------------------------------
# MAIN LOOP OVER THE 11 LOADED SYSTEMS
# -----------------------------------------------------------------------------

set pi [expr {acos(-1.0)}]


for {set system_index 0} {$system_index < $n_tcrs} {incr system_index} {

    set tcr_id [lindex $tcr_ids $system_index]
    set molid  [lindex $molids $system_index]

    set nframes [molinfo $molid get numframes]


    puts ""
    puts "================================================================"
    puts "TCR $tcr_id    trial $trial_id    molid $molid"
    puts "Frames loaded: $nframes"
    puts "================================================================"


    if {$nframes < 1} {
        error "TCR $tcr_id has no loaded trajectory frames."
    }


    # -------------------------------------------------------------------------
    # OUTPUT DIRECTORY / FILENAMES
    # -------------------------------------------------------------------------

    set coord_dir \
        [file join \
            $fel_root \
            "systems" \
            "${tcr_id}_${trial_id}" \
            "coordinates"]


    file mkdir $coord_dir


    set out_dat \
        [file join \
            $coord_dir \
            "${tcr_id}_${trial_id}_Crossing_Angle_vs_TCR_pMHC_COM.dat"]


    set out_qc \
        [file join \
            $coord_dir \
            "${tcr_id}_${trial_id}_Crossing_Angle_vs_TCR_pMHC_COM_QC.csv"]


    # -------------------------------------------------------------------------
    # CREATE SELECTIONS
    # -------------------------------------------------------------------------

    set sel_tcra \
        [atomselect $molid $tcra_axis_text]

    set sel_tcrb \
        [atomselect $molid $tcrb_axis_text]

    set sel_mhca \
        [atomselect $molid $mhca_axis_text]

    set sel_mhcb \
        [atomselect $molid $mhcb_axis_text]

    set sel_tcr \
        [atomselect $molid $tcr_com_text]

    set sel_pmhc \
        [atomselect $molid $pmhc_com_text]


    # -------------------------------------------------------------------------
    # VALIDATE SELECTIONS
    # -------------------------------------------------------------------------

    foreach pair [list \
        [list $sel_tcra "TCR alpha backbone / CP1"] \
        [list $sel_tcrb "TCR beta backbone / DP1"] \
        [list $sel_mhca "MHC alpha backbone / AP1"] \
        [list $sel_mhcb "MHC beta backbone / BP1"] \
        [list $sel_tcr  "full TCR / CP1+DP1"] \
        [list $sel_pmhc "full pMHC / AP1+BP1+EP1"] \
    ] {

        set sel   [lindex $pair 0]
        set label [lindex $pair 1]


        if {[$sel num] == 0} {

            error \
                "TCR $tcr_id: selection '$label' contains zero atoms."
        }


        puts \
            [format \
                "  %-34s %8d atoms" \
                $label \
                [$sel num]]
    }


    # -------------------------------------------------------------------------
    # OPEN OUTPUT FILES
    # -------------------------------------------------------------------------

    set fh_dat \
        [open $out_dat w]

    set fh_qc \
        [open $out_qc w]


    # IMPORTANT:
    # The .dat file has exactly two numeric columns and NO header so it can
    # be passed directly into np.loadtxt / PyReweighting.

    puts $fh_qc \
        "frame,time_ns,crossing_angle_deg,tcr_pmhc_com_distance_A"


    # -------------------------------------------------------------------------
    # TRACK QC RANGES
    # -------------------------------------------------------------------------

    set n_written 0

    set min_angle  1.0e30
    set max_angle -1.0e30

    set min_dist   1.0e30
    set max_dist  -1.0e30


    # -------------------------------------------------------------------------
    # FRAME LOOP
    # -------------------------------------------------------------------------

    for {set frame 0} {$frame < $nframes} {incr frame $frame_step} {


        foreach sel [list \
            $sel_tcra \
            $sel_tcrb \
            $sel_mhca \
            $sel_mhcb \
            $sel_tcr \
            $sel_pmhc \
        ] {

            $sel frame $frame
        }


        # ---------------------------------------------------------------------
        # MASS-WEIGHTED COMs
        # ---------------------------------------------------------------------

        set com_tcra \
            [mass_com \
                $sel_tcra \
                "TCR alpha backbone"]


        set com_tcrb \
            [mass_com \
                $sel_tcrb \
                "TCR beta backbone"]


        set com_mhca \
            [mass_com \
                $sel_mhca \
                "MHC alpha backbone"]


        set com_mhcb \
            [mass_com \
                $sel_mhcb \
                "MHC beta backbone"]


        set com_tcr \
            [mass_com \
                $sel_tcr \
                "full TCR"]


        set com_pmhc \
            [mass_com \
                $sel_pmhc \
                "full pMHC"]


        # ---------------------------------------------------------------------
        # CV2: FULL TCR-pMHC COM DISTANCE
        #
        # TCR:
        #   CP1 + DP1
        #
        # pMHC:
        #   AP1 + BP1 + EP1
        #
        # The peptide is therefore included in the pMHC COM.
        # ---------------------------------------------------------------------

        set docking_vector \
            [vecsub \
                $com_tcr \
                $com_pmhc]


        set com_distance \
            [veclength \
                $docking_vector]


        # pMHC -> TCR direction defines the instantaneous normal to the
        # projection plane used for the crossing angle.

        set plane_normal \
            [safe_normalize \
                $docking_vector \
                "TCR-pMHC docking vector"]


        # ---------------------------------------------------------------------
        # CV1: SIGNED GLOBAL CROSSING ANGLE
        # ---------------------------------------------------------------------

        # TCR alpha -> beta axis.

        set tcr_axis_raw \
            [vecsub \
                $com_tcrb \
                $com_tcra]


        # MHC alpha -> beta axis.

        set mhc_axis_raw \
            [vecsub \
                $com_mhcb \
                $com_mhca]


        # Remove components parallel to the docking direction.
        #
        # This isolates the in-plane crossing rotation from gross tilt.

        set tcr_axis_projected \
            [project_to_plane \
                $tcr_axis_raw \
                $plane_normal]


        set mhc_axis_projected \
            [project_to_plane \
                $mhc_axis_raw \
                $plane_normal]


        set tcr_axis \
            [safe_normalize \
                $tcr_axis_projected \
                "projected TCR alpha-beta axis"]


        set mhc_axis \
            [safe_normalize \
                $mhc_axis_projected \
                "projected MHC alpha-beta axis"]


        # Signed in-plane angle:
        #
        #   cos(theta) =
        #       mhc_axis dot tcr_axis
        #
        #   sin(theta) =
        #       plane_normal dot
        #       (mhc_axis cross tcr_axis)
        #
        # atan2 returns the angle in:
        #
        #   (-180, +180]


        set cos_theta \
            [clamp \
                [vecdot \
                    $mhc_axis \
                    $tcr_axis] \
                -1.0 \
                1.0]


        set cross_vector \
            [veccross \
                $mhc_axis \
                $tcr_axis]


        set sin_theta \
            [vecdot \
                $plane_normal \
                $cross_vector]


        set angle_rad \
            [expr \
                {atan2($sin_theta, $cos_theta)}]


        set angle_deg \
            [expr \
                {$angle_rad * 180.0 / $pi}]


        # ---------------------------------------------------------------------
        # TIME / OUTPUT
        # ---------------------------------------------------------------------

        set time_ns \
            [expr \
                {$frame * $frame_dt_ns}]


        # Two-column FEL input file.

        puts $fh_dat \
            [format \
                "%.6f %.6f" \
                $angle_deg \
                $com_distance]


        # QC file.

        puts $fh_qc \
            [format \
                "%d,%.6f,%.6f,%.6f" \
                $frame \
                $time_ns \
                $angle_deg \
                $com_distance]


        incr n_written


        # ---------------------------------------------------------------------
        # QC RANGES
        # ---------------------------------------------------------------------

        if {$angle_deg < $min_angle} {
            set min_angle $angle_deg
        }


        if {$angle_deg > $max_angle} {
            set max_angle $angle_deg
        }


        if {$com_distance < $min_dist} {
            set min_dist $com_distance
        }


        if {$com_distance > $max_dist} {
            set max_dist $com_distance
        }


        # Print progress every 500 analyzed frames.

        if {($n_written % 500) == 0} {

            puts \
                [format \
                    "  TCR %s: wrote %5d frames | angle %8.3f deg | COM %8.3f A" \
                    $tcr_id \
                    $n_written \
                    $angle_deg \
                    $com_distance]
        }
    }


    # -------------------------------------------------------------------------
    # CLOSE FILES
    # -------------------------------------------------------------------------

    close $fh_dat
    close $fh_qc


    # -------------------------------------------------------------------------
    # DELETE SELECTIONS
    # -------------------------------------------------------------------------

    foreach sel [list \
        $sel_tcra \
        $sel_tcrb \
        $sel_mhca \
        $sel_mhcb \
        $sel_tcr \
        $sel_pmhc \
    ] {

        $sel delete
    }


    # -------------------------------------------------------------------------
    # TCR SUMMARY
    # -------------------------------------------------------------------------

    puts ""
    puts "TCR $tcr_id complete:"

    puts \
        "  Frames written: $n_written"


    puts \
        [format \
            "  Angle range:    %.3f to %.3f deg" \
            $min_angle \
            $max_angle]


    puts \
        [format \
            "  COM range:      %.3f to %.3f A" \
            $min_dist \
            $max_dist]


    puts "  FEL input:"
    puts "    $out_dat"

    puts "  QC CSV:"
    puts "    $out_qc"


    # -------------------------------------------------------------------------
    # ANGULAR WRAPPING WARNING
    # -------------------------------------------------------------------------

    if {$min_angle < -170.0 || $max_angle > 170.0} {

        puts ""
        puts "  WARNING:"
        puts "    Crossing angle approaches the +/-180 degree boundary."
        puts "    Inspect this TCR for periodic angle wrapping before FEL"
        puts "    reweighting."
    }
}


# -----------------------------------------------------------------------------
# FINAL SUMMARY
# -----------------------------------------------------------------------------

puts ""
puts "================================================================"
puts "ALL TCR CROSSING-ANGLE / COM COORDINATES COMPLETE"
puts "================================================================"

puts "Trial:      $trial_id"
puts "Frame step: $frame_step"

puts ""

puts "No coordinates were aligned or modified in memory."

puts ""

puts "Next step:"
puts "  inspect the QC ranges/raw distributions, then pass each"
puts "  two-column .dat file into the existing PyReweighting CE2"
puts "  workflow."

puts "================================================================"
