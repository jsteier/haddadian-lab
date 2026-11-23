# =============================================================================
# run_cdr-p_dis.tcl

# measures cdr loop - peptide -- center of geometry distances
# first load all psfs + dcds into VMD (06 -> 16)

# assumes:
#       MHC alpha   AP1
#       MHC beta    BP1
#       TCR alpha   CP1
#       TCR beta    DP1
#       peptide     EP1


# Output
# For every TCR, six CSV files:

#   06_TCRa_CDR1_peptide_COG_distance.csv
#   06_TCRa_CDR2_peptide_COG_distance.csv
#   06_TCRa_CDR3_peptide_COG_distance.csv
#   06_TCRb_CDR1_peptide_COG_distance.csv
#   06_TCRb_CDR2_peptide_COG_distance.csv
#   06_TCRb_CDR3_peptide_COG_distance.csv

# Columns:
#   frame_0based,time_ns,distance_A

# Distance definition
# -------------------
# Euclidean distance between:
#   center of geometry of the selected CDR loop
#   and
#   center of geometry of the COMPLETE peptide.

Default selections use HEAVY ATOMS only.
# =============================================================================


# USER SETTINGS

# Directory where all CSVs will be written.
set OUTPUT_ROOT "./"

# TCR order MUST match the order the 11 molecules were loaded into VMD.
set TCR_ORDER {06 07 08 09 10 11 12 13 14 15 16}

# Segment names.
set TCR_ALPHA_SEG "CP1"
set TCR_BETA_SEG  "DP1"
set PEPTIDE_SEG   "EP1"

# "heavy" = exclude hydrogens
# "all"   = use every atom
set ATOM_MODE "heavy"

# timing for stride-5 200-ns DCDs.
set FRAME_DT_NS 0.05

# Set this to the actual time represented by DCD frame 0.
# Leave at 0.0 for plots from 0-t time
set FIRST_FRAME_TIME_NS 0.0

# Optional time filtering.
# Use -1 to mean "no limit".
set START_NS -1
set STOP_NS  -1


# cdr loop ranges (tcr specific)

array set CDR_RANGES {

    06 {
        TCRa_CDR1 47 51
        TCRa_CDR2 69 73
        TCRa_CDR3 108 121
        TCRb_CDR1 49 53
        TCRb_CDR2 71 76
        TCRb_CDR3 113 127
    }

    07 {
        TCRa_CDR1 53 58
        TCRa_CDR2 76 82
        TCRa_CDR3 116 129
        TCRb_CDR1 49 53
        TCRb_CDR2 71 76
        TCRb_CDR3 113 127
    }

    08 {
        TCRa_CDR1 47 51
        TCRa_CDR2 69 73
        TCRa_CDR3 107 118
        TCRb_CDR1 45 49
        TCRb_CDR2 67 72
        TCRb_CDR3 109 121
    }

    09 {
        TCRa_CDR1 46 51
        TCRa_CDR2 69 75
        TCRa_CDR3 109 121
        TCRb_CDR1 45 49
        TCRb_CDR2 67 72
        TCRb_CDR3 109 124
    }

    10 {
        TCRa_CDR1 47 53
        TCRa_CDR2 71 78
        TCRa_CDR3 112 125
        TCRb_CDR1 44 48
        TCRb_CDR2 66 71
        TCRb_CDR3 108 123
    }

    11 {
        TCRa_CDR1 47 51
        TCRa_CDR2 69 73
        TCRa_CDR3 108 121
        TCRb_CDR1 49 53
        TCRb_CDR2 71 76
        TCRb_CDR3 113 127
    }

    12 {
        TCRa_CDR1 47 51
        TCRa_CDR2 69 73
        TCRa_CDR3 108 121
        TCRb_CDR1 49 53
        TCRb_CDR2 71 76
        TCRb_CDR3 113 127
    }

    13 {
        TCRa_CDR1 45 50
        TCRa_CDR2 68 75
        TCRa_CDR3 109 121
        TCRb_CDR1 44 49
        TCRb_CDR2 67 71
        TCRb_CDR3 108 121
    }

    14 {
        TCRa_CDR1 47 51
        TCRa_CDR2 69 73
        TCRa_CDR3 108 121
        TCRb_CDR1 49 53
        TCRb_CDR2 71 76
        TCRb_CDR3 113 127
    }

    15 {
        TCRa_CDR1 45 50
        TCRa_CDR2 68 75
        TCRa_CDR3 109 121
        TCRb_CDR1 44 49
        TCRb_CDR2 67 71
        TCRb_CDR3 108 121
    }

    16 {
        TCRa_CDR1 47 51
        TCRa_CDR2 69 73
        TCRa_CDR3 108 119
        TCRb_CDR1 44 49
        TCRb_CDR2 67 71
        TCRb_CDR3 108 119
    }
}


# HELPER FUNCTIONS

proc get_atom_suffix {atom_mode} {

    if {$atom_mode eq "heavy"} {
        return " and noh"
    }

    if {$atom_mode eq "all"} {
        return ""
    }

    error "ATOM_MODE must be either 'heavy' or 'all'."
}


proc distance_between_points {p1 p2} {

    set dx [expr {[lindex $p1 0] - [lindex $p2 0]}]
    set dy [expr {[lindex $p1 1] - [lindex $p2 1]}]
    set dz [expr {[lindex $p1 2] - [lindex $p2 2]}]

    return [expr {sqrt($dx*$dx + $dy*$dy + $dz*$dz)}]
}


proc validate_residue_range {sel start_resid end_resid label} {

    set present [lsort -integer -unique [$sel get resid]]

    for {set resid $start_resid} {$resid <= $end_resid} {incr resid} {

        if {[lsearch -exact $present $resid] < 0} {
            error "$label is missing expected residue $resid"
        }
    }
}


# SETUP

file mkdir $OUTPUT_ROOT

set molids [molinfo list]
set n_mols [llength $molids]
set n_tcrs [llength $TCR_ORDER]

if {$n_mols != $n_tcrs} {

    puts ""
    puts "ERROR:"
    puts "  VMD currently contains $n_mols molecules."
    puts "  This script expects exactly $n_tcrs molecules:"
    puts "  $TCR_ORDER"
    puts ""
    puts "Unload any unrelated molecules, or edit TCR_ORDER/molecule mapping."
    error "Loaded molecule count does not match TCR_ORDER."
}

set atom_suffix [get_atom_suffix $ATOM_MODE]

puts "CDR -> PEPTIDE CENTER-OF-GEOMETRY DISTANCE ANALYSIS"
puts "Loaded molecule IDs : $molids"
puts "TCR order           : $TCR_ORDER"
puts "Atom mode           : $ATOM_MODE"
puts "First-frame time    : $FIRST_FRAME_TIME_NS ns"
puts "Output root         : $OUTPUT_ROOT"


# MAIN LOOP

for {set i 0} {$i < $n_tcrs} {incr i} {

    set molid [lindex $molids $i]
    set tcr   [lindex $TCR_ORDER $i]

    if {![info exists CDR_RANGES($tcr)]} {
        error "No CDR ranges defined for TCR $tcr."
    }

    set nframes [molinfo $molid get numframes]

    puts ""
    puts "------------------------------------------------------------"
    puts "TCR $tcr"
    puts "molid   : $molid"
    puts "frames  : $nframes"
    puts "------------------------------------------------------------"

    # Complete peptide selection

    set peptide_seltext "segname $PEPTIDE_SEG$atom_suffix"
    set peptide_sel [atomselect $molid $peptide_seltext]

    if {[$peptide_sel num] == 0} {
        $peptide_sel delete
        error "TCR $tcr: peptide selection is empty: $peptide_seltext"
    }

    puts "Peptide selection: $peptide_seltext"
    puts "Peptide atoms    : [$peptide_sel num]"

    # Create selections + files for all six loops

    array unset loop_sel
    array unset loop_fp
    array unset loop_start
    array unset loop_end
    array unset loop_seg

    set range_data $CDR_RANGES($tcr)

    foreach {label start_resid end_resid} $range_data {

        if {[string match "TCRa_*" $label]} {
            set segname $TCR_ALPHA_SEG
        } elseif {[string match "TCRb_*" $label]} {
            set segname $TCR_BETA_SEG
        } else {
            error "Unrecognized CDR label: $label"
        }

        set seltext \
            "segname $segname and resid $start_resid to $end_resid$atom_suffix"

        set sel [atomselect $molid $seltext]

        if {[$sel num] == 0} {
            $sel delete
            $peptide_sel delete
            error "TCR $tcr: empty selection for $label: $seltext"
        }

        validate_residue_range \
            $sel \
            $start_resid \
            $end_resid \
            "TCR $tcr $label"

        set outfile \
            [file join \
                $OUTPUT_ROOT \
                "${tcr}_${label}_peptide_COG_distance.csv"]

        set fp [open $outfile w]

        puts $fp "frame_0based,time_ns,distance_A"

        set loop_sel($label)   $sel
        set loop_fp($label)    $fp
        set loop_start($label) $start_resid
        set loop_end($label)   $end_resid
        set loop_seg($label)   $segname

        puts \
            "$label | $segname:$start_resid-$end_resid | [$sel num] atoms"
    }

    # Frame loop

    set frames_written 0

    for {set frame 0} {$frame < $nframes} {incr frame} {

        set time_ns \
            [expr {$FIRST_FRAME_TIME_NS + $frame * $FRAME_DT_NS}]

        if {$START_NS >= 0 && $time_ns < $START_NS} {
            continue
        }

        if {$STOP_NS >= 0 && $time_ns > $STOP_NS} {
            continue
        }

        # Explicitly set the frame for every selection.
        $peptide_sel frame $frame

        set peptide_cog [measure center $peptide_sel]

        foreach {label start_resid end_resid} $range_data {

            set sel $loop_sel($label)
            set fp  $loop_fp($label)

            $sel frame $frame

            set cdr_cog [measure center $sel]

            set dist \
                [distance_between_points $cdr_cog $peptide_cog]

            puts $fp \
                [format "%d,%.6f,%.6f" \
                    $frame \
                    $time_ns \
                    $dist]
        }

        incr frames_written

        if {$frame % 500 == 0} {
            puts \
                "TCR $tcr: processed frame $frame / [expr {$nframes - 1}]"
        }
    }

    # Close and delete VMD objects

    foreach {label start_resid end_resid} $range_data {

        close $loop_fp($label)
        $loop_sel($label) delete
    }

    $peptide_sel delete

    puts ""
    puts "TCR $tcr complete."
    puts "Frames written per CDR: $frames_written"
}


puts "ALL CDR-PEPTIDE DISTANCE CALCULATIONS COMPLETE"
puts "Output directory:"
puts "  $OUTPUT_ROOT"
