# ============================================================
# run_fit_angle.tcl

# Uses least-squares axis fitting.
# Assumes all PSF/DCD trajectories are already loaded in VMD.

# Output:
#   one CSV per loaded molecule:
#   frame,time_ns,angle_change_deg

# Default measurement:
#   angle between TCR best-fit axis at frame i
#   and TCR best-fit axis at frame 0

# Chain definitions:
#   C/D = TCRa/TCRb
# ============================================================

# USER SETTINGS

set OUTDIR "./"

# Change this if your frame spacing is different.
# Example: 0.2 ns/frame if frames are every 200 ps.
set TIME_PER_FRAME_NS 0.2

# TCR selection used to define the fitted axis.
# can update to segnames instead (CP1, DP1)
set TCR_SEL_TEXT "protein and chain C D and name CA"

# If chain selection fails, try segname instead, for example:
# set TCR_SEL_TEXT "protein and segname PROC PROD and name CA"

# Treat fitted line as an axis, not an arrow.
# This avoids artificial 180-degree flips.
set TREAT_AS_AXIS 1

# least-squares function

proc lsq { x } {
    set N [llength $x]
    set xtot 0
    set d [expr {0.5 * ($N - 1)}]

    set i 0.0
    foreach elem $x {
        set xtot [expr {$xtot + ($i - $d) * $elem}]
        set i [expr {$i + 1.0}]
    }

    return $xtot
}

proc best_fit_axis { sel } {
    set vx [lsq [$sel get x]]
    set vy [lsq [$sel get y]]
    set vz [lsq [$sel get z]]

    set norm [expr {sqrt($vx*$vx + $vy*$vy + $vz*$vz)}]

    if {$norm == 0} {
        return {}
    }

    return [list [expr {$vx/$norm}] [expr {$vy/$norm}] [expr {$vz/$norm}]]
}

proc angle_between_axes { v1 v2 treat_as_axis } {
    set costheta [vecdot $v1 $v2]

    if {$treat_as_axis == 1} {
        set costheta [expr {abs($costheta)}]
    }

    if {$costheta > 1.0} { set costheta 1.0 }
    if {$costheta < -1.0} { set costheta -1.0 }

    set pi [expr {acos(-1.0)}]
    set angle [expr {180.0 * acos($costheta) / $pi}]

    return $angle
}

proc clean_name { name molid } {
    set base [file rootname [file tail $name]]
    if {$base eq ""} {
        set base "mol_${molid}"
    }
    regsub -all {[^A-Za-z0-9_.-]} $base "_" base
    return $base
}

# Main function for one molecule

proc measure_tcr_angle_for_mol { mol seltext outdir time_per_frame_ns treat_as_axis } {

    set nframes [molinfo $mol get numframes]
    set molname [molinfo $mol get name]
    set clean [clean_name $molname $mol]

    puts "Molecule ID: $mol"
    puts "Name: $molname"
    puts "Frames: $nframes"
    puts "Selection: $seltext"

    if {$nframes < 2} {
        puts "WARNING: Molecule $mol has fewer than 2 frames. Skipping."
        return
    }

    set sel [atomselect $mol $seltext frame 0]

    if {[$sel num] < 2} {
        puts "ERROR: Selection has fewer than 2 atoms for molecule $mol."
        puts "Selection was: $seltext"
        puts "Skipping this molecule."
        $sel delete
        return
    }

    puts "Selected atoms: [$sel num]"

    # Reference TCR axis from frame 0
    set ref_axis [best_fit_axis $sel]

    if {$ref_axis eq ""} {
        puts "ERROR: Could not calculate reference axis for molecule $mol."
        $sel delete
        return
    }

    puts "Reference frame 0 axis: $ref_axis"

    set outfile "${outdir}/${clean}_angle_change.csv"
    set out [open $outfile w]

    puts $out "molid,molname,frame,time_ns,angle_change_deg"

    for {set f 0} {$f < $nframes} {incr f} {
        $sel frame $f
        $sel update

        set curr_axis [best_fit_axis $sel]

        if {$curr_axis eq ""} {
            puts $out "$mol,$molname,$f,[expr {$f * $time_per_frame_ns}],nan"
        } else {
            set angle [angle_between_axes $ref_axis $curr_axis $treat_as_axis]
            set time_ns [expr {$f * $time_per_frame_ns}]
            puts $out "$mol,$molname,$f,$time_ns,$angle"
        }

        if {[expr {$f % 100}] == 0} {
            puts "Processed frame $f / $nframes"
        }
    }

    close $out
    $sel delete

    puts "Wrote: $outfile"
}

# Run for all loaded molecules

file mkdir $OUTDIR

set mols [molinfo list]

puts ""
puts "Loaded molecules: $mols"
puts "Output directory: $OUTDIR"

foreach mol $mols {
    measure_tcr_angle_for_mol $mol $TCR_SEL_TEXT $OUTDIR $TIME_PER_FRAME_NS $TREAT_AS_AXIS
}
