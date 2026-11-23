# rg_loaded_all.tcl
# Calculates radius of gyration for already-loaded TCR-pMHC trajectories in VMD.
#
# Assumes:
#   - all 11 PSF/DCD systems are already loaded
#   - loaded molecules are in the same order as TCR 06 through 16
#
# Outputs:
#   ${TCR_NUM}_${trial}_rg.dat
#
# Example:
#   6_3_rg.dat
#   7_3_rg.dat
#   ...
#   16_3_rg.dat
#=================================================================================

# User settings

# Change trial number here
set trial 1

# Assumes loaded molecules are in this TCR order
set tcr_list {06 07 08 09 10 11 12 13 14 15 16}

# Rg selection
# For full TCR-pMHC protein complex:
set rg_selection "protein"

# Output directory
set out_dir "./Rg/"
file mkdir $out_dir

# Helper function

proc strip_leading_zero {s} {
    set x [string trimleft $s "0"]
    if {$x eq ""} {
        return "0"
    } else {
        return $x
    }
}

proc compute_rg_loaded {mol tcr_label trial rg_selection out_dir} {

    puts ""
    puts "Molecule $mol | TCR $tcr_label | Trial $trial"
    puts "Selection: $rg_selection"

    set sel [atomselect $mol $rg_selection]

    if {[$sel num] == 0} {
        puts "WARNING: Rg selection has 0 atoms. Skipping TCR $tcr_label."
        $sel delete
        return
    }

    puts "Atoms selected for Rg: [$sel num]"

    set numframes [molinfo $mol get numframes]
    puts "Frames: $numframes"

    set out_file [file join $out_dir "${tcr_label}_${trial}_rg.dat"]

    set fout [open $out_file w]
    puts $fout "Frame\tRG"

    for {set frame 0} {$frame < $numframes} {incr frame} {

        $sel frame $frame
        $sel update

        set rg [measure rgyr $sel]

        puts $fout "$frame\t$rg"

        if {[expr {$frame % 500}] == 0} {
            puts "Frame $frame / $numframes"
        }
    }

    close $fout
    $sel delete

    puts "Wrote: $out_file"
}

# Main loop over loaded molecules

set mol_list [lsort -integer [molinfo list]]

puts "Loaded molecules: $mol_list"
puts "Output directory: $out_dir"
puts "Rg selection: $rg_selection"

if {[llength $mol_list] != [llength $tcr_list]} {
    puts "WARNING: Number of loaded molecules does not match number of TCR labels."
    puts "Loaded molecules: [llength $mol_list]"
    puts "TCR labels: [llength $tcr_list]"
    puts "Matching by loaded molecule order until one list runs out."
}

set n_mol [llength $mol_list]
set n_tcr [llength $tcr_list]

if {$n_mol < $n_tcr} {
    set n $n_mol
} else {
    set n $n_tcr
}

for {set i 0} {$i < $n} {incr i} {

    set mol [lindex $mol_list $i]
    set tcr_raw [lindex $tcr_list $i]
    set tcr_label [strip_leading_zero $tcr_raw]

    mol top $mol

    puts "Processing loaded molecule $mol as TCR $tcr_label"
    puts "Molecule name: [molinfo $mol get name]"

    compute_rg_loaded $mol $tcr_label $trial $rg_selection $out_dir
}

puts "All Rg calculations finished."
puts "Output directory: $out_dir"
