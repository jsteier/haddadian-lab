# chain_rmsd_loaded_aligned.tcl
# Computes chain-specific RMSD for already-loaded, already-aligned TCR-pMHC trajectories.
# Outputs:
#   ${TCR_NUM}_${trial}_${chain}_rmsd.dat
#
# Example:
#   6_3_A_rmsd.dat
#   6_3_B_rmsd.dat
#   ...
#   16_3_E_rmsd.dat

# User settings
# Change trial number here
set trial 3

# Assumes loaded molecules are in this TCR order
set tcr_list {06 07 08 09 10 11 12 13 14 15 16}

# Chains in TCR-pMHC system
set chain_list {A B C D E}

# Output directory
set out_dir "./RMSD_chains"
file mkdir $out_dir

# RMSD selection for each chain
# Since the full trajectories are already backbone-aligned, this does NOT do extra fitting.
set rmsd_atom_selection "protein and chain %s and backbone"

# Helper function

proc strip_leading_zero {s} {
    set x [string trimleft $s "0"]
    if {$x eq ""} {
        return "0"
    } else {
        return $x
    }
}

proc compute_chain_rmsd_no_fit {mol tcr_label trial chain sel_template out_dir} {

    set sel_text [format $sel_template $chain]

    puts ""
    puts "Molecule $mol | TCR $tcr_label | Chain $chain"
    puts "Selection: $sel_text"

    set ref [atomselect $mol $sel_text frame 0]
    set mob [atomselect $mol $sel_text]

    if {[$ref num] == 0 || [$mob num] == 0} {
        puts "WARNING: Chain $chain selection has 0 atoms. Skipping."
        $ref delete
        $mob delete
        return
    }

    puts "Atoms selected: [$ref num]"

    set numframes [molinfo $mol get numframes]
    set out_file [file join $out_dir "${tcr_label}_${trial}_${chain}_rmsd.dat"]

    set fout [open $out_file w]
    puts $fout "Frame\tRMSD"

    for {set frame 0} {$frame < $numframes} {incr frame} {

        $mob frame $frame
        $mob update

        # No measure fit here because trajectories are already aligned
        set rmsd [measure rmsd $mob $ref]

        puts $fout "$frame\t$rmsd"

        if {[expr {$frame % 500}] == 0} {
            puts "Frame $frame / $numframes"
        }
    }

    close $fout

    $ref delete
    $mob delete

    puts "Wrote: $out_file"
}

# Main loop

set mol_list [lsort -integer [molinfo list]]

puts "Loaded molecules: $mol_list"
puts "Output directory: $out_dir"

if {[llength $mol_list] != [llength $tcr_list]} {
    puts "WARNING: Number of loaded molecules does not match number of TCR labels."
    puts "Loaded molecules: [llength $mol_list]"
    puts "TCR labels: [llength $tcr_list]"
    puts "Matching by order until one list runs out."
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

    puts "Processing molecule $mol as TCR $tcr_label trial $trial"
    puts "Molecule name: [molinfo $mol get name]"
    puts "Frames: [molinfo $mol get numframes]"

    foreach chain $chain_list {
        compute_chain_rmsd_no_fit $mol $tcr_label $trial $chain $rmsd_atom_selection $out_dir
    }
}

puts "All chain RMSD calculations finished."
puts "Output directory: $out_dir"
