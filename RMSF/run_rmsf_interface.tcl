# run_rmsf_interface.tcl
# Computes RMSD of the fixed frame-0 TCR-pMHC interface
# for already-loaded, already-unwrapped, already-backbone-aligned trajectories.
#
# Correct chain definitions:
#   MHC     = chains A, B
#   TCR     = chains C, D
#   peptide = chain E
#
# Outputs:
#   ${TCR_NUM}_${trial}_interface_rmsd.dat
#   ${TCR_NUM}_${trial}_interface_residues.dat
#======================================================================

# User settings

# Change trial number here
set trial 1

# Assumes loaded molecules are in this TCR order
set tcr_list {06 07 08 09 10 11 12 13 14 15 16}

# Correct chain definitions
set mhc_chains "chain A or chain B"
set tcr_chains "chain C or chain D"
set peptide_chain "chain E"

# pMHC side = MHC + peptide
set pmhc_chains "$mhc_chains or $peptide_chain"

# Interface residue definition:
# residues whose heavy atoms are within this cutoff of the opposite partner in frame 0
set interface_cutoff 5.0

# RMSD atoms after interface residues are defined
# Use "backbone" for smoother interface RMSD
# You can change to "name CA" or "noh" if needed
set rmsd_atoms "backbone"

# Output directory
set out_dir "./RMSD_interface"
file mkdir $out_dir

# -----------------------------
# Helper functions
# -----------------------------

proc strip_leading_zero {s} {
    set x [string trimleft $s "0"]
    if {$x eq ""} {
        return "0"
    } else {
        return $x
    }
}

proc write_interface_residues {sel out_file} {
    set fout [open $out_file w]
    puts $fout "chain\tresid\tresname"

    array set seen {}

    set res_info [$sel get {chain resid resname}]

    foreach item $res_info {
        set chain [lindex $item 0]
        set resid [lindex $item 1]
        set resname [lindex $item 2]

        set key "${chain}_${resid}_${resname}"

        if {![info exists seen($key)]} {
            set seen($key) 1
            puts $fout "$chain\t$resid\t$resname"
        }
    }

    close $fout
}

proc compute_interface_rmsd {mol tcr_label trial tcr_chains pmhc_chains cutoff rmsd_atoms out_dir} {

    puts ""
    puts "Molecule $mol | TCR $tcr_label | Interface RMSD"
    puts "Interface cutoff: $cutoff Å"
    puts "TCR chains: $tcr_chains"
    puts "pMHC chains: $pmhc_chains"
    puts "RMSD atoms: $rmsd_atoms"

    # Define interface by heavy-atom proximity in frame 0
    # TCR-side interface = chains C/D within cutoff of MHC/peptide chains A/B/E
    set tcr_contact_sel "noh and ($tcr_chains) and within $cutoff of (noh and ($pmhc_chains))"

    # pMHC-side interface = chains A/B/E within cutoff of TCR chains C/D
    set pmhc_contact_sel "noh and ($pmhc_chains) and within $cutoff of (noh and ($tcr_chains))"

    # Expand contact atoms to full residues, then restrict to RMSD atoms
    set tcr_interface_sel "$rmsd_atoms and same residue as ($tcr_contact_sel)"
    set pmhc_interface_sel "$rmsd_atoms and same residue as ($pmhc_contact_sel)"

    puts ""
    puts "TCR-side interface selection:"
    puts "$tcr_interface_sel"

    puts ""
    puts "pMHC-side interface selection:"
    puts "$pmhc_interface_sel"

    # Select frame-0 interface atoms
    set tcr_iface [atomselect $mol $tcr_interface_sel frame 0]
    set pmhc_iface [atomselect $mol $pmhc_interface_sel frame 0]

    set tcr_indices [$tcr_iface get index]
    set pmhc_indices [$pmhc_iface get index]

    set interface_indices [lsort -integer -unique [concat $tcr_indices $pmhc_indices]]

    $tcr_iface delete
    $pmhc_iface delete

    if {[llength $interface_indices] == 0} {
        puts "WARNING: Interface selection has 0 atoms. Skipping TCR $tcr_label."
        return
    }

    puts ""
    puts "Total interface RMSD atoms selected: [llength $interface_indices]"

    set index_text [join $interface_indices " "]

    # Fixed interface atom set for all frames
    set ref [atomselect $mol "index $index_text" frame 0]
    set mob [atomselect $mol "index $index_text"]

    set numframes [molinfo $mol get numframes]

    set rmsd_out [file join $out_dir "${tcr_label}_${trial}_interface_rmsd.dat"]
    set residue_out [file join $out_dir "${tcr_label}_${trial}_interface_residues.dat"]

    # Save the residue list used for this TCR
    write_interface_residues $ref $residue_out

    set fout [open $rmsd_out w]
    puts $fout "Frame\tRMSD"

    for {set frame 0} {$frame < $numframes} {incr frame} {

        $mob frame $frame
        $mob update

        # No extra fitting because trajectories are already backbone-aligned
        set rmsd [measure rmsd $mob $ref]

        puts $fout "$frame\t$rmsd"

        if {[expr {$frame % 500}] == 0} {
            puts "Frame $frame / $numframes"
        }
    }

    close $fout

    $ref delete
    $mob delete

    puts ""
    puts "Wrote RMSD: $rmsd_out"
    puts "Wrote interface residues: $residue_out"
}

# Main loop over loaded molecules

set mol_list [lsort -integer [molinfo list]]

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

    puts "Molecule name: [molinfo $mol get name]"
    puts "Frames: [molinfo $mol get numframes]"

    compute_interface_rmsd $mol $tcr_label $trial $tcr_chains $pmhc_chains $interface_cutoff $rmsd_atoms $out_dir
}

puts "All interface RMSD calculations finished."
puts "Output directory: $out_dir"
