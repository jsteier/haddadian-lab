# run_rmsd_interface_defs.tcl
# =============================================================================
# Interface RMSD over a FIXED residue-range interface definition.
#
# Supports two definitions from TCR_Interface_Definition_3.xlsx, selected by
# the interface_def variable below:
#
#   "wide"  -- "wider interface (designed for RMSD)"
#              peptide : chain E, all residues
#              MHC a   : chain A, resid 29 to 103      (shared)
#              MHC b   : chain B, resid 20 to 130      (shared)
#              TCR a   : chain C, one contiguous per-clonotype range
#              TCR b   : chain D, one contiguous per-clonotype range
#
#   "sasa"  -- "SASA region" sheet
#              peptide : chain E, all residues
#              MHC a   : chain A, narrow contact patches   (shared)
#              MHC b   : chain B, narrow contact patches   (shared)
#              TCR a   : chain C, per-clonotype padded CDR set
#              TCR b   : chain D, per-clonotype padded CDR set
#
# Chain definitions:
#   MHC = chains A,B   TCR = chains C,D   peptide = chain E
#
# Assumes molecules are already loaded, already unwrapped and already
# backbone-aligned, in the TCR order given by tcr_list below.
#
# Replaces the earlier definition (residues with heavy atoms within 4.5 A of
# the opposite partner in frame 0). Either fixed definition makes the interface
# atom set trajectory-independent: identical across trials for a given TCR, and
# identical across all TCRs on the pMHC side.
#
# Outputs (in $out_dir):
#   ${tcr}_${trial}_interface_rmsd_${def_tag}.dat
#   ${tcr}_${trial}_interface_residues_${def_tag}.dat
# =============================================================================


# -----------------------------------------------------------------------------
# User settings
# -----------------------------------------------------------------------------

# Which definition to run: "wide" or "sasa"
set interface_def "wide"

# Change trial number here
set trial 2

# Assumes loaded molecules are in this TCR order (zero-padded, matches the
# spreadsheet row labels and the keys of the arrays below)
set tcr_list {06 07 08 09 10 11 12 13 14 15 16}

# RMSD atoms within the interface residues.
# "backbone" for smoother interface RMSD; "name CA" or "noh" also valid.
set rmsd_atoms "backbone"

# Set to 1 to use segnames (AP1/BP1/CP1/DP1/EP1) instead of chain IDs.
# autopsf converts chains to segments, and some PSFs come through with blank
# chain fields. If every selection below returns 0 atoms, flip this to 1.
set use_segname 0

# Filename tag and output directory. Defaults follow interface_def so the two
# definitions never overwrite each other.
set def_tag $interface_def
set out_dir "./RMSD_interface_${interface_def}"


# -----------------------------------------------------------------------------
# Definition 1: "wider interface (designed for RMSD)"
# -----------------------------------------------------------------------------

set wide_peptide "all"
set wide_mhc_a   "resid 29 to 103"
set wide_mhc_b   "resid 20 to 130"

# TCR alpha (chain C), one contiguous range per clonotype
array set wide_tcr_a {
    06 "resid 20 to 130"
    07 "resid 30 to 139"
    08 "resid 24 to 127"
    09 "resid 22 to 130"
    10 "resid 23 to 134"
    11 "resid 20 to 130"
    12 "resid 24 to 130"
    13 "resid 21 to 130"
    14 "resid 20 to 130"
    15 "resid 21 to 130"
    16 "resid 24 to 128"
}

# TCR beta (chain D), one contiguous range per clonotype
array set wide_tcr_b {
    06 "resid 26 to 136"
    07 "resid 16 to 136"
    08 "resid 22 to 130"
    09 "resid 22 to 133"
    10 "resid 21 to 132"
    11 "resid 26 to 136"
    12 "resid 26 to 136"
    13 "resid 21 to 130"
    14 "resid 26 to 136"
    15 "resid 21 to 130"
    16 "resid 21 to 128"
}


# -----------------------------------------------------------------------------
# Definition 2: "SASA region" sheet
# -----------------------------------------------------------------------------

set sasa_peptide "all"
set sasa_mhc_a   "resid 32 to 39 or resid 45 to 51 or resid 57 to 69 or resid 79 to 96"
set sasa_mhc_b   "resid 34 to 42 or resid 52 to 59 or resid 63 to 68 or resid 72 to 75 or resid 83 to 108"

array set sasa_tcr_a {
    06 "resid 45 to 53  or resid 67 to 75  or resid 110 to 121"
    07 "resid 52 to 60  or resid 76 to 83  or resid 118 to 129"
    08 "resid 45 to 54  or resid 68 to 74  or resid 108 to 118"
    09 "resid 45 to 54  or resid 68 to 76  or resid 111 to 121"
    10 "resid 46 to 55  or resid 71 to 79  or resid 114 to 124"
    11 "resid 46 to 53  or resid 68 to 74  or resid 110 to 120"
    12 "resid 46 to 54  or resid 68 to 74  or resid 109 to 121"
    13 "resid 44 to 52  or resid 67 to 75  or resid 111 to 121"
    14 "resid 46 to 54  or resid 68 to 74  or resid 109 to 121"
    15 "resid 44 to 52  or resid 67 to 75  or resid 111 to 120"
    16 "resid 46 to 54  or resid 68 to 74  or resid 109 to 118"
}

array set sasa_tcr_b {
    06 "resid 49 to 53  or resid 69 to 79  or resid 114 to 127"
    07 "resid 48 to 55  or resid 71 to 76  or resid 115 to 126"
    08 "resid 45 to 51  or resid 67 to 73  or resid 111 to 120"
    09 "resid 44 to 51  or resid 67 to 73  or resid 111 to 122"
    10 "resid 43 to 50  or resid 66 to 73  or resid 110 to 122"
    11 "resid 48 to 55  or resid 71 to 78  or resid 115 to 126"
    12 "resid 48 to 55  or resid 70 to 78  or resid 115 to 126"
    13 "resid 43 to 51  or resid 66 to 75  or resid 110 to 120"
    14 "resid 48 to 55  or resid 70 to 79  or resid 115 to 127"
    15 "resid 43 to 52  or resid 66 to 74  or resid 110 to 120"
    16 "resid 43 to 52  or resid 66 to 74  or resid 110 to 118"
}


# -----------------------------------------------------------------------------
# Activate the chosen definition
# -----------------------------------------------------------------------------

array unset sel_tcr_a
array unset sel_tcr_b

switch -- $interface_def {
    wide {
        set def_label  "wider interface (designed for RMSD)"
        set sel_peptide $wide_peptide
        set sel_mhc_a   $wide_mhc_a
        set sel_mhc_b   $wide_mhc_b
        array set sel_tcr_a [array get wide_tcr_a]
        array set sel_tcr_b [array get wide_tcr_b]
    }
    sasa {
        set def_label  "SASA region"
        set sel_peptide $sasa_peptide
        set sel_mhc_a   $sasa_mhc_a
        set sel_mhc_b   $sasa_mhc_b
        array set sel_tcr_a [array get sasa_tcr_a]
        array set sel_tcr_b [array get sasa_tcr_b]
    }
    default {
        error "interface_def must be \"wide\" or \"sasa\", got \"$interface_def\""
    }
}

file mkdir $out_dir


# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

proc strip_leading_zero {s} {
    set x [string trimleft $s "0"]
    if {$x eq ""} {
        return "0"
    } else {
        return $x
    }
}

# Chain-ID or segname prefix for one chain letter
proc chain_prefix {letter} {
    global use_segname
    if {$use_segname} {
        return "segname ${letter}P1"
    } else {
        return "chain $letter"
    }
}

# Count unique residues in a selection, with a clear failure message if the
# selection text does not parse (a bad resid range is otherwise silent).
proc count_residues {mol seltext} {
    if {[catch {atomselect $mol $seltext frame 0} sel]} {
        puts "ERROR: could not parse selection:"
        puts "  $seltext"
        puts "  VMD said: $sel"
        return -1
    }
    if {[$sel num] == 0} {
        $sel delete
        return 0
    }
    set n_res [llength [lsort -unique [$sel get {chain segname resid}]]]
    $sel delete
    return $n_res
}

# Lowest and highest resid actually present in a selection, to expose ranges
# that are clipped by the gen_system.tcl chain trim.
proc resid_span {mol seltext} {
    set sel [atomselect $mol $seltext frame 0]
    if {[$sel num] == 0} {
        $sel delete
        return "none"
    }
    set r [lsort -integer -unique [$sel get resid]]
    set out "[lindex $r 0]-[lindex $r end]"
    $sel delete
    return $out
}

# Write the residue list actually used, tagged by side
proc write_interface_residues {mol tcr_sel pmhc_sel out_file} {
    set fout [open $out_file w]
    puts $fout "side\tchain\tsegname\tresid\tresname"

    foreach {side seltext} [list TCR $tcr_sel pMHC $pmhc_sel] {
        set sel [atomselect $mol $seltext frame 0]
        array unset seen
        array set seen {}

        foreach item [$sel get {chain segname resid resname}] {
            set ch      [lindex $item 0]
            set seg     [lindex $item 1]
            set resid   [lindex $item 2]
            set resname [lindex $item 3]

            set key "${ch}_${seg}_${resid}"
            if {![info exists seen($key)]} {
                set seen($key) 1
                puts $fout "$side\t$ch\t$seg\t$resid\t$resname"
            }
        }
        $sel delete
    }

    close $fout
}


# -----------------------------------------------------------------------------
# Build the component and half-interface selections for one clonotype
# -----------------------------------------------------------------------------

proc interface_components {tcr_raw} {
    global sel_peptide sel_mhc_a sel_mhc_b sel_tcr_a sel_tcr_b

    if {![info exists sel_tcr_a($tcr_raw)] || ![info exists sel_tcr_b($tcr_raw)]} {
        error "No interface definition for TCR $tcr_raw"
    }

    set A [chain_prefix A]
    set B [chain_prefix B]
    set C [chain_prefix C]
    set D [chain_prefix D]
    set E [chain_prefix E]

    # name -> selection text, in report order
    return [list \
        peptide "($E and ($sel_peptide))" \
        MHC_A   "($A and ($sel_mhc_a))" \
        MHC_B   "($B and ($sel_mhc_b))" \
        TCR_C   "($C and ($sel_tcr_a($tcr_raw)))" \
        TCR_D   "($D and ($sel_tcr_b($tcr_raw)))"]
}


# -----------------------------------------------------------------------------
# Per-molecule interface RMSD
# -----------------------------------------------------------------------------

proc compute_interface_rmsd {mol tcr_raw tcr_label trial rmsd_atoms def_tag def_label out_dir} {

    puts ""
    puts "-----------------------------------------------------------"
    puts "Molecule $mol | TCR $tcr_label | interface RMSD"
    puts "Definition: $def_label"
    puts "RMSD atoms: $rmsd_atoms"

    set comps [interface_components $tcr_raw]

    # Per-component residue counts and observed resid spans. A mistyped range,
    # a chain/segname mismatch, or a range clipped by the gen_system.tcl chain
    # trim all show up here instead of silently shrinking the atom list.
    puts ""
    puts "Component           residues   resid span present"
    set bad 0
    foreach {name seltext} $comps {
        set n [count_residues $mol $seltext]
        if {$n <= 0} {
            set bad 1
            puts [format "  %-16s  %8s   %s" $name $n "EMPTY"]
        } else {
            puts [format "  %-16s  %8d   %s" $name $n [resid_span $mol $seltext]]
        }
    }

    if {$bad} {
        puts "WARNING: at least one component is empty. Skipping TCR $tcr_label."
        puts "  If every component is empty for every molecule, set use_segname to 1."
        return
    }

    # Half-interface selections. No "same residue as" expansion is needed:
    # both definitions are already residue-based.
    array set c $comps
    set tcr_side  "$c(TCR_C) or $c(TCR_D)"
    set pmhc_side "$c(peptide) or $c(MHC_A) or $c(MHC_B)"

    set tcr_interface_sel  "($rmsd_atoms) and ($tcr_side)"
    set pmhc_interface_sel "($rmsd_atoms) and ($pmhc_side)"

    puts ""
    puts "TCR-side selection:"
    puts "  $tcr_interface_sel"
    puts "pMHC-side selection:"
    puts "  $pmhc_interface_sel"

    set tcr_iface  [atomselect $mol $tcr_interface_sel frame 0]
    set pmhc_iface [atomselect $mol $pmhc_interface_sel frame 0]

    set n_tcr_atoms  [$tcr_iface num]
    set n_pmhc_atoms [$pmhc_iface num]

    set interface_indices [lsort -integer -unique \
        [concat [$tcr_iface get index] [$pmhc_iface get index]]]

    $tcr_iface delete
    $pmhc_iface delete

    puts ""
    puts "Interface RMSD atoms: [llength $interface_indices]"
    puts "  TCR side:  $n_tcr_atoms"
    puts "  pMHC side: $n_pmhc_atoms"

    if {[llength $interface_indices] == 0} {
        puts "WARNING: 0 atoms after applying '$rmsd_atoms'. Skipping TCR $tcr_label."
        return
    }

    set index_text [join $interface_indices " "]

    # Fixed interface atom set, identical for every frame
    set ref [atomselect $mol "index $index_text" frame 0]
    set mob [atomselect $mol "index $index_text"]

    set numframes [molinfo $mol get numframes]

    if {$def_tag eq ""} {
        set rmsd_out    [file join $out_dir "${tcr_label}_${trial}_interface_rmsd.dat"]
        set residue_out [file join $out_dir "${tcr_label}_${trial}_interface_residues.dat"]
    } else {
        set rmsd_out    [file join $out_dir "${tcr_label}_${trial}_interface_rmsd_${def_tag}.dat"]
        set residue_out [file join $out_dir "${tcr_label}_${trial}_interface_residues_${def_tag}.dat"]
    }

    # Residue list used for this TCR (full residues, not just the RMSD atoms)
    write_interface_residues $mol $tcr_side $pmhc_side $residue_out

    set fout [open $rmsd_out w]
    puts $fout "Frame\tRMSD"

    for {set frame 0} {$frame < $numframes} {incr frame} {

        $mob frame $frame

        # No fitting here: trajectories are already backbone-aligned.
        # No "update" either: an index-based selection is static by definition.
        set rmsd [measure rmsd $mob $ref]

        puts $fout "$frame\t$rmsd"

        if {[expr {$frame % 500}] == 0} {
            puts "  Frame $frame / $numframes"
        }
    }

    close $fout

    $ref delete
    $mob delete

    puts ""
    puts "Wrote RMSD: $rmsd_out"
    puts "Wrote interface residues: $residue_out"
}


# -----------------------------------------------------------------------------
# Main loop over loaded molecules
# -----------------------------------------------------------------------------

set mol_list [lsort -integer [molinfo list]]

puts "Starting interface RMSD calculations"
puts "Definition: $interface_def -- $def_label"
puts "Trial: $trial"
puts "Loaded molecules: $mol_list"

if {$use_segname} {
    puts "Selection mode: segname (AP1/BP1/CP1/DP1/EP1)"
} else {
    puts "Selection mode: chain (A/B/C/D/E)"
}

if {[llength $mol_list] != [llength $tcr_list]} {
    puts "WARNING: Number of loaded molecules does not match number of TCR labels."
    puts "Loaded molecules: [llength $mol_list]"
    puts "TCR labels: [llength $tcr_list]"
}

set n_mol [llength $mol_list]
set n_tcr [llength $tcr_list]

if {$n_mol < $n_tcr} {
    set n $n_mol
} else {
    set n $n_tcr
}

for {set i 0} {$i < $n} {incr i} {

    set mol     [lindex $mol_list $i]
    set tcr_raw [lindex $tcr_list $i]
    set tcr_label [strip_leading_zero $tcr_raw]

    mol top $mol

    puts ""
    puts "==========================================================="
    puts "Processing molecule $mol as TCR $tcr_label trial $trial"
    puts "Frames: [molinfo $mol get numframes]"

    compute_interface_rmsd $mol $tcr_raw $tcr_label $trial \
        $rmsd_atoms $def_tag $def_label $out_dir
}

puts ""
puts "Output directory: $out_dir"
