# ======================================================================
# restraint_COM_group_colvars.tcl

# Update:
#     Set the trial number below

# Command-line usage:
#     vmd -dispdev text -e restraint_COM_group_colvars.tcl \
#         -args <prefix> C <sel> D <sel2>

# The actual structure name is automatically interpreted as:
#     <prefix>_<trial>


# Examples:
# set trial 1
# -args 06 C 222 D 263

# expects:
#     TCR_06_1_ionized.psf
#     mini/TCR_06_1_solvated_ionized_centered.pdb

# set trial 2
# -args 7_1GLY C 231 D 263

# expects:
#     7_1GLY_2_ionized.psf
#     mini/7_1GLY_2_solvated_ionized_centered.pdb

# Four restraints:
#   1. MHC chain A centered on resid 216
#   2. MHC chain B centered on resid 221
#   3. TCR chain C centered on user-supplied resid
#   4. TCR chain D centered on user-supplied resid
#
# Each restraint uses:

#   center residue +/- 2 residues
#   all heavy atoms (noh)
#   mass-weighted center of mass
#   forceConstant = 0.5
#   width         = 1.0
#   centers       = 0.0

# ======================================================================


# USER SETTINGS

set trial 1


# Helper procedure

proc append_unique {varName value} {

    upvar 1 $varName values

    if {[lsearch -exact $values $value] < 0} {
        lappend values $value
    }
}


# Parse command-line arguments

set user_args $argv


# Some VMD installations include "-args" or "--args" in argv.

if {[llength $user_args] > 0} {

    set first_arg [lindex $user_args 0]

    if {$first_arg eq "-args" || $first_arg eq "--args"} {
        set user_args [lrange $user_args 1 end]
    }
}


if {[llength $user_args] != 5} {

    puts "ERROR: Incorrect number of arguments."
    puts "Usage:"
    puts "vmd -dispdev text -e restraint_COM_group_colvars.tcl \\"
    puts "    -args <prefix> C <sel> D <sel2>"
    puts "Examples:"
    puts "    -args 06 C 222 D 263"
    puts "    -args 7_1GLY C 231 D 263"
    puts "    -args 5C-C7 C 225 D 260"
    puts "Current trial setting: $trial"

    quit
}


set prefix   [lindex $user_args 0]

set chain_C  [string toupper [lindex $user_args 1]]
set center_C [lindex $user_args 2]

set chain_D  [string toupper [lindex $user_args 3]]
set center_D [lindex $user_args 4]



# Validate input

if {$chain_C ne "C"} {
    error "Expected chain C as argument 2, but received '$chain_C'."
}

if {$chain_D ne "D"} {
    error "Expected chain D as argument 4, but received '$chain_D'."
}

if {![string is integer -strict $center_C]} {
    error "TCR chain C center residue must be an integer."
}

if {![string is integer -strict $center_D]} {
    error "TCR chain D center residue must be an integer."
}

if {![string is integer -strict $trial]} {
    error "Trial number at top of script must be an integer."
}



# Fixed MHC restraint centers

set center_A 215
set center_B 220



# Generate possible base names

# Examples:
#     06
#     TCR_06
#     7_1GLY
#     TCR_7_1GLY
#     5C-C7
#     TCR_5C-C7

set base_candidates {}


append_unique base_candidates $prefix


if {[string match "TCR_*" $prefix]} {

    set stripped \
        [string range $prefix 4 end]

    append_unique base_candidates $stripped

} else {

    append_unique base_candidates \
        "TCR_${prefix}"
}


# Allow numeric prefixes such as:
#     6

# to match:
#     06
#     TCR_06

if {[regexp {^[0-9]+$} $prefix]} {

    scan $prefix "%d" prefix_number

    set padded_prefix \
        [format "%02d" $prefix_number]

    append_unique base_candidates $padded_prefix
    append_unique base_candidates "TCR_${padded_prefix}"
}



# Find system directory

# Expected directory format:
#     <prefix>_<trial>/
# or, for the original numbered TCRs:
#     TCR_<prefix>_<trial>/

# Examples:
#     prefix = 06, trial = 1
#         -> TCR_06_1/
#     prefix = 7_1GLY, trial = 2
#         -> 7_1GLY_2/
#     prefix = 5C-C7, trial = 1
#         -> 5C-C7_1/

set dir_candidates {}


# Standard prefix + trial

append_unique dir_candidates "${prefix}_${trial}"


# Allow TCR_ prefix

if {[string match "TCR_*" $prefix]} {

    set stripped_prefix [string range $prefix 4 end]

    append_unique dir_candidates \
        "${stripped_prefix}_${trial}"

    append_unique dir_candidates \
        "${prefix}_${trial}"

} else {

    append_unique dir_candidates \
        "TCR_${prefix}_${trial}"
}


# Numeric prefixes

if {[regexp {^[0-9]+$} $prefix]} {

    scan $prefix "%d" prefix_number

    set padded_prefix \
        [format "%02d" $prefix_number]

    append_unique dir_candidates \
        "${padded_prefix}_${trial}"

    append_unique dir_candidates \
        "TCR_${padded_prefix}_${trial}"
}


# Search directories

set system_dir ""

foreach candidate $dir_candidates {

    if {[file isdirectory $candidate]} {

        set system_dir $candidate
        break
    }
}


# Stop if nothing was found

if {$system_dir eq ""} {

    puts "ERROR: Could not locate system directory."
    puts "Prefix supplied:"
    puts "    $prefix"
    puts "Trial:"
    puts "    $trial"
    puts "Directories checked:"

    foreach candidate $dir_candidates {
        puts "    $candidate"
    }


    quit
}


# Generate structure stem candidates

# Adds:
#     _<trial>    to every possible base name.
# Example:
#     TCR_06 becomes TCR_06_1

set stem_candidates {}


foreach base $base_candidates {

    set stem \
        "${base}_${trial}"

    append_unique stem_candidates $stem
}



# Find PSF
# Expected: <prefix>_<trial>_ionized.psf

set psf_file ""
set structure_stem ""


foreach stem $stem_candidates {

    set candidate \
        [file join \
            $system_dir \
            "${stem}_ionized.psf"]


    if {[file exists $candidate]} {

        set psf_file $candidate
        set structure_stem $stem

        break
    }
}



# Fallback (search for the desired directory)

if {$psf_file eq ""} {

    set psf_hits \
        [glob -nocomplain -types f \
            [file join \
                $system_dir \
                "*_${trial}_ionized.psf"]]


    if {[llength $psf_hits] == 1} {

        set psf_file \
            [lindex $psf_hits 0]


        set psf_basename \
            [file rootname \
                [file tail $psf_file]]


        set structure_stem \
            $psf_basename


        regsub {_ionized$} \
            $structure_stem "" structure_stem
    }
}


if {$psf_file eq ""} {

    puts "ERROR: Could not identify PSF file."
    puts "System directory:"
    puts "    $system_dir"
    puts "Trial:"
    puts "    $trial"
    puts "Expected format:"
    puts "    <prefix>_${trial}_ionized.psf"

    quit
}



# Find centered PDB
# Expected: mini/<prefix>_<trial>_solvated_ionized_centered.pdb

set pdb_file ""

set pdb_candidates [list \
    [file join \
        $system_dir \
        "mini" \
        "${structure_stem}_solvated_ionized_centered.pdb"] \
    [file join \
        $system_dir \
        "${structure_stem}_solvated_ionized_centered.pdb"] \
]


foreach candidate $pdb_candidates {

    if {[file exists $candidate]} {

        set pdb_file $candidate
        break
    }
}



# Fallback search

if {$pdb_file eq ""} {

    set pdb_hits {}


    foreach search_dir \
        [list \
            [file join $system_dir "mini"] \
            $system_dir] {


        if {[file isdirectory $search_dir]} {

            foreach f \
                [glob -nocomplain -types f \
                    [file join \
                        $search_dir \
                        "*_${trial}_solvated_ionized_centered.pdb"]] {

                append_unique pdb_hits $f
            }
        }
    }


    if {[llength $pdb_hits] == 1} {

        set pdb_file \
            [lindex $pdb_hits 0]
    }
}


if {$pdb_file eq ""} {

    puts ""
    puts "ERROR: Could not identify centered PDB."
    puts ""
    puts "Expected format:"
    puts ""
    puts "    mini/<prefix>_${trial}_solvated_ionized_centered.pdb"
    puts ""

    quit
}



# Print input information

puts "DI RESTRAINT SETUP"
puts "Prefix: $prefix"
puts "Trial: $trial"
puts "Structure: $structure_stem"
puts "Directory: $system_dir"
puts "PSF: $psf_file"
puts "PDB: $pdb_file"
puts "Restraint centers:"
puts "    MHC A     resid $center_A   (fixed)"
puts "    MHC B     resid $center_B   (fixed)"
puts "    TCR C     resid $center_C"
puts "    TCR D     resid $center_D"
puts "Force constant: 0.5"
puts "Atoms:          heavy atoms only"
puts "Region:         center residue +/- 2"


# Load structure

mol new $psf_file type psf waitfor all

mol addfile \
    $pdb_file \
    type pdb \
    waitfor all


set molid \
    [molinfo top]



# Generate five-residue heavy-atom COM group

proc make_COM_group {molid chain center} {
    array set segmap {
        A AP1
        B BP1
        C CP1
        D DP1
    }


    set r1 [expr {$center - 2}]
    set r2 [expr {$center - 1}]
    set r3 $center
    set r4 [expr {$center + 1}]
    set r5 [expr {$center + 2}]


    set expected_resids \
        [list \
            $r1 \
            $r2 \
            $r3 \
            $r4 \
            $r5]


    set segname \
        $segmap($chain)


    set seltext \
        "((chain $chain) or (segname $segname)) and resid $r1 to $r5 and noh"


    set sel \
        [atomselect \
            $molid \
            $seltext]


    if {[$sel num] == 0} {
        $sel delete
        error \
            "No atoms found for chain $chain centered on resid $center."
    }


    # Verify all five residues are present

    set found_resids \
        [lsort \
            -integer \
            -unique \
            [$sel get resid]]


    if {[llength $found_resids] != 5} {

        puts ""
        puts "ERROR: Incomplete 5-residue selection."
        puts ""
        puts "Chain:     $chain"
        puts "Center:    $center"
        puts ""
        puts "Expected:"
        puts "    $expected_resids"
        puts ""
        puts "Found:"
        puts "    $found_resids"
        puts ""

        $sel delete

        error \
            "Five-residue selection incomplete."
    }


    foreach r $expected_resids {

        if {[lsearch -exact \
                $found_resids \
                $r] < 0} {

            $sel delete

            error \
                "Residue $r is missing from chain $chain restraint group."
        }
    }



    # Mass-weighted center of mass

    set com \
        [measure center \
            $sel \
            weight mass]



    # Colvars/NAMD atom numbers

    set atom_numbers \
        [lsort \
            -integer \
            -unique \
            [$sel get serial]]


    # VMD indices for verification PDB

    set indices \
        [$sel get index]


    set atom_count \
        [$sel num]


    $sel delete


    return \
        [list \
            $seltext \
            $found_resids \
            $atom_count \
            $com \
            $atom_numbers \
            $indices]
}


# Generate four restraint groups

set group_A \
    [make_COM_group \
        $molid A $center_A]

set group_B \
    [make_COM_group \
        $molid B $center_B]

set group_C \
    [make_COM_group \
        $molid C $center_C]

set group_D \
    [make_COM_group \
        $molid D $center_D]



# Print group information

foreach {label chain center group} \
    [list \
        "MHC A" A $center_A $group_A \
        "MHC B" B $center_B $group_B \
        "TCR C" C $center_C $group_C \
        "TCR D" D $center_D $group_D] {


    set residues \
        [lindex $group 1]

    set atom_count \
        [lindex $group 2]

    set com \
        [lindex $group 3]


    puts "$label"
    puts "Chain:  $chain"
    puts "Center residue:  $center"
    puts "Residues:  $residues"
    puts "Heavy atoms:  $atom_count"

    puts [format \
        "Initial COM:      %.6f  %.6f  %.6f" \
        [lindex $com 0] \
        [lindex $com 1] \
        [lindex $com 2]]

    puts ""
}


# Write one Colvars restraint

proc write_COM_restraint {fh name chain center group} {

    set residues \
        [lindex $group 1]

    set com \
        [lindex $group 3]

    set atom_numbers \
        [lindex $group 4]


    set x \
        [format "%.6f" \
            [lindex $com 0]]

    set y \
        [format "%.6f" \
            [lindex $com 1]]

    set z \
        [format "%.6f" \
            [lindex $com 2]]


    set colvar_name \
        "${name}_COM"


    puts $fh "# $name"
    puts $fh "# Chain $chain"
    puts $fh "# Center resid: $center"
    puts $fh "# Restrained residues: $residues"
    puts $fh "# Heavy-atom mass-weighted COM"


    puts $fh "colvar {"
    puts $fh "    name $colvar_name"
    puts $fh "    width 1.0"
    puts $fh ""
    puts $fh "    distance {"
    puts $fh "        forceNoPBC yes"
    puts $fh ""
    puts $fh "        group1 {"
    puts $fh "            atomNumbers { [join $atom_numbers { }] }"
    puts $fh "        }"
    puts $fh ""
    puts $fh "        group2 {"
    puts $fh "            dummyAtom ($x, $y, $z)"
    puts $fh "        }"
    puts $fh ""
    puts $fh "    }"
    puts $fh "}"
    puts $fh ""


    puts $fh "harmonic {"
    puts $fh "    name ${name}_restraint"
    puts $fh "    colvars $colvar_name"
    puts $fh "    centers 0.0"
    puts $fh "    forceConstant 0.5"
    puts $fh "}"
    puts $fh ""
}



# Write Colvars file

# Output includes trial:
#     <prefix>_<trial>_DI_restraint.colvars


set colvars_file \
    [file join \
        $system_dir \
        "${structure_stem}_DI_restraint.colvars"]


set fh \
    [open $colvars_file w]


puts $fh "# ============================================================"
puts $fh "# Five-residue heavy-atom COM restraints"
puts $fh "#"
puts $fh "# restraint_COM_group_colvars.tcl"
puts $fh "#"
puts $fh "# Structure: $structure_stem"
puts $fh "# Trial: $trial"
puts $fh "# forceConstant = 0.5"
puts $fh "# width         = 1.0"
puts $fh "#"
puts $fh "# MHC A center = resid $center_A"
puts $fh "# MHC B center = resid $center_B"
puts $fh "# TCR C center = resid $center_C"
puts $fh "# TCR D center = resid $center_D"
puts $fh "# ============================================================"
puts $fh ""


puts $fh "colvarsTrajFrequency 1000"
puts $fh "colvarsRestartFrequency 1000"
puts $fh ""


write_COM_restraint \
    $fh "MHC_A" A $center_A $group_A

write_COM_restraint \
    $fh "MHC_B" B $center_B $group_B

write_COM_restraint \
    $fh "TCR_C" C $center_C $group_C

write_COM_restraint \
    $fh "TCR_D" D $center_D $group_D


close $fh



# Verification PDB
# beta values:
#     1 = MHC A
#     2 = MHC B
#     3 = TCR C
#     4 = TCR D

set indices_A \
    [lindex $group_A 5]

set indices_B \
    [lindex $group_B 5]

set indices_C \
    [lindex $group_C 5]

set indices_D \
    [lindex $group_D 5]


foreach {indices beta_value} \
    [list \
        $indices_A 1.0 \
        $indices_B 2.0 \
        $indices_C 3.0 \
        $indices_D 4.0] {


    set temp_sel \
        [atomselect \
            $molid \
            "index [join $indices { }]"]


    $temp_sel set beta $beta_value
    $temp_sel set occupancy 1.0

    $temp_sel delete
}


set all_indices \
    [concat \
        $indices_A \
        $indices_B \
        $indices_C \
        $indices_D]


set verify_sel \
    [atomselect \
        $molid \
        "index [join $all_indices { }]"]


set verification_file \
    [file join \
        $system_dir \
        "${structure_stem}_DI_restrained_heavy_atoms.pdb"]


$verify_sel writepdb \
    $verification_file


$verify_sel delete



# Finished

puts ""
puts "Prefix: $prefix"
puts "Trial: $trial"
puts "Structure: $structure_stem"
puts "Colvars file: $colvars_file"
puts "Verification PDB: $verification_file"
puts "Restraints:"
puts "    MHC A   resid [expr {$center_A - 2}] to [expr {$center_A + 2}]"
puts "    MHC B   resid [expr {$center_B - 2}] to [expr {$center_B + 2}]"
puts "    TCR C   resid [expr {$center_C - 2}] to [expr {$center_C + 2}]"
puts "    TCR D   resid [expr {$center_D - 2}] to [expr {$center_D + 2}]"
puts ""

quit
