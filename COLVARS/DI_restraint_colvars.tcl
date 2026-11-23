# ============================================================
# DI_restraint_colvars.tcl

# Creates four independent C-alpha positional restraints:
#   MHC chain A resid 216
#   MHC chain B resid 221
#   specified TCR chain/resid
#   specified TCR chain/resid

# Each C-alpha is restrained near its starting XYZ coordinate.

# Expected directory structure:

#   simulation_directory/
#   ├── DI_restraint_colvars.tcl
#   ├── TCR_06/
#   │   ├── TCR_06_1_ionized.psf
#   │   └── mini/
#   │       └── TCR_06_1_solvated_ionized_centered.pdb
#   ├── TCR_07/
#   └── ...

# Output:
#   TCR_##/TCR_##_DI_restraint.colvars

# Also writes a verification PDB:
#   TCR_##/TCR_##_DI_restrained_CA_atoms.pdb

# Usage:

#   vmd -dispdev text -e DI_restraint_colvars.tcl \
#       -args 06 C 222 D 263

# ============================================================


# Parse command-line arguments

set user_args $argv

# Some VMD installations include the literal "-args" in argv
if {[llength $user_args] > 0 && [lindex $user_args 0] eq "-args"} {
    set user_args [lrange $user_args 1 end]
}

puts ""
puts "Raw argv: $argv"
puts "Parsed arguments: $user_args"
puts ""

if {[llength $user_args] != 5} {
    puts "ERROR: Exactly 5 user arguments are required."
    puts ""
    puts "Usage:"
    puts "  vmd -dispdev text -e DI_restraint_colvars.tcl \\"
    puts "      -args TCR_NUM CHAIN1 RESID1 CHAIN2 RESID2"
    puts ""
    puts "Example:"
    puts "  vmd -dispdev text -e DI_restraint_colvars.tcl \\"
    puts "      -args 06 C 222 D 263"
    quit
}

set raw_tcr_num [lindex $user_args 0]
set tcr_ch1     [string toupper [lindex $user_args 1]]
set tcr_res1    [lindex $user_args 2]
set tcr_ch2     [string toupper [lindex $user_args 3]]
set tcr_res2    [lindex $user_args 4]

# Accept 6, 06, or TCR_06
if {![regexp {([0-9]+)$} $raw_tcr_num -> tcr_digits]} {
    puts "ERROR: Could not interpret TCR number: $raw_tcr_num"
    quit
}

scan $tcr_digits "%d" tcr_num_integer
set tcr_num [format "%02d" $tcr_num_integer]

if {![string is integer -strict $tcr_res1]} {
    puts "ERROR: TCR residue 1 is not an integer: $tcr_res1"
    quit
}

if {![string is integer -strict $tcr_res2]} {
    puts "ERROR: TCR residue 2 is not an integer: $tcr_res2"
    quit
}


# Input and output paths

set tcr_dir "TCR_${tcr_num}_1"

set psf_file \
    "${tcr_dir}/TCR_${tcr_num}_1_ionized.psf"

set pdb_file \
    "${tcr_dir}/mini/TCR_${tcr_num}_1_solvated_ionized_centered.pdb"

set output_file \
    "${tcr_dir}/TCR_${tcr_num}_1_DI_restraint.colvars"

set verification_pdb \
    "${tcr_dir}/TCR_${tcr_num}_DI_restrained_CA_atoms.pdb"


# Fixed MHC residues

set mhc_ch1  "A"
set mhc_res1 216

set mhc_ch2  "B"
set mhc_res2 221


# Restraint settings

# With width = 1.0, the effective spring constant is equal to
# the forceConstant below.
set colvar_width 1.0
set forceConstant 10.0

set colvarsTrajFrequency 1000
set colvarsRestartFrequency 1000

# The current structures use chain IDs A-E
set id_field "chain"


# Validate paths

if {![file isdirectory $tcr_dir]} {
    puts "ERROR: TCR directory not found:"
    puts "  $tcr_dir"
    puts ""
    puts "Run the script from the directory containing the TCR_## folders."
    quit
}

foreach required_file [list $psf_file $pdb_file] {
    if {![file exists $required_file]} {
        puts "ERROR: Required file not found:"
        puts "  $required_file"
        quit
    }

    if {[file size $required_file] == 0} {
        puts "ERROR: Required file is empty:"
        puts "  $required_file"
        quit
    }
}

puts "TCR: TCR_${tcr_num}"
puts "PSF: $psf_file"
puts "PDB: $pdb_file"
puts "Colvars output: $output_file"
puts ""


# Load the starting structure

mol new $psf_file type psf waitfor all
mol addfile $pdb_file type pdb waitfor all

set mol [molinfo top]
set frame 0

animate goto $frame

puts "Loaded molecule ID: $mol"
puts "Number of atoms: [molinfo $mol get numatoms]"
puts ""


# Find one C-alpha atom

proc get_CA_atom_info {mol id_field chain_id resid frame} {

    set selection_text \
        "$id_field $chain_id and resid $resid and name CA"

    set selection \
        [atomselect $mol $selection_text frame $frame]

    set number_found [$selection num]

    if {$number_found != 1} {

        puts ""
        puts "ERROR: Expected exactly one C-alpha atom."
        puts "Selection:"
        puts "  $selection_text"
        puts "Atoms found: $number_found"
        puts ""

        set residue_debug \
            [atomselect $mol "resid $resid and name CA" frame $frame]

        puts "C-alpha atoms with resid $resid anywhere in the system:"

        if {[$residue_debug num] == 0} {
            puts "  None found."
        } else {
            foreach item \
                [$residue_debug get \
                {index chain segname resid resname name x y z}] {
                puts "  $item"
            }
        }

        $residue_debug delete
        $selection delete

        return {}
    }

    set vmd_index [lindex [$selection get index] 0]

    # NAMD Colvars atomNumbers begin at 1;
    # VMD indices begin at 0.
    set namd_atom_number [expr {$vmd_index + 1}]

    set xyz [lindex [$selection get {x y z}] 0]

    set atom_info \
        [lindex \
        [$selection get \
        {index chain segname resid resname name}] 0]

    $selection delete

    return [list $namd_atom_number $xyz $atom_info]
}


# Define the four restrained C-alpha atoms

set requested_sites [list \
    [list MHC_A216 $mhc_ch1 $mhc_res1] \
    [list MHC_B221 $mhc_ch2 $mhc_res2] \
    [list TCR_${tcr_ch1}${tcr_res1} $tcr_ch1 $tcr_res1] \
    [list TCR_${tcr_ch2}${tcr_res2} $tcr_ch2 $tcr_res2] \
]


# Resolve and validate all four atoms before writing output

set resolved_sites {}

foreach site $requested_sites {

    set site_name [lindex $site 0]
    set chain_id  [lindex $site 1]
    set resid     [lindex $site 2]

    set atom_data \
        [get_CA_atom_info \
        $mol $id_field $chain_id $resid $frame]

    if {$atom_data eq ""} {
        puts ""
        puts "ERROR: Could not create positional restraint for:"
        puts "  $site_name"
        puts ""
        puts "No Colvars file was written."
        quit
    }

    set atom_number [lindex $atom_data 0]
    set xyz         [lindex $atom_data 1]
    set atom_info   [lindex $atom_data 2]

    lappend resolved_sites \
        [list $site_name $chain_id $resid \
        $atom_number $xyz $atom_info]
}


# Print restraint summary

puts "Restrained C-alpha atoms"
foreach site $resolved_sites {

    set site_name   [lindex $site 0]
    set chain_id    [lindex $site 1]
    set resid       [lindex $site 2]
    set atom_number [lindex $site 3]
    set xyz         [lindex $site 4]
    set atom_info   [lindex $site 5]

    puts "Site: $site_name"
    puts "  Chain/resid: $chain_id $resid"
    puts "  Atom information: $atom_info"
    puts "  NAMD atomNumber: $atom_number"
    puts "  Reference XYZ: $xyz"
}



# Write a verification PDB containing the four C-alpha atoms

set verification_selection_text \
    "(chain $mhc_ch1 and resid $mhc_res1 and name CA) or \
     (chain $mhc_ch2 and resid $mhc_res2 and name CA) or \
     (chain $tcr_ch1 and resid $tcr_res1 and name CA) or \
     (chain $tcr_ch2 and resid $tcr_res2 and name CA)"

set verification_selection \
    [atomselect $mol $verification_selection_text frame $frame]

if {[$verification_selection num] != 4} {
    puts "ERROR: Verification selection contains:"
    puts "  [$verification_selection num] atoms"
    puts "Expected exactly 4."
    $verification_selection delete
    quit
}

$verification_selection writepdb $verification_pdb
$verification_selection delete

puts "Wrote verification PDB:"
puts "  $verification_pdb"
puts ""


# Write the Colvars configuration

set output [open $output_file w]

puts $output "# ============================================================"
puts $output "# TCR_${tcr_num} C-alpha positional restraints"
puts $output "#"
puts $output "# Each selected C-alpha is restrained to its starting"
puts $output "# Cartesian position using a fixed dummy atom."
puts $output "#"
puts $output "# PSF: $psf_file"
puts $output "# PDB: $pdb_file"
puts $output "#"
puts $output "# Restrained sites:"
puts $output "#   MHC chain $mhc_ch1 resid $mhc_res1 CA"
puts $output "#   MHC chain $mhc_ch2 resid $mhc_res2 CA"
puts $output "#   TCR chain $tcr_ch1 resid $tcr_res1 CA"
puts $output "#   TCR chain $tcr_ch2 resid $tcr_res2 CA"
puts $output "#"
puts $output "# width: $colvar_width A"
puts $output "# forceConstant: $forceConstant"
puts $output "# ============================================================"
puts $output ""

puts $output "colvarsTrajFrequency $colvarsTrajFrequency"
puts $output "colvarsRestartFrequency $colvarsRestartFrequency"
puts $output ""

foreach site $resolved_sites {

    set site_name   [lindex $site 0]
    set chain_id    [lindex $site 1]
    set resid       [lindex $site 2]
    set atom_number [lindex $site 3]
    set xyz         [lindex $site 4]
    set atom_info   [lindex $site 5]

    set x [format "%.6f" [lindex $xyz 0]]
    set y [format "%.6f" [lindex $xyz 1]]
    set z [format "%.6f" [lindex $xyz 2]]

    set colvar_name "${site_name}_position"

    puts $output "# $atom_info"

    puts $output "colvar {"
    puts $output "  name $colvar_name"
    puts $output "  width $colvar_width"
    puts $output ""
    puts $output "  distance {"
    puts $output "    forceNoPBC yes"
    puts $output ""
    puts $output "    group1 {"
    puts $output "      atomNumbers { $atom_number }"
    puts $output "    }"
    puts $output ""
    puts $output "    group2 {"
    puts $output "      dummyAtom ($x, $y, $z)"
    puts $output "    }"
    puts $output "  }"
    puts $output "}"
    puts $output ""

    puts $output "harmonic {"
    puts $output "  name ${colvar_name}_restraint"
    puts $output "  colvars $colvar_name"
    puts $output "  centers 0.0"
    puts $output "  forceConstant $forceConstant"
    puts $output "}"
    puts $output ""
}

close $output


# Finish

puts "Wrote Colvars file:"
puts "  $output_file"
puts "Wrote verification PDB:"
puts "  $verification_pdb"

quit
