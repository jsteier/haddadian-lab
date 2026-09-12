# fHeavyResPair.tcl
#
# Residue-residue contacts based on heavy-atom proximity.
# Output contact_AB.dat format matches old fResPair.tcl contact_AB.dat format.
#
# Usage:
#   source fHeavyResPair.tcl
#   fHeavyResPair file_prefix "selection 1" "selection 2" cutoff startframe endframe
#
# Example:
#   fHeavyResPair "06_3_heavy" "(chain A or chain B)" "chain E" 4.5 0 5999
#
# Output:
#   06_3_heavy_contact_AB.dat

proc fHeavyResPair { file_name sel1 sel2 cutoff args } {

    set mol [molinfo top]
    set numframes [molinfo $mol get numframes]

    puts "Total number of frames: $numframes"

    if {[llength $args] == 0} {
        set startframe 0
        set endframe [expr {$numframes - 1}]
    } elseif {[llength $args] == 1} {
        set startframe [lindex $args 0]
        set endframe [expr {$numframes - 1}]
    } else {
        set startframe [lindex $args 0]
        set endframe [lindex $args 1]
    }

    if {$startframe < 0} {
        puts "Illegal startframe; changing to 0"
        set startframe 0
    }

    if {$endframe >= $numframes} {
        puts "Illegal endframe; changing to [expr {$numframes - 1}]"
        set endframe [expr {$numframes - 1}]
    }

    set totframes [expr {$endframe - $startframe + 1}]
    puts "Analysis will be performed on $totframes frame(s): $startframe to $endframe"

    # Full atom selection for atom/residue lookup
    set all [atomselect $mol "all"]

    set atom_indices [$all get index]
    set atom_residue [$all get residue]
    set atom_resid   [$all get resid]
    set atom_resname [$all get resname]
    set atom_chain   [$all get chain]

    # Map atom index -> unique residue index
    # Map unique residue index -> chain, resid, resname
    array set atomToResidue {}
    array set residueInfo {}

    for {set i 0} {$i < [llength $atom_indices]} {incr i} {
        set atom_index [lindex $atom_indices $i]

        set residue_unique [lindex $atom_residue $i]
        set resid_actual   [lindex $atom_resid $i]
        set resname        [lindex $atom_resname $i]
        set chain          [lindex $atom_chain $i]

        set atomToResidue($atom_index) $residue_unique
        set residueInfo($residue_unique) [list $chain $resid_actual $resname]
    }

    # Add heavy atom filter.
    # noh = no hydrogens in VMD atom selections.
    set heavySel1 "(($sel1) and noh)"
    set heavySel2 "(($sel2) and noh)"

    puts "Selection 1: $heavySel1"
    puts "Selection 2: $heavySel2"

    set A [atomselect $mol $heavySel1]
    set B [atomselect $mol $heavySel2]

    puts "Heavy atoms in selection 1: [$A num]"
    puts "Heavy atoms in selection 2: [$B num]"

    # Contact count by residue pair
    array set contactAB {}

    for {set frame $startframe; set d 1} {$frame <= $endframe} {incr frame; incr d} {

        if {[expr {$d % 10}] == 0} {
            puts -nonewline "."
            if {[expr {$d % 500}] == 0} {
                puts " "
            }
            flush stdout
        }

        $A frame $frame
        $A update

        $B frame $frame
        $B update

        # Find heavy atom pairs within cutoff
        foreach {listA listB} [measure contacts $cutoff $A $B] break

        # Store residue pairs contacted in this frame only once
        catch {unset framePairs}
        array set framePairs {}

        foreach atomA $listA atomB $listB {

            set residA_unique $atomToResidue($atomA)
            set residB_unique $atomToResidue($atomB)

            # Skip contacts within the same residue
            if {$residA_unique == $residB_unique} {
                continue
            }

            set key "$residA_unique,$residB_unique"
            set framePairs($key) 1
        }

        # Increment contact count once per residue pair per frame
        foreach key [array names framePairs] {
            if {![info exists contactAB($key)]} {
                set contactAB($key) 0
            }
            incr contactAB($key)
        }
    }

    puts ""
    puts "Writing contact_AB.dat-style output..."

    set fileAB "${file_name}_contact_AB.dat"
    set fcAB [open $fileAB w]

    # No header, to match old fResPair contact_AB.dat format
    foreach key [lsort -dictionary [array names contactAB]] {

        foreach {residA_unique residB_unique} [split $key ","] break

        foreach {chainA residA_actual resnameA} $residueInfo($residA_unique) break
        foreach {chainB residB_actual resnameB} $residueInfo($residB_unique) break

        set frames $contactAB($key)
        set percentage [expr {100.0 * $frames / $totframes}]

        puts $fcAB [format "%3s %6d %6d %4s - %3s %6d %6d %4s - %6.1f %% (%d frame(s))" \
            $chainA $residA_unique $residA_actual $resnameA \
            $chainB $residB_unique $residB_actual $resnameB \
            $percentage $frames]
    }

    close $fcAB

    $A delete
    $B delete
    $all delete

    puts "Done."
    puts "Wrote: $fileAB"
}
