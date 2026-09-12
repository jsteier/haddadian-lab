# fPolarResPair.tcl
# Polar residue-pair contact analysis using nitrogen, oxygen, and sulfur atoms.
# IMPORTANT:
# This script selects atoms using CHARMM/NAMD atom names rather than VMDs "element" field:
# name N* O* S*

# DEFINITION
# A residue pair is considered to form a polar contact in a frame when any N/O/S atom in residue A
# is within the supplied cutoff is in a frame with any  N/O/S atom in residue B
# The minimum N/O/S-to-N/O/S distance for that residue pair is retained.
#
# USAGE
#   source fPolarResPair.tcl
#   fPolarResPair 6_1 "(chain C D)" "(chain A B E)" 4.5 0 3999
#   fPolarResPair <prefix> "(<first chain sel>)" "(<second chain sel>)" <cutoff> <beg frame> <end frame>

# OUTPUTS
#   6_1_polar_contact_all.dat
#   6_1_polar_contact_AB.dat
#   6_1_polar_contact_A.dat
#   6_1_polar_contact_B.dat


proc fPolarResPair {prefix sel1 sel2 cutoff args} {

    # trajectory information

    set molid [molinfo top]
    set nLoadedFrames [molinfo $molid get numframes]
    if {$nLoadedFrames <= 0} {
        error "No trajectory frames are loaded."
    }
    set lastLoadedFrame [expr {$nLoadedFrames - 1}]


    # specify frame range (optional)

    if {[llength $args] == 0} {
        set startframe 0
        set endframe $lastLoadedFrame

    } elseif {[llength $args] == 1} {
        set startframe [lindex $args 0]
        set endframe $lastLoadedFrame

    } elseif {[llength $args] == 2} {
        set startframe [lindex $args 0]
        set endframe [lindex $args 1]

    } else {
        error "Usage: fPolarResPair prefix selection1 selection2 cutoff ?startframe? ?endframe?"
    }


    # frame range validation

    if {$startframe < 0} {
        puts "WARNING: start frame < 0. Using frame 0."
        set startframe 0
    }

    if {$endframe > $lastLoadedFrame} {
        puts "WARNING: requested end frame exceeds trajectory."
        puts "Using final loaded frame: $lastLoadedFrame"
        set endframe $lastLoadedFrame
    }

    if {$endframe < $startframe} {
        error "End frame ($endframe) is less than start frame ($startframe)."
    }

    set totframes [expr {$endframe - $startframe + 1}]


    # print settings

    puts ""
    puts "fNOSResPair"
    puts "Prefix       : $prefix"
    puts "Selection A  : $sel1"
    puts "Selection B  : $sel2"
    puts "Frames       : $startframe to $endframe"
    puts "N frames     : $totframes"
    puts ""



# Polar N/O/S atom definition
# Standard CHARMM protein nitrogen, oxygen, and sulfur atoms.
# Includes:
#   backbone N/O
#   acidic O atoms
#   amide N/O atoms
#   Lys/Arg/His/Trp nitrogen atoms
#   Ser/Thr/Tyr oxygen atoms
#   Cys/Met sulfur atoms
#   common terminal oxygen names

set polarNames "N O OXT OT1 OT2 ND1 ND2 NE NE1 NE2 NH1 NH2 NZ OD1 OD2 OE1 OE2 OG OG1 OH SD SG"

set selectionTextA "$sel1 and (name $polarNames)"
set selectionTextB "$sel2 and (name $polarNames)"

set A [atomselect $molid "$selectionTextA"]
set B [atomselect $molid "$selectionTextB"]

    set A [atomselect $molid $selectionTextA]
    set B [atomselect $molid $selectionTextB]

    puts "Actual Selection A:"
    puts "  $selectionTextA"
    puts ""

    puts "Actual Selection B:"
    puts "  $selectionTextB"
    puts ""

    puts "N/O/S atoms in Selection A: [$A num]"
    puts "N/O/S atoms in Selection B: [$B num]"
    puts ""


    # failure reasoning (debugging purposes)

    if {[$A num] == 0} {
        $A delete
        $B delete
        error "Selection A contains no N/O/S atoms: $selectionTextA"
    }

    if {[$B num] == 0} {
        $A delete
        $B delete
        error "Selection B contains no N/O/S atoms: $selectionTextB"
    }


    # specify the atoms used in current selection

    puts "Polar atom names found in Selection A:"
    puts "  [lsort -unique [$A get name]]"
    puts ""

    puts "Polar atom names found in Selection B:"
    puts "  [lsort -unique [$B get name]]"
    puts ""


    # atom metadata
    # measure contacts returns global VMD atom indices.

    set all [atomselect $molid "all"]

    set atomIndices  [$all get index]
    set atomChains   [$all get chain]
    set atomResids   [$all get resid]
    set atomResidues [$all get residue]
    set atomResnames [$all get resname]


    array set atomChain   {}
    array set atomResid   {}
    array set atomResidue {}
    array set atomResname {}


    foreach index $atomIndices \
            chain $atomChains \
            resid $atomResids \
            residue $atomResidues \
            resname $atomResnames {

        set atomChain($index)   $chain
        set atomResid($index)   $resid
        set atomResidue($index) $residue
        set atomResname($index) $resname
    }


    # residue metadata

    array set resChain   {}
    array set resResid   {}
    array set resResname {}

    foreach index $atomIndices {
        set residue $atomResidue($index)
        if {![info exists resChain($residue)]} {

            set resChain($residue)   $atomChain($index)
            set resResid($residue)   $atomResid($index)
            set resResname($residue) $atomResname($index)
        }
    }


    # total contact couter

    array set pairCount      {}
    array set minDistanceSum {}
    array set minDistanceMin {}

    array set resACount {}
    array set resBCount {}


    # set output file names

    set allFilename "${prefix}_polar_contact_all.dat"
    set ABFilename  "${prefix}_polar_contact_AB.dat"
    set AFilename   "${prefix}_polar_contact_A.dat"
    set BFilename   "${prefix}_polar_contact_B.dat"


    # per frame output

    set fall [open $allFilename w]

    puts $fall "# fNOSResPair"
    puts $fall "# Polar N/O/S residue-pair contacts"
    puts $fall "# Prefix: $prefix"
    puts $fall "# Atom selection: name N* O* S*"
    puts $fall "# Cutoff: $cutoff Angstrom"
    puts $fall "# Frames: $startframe to $endframe"
    puts $fall "#"
    puts $fall "# frame chain resid residue resname - chain resid residue resname - minimum_distance"


    # loop for trajectories

    set processed 0
    for {set frame $startframe} {$frame <= $endframe} {incr frame} {
        incr processed

        # progress reporting

        if {$processed % 100 == 0} {
            puts "Processed $processed / $totframes frames"
            flush stdout
        }


        # update trajectory frame

        $A frame $frame
        $B frame $frame
        $all frame $frame

        $A update
        $B update
        $all update


        # coordinates of ALL atoms

        set allCoords [$all get {x y z}]


        # find all N/O/S atom pairs inside cutoff

        set contacts [measure contacts $cutoff $A $B]

        set atomsA [lindex $contacts 0]
        set atomsB [lindex $contacts 1]


        # per frame arrays

        array set frameMinDistance {}
        array set frameResA {}
        array set frameResB {}


        # processing resdiue-residue contacts

        foreach atomA $atomsA atomB $atomsB {

            set residueA $atomResidue($atomA)
            set residueB $atomResidue($atomB)

            set key "$residueA,$residueB"


            # calculate exact distance

            set coordA [lindex $allCoords $atomA]
            set coordB [lindex $allCoords $atomB]

            set distance [veclength [vecsub $coordA $coordB]]


            # keeping only the minimum distance for this residue pair

            if {![info exists frameMinDistance($key)]} {
                set frameMinDistance($key) $distance

            } elseif {$distance < $frameMinDistance($key)} {
                set frameMinDistance($key) $distance
            }


            # mark residues as engaged this frame

            set frameResA($residueA) 1
            set frameResB($residueB) 1
        }


        # store is resid-resid pair once per frame

        foreach key [array names frameMinDistance] {
            foreach {residueA residueB} [split $key ","] break
            set minDist $frameMinDistance($key)


            if {![info exists pairCount($key)]} {
                set pairCount($key) 0
                set minDistanceSum($key) 0.0
                set minDistanceMin($key) $minDist
            }


            incr pairCount($key)

            set minDistanceSum($key) \
                [expr {$minDistanceSum($key) + $minDist}]

            if {$minDist < $minDistanceMin($key)} {
                set minDistanceMin($key) $minDist
            }

            # per frame output

            puts $fall [format \
                "%6d  %1s %5s %6d %-3s - %1s %5s %6d %-3s - %7.3f" \
                $frame \
                $resChain($residueA) \
                $resResid($residueA) \
                $residueA \
                $resResname($residueA) \
                $resChain($residueB) \
                $resResid($residueB) \
                $residueB \
                $resResname($residueB) \
                $minDist]
        }

        # count each resid-resid pair once per frame

        foreach residueA [array names frameResA] {
            if {![info exists resACount($residueA)]} {
                set resACount($residueA) 0
            }

            incr resACount($residueA)
        }

        foreach residueB [array names frameResB] {
            if {![info exists resBCount($residueB)]} {
                set resBCount($residueB) 0
            }

            incr resBCount($residueB)
        }

        unset frameMinDistance
        unset frameResA
        unset frameResB
    }

    close $fall


    # add resid-resid pair occupancy (percentage)

    set fAB [open $ABFilename w]

    puts $fAB "# fNOSResPair"
    puts $fAB "# Polar N/O/S residue-pair occupancy"
    puts $fAB "# Prefix: $prefix"
    puts $fAB "# Atom selection: name N* O* S*"
    puts $fAB "# Cutoff: $cutoff Angstrom"
    puts $fAB "# Total frames: $totframes"
    puts $fAB "#"
    puts $fAB "# chain resid residue resname - chain resid residue resname - occupancy (frames) mean_min_distance minimum_distance"


    foreach key [lsort [array names pairCount]] {
        foreach {residueA residueB} [split $key ","] break

        set frames $pairCount($key)
        set occupancy \
            [expr {100.0 * double($frames) / double($totframes)}]

        set meanMinDistance \
            [expr {$minDistanceSum($key) / double($frames)}]

        set absoluteMinDistance \
            $minDistanceMin($key)

        puts $fAB [format \
            "%1s %5s %6d %-3s - %1s %5s %6d %-3s - %6.1f %% (%d frame(s))  mean_min=%5.3f A  min=%5.3f A" \
            $resChain($residueA) \
            $resResid($residueA) \
            $residueA \
            $resResname($residueA) \
            $resChain($residueB) \
            $resResid($residueB) \
            $residueB \
            $resResname($residueB) \
            $occupancy \
            $frames \
            $meanMinDistance \
            $absoluteMinDistance]
    }

    close $fAB


    # write first selection (sel1) frame occupancy

    set fA [open $AFilename w]

    puts $fA "# fNOSResPair"
    puts $fA "# Polar-contact Selection-A residue occupancy"
    puts $fA "# Cutoff: $cutoff Angstrom"
    puts $fA "#"

    foreach residueA [lsort -integer [array names resACount]] {
        set frames $resACount($residueA)
        set occupancy \
            [expr {100.0 * double($frames) / double($totframes)}]

        puts $fA [format \
            "%1s %5s %6d %-3s - %6.1f %% (%d frame(s))" \
            $resChain($residueA) \
            $resResid($residueA) \
            $residueA \
            $resResname($residueA) \
            $occupancy \
            $frames]
    }

    close $fA


    # write second selection (sel2) frame occupancy

    set fB [open $BFilename w]

    puts $fB "# fNOSResPair"
    puts $fB "# Polar-contact Selection-B residue occupancy"
    puts $fB "# Cutoff: $cutoff Angstrom"
    puts $fB "#"


    foreach residueB [lsort -integer [array names resBCount]] {
        set frames $resBCount($residueB)
        set occupancy \
            [expr {100.0 * double($frames) / double($totframes)}]

        puts $fB [format \
            "%1s %5s %6d %-3s - %6.1f %% (%d frame(s))" \
            $resChain($residueB) \
            $resResid($residueB) \
            $residueB \
            $resResname($residueB) \
            $occupancy \
            $frames]
    }

    close $fB


    # clean selections

    $A delete
    $B delete
    $all delete


    # finished

    puts ""
    puts "fpolarResPair COMPLETE"
    puts ""
    puts "Output files:"
    puts "  $allFilename"
    puts "  $ABFilename"
    puts "  $AFilename"
    puts "  $BFilename"
    puts ""
}
