# ============================================================
# Static TCR-pMHC interface SASA
# molids 0-10 = TCR 06-16
# Probe radius = 1.4 A
# ============================================================

set trial 2
set tcrs {06 07 08 09 10 11 12 13 14 15 16}

# ----------------------------
# Static pMHC residues
# ----------------------------

set mhca "segname AP1 and (resid 32 to 39 or resid 45 to 51 or resid 57 to 69 or resid 79 to 96)"

set mhcb "segname BP1 and (resid 34 to 42 or resid 52 to 59 or resid 63 to 68 or resid 72 to 75 or resid 83 to 108)"

set peptide "segname EP1"

# ----------------------------
# Static TCR alpha residues
# CP1 = Chain C
# ----------------------------

array set tcra {
    06 {resid 45 to 53 or resid 67 to 75 or resid 110 to 121}
    07 {resid 52 to 60 or resid 76 to 83 or resid 118 to 129}
    08 {resid 45 to 54 or resid 68 to 74 or resid 108 to 118}
    09 {resid 45 to 54 or resid 68 to 76 or resid 111 to 121}
    10 {resid 46 to 55 or resid 71 to 79 or resid 114 to 124}
    11 {resid 46 to 53 or resid 68 to 74 or resid 110 to 120}
    12 {resid 46 to 54 or resid 68 to 74 or resid 109 to 121}
    13 {resid 44 to 52 or resid 67 to 75 or resid 111 to 121}
    14 {resid 46 to 54 or resid 68 to 74 or resid 109 to 121}
    15 {resid 44 to 52 or resid 67 to 75 or resid 111 to 120}
    16 {resid 46 to 54 or resid 68 to 74 or resid 109 to 118}
}

# ----------------------------
# Static TCR beta residues
# DP1 = Chain D
# ----------------------------

array set tcrb {
    06 {resid 49 to 53 or resid 69 to 79 or resid 114 to 127}
    07 {resid 48 to 55 or resid 71 to 76 or resid 115 to 126}
    08 {resid 45 to 51 or resid 67 to 73 or resid 111 to 120}
    09 {resid 44 to 51 or resid 67 to 73 or resid 111 to 122}
    10 {resid 43 to 50 or resid 66 to 73 or resid 110 to 122}
    11 {resid 48 to 55 or resid 71 to 78 or resid 115 to 126}
    12 {resid 48 to 55 or resid 70 to 78 or resid 115 to 126}
    13 {resid 43 to 51 or resid 66 to 75 or resid 110 to 120}
    14 {resid 48 to 55 or resid 70 to 79 or resid 115 to 127}
    15 {resid 43 to 52 or resid 66 to 74 or resid 110 to 120}
    16 {resid 43 to 52 or resid 66 to 74 or resid 110 to 118}
}

# ============================================================
# SASA calculation
# ============================================================

for {set m 0} {$m < [llength $tcrs]} {incr m} {

    set id [lindex $tcrs $m]

    set out [open "TCR_${id}_${trial}_interface_SASA.csv" w]
    puts $out "frame,SASA_A2"

    # Entire TCR-pMHC complex provides solvent shielding
    set all [atomselect $m \
        "segname AP1 BP1 CP1 DP1 EP1"]

    # Fixed interface residues
    set static_interface [atomselect $m \
        "(($mhca) or \
          ($mhcb) or \
          ($peptide) or \
          (segname CP1 and ($tcra($id))) or \
          (segname DP1 and ($tcrb($id))))"]

    set nframes [molinfo $m get numframes]

    puts "TCR $id: [$static_interface num] interface atoms"

    for {set f 0} {$f < $nframes} {incr f} {

        $all frame $f
        $static_interface frame $f

        set sasa [measure sasa 1.4 $all -restrict $static_interface]

        puts $out "$f,$sasa"
    }

    $all delete
    $static_interface delete
    close $out

    puts "Finished TCR ${id} trial ${trial}"
}
