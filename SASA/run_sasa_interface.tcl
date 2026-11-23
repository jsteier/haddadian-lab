# Interface SASA: TCR 06-16
# molids 0-10 = TCR 06-16

set trial 1
set tcrs {06 07 08 09 10 11 12 13 14 15 16}

for {set m 0} {$m < [llength $tcrs]} {incr m} {
    set tcr [lindex $tcrs $m]

    set out [open "${tcr}_${trial}_interface_SASA.csv" w]
    puts $out "frame,SASA_A2"

    set all [atomselect $m "protein"]
    set iface [atomselect $m \
        "same residue as ((segname CP1 DP1 and not hydrogen and within 4.5 of (segname AP1 BP1 EP1 and not hydrogen)) or \
        (segname AP1 BP1 EP1 and not hydrogen and within 4.5 of (segname CP1 DP1 and not hydrogen)))"]

    for {set f 0} {$f < [molinfo $m get numframes]} {incr f} {
        $all frame $f
        $iface frame $f
        $all update
        $iface update

        puts $out "$f,[measure sasa 1.4 $all -restrict $iface]"
    }

    $all delete
    $iface delete
    close $out

    puts "Finished TCR ${tcr} trial ${trial}"
}
