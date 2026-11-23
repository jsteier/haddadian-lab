# Full TCR RMSD vs combined interface RMSD for 11 loaded TCRs
# Load order: 06 07 08 09 10 11 12 13 14 15 16

set FEL_ROOT "/scratch/beagle3/jsteier/TCR_Project/new_di_colvars/analysis/trial1/FEL/"
set TRIAL_ID "1"
set INTERFACE_CUTOFF 4.5
set FRAME_STEP 1
set TCR_IDS {06 07 08 09 10 11 12 13 14 15 16}

array set CDR {
06 {47 51 69 73 108 121 49 53 71 76 113 127}
07 {53 58 76 82 116 129 49 53 71 76 113 127}
08 {47 51 69 73 107 118 45 49 67 72 109 121}
09 {46 51 69 75 109 121 45 49 67 72 109 124}
10 {47 53 71 78 112 125 44 48 66 71 108 123}
11 {47 51 69 73 108 121 49 53 71 76 113 127}
12 {47 51 69 73 108 121 49 53 71 76 113 127}
13 {45 50 68 75 109 121 44 49 67 71 108 121}
14 {47 51 69 73 108 121 49 53 71 76 113 127}
15 {45 50 68 75 109 121 44 49 67 71 108 121}
16 {47 51 69 73 108 119 44 49 67 71 108 119}
}

proc uniq {x} {
    if {[llength $x] == 0} {return {}}
    return [lsort -integer -unique $x]
}
proc rclause {seg ids} {
    if {[llength $ids] == 0} {return "(segname $seg and resid -999999)"}
    return "(segname $seg and resid [join $ids { }])"
}
proc cdrtext {v} {
    lassign $v a1s a1e a2s a2e a3s a3e b1s b1e b2s b2e b3s b3e
    set a "(segname CP1 and ((resid $a1s to $a1e) or (resid $a2s to $a2e) or (resid $a3s to $a3e)))"
    set b "(segname DP1 and ((resid $b1s to $b1e) or (resid $b2s to $b2e) or (resid $b3s to $b3e)))"
    return "(($a) or ($b))"
}

set MOLIDS [molinfo list]
if {[llength $MOLIDS] != 11} {error "Exactly 11 molecules must be loaded in order 06-16."}

for {set i 0} {$i < 11} {incr i} {
    set TCR [lindex $TCR_IDS $i]
    set MOL [lindex $MOLIDS $i]
    set NF [molinfo $MOL get numframes]
    puts "Processing TCR $TCR (molid $MOL, $NF frames)"

    set CDRTXT [cdrtext $CDR($TCR)]

    set s1 [atomselect $MOL "($CDRTXT) and segname CP1" frame 0]
    set s2 [atomselect $MOL "same residue as ((segname CP1 and noh) and within $INTERFACE_CUTOFF of (segname AP1 BP1 EP1 and noh))" frame 0]
    set TCRA [uniq [concat [$s1 get resid] [$s2 get resid]]]
    $s1 delete; $s2 delete

    set s1 [atomselect $MOL "($CDRTXT) and segname DP1" frame 0]
    set s2 [atomselect $MOL "same residue as ((segname DP1 and noh) and within $INTERFACE_CUTOFF of (segname AP1 BP1 EP1 and noh))" frame 0]
    set TCRB [uniq [concat [$s1 get resid] [$s2 get resid]]]
    $s1 delete; $s2 delete

    set s1 [atomselect $MOL "same residue as ((segname AP1 and noh) and within $INTERFACE_CUTOFF of (segname CP1 DP1 EP1 and noh))" frame 0]
    set MHCA [uniq [$s1 get resid]]
    $s1 delete
    set s1 [atomselect $MOL "same residue as ((segname BP1 and noh) and within $INTERFACE_CUTOFF of (segname CP1 DP1 EP1 and noh))" frame 0]
    set MHCB [uniq [$s1 get resid]]
    $s1 delete
    set s1 [atomselect $MOL "segname EP1" frame 0]
    set PEP [uniq [$s1 get resid]]
    $s1 delete

    set ITCR "(([rclause CP1 $TCRA]) or ([rclause DP1 $TCRB]))"
    set IMHC "(([rclause AP1 $MHCA]) or ([rclause BP1 $MHCB]))"
    set IPEP [rclause EP1 $PEP]

    set FULL_TCR "segname CP1 DP1 and name N CA C O"
    set INTERFACE "((($ITCR) or ($IMHC) or ($IPEP)) and name N CA C O)"
    set ALIGN "segname AP1 BP1 and name N CA C O"
    set MOVE "segname AP1 BP1 CP1 DP1 EP1"

    set OUTDIR [file join $FEL_ROOT systems "${TCR}_${TRIAL_ID}" coordinates]
    file mkdir $OUTDIR
    set DAT [file join $OUTDIR "${TCR}_${TRIAL_ID}_Full_TCR_RMSD_vs_Interface_RMSD.dat"]
    set QC  [file join $OUTDIR "${TCR}_${TRIAL_ID}_Full_TCR_RMSD_vs_Interface_RMSD_QC.csv"]
    set MAN [file join $OUTDIR "${TCR}_${TRIAL_ID}_Full_TCR_vs_Interface_manifest.txt"]

    set m [open $MAN w]
    puts $m "TCR $TCR"
    puts $m "TCRa interface: $TCRA"
    puts $m "TCRb interface: $TCRB"
    puts $m "MHCa interface: $MHCA"
    puts $m "MHCb interface: $MHCB"
    puts $m "Peptide: $PEP"
    puts $m "Full TCR selection: $FULL_TCR"
    puts $m "Interface RMSD selection: $INTERFACE"
    close $m

    set ra [atomselect $MOL $ALIGN frame 0]
    set rt [atomselect $MOL $FULL_TCR frame 0]
    set ri [atomselect $MOL $INTERFACE frame 0]
    set ma [atomselect $MOL $ALIGN]
    set mt [atomselect $MOL $FULL_TCR]
    set mi [atomselect $MOL $INTERFACE]
    set mv [atomselect $MOL $MOVE]

    set fo [open $DAT w]
    puts $fo "# Full_TCR_alpha_beta_backbone_RMSD_A Interface_backbone_RMSD_A"
    set fq [open $QC w]
    puts $fq "frame,Full_TCR_alpha_beta_backbone_RMSD_A,Interface_backbone_RMSD_A"

    for {set f 0} {$f < $NF} {incr f $FRAME_STEP} {
        $ma frame $f; $mt frame $f; $mi frame $f; $mv frame $f
        set M [measure fit $ma $ra weight mass]
        $mv move $M
        set a [measure rmsd $mt $rt]
        set b [measure rmsd $mi $ri]
        puts $fo "[format %.6f $a] [format %.6f $b]"
        puts $fq "$f,[format %.6f $a],[format %.6f $b]"
    }

    close $fo; close $fq
    $ra delete; $rt delete; $ri delete
    $ma delete; $mt delete; $mi delete; $mv delete
    puts "Saved $DAT"
}
puts "Done."
