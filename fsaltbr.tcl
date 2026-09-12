# Salt Bridge Trajectory Analysis
# usage: fSaltBridge "output_prefix" "sel1" "sel2" cutoff <startframe <endframe>>
#
# Recommended cutoff for heavy-atom salt bridges: 4.0 Angstroms
#
# Prints output to 4 files matching your existing pipeline layout:
# <prefix>_contact_all.dat
# <prefix>_contact_AB.dat
# <prefix>_contact_A.dat
# <prefix>_contact_B.dat

proc fSaltBridge { file_name sel1 sel2 cutoff args} {
  # get index of the last frame
  set numframes [expr {[molinfo top get numframes]}]
  puts "total number of frames: $numframes"
  set lastframe [expr {$numframes - 1}]
  if {[llength $args] == 0} {
    set startframe 0
    set endframe $lastframe
  }
  if {[llength $args] == 1} {
    set startframe [lindex $args 0]
    set endframe $lastframe
    if {$startframe < 0} {
      puts "illegal value of startframe, changing to 0"
      set startframe 0
    }
  }
  if {[llength $args] > 1} {
    set startframe [lindex $args 0]
    set endframe [lindex $args 1]
    if {$startframe < 0} {
      puts "illegal value of startframe, changing to 0"
      set startframe 0
    }
    if {$endframe > $lastframe} {
      puts "illegal value of endframe, changing to $lastframe"
      set endframe $lastframe
    }
  }
  set totframes [expr {$endframe - $startframe + 1}]
  puts "analysis will be performed on $totframes frame(s) ($startframe to $endframe)"

  # make some mappings
  set all [atomselect top all]
  set allResid [$all get residue]
  set allResname [$all get resname]
  set allChains [$all get chain]
  set allResid_adj [$all get resid]

  # create resid->resname map
  set combinedList {}
  for {set i 0} {$i < [llength $allResid]} {incr i} {
      set resID [lindex $allResid $i]
      set resNAME [lindex $allResname $i]
      set resChain [lindex $allChains $i]
      set resID_adj [lindex $allResid_adj $i]
      lappend combinedList [list $resID $resNAME $resChain $resID_adj]
  }

  foreach resList $combinedList {
      set resID [lindex $resList 0]
      set resNAME [lindex $resList 1]
      set resChain [lindex $resList 2]
      set resID_adj [lindex $resList 3]
      set mapResidResname($resID) [list $resNAME $resChain $resID_adj]
  }

  # --- SALT BRIDGE DEFINITIONS ---
  # Acidic functional heavy oxygens
  set acidic_atoms "((resname ASP and name OD1 OD2) or (resname GLU and name OE1 OE2))"
  # Basic functional heavy nitrogens - ONLY genuinely charged (protonated) groups.
  # LYS (NZ) and ARG (NH1/NH2/NE) are charged by default in CHARMM.
  # HSD/HSE are neutral His tautomers (deliberately excluded - those would be
  # H-bonds, not salt bridges). HSP is the protonated, positively charged His.
  set basic_atoms "((resname LYS and name NZ) or (resname ARG and name NH1 NH2 NE) or (resname HSP and name ND1 NE2))"

  # Split selections into Acidic vs Basic groups to avoid self-interaction false positives
  set A_acidic [atomselect top "($sel1) and $acidic_atoms"]
  set B_basic  [atomselect top "($sel2) and $basic_atoms"]
  
  set A_basic  [atomselect top "($sel1) and $basic_atoms"]
  set B_acidic [atomselect top "($sel2) and $acidic_atoms"]

  # output file for printing out all contacts
  set fileAll "${file_name}_contact_all.dat"
  set fall [open $fileAll w]

  # initialize arrays
  array set contactTable {}
  array set contactAB {}
  array set contactA {}
  array set contactB {}

  # cycle over the trajectory
  for {set i $startframe; set d 1} {$i <= $endframe} {incr i; incr d} {
    # show activity
    if { [expr $d % 10] == 0 } {
      puts -nonewline "."
      if { [expr $d % 500] == 0 } { puts " " }
      flush stdout
    }

    # update frame positions
    $all frame $i; $all update
    $A_acidic frame $i; $A_acidic update
    $B_basic frame $i; $B_basic update
    $A_basic frame $i; $A_basic update
    $B_acidic frame $i; $B_acidic update
    
    set allPos [$all get {x y z}]

    set listA {}
    set listB {}

    # Find Acidic(1) -> Basic(2) salt bridges
    if {[$A_acidic num] > 0 && [$B_basic num] > 0} {
      foreach {lA1 lB1} [measure contacts $cutoff $A_acidic $B_basic] break
      set listA [concat $listA $lA1]
      set listB [concat $listB $lB1]
    }

    # Find Basic(1) -> Acidic(2) salt bridges
    if {[$A_basic num] > 0 && [$B_acidic num] > 0} {
      foreach {lA2 lB2} [measure contacts $cutoff $A_basic $B_acidic] break
      set listA [concat $listA $lA2]
      set listB [concat $listB $lB2]
    }

    # go through the pairs, assign distances
    foreach indA $listA indB $listB {
      set dist [vecdist [lindex $allPos $indA] [lindex $allPos $indB]]
      set residA [lindex $allResid $indA]
      set residB [lindex $allResid $indB]
      lappend contactTable($residA,$residB) $dist
    }

    array set frameSeenA {}
    array set frameSeenB {}

    foreach name [array names contactTable] {
      foreach {residA residB} [split $name ,] break
      foreach {resnameA reschainA residA_adj} $mapResidResname($residA) break
      foreach {resnameB reschainB residB_adj} $mapResidResname($residB) break

      foreach {tmp distanceList} [array get contactTable $name] break
      set minDistance [lindex [lsort -real $distanceList] 0]

      puts $fall [format "%-5d %3s %5d %5d %3s - %3s %5d %5d %3s - %f" \
                $i $reschainA $residA_adj $residA $resnameA \
                $reschainB $residB_adj $residB $resnameB $minDistance]
      flush $fall

      lappend contactAB($residA,$residB) $minDistance

      # only record one occupancy entry per residue per frame, even if that
      # residue bridges multiple partners this frame, so contactA/contactB
      # percentages reflect "% of frames in any salt bridge", not raw
      # contact-instance counts
      if {![info exists frameSeenA($residA)]} {
        lappend contactA($residA) $minDistance
        set frameSeenA($residA) 1
      }
      if {![info exists frameSeenB($residB)]} {
        lappend contactB($residB) $minDistance
        set frameSeenB($residB) 1
      }
    }

    if {[info exists contactTable]} {
      unset contactTable
    }
    if {[info exists frameSeenA]} {
      unset frameSeenA
    }
    if {[info exists frameSeenB]} {
      unset frameSeenB
    }
  }
  close $fall

  # open output files
  set fContAB "${file_name}_contact_AB.dat"
  set fcAB [open $fContAB w]
  set fContA "${file_name}_contact_A.dat"
  set fcA [open $fContA w]
  set fContB "${file_name}_contact_B.dat"
  set fcB [open $fContB w]

  foreach name [array names contactAB] {
    foreach {residA residB} [split $name ,] break
    foreach {resnameA reschainA residA_adj} $mapResidResname($residA) break
    foreach {resnameB reschainB residB_adj} $mapResidResname($residB) break

    set frames [llength $contactAB($name)]
    set percentage [expr 100.0 * $frames / $totframes]
    puts $fcAB [format "%3s %5d %5d %3s - %3s %5d %5d %3s - %6.1f %% (%d frame(s))" \
                                $reschainA $residA_adj $residA $resnameA \
                                $reschainB $residB_adj $residB $resnameB $percentage $frames]
    flush $fcAB
  }

  foreach name [array names contactA] {
    foreach {resnameA reschainA residA_adj}  $mapResidResname($name) break
    set frames [llength $contactA($name)]
    set percentage [expr 100.0 * $frames / $totframes]
    puts $fcA [format "%3s %5d %5d %3s - %6.1f %% (%d contact(s))" \
                                $reschainA $residA_adj $name $resnameA $percentage $frames]
    flush $fcA
  }

  foreach name [array names contactB] {
    foreach {resnameB reschainB residB_adj} $mapResidResname($name) break
    set frames [llength $contactB($name)]
    set percentage [expr 100.0 * $frames / $totframes]
    puts $fcB [format "%3s %5d %5d %3s - %6.1f %% (%d contact(s))" \
                                $reschainB $residB_adj $name $resnameB $percentage $frames]
    flush $fcB
  }
  
  close $fcAB
  close $fcA
  close $fcB

  puts "done"
}

