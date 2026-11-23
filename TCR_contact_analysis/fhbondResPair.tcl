# fhbondResPair.tcl
#
# Hydrogen-bond residue-pair analysis over a trajectory.
# Adapted from fResPair.tcl; output format matches the other contact scripts.
#
# A residue pair is counted in a frame when `measure hbonds` reports a hydrogen
# bond between them within the given distance cutoff and donor-H-acceptor angle
# cutoff. Both directions are measured (sel1 -> sel2 and sel2 -> sel1), so
# donors and acceptors on either side are captured.
#
# NOTE: this procedure is named fHbondResPair, NOT fResPair. It takes an extra
# `angle` argument that fResPair does not, and naming it separately means this
# file and fResPair.tcl can be sourced into the same VMD session safely.
#
# usage:
#   fHbondResPair <prefix> "sel1" "sel2" cutoff angle <startframe <endframe>>
#
# frames are numbered from 0; startframe and endframe are inclusive and
# optional, and default to the full loaded trajectory.
#
# example:
#   source fhbondResPair.tcl
#   fHbondResPair "06_1_hbond" "(chain C or chain D)" \
#       "(chain A or chain B or chain E)" 3.5 30 0 3999
#
# prints output to 4 files:
# <prefix>_contact_all.dat
# 1 line per contact and frame
# frame number, contacting residues, minimal distance
# <prefix>_contact_AB.dat
# 1 line per residue pair
# contacting residues, number of frames
# when these residues were in contact and percentage of
# the analyzed trajectory
# <prefix>_contact_A.dat, <prefix>_contact_B.dat
# 1 line per residue
# total number of contacts for each residue + percentage
# percentage values: 1 residue is expected to have max.
# 1 contact in 1 frame; i.e. percentage = contacts/frames
# these values can be misleading, since 1 res from groupA can interact
# with 2 residues from groupB - depending on size and character
# of the residues
# example:
# protein residues 1 (ARG), 5 (LYS) are in contact with 10 (CL)
# contact_all.dat: 1 1 ARG - 10 CL 3.50000
# 1 5 LYS - 10 CL 2.90000
# contact_AB.dat: 1 ARG - 10 CL 100% (1 frame(s))
# 5 LYS - 10 CL 100% (1 frame(s))
# contactA.dat 1 ARG - 100% (1 contact(s))
# 5 LYS - 100% (1 contact(s))
# contactB.dat 10 CL - 200% (2 contact(s))
#

proc fHbondResPair { file_name sel1 sel2 cutoff angle args} {
  # get index of the last frame
  set numframes [expr {[molinfo top get numframes]}]
  puts "total number of frames: $numframes"
  # frames are numbered from 0, so the last valid frame index is numframes - 1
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
  # resid map for every atom
  set allResid [$all get residue]
  # resname map for every atom
  set allResname [$all get resname]
  # chain name map for every atom
  set allChains [$all get chain]
  # resid (within each chain) for eveyr atom
  set allResid_adj [$all get resid]

  # create resid->resname map
  # Create a list of lists
  set combinedList {}

# Assuming that all lists have the same length, loop through the indices
for {set i 0} {$i < [llength $allResid]} {incr i} {
    # Get the corresponding values from each list
    set resID [lindex $allResid $i]
    set resNAME [lindex $allResname $i]
    set resChain [lindex $allChains $i]
    set resID_adj [lindex $allResid_adj $i]

    # Append the values as a sublist to the combined list
    lappend combinedList [list $resID $resNAME $resChain $resID_adj]
}

# Now use foreach to iterate over the combined list of lists
foreach resList $combinedList {
    # Extract individual values from the sublist
    set resID [lindex $resList 0]
    set resNAME [lindex $resList 1]
    set resChain [lindex $resList 2]
    set resID_adj [lindex $resList 3]

    # Create the map
    set mapResidResname($resID) [list $resNAME $resChain $resID_adj]
}
#   puts "map step complete!"





  # create specified atom selections
  set A [atomselect top $sel1]
  set B [atomselect top $sel2]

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

    # update selections
    # we expect that atom assignments didn't change
    $all frame $i
    $all update
    $A frame $i
    $A update
    $B frame $i
    $B update
    # position for every atom
    set allPos [$all get {x y z}]

    #puts "Number of atoms selected for A: [$A num]"
    #puts "Number of atoms selected for B: [$B num]"
    # extract the pairs. listA and listB hold corresponding pairs from selections 1 and 2, respectively.
# foreach {listA listB} [measure contacts $cutoff $A $B] break

#upfate for hydrogen bonds
    foreach {donA accB hydX} [measure hbonds $cutoff $angle $A $B] break
    foreach {donB accA hydY} [measure hbonds $cutoff $angle $B $A] break

    set listA [concat $donA $accA]
    set listB [concat $accB $donB]


    # go through the pairs, assign distances
    foreach indA $listA indB $listB {
      # calculated distance between 2 atoms
      set dist [vecdist [lindex $allPos $indA] [lindex $allPos $indB]]

      # get information about residue id's
      set residA [lindex $allResid $indA]
      set residB [lindex $allResid $indB]
      # following code can be uncommented for testing purposes
      #set resnameA [lindex $allResname $indA]
      #set resnameB [lindex $allResname $indB]
      #puts "$residA $resnameA $residB $resnameB $dist"

      # results will be stored in [residA,residB][list of distances] array
      lappend contactTable($residA,$residB) $dist
    }
   #puts "yayy distance assignment complete!"





    foreach name [array names contactTable] {
      # assign residue names to residue numbers
      foreach {residA residB} [split $name ,] break
      foreach {resnameA reschainA residA_adj} $mapResidResname($residA) break
      foreach {resnameB reschainB residB_adj} $mapResidResname($residB) break

      # get minimum contact distance for the pair
      foreach {tmp distanceList} [array get contactTable $name] break
      set minDistance [lindex [lsort -real $distanceList] 0]

      puts $fall [format "%-5d %3s %5d %5d %3s - %3s %5d %5d %3s - %f" \
                $i $reschainA $residA_adj $residA $resnameA \
                $reschainB $residB_adj $residB $resnameB $minDistance]
      flush $fall

      # store all contacts for residue pair (whole trajectory)
      lappend contactAB($residA,$residB) $minDistance
      # store all contacts for residueA
      lappend contactA($residA) $minDistance
      # store all contacts for residueA
      lappend contactB($residB) $minDistance
    }
    # delete the contact table - will be created again in the next loop
    if {[info exists contactTable]} {
      unset contactTable
    }
  }
  close $fall
#  puts "contactTable complete"

  # open output files
  set fContAB "${file_name}_contact_AB.dat"
  set fcAB [open $fContAB w]
  set fContA "${file_name}_contact_A.dat"
  set fcA [open $fContA w]
  set fContB "${file_name}_contact_B.dat"
  set fcB [open $fContB w]

  foreach name [array names contactAB] {
    foreach {residA residB} [split $name ,] break
    #foreach {tmp resnameA} [split [array get mapResidResname $residA] ] break
    #foreach {tmp resnameB} [split [array get mapResidResname $residB] ] break

        foreach {resnameA reschainA residA_adj} $mapResidResname($residA) break
    foreach {resnameB reschainB residB_adj} $mapResidResname($residB) break

    set frames [llength $contactAB($name)]
    set percentage [expr 100.0 * $frames / $totframes]
    puts $fcAB [format "%3s %5d %5d %3s - %3s %5d %5d %3s - %6.1f %% (%d frame(s))" \
                                $reschainA $residA_adj $residA $resnameA \
                                $reschainB $residB_adj $residB $resnameB $percentage $frames]
    flush $fcAB
  }
#  puts "contact_AB is good"

  foreach name [array names contactA] {
    #foreach {tmp resnameA} [split [array get mapResidResname $name] ] break
        #foreach {residA residB} [split $name ,] break
        foreach {resnameA reschainA residA_adj}  $mapResidResname($name) break

    set frames [llength $contactA($name)]
    set percentage [expr 100.0 * $frames / $totframes]
    puts $fcA [format "%3s %5d %5d %3s - %6.1f %% (%d contact(s))" \
                                $reschainA $residA_adj $name $resnameA $percentage $frames]
    flush $fcA
  }
# puts "contact_A is good"

  foreach name [array names contactB] {
    #foreach {tmp resnameB} [split [array get mapResidResname $name] ] break
        #foreach {residA residB} [split $name ,] break
        #foreach {resnameB reschainB residB_adj} $mapResidResname($residB) break

    foreach {resnameB reschainB residB_adj} $mapResidResname($name) break

    set frames [llength $contactB($name)]
    set percentage [expr 100.0 * $frames / $totframes]
    puts $fcB [format "%3s %5d %5d %3s - %6.1f %% (%d contact(s))" \
                                $reschainB $residB_adj $name $resnameB $percentage $frames]
    flush $fcB
  }
#  puts "contact_B is good"
  # close output files
  close $fcAB
  close $fcA
  close $fcB

  puts "done"
}

