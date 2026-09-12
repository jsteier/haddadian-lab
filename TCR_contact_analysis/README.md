TCR Contact Analysis

These scripts have been adapted to measure the contacts in CD4 TCR-pMHC systems. I do not claim to have written the original script: fResPair.tcl 

The following scripts are based on the mechanisms of fResPair.tcl to measure various bonds/residue pairs:

  fHeavyResPair.tcl -- designed to measure the nearest heavy atom residue-residue pairs within a specified cutoff
  
  fPolarResPair.tcl -- designed to measure only nitrogen, oxygen, and sulfur residue-residue pairs within a specified cutoff
  
  fhbondResPair.tcl -- measures hydrogen bonds with a specified cutoff distance and angle
  
  fsaltbr.tcl -- measures salt bridge (ions) that occur within a specified cutoff
