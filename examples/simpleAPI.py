"""
A simple example script demonstrating how to build peptide by PCcli.seq2pep.

The script generates a peptide of "AKlsDe" in alpha-helix conformation, and it stores the peptide under the name "simpleAPI.pdb".
"""

import Bio.PDB
from PeptideConstructor.PCcli import seq2pep

## create peptide by seq2pep function

## initialize the sequence
sequence = "AKlsDe"

## seq2pep accepts two optional arguments in addition to the sequence:
##     - cap : 0 for no capping, default
##             1 for capping at both terminals (ACE and NME)
##             2 for adding ACE at the N terminal
##             3 for adding NME at the C terminal
##     - ss  : secondary structure
##             l for linear peptide, default
##             a for alpha helix
##             b for beta sheet
##             la for left hand helix
##             lb for mirror inverted beta sheet
## seq2pep returns two variables:
##     - peptide structure
##     - sequence in list format
structure, seq = seq2pep(sequence, 0, "a")

## if you do not need to assign secondary structure, seq2pep builds a linear
## peptide by default: structure, seq = seq2pep(sequence)

## save structure to pdb file
out = Bio.PDB.PDBIO()
out.set_structure(structure)
out.save("simpleAPI.pdb")
