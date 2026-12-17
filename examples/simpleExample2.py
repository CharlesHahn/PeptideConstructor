"""
A simple example script demonstrating how to build a peptide with PeptideConstructor in a primitive way.

The script generates a peptide of "AKLSDE" in self-defined alpha-helix conformation, and it stores the peptide under the name "simpleExample2.pdb".
"""

import Bio.PDB
from PeptideConstructor import Geometry
from PeptideConstructor import PeptideBuilder


## create a peptide of "AKLSDE", uppercases mean L amino acids

## construct the first amino acid
geo = Geometry.geometry("A")
geo.phi = -60
geo.psi_im1 = -50
structure = PeptideBuilder.initialize_res(geo)

## construct and append the rest, assigning phi/psi_im1 to every residue
for aa in "KLSDE":
    geo = Geometry.geometry(aa)
    geo.phi = -60
    geo.psi_im1 = -50
    PeptideBuilder.add_residue(structure, geo)

## add terminal oxygen (OXT) to the final amino acid
## if "NME" capping has been added, NO OXT should be added.
PeptideBuilder.add_terminal_OXT(structure)

## save peptide structure to simpleExample2.pdb
out = Bio.PDB.PDBIO()
out.set_structure(structure)
out.save("simpleExample2.pdb")
