"""Shared amino-acid symbol tables and related residue constants.

This module is pure data with no third-party or package imports so that any
other module (including low-level I/O and validation helpers) can use the
same canonical tables without creating import cycles or touching the
residue-library data file.
"""

STANDARD_CODES = "ACDEFGHIKLMNPQRSTVWY"
"""The twenty standard proteinogenic amino-acid one-letter L codes."""

STANDARD_LETTERS = frozenset(STANDARD_CODES + STANDARD_CODES.lower())
"""All accepted standard one-letter keys: uppercase L and lowercase D."""

THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
"""Mapping from the twenty standard PDB three-letter residue names to one-letter codes."""

ONE_TO_THREE = {letter: name for name, letter in THREE_TO_ONE.items()}
"""Inverse mapping from standard one-letter L codes to PDB residue names."""

CAP_RESIDUES = ("ACE", "NME")
"""Canonical terminal cap residue names in N-to-C order."""

CAP_RESIDUE_SET = frozenset(CAP_RESIDUES)
"""Set form of :data:`CAP_RESIDUES` for fast membership tests."""

STANDARD_PDB_NAMES = frozenset(THREE_TO_ONE)
"""Set of PDB three-letter names reserved for standard amino acids."""

BACKBONE_ATOM_NAMES = ("N", "CA", "C", "O")
"""Backbone heavy-atom names in canonical build order."""

__all__ = [
    "BACKBONE_ATOM_NAMES",
    "CAP_RESIDUES",
    "CAP_RESIDUE_SET",
    "ONE_TO_THREE",
    "STANDARD_CODES",
    "STANDARD_LETTERS",
    "STANDARD_PDB_NAMES",
    "THREE_TO_ONE",
]
