#!/usr/bin/env python3
"""Build the initial modified-residue library catalog.

The generated catalog lives at ``PeptideConstructor/data/residue_library.json``
and contains:

* 39 parent residue specifications: the 20 standard L-amino acids and the 19
  D-amino acids (all standard letters except ``g``/Gly).
* 20 modification methods.
* 390 product entries (195 L + 195 D), of which 6 are standard-residue aliases
  (deamidation of Asn/Gln and hydroxylation of Ala) and 384 are novel products.

Regeneration
------------
Run from the repository root (no network required)::

    python3 scripts/build_residue_library.py

The script reads standard parent geometry from the existing
``PeptideConstructor`` modules and embeds the derived modification templates.
CCD reference internal coordinates (SEP, TPO, PTR, TYS, ALY, MLY, CSO, MHO,
CIR) were computed once from wwPDB Chemical Component Dictionary ideal
coordinates fetched in memory from
``https://files.rcsb.org/ligands/view/<CCD_ID>.cif`` on 2026-12-18.  Live CIR
connectivity is CA-C3-C4-C5-N6-C7(=O7)-N8, mapping to parent Arg as
C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2; the CIR O7 and N8
internal coordinates use the bonded C5-N6-C7 reference (not the nonbonded
C4-N6 improper).  No raw CCD
files are stored.  Standard parent Leu side-chain CD1/CD2 geometry in
``Geometry.py`` was aligned with the live CCD LEU ideal internal geometry
(CB-CG-CD1/CD2 109.5/109.5008 deg, CA-CB-CG-CD1/CD2 179.9853/-59.9229 deg,
CD1-CG-CD2 ~109.52 deg, N...CD2 ~3.50 A).

Optional live verification of the embedded CCD-derived constants and standard
parent connectivity (requires network access; does not write any extra files)::

    python3 scripts/build_residue_library.py --verify-ccd

This script intentionally does not modify any existing package module, README,
or test file.  It only rewrites ``PeptideConstructor/data/residue_library.json``.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import urllib.request
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from Bio.PDB.vectors import Vector  # noqa: E402

from PeptideConstructor import PeptideBuilder as PB  # noqa: E402
from PeptideConstructor.Geometry import geometry  # noqa: E402


OUTPUT_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
GENERATED_AT = "2026-12-18"
CCD_URL_TEMPLATE = "https://files.rcsb.org/ligands/view/{ccd_id}.cif"
CCD_RETRIEVED = "2026-12-18"

L_KEYS = "ACDEFGHIKLMNPQRSTVWY"
D_KEYS = "acdefhiklmnpqrstvwy"

STANDARD_PDB_NAMES = {
    "A": "ALA",
    "C": "CYS",
    "D": "ASP",
    "E": "GLU",
    "F": "PHE",
    "G": "GLY",
    "H": "HIS",
    "I": "ILE",
    "K": "LYS",
    "L": "LEU",
    "M": "MET",
    "N": "ASN",
    "P": "PRO",
    "Q": "GLN",
    "R": "ARG",
    "S": "SER",
    "T": "THR",
    "V": "VAL",
    "W": "TRP",
    "Y": "TYR",
}

ALLOWED_ELEMENTS = {"C", "N", "O", "P", "S", "F", "CL", "BR", "I"}
BACKBONE_NAMES = ("N", "CA", "C", "O")

# ---------------------------------------------------------------------------
# Parent side-chain build trees.
#
# Each entry is (atom_name, length_attr, angle_attr, dihedral_attr, refs).
# Refs are ordered (refA, refB, refC) for PeptideBuilder.calculateCoordinates:
# the new atom is bonded to refC, angle(refB, refC, new) = angle_attr and
# dihedral(refA, refB, refC, new) = dihedral_attr.  The refs and attribute
# names mirror the existing make* functions in PeptideBuilder.py exactly.
# ---------------------------------------------------------------------------
TREES: Dict[str, List[Tuple[str, str, str, str, Tuple[str, str, str]]]] = {
    "G": [],
    "A": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
    ],
    "S": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("OG", "CB_OG_length", "CA_CB_OG_angle", "N_CA_CB_OG_diangle", ("N", "CA", "CB")),
    ],
    "C": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("SG", "CB_SG_length", "CA_CB_SG_angle", "N_CA_CB_SG_diangle", ("N", "CA", "CB")),
    ],
    "V": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG1", "CB_CG1_length", "CA_CB_CG1_angle", "N_CA_CB_CG1_diangle", ("N", "CA", "CB")),
        ("CG2", "CB_CG2_length", "CA_CB_CG2_angle", "N_CA_CB_CG2_diangle", ("N", "CA", "CB")),
    ],
    "I": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG1", "CB_CG1_length", "CA_CB_CG1_angle", "N_CA_CB_CG1_diangle", ("N", "CA", "CB")),
        ("CG2", "CB_CG2_length", "CA_CB_CG2_angle", "N_CA_CB_CG2_diangle", ("N", "CA", "CB")),
        ("CD1", "CG1_CD1_length", "CB_CG1_CD1_angle", "CA_CB_CG1_CD1_diangle", ("CA", "CB", "CG1")),
    ],
    "L": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD1", "CG_CD1_length", "CB_CG_CD1_angle", "CA_CB_CG_CD1_diangle", ("CA", "CB", "CG")),
        ("CD2", "CG_CD2_length", "CB_CG_CD2_angle", "CA_CB_CG_CD2_diangle", ("CA", "CB", "CG")),
    ],
    "T": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("OG1", "CB_OG1_length", "CA_CB_OG1_angle", "N_CA_CB_OG1_diangle", ("N", "CA", "CB")),
        ("CG2", "CB_CG2_length", "CA_CB_CG2_angle", "N_CA_CB_CG2_diangle", ("N", "CA", "CB")),
    ],
    "R": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD", "CG_CD_length", "CB_CG_CD_angle", "CA_CB_CG_CD_diangle", ("CA", "CB", "CG")),
        ("NE", "CD_NE_length", "CG_CD_NE_angle", "CB_CG_CD_NE_diangle", ("CB", "CG", "CD")),
        ("CZ", "NE_CZ_length", "CD_NE_CZ_angle", "CG_CD_NE_CZ_diangle", ("CG", "CD", "NE")),
        ("NH1", "CZ_NH1_length", "NE_CZ_NH1_angle", "CD_NE_CZ_NH1_diangle", ("CD", "NE", "CZ")),
        ("NH2", "CZ_NH2_length", "NE_CZ_NH2_angle", "CD_NE_CZ_NH2_diangle", ("CD", "NE", "CZ")),
    ],
    "K": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD", "CG_CD_length", "CB_CG_CD_angle", "CA_CB_CG_CD_diangle", ("CA", "CB", "CG")),
        ("CE", "CD_CE_length", "CG_CD_CE_angle", "CB_CG_CD_CE_diangle", ("CB", "CG", "CD")),
        ("NZ", "CE_NZ_length", "CD_CE_NZ_angle", "CG_CD_CE_NZ_diangle", ("CG", "CD", "CE")),
    ],
    "D": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("OD1", "CG_OD1_length", "CB_CG_OD1_angle", "CA_CB_CG_OD1_diangle", ("CA", "CB", "CG")),
        ("OD2", "CG_OD2_length", "CB_CG_OD2_angle", "CA_CB_CG_OD2_diangle", ("CA", "CB", "CG")),
    ],
    "N": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("OD1", "CG_OD1_length", "CB_CG_OD1_angle", "CA_CB_CG_OD1_diangle", ("CA", "CB", "CG")),
        ("ND2", "CG_ND2_length", "CB_CG_ND2_angle", "CA_CB_CG_ND2_diangle", ("CA", "CB", "CG")),
    ],
    "E": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD", "CG_CD_length", "CB_CG_CD_angle", "CA_CB_CG_CD_diangle", ("CA", "CB", "CG")),
        ("OE1", "CD_OE1_length", "CG_CD_OE1_angle", "CB_CG_CD_OE1_diangle", ("CB", "CG", "CD")),
        ("OE2", "CD_OE2_length", "CG_CD_OE2_angle", "CB_CG_CD_OE2_diangle", ("CB", "CG", "CD")),
    ],
    "Q": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD", "CG_CD_length", "CB_CG_CD_angle", "CA_CB_CG_CD_diangle", ("CA", "CB", "CG")),
        ("OE1", "CD_OE1_length", "CG_CD_OE1_angle", "CB_CG_CD_OE1_diangle", ("CB", "CG", "CD")),
        ("NE2", "CD_NE2_length", "CG_CD_NE2_angle", "CB_CG_CD_NE2_diangle", ("CB", "CG", "CD")),
    ],
    "M": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("SD", "CG_SD_length", "CB_CG_SD_angle", "CA_CB_CG_SD_diangle", ("CA", "CB", "CG")),
        ("CE", "SD_CE_length", "CG_SD_CE_angle", "CB_CG_SD_CE_diangle", ("CB", "CG", "SD")),
    ],
    "H": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("ND1", "CG_ND1_length", "CB_CG_ND1_angle", "CA_CB_CG_ND1_diangle", ("CA", "CB", "CG")),
        ("CD2", "CG_CD2_length", "CB_CG_CD2_angle", "CA_CB_CG_CD2_diangle", ("CA", "CB", "CG")),
        ("CE1", "ND1_CE1_length", "CG_ND1_CE1_angle", "CB_CG_ND1_CE1_diangle", ("CB", "CG", "ND1")),
        ("NE2", "CD2_NE2_length", "CG_CD2_NE2_angle", "CB_CG_CD2_NE2_diangle", ("CB", "CG", "CD2")),
    ],
    "P": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD", "CG_CD_length", "CB_CG_CD_angle", "CA_CB_CG_CD_diangle", ("CA", "CB", "CG")),
    ],
    "F": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD1", "CG_CD1_length", "CB_CG_CD1_angle", "CA_CB_CG_CD1_diangle", ("CA", "CB", "CG")),
        ("CE1", "CD1_CE1_length", "CG_CD1_CE1_angle", "CB_CG_CD1_CE1_diangle", ("CB", "CG", "CD1")),
        ("CD2", "CG_CD2_length", "CB_CG_CD2_angle", "CA_CB_CG_CD2_diangle", ("CA", "CB", "CG")),
        ("CE2", "CD2_CE2_length", "CG_CD2_CE2_angle", "CB_CG_CD2_CE2_diangle", ("CB", "CG", "CD2")),
        ("CZ", "CE1_CZ_length", "CD1_CE1_CZ_angle", "CG_CD1_CE1_CZ_diangle", ("CG", "CD1", "CE1")),
    ],
    "Y": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD1", "CG_CD1_length", "CB_CG_CD1_angle", "CA_CB_CG_CD1_diangle", ("CA", "CB", "CG")),
        ("CE1", "CD1_CE1_length", "CG_CD1_CE1_angle", "CB_CG_CD1_CE1_diangle", ("CB", "CG", "CD1")),
        ("CD2", "CG_CD2_length", "CB_CG_CD2_angle", "CA_CB_CG_CD2_diangle", ("CA", "CB", "CG")),
        ("CE2", "CD2_CE2_length", "CG_CD2_CE2_angle", "CB_CG_CD2_CE2_diangle", ("CB", "CG", "CD2")),
        ("CZ", "CE1_CZ_length", "CD1_CE1_CZ_angle", "CG_CD1_CE1_CZ_diangle", ("CG", "CD1", "CE1")),
        ("OH", "CZ_OH_length", "CE1_CZ_OH_angle", "CD1_CE1_CZ_OH_diangle", ("CD1", "CE1", "CZ")),
    ],
    "W": [
        ("CB", "CA_CB_length", "C_CA_CB_angle", "N_C_CA_CB_diangle", ("N", "C", "CA")),
        ("CG", "CB_CG_length", "CA_CB_CG_angle", "N_CA_CB_CG_diangle", ("N", "CA", "CB")),
        ("CD1", "CG_CD1_length", "CB_CG_CD1_angle", "CA_CB_CG_CD1_diangle", ("CA", "CB", "CG")),
        ("CD2", "CG_CD2_length", "CB_CG_CD2_angle", "CA_CB_CG_CD2_diangle", ("CA", "CB", "CG")),
        ("NE1", "CD1_NE1_length", "CG_CD1_NE1_angle", "CB_CG_CD1_NE1_diangle", ("CB", "CG", "CD1")),
        ("CE2", "CD2_CE2_length", "CG_CD2_CE2_angle", "CB_CG_CD2_CE2_diangle", ("CB", "CG", "CD2")),
        ("CE3", "CD2_CE3_length", "CG_CD2_CE3_angle", "CB_CG_CD2_CE3_diangle", ("CB", "CG", "CD2")),
        ("CZ2", "CE2_CZ2_length", "CD2_CE2_CZ2_angle", "CG_CD2_CE2_CZ2_diangle", ("CG", "CD2", "CE2")),
        ("CZ3", "CE3_CZ3_length", "CD2_CE3_CZ3_angle", "CG_CD2_CE3_CZ3_diangle", ("CG", "CD2", "CE3")),
        ("CH2", "CZ2_CH2_length", "CE2_CZ2_CH2_angle", "CD2_CE2_CZ2_CH2_diangle", ("CD2", "CE2", "CZ2")),
    ],
}

# ---------------------------------------------------------------------------
# Modification matrix: L parent key -> parent heavy atom site.
# D products mirror these parents (lower-case keys); G has no products.
# ---------------------------------------------------------------------------
METHOD_SITES_L: Dict[str, Dict[str, str]] = {
    "methylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "D": "OD2", "E": "OE2",
        "K": "NZ", "R": "NH1", "H": "ND1", "W": "NE1",
        "N": "ND2", "Q": "NE2", "C": "SG", "M": "SD",
    },
    "ethylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "D": "OD2", "E": "OE2",
        "K": "NZ", "R": "NH1", "H": "ND1", "W": "NE1",
        "N": "ND2", "Q": "NE2", "C": "SG", "M": "SD",
    },
    "formylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "acetylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "carboxymethylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "carbamoylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "phosphorylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "H": "ND1",
        "D": "OD2", "E": "OE2", "C": "SG",
    },
    "sulfation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "D": "OD2", "E": "OE2",
    },
    "malonylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "H": "ND1",
        "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "benzylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "H": "ND1",
        "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "hydroxylation": {
        "F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1",
        "P": "CG", "T": "CG2",
        "A": "CB", "R": "CB", "N": "CB", "D": "CB", "Q": "CB",
        "E": "CB", "I": "CB", "L": "CB", "K": "CB", "M": "CB", "V": "CB",
    },
    "fluorination": {
        "F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1",
        "P": "CG", "T": "CG2",
        "A": "CB", "R": "CB", "N": "CB", "D": "CB", "Q": "CB",
        "E": "CB", "I": "CB", "L": "CB", "K": "CB", "M": "CB", "V": "CB",
    },
    "chlorination": {
        "F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1",
        "P": "CG", "T": "CG2",
        "A": "CB", "R": "CB", "N": "CB", "D": "CB", "Q": "CB",
        "E": "CB", "I": "CB", "L": "CB", "K": "CB", "M": "CB", "V": "CB",
    },
    "bromination": {
        "F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1",
        "P": "CG", "T": "CG2",
        "A": "CB", "R": "CB", "N": "CB", "D": "CB", "Q": "CB",
        "E": "CB", "I": "CB", "L": "CB", "K": "CB", "M": "CB", "V": "CB",
    },
    "iodination": {
        "F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1",
        "P": "CG", "T": "CG2",
        "A": "CB", "R": "CB", "N": "CB", "D": "CB", "Q": "CB",
        "E": "CB", "I": "CB", "L": "CB", "K": "CB", "M": "CB", "V": "CB",
    },
    "nitration": {"F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1"},
    "deamidation": {"N": "ND2", "Q": "NE2"},
    "citrullination": {"R": "NH1"},
    "oxidation": {"C": "SG", "M": "SD"},
    "sulfhydration": {"C": "SG"},
}

METHODS_ORDER = [
    "methylation",
    "ethylation",
    "formylation",
    "acetylation",
    "carboxymethylation",
    "carbamoylation",
    "phosphorylation",
    "sulfation",
    "malonylation",
    "benzylation",
    "hydroxylation",
    "fluorination",
    "chlorination",
    "bromination",
    "iodination",
    "nitration",
    "deamidation",
    "citrullination",
    "oxidation",
    "sulfhydration",
]

EXPECTED_METHOD_COUNTS_L = {
    "methylation": 13,
    "ethylation": 13,
    "formylation": 10,
    "acetylation": 10,
    "carboxymethylation": 10,
    "carbamoylation": 10,
    "phosphorylation": 8,
    "sulfation": 8,
    "malonylation": 9,
    "benzylation": 9,
    "hydroxylation": 17,
    "fluorination": 17,
    "chlorination": 17,
    "bromination": 17,
    "iodination": 17,
    "nitration": 4,
    "deamidation": 2,
    "citrullination": 1,
    "oxidation": 2,
    "sulfhydration": 1,
}

# Six standard-residue aliases: product key -> (equivalent standard key, PDB name)
ALIASES: Dict[str, Tuple[str, str]] = {
    "N:deamidation": ("D", "ASP"),
    "n:deamidation": ("d", "ASP"),
    "Q:deamidation": ("E", "GLU"),
    "q:deamidation": ("e", "GLU"),
    "A:hydroxylation": ("S", "SER"),
    "a:hydroxylation": ("s", "SER"),
}

# Heteroatom anchor geometry.
# refs = (refA, refB, anchor_atom) with refB bonded to anchor and refA bonded
# to refB, so a new atom attached to anchor uses refs directly and the
# dihedral is refA-refB-anchor-new.
SITE_INFO: Dict[Tuple[str, str], Dict[str, Any]] = {
    ("S", "OG"): {"refs": ("CA", "CB", "OG"), "type": "O_hydroxyl"},
    ("T", "OG1"): {"refs": ("CA", "CB", "OG1"), "type": "O_hydroxyl"},
    ("Y", "OH"): {"refs": ("CE1", "CZ", "OH"), "type": "O_phenol"},
    ("D", "OD2"): {"refs": ("CB", "CG", "OD2"), "type": "O_carboxyl"},
    ("E", "OE2"): {"refs": ("CG", "CD", "OE2"), "type": "O_carboxyl"},
    ("K", "NZ"): {"refs": ("CD", "CE", "NZ"), "type": "N_amine"},
    ("R", "NH1"): {"refs": ("NE", "CZ", "NH1"), "type": "N_guanidino"},
    ("H", "ND1"): {"refs": ("CB", "CG", "ND1"), "type": "N_imidazole"},
    ("W", "NE1"): {"refs": ("CG", "CD1", "NE1"), "type": "N_indole"},
    ("N", "ND2"): {"refs": ("CB", "CG", "ND2"), "type": "N_amide"},
    ("Q", "NE2"): {"refs": ("CG", "CD", "NE2"), "type": "N_amide"},
    ("C", "SG"): {"refs": ("CA", "CB", "SG"), "type": "S_thiol"},
    ("M", "SD"): {"refs": ("CB", "CG", "SD"), "type": "S_thioether"},
}

ANCHOR_ELEMENT_BY_TYPE = {
    "O_hydroxyl": "O",
    "O_phenol": "O",
    "O_carboxyl": "O",
    "N_amine": "N",
    "N_guanidino": "N",
    "N_imidazole": "N",
    "N_indole": "N",
    "N_amide": "N",
    "S_thiol": "S",
    "S_thioether": "S",
}

DEFAULT_ANCHOR_ANGLES = {
    "O_hydroxyl": 112.0,
    "O_phenol": 118.0,
    "O_carboxyl": 117.0,
    "N_amine": 112.0,
    "N_guanidino": 120.0,
    "N_amide": 120.0,
    "S_thiol": 100.0,
    "S_thioether": 100.6,
}

RING_N_NEIGHBORS = {
    ("H", "ND1"): ("CG", "CE1"),
    ("W", "NE1"): ("CD1", "CE2"),
}

# Met SD in MetGeo has CB-CG-SD-CE = 70.1 deg (L).  A substituent on SD is
# placed 120 deg away from CE about the CG-SD axis so it does not clash with
# the parent CE atom: 70.1 - 120 = -49.9 deg.
MET_SD_SUBSTITUENT_DIHEDRAL = -49.9

# C-H substitution sites: refs are (refA, refB, site_carbon).
CH_SITES: Dict[Tuple[str, str], Dict[str, Any]] = {
    ("F", "CE1"): {"neighbors": ("CD1", "CZ"), "refs": ("CG", "CD1", "CE1"), "class": "aromatic"},
    ("Y", "CE1"): {"neighbors": ("CD1", "CZ"), "refs": ("CG", "CD1", "CE1"), "class": "aromatic"},
    ("W", "CZ2"): {"neighbors": ("CE2", "CH2"), "refs": ("CD2", "CE2", "CZ2"), "class": "aromatic"},
    ("H", "CE1"): {"neighbors": ("ND1", "NE2"), "refs": ("CG", "ND1", "CE1"), "class": "aromatic"},
    ("P", "CG"): {"neighbors": ("CB", "CD"), "refs": ("CA", "CB", "CG"), "class": "ch2"},
    ("T", "CG2"): {"neighbors": ("CB",), "refs": ("CA", "CB", "CG2"), "class": "methyl"},
    ("A", "CB"): {"neighbors": ("CA",), "refs": ("C", "CA", "CB"), "class": "methyl"},
    ("R", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("N", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("D", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("Q", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("E", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("I", "CB"): {"neighbors": ("CA", "CG1", "CG2"), "refs": ("N", "CA", "CB"), "class": "ch"},
    ("L", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("K", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("M", "CB"): {"neighbors": ("CA", "CG"), "refs": ("C", "CA", "CB"), "class": "ch2"},
    ("V", "CB"): {"neighbors": ("CA", "CG1", "CG2"), "refs": ("N", "CA", "CB"), "class": "ch"},
}

CH_SUBSTITUENTS = {
    "hydroxylation": {"name": "O1", "element": "O", "aromatic": 1.36, "aliphatic": 1.42},
    "fluorination": {"name": "F1", "element": "F", "aromatic": 1.35, "aliphatic": 1.39},
    "chlorination": {"name": "CL1", "element": "CL", "aromatic": 1.73, "aliphatic": 1.77},
    "bromination": {"name": "BR1", "element": "BR", "aromatic": 1.88, "aliphatic": 1.94},
    "iodination": {"name": "I1", "element": "I", "aromatic": 2.08, "aliphatic": 2.14},
}

# CCD-derived reference constants embedded from ideal coordinates fetched on
# 2026-12-18 from https://files.rcsb.org/ligands/view/<ID>.cif.
# Each entry records the CCD atom names and the local internal coordinates
# (length A, angle deg, dihedral deg) computed with the same reference
# ordering used for the product AtomSpec.
CCD_REFERENCE_VALUES: Dict[str, Dict[str, Any]] = {
    "SEP": {
        "url": "https://files.rcsb.org/ligands/view/SEP.cif",
        "atoms": {
            "P": ("CA", "CB", "OG", "P", 1.609, 106.837, -179.978),
            "O1P": ("CB", "OG", "P", "O1P", 1.480, 109.458, 60.022),
            "O2P": ("CB", "OG", "P", "O2P", 1.610, 109.526, -179.941),
            "O3P": ("CB", "OG", "P", "O3P", 1.609, 109.473, -59.907),
        },
    },
    "TPO": {
        "url": "https://files.rcsb.org/ligands/view/TPO.cif",
        "atoms": {
            "P": ("CA", "CB", "OG1", "P", 1.609, 106.791, 119.968),
            "O1P": ("CB", "OG1", "P", "O1P", 1.480, 109.496, 60.011),
            "O2P": ("CB", "OG1", "P", "O2P", 1.610, 109.463, 179.955),
            "O3P": ("CB", "OG1", "P", "O3P", 1.610, 109.475, -60.022),
        },
    },
    "PTR": {
        "url": "https://files.rcsb.org/ligands/view/PTR.cif",
        "atoms": {
            "P": ("CE1", "CZ", "OH", "P", 1.609, 106.842, 89.929),
            "O1P": ("CZ", "OH", "P", "O1P", 1.481, 109.392, 60.017),
            "O2P": ("CZ", "OH", "P", "O2P", 1.610, 109.538, 179.948),
            "O3P": ("CZ", "OH", "P", "O3P", 1.608, 109.511, -59.919),
        },
    },
    "TYS": {
        "url": "https://files.rcsb.org/ligands/view/TYS.cif",
        "atoms": {
            "S": ("CE1", "CZ", "OH", "S", 1.522, 114.033, 89.945),
            "O1": ("CZ", "OH", "S", "O1", 1.421, 106.406, -171.465),
            "O2": ("CZ", "OH", "S", "O2", 1.421, 106.378, -38.482),
            "O3": ("CZ", "OH", "S", "O3", 1.522, 107.190, 75.042),
        },
    },
    "ALY": {
        "url": "https://files.rcsb.org/ligands/view/ALY.cif",
        "atoms": {
            "CH": ("CD", "CE", "NZ", "CH", 1.347, 120.038, 179.951),
            "OH": ("CE", "NZ", "CH", "OH", 1.211, 120.015, 0.038),
            "CH3": ("CE", "NZ", "CH", "CH3", 1.507, 119.951, 179.976),
        },
    },
    "MLY": {
        "url": "https://files.rcsb.org/ligands/view/MLY.cif",
        "atoms": {
            "CH1": ("CD", "CE", "NZ", "CH1", 1.469, 106.761, 179.960),
        },
    },
    "CSO": {
        "url": "https://files.rcsb.org/ligands/view/CSO.cif",
        "atoms": {
            "OD": ("CA", "CB", "SG", "OD", 1.522, 103.020, 74.954),
        },
    },
    "MHO": {
        "url": "https://files.rcsb.org/ligands/view/MHO.cif",
        "atoms": {
            "OD1": ("CB", "CG", "SD", "OD1", 1.421, 109.489, 63.617),
            "CE": ("CB", "CG", "SD", "CE", 1.813, 102.982, -179.981),
        },
        "adaptation": (
            "MHO ideal coordinates have CB-CG-SD-CE = -179.981 deg, whereas the "
            "existing MetGeo builder places CE at CB-CG-SD-CE = 70.1 deg (L). "
            "The Met sulfoxide product reuses MHO S=O length 1.421 A and "
            "CG-SD-O angle 109.489 deg but places O 120 deg from the parent CE "
            "about CG-SD: dihedral CB-CG-SD-O = wrapped(70.1 - 120) = -49.9 deg."
        ),
    },
    "CIR": {
        "url": "https://files.rcsb.org/ligands/view/CIR.cif",
        # Live CIR connectivity is CA-C3-C4-C5-N6-C7(=O7)-N8.  Mapping to
        # parent Arg: C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2.
        # O7/N8 internal coordinates use the bonded C5-N6-C7 reference
        # (the nonbonded C4-N6 improper dihedral is not used).
        "atom_mapping": {
            "C3": "CB",
            "C4": "CG",
            "C5": "CD",
            "N6": "NE",
            "C7": "CZ",
            "O7": "O1",
            "N8": "NH2",
        },
        "atoms": {
            "O7": ("C5", "N6", "C7", "O7", 1.215, 119.988, 0.009),
            "N8": ("C5", "N6", "C7", "N8", 1.347, 119.959, -179.990),
        },
    },
}

CCD_REFERENCE_COMPONENTS = ["SEP", "TPO", "PTR", "TYS", "ALY", "MLY", "CSO", "MHO", "CIR"]
PARENT_CCD_COMPONENTS = [STANDARD_PDB_NAMES[k] for k in L_KEYS]

# ---------------------------------------------------------------------------
# Product-localized template geometry / torsion choices.
#
# These adjustments affect only template product specs (never the standard
# parent entries or CCD-reference products) and keep local bond lengths,
# angles and planarity chemically standard.
# ---------------------------------------------------------------------------
# Asp/Glu O-linked methylation/ethylation/phosphorylation/sulfation: after
# substituting OD2/OE2, the carboxyl group becomes ester/anhydride-like.
# The unsubstituted oxygen is carbonyl-like (1.23 A) and the substituted
# oxygen is a C-O single bond (1.35 A); angles 125 + 112 + 123 = 360 deg
# keep the carboxyl group planar (dihedrals unchanged from the parent).
CARBOXYL_O_LINKED_OVERRIDES: Dict[str, Dict[str, Tuple[float, float]]] = {
    "D": {"OD1": (1.23, 125.0), "OD2": (1.35, 112.0)},
    "E": {"OE1": (1.23, 125.0), "OE2": (1.35, 112.0)},
}
CARBOXYL_O_LINKED_METHODS = {"methylation", "ethylation", "phosphorylation", "sulfation"}
# Asp/Glu sulfate anchor torsion (CB-CG-OD2-S1 / CG-CD-OE2-S1); TYS-derived
# relative O/S geometry is retained, and -90 deg avoids O2...OD1/OE1.
CARBOXYL_SULFATE_ANCHOR_DIHEDRAL = -90.0

# Malonyl terminal carboxyl torsion about C2-C3 (O2/O3 dihedrals relative to
# C1-C2-C3): 90/-90 deg moves O2/O3 away from O1 while keeping the terminal
# carboxyl planar (C2-C3-O 120 deg, C3-O2/O3 1.25 A).
MALONYL_TERMINAL_O_DIHEDRALS = (90.0, -90.0)

# Carboxymethyl terminal carboxyl torsion about C1-C2 (O1/O2 dihedrals
# relative to anchor-C1-C2): 90/-90 deg keeps the carboxyl planar while
# avoiding anchor...O1 close contacts, analogous to the malonyl rotation.
CARBOXYMETHYL_O_DIHEDRALS = (90.0, -90.0)

# Ser/Thr O-acyl (formyl/acetyl/carbamoyl/malonyl) ester-like anchor:
# a standard ester C-O-C angle of 118 deg (wider than the 112 deg ether
# default) with the planar s-trans O1/C2(N1) dihedrals 180/0 deg avoids
# CB...O1 and Thr CG2...O1 close contacts while keeping the acyl group planar.
SER_THR_ACYL_ANCHOR_ANGLE = 118.0
SER_THR_ACYL_O1_DIHEDRAL = 180.0

# Phenolic Tyr acyl/malonyl anchor torsion (CE1-CZ-OH-C1): 90 deg twists the
# ester carbonyl out of the phenyl plane to avoid ortho ring contacts; the
# aryl C-O-C angle is 121 deg (instead of the 118 deg phenol default) and O1
# is flipped to 180 deg (C2/N1 to its opposite side) for the same reason.
TYR_ACYL_ANCHOR_DIHEDRAL = 90.0
TYR_ACYL_ANCHOR_ANGLE = 121.0
TYR_ACYL_O1_DIHEDRAL = 180.0

# His ND1 / Trp NE1 benzyl and carboxymethyl C1-C2 torsion: 120 deg instead
# of 180 deg avoids close contact with the imidazole/indole ring.
RING_N_C1_C2_DIHEDRAL = 120.0

# His ND1 / Trp NE1 N-acyl (pyrrole-like aromatic N) products: twist the acyl
# group 90 deg about the N-C1 bond so O1 and its opposite substituent occupy
# 90/-90 deg instead of 0/180 deg.  This keeps the local acyl group planar and
# avoids CB/CG/ring close contacts.
RING_N_ACYL_O1_DIHEDRAL = 90.0

# Asn/Gln N-acyl (imide) anchor C-N-C angle and carbonyl orientation.  Imide
# N-C-N angles are wider than 120 deg; 130 deg with O1 at 180 deg (C2/N1 at
# 0 deg) keeps the imide planar and avoids OD1/OE1...O1/C2/N1 close contacts.
IMIDE_ACYL_ANCHOR_ANGLE = 130.0
IMIDE_ACYL_O1_DIHEDRAL = 180.0

# Arg N-acylguanidine anchor CZ-NH1-C1 angle and carbonyl orientation: 132 deg
# keeps the guanidinium/acyl planes while avoiding O1/C2/N1...NH2 contacts.
ACYLGUANIDINE_ANCHOR_ANGLE = 132.0
ACYLGUANIDINE_O1_DIHEDRAL = 180.0

# Arg NH1 sulfation: rotate the TYS-derived sulfate about the NH1-S1 bond by
# +105 deg (O1/O2/O3 dihedrals relative to CZ-NH1-S1) to avoid the
# NH2...O2 close contact while retaining TYS S-O lengths and angles.
ARG_SULFATE_O_ROTATION_DEG = 105.0

# Lys NZ template formyl/carbamoyl/malonyl: use standard planar amide-like
# C-N-C angle 120 deg and O1 anti to CE (180 deg; C2/N1 at 0 deg) to avoid
# O1/C2/N1...CE close contacts.  CCD-based K acetylation/methylation keep
# their ALY/MLY local constants.
LYS_TEMPLATE_ACYL_ANCHOR_ANGLE = 120.0
LYS_TEMPLATE_ACYL_O1_DIHEDRAL = 180.0

# C-H substitution at CH2 sites: the more negative tetrahedral missing-H
# candidate is selected by default; for Asp/Asn/Glu CB the alternate (more
# positive) candidate is selected because it reduces the worst short
# parent-substituent contact (the default epimer's closest parent contact is
# OD2 in Asp, ND2 in Asn and OE1 in Glu).
CH2_ALTERNATE_EPIMER_SITES = {("D", "CB"), ("N", "CB"), ("E", "CB")}

# Met sulfonium (methylation/ethylation): C-S-C angles 100.61 (parent
# CG-SD-CE), 104.0 (CG-SD-C1) and 106.36 (CE-SD-C1) deg instead of 116.69 deg
# for CE-SD-C1.  Met oxidation keeps MET_SD_SUBSTITUENT_DIHEDRAL (-49.9).
MET_SD_SULFONIUM_ANGLE = 104.0
MET_SD_SULFONIUM_DIHEDRAL = -39.9

# Tyr CE1 nitration: keep the nitro group locally planar (C-N 1.47, N-O 1.22,
# C-N-O 118, O-N-O 124 deg) but twist its plane 45 deg about CE1-N1 out of
# the phenyl plane to avoid the ortho-OH O1...OH close contact.
TYR_NITRO_TWIST_DEG = 45.0


# ---------------------------------------------------------------------------
# Small numeric / geometry helpers
# ---------------------------------------------------------------------------
def _round_clean(value: float, ndigits: int = 6) -> float:
    value = float(value)
    if abs(value) < 5e-7:
        return 0.0
    return round(value, ndigits)


def wrap_dihedral(deg: float) -> float:
    """Return a dihedral value in [-180, 180)."""
    x = (float(deg) + 180.0) % 360.0 - 180.0
    if abs(x) < 5e-7:
        return 0.0
    return float(x)


def _vec(coord: Sequence[float]) -> Vector:
    return Vector(float(coord[0]), float(coord[1]), float(coord[2]))


def _unit(vec: Sequence[float]) -> np.ndarray:
    arr = np.asarray(vec, dtype=float)
    norm = float(np.linalg.norm(arr))
    if norm < 1e-12:
        raise ValueError("Cannot normalize a near-zero vector")
    return arr / norm


def angle_deg(a: Sequence[float], b: Sequence[float], c: Sequence[float]) -> float:
    u = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    v = np.asarray(c, dtype=float) - np.asarray(b, dtype=float)
    denom = float(np.linalg.norm(u) * np.linalg.norm(v))
    if denom < 1e-12:
        raise ValueError("Cannot compute angle for coincident or zero vectors")
    return math.degrees(math.acos(float(np.clip(np.dot(u, v) / denom, -1.0, 1.0))))


def dihedral_deg(
    a: Sequence[float], b: Sequence[float], c: Sequence[float], d: Sequence[float]
) -> float:
    pa = np.asarray(a, dtype=float)
    pb = np.asarray(b, dtype=float)
    pc = np.asarray(c, dtype=float)
    pd = np.asarray(d, dtype=float)
    b0 = pa - pb
    b1 = pc - pb
    b2 = pd - pc
    norm_b1 = float(np.linalg.norm(b1))
    if norm_b1 < 1e-12:
        raise ValueError("Cannot compute dihedral for coincident reference atoms")
    axis = b1 / norm_b1
    v = b0 - float(np.dot(b0, axis)) * axis
    w = b2 - float(np.dot(b2, axis)) * axis
    if float(np.linalg.norm(v) * np.linalg.norm(w)) < 1e-12:
        raise ValueError("Cannot compute dihedral for collinear atoms")
    return math.degrees(math.atan2(float(np.dot(np.cross(axis, v), w)), float(np.dot(v, w))))


def _parent_element(name: str) -> str:
    prefix = name[0]
    if prefix in {"C", "N", "O", "S"}:
        return prefix
    raise ValueError(f"Unexpected parent sidechain atom name: {name}")


def make_atom_spec(
    name: str,
    element: str,
    refs: Sequence[str],
    length: float,
    angle: float,
    dihedral: float,
) -> Dict[str, Any]:
    if not (1 <= len(name) <= 4):
        raise ValueError(f"Atom name must be 1-4 characters: {name!r}")
    if name in BACKBONE_NAMES:
        raise ValueError(f"Atom name collides with backbone name: {name!r}")
    elem = element.upper()
    if elem not in ALLOWED_ELEMENTS:
        raise ValueError(f"Unsupported element: {element!r}")
    if len(refs) != 3:
        raise ValueError(f"AtomSpec requires exactly 3 refs: {name} {refs}")
    length = _round_clean(length)
    angle = _round_clean(angle)
    dihedral = _round_clean(wrap_dihedral(dihedral))
    if not (0.9 <= length <= 2.6):
        raise ValueError(f"Bond length out of range for {name}: {length}")
    if not (60.0 <= angle <= 180.0):
        raise ValueError(f"Bond angle out of range for {name}: {angle}")
    if not (-180.0 <= dihedral <= 180.0):
        raise ValueError(f"Dihedral out of range for {name}: {dihedral}")
    return {
        "name": name,
        "element": elem,
        "refs": list(refs),
        "length": length,
        "angle": angle,
        "dihedral": dihedral,
    }


def mirror_atom_spec(spec: Dict[str, Any]) -> Dict[str, Any]:
    return make_atom_spec(
        spec["name"],
        spec["element"],
        spec["refs"],
        spec["length"],
        spec["angle"],
        -float(spec["dihedral"]),
    )


def tetrahedral_missing_directions(
    site: Sequence[float], neighbor1: Sequence[float], neighbor2: Sequence[float]
) -> Tuple[np.ndarray, np.ndarray]:
    """Two tetrahedral directions making 109.4712 deg with both neighbours."""
    p = np.asarray(site, dtype=float)
    u1 = _unit(np.asarray(neighbor1, dtype=float) - p)
    u2 = _unit(np.asarray(neighbor2, dtype=float) - p)
    cos_half = float(np.linalg.norm(u1 + u2) / 2.0)
    if cos_half < 1e-6:
        raise ValueError("Neighbours are nearly collinear; cannot compute tetrahedral directions")
    bisector = (u1 + u2) / (2.0 * cos_half)
    a = (-1.0 / 3.0) / cos_half
    a = max(-1.0, min(1.0, a))
    c = math.sqrt(max(0.0, 1.0 - a * a))
    normal = np.cross(u1, u2)
    n_norm = float(np.linalg.norm(normal))
    if n_norm < 1e-9:
        raise ValueError("Degenerate neighbour geometry for tetrahedral directions")
    normal = normal / n_norm
    d1 = a * bisector + c * normal
    d2 = a * bisector - c * normal
    return _unit(d1), _unit(d2)


class _CoordAtom:
    """Minimal Atom-like wrapper accepted by PeptideBuilder.calculateCoordinates."""

    def __init__(self, coord: Sequence[float]) -> None:
        self.coord = np.asarray(coord, dtype=float)

    def get_vector(self) -> Vector:
        return _vec(self.coord)


def backbone_coords(letter: str) -> Dict[str, np.ndarray]:
    structure = PB.initialize_res(letter)
    residue = list(list(structure[0])[0])[0]
    coords: Dict[str, np.ndarray] = {}
    for atom in residue:
        if atom.get_name() in BACKBONE_NAMES:
            coords[atom.get_name()] = atom.get_coord().copy()
    for name in BACKBONE_NAMES:
        if name not in coords:
            raise ValueError(f"Missing backbone atom {name} in initialize_res({letter!r})")
    return coords


def all_builder_coords(letter: str) -> Dict[str, np.ndarray]:
    structure = PB.initialize_res(letter)
    residue = list(list(structure[0])[0])[0]
    return {atom.get_name(): atom.get_coord().copy() for atom in residue}


def build_sidechain_coords(letter: str, specs: Sequence[Dict[str, Any]]) -> Dict[str, np.ndarray]:
    coords = backbone_coords(letter)
    atoms = {name: _CoordAtom(coord) for name, coord in coords.items()}
    for spec in specs:
        refs = spec["refs"]
        for ref in refs:
            if ref not in atoms:
                raise ValueError(
                    f"Invalid ref {ref!r} for atom {spec['name']} in residue {letter!r}"
                )
        new = PB.calculateCoordinates(
            atoms[refs[0]],
            atoms[refs[1]],
            atoms[refs[2]],
            spec["length"],
            spec["angle"],
            spec["dihedral"],
        )
        new = np.asarray(new, dtype=float)
        coords[spec["name"]] = new
        atoms[spec["name"]] = _CoordAtom(new)
    return coords


# ---------------------------------------------------------------------------
# Parent specifications
# ---------------------------------------------------------------------------
def build_parent_specs(letter_upper: str, chirality: str) -> List[Dict[str, Any]]:
    geo = geometry(letter_upper)  # L geometry; D specs are exact mirrors
    specs: List[Dict[str, Any]] = []
    for name, length_attr, angle_attr, dihedral_attr, refs in TREES[letter_upper]:
        length = getattr(geo, length_attr)
        angle = getattr(geo, angle_attr)
        dihedral = getattr(geo, dihedral_attr)
        if chirality == "D":
            dihedral = -float(dihedral)
        specs.append(
            make_atom_spec(
                name,
                _parent_element(name),
                refs,
                float(length),
                float(angle),
                float(dihedral),
            )
        )
    return specs


def _localized_product_parent_specs(
    parent_key: str, method: str, parent_specs: Sequence[Dict[str, Any]]
) -> List[Dict[str, Any]]:
    """Return product parent specs with localized D/E carboxyl geometry."""
    overrides = CARBOXYL_O_LINKED_OVERRIDES.get(parent_key)
    if overrides is None or method not in CARBOXYL_O_LINKED_METHODS:
        return list(parent_specs)
    localized: List[Dict[str, Any]] = []
    for spec in parent_specs:
        override = overrides.get(spec["name"])
        if override is None:
            localized.append(spec)
            continue
        length, angle = override
        localized.append(
            make_atom_spec(
                spec["name"],
                spec["element"],
                spec["refs"],
                length,
                angle,
                spec["dihedral"],
            )
        )
    return localized


# ---------------------------------------------------------------------------
# Product builder for L products
# ---------------------------------------------------------------------------
class LProductBuilder:
    def __init__(
        self,
        parent_key: str,
        parent_specs: Sequence[Dict[str, Any]],
        exclude: Iterable[str] = (),
    ) -> None:
        self.parent = parent_key
        self.specs: List[Dict[str, Any]] = []
        coords = backbone_coords(parent_key)
        self.coords: Dict[str, np.ndarray] = dict(coords)
        self.atoms: Dict[str, _CoordAtom] = {
            name: _CoordAtom(coord) for name, coord in coords.items()
        }
        excluded = set(exclude)
        for spec in parent_specs:
            if spec["name"] in excluded:
                continue
            clean = make_atom_spec(
                spec["name"],
                spec["element"],
                spec["refs"],
                spec["length"],
                spec["angle"],
                spec["dihedral"],
            )
            self.specs.append(clean)
            self._place(clean)

    def _place(self, spec: Dict[str, Any]) -> None:
        refs = spec["refs"]
        for ref in refs:
            if ref not in self.atoms:
                raise ValueError(
                    f"Invalid ref {ref!r} for atom {spec['name']} in product {self.parent}"
                )
        new = PB.calculateCoordinates(
            self.atoms[refs[0]],
            self.atoms[refs[1]],
            self.atoms[refs[2]],
            spec["length"],
            spec["angle"],
            spec["dihedral"],
        )
        new = np.asarray(new, dtype=float)
        if spec["name"] in self.coords:
            raise ValueError(f"Duplicate product atom name: {spec['name']} in {self.parent}")
        self.coords[spec["name"]] = new
        self.atoms[spec["name"]] = _CoordAtom(new)

    def append(
        self,
        name: str,
        element: str,
        refs: Sequence[str],
        length: float,
        angle: float,
        dihedral: float,
    ) -> Dict[str, Any]:
        spec = make_atom_spec(name, element, refs, length, angle, dihedral)
        self._place(spec)
        self.specs.append(spec)
        return spec

    def append_from_target(
        self,
        name: str,
        element: str,
        refs: Sequence[str],
        target: Sequence[float],
    ) -> Dict[str, Any]:
        a, b, c = refs
        for ref in refs:
            if ref not in self.coords:
                raise ValueError(f"Invalid ref {ref!r} for target atom {name}")
        target_arr = np.asarray(target, dtype=float)
        length = float(np.linalg.norm(target_arr - self.coords[c]))
        angle = angle_deg(self.coords[b], self.coords[c], target_arr)
        dihedral = dihedral_deg(self.coords[a], self.coords[b], self.coords[c], target_arr)
        return self.append(name, element, refs, round(length, 4), round(angle, 4), round(dihedral, 4))

    def site_info(self, site: str) -> Dict[str, Any]:
        return SITE_INFO[(self.parent, site)]

    def child_refs(self, site: str, parent_group_atom: str) -> Tuple[str, str, str]:
        refs = self.site_info(site)["refs"]
        return (refs[1], refs[2], parent_group_atom)

    def first_attach(
        self,
        site: str,
        name: str,
        element: str,
        length: float,
        angle: Optional[float] = None,
        dihedral: Optional[float] = None,
    ) -> Dict[str, Any]:
        info = self.site_info(site)
        refs = info["refs"]
        stype = info["type"]
        if stype in {"N_imidazole", "N_indole"} and angle is None and dihedral is None:
            anchor = refs[2]
            p = self.coords[anchor]
            n1, n2 = RING_N_NEIGHBORS[(self.parent, anchor)]
            u1 = _unit(self.coords[n1] - p)
            u2 = _unit(self.coords[n2] - p)
            direction = _unit(-(u1 + u2))
            return self.append_from_target(name, element, refs, p + length * direction)
        if angle is None:
            angle = DEFAULT_ANCHOR_ANGLES[stype]
        if dihedral is None:
            dihedral = MET_SD_SUBSTITUENT_DIHEDRAL if stype == "S_thioether" else 180.0
        return self.append(name, element, refs, length, angle, dihedral)


def _anchor_element(parent_key: str, site: str) -> str:
    return ANCHOR_ELEMENT_BY_TYPE[SITE_INFO[(parent_key, site)]["type"]]


def _acyl_anchor_geometry(
    parent_key: str, site: str
) -> Tuple[Optional[float], Optional[float]]:
    """Return (angle, dihedral) overrides for the first acyl C1 attachment."""
    if parent_key == "Y" and site == "OH":
        return TYR_ACYL_ANCHOR_ANGLE, TYR_ACYL_ANCHOR_DIHEDRAL
    if (parent_key, site) in {("N", "ND2"), ("Q", "NE2")}:
        return IMIDE_ACYL_ANCHOR_ANGLE, None
    if (parent_key, site) == ("R", "NH1"):
        return ACYLGUANIDINE_ANCHOR_ANGLE, None
    if (parent_key, site) == ("K", "NZ"):
        return LYS_TEMPLATE_ACYL_ANCHOR_ANGLE, None
    if (parent_key, site) in {("S", "OG"), ("T", "OG1")}:
        return SER_THR_ACYL_ANCHOR_ANGLE, None
    return None, None


def _acyl_o1_dihedral(parent_key: str, site: str) -> float:
    """Return the template O1 dihedral for acyl-type products."""
    special_sites = {
        ("Y", "OH"): TYR_ACYL_O1_DIHEDRAL,
        ("N", "ND2"): IMIDE_ACYL_O1_DIHEDRAL,
        ("Q", "NE2"): IMIDE_ACYL_O1_DIHEDRAL,
        ("R", "NH1"): ACYLGUANIDINE_O1_DIHEDRAL,
        ("K", "NZ"): LYS_TEMPLATE_ACYL_O1_DIHEDRAL,
        ("H", "ND1"): RING_N_ACYL_O1_DIHEDRAL,
        ("W", "NE1"): RING_N_ACYL_O1_DIHEDRAL,
        ("S", "OG"): SER_THR_ACYL_O1_DIHEDRAL,
        ("T", "OG1"): SER_THR_ACYL_O1_DIHEDRAL,
    }
    return special_sites.get((parent_key, site), 0.0)


def _add_phenyl_ring(builder: LProductBuilder, site: str, ipso_name: str) -> None:
    """Append a planar regular phenyl ring C3..C7 to ipso carbon C2."""
    anchor = builder.site_info(site)["refs"][2]
    c2 = builder.coords[ipso_name]
    c1 = builder.coords["C1"]
    x = builder.coords[anchor]
    u = _unit(c1 - c2)  # outward radial direction at ipso carbon
    normal = _unit(np.cross(u, x - c2))
    v = _unit(np.cross(normal, u))
    radius = 1.395
    center = c2 - radius * u
    sin60 = math.sqrt(3.0) / 2.0
    targets = {
        "C3": center + radius * (0.5 * u + sin60 * v),
        "C4": center + radius * (-0.5 * u + sin60 * v),
        "C5": center - radius * u,
        "C6": center + radius * (-0.5 * u - sin60 * v),
        "C7": center + radius * (0.5 * u - sin60 * v),
    }
    refs_chain = {
        "C3": (anchor, "C1", "C2"),
        "C4": ("C1", "C2", "C3"),
        "C5": ("C2", "C3", "C4"),
        "C6": ("C3", "C4", "C5"),
        "C7": ("C4", "C5", "C6"),
    }
    for name in ("C3", "C4", "C5", "C6", "C7"):
        builder.append_from_target(name, "C", refs_chain[name], targets[name])


def _build_ch_product(parent_key: str, method: str, site: str, parent_specs: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    builder = LProductBuilder(parent_key, parent_specs)
    info = CH_SITES[(parent_key, site)]
    refs = info["refs"]
    site_atom = refs[2]
    p = builder.coords[site_atom]
    neighbors = info["neighbors"]
    site_class = info["class"]

    if method == "nitration":
        if site_class != "aromatic":
            raise ValueError(f"Nitration site must be aromatic: {parent_key}:{site}")
        u1 = _unit(builder.coords[neighbors[0]] - p)
        u2 = _unit(builder.coords[neighbors[1]] - p)
        d_missing = _unit(-(u1 + u2))
        target_n = p + 1.47 * d_missing
        builder.append_from_target("N1", "N", refs, target_n)
        n1 = builder.coords["N1"]
        ring_normal = _unit(np.cross(u1, u2))
        u_cn = _unit(p - n1)  # from nitro N toward ring carbon
        w = _unit(np.cross(ring_normal, u_cn))
        theta = math.radians(118.0)
        twist_deg = (
            TYR_NITRO_TWIST_DEG
            if (parent_key == "Y" and site == "CE1")
            else 0.0
        )
        if twist_deg:
            twist = math.radians(twist_deg)
            w_plane = math.cos(twist) * w + math.sin(twist) * ring_normal
        else:
            w_plane = w
        d_o1 = math.cos(theta) * u_cn + math.sin(theta) * w_plane
        d_o2 = math.cos(theta) * u_cn - math.sin(theta) * w_plane
        refs_o = (refs[1], site_atom, "N1")
        builder.append_from_target("O1", "O", refs_o, n1 + 1.22 * d_o1)
        builder.append_from_target("O2", "O", refs_o, n1 + 1.22 * d_o2)
        return builder.specs

    subst = CH_SUBSTITUENTS[method]
    length = subst["aromatic"] if site_class == "aromatic" else subst["aliphatic"]
    if site_class == "aromatic":
        u1 = _unit(builder.coords[neighbors[0]] - p)
        u2 = _unit(builder.coords[neighbors[1]] - p)
        target = p + length * _unit(-(u1 + u2))
        builder.append_from_target(subst["name"], subst["element"], refs, target)
    elif site_class == "ch2":
        cand1, cand2 = tetrahedral_missing_directions(
            p, builder.coords[neighbors[0]], builder.coords[neighbors[1]]
        )
        candidates = []
        for direction in (cand1, cand2):
            target = p + length * direction
            dih = dihedral_deg(
                builder.coords[refs[0]],
                builder.coords[refs[1]],
                builder.coords[refs[2]],
                target,
            )
            candidates.append((dih, target))
        # Deterministic single-epimer choice: the candidate with the more
        # negative dihedral(refA-refB-site-X), except Asp/Asn/Glu CB where the
        # alternate (more positive) candidate is used because it reduces the
        # worst short parent-substituent contact (default epimer's closest
        # parent contact: Asp OD2, Asn ND2, Glu OE1).
        chooser = max if (parent_key, site) in CH2_ALTERNATE_EPIMER_SITES else min
        chosen_target = chooser(candidates, key=lambda item: item[0])[1]
        builder.append_from_target(subst["name"], subst["element"], refs, chosen_target)
    elif site_class == "methyl":
        builder.append(
            subst["name"], subst["element"], refs, length, 109.5, 180.0
        )
    elif site_class == "ch":
        unit_sum = sum(_unit(builder.coords[n] - p) for n in neighbors)
        target = p + length * _unit(-unit_sum)
        builder.append_from_target(subst["name"], subst["element"], refs, target)
    else:
        raise ValueError(f"Unknown C-H site class: {site_class}")
    return builder.specs


def build_L_product_atoms(
    parent_key: str, method: str, site: str, parent_specs: Sequence[Dict[str, Any]]
) -> List[Dict[str, Any]]:
    if method in CH_SUBSTITUENTS or method == "nitration":
        return _build_ch_product(parent_key, method, site, parent_specs)

    if method in {
        "methylation", "ethylation", "formylation", "acetylation",
        "carboxymethylation", "carbamoylation", "malonylation",
        "benzylation", "phosphorylation", "sulfation",
    }:
        builder = LProductBuilder(
            parent_key,
            _localized_product_parent_specs(parent_key, method, parent_specs),
        )
        anchor_elem = _anchor_element(parent_key, site)
        stype = builder.site_info(site)["type"]

        if method == "methylation":
            if parent_key == "K" and site == "NZ":
                builder.first_attach(site, "C1", "C", 1.469, angle=106.761, dihedral=179.960)
            elif parent_key == "M" and site == "SD":
                builder.first_attach(
                    site,
                    "C1",
                    "C",
                    1.82,
                    angle=MET_SD_SULFONIUM_ANGLE,
                    dihedral=MET_SD_SULFONIUM_DIHEDRAL,
                )
            else:
                length = {"O": 1.43, "N": 1.46, "S": 1.82}[anchor_elem]
                builder.first_attach(site, "C1", "C", length)

        elif method == "ethylation":
            length = {"O": 1.43, "N": 1.47, "S": 1.82}[anchor_elem]
            if parent_key == "M" and site == "SD":
                builder.first_attach(
                    site,
                    "C1",
                    "C",
                    length,
                    angle=MET_SD_SULFONIUM_ANGLE,
                    dihedral=MET_SD_SULFONIUM_DIHEDRAL,
                )
            else:
                builder.first_attach(site, "C1", "C", length)
            refs = builder.child_refs(site, "C1")
            builder.append("C2", "C", refs, 1.52, 112.0, 180.0)

        elif method == "formylation":
            length = {"O": 1.35, "N": 1.35, "S": 1.78}[anchor_elem]
            anchor_angle, anchor_dihedral = _acyl_anchor_geometry(parent_key, site)
            builder.first_attach(
                site, "C1", "C", length, angle=anchor_angle, dihedral=anchor_dihedral
            )
            refs = builder.child_refs(site, "C1")
            builder.append("O1", "O", refs, 1.22, 120.0, _acyl_o1_dihedral(parent_key, site))

        elif method == "acetylation":
            if parent_key == "K" and site == "NZ":
                builder.first_attach(site, "C1", "C", 1.347, angle=120.038, dihedral=179.951)
                refs = builder.child_refs(site, "C1")
                builder.append("O1", "O", refs, 1.211, 120.015, 0.038)
                builder.append("C2", "C", refs, 1.507, 119.951, 179.976)
            else:
                length = {"O": 1.35, "N": 1.35, "S": 1.80}[anchor_elem]
                anchor_angle, anchor_dihedral = _acyl_anchor_geometry(parent_key, site)
                builder.first_attach(
                    site, "C1", "C", length, angle=anchor_angle, dihedral=anchor_dihedral
                )
                refs = builder.child_refs(site, "C1")
                o1_dihedral = _acyl_o1_dihedral(parent_key, site)
                builder.append("O1", "O", refs, 1.22, 120.0, o1_dihedral)
                builder.append("C2", "C", refs, 1.50, 120.0, o1_dihedral + 180.0)

        elif method == "carboxymethylation":
            length = {"O": 1.43, "N": 1.47, "S": 1.82}[anchor_elem]
            builder.first_attach(site, "C1", "C", length)
            refs1 = builder.child_refs(site, "C1")
            # For Trp NE1 and His ND1, 180 deg places the carboxylate over
            # the aromatic ring; 120 deg gives a clear conformation.
            dih_c2 = (
                RING_N_C1_C2_DIHEDRAL
                if ((parent_key == "W" and site == "NE1") or (parent_key == "H" and site == "ND1"))
                else 180.0
            )
            builder.append("C2", "C", refs1, 1.52, 112.0, dih_c2)
            anchor = builder.site_info(site)["refs"][2]
            refs2 = (anchor, "C1", "C2")
            o1_dihedral, o2_dihedral = CARBOXYMETHYL_O_DIHEDRALS
            builder.append("O1", "O", refs2, 1.25, 120.0, o1_dihedral)
            builder.append("O2", "O", refs2, 1.25, 120.0, o2_dihedral)

        elif method == "carbamoylation":
            length = {"O": 1.35, "N": 1.35, "S": 1.78}[anchor_elem]
            anchor_angle, anchor_dihedral = _acyl_anchor_geometry(parent_key, site)
            builder.first_attach(
                site, "C1", "C", length, angle=anchor_angle, dihedral=anchor_dihedral
            )
            refs = builder.child_refs(site, "C1")
            o1_dihedral = _acyl_o1_dihedral(parent_key, site)
            builder.append("O1", "O", refs, 1.22, 120.0, o1_dihedral)
            builder.append("N1", "N", refs, 1.33, 120.0, o1_dihedral + 180.0)

        elif method == "malonylation":
            length = {"O": 1.35, "N": 1.35, "S": 1.78}[anchor_elem]
            anchor_angle, anchor_dihedral = _acyl_anchor_geometry(parent_key, site)
            builder.first_attach(
                site, "C1", "C", length, angle=anchor_angle, dihedral=anchor_dihedral
            )
            refs = builder.child_refs(site, "C1")
            o1_dihedral = _acyl_o1_dihedral(parent_key, site)
            builder.append("O1", "O", refs, 1.22, 120.0, o1_dihedral)
            builder.append("C2", "C", refs, 1.52, 120.0, o1_dihedral + 180.0)
            anchor = builder.site_info(site)["refs"][2]
            refs_c3 = (anchor, "C1", "C2")
            builder.append("C3", "C", refs_c3, 1.52, 112.0, 180.0)
            refs_o = ("C1", "C2", "C3")
            o2_dihedral, o3_dihedral = MALONYL_TERMINAL_O_DIHEDRALS
            builder.append("O2", "O", refs_o, 1.25, 120.0, o2_dihedral)
            builder.append("O3", "O", refs_o, 1.25, 120.0, o3_dihedral)

        elif method == "benzylation":
            length = {"O": 1.43, "N": 1.47, "S": 1.82}[anchor_elem]
            builder.first_attach(site, "C1", "C", length)
            refs = builder.child_refs(site, "C1")
            # For Trp NE1 and His ND1, 180 deg overlaps the phenyl ring with
            # the aromatic ring; 120 deg gives a clear conformation.
            dih_c2 = (
                RING_N_C1_C2_DIHEDRAL
                if ((parent_key == "W" and site == "NE1") or (parent_key == "H" and site == "ND1"))
                else 180.0
            )
            builder.append("C2", "C", refs, 1.51, 112.0, dih_c2)
            _add_phenyl_ring(builder, site, "C2")

        elif method == "phosphorylation":
            if parent_key == "S":
                builder.first_attach(site, "P1", "P", 1.609, angle=106.837, dihedral=-179.978)
                refs = builder.child_refs(site, "P1")
                builder.append("O1", "O", refs, 1.480, 109.458, 60.022)
                builder.append("O2", "O", refs, 1.610, 109.526, -179.941)
                builder.append("O3", "O", refs, 1.609, 109.473, -59.907)
            elif parent_key == "T":
                builder.first_attach(site, "P1", "P", 1.609, angle=106.791, dihedral=119.968)
                refs = builder.child_refs(site, "P1")
                builder.append("O1", "O", refs, 1.480, 109.496, 60.011)
                builder.append("O2", "O", refs, 1.610, 109.463, 179.955)
                builder.append("O3", "O", refs, 1.610, 109.475, -60.022)
            elif parent_key == "Y":
                builder.first_attach(site, "P1", "P", 1.609, angle=106.842, dihedral=89.929)
                refs = builder.child_refs(site, "P1")
                builder.append("O1", "O", refs, 1.481, 109.392, 60.017)
                builder.append("O2", "O", refs, 1.610, 109.538, 179.948)
                builder.append("O3", "O", refs, 1.608, 109.511, -59.919)
            else:
                anchor_lengths = {"K": 1.65, "H": 1.65, "D": 1.60, "E": 1.60, "C": 2.00}
                anchor_angles = {"K": 118.0, "D": 117.0, "E": 117.0, "C": 100.0}
                length = anchor_lengths[parent_key]
                angle = anchor_angles.get(parent_key)
                builder.first_attach(site, "P1", "P", length, angle=angle, dihedral=None)
                refs = builder.child_refs(site, "P1")
                builder.append("O1", "O", refs, 1.48, 109.5, 60.0)
                builder.append("O2", "O", refs, 1.60, 109.5, 180.0)
                builder.append("O3", "O", refs, 1.60, 109.5, -60.0)

        elif method == "sulfation":
            if parent_key == "Y":
                builder.first_attach(site, "S1", "S", 1.522, angle=114.033, dihedral=89.945)
                refs = builder.child_refs(site, "S1")
                builder.append("O1", "O", refs, 1.421, 106.406, -171.465)
                builder.append("O2", "O", refs, 1.421, 106.378, -38.482)
                builder.append("O3", "O", refs, 1.522, 107.190, 75.042)
            else:
                anchor_lengths = {
                    "S": 1.58, "T": 1.58, "K": 1.65, "R": 1.65,
                    "H": 1.65, "D": 1.58, "E": 1.58,
                }
                anchor_angles = {
                    "S": 114.0, "T": 114.0, "K": 113.0, "R": 120.0,
                    "D": 117.0, "E": 117.0,
                }
                length = anchor_lengths[parent_key]
                angle = anchor_angles.get(parent_key)
                anchor_dihedral = (
                    CARBOXYL_SULFATE_ANCHOR_DIHEDRAL
                    if parent_key in {"D", "E"}
                    else None
                )
                builder.first_attach(
                    site, "S1", "S", length, angle=angle, dihedral=anchor_dihedral
                )
                refs = builder.child_refs(site, "S1")
                rotation = ARG_SULFATE_O_ROTATION_DEG if parent_key == "R" else 0.0
                builder.append("O1", "O", refs, 1.421, 106.406, wrap_dihedral(-171.465 + rotation))
                builder.append("O2", "O", refs, 1.421, 106.378, wrap_dihedral(-38.482 + rotation))
                builder.append("O3", "O", refs, 1.522, 107.190, wrap_dihedral(75.042 + rotation))
        return builder.specs

    if method == "citrullination":
        if parent_key != "R":
            raise ValueError("Citrullination only applies to Arg")
        # Derive CZ-O1 from the bonded CIR C5-N6-C7-O7 reference
        # (= parent CD-NE-CZ-O1); the nonbonded C4-N6 improper is not used.
        cir_o7 = CCD_REFERENCE_VALUES["CIR"]["atoms"]["O7"]
        cir_c5, cir_n6, cir_c7, _, o7_length, o7_angle, o7_dihedral = cir_o7
        if (cir_c5, cir_n6, cir_c7) != ("C5", "N6", "C7"):
            raise AssertionError("CIR O7 reference must use bonded C5-N6-C7")
        builder = LProductBuilder(parent_key, parent_specs, exclude={"NH1"})
        builder.append("O1", "O", ("CD", "NE", "CZ"), o7_length, o7_angle, o7_dihedral)
        return builder.specs

    if method == "oxidation":
        builder = LProductBuilder(parent_key, parent_specs)
        if parent_key == "C" and site == "SG":
            builder.append("O1", "O", ("CA", "CB", "SG"), 1.522, 103.020, 74.954)
        elif parent_key == "M" and site == "SD":
            builder.append("O1", "O", ("CB", "CG", "SD"), 1.421, 109.489, MET_SD_SUBSTITUENT_DIHEDRAL)
        else:
            raise ValueError(f"Unexpected oxidation site: {parent_key}:{site}")
        return builder.specs

    if method == "sulfhydration":
        if parent_key != "C" or site != "SG":
            raise ValueError("Sulfhydration only applies to Cys SG")
        builder = LProductBuilder(parent_key, parent_specs)
        builder.append("S1", "S", ("CA", "CB", "SG"), 2.05, 104.0, 180.0)
        return builder.specs

    raise ValueError(f"Unknown method: {method}")


# ---------------------------------------------------------------------------
# Method metadata and product provenance
# ---------------------------------------------------------------------------
METHOD_METADATA: Dict[str, Dict[str, Any]] = {
    "methylation": {
        "description": "Methylation of side-chain O/N/S heteroatoms (adding -CH3).",
        "source": "mixed",
        "reference_ccd": "MLY",
        "notes": (
            "Lys NZ methyl internal geometry (length/angle/dihedral) taken from CCD MLY "
            "(N,N-dimethyl-L-lysine; one methyl group CH1 mapped to C1 of the monomethyl product). "
            "All other sites use explicit standard covalent geometry templates (not CCD-extracted); "
            "Met SD sulfonium uses CG-SD-C1 104.0 deg and CB-CG-SD-C1 -39.9 deg (CE-SD-C1 "
            "106.36 deg); Asp OD2/Glu OE2 methyl esters use localized carboxyl geometry "
            "(C=O 1.23 A, C-O 1.35 A, planar 125/112 deg)."
        ),
    },
    "ethylation": {
        "description": "Ethylation of side-chain O/N/S heteroatoms (adding -CH2CH3).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Explicit standard covalent geometry templates; no CCD ideal-coordinate extraction. "
            "Met SD sulfonium uses CG-SD-C1 104.0 deg and CB-CG-SD-C1 -39.9 deg (CE-SD-C1 "
            "106.36 deg); Asp OD2/Glu OE2 ethyl esters use localized carboxyl geometry "
            "(C=O 1.23 A, C-O 1.35 A, planar 125/112 deg)."
        ),
    },
    "formylation": {
        "description": "Formylation of side-chain O/N/S heteroatoms (adding -CHO).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Explicit standard covalent geometry templates (X-C=O planar formyl group); no CCD "
            "extraction. Tyr OH uses anchor torsion 90 deg, anchor angle 121 deg and O1 at 180 deg; "
            "Ser/Thr O-formyl use anchor angle 118 deg with O1 at 180 deg and His ND1/Trp NE1 "
            "N-formyl twist 90 deg about N-C1 (O1 at 90 deg); Asn/Gln imide anchor C-N-C angle "
            "130 deg, Arg N-acylguanidine 132 deg and Lys NZ template 120 deg with O1 at 180 deg, "
            "avoiding close contacts while keeping planar carbonyls."
        ),
    },
    "acetylation": {
        "description": "Acetylation of side-chain O/N/S heteroatoms (adding -COCH3).",
        "source": "mixed",
        "reference_ccd": "ALY",
        "notes": (
            "Lys NZ acetyl internal geometry taken from CCD ALY (N-acetyl-L-lysine; CH->C1, OH->O1, CH3->C2). "
            "Other sites use a standard acetyl template (planar carbonyl, O1/C2 at 0/180 deg by "
            "default) adapted to O/S/sp2-N anchors; Tyr OH uses anchor torsion 90 deg, anchor "
            "angle 121 deg and O1/C2 at 180/0 deg; Ser/Thr O-acetyl use anchor angle 118 deg with "
            "O1/C2 at 180/0 deg (planar s-trans ester); His ND1/Trp NE1 N-acetyl are twisted 90 deg "
            "about N-C1 (O1/C2 at 90/-90 deg); and Asn/Gln imide / Arg N-acylguanidine anchors use "
            "widened C-N-C angles 130/132 deg with O1/C2 at 180/0 deg."
        ),
    },
    "carboxymethylation": {
        "description": "Carboxymethylation of side-chain O/N/S heteroatoms (adding -CH2COOH).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Explicit standard covalent geometry templates; no CCD ideal-coordinate extraction. "
            "The terminal carboxyl is rotated about C1-C2 so O1/O2 dihedrals relative to "
            "anchor-C1-C2 are 90.0/-90.0 deg (instead of 0.0/180.0 deg), keeping the carboxyl "
            "planar and avoiding anchor...O1 close contact. "
            "For Trp NE1 and His ND1 the C1-C2 torsion is 120 deg instead of 180 deg to avoid a "
            "close contact with the indole/imidazole ring."
        ),
    },
    "carbamoylation": {
        "description": "Carbamoylation of side-chain O/N/S heteroatoms (adding -CONH2).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Explicit standard covalent geometry templates (planar -C(=O)NH2). "
            "CCD KCX is N6-carboxylysine (carboxylate), not a carbamoyl residue, and was not used "
            "as a template. Tyr OH uses anchor torsion 90 deg, anchor angle 121 deg and O1 at "
            "180 deg; Ser/Thr O-carbamoyl use anchor angle 118 deg with O1/N1 at 180/0 deg; "
            "His ND1/Trp NE1 N-carbamoyl are twisted 90 deg about N-C1 (O1/N1 at 90/-90 deg); "
            "Asn/Gln imide anchor C-N-C angle 130 deg, Arg N-acylguanidine 132 deg and Lys NZ "
            "template 120 deg with O1 at 180 deg, avoiding close contacts while keeping planar "
            "carbonyls."
        ),
    },
    "phosphorylation": {
        "description": "Phosphorylation of side-chain O/N/S heteroatoms (adding -PO3H2).",
        "source": "mixed",
        "reference_ccd": "SEP",
        "notes": (
            "Ser/Thr/Tyr internal geometry extracted from CCD SEP/TPO/PTR ideal coordinates "
            "(reference_ccd lists SEP as representative; TPO/PTR used for Thr/Tyr). "
            "K/H/D/E/C sites use standard phosphate geometry (P-O 1.48/1.60 A, O-P-O 109.5 deg) "
            "with standard anchor bonds N-P 1.65, O-P 1.60, S-P 2.00 A; not individually CCD-extracted. "
            "Asp OD2/Glu OE2 O-phosphorylation localizes the carboxyl group (C=O 1.23 A, C-O 1.35 A, "
            "planar 125/112 deg) while retaining the parent placement dihedrals."
        ),
    },
    "sulfation": {
        "description": "Sulfation of side-chain O/N heteroatoms (adding -SO3H).",
        "source": "mixed",
        "reference_ccd": "TYS",
        "notes": (
            "Tyr O-sulfate internal geometry extracted from CCD TYS ideal coordinates. "
            "S/T/K/R/H/D/E sites use standard anchor-S bonds with TYS-derived relative O/S geometry; "
            "not individually CCD-extracted. For Arg NH1 the TYS-derived sulfate group is rotated "
            "+105 deg about the NH1-S1 bond (O1/O2/O3 dihedrals -66.465/66.518/-179.958 deg relative "
            "to CZ-NH1-S1 instead of TYS -171.465/-38.482/75.042 deg) to avoid NH2...O2 close contact "
            "while retaining TYS S-O lengths and angles. Asp OD2/Glu OE2 O-sulfation localizes the carboxyl group "
            "(C=O 1.23 A, C-O 1.35 A, planar 125/112 deg) and uses a -90 deg anchor-S torsion "
            "(CB-CG-OD2-S1 / CG-CD-OE2-S1) to avoid O2...OD1/OE1 close contact while retaining "
            "the TYS-derived relative O/S geometry."
        ),
    },
    "malonylation": {
        "description": "Malonylation of side-chain O/N/S heteroatoms (adding -COCH2COOH).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Explicit standard covalent geometry templates; no CCD ideal-coordinate extraction. "
            "The terminal carboxyl is rotated about C2-C3 so O2/O3 dihedrals relative to C1-C2-C3 "
            "are 90/-90 deg (instead of 0/180 deg), keeping the carboxyl planar and raising the "
            "minimum O1...O2/O3 distance to about 3.26 A; Tyr OH uses anchor torsion 90 deg, "
            "anchor angle 121 deg and O1 at 180 deg; Ser/Thr O-malonyl use anchor angle 118 deg "
            "with O1/C2 at 180/0 deg; His ND1/Trp NE1 N-malonyl are twisted 90 deg about N-C1 "
            "(O1/C2 at 90/-90 deg); and Asn/Gln imide / Lys NZ anchors use angles 130/120 deg "
            "with O1 at 180 deg."
        ),
    },
    "benzylation": {
        "description": "Benzylation of side-chain O/N/S heteroatoms (adding -CH2C6H5).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Explicit standard covalent geometry templates; planar regular phenyl ring built with "
            "C-C 1.395 A and 120 deg angles; for Trp NE1 and His ND1 the C1-C2 torsion is 120 deg "
            "instead of 180 deg to avoid a close contact with the indole/imidazole ring; no CCD "
            "ideal-coordinate extraction."
        ),
    },
    "hydroxylation": {
        "description": "C-H hydroxylation at aromatic or aliphatic side-chain carbon sites (adding -OH).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "C-H substitution: aromatic sites use the in-plane outward missing-H direction; "
            "aliphatic sites use a tetrahedral missing-H direction derived from parent heavy-atom geometry. "
            "C-O lengths are standard (1.36 A aromatic, 1.42 A aliphatic). For CH2 sites two symmetry-related "
            "tetrahedral directions exist; in the L template the candidate with the more negative dihedral "
            "(refA-refB-site-X) is chosen deterministically, except Asp/Asn/Glu CB where the opposite "
            "(more positive in the L template) candidate is chosen to reduce the worst short "
            "parent-substituent contact (the default epimer's closest parent contact is OD2 in Asp, "
            "ND2 in Asn and OE1 in Glu); one epimer only (no biological stereospecificity implied). "
            "Ala CB hydroxylation is aliased to standard Ser; Ser/Cys are excluded from C-H methods. "
            "No CCD extraction."
        ),
    },
    "fluorination": {
        "description": "C-H fluorination at aromatic or aliphatic side-chain carbon sites (adding -F).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "C-H substitution using the parent-geometry missing-H direction (aromatic in-plane outward; "
            "aliphatic tetrahedral); standard C-F lengths 1.35 A aromatic / 1.39 A aliphatic. "
            "For CH2 sites the more negative dihedral candidate is chosen in the L template by default, "
            "except Asp/Asn/Glu CB where the opposite (more positive in the L template) candidate is "
            "chosen to reduce the worst short parent-substituent contact (the default epimer's closest "
            "parent contact is OD2 in Asp, ND2 in Asn and OE1 in Glu); one epimer only (no biological "
            "stereospecificity implied). No CCD extraction."
        ),
    },
    "chlorination": {
        "description": "C-H chlorination at aromatic or aliphatic side-chain carbon sites (adding -Cl).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "C-H substitution using the parent-geometry missing-H direction; standard C-Cl lengths "
            "1.73 A aromatic / 1.77 A aliphatic; element symbol CL. For CH2 sites the more negative "
            "dihedral candidate is chosen in the L template by default, except Asp/Asn/Glu CB where the "
            "opposite (more positive in the L template) candidate is chosen to reduce the worst short "
            "parent-substituent contact (the default epimer's closest parent contact is OD2 in Asp, "
            "ND2 in Asn and OE1 in Glu); one epimer only (no biological stereospecificity implied). "
            "No CCD extraction."
        ),
    },
    "bromination": {
        "description": "C-H bromination at aromatic or aliphatic side-chain carbon sites (adding -Br).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "C-H substitution using the parent-geometry missing-H direction; standard C-Br lengths "
            "1.88 A aromatic / 1.94 A aliphatic; element symbol BR. For CH2 sites the more negative "
            "dihedral candidate is chosen in the L template by default, except Asp/Asn/Glu CB where the "
            "opposite (more positive in the L template) candidate is chosen to reduce the worst short "
            "parent-substituent contact (the default epimer's closest parent contact is OD2 in Asp, "
            "ND2 in Asn and OE1 in Glu); one epimer only (no biological stereospecificity implied). "
            "No CCD extraction."
        ),
    },
    "iodination": {
        "description": "C-H iodination at aromatic or aliphatic side-chain carbon sites (adding -I).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "C-H substitution using the parent-geometry missing-H direction; standard C-I lengths "
            "2.08 A aromatic / 2.14 A aliphatic. For CH2 sites the more negative dihedral candidate "
            "is chosen in the L template by default, except Asp/Asn/Glu CB where the opposite "
            "(more positive in the L template) candidate is chosen to reduce the worst short "
            "parent-substituent contact (the default epimer's closest parent contact is OD2 in Asp, "
            "ND2 in Asn and OE1 in Glu); one epimer only (no biological stereospecificity implied). "
            "No CCD extraction."
        ),
    },
    "nitration": {
        "description": "Aromatic C-H nitration at Phe CE1, Tyr CE1, Trp CZ2, His CE1 (adding -NO2).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Aromatic C-H substitution: N1 placed along the outward in-plane missing-H direction with "
            "C-N 1.47 A; planar nitro O1/O2 constructed in the ring plane with N-O 1.22 A and C-N-O 118 deg "
            "(O-N-O 124 deg); for Tyr CE1 the locally planar nitro group is twisted 45 deg about "
            "CE1-N1 out of the phenyl plane to avoid the ortho-OH O1...OH close contact. Standard "
            "geometry template, no CCD extraction."
        ),
    },
    "deamidation": {
        "description": "Asn/Gln side-chain deamidation represented as standard Asp/Glu aliases.",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Asn ND2 -> Asp and Gln NE2 -> Glu are represented as alias products to the standard D/d "
            "and E/e residue keys (atoms list empty, equivalent_to set, pdb_name ASP/GLU). No novel atoms."
        ),
    },
    "citrullination": {
        "description": "Arg guanidino conversion to citrulline (Arg NH1 replaced by carbonyl O1).",
        "source": "ccd_reference",
        "reference_ccd": "CIR",
        "notes": (
            "CZ-O1 internal geometry taken from CCD CIR ideal coordinates "
            "(C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2; CIR connectivity "
            "CA-C3-C4-C5-N6-C7(=O7)-N8). O7 internal parameters use the bonded "
            "C5-N6-C7-O7 reference (parent CD-NE-CZ-O1). "
            "The retained parent NH2 is geometrically equivalent to CCD CIR N8 and trans-oriented to O1; "
            "the retained parent NH2 constants (1.33 A, 119.63 deg, -180.0 deg) differ slightly from the "
            "rounded CCD CIR N8 values (1.347 A, 119.959 deg, -179.990 deg). Parent Arg NH1 is omitted; "
            "O1 is named O1 to avoid collision with backbone O. CZ-O1 1.215 A, NE-CZ-O1 119.988 deg, "
            "CD-NE-CZ-O1 0.009 deg."
        ),
    },
    "oxidation": {
        "description": "Cys SG -> sulfenic acid (+O) and Met SD -> sulfoxide (+O).",
        "source": "mixed",
        "reference_ccd": "CSO",
        "notes": (
            "Cys SG-O1 internal geometry from CCD CSO ideal coordinates (OD->O1; SG-O 1.522 A, "
            "CB-SG-O 103.020 deg, CA-CB-SG-O 74.954 deg). Met SD=O uses bond length 1.421 A and "
            "CG-SD-O angle 109.489 deg from CCD MHO ideal coordinates, with dihedral adapted to the "
            "parent Met rotamer (CB-CG-SD-CE = 70.1 deg; see sources/MHO adaptation); M product is "
            "marked template, C product ccd_reference."
        ),
    },
    "sulfhydration": {
        "description": "Cys SG -> persulfide (+S, -SSH).",
        "source": "standard_geometry",
        "reference_ccd": None,
        "notes": (
            "Standard covalent S-S geometry (SG-S1 2.05 A, CB-SG-S1 104 deg, CA-CB-SG-S1 180 deg); "
            "no CCD reference extracted."
        ),
    },
}


def product_provenance(parent_key: str, method: str, site: str) -> Tuple[str, str, str]:
    localized_carboxyl_note = ""
    if parent_key in CARBOXYL_O_LINKED_OVERRIDES and method in CARBOXYL_O_LINKED_METHODS:
        if parent_key == "D":
            localized_carboxyl_note = (
                " Asp OD2 O-substitution localizes the product carboxyl group: CG-OD1 1.23 A "
                "(carbonyl), CG-OD2 1.35 A (ester/anhydride-like C-O single bond), CB-CG-OD1 "
                "125.0 deg and CB-CG-OD2 112.0 deg (planar O=C-O 123.0 deg); parent OD1/OD2 "
                "refs and dihedrals are retained, and atoms attached at OD2 are placed from the "
                "updated OD2 geometry."
            )
            if site == "OD2" and method == "sulfation":
                localized_carboxyl_note += (
                    " S1 anchor torsion CB-CG-OD2-S1 is -90.0 deg (instead of 180.0 deg) to avoid "
                    "O2...OD1 close contact; TYS-derived relative O/S geometry is retained."
                )
        else:
            localized_carboxyl_note = (
                " Glu OE2 O-substitution localizes the product carboxyl group: CD-OE1 1.23 A "
                "(carbonyl), CD-OE2 1.35 A (ester/anhydride-like C-O single bond), CG-CD-OE1 "
                "125.0 deg and CG-CD-OE2 112.0 deg (planar O=C-O 123.0 deg); parent OE1/OE2 "
                "refs and dihedrals are retained, and atoms attached at OE2 are placed from the "
                "updated OE2 geometry."
            )
            if site == "OE2" and method == "sulfation":
                localized_carboxyl_note += (
                    " S1 anchor torsion CG-CD-OE2-S1 is -90.0 deg (instead of 180.0 deg) to avoid "
                    "O2...OE1 close contact; TYS-derived relative O/S geometry is retained."
                )

    def acyl_orientation_note() -> str:
        if parent_key == "Y" and site == "OH":
            return (
                " For Tyr OH the C1 anchor torsion CE1-CZ-OH-C1 is 90.0 deg (instead of 180.0 deg) "
                "to twist the ester out of the phenyl plane, the anchor angle CZ-OH-C1 is 121.0 deg "
                "(instead of 118.0 deg), and O1 and its opposite acyl substituent (C2 or N1) use "
                "dihedrals 180.0/0.0 deg instead of 0.0/180.0 deg, avoiding O1...CE2, CZ...C2/N1 "
                "and ortho ring contacts."
            )
        if (parent_key, site) in {("N", "ND2"), ("Q", "NE2")}:
            anchor = "CG-ND2" if parent_key == "N" else "CD-NE2"
            oxygen = "OD1" if parent_key == "N" else "OE1"
            return (
                f" For {parent_key} {site} the imide anchor angle {anchor}-C1 is widened to "
                "130.0 deg and O1 and its opposite acyl substituent (C2 or N1) use dihedrals "
                f"180.0/0.0 deg instead of 0.0/180.0 deg, keeping the carbonyl planar and "
                f"avoiding {oxygen}...O1/C2/N1 close contacts."
            )
        if (parent_key, site) == ("R", "NH1"):
            return (
                " For Arg NH1 the N-acylguanidine anchor angle CZ-NH1-C1 is widened to 132.0 deg "
                "and O1 and its opposite acyl substituent (C2 or N1) use dihedrals 180.0/0.0 deg "
                "instead of 0.0/180.0 deg, keeping the carbonyl and guanidinium planes while "
                "avoiding O1/C2/N1...NH2 close contacts."
            )
        if (parent_key, site) == ("K", "NZ"):
            return (
                " For Lys NZ template N-acyl products the anchor angle CE-NZ-C1 is 120.0 deg and "
                "O1 and its opposite acyl substituent (C2 or N1) use dihedrals 180.0/0.0 deg "
                "instead of 0.0/180.0 deg, keeping the carbonyl planar and avoiding O1...CE close "
                "contact; K acetylation/methylation retain their ALY/MLY CCD-derived dihedrals."
            )
        if (parent_key, site) in {("H", "ND1"), ("W", "NE1")}:
            residue = "His" if parent_key == "H" else "Trp"
            return (
                f" For {residue} {site} N-acyl products the acyl group is twisted 90.0 deg about "
                "the N-C1 bond (O1 and its opposite acyl substituent use dihedrals 90.0/-90.0 deg "
                "instead of 0.0/180.0 deg), keeping the local acyl group planar and avoiding "
                "CB/CG/ring close contacts."
            )
        if (parent_key, site) in {("S", "OG"), ("T", "OG1")}:
            anchor = "OG" if parent_key == "S" else "OG1"
            if method == "formylation":
                orientation = "O1 uses dihedral 180.0 deg (instead of 0.0 deg)"
            else:
                orientation = (
                    "O1 and its opposite acyl substituent (C2 or N1) use dihedrals "
                    "180.0/0.0 deg instead of 0.0/180.0 deg"
                )
            return (
                f" For {parent_key} {site} O-acyl products the ester-like anchor angle "
                f"CB-{anchor}-C1 is 118.0 deg (instead of the 112.0 deg ether default) and the "
                f"planar acyl group uses the s-trans orientation ({orientation}), avoiding "
                "CB...O1 and Thr CG2...O1 close contacts."
            )
        return ""

    met_sulfonium_note = (
        " For Met SD sulfonium the C1 anchor uses CG-SD-C1 104.0 deg and CB-CG-SD-C1 -39.9 deg "
        "(instead of 100.6/-49.9 deg), giving CE-SD-C1 106.36 deg (C-S-C angles "
        "100.61/104.0/106.36 deg)."
        if (method in {"methylation", "ethylation"} and parent_key == "M" and site == "SD")
        else ""
    )

    def ring_n_torsion_note() -> str:
        if method not in {"carboxymethylation", "benzylation"}:
            return ""
        if (parent_key == "W" and site == "NE1") or (parent_key == "H" and site == "ND1"):
            ring = "indole" if parent_key == "W" else "imidazole"
            residue = "Trp" if parent_key == "W" else "His"
            return (
                f" For {residue} {site} the C1-C2 torsion is 120.0 deg (instead of 180.0 deg) "
                f"to avoid a close contact with the {ring} ring."
            )
        return ""

    if method == "phosphorylation" and parent_key in {"S", "T", "Y"}:
        cid = {"S": "SEP", "T": "TPO", "Y": "PTR"}[parent_key]
        return (
            "ccd_reference",
            cid,
            (
                f"Internal length/angle/dihedral values computed from CCD {cid} ideal coordinates "
                f"(fetched {CCD_RETRIEVED}); product names map P->P1 and O1P/O2P/O3P->O1/O2/O3."
            ),
        )
    if method == "sulfation" and parent_key == "Y":
        return (
            "ccd_reference",
            "TYS",
            (
                f"Internal length/angle/dihedral values computed from CCD TYS ideal coordinates "
                f"(fetched {CCD_RETRIEVED}); S renamed S1, O1/O2/O3 retained."
            ),
        )
    if method == "acetylation" and parent_key == "K":
        return (
            "ccd_reference",
            "ALY",
            (
                f"Internal length/angle/dihedral values for the new acetyl atoms computed from CCD ALY "
                f"ideal coordinates (fetched {CCD_RETRIEVED}); CH->C1, OH->O1, CH3->C2. Parent lysine "
                "side-chain geometry (including corrected CE-NZ 1.469 A, CD-CE 1.529 A and CD-CE-NZ "
                "109.5 deg from Geometry.py) is retained."
            ),
        )
    if method == "methylation" and parent_key == "K":
        return (
            "ccd_reference",
            "MLY",
            (
                f"Internal length/angle/dihedral values for one methyl computed from CCD MLY "
                f"(N,N-dimethyl-L-lysine) ideal coordinates (fetched {CCD_RETRIEVED}); MLY CH1->C1 "
                "used for the monomethyl product while parent lysine geometry (including corrected "
                "CE-NZ 1.469 A, CD-CE 1.529 A and CD-CE-NZ 109.5 deg from Geometry.py) is retained."
            ),
        )
    if method == "citrullination":
        return (
            "ccd_reference",
            "CIR",
            (
                f"Internal geometry for CZ-O1 derived from CCD CIR ideal coordinates (fetched {CCD_RETRIEVED}); "
                "Arg NH1 is omitted and replaced by O1 on CZ while parent NH2 is retained. "
                "CIR atom mapping: C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2 "
                "(CIR connectivity CA-C3-C4-C5-N6-C7(=O7)-N8). O7 length/angle/dihedral use the "
                "bonded CIR C5-N6-C7-O7 reference (= parent CD-NE-CZ-O1; 1.215 A, 119.988 deg, "
                "0.009 deg), not the nonbonded C4-N6 improper. The retained parent NH2 is "
                "geometrically equivalent to CCD CIR N8 and trans-oriented to O1; rounded CIR N8 "
                "constants 1.347 A/119.959 deg/-179.990 deg differ slightly from the retained parent "
                "NH2 constants 1.33 A/119.63 deg/-180.0 deg; O1 renamed to avoid backbone O collision."
            ),
        )
    if method == "oxidation" and parent_key == "C":
        return (
            "ccd_reference",
            "CSO",
            (
                f"SG-O1 internal length/angle/dihedral computed from CCD CSO ideal coordinates "
                f"(fetched {CCD_RETRIEVED}); CSO OD->O1."
            ),
        )
    if method == "oxidation" and parent_key == "M":
        return (
            "template",
            "CCD MHO S=O geometry (adapted dihedral)",
            (
                "S=O length 1.421 A and CG-SD-O angle 109.489 deg taken from CCD MHO ideal coordinates; "
                "dihedral was not used directly because MHO has CB-CG-SD-CE = -179.981 deg while the existing "
                "MetGeo builder places CE at 70.1 deg. O is placed 120 deg from CE about CG-SD "
                "(CB-CG-SD-O = -49.9 deg), so this product is marked template rather than ccd_reference."
            ),
        )
    if method == "phosphorylation":
        return (
            "template",
            "standard phosphate template adapted from CCD SEP/TPO/PTR P-O geometry",
            (
                "Standard phosphate geometry (P-O 1.48/1.60 A, anchor-P-O 109.5 deg, O-P-O 109.5 deg) "
                "anchored to the parent site with standard anchor bond/angle; not individually "
                "CCD-extracted." + localized_carboxyl_note
            ),
        )
    if method == "sulfation":
        if parent_key == "R":
            rotated = "/".join(
                f"{wrap_dihedral(d + ARG_SULFATE_O_ROTATION_DEG):.3f}"
                for d in (-171.465, -38.482, 75.042)
            )
            sulfate_note = (
                "TYS-derived relative O/S geometry (S-O 1.421/1.421/1.522 A; anchor-S-O "
                "106.4/106.4/107.2 deg) is rotated by "
                f"+{ARG_SULFATE_O_ROTATION_DEG:.1f} deg about the NH1-S1 bond (O1/O2/O3 dihedrals "
                f"relative to CZ-NH1-S1 are {rotated} deg instead of TYS "
                "-171.465/-38.482/75.042 deg) to avoid NH2...O2 close contact while retaining "
                "TYS S-O lengths and angles; applied to standard anchor-S bond; anchor bond/angle "
                "not individually CCD-extracted."
            )
        else:
            sulfate_note = (
                "TYS-derived relative O/S geometry (S-O 1.421/1.421/1.522 A; anchor-S-O "
                "106.4/106.4/107.2 deg; dihedrals -171.465/-38.482/75.042 deg) applied to "
                "standard anchor-S bond; anchor bond/angle not individually CCD-extracted."
            )
        return (
            "template",
            "standard sulfate template adapted from CCD TYS S-O geometry",
            sulfate_note + localized_carboxyl_note,
        )
    if method == "acetylation":
        return (
            "template",
            "standard acetyl template adapted from CCD ALY carbonyl geometry",
            (
                "Standard acetyl geometry (X-C1 1.35/1.80 A, C1=O1 1.22 A, C1-C2 1.50 A; "
                "planar O1/C2 at dihedrals 0/180 deg by default) adapted to the parent site; "
                "not individually CCD-extracted." + acyl_orientation_note()
            ),
        )
    if method == "methylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard methyl attachment (O-C 1.43, N-C 1.46, S-C 1.82 A; heteroatom-appropriate angle; "
                "dihedral 180 deg by default); not CCD-extracted."
                + met_sulfonium_note
                + localized_carboxyl_note
            ),
        )
    if method in CH_SUBSTITUENTS:
        info = CH_SITES[(parent_key, site)]
        if info["class"] == "aromatic":
            direction_note = "outward in-plane aromatic missing-H direction derived from parent ring geometry"
        elif info["class"] == "ch2":
            if (parent_key, site) in CH2_ALTERNATE_EPIMER_SITES:
                default_contact = {
                    "D": "OD2 in Asp",
                    "N": "ND2 in Asn",
                    "E": "OE1 in Glu",
                }[parent_key]
                candidate_note = (
                    "the opposite (more positive in the L template) dihedral candidate of the "
                    "two symmetry-related directions was selected to reduce the worst short "
                    "parent-substituent contact; the default epimer's closest parent contact "
                    f"is {default_contact}"
                )
            else:
                candidate_note = (
                    "the more negative dihedral candidate (in the L template) of the two "
                    "symmetry-related directions was selected"
                )
            direction_note = (
                "tetrahedral missing-H direction derived from parent heavy atoms; for this CH2 "
                f"site {candidate_note} (single epimer only; no biological stereospecificity implied)"
            )
        elif info["class"] == "ch":
            direction_note = "unique fourth tetrahedral direction derived from the three parent heavy-atom neighbours"
        else:
            direction_note = "single tetrahedral direction (angle 109.5 deg, dihedral 180 deg) for a methyl carbon"
        subst = CH_SUBSTITUENTS[method]
        length_note = (
            f"C-X length {subst['aromatic'] if info['class'] == 'aromatic' else subst['aliphatic']} A"
        )
        return (
            "template",
            "standard covalent geometry template",
            f"C-H substitution: {direction_note}; {length_note}; not CCD-extracted.",
        )
    if method == "nitration":
        nitro_twist_note = (
            " For Tyr CE1 the locally planar nitro group is twisted 45.0 deg about CE1-N1 out of "
            "the phenyl plane to avoid the ortho-OH O1...OH close contact."
            if (parent_key == "Y" and site == "CE1")
            else ""
        )
        return (
            "template",
            "standard covalent geometry template",
            (
                "Aromatic C-H nitration: N1 along outward in-plane missing-H direction (C-N 1.47 A); "
                "planar O1/O2 in ring plane by default (N-O 1.22 A, C-N-O 118 deg, O-N-O 124 deg); "
                "not CCD-extracted." + nitro_twist_note
            ),
        )
    if method == "ethylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard ethyl geometry (X-C1 1.43/1.47/1.82 A, C1-C2 1.52 A, X-C1-C2 112 deg); "
                "not CCD-extracted." + met_sulfonium_note + localized_carboxyl_note
            ),
        )
    if method == "formylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard formyl geometry (X-C1 1.35/1.78 A, C1=O1 1.22 A, planar X-C1-O1 120 deg); "
                "not CCD-extracted." + acyl_orientation_note()
            ),
        )
    if method == "carboxymethylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard carboxymethyl geometry (X-C1 1.43/1.47/1.82 A, C1-C2 1.52 A, "
                "C2-O1/O2 1.25 A, planar carboxyl); the terminal carboxyl is rotated about "
                "C1-C2 so O1/O2 dihedrals relative to anchor-C1-C2 are 90.0/-90.0 deg (instead "
                "of 0.0/180.0 deg), keeping the carboxyl planar and avoiding anchor...O1 close "
                "contact; not CCD-extracted." + ring_n_torsion_note()
            ),
        )
    if method == "carbamoylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard carbamoyl geometry (X-C1 1.35/1.78 A, C1=O1 1.22 A, C1-N1 1.33 A; "
                "planar O1/N1 at 0/180 deg by default); not CCD-extracted."
                + acyl_orientation_note()
            ),
        )
    if method == "malonylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard malonyl geometry (X-C1 1.35/1.78 A, C1=O1 1.22 A, C1-C2-C3 1.52 A each, "
                "C3-O2/O3 1.25 A, planar carbonyls/carboxyl); the terminal carboxyl is rotated "
                "about C2-C3 so O2/O3 dihedrals relative to C1-C2-C3 are 90.0/-90.0 deg (instead "
                "of 0.0/180.0 deg), keeping the carboxyl planar and raising the minimum O1...O2/O3 "
                "distance to about 3.26 A; not CCD-extracted."
                + acyl_orientation_note()
            ),
        )
    if method == "benzylation":
        return (
            "template",
            "standard covalent geometry template",
            (
                "Standard benzyl geometry (X-C1 1.43/1.47/1.82 A, C1-C2 1.51 A, planar regular phenyl ring "
                "C3..C7 with C-C 1.395 A and 120 deg angles); not CCD-extracted." + ring_n_torsion_note()
            ),
        )
    if method == "sulfhydration":
        return (
            "template",
            "standard covalent geometry template",
            "Standard persulfide geometry (SG-S1 2.05 A, CB-SG-S1 104 deg, CA-CB-SG-S1 180 deg); not CCD-extracted.",
        )
    raise ValueError(f"Missing provenance handler for {parent_key}:{method}")


def alias_provenance(method: str, equivalent_to: str, parent_key: str) -> Tuple[str, str, str]:
    if method == "deamidation":
        std = equivalent_to.upper()
        resname = STANDARD_PDB_NAMES[std]
        parent_resname = STANDARD_PDB_NAMES[parent_key.upper()]
        return (
            "standard_alias",
            std,
            (
                f"Deamidation of {parent_resname} side-chain amide maps to standard {resname} "
                f"({std}); alias product has empty atoms and equivalent_to={equivalent_to!r}."
            ),
        )
    if method == "hydroxylation" and parent_key.upper() == "A":
        std = equivalent_to[0].upper()
        resname = STANDARD_PDB_NAMES[std]
        return (
            "standard_alias",
            std,
            (
                f"Ala CB hydroxylation gives standard {resname} side-chain connectivity; alias product "
                f"has empty atoms and equivalent_to={equivalent_to!r}."
            ),
        )
    raise ValueError(f"Unexpected alias: {parent_key}:{method}")


def _d_notes(notes: str) -> str:
    return (
        notes
        + " D product constructed by mirroring the L product atom list (all dihedrals negated, same "
        "names/refs/lengths/angles) on the D parent backbone."
    )


# ---------------------------------------------------------------------------
# Catalog assembly
# ---------------------------------------------------------------------------
def build_catalog() -> Dict[str, Any]:
    if len(set(L_KEYS)) != 20 or len(set(D_KEYS)) != 19 or "g" in D_KEYS:
        raise AssertionError("Invalid parent key sets")
    if set(D_KEYS) != {ch.lower() for ch in L_KEYS if ch != "G"}:
        raise AssertionError("D parent keys do not match L keys excluding G")
    for method in METHODS_ORDER:
        expected = EXPECTED_METHOD_COUNTS_L[method]
        actual = len(METHOD_SITES_L[method])
        if actual != expected:
            raise AssertionError(f"{method}: expected {expected} L sites, got {actual}")
    if sorted(METHOD_SITES_L) != sorted(METHODS_ORDER):
        raise AssertionError("METHOD_SITES_L and METHODS_ORDER disagree")

    # Parents
    parents: Dict[str, Dict[str, Any]] = {}
    l_specs_by_key: Dict[str, List[Dict[str, Any]]] = {}
    for key in L_KEYS:
        specs = build_parent_specs(key, "L")
        l_specs_by_key[key] = specs
        parents[key] = {
            "key": key,
            "letter": key,
            "chirality": "L",
            "pdb_name": STANDARD_PDB_NAMES[key],
            "sidechain_atoms": specs,
        }
    for key_l in L_KEYS:
        if key_l == "G":
            continue
        key_d = key_l.lower()
        specs_d = [mirror_atom_spec(spec) for spec in l_specs_by_key[key_l]]
        parents[key_d] = {
            "key": key_d,
            "letter": key_d,
            "chirality": "D",
            "pdb_name": STANDARD_PDB_NAMES[key_l],
            "sidechain_atoms": specs_d,
        }

    # Methods
    methods: Dict[str, Dict[str, Any]] = {}
    for method in METHODS_ORDER:
        meta = METHOD_METADATA[method]
        methods[method] = {
            "key": method,
            "description": meta["description"],
            "source": meta["source"],
            "reference_ccd": meta["reference_ccd"],
            "notes": meta["notes"],
        }

    # Products: build L, then mirror to D, then assign PDB codes.
    products: Dict[str, Dict[str, Any]] = {}
    l_novel_keys: List[str] = []
    d_novel_keys: List[str] = []
    for method in METHODS_ORDER:
        for parent_l, site in METHOD_SITES_L[method].items():
            key_l = f"{parent_l}:{method}"
            if key_l in ALIASES:
                equiv_l, pdb_l = ALIASES[key_l]
                mode, reference, notes = alias_provenance(method, equiv_l, parent_l)
                products[key_l] = {
                    "key": key_l,
                    "parent": parent_l,
                    "method": method,
                    "chirality": "L",
                    "site": site,
                    "pdb_name": pdb_l,
                    "atoms": [],
                    "equivalent_to": equiv_l,
                    "provenance": {"mode": mode, "reference": reference, "notes": notes},
                }
                parent_d = parent_l.lower()
                key_d = f"{parent_d}:{method}"
                equiv_d = equiv_l.lower()
                pdb_d = STANDARD_PDB_NAMES[equiv_l.upper()]
                mode_d, reference_d, notes_d = alias_provenance(method, equiv_d, parent_d)
                products[key_d] = {
                    "key": key_d,
                    "parent": parent_d,
                    "method": method,
                    "chirality": "D",
                    "site": site,
                    "pdb_name": pdb_d,
                    "atoms": [],
                    "equivalent_to": equiv_d,
                    "provenance": {"mode": mode_d, "reference": reference_d, "notes": notes_d},
                }
            else:
                atoms_l = build_L_product_atoms(parent_l, method, site, l_specs_by_key[parent_l])
                mode_l, ref_l, notes_l = product_provenance(parent_l, method, site)
                products[key_l] = {
                    "key": key_l,
                    "parent": parent_l,
                    "method": method,
                    "chirality": "L",
                    "site": site,
                    "pdb_name": "",
                    "atoms": atoms_l,
                    "equivalent_to": None,
                    "provenance": {"mode": mode_l, "reference": ref_l, "notes": notes_l},
                }
                l_novel_keys.append(key_l)

                parent_d = parent_l.lower()
                key_d = f"{parent_d}:{method}"
                atoms_d = [mirror_atom_spec(spec) for spec in atoms_l]
                products[key_d] = {
                    "key": key_d,
                    "parent": parent_d,
                    "method": method,
                    "chirality": "D",
                    "site": site,
                    "pdb_name": "",
                    "atoms": atoms_d,
                    "equivalent_to": None,
                    "provenance": {
                        "mode": mode_l,
                        "reference": ref_l,
                        "notes": _d_notes(notes_l),
                    },
                }
                d_novel_keys.append(key_d)

    # Deterministic PDB names: sorted novel keys, Q + base36 index for L,
    # R + base36 index for D.
    l_novel_keys.sort()
    d_novel_keys.sort()
    if len(l_novel_keys) != 192 or len(d_novel_keys) != 192:
        raise AssertionError("Expected 192 novel L and 192 novel D products")
    base36_digits = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    for prefix, keys in (("Q", l_novel_keys), ("R", d_novel_keys)):
        for index, key in enumerate(keys):
            if index >= 36 * 36:
                raise AssertionError("Base36 PDB name capacity exceeded")
            code = prefix + base36_digits[index // 36] + base36_digits[index % 36]
            products[key]["pdb_name"] = code

    # Order product keys in method order, L parent order then D parent order.
    ordered_products: Dict[str, Dict[str, Any]] = {}
    for method in METHODS_ORDER:
        for parent_l in L_KEYS:
            if parent_l not in METHOD_SITES_L[method]:
                continue
            key_l = f"{parent_l}:{method}"
            ordered_products[key_l] = products[key_l]
            if parent_l != "G":
                key_d = f"{parent_l.lower()}:{method}"
                ordered_products[key_d] = products[key_d]

    if len(parents) != 39 or len(methods) != 20 or len(ordered_products) != 390:
        raise AssertionError("Unexpected catalog counts")
    if len(ALIASES) != 6:
        raise AssertionError("Expected exactly 6 aliases")
    if len(ordered_products) != len(set(ordered_products)):
        raise AssertionError("Duplicate product keys")

    sources = {
        "parent_geometry": (
            "Existing PeptideConstructor/Geometry.py and PeptideConstructor/PeptideBuilder.py standard "
            "geometry; parent side-chain build trees replicate the existing make* functions exactly. "
            "Parent Lys/Tyr/Trp/Leu side-chain geometry in Geometry.py was corrected using wwPDB CCD "
            "parent ideal internal geometry (LYS, TYR, TRP, LEU; fetched in memory) as the geometric "
            "reference: Lys CE-NZ/CD-CE lengths and CD-CE-NZ angle; symmetric planar Tyr ring and "
            "CZ-OH 1.36 A; regularized planar fused indole ring in Trp with five-ring lengths/angles "
            "based on CCD TRP ideal coordinates and a regular 1.39 A/120 deg benzene ring; Leu "
            "CB-CG-CD1/CD2 angles 109.5/109.5008 deg and CA-CB-CG-CD1/CD2 dihedrals "
            "179.9853/-59.9229 deg from the CCD LEU ideal internal geometry, giving tetrahedral "
            "CD1-CG-CD2 109.52 deg and an N...CD2 1-5 contact of about 3.50 A. Backbone geometry and "
            "all other parent geometries are unchanged."
        ),
        "parent_connectivity": (
            "Standard PDB three-letter names and side-chain heavy-atom names follow wwPDB CCD standard "
            "components (" + ", ".join(PARENT_CCD_COMPONENTS) + "). Standard CCD CIF files can be fetched "
            "in memory from https://files.rcsb.org/ligands/view/<CCD_ID>.cif for connectivity checks "
            "(optional --verify-ccd); no raw CCD files are stored."
        ),
        "ccd_reference_url_template": CCD_URL_TEMPLATE,
        "ccd_reference_retrieved": CCD_RETRIEVED,
        "ccd_reference_components": CCD_REFERENCE_COMPONENTS,
        "ccd_reference_usage": (
            "CCD ideal coordinates were fetched in memory on 2026-12-18 and used to compute the embedded "
            "internal length/angle/dihedral constants for SEP, TPO, PTR, TYS, ALY, MLY, CSO, MHO and CIR, "
            "and as the geometric reference for the corrected LYS/TYR/TRP/LEU parent side-chain geometry "
            "recorded in Geometry.py (parent entries do not carry ccd_reference provenance). CCD-derived "
            "values for products are used only for the products/methods marked ccd_reference or noted as "
            "adapting a named CCD component; for CIR only the CZ-O1 geometry (O7~O1) is taken from the "
            "CCD ideal coordinates, with CIR connectivity CA-C3-C4-C5-N6-C7(=O7)-N8 mapped to parent Arg "
            "as C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2 and the O7 internal dihedral derived "
            "from the bonded C5-N6-C7-O7 reference (= parent CD-NE-CZ-O1), while the retained parent Arg "
            "NH2 keeps the parent-provided constants (geometrically equivalent to CCD CIR N8 whose rounded "
            "constants are 1.347 A/119.959 deg/-179.990 deg); all other product/modification numeric "
            "parameters are explicit standard covalent geometry templates and are not claimed as "
            "CCD-extracted."
        ),
        "standard_geometry_note": (
            "Heteroatom additions, C-H substitution directions, halogen/nitro geometries, and standard "
            "phosphate/sulfate/acetate/methyl/malonyl/benzyl templates not marked ccd_reference are "
            "explicit standard covalent geometry templates embedded in scripts/build_residue_library.py. "
            "Product-localized Asp/Glu O-linked carboxyl geometry, malonyl terminal-carboxyl rotation, "
            "template anchor angles/torsions, Met sulfonium geometry and the Tyr nitro twist are "
            "explicit template refinements documented in each product's provenance notes."
        ),
        "pdb_name_scheme": (
            "Novel L products sorted by product key receive Q + 2-character uppercase base36 index "
            "(Q00..Q5B, 192 products); novel D products receive R + 2-character uppercase base36 index "
            "(R00..R5B, 192 products). Alias products use standard PDB names ASP/GLU/SER and have "
            "equivalent_to set."
        ),
        "generator": "scripts/build_residue_library.py",
        "generated_at": GENERATED_AT,
    }

    catalog = {
        "schema_version": 1,
        "generated_at": GENERATED_AT,
        "sources": sources,
        "parents": parents,
        "methods": methods,
        "products": ordered_products,
    }
    return catalog


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------
def _check_spec_list(
    specs: Sequence[Dict[str, Any]],
    placed: set,
    context: str,
) -> None:
    local_placed = set(placed)
    for spec in specs:
        if set(spec.keys()) != {"name", "element", "refs", "length", "angle", "dihedral"}:
            raise AssertionError(f"{context}: AtomSpec keys mismatch for {spec.get('name')}")
        name = spec["name"]
        if not (1 <= len(name) <= 4) or name in BACKBONE_NAMES:
            raise AssertionError(f"{context}: invalid atom name {name!r}")
        if name in local_placed:
            raise AssertionError(f"{context}: duplicate atom name {name!r}")
        if spec["element"] not in ALLOWED_ELEMENTS:
            raise AssertionError(f"{context}: invalid element {spec['element']!r}")
        refs = spec["refs"]
        if len(refs) != 3 or any(ref not in local_placed for ref in refs):
            raise AssertionError(f"{context}: invalid refs {refs} for {name}")
        if not (0.9 <= spec["length"] <= 2.6):
            raise AssertionError(f"{context}: bond length out of range for {name}")
        if not (60.0 <= spec["angle"] <= 180.0):
            raise AssertionError(f"{context}: angle out of range for {name}")
        if not (-180.0 <= spec["dihedral"] <= 180.0):
            raise AssertionError(f"{context}: dihedral out of range for {name}")
        local_placed.add(name)


def _min_pair_distance(coords: Dict[str, np.ndarray]) -> float:
    names = list(coords)
    minimum = float("inf")
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            dist = float(np.linalg.norm(coords[names[i]] - coords[names[j]]))
            if dist < minimum:
                minimum = dist
    return minimum


def validate_catalog(catalog: Dict[str, Any]) -> Dict[str, Any]:
    parents = catalog["parents"]
    methods = catalog["methods"]
    products = catalog["products"]

    expected_parent_keys = set(L_KEYS) | set(D_KEYS)
    if set(parents) != expected_parent_keys:
        raise AssertionError("Parent key set mismatch")
    if set(methods) != set(METHODS_ORDER):
        raise AssertionError("Method key set mismatch")
    if len(products) != 390:
        raise AssertionError("Expected 390 products")

    parent_max_error_l = 0.0
    parent_max_error_d = 0.0
    for key, parent in parents.items():
        if parent["key"] != key or parent["letter"] != key:
            raise AssertionError(f"Parent key/letter mismatch: {key}")
        expected_chirality = "L" if key.isupper() else "D"
        if parent["chirality"] != expected_chirality:
            raise AssertionError(f"Parent chirality mismatch: {key}")
        upper = key.upper()
        if parent["pdb_name"] != STANDARD_PDB_NAMES[upper]:
            raise AssertionError(f"Parent pdb_name mismatch: {key}")
        specs = parent["sidechain_atoms"]
        _check_spec_list(specs, set(BACKBONE_NAMES), f"parent {key}")
        if upper == "G" and specs:
            raise AssertionError("Gly parent must have empty sidechain_atoms")
        rebuilt = build_sidechain_coords(key, specs)
        reference = all_builder_coords(key)
        for spec in specs:
            err = float(np.linalg.norm(rebuilt[spec["name"]] - reference[spec["name"]]))
            if upper == "G":
                continue
            if expected_chirality == "L":
                parent_max_error_l = max(parent_max_error_l, err)
            else:
                parent_max_error_d = max(parent_max_error_d, err)
            if err > 1e-6:
                raise AssertionError(f"Parent reconstruction error too large for {key}:{spec['name']} = {err}")
        if _min_pair_distance(rebuilt) < 0.6:
            raise AssertionError(f"Parent atom clash in {key}")

    # Products
    aliases_seen = set()
    novel_l = 0
    novel_d = 0
    for key, product in products.items():
        parent_key = product["parent"]
        method = product["method"]
        if key != f"{parent_key}:{method}":
            raise AssertionError(f"Product key mismatch: {key}")
        if parent_key not in parents:
            raise AssertionError(f"Unknown parent in product {key}")
        expected_chirality = "L" if parent_key.isupper() else "D"
        if product["chirality"] != expected_chirality:
            raise AssertionError(f"Product chirality mismatch: {key}")
        if parent_key.upper() == "G":
            raise AssertionError("Gly must have no products")
        if method not in methods:
            raise AssertionError(f"Unknown method in product {key}")
        if METHOD_SITES_L[method].get(parent_key.upper()) != product["site"]:
            raise AssertionError(f"Site mismatch for {key}")
        if set(product.keys()) != {
            "key", "parent", "method", "chirality", "site", "pdb_name",
            "atoms", "equivalent_to", "provenance",
        }:
            raise AssertionError(f"Product record keys mismatch for {key}")
        prov = product["provenance"]
        if set(prov.keys()) != {"mode", "reference", "notes"}:
            raise AssertionError(f"Provenance keys mismatch for {key}")
        if prov["mode"] not in {"template", "ccd_reference", "standard_alias"}:
            raise AssertionError(f"Invalid provenance mode for {key}: {prov['mode']}")
        if not isinstance(prov["reference"], str) or not isinstance(prov["notes"], str):
            raise AssertionError(f"Provenance reference/notes must be strings for {key}")

        if key in ALIASES:
            aliases_seen.add(key)
            equiv_expected, pdb_expected = ALIASES[key]
            if product["equivalent_to"] != equiv_expected:
                raise AssertionError(f"Alias target mismatch for {key}")
            if product["pdb_name"] != pdb_expected:
                raise AssertionError(f"Alias pdb_name mismatch for {key}")
            if product["atoms"] != []:
                raise AssertionError(f"Alias atoms must be empty for {key}")
            if prov["mode"] != "standard_alias":
                raise AssertionError(f"Alias mode must be standard_alias for {key}")
            continue
        if product["equivalent_to"] is not None:
            raise AssertionError(f"Non-alias product has equivalent_to: {key}")
        if product["chirality"] == "L":
            novel_l += 1
        else:
            novel_d += 1

        specs = product["atoms"]
        _check_spec_list(specs, set(BACKBONE_NAMES), f"product {key}")
        rebuilt = build_sidechain_coords(parent_key, specs)
        for name, coord in rebuilt.items():
            if not np.all(np.isfinite(coord)):
                raise AssertionError(f"Non-finite coordinate in {key}:{name}")
        if _min_pair_distance(rebuilt) < 0.6:
            raise AssertionError(f"Atom clash (<0.6 A) in {key}")
        if not product["pdb_name"]:
            raise AssertionError(f"Missing pdb_name for {key}")

    if aliases_seen != set(ALIASES):
        raise AssertionError(f"Alias set mismatch: {sorted(aliases_seen)}")
    if novel_l != 192 or novel_d != 192:
        raise AssertionError(f"Expected 192 novel L and 192 novel D products, got {novel_l}/{novel_d}")

    # PDB name scheme
    novel_l_keys = sorted(
        k for k, p in products.items()
        if p["chirality"] == "L" and p["equivalent_to"] is None
    )
    novel_d_keys = sorted(
        k for k, p in products.items()
        if p["chirality"] == "D" and p["equivalent_to"] is None
    )
    base36_digits = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    for prefix, keys in (("Q", novel_l_keys), ("R", novel_d_keys)):
        for index, key in enumerate(keys):
            expected = prefix + base36_digits[index // 36] + base36_digits[index % 36]
            if products[key]["pdb_name"] != expected:
                raise AssertionError(f"PDB name mismatch for {key}: {products[key]['pdb_name']} != {expected}")
    all_novel_names = [products[k]["pdb_name"] for k in novel_l_keys + novel_d_keys]
    if len(set(all_novel_names)) != 384:
        raise AssertionError("Novel PDB names are not unique")
    for name in all_novel_names:
        if not re.fullmatch(r"[QR][0-9A-Z]{2}", name):
            raise AssertionError(f"Invalid novel PDB name: {name}")

    # D/L mirror relationship for all non-alias pairs
    max_mirror_error = 0.0
    for key_l, product_l in products.items():
        if product_l["chirality"] != "L" or product_l["equivalent_to"] is not None:
            continue
        key_d = f"{product_l['parent'].lower()}:{product_l['method']}"
        if key_d not in products:
            raise AssertionError(f"Missing D partner for {key_l}")
        product_d = products[key_d]
        if len(product_l["atoms"]) != len(product_d["atoms"]):
            raise AssertionError(f"Atom count mismatch for D partner {key_l}")
        for spec_l, spec_d in zip(product_l["atoms"], product_d["atoms"]):
            if spec_l["name"] != spec_d["name"] or spec_l["element"] != spec_d["element"]:
                raise AssertionError(f"D/L name/element mismatch for {key_l}/{key_d}")
            if spec_l["refs"] != spec_d["refs"]:
                raise AssertionError(f"D/L refs mismatch for {key_l}/{key_d}")
            if abs(spec_l["length"] - spec_d["length"]) > 1e-9 or abs(spec_l["angle"] - spec_d["angle"]) > 1e-9:
                raise AssertionError(f"D/L length/angle mismatch for {key_l}/{key_d}")
            diff = (spec_d["dihedral"] + spec_l["dihedral"]) % 360.0
            if min(diff, 360.0 - diff) > 1e-6:
                raise AssertionError(f"D/L dihedral mirror mismatch for {key_l}/{key_d}:{spec_l['name']}")
        coords_l = build_sidechain_coords(product_l["parent"], product_l["atoms"])
        coords_d = build_sidechain_coords(product_d["parent"], product_d["atoms"])
        for spec in product_l["atoms"]:
            name = spec["name"]
            mirrored_l = np.array([coords_l[name][0], coords_l[name][1], -coords_l[name][2]])
            err = float(np.linalg.norm(coords_d[name] - mirrored_l))
            max_mirror_error = max(max_mirror_error, err)
            if err > 1e-4:
                raise AssertionError(
                    f"D/L mirror coordinate mismatch for {key_l}/{name}: {err}"
                )

    return {
        "parent_max_error_l": parent_max_error_l,
        "parent_max_error_d": parent_max_error_d,
        "max_mirror_error": max_mirror_error,
        "products": len(products),
        "novel_l": novel_l,
        "novel_d": novel_d,
        "aliases": len(aliases_seen),
    }


# ---------------------------------------------------------------------------
# Optional CCD verification (network optional; never writes extra files)
# ---------------------------------------------------------------------------
def _fetch_ccd_cif(ccd_id: str) -> str:
    url = CCD_URL_TEMPLATE.format(ccd_id=ccd_id)
    with urllib.request.urlopen(url, timeout=30) as response:
        return response.read().decode("utf-8", "replace")


def _parse_ccd_atoms_and_bonds(text: str) -> Tuple[Dict[str, Dict[str, Any]], List[Tuple[str, str]]]:
    lines = text.splitlines()
    atoms: Dict[str, Dict[str, Any]] = {}
    bonds: List[Tuple[str, str]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        headers: List[str] = []
        while i < len(lines) and lines[i].strip().startswith("_"):
            headers.append(lines[i].strip())
            i += 1
        rows: List[List[str]] = []
        while i < len(lines):
            s = lines[i].strip()
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                break
            toks = re.findall(r'"[^"]*"|\'[^\']*\'|\S+', s)
            rows.append([t.strip("\"'") for t in toks])
            i += 1
        if not headers:
            continue
        cols = [h.split(".")[1] for h in headers]
        if headers[0].startswith("_chem_comp_atom."):
            for row in rows:
                if len(row) != len(cols):
                    continue
                rec = dict(zip(cols, row))
                try:
                    atoms[rec["atom_id"]] = {
                        "element": rec["type_symbol"].upper(),
                        "coord": np.array(
                            [
                                float(rec["pdbx_model_Cartn_x_ideal"]),
                                float(rec["pdbx_model_Cartn_y_ideal"]),
                                float(rec["pdbx_model_Cartn_z_ideal"]),
                            ]
                        ),
                    }
                except (KeyError, ValueError):
                    continue
        elif headers[0].startswith("_chem_comp_bond."):
            for row in rows:
                if len(row) != len(cols):
                    continue
                rec = dict(zip(cols, row))
                bonds.append((rec["atom_id_1"], rec["atom_id_2"]))
    return atoms, bonds


def verify_ccd_references() -> Dict[str, Any]:
    """Fetch CCD CIFs in memory and verify embedded constants/connectivity."""
    import urllib.error

    cache: Dict[str, Tuple[Dict[str, Dict[str, Any]], List[Tuple[str, str]]]] = {}

    def load(ccd_id: str) -> Tuple[Dict[str, Dict[str, Any]], List[Tuple[str, str]]]:
        if ccd_id not in cache:
            cache[ccd_id] = _parse_ccd_atoms_and_bonds(_fetch_ccd_cif(ccd_id))
        return cache[ccd_id]

    max_len_err = 0.0
    max_angle_err = 0.0
    max_dih_err = 0.0
    checked = 0
    for ccd_id, data in CCD_REFERENCE_VALUES.items():
        atoms, _ = load(ccd_id)
        for label, (a, b, c, d, exp_l, exp_ang, exp_dih) in data["atoms"].items():
            missing = [name for name in (a, b, c, d) if name not in atoms]
            if missing:
                raise AssertionError(f"CCD {ccd_id} missing atoms {missing} for {label}")
            ca, cb, cc, cd = (atoms[name]["coord"] for name in (a, b, c, d))
            length = float(np.linalg.norm(cd - cc))
            ang = angle_deg(cb, cc, cd)
            dih = dihedral_deg(ca, cb, cc, cd)
            max_len_err = max(max_len_err, abs(length - exp_l))
            max_angle_err = max(max_angle_err, abs(ang - exp_ang))
            dih_diff = abs((dih - exp_dih + 180.0) % 360.0 - 180.0)
            max_dih_err = max(max_dih_err, dih_diff)
            if abs(length - exp_l) > 0.02 or abs(ang - exp_ang) > 0.2 or dih_diff > 0.2:
                raise AssertionError(
                    f"CCD {ccd_id} {label} mismatch: length {length:.3f}/{exp_l}, "
                    f"angle {ang:.3f}/{exp_ang}, dihedral {dih:.3f}/{exp_dih}"
                )
            checked += 1

    parent_atom_checks = 0
    for key in L_KEYS:
        ccd_id = STANDARD_PDB_NAMES[key]
        atoms, bonds = load(ccd_id)
        ccd_sidechain = {
            name for name, info in atoms.items()
            if info["element"] != "H" and name not in set(BACKBONE_NAMES) | {"OXT"}
        }
        expected_sidechain = {spec["name"] for spec in build_parent_specs(key, "L")}
        if ccd_sidechain != expected_sidechain:
            raise AssertionError(
                f"Standard CCD {ccd_id} sidechain names {sorted(ccd_sidechain)} != {sorted(expected_sidechain)}"
            )
        heavy_bonds = {
            frozenset((a, b)) for a, b in bonds
            if a in ccd_sidechain and b in ccd_sidechain
        }
        # All build-tree parent bonds (refC is the bonded anchor) must be present.
        for spec in build_parent_specs(key, "L"):
            ref_c = spec["refs"][2]
            if ref_c not in BACKBONE_NAMES:
                bond = frozenset((spec["name"], ref_c))
                if bond not in heavy_bonds:
                    raise AssertionError(f"CCD {ccd_id} missing parent bond {spec['name']}-{ref_c}")
            parent_atom_checks += 1
    return {
        "ccd_geometry_checks": checked,
        "max_length_error": max_len_err,
        "max_angle_error": max_angle_err,
        "max_dihedral_error": max_dih_err,
        "parent_connectivity_atoms_checked": parent_atom_checks,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify-ccd",
        action="store_true",
        help="Optionally fetch CCD CIFs in memory and verify embedded reference values/stoichiometry.",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Build and validate catalog in memory without writing the JSON file.",
    )
    args = parser.parse_args(argv)

    catalog = build_catalog()
    summary = validate_catalog(catalog)
    if args.verify_ccd:
        ccd_summary = verify_ccd_references()
        summary.update(ccd_summary)
    if not args.check_only:
        OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        with OUTPUT_PATH.open("w", encoding="utf-8") as handle:
            json.dump(catalog, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
    print(json.dumps({"output": str(OUTPUT_PATH), "validation": summary}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
