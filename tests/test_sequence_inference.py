"""Tests for structure-to-sequence inference and cap metadata helpers.

All temporary files are created in an auto-cleaned directory inside the
tests directory.
"""

import math
import pathlib
import tempfile

import numpy as np
import pytest
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from PeptideConstructor import (
    ResidueCatalog,
    build_multi_chain,
    build_peptide,
    insert_residues,
    validate_structure,
)
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.io import (
    infer_cap_info,
    infer_chain_metadata,
    infer_sequence_tokens,
    parse_structure,
    structure_to_text,
)
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec

TESTS_DIR = pathlib.Path(__file__).resolve().parent
CCD_FIXTURES = TESTS_DIR / "ccd_fixtures"
OREF_SPEC = ResidueSpec(
    key="custom:OREF",
    pdb_name="ORE",
    parent="A",
    chirality="L",
    method="custom",
    site="O",
    atoms=(
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
        AtomSpec("X1", "C", ("CA", "C", "O"), 1.4, 110.0, 180.0),
        AtomSpec("X2", "C", ("O", "X1", "C"), 1.5, 109.5, 120.0),
    ),
)
CHIRAL_SPEC = ResidueSpec(
    key="custom:CHIR",
    pdb_name="CHR",
    parent="A",
    chirality="L",
    method="custom",
    site="CB",
    atoms=(
        AtomSpec(
            "CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686
        ),
    ),
)
NO_CB_SPEC = ResidueSpec(
    key="custom:NOCB",
    pdb_name="NOC",
    parent="A",
    chirality="L",
    method="custom",
    site="X1",
    atoms=(
        AtomSpec("X1", "C", ("N", "C", "CA"), 1.5, 109.5, 120.0),
    ),
)


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield pathlib.Path(directory)


@pytest.fixture
def custom_catalog():
    return ResidueCatalog(custom_specs={"OREF": OREF_SPEC})


@pytest.fixture
def chiral_catalog():
    return ResidueCatalog(
        custom_specs={"CHIR": CHIRAL_SPEC, "NOCB": NO_CB_SPEC}
    )


def single_chain_structure(*residues, chain_id="A", model_id=0):
    structure = Structure("X")
    model = Model(model_id)
    chain = Chain(chain_id)
    for residue in residues:
        chain.add(residue)
    model.add(chain)
    structure.add(model)
    return structure


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id].child_list)


def test_infer_standard_L_sequence_and_metadata():
    sequence = "ACDEFGHIKLMNPQRSTVWY"
    structure = build_peptide(sequence)

    tokens = infer_sequence_tokens(structure)

    assert tokens == list(sequence)
    assert infer_sequence_tokens(
        structure, include_caps=True
    ) == list(sequence)
    assert validate_structure(
        structure, sequence=tokens
    ).issues == []

    metadata = infer_chain_metadata(structure)
    assert metadata == {
        "model_id": 0,
        "chain_id": "A",
        "sequence_tokens": list(sequence),
        "capped_tokens": list(sequence),
        "n_cap": None,
        "c_cap": None,
        "caps": [],
        "capped": False,
    }


def test_infer_standard_D_sequence_and_glycine_default():
    uppercase = "ACDEFGHIKLMNPQRSTVWY"
    lowercase = uppercase.lower()
    l_structure = build_peptide(uppercase)
    d_structure = build_peptide(lowercase)

    l_tokens = infer_sequence_tokens(l_structure)
    d_tokens = infer_sequence_tokens(d_structure)

    assert l_tokens == list(uppercase)
    expected_d = [
        "G" if letter == "g" else letter for letter in lowercase
    ]
    assert d_tokens == expected_d
    assert d_tokens.count("G") == 1
    assert all(
        token.islower()
        for token in d_tokens
        if token.upper() != "G"
    )
    assert validate_structure(
        l_structure, sequence=l_tokens
    ).issues == []
    # D-Gly and L-Gly have identical heavy-atom coordinates; the documented
    # default token is uppercase "G".
    assert infer_sequence_tokens(build_peptide("g")) == ["G"]
    assert infer_sequence_tokens(build_peptide("ag")) == ["a", "G"]
    assert infer_sequence_tokens(build_peptide("AG")) == ["A", "G"]

    # Individual D residues are inferred as lowercase from coordinates.
    for letter in uppercase:
        if letter == "G":
            continue
        d_single = build_peptide(letter.lower())
        assert infer_sequence_tokens(d_single) == [letter.lower()]
        l_single = build_peptide(letter)
        assert infer_sequence_tokens(l_single) == [letter]


def test_infer_caps_excluded_included_and_cap_info():
    capped = build_peptide("AG", cap=1)
    assert infer_sequence_tokens(capped) == ["A", "G"]
    assert infer_sequence_tokens(
        capped, include_caps=True
    ) == ["ACE", "A", "G", "NME"]
    assert infer_cap_info(capped) == {
        "n_cap": "ACE",
        "c_cap": "NME",
        "caps": ["ACE", "NME"],
        "capped": True,
    }
    metadata = infer_chain_metadata(capped)
    assert metadata["sequence_tokens"] == ["A", "G"]
    assert metadata["capped_tokens"] == [
        "ACE",
        "A",
        "G",
        "NME",
    ]
    assert metadata["n_cap"] == "ACE"
    assert metadata["c_cap"] == "NME"
    assert metadata["caps"] == ["ACE", "NME"]
    assert metadata["capped"] is True

    n_capped = build_peptide("AG", cap=2)
    assert infer_sequence_tokens(n_capped) == ["A", "G"]
    assert infer_sequence_tokens(
        n_capped, include_caps=True
    ) == ["ACE", "A", "G"]
    assert infer_cap_info(n_capped) == {
        "n_cap": "ACE",
        "c_cap": None,
        "caps": ["ACE"],
        "capped": True,
    }

    c_capped = build_peptide("AG", cap=3)
    assert infer_sequence_tokens(c_capped) == ["A", "G"]
    assert infer_sequence_tokens(
        c_capped, include_caps=True
    ) == ["A", "G", "NME"]
    assert infer_cap_info(c_capped) == {
        "n_cap": None,
        "c_cap": "NME",
        "caps": ["NME"],
        "capped": True,
    }

    uncapped = build_peptide("AG")
    assert infer_cap_info(uncapped) == {
        "n_cap": None,
        "c_cap": None,
        "caps": [],
        "capped": False,
    }


def test_infer_library_alias_custom_and_pdb_reload(
    custom_catalog, temp_dir
):
    library = build_peptide(["A", "S:phosphorylation", "K"])
    library_tokens = infer_sequence_tokens(library)
    assert library_tokens == ["A", "S:phosphorylation", "K"]
    assert validate_structure(
        library, sequence=library_tokens
    ).issues == []
    library_path = temp_dir / "library.pdb"
    library_path.write_text(
        structure_to_text(library, "pdb"), encoding="utf-8"
    )
    assert infer_sequence_tokens(
        parse_structure(library_path)
    ) == library_tokens

    # Library aliases build their equivalent standard residue and therefore
    # infer as that standard one-letter code.
    alias = build_peptide(["A", "A:hydroxylation", "G"])
    alias_tokens = infer_sequence_tokens(alias)
    assert alias_tokens == ["A", "S", "G"]
    assert [residue.get_resname() for residue in chain_residues(alias)] == [
        "ALA",
        "SER",
        "GLY",
    ]

    custom = build_peptide(
        ["A", "custom:OREF", "G"], catalog=custom_catalog
    )
    expected_custom = ["A", "custom:OREF", "G"]
    assert infer_sequence_tokens(
        custom, catalog=custom_catalog
    ) == expected_custom
    # In-memory spec markers still work without a catalog.
    assert infer_sequence_tokens(custom) == expected_custom
    assert validate_structure(
        custom, sequence=expected_custom, catalog=custom_catalog
    ).issues == []

    pdb_path = temp_dir / "custom.pdb"
    pdb_path.write_text(
        structure_to_text(custom, "pdb"), encoding="utf-8"
    )
    reloaded = parse_structure(pdb_path)
    assert infer_sequence_tokens(
        reloaded, catalog=custom_catalog
    ) == expected_custom
    with pytest.raises(ValueError) as error_info:
        infer_sequence_tokens(reloaded)
    message = str(error_info.value)
    assert "ORE" in message
    assert "(' ', 2, ' ')" in message
    assert "catalog" in message

    cif_path = temp_dir / "custom.cif"
    cif_path.write_text(
        structure_to_text(custom, "mmcif"), encoding="utf-8"
    )
    cif_reloaded = parse_structure(cif_path)
    assert infer_sequence_tokens(
        cif_reloaded, catalog=custom_catalog
    ) == expected_custom
    with pytest.raises(ValueError):
        infer_sequence_tokens(cif_reloaded)


def test_infer_ccd_resolved_and_reload(custom_catalog, temp_dir):
    catalog = ResidueCatalog(
        ccd_provider=CCDProvider(
            cache_dir=CCD_FIXTURES, offline=True
        )
    )
    # Resolution is explicit; infer_sequence_tokens itself never fetches CCD
    # components and delegates cached/resolved lookup to the catalog.
    kind, spec = catalog.resolve_key("ccd:SEP")
    assert kind == "spec"
    assert spec.key == "ccd:SEP"
    structure = build_peptide(
        ["A", "ccd:SEP", "G"], catalog=catalog
    )
    expected = ["A", "ccd:SEP", "G"]
    assert infer_sequence_tokens(
        structure, catalog=catalog
    ) == expected
    # In-memory residue-spec markers preserve the token even without a
    # catalog.
    assert infer_sequence_tokens(structure) == expected
    assert validate_structure(
        structure, sequence=expected, catalog=catalog
    ).issues == []

    pdb_path = temp_dir / "ccd.pdb"
    pdb_path.write_text(
        structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    reloaded = parse_structure(pdb_path)
    assert infer_sequence_tokens(
        reloaded, catalog=catalog
    ) == expected
    with pytest.raises(ValueError) as error_info:
        infer_sequence_tokens(reloaded)
    assert "SEP" in str(error_info.value)
    assert "(' ', 2, ' ')" in str(error_info.value)

    cif_path = temp_dir / "ccd.cif"
    cif_path.write_text(
        structure_to_text(structure, "mmcif"), encoding="utf-8"
    )
    cif_reloaded = parse_structure(cif_path)
    assert infer_sequence_tokens(
        cif_reloaded, catalog=catalog
    ) == expected
    # A fresh catalog with the same offline provider cache can recognize the
    # cached CCD component lazily through spec_for_pdb_name, without a
    # network fetch or an explicit resolve_key call.
    fresh_cached_catalog = ResidueCatalog(
        ccd_provider=CCDProvider(
            cache_dir=CCD_FIXTURES, offline=True
        )
    )
    assert infer_sequence_tokens(
        reloaded, catalog=fresh_cached_catalog
    ) == expected


def test_infer_unknown_hetero_missing_backbone_and_ambiguous(
    custom_catalog, chiral_catalog
):
    # Unknown residue name.
    unknown = single_chain_structure(
        Residue((" ", 1, " "), "XYZ", "    ")
    )
    with pytest.raises(ValueError) as error_info:
        infer_sequence_tokens(unknown)
    message = str(error_info.value)
    assert "XYZ" in message
    assert "(' ', 1, ' ')" in message

    # Hetero residue (including a hetero-flagged standard name).
    hetero = single_chain_structure(
        Residue(("H_ALA", 1, " "), "ALA", "    ")
    )
    with pytest.raises(ValueError, match="hetero") as error_info:
        infer_sequence_tokens(hetero)
    assert "ALA" in str(error_info.value)
    assert "('H_ALA', 1, ' ')" in str(error_info.value)
    hetero_unknown = single_chain_structure(
        Residue(("H_XYZ", 3, "A"), "XYZ", "    ")
    )
    with pytest.raises(ValueError, match="hetero"):
        infer_sequence_tokens(hetero_unknown)

    # Missing backbone atoms for standard residues.
    for atom_name in ("N", "CA", "C", "O"):
        missing = build_peptide("AK")
        del chain_residues(missing)[1][atom_name]
        with pytest.raises(ValueError) as error_info:
            infer_sequence_tokens(missing)
        message = str(error_info.value)
        assert "LYS" in message
        assert "(' ', 2, ' ')" in message
        assert atom_name in message

    # Missing CB on a non-glycine standard residue is ambiguous chirality;
    # GLY without CB still infers as "G".
    missing_cb = build_peptide("AK")
    del chain_residues(missing_cb)[1]["CB"]
    with pytest.raises(ValueError) as error_info:
        infer_sequence_tokens(missing_cb)
    assert "LYS" in str(error_info.value)
    assert "CB" in str(error_info.value)
    assert infer_sequence_tokens(build_peptide("G")) == ["G"]

    # Coplanar CB gives a zero signed volume: ambiguous chirality.
    coplanar = build_peptide("AK")
    lysine = chain_residues(coplanar)[1]
    n_coord = np.asarray(lysine["N"].coord, dtype=float)
    ca_coord = np.asarray(lysine["CA"].coord, dtype=float)
    c_coord = np.asarray(lysine["C"].coord, dtype=float)
    coplanar_cb = ca_coord + (n_coord - ca_coord) + (c_coord - ca_coord)
    lysine["CB"].set_coord(coplanar_cb)
    with pytest.raises(ValueError) as error_info:
        infer_sequence_tokens(coplanar)
    message = str(error_info.value)
    assert "ambiguous" in message
    assert "LYS" in message
    assert "(' ', 2, ' ')" in message

    # Spec residue with CB: matching chirality infers key; inverted CB raises
    # clear chirality mismatch.
    chiral_spec_structure = build_peptide(
        ["A", "custom:CHIR", "G"], catalog=chiral_catalog
    )
    assert infer_sequence_tokens(
        chiral_spec_structure, catalog=chiral_catalog
    ) == ["A", "custom:CHIR", "G"]
    chiral_residue = chain_residues(chiral_spec_structure)[1]
    n_coord = np.asarray(chiral_residue["N"].coord, dtype=float)
    ca_coord = np.asarray(chiral_residue["CA"].coord, dtype=float)
    c_coord = np.asarray(chiral_residue["C"].coord, dtype=float)
    cb_coord = np.asarray(chiral_residue["CB"].coord, dtype=float)
    normal = np.cross(ca_coord - n_coord, c_coord - n_coord)
    normal_sq = float(np.dot(normal, normal))
    signed_distance = float(np.dot(cb_coord - n_coord, normal))
    reflected = (
        cb_coord
        - 2.0 * signed_distance * normal / normal_sq
    )
    chiral_residue["CB"].set_coord(reflected)
    with pytest.raises(ValueError) as error_info:
        infer_sequence_tokens(
            chiral_spec_structure, catalog=chiral_catalog
        )
    message = str(error_info.value)
    assert "chirality" in message
    assert "CHR" in message
    assert "custom:CHIR" in message

    # Spec residue without CB is returned by key (chirality is part of the
    # key and cannot be independently verified from a missing CB).
    no_cb_structure = build_peptide(
        ["A", "custom:NOCB", "G"], catalog=chiral_catalog
    )
    assert infer_sequence_tokens(
        no_cb_structure, catalog=chiral_catalog
    ) == ["A", "custom:NOCB", "G"]
    assert infer_sequence_tokens(
        no_cb_structure
    ) == ["A", "custom:NOCB", "G"]

    # Invalid metadata arguments and missing model/chain.
    valid = build_peptide("AG")
    with pytest.raises(ValueError, match="include_caps must be a bool"):
        infer_sequence_tokens(valid, include_caps=1)
    with pytest.raises(ValueError, match="Model 5 not found"):
        infer_sequence_tokens(valid, model_id=5)
    with pytest.raises(ValueError, match="Chain 'Z' not found"):
        infer_sequence_tokens(valid, chain_id="Z")
    with pytest.raises(ValueError, match="Model 5 not found"):
        infer_cap_info(valid, model_id=5)
    empty = Structure("X")
    model = Model(0)
    model.add(Chain("A"))
    empty.add(model)
    with pytest.raises(ValueError, match="contains no residues"):
        infer_sequence_tokens(empty)


def test_infer_sequence_model_selection_and_after_insertion(
    custom_catalog, temp_dir
):
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL"},
            {"chain_id": "B", "sequence": "AGVL"},
        ],
        models=2,
    )
    assert infer_sequence_tokens(
        structure, model_id=0, chain_id="B"
    ) == ["A", "G", "V", "L"]
    assert infer_sequence_tokens(
        structure, model_id=1, chain_id="B"
    ) == ["A", "G", "V", "L"]

    insert_residues(
        structure,
        ["A", "S:phosphorylation"],
        2,
        model_id=1,
        chain_id="B",
    )
    expected_model1_b = ["A", "G", "A", "S:phosphorylation", "V", "L"]
    assert infer_sequence_tokens(
        structure, model_id=1, chain_id="B"
    ) == expected_model1_b
    assert infer_sequence_tokens(
        structure, model_id=0, chain_id="B"
    ) == ["A", "G", "V", "L"]
    assert infer_sequence_tokens(
        structure, model_id=1, chain_id="A"
    ) == ["A", "G", "V", "L"]
    assert validate_structure(
        structure,
        sequence=expected_model1_b,
        model_id=1,
        chain_id="B",
    ).issues == []
    metadata = infer_chain_metadata(
        structure, model_id=1, chain_id="B"
    )
    assert metadata["model_id"] == 1
    assert metadata["chain_id"] == "B"
    assert metadata["sequence_tokens"] == expected_model1_b
    assert metadata["capped"] is False

    # Custom residue inserted into model 0 chain A.
    insert_residues(
        structure,
        ["custom:OREF"],
        1,
        model_id=0,
        chain_id="A",
        catalog=custom_catalog,
    )
    assert infer_sequence_tokens(
        structure,
        model_id=0,
        chain_id="A",
        catalog=custom_catalog,
    ) == ["A", "custom:OREF", "G", "V", "L"]
    assert infer_sequence_tokens(
        structure, model_id=1, chain_id="A"
    ) == ["A", "G", "V", "L"]

    # Roundtrip the inserted structure through PDB text and re-infer.
    pdb_path = temp_dir / "inserted.pdb"
    pdb_path.write_text(
        structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    reloaded = parse_structure(pdb_path)
    assert infer_sequence_tokens(
        reloaded,
        model_id=1,
        chain_id="B",
    ) == expected_model1_b
