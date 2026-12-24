"""Tests for N-terminal extension and O-reference placement ordering.

All temporary files are created in an auto-cleaned directory inside the
tests directory.
"""

import math
import pathlib
import tempfile

import pytest
from Bio.PDB import PDBIO, PDBParser, MMCIFIO, MMCIFParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.vectors import calc_angle, calc_dihedral

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    ResidueCatalog,
    append_residue,
    append_residues,
    build_peptide,
    io as structure_io,
    validate_structure,
)
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec, SpecGeo

TESTS_DIR = pathlib.Path(__file__).resolve().parent
OREF_ATOMS = (
    AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
    AtomSpec("X1", "C", ("CA", "C", "O"), 1.4, 110.0, 180.0),
    AtomSpec("X2", "C", ("C", "O", "X1"), 1.5, 109.5, 120.0),
)


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield pathlib.Path(directory)


@pytest.fixture
def oref_spec():
    return ResidueSpec(
        key="custom:OREF",
        pdb_name="ORE",
        parent="A",
        chirality="L",
        method="custom",
        site="O",
        atoms=OREF_ATOMS,
    )


@pytest.fixture
def oref_catalog(oref_spec):
    return ResidueCatalog(custom_specs={"OREF": oref_spec})


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id])


def structure_signature(structure, model_id=0, chain_id="A"):
    return [
        (
            residue.get_id(),
            residue.get_resname(),
            tuple(
                (atom.get_name(), tuple(float(v) for v in atom.coord))
                for atom in residue.get_atoms()
            ),
        )
        for residue in chain_residues(structure, model_id, chain_id)
    ]


def dihedral_degrees(atom_a, atom_b, atom_c, atom_d):
    return math.degrees(
        calc_dihedral(
            atom_a.get_vector(),
            atom_b.get_vector(),
            atom_c.get_vector(),
            atom_d.get_vector(),
        )
    )


def angle_degrees(atom_a, atom_b, atom_c):
    return math.degrees(
        calc_angle(
            atom_a.get_vector(), atom_b.get_vector(), atom_c.get_vector()
        )
    )


def distance(atom_a, atom_b):
    delta = atom_a.coord - atom_b.coord
    return float(math.sqrt(float((delta * delta).sum())))


def manual_single_residue_structure(
    sequence="A", model_id=0, chain_id="B", residue_id=(" ", 1, " ")
):
    residue = PeptideBuilder.initialize_res(sequence)[0]["A"].child_list[0]
    residue.id = residue_id
    structure = Structure("X")
    model = Model(model_id)
    chain = Chain(chain_id)
    chain.add(residue)
    model.add(chain)
    structure.add(model)
    return structure


def assert_standard_peptide_bonds(residues):
    for previous, current in zip(residues, residues[1:]):
        assert distance(previous["C"], current["N"]) == pytest.approx(
            1.33, abs=1e-6
        )
        assert angle_degrees(
            previous["CA"], previous["C"], current["N"]
        ) == pytest.approx(116.642992978143, abs=1e-6)
        assert angle_degrees(
            previous["C"], current["N"], current["CA"]
        ) == pytest.approx(121.382215820277, abs=1e-6)
        omega = dihedral_degrees(
            previous["CA"], previous["C"], current["N"], current["CA"]
        )
        assert abs(abs(omega) - 180.0) == pytest.approx(0.0, abs=1e-6)


# ---------------------------------------------------------------------------
# N-terminal extension
# ---------------------------------------------------------------------------


def test_append_residue_n_terminus_geometry_and_preservation():
    structure = build_peptide("AG")
    original_ids = [residue.get_id() for residue in chain_residues(structure)]
    original_atoms = [
        (
            residue.get_id(),
            residue.get_resname(),
            [
                (atom.get_name(), tuple(float(v) for v in atom.coord))
                for atom in residue.get_atoms()
            ],
        )
        for residue in chain_residues(structure)
    ]
    original_oxt = tuple(
        float(value) for value in chain_residues(structure)[-1]["OXT"].coord
    )

    returned = append_residue(structure, "K", terminus="N")

    assert returned is structure
    residues = chain_residues(structure)
    assert [residue.get_id() for residue in residues] == [
        (" ", 0, " "),
        original_ids[0],
        original_ids[1],
    ]
    assert [residue.get_resname() for residue in residues] == [
        "LYS",
        "ALA",
        "GLY",
    ]
    assert [
        (
            residue.get_id(),
            residue.get_resname(),
            [
                (atom.get_name(), tuple(float(v) for v in atom.coord))
                for atom in residue.get_atoms()
            ],
        )
        for residue in residues[1:]
    ] == original_atoms
    assert tuple(
        float(value) for value in residues[-1]["OXT"].coord
    ) == original_oxt
    assert all("OXT" not in residue for residue in residues[:-1])

    lys, ala, gly = residues
    lys_geo = Geometry.geometry("K")
    assert distance(lys["N"], lys["CA"]) == pytest.approx(
        lys_geo.CA_N_length, abs=1e-6
    )
    assert distance(lys["CA"], lys["C"]) == pytest.approx(
        lys_geo.CA_C_length, abs=1e-6
    )
    assert angle_degrees(lys["N"], lys["CA"], lys["C"]) == pytest.approx(
        lys_geo.N_CA_C_angle, abs=1e-6
    )
    assert distance(lys["C"], lys["O"]) == pytest.approx(
        lys_geo.C_O_length, abs=1e-6
    )
    assert angle_degrees(lys["CA"], lys["C"], lys["O"]) == pytest.approx(
        lys_geo.CA_C_O_angle, abs=1e-6
    )
    assert distance(lys["C"], ala["N"]) == pytest.approx(1.33, abs=1e-6)
    assert angle_degrees(lys["CA"], lys["C"], ala["N"]) == pytest.approx(
        116.642992978143, abs=1e-6
    )
    assert angle_degrees(lys["C"], ala["N"], ala["CA"]) == pytest.approx(
        121.382215820277, abs=1e-6
    )
    assert abs(
        abs(dihedral_degrees(lys["CA"], lys["C"], ala["N"], ala["CA"]))
        - 180.0
    ) == pytest.approx(0.0, abs=1e-6)
    assert dihedral_degrees(lys["N"], lys["CA"], lys["C"], ala["N"]) == (
        pytest.approx(140.0, abs=1e-6)
    )
    assert dihedral_degrees(lys["C"], ala["N"], ala["CA"], ala["C"]) == (
        pytest.approx(-120.0, abs=1e-6)
    )
    # The new non-terminal residue's carbonyl O is anti to the next residue
    # N around CA-C, matching the builder convention for extended residues.
    assert abs(
        abs(dihedral_degrees(ala["N"], lys["CA"], lys["C"], lys["O"]))
        - 180.0
    ) == pytest.approx(0.0, abs=1e-6)

    report = validate_structure(structure, sequence="KAG")
    assert report.ok, report.summary()
    assert report.issues == []


def test_append_residue_n_terminus_matches_append_residues_single():
    single = build_peptide("AG")
    append_residue(single, "K", terminus="N")
    batch = build_peptide("AG")
    append_residues(batch, "K", terminus="N")
    assert structure_signature(single) == structure_signature(batch)

    c_default = build_peptide("AG")
    append_residue(c_default, "K")
    c_explicit = build_peptide("AG")
    append_residue(c_explicit, "K", terminus="C")
    assert structure_signature(c_default) == structure_signature(c_explicit)


def test_append_residues_n_terminus_multiple_order_numbering_and_geometry():
    structure = build_peptide("AG")
    original_tail = structure_signature(structure)

    returned = append_residues(structure, "VK", terminus="n")

    assert returned is structure
    residues = chain_residues(structure)
    assert [residue.get_id() for residue in residues] == [
        (" ", -1, " "),
        (" ", 0, " "),
        (" ", 1, " "),
        (" ", 2, " "),
    ]
    assert [residue.get_resname() for residue in residues] == [
        "VAL",
        "LYS",
        "ALA",
        "GLY",
    ]
    assert structure_signature(structure)[2:] == original_tail
    assert_standard_peptide_bonds(residues)
    report = validate_structure(structure, sequence="VKAG")
    assert report.ok, report.summary()
    assert report.issues == []


def test_append_residues_n_terminus_matches_sequential_prepends():
    batch = build_peptide("AG")
    append_residues(batch, "VK", terminus="N")
    sequential = build_peptide("AG")
    append_residue(sequential, "K", terminus="N")
    append_residue(sequential, "V", terminus="N")
    assert structure_signature(batch) == structure_signature(sequential)


def test_append_n_terminus_preserves_oxt_and_c_terminal_cap():
    structure = build_peptide("AG")
    oxt_before = tuple(
        float(value)
        for value in chain_residues(structure)[-1]["OXT"].coord
    )
    append_residues(
        structure, "K", terminus="N", preserve_oxt=False
    )
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "LYS",
        "ALA",
        "GLY",
    ]
    assert "OXT" in residues[-1]
    assert tuple(
        float(value) for value in residues[-1]["OXT"].coord
    ) == oxt_before
    assert validate_structure(structure, sequence="KAG").issues == []

    capped = build_peptide("AG", cap=3)
    nme_atoms_before = [
        (atom.get_name(), tuple(float(v) for v in atom.coord))
        for atom in list(capped[0]["A"])[-1].get_atoms()
    ]
    append_residue(capped, "K", terminus="N")
    capped_residues = chain_residues(capped)
    assert [residue.get_resname() for residue in capped_residues] == [
        "LYS",
        "ALA",
        "GLY",
        "NME",
    ]
    assert [
        (atom.get_name(), tuple(float(v) for v in atom.coord))
        for atom in capped_residues[-1].get_atoms()
    ] == nme_atoms_before
    assert validate_structure(capped, sequence="KAG").issues == []


def test_append_n_terminus_accepts_library_custom_and_ccd_keys(
    oref_catalog, temp_dir
):
    library = build_peptide("A")
    append_residue(library, "S:phosphorylation", terminus="N")
    assert [residue.get_resname() for residue in chain_residues(library)] == [
        "Q3W",
        "ALA",
    ]
    assert validate_structure(
        library, sequence=["S:phosphorylation", "A"]
    ).issues == []

    multiple = build_peptide("A")
    append_residues(
        multiple, ["A", "S:phosphorylation"], terminus="N"
    )
    assert [residue.get_resname() for residue in chain_residues(multiple)] == [
        "ALA",
        "Q3W",
        "ALA",
    ]
    assert validate_structure(
        multiple, sequence=["A", "S:phosphorylation", "A"]
    ).issues == []

    custom = build_peptide("A")
    append_residue(
        custom, "custom:OREF", terminus="N", catalog=oref_catalog
    )
    assert [residue.get_resname() for residue in chain_residues(custom)] == [
        "ORE",
        "ALA",
    ]
    assert validate_structure(
        custom,
        sequence=["custom:OREF", "A"],
        catalog=oref_catalog,
    ).issues == []

    reloaded = build_peptide("AG")
    path = temp_dir / "reload_input.pdb"
    path.write_text(
        structure_io.structure_to_text(reloaded, "pdb"), encoding="utf-8"
    )
    loaded = PDBParser(QUIET=True).get_structure("x", str(path))
    append_residue(
        loaded, "custom:OREF", terminus="N", catalog=oref_catalog
    )
    assert [residue.get_resname() for residue in chain_residues(loaded)] == [
        "ORE",
        "ALA",
        "GLY",
    ]
    assert [residue.get_id()[1] for residue in chain_residues(loaded)] == [
        0,
        1,
        2,
    ]
    report = validate_structure(
        loaded,
        sequence=["custom:OREF", "A", "G"],
        catalog=oref_catalog,
    )
    assert report.ok, report.summary()
    assert report.issues == []


def test_append_n_terminus_supports_ccd_key_via_catalog():
    class FakeCcdCatalog:
        def __init__(self, spec):
            self._spec = spec
            self._base = ResidueCatalog()

        def resolve_key(self, key):
            if key == "ccd:TST":
                return ("spec", self._spec)
            return self._base.resolve_key(key)

        def geometry_for_key(self, key):
            if key == "ccd:TST":
                return SpecGeo(self._spec, Geometry.geometry("A"))
            return self._base.geometry_for_key(key)

        def spec_for_pdb_name(self, name):
            if isinstance(name, str) and name.strip().upper() == "TST":
                return self._spec
            return self._base.spec_for_pdb_name(name)

        def __getattr__(self, name):
            return getattr(self._base, name)

    spec = ResidueSpec(
        key="ccd:TST",
        pdb_name="TST",
        parent="A",
        chirality="L",
        method="ccd",
        site="CB",
        atoms=(
            AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
            AtomSpec("X1", "O", ("N", "CA", "CB"), 1.43, 110.0, 60.0),
        ),
    )
    catalog = FakeCcdCatalog(spec)
    structure = build_peptide("A")
    append_residue(
        structure, "ccd:TST", terminus="N", catalog=catalog
    )
    assert [residue.get_resname() for residue in chain_residues(structure)] == [
        "TST",
        "ALA",
    ]
    assert validate_structure(
        structure,
        sequence=["ccd:TST", "A"],
        catalog=catalog,
    ).issues == []


def test_append_n_terminus_rotamers_and_secondary_structure():
    lys_rotamers = [70.0, -170.0, 60.0, -60.0]
    default = build_peptide("A")
    append_residue(default, "K", terminus="N")
    rotated = build_peptide("A")
    append_residues(
        rotated, "K", terminus="N", rotamers={0: lys_rotamers}
    )
    assert structure_signature(default) != structure_signature(rotated)
    assert validate_structure(rotated, sequence="KA").issues == []
    manual = build_peptide("A")
    geo_k = Geometry.geometry("K")
    geo_k.inputRotamers(lys_rotamers)
    append_residue(manual, geo_k, terminus="N")
    assert structure_signature(rotated) == structure_signature(manual)

    before = structure_signature(default)
    with pytest.raises(ValueError, match="rotamers"):
        append_residues(
            default, "K", terminus="N", rotamers={0: [10.0]}
        )
    assert structure_signature(default) == before

    structure = build_peptide("V")
    append_residues(
        structure,
        "AG",
        secondary_structure=[(-60.0, -50.0), (-140.0, 130.0)],
        terminus="N",
    )
    ala, gly, val = chain_residues(structure)
    assert dihedral_degrees(
        ala["C"], gly["N"], gly["CA"], gly["C"]
    ) == pytest.approx(-140.0, abs=1e-6)
    assert dihedral_degrees(
        ala["N"], ala["CA"], ala["C"], gly["N"]
    ) == pytest.approx(130.0, abs=1e-6)
    assert validate_structure(structure, sequence="AGV").issues == []

    helix = build_peptide("V")
    append_residues(helix, "AG", secondary_structure="a", terminus="N")
    assert validate_structure(helix, sequence="AGV").issues == []
    assert structure_signature(helix) != structure_signature(structure)

    before = structure_signature(helix)
    with pytest.raises(ValueError, match="ss must be one of"):
        append_residues(
            helix, "AG", secondary_structure="x", terminus="N"
        )
    assert structure_signature(helix) == before


def test_append_n_terminus_numbering_roundtrip_pdb_and_mmcif(temp_dir):
    structure = build_peptide("AG")
    append_residues(structure, "VK", terminus="N")
    expected_ids = [
        (" ", -1, " "),
        (" ", 0, " "),
        (" ", 1, " "),
        (" ", 2, " "),
    ]
    expected_names = ["VAL", "LYS", "ALA", "GLY"]
    assert [r.get_id() for r in chain_residues(structure)] == expected_ids

    pdb_path = temp_dir / "negative_numbering.pdb"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(pdb_path))
    pdb_loaded = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    assert [r.get_id() for r in chain_residues(pdb_loaded)] == expected_ids
    assert [
        r.get_resname() for r in chain_residues(pdb_loaded)
    ] == expected_names
    pdb_report = validate_structure(pdb_loaded, sequence="VKAG")
    assert pdb_report.ok, pdb_report.summary()
    assert pdb_report.issues == []

    cif_path = temp_dir / "negative_numbering.cif"
    cif_writer = MMCIFIO()
    cif_writer.set_structure(structure)
    cif_writer.save(str(cif_path))
    cif_loaded = MMCIFParser(QUIET=True).get_structure("x", str(cif_path))
    assert [r.get_id() for r in chain_residues(cif_loaded)] == expected_ids
    assert [
        r.get_resname() for r in chain_residues(cif_loaded)
    ] == expected_names
    cif_report = validate_structure(cif_loaded, sequence="VKAG")
    assert cif_report.ok, cif_report.summary()
    assert cif_report.issues == []

    text_path = temp_dir / "negative_numbering_io.pdb"
    text_path.write_text(
        structure_io.structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    loaded_io = structure_io.parse_structure(text_path)
    assert [r.get_id() for r in chain_residues(loaded_io)] == expected_ids


def test_append_n_terminus_preserves_existing_insertion_code():
    structure = manual_single_residue_structure(
        "A", model_id=0, chain_id="B", residue_id=(" ", 1, "A")
    )
    append_residue(structure, "G", chain_id="B", terminus="N")
    residues = list(structure[0]["B"])
    assert [residue.get_id() for residue in residues] == [
        (" ", 0, " "),
        (" ", 1, "A"),
    ]
    assert [residue.get_resname() for residue in residues] == ["GLY", "ALA"]
    assert validate_structure(
        structure, sequence="GA", chain_id="B"
    ).issues == []


def test_append_n_terminus_rejects_number_collision_without_mutation():
    structure = build_peptide("AG")
    second = chain_residues(structure)[1]
    second.id = (" ", 0, "B")
    before = structure_signature(structure)
    with pytest.raises(ValueError, match="Cannot prepend residue number 0"):
        append_residue(structure, "K", terminus="N")
    assert structure_signature(structure) == before

    exact = build_peptide("AG")
    chain_residues(exact)[1].id = (" ", -1, " ")
    before = structure_signature(exact)
    with pytest.raises(ValueError, match="Cannot prepend residue number -1"):
        append_residues(exact, "VK", terminus="N")
    assert structure_signature(exact) == before


def test_append_n_terminus_rejects_invalid_first_residue_without_mutation(
    oref_catalog,
):
    cases = [
        (build_peptide("AG", cap=2), "capped N terminus"),
        (build_peptide(["S:phosphorylation", "A"]), "standard amino acids"),
        (
            build_peptide(["custom:OREF", "A"], catalog=oref_catalog),
            "standard amino acids",
        ),
    ]

    hetero = Structure("X")
    model = Model(0)
    chain = Chain("A")
    chain.add(Residue(("H_XYZ", 1, " "), "XYZ", "    "))
    model.add(chain)
    hetero.add(model)
    cases.append((hetero, "standard amino acids"))

    nme_first = Structure("X")
    model = Model(0)
    chain = Chain("A")
    chain.add(Residue((" ", 1, " "), "NME", "    "))
    model.add(chain)
    nme_first.add(model)
    cases.append((nme_first, "capped N terminus"))

    for atom_name in ("N", "CA", "C", "O"):
        missing = build_peptide("AG")
        del missing[0]["A"][(" ", 1, " ")][atom_name]
        cases.append((missing, "missing atom"))

    for structure, expected_message in cases:
        before = structure_signature(structure)
        with pytest.raises(ValueError, match=expected_message):
            append_residues(structure, "K", terminus="N")
        assert structure_signature(structure) == before
        with pytest.raises(ValueError, match=expected_message):
            append_residue(structure, "K", terminus="N")
        assert structure_signature(structure) == before

    empty = Structure("X")
    model = Model(0)
    model.add(Chain("A"))
    empty.add(model)
    with pytest.raises(ValueError, match="no residues"):
        append_residues(empty, "K", terminus="N")
    assert len(list(empty[0]["A"])) == 0


def test_append_n_terminus_rejects_caps_as_new_residues_and_invalid_inputs():
    structure = build_peptide("AG")
    before = structure_signature(structure)
    for key in ("ACE", "NME"):
        with pytest.raises(ValueError, match="cap"):
            append_residue(structure, key, terminus="N")
        assert structure_signature(structure) == before
        with pytest.raises(ValueError, match="cap"):
            append_residue(
                structure, Geometry.geometry(key), terminus="N"
            )
        assert structure_signature(structure) == before
        with pytest.raises(ValueError, match=key):
            append_residues(structure, ["A", key], terminus="N")
        assert structure_signature(structure) == before

    for terminus in ("X", "", None, 1, "CC", "terminus"):
        with pytest.raises(ValueError, match="terminus"):
            append_residue(structure, "A", terminus=terminus)
        with pytest.raises(ValueError, match="terminus"):
            append_residues(structure, "A", terminus=terminus)
        assert structure_signature(structure) == before

    for sequence in ("", "AZ", ["A", "unknown"], 5):
        with pytest.raises(ValueError):
            append_residues(structure, sequence, terminus="N")
        assert structure_signature(structure) == before


def test_append_n_terminus_chain_and_model_preservation():
    structure = manual_single_residue_structure(
        "A", model_id=1, chain_id="B"
    )
    other_model = Model(0)
    other_chain = Chain("C")
    other_residue = PeptideBuilder.initialize_res("G")[0]["A"].child_list[0]
    other_residue.id = (" ", 5, " ")
    other_chain.add(other_residue)
    other_model.add(other_chain)
    structure.add(other_model)
    other_before = structure_signature(structure, model_id=0, chain_id="C")
    before_b = structure_signature(structure, model_id=1, chain_id="B")

    append_residue(
        structure, "G", model_id=1, chain_id="B", terminus="N"
    )

    assert structure_signature(structure, model_id=0, chain_id="C") == (
        other_before
    )
    residues_b = chain_residues(structure, model_id=1, chain_id="B")
    assert [residue.get_id() for residue in residues_b] == [
        (" ", 0, " "),
        (" ", 1, " "),
    ]
    assert [residue.get_resname() for residue in residues_b] == [
        "GLY",
        "ALA",
    ]
    assert structure_signature(structure, model_id=1, chain_id="B")[1:] == (
        before_b
    )
    assert validate_structure(
        structure, model_id=1, chain_id="B", sequence="GA"
    ).issues == []


def test_append_n_terminus_preserves_structure_header():
    structure = build_peptide("AG")
    header_before = {"name": "sentinel", "head": "TEST", "extra": [1, 2]}
    structure.header = dict(header_before)
    append_residue(structure, "K", terminus="N")
    assert structure.header == header_before


# ---------------------------------------------------------------------------
# O-reference placement ordering in the builder
# ---------------------------------------------------------------------------


def test_spec_sidechain_referencing_o_validates_clean_in_residue_one_and_two(
    oref_catalog,
):
    cases = [
        ["custom:OREF"],
        ["custom:OREF", "A"],
        ["A", "custom:OREF"],
        ["custom:OREF", "custom:OREF"],
        ["custom:OREF", "A", "G"],
        ["A", "G", "custom:OREF"],
    ]
    for sequence in cases:
        structure = build_peptide(sequence, catalog=oref_catalog)
        report = validate_structure(
            structure, sequence=sequence, catalog=oref_catalog
        )
        assert report.ok, (sequence, report.summary())
        assert report.issues == [], (sequence, report.summary())

        for residue in chain_residues(structure):
            if residue.get_resname() != "ORE":
                continue
            assert distance(residue["X1"], residue["O"]) == pytest.approx(
                1.4, abs=1e-6
            )
            assert angle_degrees(
                residue["C"], residue["O"], residue["X1"]
            ) == pytest.approx(110.0, abs=1e-6)
            assert distance(residue["X2"], residue["X1"]) == pytest.approx(
                1.5, abs=1e-6
            )
            assert angle_degrees(
                residue["O"], residue["X1"], residue["X2"]
            ) == pytest.approx(109.5, abs=1e-6)


def test_builder_helpers_with_o_referencing_spec_validate_clean(oref_catalog):
    structure = PeptideBuilder.initialize_res(
        "custom:OREF", catalog=oref_catalog
    )
    PeptideBuilder.add_residue(structure, "A")
    report = validate_structure(structure, catalog=oref_catalog)
    assert report.ok, report.summary()
    assert report.issues == []
    assert validate_structure(
        structure,
        sequence=["custom:OREF", "A"],
        catalog=oref_catalog,
    ).issues == []


def test_ccd_style_o_dihedral_reference_keeps_sidechain_chirality():
    # CCD-derived specs commonly encode CA chirality via a CB AtomSpec whose
    # dihedral reference (refs[0]) is backbone O: ("O", "C", "CA"). Moving O
    # must not rotate such an atom or its chirality would invert.
    spec = ResidueSpec(
        key="custom:CCDL",
        pdb_name="CCL",
        parent="A",
        chirality="L",
        method="custom",
        site="CB",
        atoms=(
            AtomSpec(
                "CB", "C", ("O", "C", "CA"),
                1.535056, 108.978449, 60.252772,
            ),
        ),
    )
    catalog = ResidueCatalog(custom_specs={"CCDL": spec})
    for sequence in (
        ["custom:CCDL"],
        ["A", "custom:CCDL"],
        ["custom:CCDL", "A"],
        ["A", "custom:CCDL", "K"],
    ):
        structure = build_peptide(sequence, catalog=catalog)
        report = validate_structure(
            structure, sequence=sequence, catalog=catalog
        )
        assert report.ok, (sequence, report.summary())
        assert report.issues == [], (sequence, report.summary())

    prepended = build_peptide("A")
    append_residue(
        prepended, "custom:CCDL", terminus="N", catalog=catalog
    )
    report = validate_structure(
        prepended,
        sequence=["custom:CCDL", "A"],
        catalog=catalog,
    )
    assert report.ok, report.summary()
    assert report.issues == []


def test_c_terminal_append_with_o_referencing_spec_validates_clean(
    oref_catalog,
):
    multi = build_peptide(
        ["custom:OREF", "A"], catalog=oref_catalog
    )
    assert validate_structure(
        multi,
        sequence=["custom:OREF", "A"],
        catalog=oref_catalog,
    ).issues == []

    appended = PeptideBuilder.initialize_res("A")
    append_residue(
        appended, "custom:OREF", catalog=oref_catalog
    )
    assert validate_structure(
        appended,
        sequence=["A", "custom:OREF"],
        catalog=oref_catalog,
    ).issues == []

def test_standard_backbone_o_convention_is_unchanged():
    single = build_peptide("A")
    residue = chain_residues(single)[0]
    assert dihedral_degrees(
        residue["N"], residue["CA"], residue["C"], residue["O"]
    ) == pytest.approx(-60.5, abs=1e-6)

    structure = build_peptide("AV")
    ala, val = chain_residues(structure)
    assert abs(
        abs(dihedral_degrees(val["N"], ala["CA"], ala["C"], ala["O"]))
        - 180.0
    ) == pytest.approx(0.0, abs=1e-6)
    assert abs(
        abs(dihedral_degrees(val["N"], val["CA"], val["C"], val["O"]))
        - 180.0
    ) == pytest.approx(0.0, abs=1e-6)
    assert validate_structure(structure, sequence="AV").issues == []
