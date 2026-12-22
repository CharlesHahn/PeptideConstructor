"""Tests for the multi-chain / multi-model build API.

All temporary files are created in an auto-cleaned directory inside the
tests directory.
"""

import copy
import json
import pathlib
import tempfile

import pytest
from Bio.PDB import PDBIO, PDBParser, MMCIFIO, MMCIFParser

from PeptideConstructor import (
    ResidueCatalog,
    api,
    build_multi_chain,
    build_peptide,
    validate_structure,
)

TESTS_DIR = pathlib.Path(__file__).resolve().parent

MYRES_ATOMS = [
    {
        "name": "CB",
        "element": "C",
        "refs": ["N", "C", "CA"],
        "length": 1.52,
        "angle": 109.5,
        "dihedral": 122.686,
    },
    {
        "name": "C1",
        "element": "C",
        "refs": ["N", "CA", "CB"],
        "length": 1.52,
        "angle": 109.5,
        "dihedral": 180.0,
    },
]


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield pathlib.Path(directory)


@pytest.fixture
def custom_catalog(temp_dir):
    path = temp_dir / "custom_multichain.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": {
                    "MYRES": {
                        "pdb_name": "MYR",
                        "parent": "A",
                        "chirality": "L",
                        "method": "custom",
                        "site": "CB",
                        "atoms": MYRES_ATOMS,
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    return ResidueCatalog.from_files([path])


def chain_residues(chain):
    return list(chain)


def chain_signature(chain):
    return [
        (
            residue.get_id(),
            residue.get_resname(),
            tuple(
                (atom.get_name(), tuple(float(value) for value in atom.coord))
                for atom in residue.get_atoms()
            ),
        )
        for residue in chain
    ]


def x_bounds(chain):
    values = [
        float(atom.coord[0])
        for residue in chain
        for atom in residue.get_atoms()
    ]
    return min(values), max(values)


def test_build_multi_chain_mixed_chain_types(custom_catalog):
    rotamer_values = [70.0, -170.0, 60.0, -60.0]
    chains = [
        {"chain_id": "A", "sequence": "AG"},
        {
            "chain_id": "B",
            "sequence": "AV",
            "secondary_structure": "a",
            "cap": 1,
        },
        {
            "chain_id": "C",
            "sequence": ["A", "S:phosphorylation", "K"],
            "rotamers": {2: rotamer_values},
        },
        {
            "chain_id": "D",
            "sequence": ["A", "custom:MYRES"],
        },
    ]
    structure = build_multi_chain(chains, catalog=custom_catalog)

    assert structure.id == "X"
    assert [model.id for model in structure] == [0]
    model = structure[0]
    assert [chain.id for chain in model] == ["A", "B", "C", "D"]

    assert [r.get_resname() for r in model["A"]] == ["ALA", "GLY"]
    assert [r.get_resname() for r in model["B"]] == [
        "ACE",
        "ALA",
        "VAL",
        "NME",
    ]
    assert [r.get_resname() for r in model["C"]] == ["ALA", "Q3W", "LYS"]
    assert [r.get_resname() for r in model["D"]] == ["ALA", "MYR"]
    assert "OXT" in list(model["A"])[-1]
    assert "OXT" not in list(model["B"])[-1]

    assert validate_structure(
        structure, sequence="AG", chain_id="A"
    ).issues == []
    assert validate_structure(
        structure, sequence="AV", chain_id="B"
    ).issues == []
    assert validate_structure(
        structure,
        sequence=["A", "S:phosphorylation", "K"],
        chain_id="C",
    ).issues == []
    assert validate_structure(
        structure,
        sequence=["A", "custom:MYRES"],
        chain_id="D",
        catalog=custom_catalog,
    ).issues == []

    expected = build_peptide(
        ["A", "S:phosphorylation", "K"], rotamers={2: rotamer_values}
    )
    assert [r.get_id() for r in model["C"]] == [
        r.get_id() for r in expected[0]["A"]
    ]
    for residue, expected_residue in zip(model["C"], expected[0]["A"]):
        assert [a.get_name() for a in residue.get_atoms()] == [
            a.get_name() for a in expected_residue.get_atoms()
        ]
        for atom, expected_atom in zip(
            residue.get_atoms(), expected_residue.get_atoms()
        ):
            assert atom.coord[1] == pytest.approx(
                expected_atom.coord[1], abs=1e-7
            )
            assert atom.coord[2] == pytest.approx(
                expected_atom.coord[2], abs=1e-7
            )


def test_layout_translates_only_x_with_requested_spacing():
    spacing = 7.5
    specs = [
        {"chain_id": "A", "sequence": "AG"},
        {"chain_id": "B", "sequence": "K"},
        {"chain_id": "C", "sequence": ["S:phosphorylation", "A"]},
    ]
    structure = build_multi_chain(specs, spacing=spacing)
    model = structure[0]

    singles = [
        build_peptide("AG"),
        build_peptide("K"),
        build_peptide(["S:phosphorylation", "A"]),
    ]
    previous_max = None
    for chain, single in zip(model, singles):
        single_chain = single[0]["A"]
        single_residues = list(single_chain)
        residues = list(chain)
        assert len(residues) == len(single_residues)
        single_x_min, single_x_max = x_bounds(single_chain)
        x_min, x_max = x_bounds(chain)
        if previous_max is None:
            assert x_min == pytest.approx(single_x_min, abs=1e-9)
            assert x_max == pytest.approx(single_x_max, abs=1e-9)
        else:
            assert x_min == pytest.approx(previous_max + spacing, abs=1e-9)
            assert x_max - x_min == pytest.approx(
                single_x_max - single_x_min, abs=1e-9
            )
        # y and z coordinates are unchanged relative to the independently
        # built chain; x coordinates are shifted by a single constant.
        x_shifts = []
        for residue, single_residue in zip(residues, single_residues):
            assert residue.get_id() == single_residue.get_id()
            assert residue.get_resname() == single_residue.get_resname()
            atoms = list(residue.get_atoms())
            single_atoms = list(single_residue.get_atoms())
            assert [a.get_name() for a in atoms] == [
                a.get_name() for a in single_atoms
            ]
            for atom, single_atom in zip(atoms, single_atoms):
                assert atom.coord[1] == pytest.approx(
                    single_atom.coord[1], abs=1e-7
                )
                assert atom.coord[2] == pytest.approx(
                    single_atom.coord[2], abs=1e-7
                )
                x_shifts.append(
                    float(atom.coord[0]) - float(single_atom.coord[0])
                )
        assert max(x_shifts) == pytest.approx(min(x_shifts), abs=1e-9)
        previous_max = x_max


def test_layout_spacing_zero_touches_without_overlap():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "AG"},
        ],
        spacing=0.0,
    )
    a_min, a_max = x_bounds(structure[0]["A"])
    b_min, b_max = x_bounds(structure[0]["B"])
    assert b_min == pytest.approx(a_max, abs=1e-9)
    assert a_min < a_max
    assert b_min < b_max


def test_layout_spacing_accepts_integer_and_float():
    integer_spaced = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "A"},
            {"chain_id": "B", "sequence": "A"},
        ],
        spacing=3,
    )
    float_spaced = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "A"},
            {"chain_id": "B", "sequence": "A"},
        ],
        spacing=3.0,
    )
    assert chain_signature(integer_spaced[0]["B"]) == chain_signature(
        float_spaced[0]["B"]
    )


def test_models_replicate_chains_independently():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "K"},
        ],
        spacing=4.0,
        models=3,
    )
    assert [model.id for model in structure] == [0, 1, 2]
    reference = structure[0]
    for model in structure:
        assert [chain.id for chain in model] == ["A", "B"]
        assert chain_signature(model["A"]) == chain_signature(reference["A"])
        assert chain_signature(model["B"]) == chain_signature(reference["B"])

    atom_0 = list(structure[0]["A"])[0]["CA"]
    atom_1 = list(structure[1]["A"])[0]["CA"]
    residue_0 = list(structure[0]["A"])[0]
    residue_1 = list(structure[1]["A"])[0]
    chain_0 = structure[0]["A"]
    chain_1 = structure[1]["A"]
    assert atom_0 is not atom_1
    assert residue_0 is not residue_1
    assert chain_0 is not chain_1
    assert residue_0.get_parent() is chain_0
    assert residue_1.get_parent() is chain_1
    assert atom_0.get_parent() is residue_0
    assert atom_1.get_parent() is residue_1

    atom_0.set_coord(atom_0.coord + [1.0, 0.0, 0.0])
    assert not (
        list(structure[1]["A"])[0]["CA"].coord == atom_0.coord
    ).all()
    # Chain B in model 0 is also independent of model 1.
    atom_0b = list(structure[0]["B"])[0]["CA"]
    atom_1b = list(structure[1]["B"])[0]["CA"]
    assert atom_0b is not atom_1b
    atom_0b.set_coord(atom_0b.coord + [0.0, 1.0, 0.0])
    assert not (atom_1b.coord == atom_0b.coord).all()


def test_models_default_is_one():
    structure = build_multi_chain(
        [{"chain_id": "A", "sequence": "A"}]
    )
    assert len(list(structure)) == 1
    assert structure[0].id == 0


def test_inputs_are_not_mutated():
    rotamers = {1: [70.0, -170.0, 60.0, -60.0]}
    chains = (
        {"chain_id": "A", "sequence": "AK", "rotamers": rotamers},
        {"chain_id": "B", "sequence": ["A", "G"], "cap": 3},
    )
    chains_snapshot = copy.deepcopy(chains)
    rotamers_snapshot = copy.deepcopy(rotamers)
    build_multi_chain(chains, spacing=2.0, models=2)
    assert chains == chains_snapshot
    assert rotamers == rotamers_snapshot


def test_cleanup_when_later_chain_invalid_does_not_mutate_input():
    chains = [
        {"chain_id": "A", "sequence": "AG"},
        {"chain_id": "B", "sequence": ""},
    ]
    snapshot = copy.deepcopy(chains)
    with pytest.raises(ValueError, match="chain_id='B'") as excinfo:
        build_multi_chain(chains)
    assert "must not be empty" in str(excinfo.value)
    assert chains == snapshot


def test_rotamers_validation_applied_per_chain():
    with pytest.raises(ValueError, match="chain_id='B'") as excinfo:
        build_multi_chain(
            [
                {"chain_id": "A", "sequence": "A"},
                {
                    "chain_id": "B",
                    "sequence": "AG",
                    "rotamers": {0: [10.0]},
                },
            ]
        )
    assert "does not support rotamers" in str(excinfo.value)

    with pytest.raises(ValueError, match="out of range"):
        build_multi_chain(
            [
                {
                    "chain_id": "A",
                    "sequence": "AK",
                    "rotamers": {2: [10.0]},
                }
            ]
        )


def test_secondary_structure_validation_applied_per_chain():
    with pytest.raises(ValueError, match="chain_id='A'") as excinfo:
        build_multi_chain(
            [
                {
                    "chain_id": "A",
                    "sequence": "AG",
                    "secondary_structure": "x",
                }
            ]
        )
    assert "ss must be one of" in str(excinfo.value)

    with pytest.raises(ValueError, match="one entry per"):
        build_multi_chain(
            [
                {
                    "chain_id": "A",
                    "sequence": "AG",
                    "secondary_structure": ["a"],
                }
            ]
        )


def test_catalog_required_for_custom_key_with_chain_context():
    with pytest.raises(ValueError, match="chain_id='A'") as excinfo:
        build_multi_chain(
            [
                {
                    "chain_id": "A",
                    "sequence": ["A", "custom:MYRES"],
                }
            ]
        )
    assert "custom:MYRES" in str(excinfo.value)


def test_build_multi_chain_rejects_invalid_chains_container():
    for chains in (None, "AG", {"chain_id": "A"}, 1, []):
        with pytest.raises(ValueError):
            build_multi_chain(chains)


@pytest.mark.parametrize(
    "entry",
    [
        None,
        "AG",
        1,
        ["A", "G"],
        {"sequence": "AG"},
        {"chain_id": "A"},
        {"chain_id": "A", "sequence": "AG", "unknown": 1},
    ],
)
def test_build_multi_chain_rejects_invalid_chain_entries(entry):
    with pytest.raises(ValueError):
        build_multi_chain([entry])


@pytest.mark.parametrize(
    "chain_id",
    ["", "AB", " ", "A\n", "\t", "é", None, 1, True],
)
def test_build_multi_chain_rejects_invalid_chain_id(chain_id):
    with pytest.raises(ValueError, match="chain_id"):
        build_multi_chain(
            [{"chain_id": chain_id, "sequence": "A"}]
        )


def test_build_multi_chain_rejects_duplicate_chain_id():
    with pytest.raises(ValueError, match="Duplicate chain_id 'A'"):
        build_multi_chain(
            [
                {"chain_id": "A", "sequence": "A"},
                {"chain_id": "A", "sequence": "G"},
            ]
        )


def test_build_multi_chain_accepts_digit_chain_id():
    structure = build_multi_chain(
        [{"chain_id": "1", "sequence": "A"}]
    )
    assert [chain.id for chain in structure[0]] == ["1"]


@pytest.mark.parametrize("cap", [None, "1", True, -1, 4, 1.0])
def test_build_multi_chain_rejects_invalid_cap(cap):
    with pytest.raises(ValueError, match="cap"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A", "cap": cap}]
        )


@pytest.mark.parametrize(
    "spacing", [-1, -0.1, True, "10", None, float("nan"), float("inf")]
)
def test_build_multi_chain_rejects_invalid_spacing(spacing):
    with pytest.raises(ValueError, match="spacing"):
        build_multi_chain(
            [
                {"chain_id": "A", "sequence": "A"},
                {"chain_id": "B", "sequence": "A"},
            ],
            spacing=spacing,
        )


@pytest.mark.parametrize(
    "models", [0, -1, True, 1.5, "2", None]
)
def test_build_multi_chain_rejects_invalid_models(models):
    with pytest.raises(ValueError, match="models"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A"}], models=models
        )


def test_build_multi_chain_rejects_invalid_sequence_values():
    for sequence in ("", "AZ", None, 5, ["A", "unknown-key"]):
        with pytest.raises(ValueError):
            build_multi_chain(
                [{"chain_id": "A", "sequence": sequence}]
            )


def test_build_multi_chain_pdb_and_mmcif_roundtrip(temp_dir):
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "K"},
        ],
        spacing=5.0,
        models=2,
    )

    pdb_path = temp_dir / "multichain.pdb"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(pdb_path))
    pdb_loaded = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    assert [model.id for model in pdb_loaded] == [0, 1]
    for model in pdb_loaded:
        assert [chain.id for chain in model] == ["A", "B"]
        assert [r.get_resname() for r in model["A"]] == ["ALA", "GLY"]
        assert [r.get_resname() for r in model["B"]] == ["LYS"]
        for chain_id in ("A", "B"):
            assert list(model[chain_id])[0]["CA"].coord == pytest.approx(
                list(structure[model.id][chain_id])[0]["CA"].coord,
                abs=1e-3,
            )

    cif_path = temp_dir / "multichain.cif"
    cif_writer = MMCIFIO()
    cif_writer.set_structure(structure)
    cif_writer.save(str(cif_path))
    cif_loaded = MMCIFParser(QUIET=True).get_structure("x", str(cif_path))
    assert len(list(cif_loaded)) == 2
    assert [model.id for model in cif_loaded] == [0, 1]
    for model in cif_loaded:
        assert [chain.id for chain in model] == ["A", "B"]
        assert [r.get_resname() for r in model["A"]] == ["ALA", "GLY"]
        assert [r.get_resname() for r in model["B"]] == ["LYS"]


def test_package_exports_build_multi_chain_and_ccd_classes():
    import PeptideConstructor
    from PeptideConstructor import (
        CCDComponent,
        CCDProvider,
        build_multi_chain as exported,
    )
    from PeptideConstructor import ccd_provider

    assert exported is api.build_multi_chain
    assert exported is build_multi_chain
    assert CCDProvider is ccd_provider.CCDProvider
    assert CCDComponent is ccd_provider.CCDComponent
    with pytest.raises(AttributeError):
        PeptideConstructor.__getattr__("definitely_missing_attribute")
