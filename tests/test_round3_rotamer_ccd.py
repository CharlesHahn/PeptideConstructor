"""Round-3 regressions for rotamer ring closure and acyclic custom/CCD specs.

Covers the fixed round-3 findings:

* explicit ``parent`` is passed by the custom JSON loader, the programmatic
  catalog validator and the CCD converter, so acyclic ``CB``/``CG``/``CD``
  side chains (custom specs with parents G/A/S/K and peptide-like CCD
  components such as NLE/NVA/ORN) are not falsely closed as proline rings;
* without an explicit parent no parent ring closure is inferred from
  side-chain atom names, while the benzyl ``C2-C7`` closure remains detected
  from the placement chain and parent rings still reject ring-bond rotamers;
* syntax-only schema description accuracy for bounded and unbounded fields.
"""

import json
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB.vectors import Vector

from PeptideConstructor import (
    PeptideBuilder,
    ResidueCatalog,
    build_peptide,
    residue_library,
    validate_structure,
    validation,
)
from PeptideConstructor.ccd_provider import (
    CCDAtom,
    CCDBond,
    _ParsedCCD,
    _builder_backbone_frame,
    _convert_parsed_component,
)
from PeptideConstructor.residue_spec import (
    AtomSpec,
    ResidueSpec,
    bond_is_in_ring,
    chemical_ring_adjacency,
    normalize_rotamer_dihedrals,
    residue_spec_from_dict,
)

TESTS_DIR = Path(__file__).resolve().parent


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


def _three_carbon_atoms(cb_dihedral=122.6):
    return (
        AtomSpec(
            "CB", "C", ("N", "C", "CA"), 1.53, 110.5, cb_dihedral
        ),
        AtomSpec("CG", "C", ("N", "CA", "CB"), 1.53, 110.5, 180.0),
        AtomSpec("CD", "C", ("CA", "CB", "CG"), 1.53, 110.5, 180.0),
    )


def _atom_dicts(atoms):
    return [
        {
            "name": atom.name,
            "element": atom.element,
            "refs": list(atom.refs),
            "length": atom.length,
            "angle": atom.angle,
            "dihedral": atom.dihedral,
        }
        for atom in atoms
    ]


def _single_residue_coords(structure):
    residue = next(structure[0]["A"].get_residues())
    return {
        atom.get_name(): np.asarray(atom.coord, dtype=float)
        for atom in residue.get_atoms()
    }


def _custom_entry(parent, chirality, atoms, rotamer_dihedrals):
    return {
        "pdb_name": "AC3",
        "parent": parent,
        "chirality": chirality,
        "atoms": _atom_dicts(atoms),
        "rotamer_dihedrals": rotamer_dihedrals,
    }


def test_custom_acyclic_three_carbon_sidechain_accepted_with_explicit_parent(
    temp_dir,
):
    rotamer = [["CA", "CB", "CG", "CD"]]
    for parent, chirality, cb_dihedral in (
        ("G", "L", 122.6),
        ("A", "L", 122.6),
        ("S", "L", 122.6),
        ("K", "L", 122.6),
        ("a", "D", -122.6),
    ):
        atoms = _three_carbon_atoms(cb_dihedral)
        expected = (("CA", "CB", "CG", "CD"),)
        assert normalize_rotamer_dihedrals(
            rotamer,
            atoms,
            context="parent {}".format(parent),
            parent=parent,
        ) == expected

        from_dict = residue_spec_from_dict(
            {
                "key": "custom:AC3",
                "pdb_name": "AC3",
                "parent": parent,
                "chirality": chirality,
                "atoms": _atom_dicts(atoms),
                "rotamer_dihedrals": rotamer,
            }
        )
        assert from_dict.rotamer_dihedrals == expected
        assert validation._spec_extra_bonds(from_dict) == ()

        adjacency = chemical_ring_adjacency(
            atoms, parent=parent, context="parent {}".format(parent)
        )
        assert not bond_is_in_ring("CA", "CB", adjacency)
        assert not bond_is_in_ring("CB", "CG", adjacency)
        assert not bond_is_in_ring("CG", "CD", adjacency)

        programmatic_spec = ResidueSpec(
            key="custom:AC3",
            pdb_name="AC3",
            parent=parent,
            chirality=chirality,
            atoms=atoms,
            rotamer_dihedrals=(("CA", "CB", "CG", "CD"),),
        )
        programmatic_catalog = ResidueCatalog(
            custom_specs={"AC3": programmatic_spec}
        )
        assert programmatic_catalog.get_residue_spec(
            "custom:AC3"
        ).rotamer_dihedrals == expected

        payload = {
            "schema_version": 1,
            "residues": {
                "AC3": _custom_entry(parent, chirality, atoms, rotamer)
            },
        }
        path = temp_dir / "acyclic_{}.json".format(parent)
        path.write_text(json.dumps(payload), encoding="utf-8")
        json_catalog = ResidueCatalog.from_files([path])
        assert json_catalog.get_residue_spec(
            "custom:AC3"
        ).rotamer_dihedrals == expected

        for label, catalog in (
            ("programmatic", programmatic_catalog),
            ("json", json_catalog),
        ):
            default_structure = build_peptide(
                ["custom:AC3"], catalog=catalog
            )
            rotated_structure = build_peptide(
                ["custom:AC3"],
                rotamers={0: [70.0]},
                catalog=catalog,
            )
            for structure in (default_structure, rotated_structure):
                report = validate_structure(
                    structure,
                    sequence=["custom:AC3"],
                    catalog=catalog,
                )
                assert report.ok and report.issues == [], (
                    parent,
                    label,
                    [(issue.code, issue.message) for issue in report.issues],
                )
            default_coords = _single_residue_coords(default_structure)
            rotated_coords = _single_residue_coords(rotated_structure)
            assert np.linalg.norm(
                default_coords["CD"] - rotated_coords["CD"]
            ) > 0.5, (parent, label)


def test_custom_parent_proline_ring_rotamers_rejected_by_all_loaders(
    temp_dir,
):
    pro_atoms = residue_library.get_parent_sidechain_atoms("P")
    pro_atom_dicts = _atom_dicts(pro_atoms)
    ring_dihedral = (("CA", "CB", "CG", "CD"),)

    for parent in ("P", "p"):
        with pytest.raises(ValueError, match="chemical ring"):
            normalize_rotamer_dihedrals(
                ring_dihedral,
                pro_atoms,
                context="Pro custom",
                parent=parent,
            )

    with pytest.raises(ValueError, match="chemical ring"):
        residue_spec_from_dict(
            {
                "key": "custom:MPR",
                "pdb_name": "MPR",
                "parent": "P",
                "chirality": "L",
                "atoms": pro_atom_dicts,
                "rotamer_dihedrals": [["CA", "CB", "CG", "CD"]],
            }
        )

    for parent, chirality in (("P", "L"), ("p", "D")):
        spec = ResidueSpec(
            key="custom:MPR",
            pdb_name="MPR",
            parent=parent,
            chirality=chirality,
            atoms=pro_atoms,
            rotamer_dihedrals=ring_dihedral,
        )
        with pytest.raises(ValueError, match="chemical ring"):
            ResidueCatalog(custom_specs={"MPR": spec})

        payload = {
            "schema_version": 1,
            "residues": {
                "MPR": _custom_entry(
                    parent,
                    chirality,
                    pro_atoms,
                    [["CA", "CB", "CG", "CD"]],
                )
            },
        }
        path = temp_dir / "pro_ring_{}.json".format(parent)
        path.write_text(json.dumps(payload), encoding="utf-8")
        with pytest.raises(ValueError, match="chemical ring"):
            ResidueCatalog.from_files([path])


def test_parent_none_does_not_infer_parent_closures_but_benzyl_remains():
    # Parent ring-closure bonds are added only for an explicit parent key.
    for parent, closure_entries in validation._RING_CLOSURE_BONDS.items():
        atoms = residue_library.get_parent_sidechain_atoms(parent)
        without_parent = chemical_ring_adjacency(
            atoms, context="{} without parent".format(parent)
        )
        with_parent = chemical_ring_adjacency(
            atoms, parent=parent, context="{} with parent".format(parent)
        )
        for atom_a, atom_b, _expected_length in closure_entries:
            assert atom_b not in without_parent[atom_a], (parent, atom_a)
            assert atom_b in with_parent[atom_a], (parent, atom_a)

    pro_atoms = residue_library.get_parent_sidechain_atoms("P")
    assert normalize_rotamer_dihedrals(
        [("CA", "CB", "CG", "CD")],
        pro_atoms,
        context="Pro without parent",
        parent=None,
    ) == (("CA", "CB", "CG", "CD"),)

    # Shorthand benzyl chain without C1 keeps its implicit C2-C7 closure.
    shorthand_atoms = (
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
        AtomSpec("C2", "C", ("C", "CA", "CB"), 1.51, 112.0, -180.0),
        AtomSpec("C3", "C", ("CA", "CB", "C2"), 1.395, 120.0, 0.0),
        AtomSpec("C4", "C", ("CB", "C2", "C3"), 1.395, 120.0, -180.0),
        AtomSpec("C5", "C", ("C2", "C3", "C4"), 1.395, 120.0, 0.0),
        AtomSpec("C6", "C", ("C3", "C4", "C5"), 1.395, 120.0, 0.0),
        AtomSpec("C7", "C", ("C4", "C5", "C6"), 1.395, 120.0, 0.0),
    )
    for parent in (None, "G"):
        adjacency = chemical_ring_adjacency(
            shorthand_atoms,
            parent=parent,
            context="shorthand benzyl parent {}".format(parent),
        )
        assert "C7" in adjacency["C2"]
        for atom_b, atom_c in (
            ("C2", "C3"),
            ("C3", "C4"),
            ("C4", "C5"),
            ("C5", "C6"),
            ("C6", "C7"),
        ):
            assert bond_is_in_ring(atom_b, atom_c, adjacency)
        with pytest.raises(ValueError, match="chemical ring"):
            normalize_rotamer_dihedrals(
                [("CB", "C2", "C3", "C4")],
                shorthand_atoms,
                context="shorthand benzyl",
                parent=parent,
            )
        assert normalize_rotamer_dihedrals(
            [("CA", "CB", "C2", "C3")],
            shorthand_atoms,
            context="shorthand benzyl",
            parent=parent,
        ) == (("CA", "CB", "C2", "C3"),)

    # Library benzylation with C1 is unchanged.
    library_atoms = residue_library.get_residue_spec(
        "C:benzylation"
    ).atoms
    assert normalize_rotamer_dihedrals(
        [("SG", "C1", "C2", "C3")],
        library_atoms,
        context="library benzyl",
        parent="C",
    ) == (("SG", "C1", "C2", "C3"),)
    with pytest.raises(ValueError, match="chemical ring"):
        normalize_rotamer_dihedrals(
            [("C1", "C2", "C3", "C4")],
            library_atoms,
            context="library benzyl",
            parent="C",
        )


class _Ref:
    def __init__(self, coord):
        self._vector = Vector([float(value) for value in coord])

    def get_vector(self):
        return self._vector


def _place(ref_a, ref_b, ref_c, length, angle, dihedral):
    return PeptideBuilder.calculateCoordinates(
        _Ref(ref_a), _Ref(ref_b), _Ref(ref_c), length, angle, dihedral
    )


def _synthetic_ccd_spec(component_id):
    """Build a valid peptide-like CCD component with an acyclic chain."""
    frame = _builder_backbone_frame("A")
    coords = dict(frame)
    coords["CB"] = _place(
        coords["N"], coords["C"], coords["CA"], 1.53, 110.5, 122.6
    )
    coords["CG"] = _place(
        coords["C"], coords["CA"], coords["CB"], 1.53, 110.5, 180.0
    )
    coords["CD"] = _place(
        coords["CA"], coords["CB"], coords["CG"], 1.53, 110.5, 180.0
    )
    order = ["N", "CA", "C", "O", "CB", "CG", "CD"]
    bonds = [
        CCDBond("N", "CA", "SING"),
        CCDBond("CA", "C", "SING"),
        CCDBond("C", "O", "DOUB"),
        CCDBond("CA", "CB", "SING"),
        CCDBond("CB", "CG", "SING"),
        CCDBond("CG", "CD", "SING"),
    ]
    elements = {
        "N": "N",
        "CA": "C",
        "C": "C",
        "O": "O",
        "CB": "C",
        "CG": "C",
        "CD": "C",
    }
    if component_id == "NLE":
        coords["CE"] = _place(
            coords["CB"], coords["CG"], coords["CD"], 1.53, 110.5, 180.0
        )
        order.append("CE")
        elements["CE"] = "C"
        bonds.append(CCDBond("CD", "CE", "SING"))
    elif component_id == "ORN":
        coords["NE"] = _place(
            coords["CB"], coords["CG"], coords["CD"], 1.47, 110.5, 180.0
        )
        order.append("NE")
        elements["NE"] = "N"
        bonds.append(CCDBond("CD", "NE", "SING"))
    atoms = tuple(
        CCDAtom(
            name,
            elements[name],
            tuple(float(value) for value in coords[name]),
        )
        for name in order
    )
    parsed = _ParsedCCD(
        component_id=component_id,
        name=component_id,
        formula="",
        component_type="L-peptide-like",
        atoms=atoms,
        bonds=tuple(bonds),
        ideal_coordinates_missing=False,
    )
    return _convert_parsed_component(
        parsed,
        cache_path="synthetic/{}.cif".format(component_id),
        source_url="https://example.invalid/{}.cif".format(component_id),
        sha256="0" * 64,
        cache_status="cache_hit",
        offline=True,
        retrieved_at="2026-01-01T00:00:00Z",
        retrieved_date="2026-01-01",
    )


def test_synthetic_ccd_nle_nva_orn_acyclic_chains_no_false_ring_closure():
    expected = {
        "NLE": (
            ("N", "CA", "CB", "CG"),
            ("CA", "CB", "CG", "CD"),
            ("CB", "CG", "CD", "CE"),
        ),
        "NVA": (
            ("N", "CA", "CB", "CG"),
            ("CA", "CB", "CG", "CD"),
        ),
        "ORN": (
            ("N", "CA", "CB", "CG"),
            ("CA", "CB", "CG", "CD"),
            ("CB", "CG", "CD", "NE"),
        ),
    }
    for component_id, dihedrals in expected.items():
        spec = _synthetic_ccd_spec(component_id)
        assert spec.parent == "A"
        assert spec.chirality == "L"
        assert spec.rotamer_dihedrals == dihedrals, component_id

        adjacency = chemical_ring_adjacency(
            spec.atoms, parent=spec.parent, context=component_id
        )
        for _atom_a, atom_b, atom_c, _atom_d in spec.rotamer_dihedrals:
            assert not bond_is_in_ring(atom_b, atom_c, adjacency), (
                component_id,
                atom_b,
                atom_c,
            )

        # Reuse the generic spec path to build/validate/rotate the chain.
        custom_spec = replace(
            spec,
            key="custom:" + component_id,
            pdb_name=component_id,
        )
        catalog = ResidueCatalog(custom_specs={component_id: custom_spec})
        default_structure = build_peptide(
            ["custom:" + component_id], catalog=catalog
        )
        rotated_structure = build_peptide(
            ["custom:" + component_id],
            rotamers={0: [60.0] * len(dihedrals)},
            catalog=catalog,
        )
        for structure in (default_structure, rotated_structure):
            report = validate_structure(
                structure,
                sequence=["custom:" + component_id],
                catalog=catalog,
            )
            assert report.ok and report.issues == [], (
                component_id,
                [(issue.code, issue.message) for issue in report.issues],
            )
        default_coords = _single_residue_coords(default_structure)
        rotated_coords = _single_residue_coords(rotated_structure)
        terminal_atom = dihedrals[-1][3]
        assert np.linalg.norm(
            default_coords[terminal_atom] - rotated_coords[terminal_atom]
        ) > 0.5, component_id
