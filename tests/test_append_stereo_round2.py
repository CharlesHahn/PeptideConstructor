"""Round-2 regression tests for append D-prepend geometry and stereo honesty.

All tests work in memory; no temporary files are written.
"""

import ast
import json
import math
import pathlib

import numpy as np
import pytest
from Bio.PDB.vectors import calc_angle, calc_dihedral

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    ResidueCatalog,
    append_residue,
    append_residues,
    build_peptide,
    insert_residues,
    residue_library,
    stereochemistry,
    validate_structure,
)
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec, SpecGeo

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
PACKAGE_ROOT = REPO_ROOT / "PeptideConstructor"

BACKBONE = ("N", "CA", "C", "O")
VDW_RADII = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
}
VDW_FALLBACK = 1.70
SHORT_DISTANCE = 2.7
SHORT_RATIO = 0.85


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id])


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
    delta = np.asarray(atom_a.coord, dtype=float) - np.asarray(
        atom_b.coord, dtype=float
    )
    return float(np.linalg.norm(delta))


def chiral_volume(residue):
    if "CB" not in residue:
        return None
    coords = {
        name: np.asarray(residue[name].coord, dtype=float)
        for name in ("N", "CA", "C", "CB")
    }
    return float(
        np.dot(
            np.cross(coords["CA"] - coords["N"], coords["C"] - coords["N"]),
            coords["CB"] - coords["N"],
        )
    )


def residue_atom_snapshot(structure, model_id=0, chain_id="A"):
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


def backbone_metrics(structure):
    """Return internal and junction backbone geometry keyed by residue order."""
    residues = chain_residues(structure)
    metrics = []
    for index, residue in enumerate(residues):
        row = {
            "N-CA": distance(residue["N"], residue["CA"]),
            "CA-C": distance(residue["CA"], residue["C"]),
            "C-O": distance(residue["C"], residue["O"]),
            "N-CA-C": angle_degrees(
                residue["N"], residue["CA"], residue["C"]
            ),
            "CA-C-O": angle_degrees(
                residue["CA"], residue["C"], residue["O"]
            ),
            "CA_volume": chiral_volume(residue),
        }
        if index:
            previous = residues[index - 1]
            row.update(
                {
                    "Cprev-N": distance(previous["C"], residue["N"]),
                    "CAprev-Cprev-N": angle_degrees(
                        previous["CA"], previous["C"], residue["N"]
                    ),
                    "Cprev-N-CA": angle_degrees(
                        previous["C"], residue["N"], residue["CA"]
                    ),
                    "omega": dihedral_degrees(
                        previous["CA"],
                        previous["C"],
                        residue["N"],
                        residue["CA"],
                    ),
                    "phi": dihedral_degrees(
                        previous["C"],
                        residue["N"],
                        residue["CA"],
                        residue["C"],
                    ),
                    "psi_prev": dihedral_degrees(
                        previous["N"],
                        previous["CA"],
                        previous["C"],
                        residue["N"],
                    ),
                }
            )
        metrics.append(row)
    return metrics


def assert_geometry_matches_forward(structure, forward, tolerance=1e-4):
    assert [r.get_resname() for r in chain_residues(structure)] == [
        r.get_resname() for r in chain_residues(forward)
    ]
    actual = backbone_metrics(structure)
    expected = backbone_metrics(forward)
    assert len(actual) == len(expected)
    for index, (left, right) in enumerate(zip(actual, expected)):
        for key, value in right.items():
            if value is None:
                continue
            if key == "CA-C-O":
                # Each prepended residue keeps its own O angle default
                # (existing append convention); a forward build substitutes
                # the next residue's O angle when adding it, so the two can
                # differ by the small per-residue angle-default spread.
                assert left[key] == pytest.approx(value, abs=0.1)
                continue
            assert left[key] == pytest.approx(value, abs=tolerance), (
                index,
                key,
                left[key],
                value,
            )


# ---------------------------------------------------------------------------
# D-residue N-terminal prepend geometry
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "existing_sequence,new_key,forward_sequence,expected_new_psi,"
    "expected_existing_phi",
    [
        ("d", "A", "Ad", -140.0, 120.0),
        ("d", "K", "Kd", -140.0, 120.0),
        ("d", "k", "kd", -140.0, 120.0),
        ("D", "A", "AD", 140.0, -120.0),
    ],
)
def test_prepend_before_d_or_l_residue_matches_forward_build(
    existing_sequence,
    new_key,
    forward_sequence,
    expected_new_psi,
    expected_existing_phi,
):
    structure = build_peptide(existing_sequence, secondary_structure="l")
    before = residue_atom_snapshot(structure)

    returned = append_residue(structure, new_key, terminus="N")

    assert returned is structure
    residuals = chain_residues(structure)
    assert len(residuals) == 2
    new_residue, existing = residuals
    # Existing chain atoms, IDs and coordinates are preserved verbatim.
    assert residue_atom_snapshot(structure)[1:] == before
    assert existing.get_id() == (" ", 1, " ")
    assert new_residue.get_id() == (" ", 0, " ")

    forward = build_peptide(forward_sequence, secondary_structure="l")
    assert_geometry_matches_forward(structure, forward)

    new_psi = dihedral_degrees(
        new_residue["N"],
        new_residue["CA"],
        new_residue["C"],
        existing["N"],
    )
    existing_phi = dihedral_degrees(
        new_residue["C"],
        existing["N"],
        existing["CA"],
        existing["C"],
    )
    junction_omega = dihedral_degrees(
        new_residue["CA"],
        new_residue["C"],
        existing["N"],
        existing["CA"],
    )
    assert new_psi == pytest.approx(expected_new_psi, abs=1e-4)
    assert existing_phi == pytest.approx(expected_existing_phi, abs=1e-4)
    assert abs(abs(junction_omega) - 180.0) == pytest.approx(
        0.0, abs=1e-4
    )
    assert distance(new_residue["C"], existing["N"]) == pytest.approx(
        1.33, abs=1e-4
    )
    assert angle_degrees(
        new_residue["CA"], new_residue["C"], existing["N"]
    ) == pytest.approx(116.642992978143, abs=1e-4)
    assert angle_degrees(
        new_residue["C"], existing["N"], existing["CA"]
    ) == pytest.approx(121.382215820277, abs=1e-4)
    assert angle_degrees(
        new_residue["CA"], new_residue["C"], new_residue["O"]
    ) == pytest.approx(Geometry.geometry(new_key).CA_C_O_angle, abs=1e-4)

    # New residue keeps L (uppercase key) or D (lowercase key) CA chirality
    # relative to the builder reference; the existing residue chirality is
    # unchanged.
    reference = chiral_volume(
        PeptideBuilder.initialize_res("A")[0]["A"].child_list[0]
    )
    reference_sign = 1.0 if reference > 0.0 else -1.0
    expected_new_sign = (
        -reference_sign if new_key.islower() else reference_sign
    )
    assert chiral_volume(new_residue) * expected_new_sign > 0.0
    expected_existing_sign = (
        -reference_sign if existing_sequence.islower() else reference_sign
    )
    assert chiral_volume(existing) * expected_existing_sign > 0.0

    report = validate_structure(structure, sequence=forward_sequence)
    assert report.ok, report.summary()
    assert report.issues == []


def test_prepend_before_initialized_d_geometry_matches_forward_build():
    structure = PeptideBuilder.initialize_res("d")
    before = residue_atom_snapshot(structure)

    append_residues(structure, "YA", terminus="N")

    residues = chain_residues(structure)
    assert [r.get_id() for r in residues] == [
        (" ", -1, " "),
        (" ", 0, " "),
        (" ", 1, " "),
    ]
    assert residue_atom_snapshot(structure)[2:] == before
    forward = build_peptide("YAd", secondary_structure="l")
    assert [r.get_resname() for r in residues] == [
        r.get_resname() for r in forward[0]["A"]
    ]
    assert_geometry_matches_forward(structure, forward)

    ala, asp = residues[1], residues[2]
    assert dihedral_degrees(
        ala["N"], ala["CA"], ala["C"], asp["N"]
    ) == pytest.approx(-140.0, abs=1e-4)
    assert dihedral_degrees(
        ala["C"], asp["N"], asp["CA"], asp["C"]
    ) == pytest.approx(120.0, abs=1e-4)
    report = validate_structure(structure, sequence="YAd")
    assert report.ok, report.summary()
    assert report.issues == []


def test_prepend_batch_before_d_matches_sequential_and_forward_build():
    batch = build_peptide("d", secondary_structure="l")
    old = residue_atom_snapshot(batch)
    append_residues(batch, "VK", terminus="N")
    assert residue_atom_snapshot(batch)[2:] == old

    sequential = build_peptide("d", secondary_structure="l")
    append_residue(sequential, "K", terminus="N")
    append_residue(sequential, "V", terminus="N")
    assert residue_atom_snapshot(batch) == residue_atom_snapshot(sequential)

    forward = build_peptide("VKd", secondary_structure="l")
    assert_geometry_matches_forward(batch, forward)
    residues = chain_residues(batch)
    assert [r.get_resname() for r in residues] == ["VAL", "LYS", "ASP"]
    assert [r.get_id()[1] for r in residues] == [-1, 0, 1]
    assert dihedral_degrees(
        residues[1]["N"],
        residues[1]["CA"],
        residues[1]["C"],
        residues[2]["N"],
    ) == pytest.approx(-140.0, abs=1e-4)
    assert dihedral_degrees(
        residues[1]["C"],
        residues[2]["N"],
        residues[2]["CA"],
        residues[2]["C"],
    ) == pytest.approx(120.0, abs=1e-4)
    assert dihedral_degrees(
        residues[0]["N"],
        residues[0]["CA"],
        residues[0]["C"],
        residues[1]["N"],
    ) == pytest.approx(140.0, abs=1e-4)
    report = validate_structure(batch, sequence="VKd")
    assert report.ok, report.summary()
    assert report.issues == []


def test_prepend_spec_residue_before_d_uses_d_junction_defaults():
    structure = build_peptide("d", secondary_structure="l")
    before = residue_atom_snapshot(structure)
    append_residue(
        structure, "S:phosphorylation", terminus="N"
    )
    assert residue_atom_snapshot(structure)[1:] == before
    residues = chain_residues(structure)
    assert [r.get_resname() for r in residues] == ["Q3W", "ASP"]
    assert dihedral_degrees(
        residues[0]["N"],
        residues[0]["CA"],
        residues[0]["C"],
        residues[1]["N"],
    ) == pytest.approx(-140.0, abs=1e-4)
    assert dihedral_degrees(
        residues[0]["C"],
        residues[1]["N"],
        residues[1]["CA"],
        residues[1]["C"],
    ) == pytest.approx(120.0, abs=1e-4)
    report = validate_structure(
        structure, sequence=["S:phosphorylation", "d"]
    )
    assert report.ok, report.summary()
    assert report.issues == []


def test_prepend_before_glycine_and_missing_cb_uses_documented_l_fallback():
    # Glycine has no CB, so L geometry defaults are used (documented).
    for source_structure in (
        build_peptide("G", secondary_structure="l"),
        PeptideBuilder.initialize_res("g"),
    ):
        before = residue_atom_snapshot(source_structure)
        append_residue(source_structure, "K", terminus="N")
        assert residue_atom_snapshot(source_structure)[1:] == before
        residues = chain_residues(source_structure)
        assert dihedral_degrees(
            residues[0]["N"],
            residues[0]["CA"],
            residues[0]["C"],
            residues[1]["N"],
        ) == pytest.approx(140.0, abs=1e-4)
        assert dihedral_degrees(
            residues[0]["C"],
            residues[1]["N"],
            residues[1]["CA"],
            residues[1]["C"],
        ) == pytest.approx(-120.0, abs=1e-4)
        assert_geometry_matches_forward(
            source_structure,
            build_peptide("KG", secondary_structure="l"),
        )
        report = validate_structure(source_structure, sequence="KG")
        assert report.ok, report.summary()
        assert report.issues == []

    # Non-glycine first residue missing CB cannot be inferred; L fallback.
    missing_cb = build_peptide("d", secondary_structure="l")
    del missing_cb[0]["A"][(" ", 1, " ")]["CB"]
    backbone_before = [
        (
            atom.get_name(),
            tuple(float(v) for v in atom.coord),
        )
        for atom in (
            missing_cb[0]["A"][(" ", 1, " ")]["N"],
            missing_cb[0]["A"][(" ", 1, " ")]["CA"],
            missing_cb[0]["A"][(" ", 1, " ")]["C"],
            missing_cb[0]["A"][(" ", 1, " ")]["O"],
        )
    ]
    append_residue(missing_cb, "A", terminus="N")
    residues = chain_residues(missing_cb)
    assert dihedral_degrees(
        residues[0]["N"],
        residues[0]["CA"],
        residues[0]["C"],
        residues[1]["N"],
    ) == pytest.approx(140.0, abs=1e-4)
    assert dihedral_degrees(
        residues[0]["C"],
        residues[1]["N"],
        residues[1]["CA"],
        residues[1]["C"],
    ) == pytest.approx(-120.0, abs=1e-4)
    backbone_after = [
        (
            atom.get_name(),
            tuple(float(v) for v in atom.coord),
        )
        for atom in (
            residues[1]["N"],
            residues[1]["CA"],
            residues[1]["C"],
            residues[1]["O"],
        )
    ]
    assert backbone_after == backbone_before


def test_prepend_boundary_rules_preserved_for_d_chains():
    before_capped = build_peptide("d", cap=2, secondary_structure="l")
    snapshot = residue_atom_snapshot(before_capped)
    with pytest.raises(ValueError, match="capped N terminus"):
        append_residue(before_capped, "A", terminus="N")
    assert residue_atom_snapshot(before_capped) == snapshot

    library_first = build_peptide(
        ["S:phosphorylation", "d"], secondary_structure="l"
    )
    snapshot = residue_atom_snapshot(library_first)
    with pytest.raises(ValueError, match="standard amino acids"):
        append_residue(library_first, "A", terminus="N")
    assert residue_atom_snapshot(library_first) == snapshot

# ---------------------------------------------------------------------------
# Public PeptideBuilder helper and apply_stereoisomer cleanup
# ---------------------------------------------------------------------------


def test_recompute_o_dependent_sidechain_public_api_and_alias():
    assert "recompute_o_dependent_sidechain" in PeptideBuilder.__all__
    assert callable(PeptideBuilder.recompute_o_dependent_sidechain)
    assert (
        PeptideBuilder._recompute_o_dependent_sidechain
        is PeptideBuilder.recompute_o_dependent_sidechain
    )
    source = (PACKAGE_ROOT / "PeptideBuilder.py").read_text(
        encoding="utf-8"
    )
    assert "def recompute_o_dependent_sidechain(" in source
    assert (
        "_recompute_o_dependent_sidechain = recompute_o_dependent_sidechain"
        in source
    )


def test_append_uses_public_recompute_helper_at_both_call_sites():
    source = (PACKAGE_ROOT / "append.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    private_attrs = []
    public_attrs = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute):
            if node.attr == "_recompute_o_dependent_sidechain":
                private_attrs.append(node.attr)
            elif node.attr == "recompute_o_dependent_sidechain":
                public_attrs.append(node.attr)
    assert private_attrs == []
    assert len(public_attrs) == 2
    assert "_recompute_o_dependent_sidechain" not in source


def test_append_recompute_calls_go_through_public_helper(monkeypatch):
    spec = ResidueSpec(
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
    catalog = ResidueCatalog(custom_specs={"OREF": spec})
    calls = []
    original = PeptideBuilder.recompute_o_dependent_sidechain

    def spy(residue, atom_spec):
        calls.append((residue.get_resname(), atom_spec.key))
        return original(residue, atom_spec)

    def forbidden(*args, **kwargs):
        raise AssertionError("append referenced private builder helper")

    monkeypatch.setattr(
        PeptideBuilder, "recompute_o_dependent_sidechain", spy
    )
    monkeypatch.setattr(
        PeptideBuilder, "_recompute_o_dependent_sidechain", forbidden
    )

    prepended = build_peptide("A")
    append_residue(
        prepended, "custom:OREF", terminus="N", catalog=catalog
    )
    assert ("ORE", "custom:OREF") in calls

    inserted = build_peptide("AA")
    insert_residues(
        inserted, ["custom:OREF"], 1, catalog=catalog
    )
    assert len(calls) >= 2


def test_apply_stereoisomer_delegates_for_key_and_specgeo():
    source = (PACKAGE_ROOT / "stereochemistry.py").read_text(
        encoding="utf-8"
    )
    assert "if isinstance(geo_or_key, SpecGeo):" not in source
    from_key = stereochemistry.apply_stereoisomer(
        "K:fluorination", "alternate"
    )
    assert isinstance(from_key, SpecGeo)
    assert from_key.spec.provenance["stereoisomer"]["variant"] == "alternate"
    from_spec = stereochemistry.apply_stereoisomer(from_key, "default")
    assert from_spec.spec.key == "K:fluorination"
    assert "stereoisomer" not in from_spec.spec.provenance
    assert from_key.spec.provenance["stereoisomer"]["variant"] == "alternate"


# ---------------------------------------------------------------------------
# Stereoisomer steric-contact metadata honesty
# ---------------------------------------------------------------------------


def _independent_graph(spec):
    """Build the heavy-atom graph independently from the public spec fields."""
    nodes = list(BACKBONE) + [atom.name for atom in spec.atoms]
    edges = {("N", "CA"), ("CA", "C"), ("C", "O")}
    for atom in spec.atoms:
        edges.add(tuple(sorted((atom.name, atom.refs[2]))))
    # Parent ring closure: proline CD is bonded back to backbone N.
    if spec.parent.upper() == "P" and "CD" in nodes:
        edges.add(("N", "CD"))
    adjacency = {name: set() for name in nodes}
    for first, second in edges:
        adjacency[first].add(second)
        adjacency[second].add(first)
    distances = {}
    for source in nodes:
        local = {source: 0}
        frontier = [source]
        while frontier:
            following = []
            for current in frontier:
                for neighbor in adjacency[current]:
                    if neighbor not in local:
                        local[neighbor] = local[current] + 1
                        following.append(neighbor)
            frontier = following
        distances[source] = local
    return nodes, distances


def _independent_contacts(spec):
    """Compute nonbonded heavy-atom contacts independently of the package."""
    structure = PeptideBuilder.initialize_res(
        SpecGeo(spec, Geometry.geometry(spec.parent))
    )
    residue = structure[0]["A"].child_list[0]
    coords = {
        atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
        for atom in residue.get_atoms()
    }
    elements = {
        atom.get_name(): atom.element.strip().upper()
        for atom in residue.get_atoms()
    }
    nodes, distances = _independent_graph(spec)
    entries = []
    for index, first in enumerate(nodes):
        for second in nodes[index + 1 :]:
            graph_distance = distances[first].get(second, 99)
            if graph_distance <= 2:
                continue
            value = float(
                np.linalg.norm(coords[first] - coords[second])
            )
            radius_sum = VDW_RADII.get(
                elements[first], VDW_FALLBACK
            ) + VDW_RADII.get(elements[second], VDW_FALLBACK)
            entries.append(
                {
                    "atoms": [first, second],
                    "distance": value,
                    "vdw_ratio": value / radius_sum,
                    "graph_distance": graph_distance,
                }
            )
    distance_sorted = sorted(
        entries,
        key=lambda entry: (
            entry["distance"],
            entry["atoms"][0],
            entry["atoms"][1],
        ),
    )
    below_distance = [
        entry
        for entry in distance_sorted
        if entry["distance"] < SHORT_DISTANCE
    ]
    below_ratio = sorted(
        [
            entry
            for entry in entries
            if entry["vdw_ratio"] < SHORT_RATIO
        ],
        key=lambda entry: (
            entry["vdw_ratio"],
            entry["distance"],
            entry["atoms"][0],
            entry["atoms"][1],
        ),
    )
    short_entries = [
        entry
        for entry in distance_sorted
        if entry["distance"] < SHORT_DISTANCE
        or entry["vdw_ratio"] < SHORT_RATIO
    ]
    return {
        "min_distance": distance_sorted[0]["distance"],
        "min_distance_pair": distance_sorted[0],
        "min_ratio": below_ratio[0]["vdw_ratio"]
        if below_ratio
        else min(entry["vdw_ratio"] for entry in entries),
        "min_ratio_pair": min(
            entries, key=lambda entry: entry["vdw_ratio"]
        ),
        "below_distance": below_distance,
        "below_ratio": below_ratio,
        "short": short_entries,
        "has_short": bool(short_entries),
        "pair_count": len(entries),
    }


def _assert_contact_record_matches(record, expected):
    assert record["min_distance_angstrom"] == pytest.approx(
        expected["min_distance"], abs=1e-5
    )
    assert record["min_vdw_ratio"] == pytest.approx(
        expected["min_ratio"], abs=1e-5
    )
    assert record["min_distance_pair"]["atoms"] == list(
        expected["min_distance_pair"]["atoms"]
    )
    assert record["min_distance_pair"]["distance"] == pytest.approx(
        expected["min_distance_pair"]["distance"], abs=1e-5
    )
    assert record["min_distance_pair"]["graph_distance"] == (
        expected["min_distance_pair"]["graph_distance"]
    )
    assert record["min_vdw_ratio_pair"]["vdw_ratio"] == pytest.approx(
        expected["min_ratio_pair"]["vdw_ratio"], abs=1e-5
    )
    assert record["nonbonded_pair_count"] == expected["pair_count"]
    assert record["pairs_below_2_7_angstrom_count"] == len(
        expected["below_distance"]
    )
    assert record["pairs_below_vdw_ratio_0_85_count"] == len(
        expected["below_ratio"]
    )
    assert record["short_contacts_count"] == len(expected["short"])
    assert record["has_short_contacts"] is expected["has_short"]
    for field_name, expected_entries in (
        ("pairs_below_2_7_angstrom", expected["below_distance"]),
        ("pairs_below_vdw_ratio_0_85", expected["below_ratio"]),
        ("short_contacts", expected["short"]),
    ):
        entries = record[field_name]
        assert len(entries) == len(expected_entries)
        expected_sorted = sorted(
            expected_entries,
            key=lambda entry: (
                entry["distance"]
                if field_name != "pairs_below_vdw_ratio_0_85"
                else entry["vdw_ratio"],
                entry["atoms"][0],
                entry["atoms"][1],
            ),
        )
        for actual, wanted in zip(entries, expected_sorted):
            assert actual["atoms"] == list(wanted["atoms"])
            assert actual["distance"] == pytest.approx(
                wanted["distance"], abs=1e-5
            )
            assert actual["vdw_ratio"] == pytest.approx(
                wanted["vdw_ratio"], abs=1e-5
            )
            assert actual["graph_distance"] == wanted["graph_distance"]


@pytest.mark.parametrize(
    "key",
    [
        "P:fluorination",
        "p:fluorination",
        "P:bromination",
        "D:fluorination",
        "d:fluorination",
        "N:fluorination",
        "M:oxidation",
        "M:ethylation",
        "K:fluorination",
        "Q:fluorination",
    ],
)
def test_steric_provenance_matches_independent_contacts(key):
    alt_spec = stereochemistry.alternate_stereoisomer_spec(key)
    default_spec = residue_library.get_residue_spec(key)
    metadata = alt_spec.provenance["stereoisomer"]
    json.dumps(metadata, allow_nan=False)
    expected_alt = _independent_contacts(alt_spec)
    expected_default = _independent_contacts(default_spec)

    assert metadata["min_nonbonded_distance_angstrom"] == pytest.approx(
        expected_alt["min_distance"], abs=1e-5
    )
    assert metadata["clash_cutoff_angstrom"] == 1.8
    assert "near-overlap guard" in metadata["clash_cutoff_note"]
    assert "not a physical clash-free guarantee" in metadata[
        "clash_cutoff_note"
    ]

    alt_record = metadata["steric_contacts"]
    default_record = metadata["default_steric_contacts"]
    definition = alt_record["definition"]
    assert definition == default_record["definition"]
    assert ">= 3 bonds" in definition
    assert "1-2 and 1-3 pairs excluded" in definition
    assert "isolated residue geometry" in definition
    assert "before peptide-embedded repositioning" in definition
    assert "2.7 A" in definition
    assert "0.85" in definition
    assert "not a physical clash-free guarantee" in definition
    assert alt_record["distance_warning_cutoff_angstrom"] == 2.7
    assert alt_record["vdw_ratio_warning_cutoff"] == 0.85

    _assert_contact_record_matches(alt_record, expected_alt)
    _assert_contact_record_matches(default_record, expected_default)
    assert metadata["clash_warning"] is expected_alt["has_short"]
    assert metadata["default_clash_warning"] is expected_default["has_short"]
    assert metadata["clash_warning_message"]
    assert "not energy-minimized" in metadata["clash_warning_message"]
    assert (
        "not a physical clash-free guarantee"
        in metadata["clash_warning_message"]
    )
    assert metadata["default_clash_warning_message"]
    assert "Steric honesty" in metadata["notes"]
    assert "no absolute r/s" in metadata["notes"].lower()
    assert "not energy-minimized" in metadata["notes"]


def test_representative_short_and_clean_alternate_contacts():
    # Pro halogen vs backbone O; D/N fluorination vs sidechain O/N; Q vs OE1.
    for key, expected_pair in (
        ("P:fluorination", {"O", "F1"}),
        ("P:bromination", {"O", "BR1"}),
        ("D:fluorination", {"OD2", "F1"}),
        ("N:fluorination", {"ND2", "F1"}),
        ("Q:fluorination", {"OE1", "F1"}),
    ):
        metadata = stereochemistry.alternate_stereoisomer_spec(
            key
        ).provenance["stereoisomer"]
        assert metadata["clash_warning"] is True
        entries = metadata["steric_contacts"]["pairs_below_2_7_angstrom"]
        assert any(set(entry["atoms"]) == expected_pair for entry in entries)
        assert metadata["clash_cutoff_angstrom"] == 1.8
        assert metadata["min_nonbonded_distance_angstrom"] >= 1.8

    # M oxidation/ethylation and K fluorination have no flagged contacts.
    for key in ("M:oxidation", "M:ethylation", "K:fluorination"):
        metadata = stereochemistry.alternate_stereoisomer_spec(
            key
        ).provenance["stereoisomer"]
        alt_record = metadata["steric_contacts"]
        assert alt_record["has_short_contacts"] is False
        assert metadata["clash_warning"] is False
        assert alt_record["pairs_below_2_7_angstrom_count"] == 0
        assert alt_record["nonbonded_pair_count"] > 0
        assert metadata["min_nonbonded_distance_angstrom"] >= 1.8


def test_default_variant_provenance_compatibility_and_metadata_consistency():
    for key in ("P:fluorination", "K:fluorination", "M:oxidation"):
        default_spec = residue_library.get_residue_spec(key)
        assert "stereoisomer" not in default_spec.provenance
        geo_default = stereochemistry.stereoisomer_geo(key, "default")
        assert geo_default.spec == default_spec
        assert "stereoisomer" not in geo_default.spec.provenance
        metadata = stereochemistry.alternate_stereoisomer_spec(
            key
        ).provenance["stereoisomer"]
        assert "steric_contacts" in metadata
        assert "default_steric_contacts" in metadata
        assert "default_clash_warning" in metadata
        assert "default_clash_warning_message" in metadata
        assert metadata["default_steric_contacts"]["definition"] == (
            metadata["steric_contacts"]["definition"]
        )


def test_all_94_eligible_alternates_still_build_with_honest_metadata():
    keys = sorted(
        key
        for key in residue_library.product_keys()
        if stereochemistry.stereoisomer_eligibility(key)["eligible"]
    )
    assert len(keys) == 94
    short_distance_keys = 0
    short_ratio_keys = 0
    warning_keys = 0
    for key in keys:
        info = stereochemistry.stereoisomer_eligibility(key)
        assert info["eligible"] is True
        assert stereochemistry.stereoisomer_variants(key) == (
            "default",
            "alternate",
        )
        alt_spec = stereochemistry.alternate_stereoisomer_spec(key)
        metadata = alt_spec.provenance["stereoisomer"]
        json.dumps(metadata, allow_nan=False)
        assert metadata["variant"] == "alternate"
        assert metadata["clash_cutoff_angstrom"] == 1.8
        assert metadata["min_nonbonded_distance_angstrom"] >= 1.8
        assert metadata["min_nonbonded_distance_angstrom"] == (
            metadata["steric_contacts"]["min_distance_angstrom"]
        )
        assert metadata["clash_warning"] is metadata["steric_contacts"][
            "has_short_contacts"
        ]
        assert metadata["default_clash_warning"] is metadata[
            "default_steric_contacts"
        ]["has_short_contacts"]
        alt_record = metadata["steric_contacts"]
        if alt_record["pairs_below_2_7_angstrom_count"]:
            short_distance_keys += 1
        if alt_record["pairs_below_vdw_ratio_0_85_count"]:
            short_ratio_keys += 1
        if alt_record["has_short_contacts"]:
            warning_keys += 1
        # Full peptide build still succeeds for every eligible alternate.
        structure = build_peptide(
            ["A", key, "K"],
            secondary_structure="l",
            stereoisomers={1: "alternate"},
        )
        residues = chain_residues(structure)
        assert [r.get_resname() for r in residues] == [
            "ALA",
            alt_spec.pdb_name,
            "LYS",
        ]
        marker = getattr(
            residues[1], "_peptideconstructor_residue_spec", None
        )
        assert marker is not None
        assert marker.provenance["stereoisomer"]["variant"] == "alternate"
        for atom in residues[1].get_atoms():
            assert np.isfinite(atom.coord).all()
    assert short_distance_keys > 0
    assert short_ratio_keys > 0
    assert warning_keys >= max(short_distance_keys, short_ratio_keys)
