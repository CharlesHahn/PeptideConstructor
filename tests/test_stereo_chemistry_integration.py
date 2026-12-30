"""Integration tests for stereoisomer selection and chemistry post-processing.

Covers the high-level API (:func:`build_peptide`, :func:`seq2pep`,
:func:`append_residue`, :func:`append_residues`, :func:`insert_residue`,
:func:`insert_residues`, :func:`build_multi_chain`), the ``build``/``append``
CLI (``--stereoisomers``, spec fields, manifest/header metadata, chemistry
flags and spec ``chemistry``), and the top-level package exports.  RDKit is
optional; RDKit-dependent tests are skipped when it is unavailable while the
lazy-import and missing-RDKit CLI error paths run unconditionally.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

import PeptideConstructor as pc
from PeptideConstructor import (
    ALTERNATE_VARIANT,
    DEFAULT_VARIANT,
    PCcli,
    ResidueCatalog,
    append_residue,
    append_residues,
    apply_stereoisomer,
    build_multi_chain,
    build_peptide,
    chemistry,
    insert_residue,
    insert_residues,
    seq2pep,
    stereochemistry,
    stereoisomer_eligibility,
    stereoisomer_variants,
    validate_structure,
)
from PeptideConstructor import io as pc_io
from PeptideConstructor.chemistry import (
    rdkit_available,
    postprocess_structure_with_report,
)
from PeptideConstructor.residue_spec import SpecGeo
from PeptideConstructor.Geometry import geometry as standard_geometry

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
FIXTURES = TESTS_DIR / "ccd_fixtures"
FIXTURE_ARGS = ["--ccd-cache", str(FIXTURES), "--ccd-offline"]


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


@pytest.fixture
def require_rdkit():
    pytest.importorskip("rdkit")


def _subprocess_env():
    env = os.environ.copy()
    python_path = [str(REPO_ROOT)]
    if env.get("PYTHONPATH"):
        python_path.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(python_path)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def run_cli(argv, capsys):
    try:
        code = PCcli.main(list(argv))
    except SystemExit as exc:
        if exc.code is None:
            code = 0
        elif isinstance(exc.code, int):
            code = exc.code
        else:
            code = 1
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def assert_clean_error(code, out, err, *substrings):
    assert code == 1
    assert out == ""
    assert err.startswith("error: ")
    assert "Traceback" not in err
    for text in substrings:
        assert text in err, (text, err)


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def write_custom_file(path, custom_id="MYRES"):
    payload = {
        "schema_version": 1,
        "residues": {
            custom_id: {
                "pdb_name": "MYR",
                "parent": "A",
                "chirality": "L",
                "atoms": [],
            }
        },
    }
    return write_json(path, payload)


def header_user_lines(path):
    lines = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("USER "):
            lines.append(line)
    return lines


def joined_user_content(lines, prefix):
    return "".join(line[len(prefix):] for line in lines if line.startswith(prefix))


def parse_structure(path):
    fmt = pc_io.format_from_path(str(path))
    return pc_io.parse_structure(str(path), format=fmt)


def chain_residues(structure, chain_id="A", model_id=0):
    return list(structure[model_id][chain_id])


def atom_coords(residue):
    return {
        atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
        for atom in residue.get_atoms()
    }


def structure_coords(structure, chain_id="A", model_id=0):
    return [atom_coords(residue) for residue in chain_residues(structure, chain_id, model_id)]


def structure_snapshot(structure):
    return [
        (
            residue.get_resname(),
            tuple(residue.id),
            [
                (
                    atom.get_name(),
                    tuple(float(value) for value in atom.get_coord()),
                    atom.element,
                )
                for atom in residue.get_atoms()
            ],
        )
        for residue in chain_residues(structure)
    ]


def chiral_volume(coords, site, ligand_a, ligand_b, ligand_c):
    center = np.asarray(coords[site], dtype=float)
    u = np.asarray(coords[ligand_a], dtype=float) - center
    v = np.asarray(coords[ligand_b], dtype=float) - center
    w = np.asarray(coords[ligand_c], dtype=float) - center
    return float(np.dot(np.cross(u, v), w))


def residue_marker(residue):
    return getattr(residue, "_peptideconstructor_residue_spec", None)


def assert_no_alternate_marker(residue):
    marker = residue_marker(residue)
    assert marker is None or "stereoisomer" not in marker.provenance


def assert_coords_close(first, second, atom_names=None, tolerance=1e-6):
    names = atom_names or sorted(first)
    for name in names:
        assert np.allclose(first[name], second[name], atol=tolerance), name


# ===========================================================================
# Package exports and lazy imports
# ===========================================================================


def test_top_level_stereochemistry_and_chemistry_exports_are_lazy():
    assert pc.chemistry is chemistry
    assert pc.stereochemistry is stereochemistry
    assert DEFAULT_VARIANT == "default"
    assert ALTERNATE_VARIANT == "alternate"
    for name in (
        "stereoisomer_eligibility",
        "stereoisomer_variants",
        "has_alternate_stereoisomer",
        "alternate_stereoisomer_spec",
        "stereoisomer_geo",
        "apply_stereoisomer",
        "validate_stereoisomer_variant",
        "stereoisomer_variants",
        "postprocess_structure",
        "postprocess_structure_with_report",
        "run_postprocessor",
        "rdkit_available",
        "chemistry_metadata_for_key",
        "validate_postprocessed_structure",
    ):
        assert callable(getattr(pc, name)), name
    assert stereoisomer_variants("K:fluorination") == ("default", "alternate")
    assert stereoisomer_eligibility("A")["eligible"] is False
    ambient_geo = apply_stereoisomer("K:fluorination", "alternate")
    assert isinstance(ambient_geo, SpecGeo)
    assert (
        ambient_geo.spec.provenance["stereoisomer"]["variant"] == "alternate"
    )
    assert pc.rdkit_available() is rdkit_available()
    assert pc.chemistry_metadata_for_key("A")["pdb_name"] == "ALA"

    script = """
import os
import sys

opens = []
network_events = []

def audit_hook(event, args):
    if event == "open" and args:
        opens.append(str(args[0]))
    elif event.startswith(("socket.", "urllib.")):
        network_events.append(event)

sys.addaudithook(audit_hook)
import PeptideConstructor

assert "rdkit" not in sys.modules, "rdkit imported at package import"
assert not [path for path in opens if path.endswith("residue_library.json")], opens
assert not network_events, network_events
assert callable(PeptideConstructor.postprocess_structure)
assert callable(PeptideConstructor.apply_stereoisomer)
print("lazy-ok")
"""
    completed = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(REPO_ROOT),
        env=_subprocess_env(),
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "lazy-ok"


# ===========================================================================
# Stereoisomer API integration
# ===========================================================================


def test_build_peptide_stereoisomer_default_alternate_geometry_and_validation():
    sequence = ["A", "K:fluorination", "K"]
    default_structure = build_peptide(sequence, secondary_structure="l", cap=0)
    explicit_default = build_peptide(
        sequence,
        secondary_structure="l",
        cap=0,
        stereoisomers={1: "default"},
    )
    alternate = build_peptide(
        sequence,
        secondary_structure="l",
        cap=0,
        stereoisomers={1: "alternate"},
    )
    default_coords = structure_coords(default_structure)
    explicit_coords = structure_coords(explicit_default)
    alt_coords = structure_coords(alternate)
    for left, right in zip(default_coords, explicit_coords):
        assert_coords_close(left, right)
    # Only the reflected new substituent F1 differs from the default.
    for index, (left, right) in enumerate(zip(default_coords, alt_coords)):
        if index == 1:
            assert_coords_close(
                left, right, [name for name in left if name != "F1"]
            )
            assert not np.allclose(left["F1"], right["F1"], atol=0.1)
        else:
            assert_coords_close(left, right)

    info = stereoisomer_eligibility("K:fluorination")
    site = info["site_atom"]
    ligand_a, ligand_b = info["reference_atoms"]
    root = info["new_atoms"][0]
    volume_default = chiral_volume(
        default_coords[1], site, ligand_a, ligand_b, root
    )
    volume_alternate = chiral_volume(
        alt_coords[1], site, ligand_a, ligand_b, root
    )
    assert abs(volume_default) > 0.5
    assert volume_default * volume_alternate < 0.0
    assert abs(volume_default + volume_alternate) <= 1e-3

    residue = chain_residues(alternate)[1]
    marker = residue_marker(residue)
    assert marker is not None
    assert marker.key == "K:fluorination"
    metadata = marker.provenance["stereoisomer"]
    assert metadata["variant"] == "alternate"
    assert metadata["site_atom"] == site
    assert marker.pdb_name == "Q1V"
    assert_no_alternate_marker(chain_residues(default_structure)[1])
    assert_no_alternate_marker(chain_residues(explicit_default)[1])

    report = validate_structure(
        alternate, sequence=sequence
    )
    assert report.ok
    assert not report.errors
    assert not report.warnings


@pytest.mark.parametrize("key", ["M:oxidation", "M:ethylation", "P:hydroxylation", "d:hydroxylation"])
def test_build_peptide_representative_alternate_products_and_ss_combo(key):
    sequence = ["A", key, "K"]
    default = build_peptide(sequence, secondary_structure="a", cap=0)
    alternate = build_peptide(
        sequence,
        secondary_structure="a",
        cap=0,
        stereoisomers={1: "alternate"},
    )
    # Secondary structure is applied identically: backbone atoms match default.
    default_residues = chain_residues(default)
    alt_residues = chain_residues(alternate)
    for name in ("N", "CA", "C", "O"):
        for left, right in zip(default_residues, alt_residues):
            assert np.allclose(
                left[name].coord, right[name].coord, atol=1e-6
            )
    info = stereoisomer_eligibility(key)
    marker = residue_marker(alt_residues[1])
    assert marker is not None
    assert marker.provenance["stereoisomer"]["variant"] == "alternate"
    assert marker.provenance["stereoisomer"]["site_atom"] == info["site_atom"]
    report = validate_structure(alternate, sequence=sequence)
    assert report.ok
    assert not report.errors
    assert not report.warnings
    # Alternate differs from default at the reflected atoms.
    default_alt_atoms = atom_coords(default_residues[1])
    alt_alt_atoms = atom_coords(alt_residues[1])
    for reflected in info["reflected_atoms"]:
        assert not np.allclose(
            default_alt_atoms[reflected],
            alt_alt_atoms[reflected],
            atol=0.1,
        )
    assert np.allclose(
        default_alt_atoms[info["site_atom"]],
        alt_alt_atoms[info["site_atom"]],
        atol=1e-6,
    )


def test_build_peptide_cap_index_mapping_and_explicit_default():
    sequence = ["A", "K:fluorination", "K"]
    capped_default = build_peptide(
        sequence, secondary_structure="l", cap=1
    )
    capped_alternate = build_peptide(
        sequence,
        secondary_structure="l",
        cap=1,
        stereoisomers={1: "alternate"},
    )
    capped_explicit_default = build_peptide(
        sequence,
        secondary_structure="l",
        cap=1,
        stereoisomers={1: "default"},
    )
    assert [residue.get_resname() for residue in chain_residues(capped_alternate)] == [
        "ACE",
        "ALA",
        "Q1V",
        "LYS",
        "NME",
    ]
    # The mapped index 1 is the second input residue, not the ACE cap.
    assert residue_marker(chain_residues(capped_alternate)[2]) is not None
    assert_no_alternate_marker(chain_residues(capped_alternate)[0])
    assert_no_alternate_marker(chain_residues(capped_alternate)[1])
    assert_no_alternate_marker(chain_residues(capped_alternate)[3])
    default_coords = structure_coords(capped_default)
    explicit_coords = structure_coords(capped_explicit_default)
    for left, right in zip(default_coords, explicit_coords):
        assert_coords_close(left, right)
    assert validate_structure(
        capped_alternate, sequence=sequence
    ).ok
    with pytest.raises(ValueError, match="Standard residue"):
        build_peptide(
            sequence,
            cap=1,
            stereoisomers={0: "alternate"},
        )


def test_seq2pep_stereoisomers_and_rotamers_combo():
    structure, capped = seq2pep(
        ["A", "K:fluorination"],
        cap=1,
        ss="a",
        stereoisomers={1: "alternate"},
    )
    assert capped == ["ACE", "A", "K:fluorination", "NME"]
    assert residue_marker(chain_residues(structure)[2]) is not None
    assert residue_marker(chain_residues(structure)[2]).provenance[
        "stereoisomer"
    ]["variant"] == "alternate"
    expected = build_peptide(
        ["A", "K:fluorination"],
        secondary_structure="a",
        cap=1,
        stereoisomers={1: "alternate"},
    )
    assert_coords_close(
        atom_coords(chain_residues(structure)[2]),
        atom_coords(chain_residues(expected)[2]),
    )
    assert validate_structure(
        structure, sequence=["A", "K:fluorination"]
    ).ok

    rotamers = {1: [60.0, -60.0, 180.0, 60.0]}
    with_rotamers = build_peptide(
        ["A", "K:fluorination", "K"],
        secondary_structure="a",
        rotamers=rotamers,
        stereoisomers={1: "alternate"},
    )
    default_with_rotamers = build_peptide(
        ["A", "K:fluorination", "K"],
        secondary_structure="a",
        rotamers=rotamers,
    )
    alternate_without_rotamers = build_peptide(
        ["A", "K:fluorination", "K"],
        secondary_structure="a",
        stereoisomers={1: "alternate"},
    )
    rot_residue = chain_residues(with_rotamers)[1]
    assert residue_marker(rot_residue).provenance["stereoisomer"][
        "variant"
    ] == "alternate"
    rot_coords = atom_coords(rot_residue)
    default_rot_coords = atom_coords(
        chain_residues(default_with_rotamers)[1]
    )
    assert_coords_close(
        rot_coords,
        default_rot_coords,
        [name for name in rot_coords if name != "F1"],
    )
    assert not np.allclose(
        rot_coords["F1"], default_rot_coords["F1"], atol=1e-3
    )
    assert any(
        not np.allclose(
            rot_coords[name],
            atom_coords(chain_residues(alternate_without_rotamers)[1])[name],
            atol=1e-3,
        )
        for name in rot_coords
    )
    report = validate_structure(
        with_rotamers, sequence=["A", "K:fluorination", "K"]
    )
    assert report.ok
    assert not report.errors
    assert not report.warnings


def test_build_multi_chain_per_chain_stereoisomers():
    default = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AK"},
            {
                "chain_id": "B",
                "sequence": ["A", "K:fluorination", "K"],
            },
        ],
        spacing=10.0,
    )
    alternate = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AK"},
            {
                "chain_id": "B",
                "sequence": ["A", "K:fluorination", "K"],
                "stereoisomers": {1: "alternate"},
            },
        ],
        spacing=10.0,
    )
    assert residue_marker(chain_residues(alternate, "B")[1]).provenance[
        "stereoisomer"
    ]["variant"] == "alternate"
    assert_no_alternate_marker(chain_residues(alternate, "A")[1])
    b_default = atom_coords(chain_residues(default, "B")[1])
    b_alternate = atom_coords(chain_residues(alternate, "B")[1])
    assert not np.allclose(b_default["F1"], b_alternate["F1"], atol=0.1)
    assert validate_structure(
        alternate,
        sequence=["A", "K:fluorination", "K"],
        chain_id="B",
    ).ok
    assert validate_structure(
        alternate, sequence="AK", chain_id="A"
    ).ok
    with pytest.raises(ValueError) as excinfo:
        build_multi_chain(
            [
                {
                    "chain_id": "A",
                    "sequence": "AK",
                    "unexpected": 1,
                }
            ]
        )
    message = str(excinfo.value)
    assert "unknown key" in message
    assert "stereoisomers" in message


def test_stereoisomer_mapping_validation_errors_name_context(
    ccd_catalog, custom_catalog
):
    sequence = ["A", "K:fluorination", "K"]
    cases = [
        ([0], "stereoisomers must be a mapping"),
        ("bad", "stereoisomers must be a mapping"),
        ({True: "alternate"}, "integer residue indices"),
        ({"1": "alternate"}, "integer residue indices"),
        ({3: "alternate"}, "out of range"),
        ({-1: "alternate"}, "out of range"),
        ({1: "Alternate"}, "unknown variant"),
        ({1: "bogus"}, "unknown variant"),
        ({1: 1}, "unknown variant"),
    ]
    for mapping, fragment in cases:
        with pytest.raises(ValueError) as excinfo:
            build_peptide(sequence, stereoisomers=mapping)
        assert fragment in str(excinfo.value)

    ineligible_cases = [
        (["A", "K:fluorination", "K"], 0, "A", "Standard residue", None),
        (["A:hydroxylation", "K"], 0, "A:hydroxylation", "alias", None),
        (["A", "K:methylation"], 1, "K:methylation", "not supported", None),
        (["A", "F:fluorination"], 1, "F:fluorination", "planar", None),
        (["A", "custom:MYRES"], 1, "custom:MYRES", "custom", custom_catalog),
        (["A", "ccd:HYP"], 1, "ccd:HYP", "CCD", ccd_catalog),
    ]
    for variant in ("alternate", "default"):
        for seq, index, key, reason, catalog in ineligible_cases:
            with pytest.raises(ValueError) as excinfo:
                build_peptide(
                    seq,
                    stereoisomers={index: variant},
                    catalog=catalog,
                )
            message = str(excinfo.value)
            assert "stereoisomers[{}]".format(index) in message
            assert key in message
            assert variant in message
            assert reason.lower() in message.lower(), message


@pytest.fixture
def ccd_catalog():
    from PeptideConstructor.ccd_provider import CCDProvider

    provider = CCDProvider(cache_dir=FIXTURES, offline=True)
    return ResidueCatalog(ccd_provider=provider)


@pytest.fixture
def custom_catalog():
    spec = pc.ResidueSpec(
        key="custom:MYRES",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="custom",
        site="",
        atoms=(),
    )
    return ResidueCatalog({"custom:MYRES": spec})


def test_append_residue_stereoisomers_termini_geo_and_atomicity():
    for terminus in ("C", "N"):
        default = build_peptide("AK", cap=0)
        alternate = build_peptide("AK", cap=0)
        append_residue(
            default,
            "K:fluorination",
            terminus=terminus,
            stereoisomers={0: "default"},
        )
        append_residue(
            alternate,
            "K:fluorination",
            terminus=terminus,
            stereoisomers={0: "alternate"},
        )
        expected_order = (
            ["ALA", "LYS", "Q1V"]
            if terminus == "C"
            else ["Q1V", "ALA", "LYS"]
        )
        assert [r.get_resname() for r in chain_residues(alternate)] == expected_order
        position = 2 if terminus == "C" else 0
        marker = residue_marker(chain_residues(alternate)[position])
        assert marker is not None
        assert marker.provenance["stereoisomer"]["variant"] == "alternate"
        assert_no_alternate_marker(chain_residues(default)[position])
        default_atoms = atom_coords(chain_residues(default)[position])
        alt_atoms = atom_coords(chain_residues(alternate)[position])
        assert not np.allclose(default_atoms["F1"], alt_atoms["F1"], atol=0.1)
        assert_coords_close(
            default_atoms,
            alt_atoms,
            [name for name in default_atoms if name != "F1"],
        )
        expected_sequence = (
            ["A", "K", "K:fluorination"]
            if terminus == "C"
            else ["K:fluorination", "A", "K"]
        )
        report = validate_structure(alternate, sequence=expected_sequence)
        assert report.ok
        assert not report.errors
        assert not report.warnings

    # SpecGeo input: alternate is materialised without mutating the caller.
    source_geo = stereochemistry.stereoisomer_geo(
        "K:fluorination", "default"
    )
    source_geo.phi = -77.0
    source_geo.psi_im1 = 99.0
    source_geo.omega = 170.0
    geo_structure = build_peptide("AK", cap=0)
    append_residue(
        geo_structure, source_geo, stereoisomers={0: "alternate"}
    )
    assert source_geo.spec.key == "K:fluorination"
    assert "stereoisomer" not in source_geo.spec.provenance
    assert residue_marker(chain_residues(geo_structure)[2]) is not None

    for bad_mapping, fragment in (
        ({1: "alternate"}, "out of range"),
        ({0: "bogus"}, "unknown variant"),
        ({0: "default"}, "Standard residue"),
    ):
        structure = build_peptide("AK", cap=0)
        snapshot = structure_snapshot(structure)
        residue_key = "K" if fragment == "Standard residue" else "K:fluorination"
        with pytest.raises(ValueError) as excinfo:
            append_residue(
                structure, residue_key, stereoisomers=bad_mapping
            )
        assert fragment in str(excinfo.value)
        assert structure_snapshot(structure) == snapshot
    # Standard Geo input is ineligible too.
    structure = build_peptide("AK", cap=0)
    snapshot = structure_snapshot(structure)
    with pytest.raises(ValueError, match="Standard residue"):
        append_residue(
            structure,
            standard_geometry("A"),
            stereoisomers={0: "alternate"},
        )
    assert structure_snapshot(structure) == snapshot


def test_append_insert_multi_residue_stereoisomers_with_ss_rotamers_and_atomicity():
    rotamers = {0: [60.0, -60.0, 180.0, 60.0]}
    for operation in ("append", "insert"):
        default = build_peptide("AK", cap=0)
        alternate = build_peptide("AK", cap=0)
        if operation == "append":
            append_residues(
                default,
                ["K:fluorination", "A"],
                secondary_structure=["a", "l"],
                rotamers=rotamers,
            )
            append_residues(
                alternate,
                ["K:fluorination", "A"],
                secondary_structure=["a", "l"],
                rotamers=rotamers,
                stereoisomers={0: "alternate"},
            )
            inserted_index = 2
            expected_sequence = ["A", "K", "K:fluorination", "A"]
        else:
            insert_residues(
                default,
                ["K:fluorination", "A"],
                1,
                secondary_structure=["a", "l"],
                rotamers=rotamers,
            )
            insert_residues(
                alternate,
                ["K:fluorination", "A"],
                1,
                secondary_structure=["a", "l"],
                rotamers=rotamers,
                stereoisomers={0: "alternate"},
            )
            inserted_index = 1
            expected_sequence = ["A", "K:fluorination", "A", "K"]
        inserted = chain_residues(alternate)[inserted_index]
        marker = residue_marker(inserted)
        assert marker is not None
        assert marker.provenance["stereoisomer"]["variant"] == "alternate"
        assert_no_alternate_marker(
            chain_residues(default)[inserted_index]
        )
        default_atoms = atom_coords(chain_residues(default)[inserted_index])
        alt_atoms = atom_coords(inserted)
        assert not np.allclose(default_atoms["F1"], alt_atoms["F1"], atol=0.1)
        assert_coords_close(
            default_atoms,
            alt_atoms,
            [name for name in default_atoms if name != "F1"],
        )
        # The residue after the modified one is the unmodified Ala.
        assert chain_residues(alternate)[inserted_index + 1].get_resname() == "ALA"
        report = validate_structure(
            alternate, sequence=expected_sequence
        )
        assert report.ok
        assert not report.errors
        assert not report.warnings

    # Prepend with terminus="N".
    prepended = build_peptide("AK", cap=0)
    append_residues(
        prepended,
        ["K:fluorination"],
        terminus="N",
        stereoisomers={0: "alternate"},
    )
    assert [r.get_resname() for r in chain_residues(prepended)] == [
        "Q1V",
        "ALA",
        "LYS",
    ]
    assert residue_marker(chain_residues(prepended)[0]).provenance[
        "stereoisomer"
    ]["variant"] == "alternate"
    assert validate_structure(
        prepended, sequence=["K:fluorination", "A", "K"]
    ).ok

    # Single-residue insertion.
    single = build_peptide("AK", cap=0)
    insert_residue(
        single, "M:oxidation", 1, stereoisomers={0: "alternate"}
    )
    assert [r.get_resname() for r in chain_residues(single)] == [
        "ALA",
        "Q2F",
        "LYS",
    ]
    assert residue_marker(chain_residues(single)[1]).provenance[
        "stereoisomer"
    ]["variant"] == "alternate"
    assert validate_structure(
        single, sequence=["A", "M:oxidation", "K"]
    ).ok

    # Failed calls leave the structure byte-for-byte untouched.
    for call in (
        lambda s: append_residues(
            s, ["K:fluorination"], stereoisomers={1: "alternate"}
        ),
        lambda s: insert_residues(
            s, ["K:fluorination"], 1, stereoisomers={0: "bogus"}
        ),
        lambda s: insert_residue(
            s, "A", 1, stereoisomers={0: "alternate"}
        ),
    ):
        structure = build_peptide("AK", cap=0)
        snapshot = structure_snapshot(structure)
        with pytest.raises(ValueError):
            call(structure)
        assert structure_snapshot(structure) == snapshot


# ===========================================================================
# CLI stereoisomers
# ===========================================================================


def test_cli_build_stereoisomers_file_manifest_and_header(
    workdir, capsys
):
    stereo_file = write_json(workdir / "stereo.json", {"1": "alternate"})
    out = workdir / "alt.pdb"
    manifest = workdir / "alt.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K:fluorination,K",
            "-o",
            str(out),
            "--stereoisomers",
            str(stereo_file),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    lines = header_user_lines(out)
    assert all(len(line) <= 80 for line in lines)
    map_content = joined_user_content(lines, "USER  Map : ")
    assert (
        "2=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in map_content
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["stereoisomers"] == {"1": "alternate"}
    assert data["residues"][1]["stereoisomer"] == "alternate"
    assert "stereoisomer" not in data["residues"][0]
    assert "stereoisomer" not in data["residues"][2]
    assert data["validation"]["ok"] is True
    assert data["chemistry"] is None
    assert data["residues"][1]["input_key"] == "K:fluorination"
    assert data["residues"][1]["resolved_key"] == "K:fluorination"

    # Default run: identical header schema without the annotation and null map.
    default_out = workdir / "default.pdb"
    default_manifest = workdir / "default.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K:fluorination,K",
            "-o",
            str(default_out),
            "--manifest",
            str(default_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    default_data = json.loads(
        default_manifest.read_text(encoding="utf-8")
    )
    assert default_data["stereoisomers"] is None
    assert "stereoisomer" not in default_data["residues"][1]
    default_map = joined_user_content(
        header_user_lines(default_out), "USER  Map : "
    )
    assert "stereoisomer" not in default_map
    default_atoms = atom_coords(
        chain_residues(parse_structure(default_out))[1]
    )
    alt_atoms = atom_coords(chain_residues(parse_structure(out))[1])
    assert not np.allclose(
        default_atoms["F1"], alt_atoms["F1"], atol=1e-2
    )
    assert_coords_close(
        default_atoms, alt_atoms, ["N", "CA", "C", "O", "CB", "CG"], tolerance=2e-3
    )


def test_cli_build_stereoisomers_spec_override_order_and_caps(
    workdir, capsys
):
    spec = workdir / "spec.json"
    out = workdir / "spec.pdb"
    manifest = workdir / "spec.manifest.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": ["K:fluorination", "A", "M:oxidation"],
            "stereoisomers": {"2": "alternate", "0": "default"},
            "cap": 1,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0, stderr
    data = json.loads(manifest.read_text(encoding="utf-8"))
    # Normalized keys are sorted integers; explicit default is preserved.
    assert data["stereoisomers"] == {"0": "default", "2": "alternate"}
    assert [residue.get("stereoisomer") for residue in data["residues"]] == [
        None,
        None,
        "alternate",
    ]
    lines = header_user_lines(out)
    map_content = joined_user_content(lines, "USER  Map : ")
    # ACE cap offset: input index 2 is chain position 4 (1-based with ACE).
    assert "4=M:oxidation(" in map_content
    assert "stereoisomer=alternate" in map_content
    assert map_content.count("stereoisomer=alternate") == 1
    assert all(len(line) <= 80 for line in lines)
    # CLI --stereoisomers overrides the spec field.
    override_file = write_json(workdir / "override.json", {"0": "alternate"})
    override_out = workdir / "override.pdb"
    override_manifest = workdir / "override.manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "--stereoisomers",
            str(override_file),
            "-o",
            str(override_out),
            "--manifest",
            str(override_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    override_data = json.loads(
        override_manifest.read_text(encoding="utf-8")
    )
    assert override_data["stereoisomers"] == {"0": "alternate"}
    assert override_data["residues"][0]["stereoisomer"] == "alternate"
    override_map = joined_user_content(
        header_user_lines(override_out), "USER  Map : "
    )
    assert "2=K:fluorination(" in override_map
    assert override_map.count("stereoisomer=alternate") == 1

    # Explicit default mapping is a no-op without header annotation.
    default_file = write_json(workdir / "default.json", {"1": "default"})
    default_out = workdir / "explicit_default.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K:fluorination,K",
            "-o",
            str(default_out),
            "--stereoisomers",
            str(default_file),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert "stereoisomer=alternate" not in "".join(
        header_user_lines(default_out)
    )


def test_cli_build_multi_chain_stereoisomers_and_models(workdir, capsys):
    spec = workdir / "multi.json"
    out = workdir / "multi.pdb"
    manifest = workdir / "multi.manifest.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {
                    "chain_id": "B",
                    "residues": ["A", "K:fluorination", "K"],
                    "stereoisomers": {"1": "alternate"},
                },
            ],
            "models": 2,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0, stderr
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["stereoisomers"] is None
    assert data["chains"][0]["stereoisomers"] is None
    assert data["chains"][1]["stereoisomers"] == {"1": "alternate"}
    assert data["chains"][1]["residues"][1]["stereoisomer"] == "alternate"
    assert "stereoisomer" not in data["chains"][0]["residues"][1]
    lines = header_user_lines(out)
    assert all(len(line) <= 80 for line in lines)
    map_content = joined_user_content(lines, "USER  Map : ")
    assert "B:2=K:fluorination(" in map_content
    assert map_content.count("stereoisomer=alternate") == 1
    assert any(line.startswith("USER  Models : 2") for line in lines)

    # Top-level stereoisomers with chains is rejected like rotamers.
    bad_spec = workdir / "bad_top.json"
    write_json(
        bad_spec,
        {
            "schema_version": 1,
            "chains": [{"chain_id": "A", "residues": "AK"}],
            "stereoisomers": {"0": "alternate"},
            "output": str(workdir / "never.pdb"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(bad_spec)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "cannot be combined with 'chains'"
    )
    assert not (workdir / "never.pdb").exists()

    # CLI --stereoisomers cannot override chains specs.
    stereo_file = write_json(workdir / "stereo.json", {"1": "alternate"})
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "--stereoisomers",
            str(stereo_file),
            "-o",
            str(workdir / "never2.pdb"),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "--stereoisomers",
        "cannot be used with a spec file that defines 'chains'",
    )
    assert not (workdir / "never2.pdb").exists()

    # Single-chain multi-model build records normalized stereo at both levels.
    single_models_spec = workdir / "single_models.json"
    single_out = workdir / "single_models.pdb"
    single_manifest = workdir / "single_models.manifest.json"
    write_json(
        single_models_spec,
        {
            "schema_version": 1,
            "residues": ["A", "K:fluorination", "K"],
            "stereoisomers": {"1": "alternate"},
            "models": 2,
            "output": str(single_out),
            "manifest": str(single_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(single_models_spec)], capsys
    )
    assert code == 0, stderr
    single_data = json.loads(
        single_manifest.read_text(encoding="utf-8")
    )
    assert single_data["stereoisomers"] == {"1": "alternate"}
    assert single_data["chains"][0]["stereoisomers"] == {"1": "alternate"}
    assert single_data["chains"][0]["residues"][1]["stereoisomer"] == "alternate"
    parsed = parse_structure(single_out)
    assert [model.id for model in parsed.get_models()] == [0, 1]
    for model in parsed.get_models():
        assert residue_marker(
            list(model["A"])[1]
        ) is None  # markers are not serialized
        # Both models carry the same alternate coordinates.
        assert_coords_close(
            atom_coords(list(parsed[0]["A"])[1]),
            atom_coords(list(model["A"])[1]),
        )


def test_cli_stereoisomers_errors_no_output_or_partial_write(
    workdir, capsys
):
    out = workdir / "out.pdb"
    manifest = workdir / "out.json"
    out.write_text("SENTINEL", encoding="utf-8")

    def expect_error(argv, *substrings):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(code, stdout, stderr, *substrings)
        assert out.read_text(encoding="utf-8") == "SENTINEL"
        assert not manifest.exists()

    base = [
        "build",
        "-s",
        "A,K:fluorination,K",
        "-o",
        str(out),
        "--manifest",
        str(manifest),
    ]
    missing = workdir / "missing.json"
    expect_error(
        base + ["--stereoisomers", str(missing)],
        "stereoisomers file not found",
    )
    expect_error(
        base + ["--stereoisomers", str(workdir)],
        "not a regular file",
    )
    bad_utf8 = workdir / "bad_utf8.json"
    bad_utf8.write_bytes(b'{"0": "\xff"}')
    expect_error(
        base + ["--stereoisomers", str(bad_utf8)],
        "invalid UTF-8 in stereoisomers file",
    )
    duplicate = workdir / "duplicate.json"
    duplicate.write_text(
        '{"1": "alternate", "1": "default"}', encoding="utf-8"
    )
    expect_error(
        base + ["--stereoisomers", str(duplicate)],
        "duplicate JSON key",
    )
    nonfinite = workdir / "nonfinite.json"
    nonfinite.write_text('{"1": NaN}', encoding="utf-8")
    expect_error(
        base + ["--stereoisomers", str(nonfinite)],
        "non-finite JSON constant",
    )

    file_cases = [
        ([1], "must contain a JSON object"),
        ({"1": "Alternate"}, "must be 'default' or 'alternate'"),
        ({"1": True}, "must be 'default' or 'alternate'"),
        ({"01": "alternate"}, "invalid residue index key"),
        ({"-1": "alternate"}, "invalid residue index key"),
        ({"x": "alternate"}, "invalid residue index key"),
        ({"9": "alternate"}, "out of range"),
        ({"0": "alternate"}, "Standard residue"),
    ]
    for payload, fragment in file_cases:
        stereo = write_json(workdir / "bad.json", payload)
        expect_error(
            base + ["--stereoisomers", str(stereo)],
            fragment,
        )

    # Ineligible products, aliases, custom and CCD residues in CLI files.
    for sequence, payload, fragments, extra in (
        (
            "A,F:fluorination,K",
            {"1": "alternate"},
            ("stereoisomers[1]", "F:fluorination", "alternate", "planar"),
            [],
        ),
        (
            "A,A:hydroxylation,K",
            {"1": "default"},
            ("stereoisomers[1]", "A:hydroxylation", "default", "alias"),
            [],
        ),
        (
            "A,ccd:HYP,K",
            {"1": "alternate"},
            ("stereoisomers[1]", "ccd:HYP", "alternate", "CCD"),
            FIXTURE_ARGS,
        ),
        (
            "A,custom:MYRES,K",
            {"1": "alternate"},
            ("stereoisomers[1]", "custom:MYRES", "alternate", "custom"),
            [],
        ),
    ):
        stereo = write_json(workdir / "bad2.json", payload)
        argv = [
            "build",
            "-s",
            sequence,
            "-o",
            str(out),
            "--manifest",
            str(manifest),
            "--stereoisomers",
            str(stereo),
        ]
        if "custom" in sequence:
            argv += ["--residue-file", str(write_custom_file(workdir / "custom.json"))]
        argv += extra
        expect_error(argv, *fragments)

    # Spec schema and eligibility errors.
    spec_cases = [
        (
            {"schema_version": 1, "residues": "AK", "stereoisomers": [1]},
            "stereoisomers must be a JSON object",
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "stereoisomers": {"01": "alternate"},
            },
            "invalid residue index key",
        ),
        (
            {
                "schema_version": 1,
                "residues": "A,K:fluorination,K",
                "stereoisomers": {"1": "Alternate"},
            },
            "must be 'default' or 'alternate'",
        ),
        (
            {
                "schema_version": 1,
                "residues": "A,K:fluorination,K",
                "stereoisomers": {"9": "alternate"},
            },
            "out of range",
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "stereoisomers": {"0": "alternate"},
            },
            "Standard residue",
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "stereoisomers": {"1": "alternate"},
            },
            "K:fluorination",  # ineligible standard K at index 1
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "chemistry": [],
            },
            "must be a JSON object",
        ),
    ]
    for index, (payload, fragment) in enumerate(spec_cases):
        if fragment == "K:fluorination":
            payload["residues"] = "A,K,K"
            fragment = "Standard residue"
        payload = dict(payload)
        payload["output"] = str(out)
        payload["manifest"] = str(manifest)
        spec = write_json(workdir / "bad_spec.json", payload)
        expect_error(
            ["build", "--spec", str(spec)], fragment
        )

    # Path collisions with the stereoisomers file never overwrite it.
    stereo = write_json(workdir / "collide.json", {"1": "alternate"})
    original = stereo.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K:fluorination,K",
            "-o",
            str(stereo),
            "--stereoisomers",
            str(stereo),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--stereoisomers"
    )
    assert stereo.read_text(encoding="utf-8") == original
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K:fluorination,K",
            "-o",
            str(workdir / "other.pdb"),
            "--manifest",
            str(stereo),
            "--stereoisomers",
            str(stereo),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--stereoisomers"
    )
    assert stereo.read_text(encoding="utf-8") == original
    assert out.read_text(encoding="utf-8") == "SENTINEL"


def test_cli_append_insert_stereoisomers_header_and_errors(
    workdir, capsys
):
    base = workdir / "base.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(base)], capsys
    )
    assert code == 0, stderr
    stereo = write_json(workdir / "stereo.json", {"0": "alternate"})
    default_stereo = write_json(workdir / "default.json", {"0": "default"})

    appended = workdir / "appended.pdb"
    default_appended = workdir / "default_appended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(appended),
            "-s",
            "K:fluorination",
            "--stereoisomers",
            str(stereo),
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(default_appended),
            "-s",
            "K:fluorination",
            "--stereoisomers",
            str(default_stereo),
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    alt_struct = parse_structure(appended)
    default_struct = parse_structure(default_appended)
    assert [r.get_resname() for r in chain_residues(alt_struct)] == [
        "ALA",
        "LYS",
        "Q1V",
    ]
    alt_map = joined_user_content(
        header_user_lines(appended), "USER  Map : "
    )
    assert (
        "3=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in alt_map
    assert "stereoisomer" not in joined_user_content(
        header_user_lines(default_appended), "USER  Map : "
    )
    assert not np.allclose(
        atom_coords(chain_residues(default_struct)[2])["F1"],
        atom_coords(chain_residues(alt_struct)[2])["F1"],
        atol=1e-2,
    )
    assert all(len(line) <= 80 for line in header_user_lines(appended))

    # Default append preserves input headers verbatim (no rewrite).
    preserved = workdir / "preserved.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(preserved),
            "-s",
            "K:fluorination",
            "--stereoisomers",
            str(stereo),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert header_user_lines(preserved) == header_user_lines(base)

    inserted = workdir / "inserted.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(inserted),
            "-s",
            "K:fluorination",
            "--insert-after",
            "1",
            "--stereoisomers",
            str(stereo),
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    inserted_struct = parse_structure(inserted)
    assert [r.get_resname() for r in chain_residues(inserted_struct)] == [
        "ALA",
        "Q1V",
        "LYS",
    ]
    inserted_map = joined_user_content(
        header_user_lines(inserted), "USER  Map : "
    )
    assert (
        "2=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in inserted_map

    # Prepend with --terminus N and rewrite-header.
    prepended = workdir / "prepended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(prepended),
            "-s",
            "K:fluorination",
            "--terminus",
            "N",
            "--stereoisomers",
            str(stereo),
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    prepended_struct = parse_structure(prepended)
    assert [r.get_resname() for r in chain_residues(prepended_struct)] == [
        "Q1V",
        "ALA",
        "LYS",
    ]
    prepended_map = joined_user_content(
        header_user_lines(prepended), "USER  Map : "
    )
    assert (
        "1=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in prepended_map

    # Errors leave inputs/outputs untouched and write nothing.
    sentinel = workdir / "sentinel.pdb"
    sentinel.write_text("SENTINEL", encoding="utf-8")
    base_text = base.read_text(encoding="utf-8")
    bad_cases = [
        ({"1": "alternate"}, "out of range"),
        ({"0": "bogus"}, "must be 'default' or 'alternate'"),
        ({"0": "alternate"}, "Standard residue"),
    ]
    for payload, fragment in bad_cases:
        bad = write_json(workdir / "bad.json", payload)
        sequence = "K" if fragment == "Standard residue" else "K:fluorination"
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(base),
                "-o",
                str(sentinel),
                "-s",
                sequence,
                "--stereoisomers",
                str(bad),
                "--rewrite-header",
            ],
            capsys,
        )
        assert_clean_error(code, stdout, stderr, "stereoisomers", fragment)
        assert sentinel.read_text(encoding="utf-8") == "SENTINEL"
        assert base.read_text(encoding="utf-8") == base_text

    # Ineligible CCD residue through append/insertion.
    for extra in ([], ["--insert-after", "1"]):
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(base),
                "-o",
                str(sentinel),
                "-s",
                "ccd:HYP",
                "--stereoisomers",
                str(write_json(workdir / "ccd.json", {"0": "alternate"})),
            ]
            + extra
            + FIXTURE_ARGS,
            capsys,
        )
        assert_clean_error(code, stdout, stderr, "ccd:HYP", "CCD")
        assert sentinel.read_text(encoding="utf-8") == "SENTINEL"

    # Collision between output and --stereoisomers file.
    collide = write_json(workdir / "collide.json", {"0": "alternate"})
    collide_text = collide.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(collide),
            "-s",
            "K:fluorination",
            "--stereoisomers",
            str(collide),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--stereoisomers"
    )
    assert collide.read_text(encoding="utf-8") == collide_text
    assert base.read_text(encoding="utf-8") == base_text


def test_cli_append_rewrite_header_preserves_existing_alternate_annotation(
    workdir, capsys
):
    stereo = write_json(workdir / "stereo.json", {"2": "alternate"})
    alternate_pdb = workdir / "alternate.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K,K:fluorination,K",
            "-o",
            str(alternate_pdb),
            "--stereoisomers",
            str(stereo),
        ],
        capsys,
    )
    assert code == 0, stderr
    original_text = alternate_pdb.read_text(encoding="utf-8")

    # Appending a standard residue and rewriting the header keeps the
    # existing alternate annotation (matched by position/name identity).
    appended = workdir / "appended_alt.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(alternate_pdb),
            "-o",
            str(appended),
            "-s",
            "A",
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    appended_map = joined_user_content(
        header_user_lines(appended), "USER  Map : "
    )
    assert (
        "3=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in appended_map
    assert [r.get_resname() for r in chain_residues(parse_structure(appended))] == [
        "ALA",
        "LYS",
        "Q1V",
        "LYS",
        "ALA",
    ]

    # Prepending shifts the alternate residue position but keeps annotation.
    prepended = workdir / "prepended_alt.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(alternate_pdb),
            "-o",
            str(prepended),
            "-s",
            "A",
            "--terminus",
            "N",
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    prepended_map = joined_user_content(
        header_user_lines(prepended), "USER  Map : "
    )
    assert (
        "4=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in prepended_map

    # Inserting before the alternate residue shifts its position too.
    inserted = workdir / "inserted_before_alt.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(alternate_pdb),
            "-o",
            str(inserted),
            "-s",
            "A",
            "--insert-after",
            "1",
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    inserted_map = joined_user_content(
        header_user_lines(inserted), "USER  Map : "
    )
    assert (
        "4=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ) in inserted_map
    assert alternate_pdb.read_text(encoding="utf-8") == original_text


# ===========================================================================
# Chemistry post-processing API and CLI
# ===========================================================================


def test_cli_chemistry_add_hydrogens_output_header_and_manifest(
    workdir, capsys, require_rdkit
):
    baseline_out = workdir / "baseline.pdb"
    baseline_manifest = workdir / "baseline.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(baseline_out),
            "--manifest",
            str(baseline_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    baseline_data = json.loads(
        baseline_manifest.read_text(encoding="utf-8")
    )
    assert baseline_data["chemistry"] is None

    hydrogen_out = workdir / "hydrogen.pdb"
    hydrogen_manifest = workdir / "hydrogen.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(hydrogen_out),
            "--add-hydrogens",
            "--manifest",
            str(hydrogen_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    baseline_lines = header_user_lines(baseline_out)
    hydrogen_lines = header_user_lines(hydrogen_out)
    assert [
        line
        for line in hydrogen_lines
        if not line.startswith("USER  generated at")
    ] == [
        line
        for line in baseline_lines
        if not line.startswith("USER  generated at")
    ]
    # No hydrogen entries are added to the USER Map record.
    assert joined_user_content(hydrogen_lines, "USER  Map : ") == ""
    baseline_struct = parse_structure(baseline_out)
    hydrogen_struct = parse_structure(hydrogen_out)
    for old_residue, new_residue in zip(
        chain_residues(baseline_struct), chain_residues(hydrogen_struct)
    ):
        old_atoms = list(old_residue.get_atoms())
        new_atoms = list(new_residue.get_atoms())
        assert len(new_atoms) > len(old_atoms)
        for old_atom, new_atom in zip(old_atoms, new_atoms[: len(old_atoms)]):
            assert new_atom.get_name() == old_atom.get_name()
            assert new_atom.element == old_atom.element
            assert np.allclose(
                new_atom.coord, old_atom.coord, atol=2e-3
            )
        new_hydrogens = new_atoms[len(old_atoms) :]
        assert new_hydrogens
        assert all(atom.element == "H" for atom in new_hydrogens)
        assert all(atom.get_name().startswith("H") for atom in new_hydrogens)
    data = json.loads(hydrogen_manifest.read_text(encoding="utf-8"))
    chemistry_payload = data["chemistry"]
    assert chemistry_payload is not None
    assert chemistry_payload["backend"] == "rdkit"
    assert chemistry_payload["add_hydrogens"] is True
    assert chemistry_payload["optimize"] is False
    assert chemistry_payload["force_field"] == "MMFF94"
    assert chemistry_payload["max_iters"] is None
    assert chemistry_payload["hydrogens_added"] == 19
    assert chemistry_payload["energy_before"] is None
    assert chemistry_payload["energy_after"] is None
    assert chemistry_payload["energy_delta"] is None
    assert chemistry_payload["converged"] is None
    assert chemistry_payload["model_id"] == 0
    assert chemistry_payload["chain_id"] == "A"
    assert len(chemistry_payload["reports"]) == 1
    assert chemistry_payload["reports"][0]["hydrogens_added"] == 19
    assert chemistry_payload["reports"][0]["backend"] == "rdkit"
    assert data["validation"]["ok"] is True
    assert data["validation"]["errors"] == 0
    assert data["stereoisomers"] is None

    # --no-validate still runs chemistry and writes output/manifest.
    no_validate_out = workdir / "novalidate.pdb"
    no_validate_manifest = workdir / "novalidate.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(no_validate_out),
            "--add-hydrogens",
            "--no-validate",
            "--manifest",
            str(no_validate_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    no_validate_data = json.loads(
        no_validate_manifest.read_text(encoding="utf-8")
    )
    assert no_validate_data["validation"]["ok"] is None
    assert no_validate_data["chemistry"]["hydrogens_added"] == 19

    # mmCIF output carries the hydrogens and USER header metadata.
    cif_out = workdir / "hydrogen.cif"
    cif_manifest = workdir / "hydrogen_cif.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(cif_out),
            "--add-hydrogens",
            "--manifest",
            str(cif_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    cif_struct = parse_structure(cif_out)
    cif_hydrogens = [
        atom
        for residue in chain_residues(cif_struct)
        for atom in residue
        if atom.element == "H"
    ]
    assert len(cif_hydrogens) == 19
    cif_data = json.loads(cif_manifest.read_text(encoding="utf-8"))
    assert cif_data["chemistry"]["hydrogens_added"] == 19
    assert cif_data["validation"]["ok"] is True


def test_cli_chemistry_optimize_spec_and_overrides(
    workdir, capsys, require_rdkit
):
    baseline_out = workdir / "baseline.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(baseline_out)],
        capsys,
    )
    assert code == 0, stderr
    baseline_atoms = atom_coords(chain_residues(parse_structure(baseline_out))[1])

    optimized_out = workdir / "optimized.pdb"
    optimized_manifest = workdir / "optimized.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(optimized_out),
            "--optimize",
            "mmff94",
            "--max-iters",
            "200",
            "--manifest",
            str(optimized_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    optimized_struct = parse_structure(optimized_out)
    optimized_atoms = atom_coords(chain_residues(optimized_struct)[1])
    displacement = max(
        float(np.linalg.norm(optimized_atoms[name] - baseline_atoms[name]))
        for name in baseline_atoms
    )
    assert displacement > 0.05
    data = json.loads(optimized_manifest.read_text(encoding="utf-8"))
    payload = data["chemistry"]
    assert payload["optimize"] is True
    assert payload["add_hydrogens"] is True
    assert payload["force_field"] == "MMFF94"
    assert payload["max_iters"] == 200
    assert payload["energy_unit"] == "kcal/mol"
    for field in ("energy_before", "energy_after", "energy_delta"):
        assert payload[field] is not None
        assert math.isfinite(payload[field])
    assert payload["energy_delta"] == pytest.approx(
        payload["energy_after"] - payload["energy_before"], abs=1e-9
    )
    assert payload["energy_after"] <= payload["energy_before"] + 1e-6
    assert isinstance(payload["converged"], bool)
    assert isinstance(payload["optimization_return_code"], int)
    # Validation ran on the postprocessed coordinates and recorded the
    # resulting warning-level deviations (errors must remain zero).
    assert data["validation"]["ok"] is True
    assert data["validation"]["errors"] == 0
    assert data["validation"]["warnings"] >= 1
    assert len(payload["reports"]) == 1
    assert payload["reports"][0]["optimize"] is True
    assert payload["reports"][0]["max_iters"] == 200

    # Spec chemistry object: UFF + max_iters; CLI overrides optimize/iterations.
    spec = workdir / "chem_spec.json"
    spec_out = workdir / "chem_spec.pdb"
    spec_manifest = workdir / "chem_spec.json.manifest"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {
                "add_hydrogens": True,
                "optimize": True,
                "force_field": "UFF",
                "max_iters": 30,
            },
            "output": str(spec_out),
            "manifest": str(spec_manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0, stderr
    spec_data = json.loads(spec_manifest.read_text(encoding="utf-8"))
    assert spec_data["chemistry"]["optimize"] is True
    assert spec_data["chemistry"]["force_field"] == "UFF"
    assert spec_data["chemistry"]["max_iters"] == 30
    assert spec_data["chemistry"]["energy_after"] is not None
    assert spec_data["chemistry"]["energy_after"] <= (
        spec_data["chemistry"]["energy_before"] + 1e-6
    )
    assert spec_data["chemistry"]["converged"] in (True, False)

    override_out = workdir / "override_chem.pdb"
    override_manifest = workdir / "override_chem.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "-o",
            str(override_out),
            "--optimize",
            "MMFF94",
            "--max-iters",
            "20",
            "--manifest",
            str(override_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    override_data = json.loads(
        override_manifest.read_text(encoding="utf-8")
    )
    assert override_data["chemistry"]["force_field"] == "MMFF94"
    assert override_data["chemistry"]["max_iters"] == 20
    assert override_data["chemistry"]["optimize"] is True
    assert override_data["chemistry"]["add_hydrogens"] is True

    # CLI --optimize implies hydrogens even when the spec requests neither.
    implied_spec = workdir / "implied.json"
    implied_out = workdir / "implied.pdb"
    implied_manifest = workdir / "implied.manifest.json"
    write_json(
        implied_spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {"add_hydrogens": False},
            "output": str(implied_out),
            "manifest": str(implied_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(implied_spec),
            "--optimize",
            "UFF",
            "--max-iters",
            "15",
        ],
        capsys,
    )
    assert code == 0, stderr
    implied_data = json.loads(
        implied_manifest.read_text(encoding="utf-8")
    )
    assert implied_data["chemistry"]["add_hydrogens"] is True
    assert implied_data["chemistry"]["optimize"] is True
    assert implied_data["chemistry"]["force_field"] == "UFF"
    assert implied_data["chemistry"]["max_iters"] == 15
    assert implied_data["chemistry"]["hydrogens_added"] == 19

    # Spec chemistry with only add_hydrogens / force_field is valid (force
    # field is recorded but optimization stays disabled).
    no_opt_spec = workdir / "no_opt.json"
    no_opt_out = workdir / "no_opt.pdb"
    no_opt_manifest = workdir / "no_opt.manifest.json"
    write_json(
        no_opt_spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {
                "add_hydrogens": True,
                "force_field": "uff",
            },
            "output": str(no_opt_out),
            "manifest": str(no_opt_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(no_opt_spec)], capsys
    )
    assert code == 0, stderr
    no_opt_data = json.loads(
        no_opt_manifest.read_text(encoding="utf-8")
    )
    assert no_opt_data["chemistry"]["optimize"] is False
    assert no_opt_data["chemistry"]["force_field"] == "UFF"
    assert no_opt_data["chemistry"]["energy_after"] is None
    assert no_opt_data["chemistry"]["converged"] is None

    # Empty chemistry object is a valid no-op post-processing request: no
    # chemistry payload is recorded and the output matches a plain build.
    empty_spec = workdir / "empty_chem.json"
    empty_out = workdir / "empty_chem.pdb"
    empty_manifest = workdir / "empty_chem.manifest.json"
    write_json(
        empty_spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {},
            "output": str(empty_out),
            "manifest": str(empty_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(empty_spec)], capsys
    )
    assert code == 0, stderr
    empty_data = json.loads(
        empty_manifest.read_text(encoding="utf-8")
    )
    assert empty_data["chemistry"] is None
    assert empty_data["validation"]["ok"] is True
    empty_structure = parse_structure(empty_out)
    assert not any(
        atom.element == "H"
        for residue in chain_residues(empty_structure)
        for atom in residue
    )
    assert empty_out.read_text(encoding="utf-8") == baseline_out.read_text(
        encoding="utf-8"
    )


def test_cli_chemistry_multi_chain_models_and_mmcif(
    workdir, capsys, require_rdkit
):
    spec = workdir / "multi_chem.json"
    out = workdir / "multi_chem.pdb"
    manifest = workdir / "multi_chem.manifest.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "AG"},
            ],
            "chemistry": {
                "add_hydrogens": True,
                "optimize": True,
                "force_field": "MMFF94",
                "max_iters": 20,
            },
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0, stderr
    structure = parse_structure(out)
    for chain_id in ("A", "B"):
        assert any(
            atom.element == "H"
            for residue in chain_residues(structure, chain_id)
            for atom in residue
        )
    data = json.loads(manifest.read_text(encoding="utf-8"))
    payload = data["chemistry"]
    assert payload["backend"] == "rdkit"
    assert payload["optimize"] is True
    assert payload["force_field"] == "MMFF94"
    assert len(payload["reports"]) == 2
    assert sorted(
        (report["model_id"], report["chain_id"])
        for report in payload["reports"]
    ) == [(0, "A"), (0, "B")]
    assert "energy_after" not in payload  # multi-run: per-report only
    assert data["validation"]["ok"] is True
    assert data["validation"]["errors"] == 0

    # Single-chain multi-model loops over every model.
    models_out = workdir / "models_chem.pdb"
    models_manifest = workdir / "models_chem.manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(models_out),
            "--models",
            "2",
            "--add-hydrogens",
            "--manifest",
            str(models_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    models_data = json.loads(
        models_manifest.read_text(encoding="utf-8")
    )
    reports = models_data["chemistry"]["reports"]
    assert len(reports) == 2
    assert [report["model_id"] for report in reports] == [0, 1]
    assert all(report["hydrogens_added"] == 19 for report in reports)
    models_struct = parse_structure(models_out)
    for model in models_struct.get_models():
        assert sum(
            1
            for residue in model["A"]
            for atom in residue
            if atom.element == "H"
        ) == 19
    assert models_data["validation"]["ok"] is True

    # mmCIF output with hydrogens and USER metadata round-trips.
    cif_spec = workdir / "chem_cif.json"
    cif_out = workdir / "chem_cif.cif"
    cif_manifest = workdir / "chem_cif.manifest.json"
    write_json(
        cif_spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {"add_hydrogens": True, "optimize": False},
            "output": str(cif_out),
            "manifest": str(cif_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(cif_spec)], capsys
    )
    assert code == 0, stderr
    cif_text = cif_out.read_text(encoding="utf-8")
    assert "#PCHEADER USER  Sequence : 1A-2K" in cif_text
    cif_struct = parse_structure(cif_out)
    assert sum(
        1
        for residue in chain_residues(cif_struct)
        for atom in residue
        if atom.element == "H"
    ) == 19
    cif_data = json.loads(cif_manifest.read_text(encoding="utf-8"))
    assert cif_data["chemistry"]["hydrogens_added"] == 19
    assert cif_data["validation"]["ok"] is True


def test_cli_chemistry_schema_and_flag_errors_no_output(
    workdir, capsys, require_rdkit
):
    out = workdir / "out.pdb"
    manifest = workdir / "out.json"
    out.write_text("SENTINEL", encoding="utf-8")

    def expect_error(argv, *substrings):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(code, stdout, stderr, *substrings)
        assert out.read_text(encoding="utf-8") == "SENTINEL"
        assert not manifest.exists()

    base = ["build", "-s", "AK", "-o", str(out), "--manifest", str(manifest)]
    expect_error(
        base + ["--max-iters", "10"],
        "--max-iters requires optimization",
    )
    code, stdout, stderr = run_cli(
        base + ["--optimize", "MMFF94", "--max-iters", "0"], capsys
    )
    assert code == 2
    assert "--max-iters must be an integer >= 1" in stderr
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()
    code, stdout, stderr = run_cli(
        base + ["--optimize", "AMBER"], capsys
    )
    assert code == 2
    assert "MMFF94 or UFF" in stderr
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()
    code, stdout, stderr = run_cli(
        base + ["--max-iters", "notanint"], capsys
    )
    assert code == 2
    assert "--max-iters must be an integer >= 1" in stderr
    assert out.read_text(encoding="utf-8") == "SENTINEL"

    spec_cases = [
        (
            {"chemistry": []},
            "must be a JSON object",
        ),
        (
            {"chemistry": None},
            "must be a JSON object",
        ),
        (
            {"chemistry": {"bogus": True}},
            "unknown field",
        ),
        (
            {"chemistry": {"add_hydrogens": "yes"}},
            "add_hydrogens",
        ),
        (
            {"chemistry": {"optimize": 1}},
            "optimize",
        ),
        (
            {"chemistry": {"add_hydrogens": True, "force_field": "AMBER"}},
            "force_field",
        ),
        (
            {"chemistry": {"add_hydrogens": True, "force_field": 5}},
            "force_field",
        ),
        (
            {"chemistry": {"max_iters": 0}},
            "must be an integer >= 1",
        ),
        (
            {
                "chemistry": {
                    "add_hydrogens": True,
                    "optimize": True,
                    "max_iters": 0,
                }
            },
            "must be an integer >= 1",
        ),
        (
            {
                "chemistry": {
                    "add_hydrogens": True,
                    "optimize": True,
                    "max_iters": True,
                }
            },
            "must be an integer >= 1",
        ),
        (
            {"chemistry": {"optimize": True}},
            "requires 'chemistry.add_hydrogens'",
        ),
        (
            {"chemistry": {"add_hydrogens": False, "optimize": True}},
            "requires 'chemistry.add_hydrogens'",
        ),
        (
            {"chemistry": {"max_iters": 10, "optimize": False}},
            "requires 'chemistry.optimize'",
        ),
    ]
    for payload, fragment in spec_cases:
        body = {
            "schema_version": 1,
            "residues": "AK",
            "output": str(out),
            "manifest": str(manifest),
        }
        body.update(payload)
        spec = write_json(workdir / "bad_chem.json", body)
        expect_error(
            ["build", "--spec", str(spec)], fragment
        )


def test_cli_chemistry_rejects_caps_modified_ccd_custom_and_no_partial_write(
    workdir, capsys, require_rdkit
):
    out = workdir / "out.pdb"
    manifest = workdir / "out.json"
    sentinel = "SENTINEL"
    out.write_text(sentinel, encoding="utf-8")

    def expect_error(argv, *substrings):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(code, stdout, stderr, *substrings)
        assert out.read_text(encoding="utf-8") == sentinel
        assert not manifest.exists()

    base = ["build", "-o", str(out), "--manifest", str(manifest), "--add-hydrogens"]
    for cap, cap_name in ((1, "ACE"), (2, "ACE"), (3, "NME")):
        expect_error(
            base + ["-s", "AK", "--cap", str(cap)],
            "chemistry post-processing failed",
            cap_name,
        )
    expect_error(
        base + ["-s", "A,K:fluorination,K"],
        "chemistry post-processing failed",
        "Q1V",
        "standard",
    )
    expect_error(
        base + ["-s", "A,P:hydroxylation,K"],
        "chemistry post-processing failed",
        "standard",
    )
    expect_error(
        base
        + ["-s", "A,ccd:HYP,K"]
        + FIXTURE_ARGS,
        "chemistry post-processing failed",
        "HYP",
    )
    custom_file = write_custom_file(workdir / "custom.json")
    expect_error(
        base
        + [
            "-s",
            "A,custom:MYRES,K",
            "--residue-file",
            str(custom_file),
        ],
        "chemistry post-processing failed",
        "MYR",
    )
    # Alternate stereoisomer product is still non-standard for RDKit.
    stereo = write_json(workdir / "stereo.json", {"1": "alternate"})
    expect_error(
        base
        + [
            "-s",
            "A,K:fluorination,K",
            "--stereoisomers",
            str(stereo),
        ],
        "chemistry post-processing failed",
        "Q1V",
    )

    # Multi-chain spec with one unsupported chain fails atomically.
    spec = workdir / "mixed.json"
    mixed_out = workdir / "mixed.pdb"
    mixed_manifest = workdir / "mixed.manifest.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": ["A", "K:fluorination"]},
            ],
            "chemistry": {"add_hydrogens": True},
            "output": str(mixed_out),
            "manifest": str(mixed_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "chemistry post-processing failed",
        "chain 'B'",
        "Q1V",
    )
    assert not mixed_out.exists()
    assert not mixed_manifest.exists()
    assert out.read_text(encoding="utf-8") == sentinel


def test_cli_chemistry_missing_rdkit_is_clean_error(workdir):
    out = workdir / "missing_rdkit.pdb"
    manifest = workdir / "missing_rdkit.json"
    script = """
import os
import sys

sys.modules["rdkit"] = None
from PeptideConstructor import PCcli

out = sys.argv[1]
manifest = sys.argv[2]
code = PCcli.main(
    [
        "build",
        "-s",
        "AK",
        "-o",
        out,
        "--add-hydrogens",
        "--manifest",
        manifest,
    ]
)
assert code == 1, code
assert not os.path.exists(out), "output must not be written"
assert not os.path.exists(manifest), "manifest must not be written"
print("missing-rdkit-ok")
"""
    completed = subprocess.run(
        [
            sys.executable,
            "-c",
            script,
            str(out),
            str(manifest),
        ],
        cwd=str(REPO_ROOT),
        env=_subprocess_env(),
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "missing-rdkit-ok"
    assert "error: chemistry post-processing failed" in completed.stderr
    assert "RDKit" in completed.stderr
    assert "Traceback" not in completed.stderr
