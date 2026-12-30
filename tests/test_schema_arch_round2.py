"""Round-2 schema tightening, show completeness and architecture checks.

Covers:

* job-spec coordinate/iteration maxima, layout normalization, secondary
  structure shape, chemistry no-op semantics and the JSON integer-token caveat;
* custom-residue heavy-element enum exactness, reserved PDB name exclusions
  and loader agreement;
* manifest schema validation against real CLI manifests (single-chain,
  multi-model, multi-chain with custom/CCD/stereoisomer/rotamer data,
  chemistry no-op/active, validation warnings and open-ended issue codes);
* ``PCcli show`` JSON/text completeness (consistent ``kind``,
  ``rotamer_count``, ``rotamer_source`` and ``rotamer_dihedrals`` for all
  residue kinds);
* shim/residue-spec docstring honesty, setup description, dead
  ``force_ccd`` branch, warning wording and validation doctests.
"""

import ast
import doctest
import itertools
import json
import re
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from PeptideConstructor import (
    PCcli,
    ResidueCatalog,
    chemistry,
    modifications,
    residue_catalog,
    residue_library,
    residue_spec,
    validation,
)
from PeptideConstructor.cli import catalog as catalog_module
from PeptideConstructor.cli import manifest as manifest_module
from PeptideConstructor.cli.spec import load_spec

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
SCHEMA_DIR = REPO_ROOT / "PeptideConstructor" / "schemas"
CCD_FIXTURES = TESTS_DIR / "ccd_fixtures"

CUSTOM_ATOMS = [
    {
        "name": "CB",
        "element": "C",
        "refs": ["N", "C", "CA"],
        "length": 1.53,
        "angle": 111.0,
        "dihedral": 122.0,
    },
    {
        "name": "CG",
        "element": "C",
        "refs": ["N", "CA", "CB"],
        "length": 1.53,
        "angle": 111.0,
        "dihedral": 122.0,
    },
]


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


def _load_schema(name):
    jsonschema = pytest.importorskip("jsonschema")
    document = json.loads(
        (SCHEMA_DIR / name).read_text(encoding="utf-8")
    )
    jsonschema.Draft202012Validator.check_schema(document)
    return jsonschema, document


def _run_cli(argv, capsys):
    try:
        code = PCcli.main(list(argv))
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 1
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def _write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def _custom_doc(entry, key="MYRES"):
    return {
        "schema_version": 1,
        "residues": {key: entry},
    }


def _custom_entry(pdb_name="MYR", **extra):
    entry = {
        "pdb_name": pdb_name,
        "parent": "K",
        "chirality": "L",
        "atoms": CUSTOM_ATOMS,
    }
    entry.update(extra)
    return entry


def _assert_schema_valid(validator, document, label):
    errors = sorted(
        validator.iter_errors(document), key=lambda error: list(error.path)
    )
    assert not errors, (
        label,
        errors[0].message,
        list(errors[0].path),
    )


def _manifest_validator(jsonschema, schema):
    return jsonschema.Draft202012Validator(schema)


# ---------------------------------------------------------------------------
# Schema tightening and documentation
# ---------------------------------------------------------------------------


def test_schema_readme_documents_accuracy_caveats_and_new_constraints():
    readme = (SCHEMA_DIR / "README.md").read_text(encoding="utf-8")
    for phrase in (
        "integer token",
        "1.0",
        "1000000",
        "`Q00`-`Q4Z`",
        "`Q50`-`Q5B`",
        "`R00`-`R4Z`",
        "`R50`-`R5B`",
        "442",
        "rotamer_dihedrals",
        "no-op",
        "open-ended string",
        "test_schema_arch_round2.py",
    ):
        assert phrase in readme, phrase
    assert "non-empty lists and\n  chain-ID uniqueness" not in readme


def test_schema_descriptions_bounded_maxlength_vs_guard_only_patterns():
    def load(name):
        return json.loads(
            (SCHEMA_DIR / name).read_text(encoding="utf-8")
        )

    guard_pattern = "[\\n\\r\\u2028\\u2029]"

    def has_guard(field_schema):
        guard = field_schema.get("not", {})
        if guard.get("pattern") == guard_pattern:
            return True
        return any(
            branch.get("pattern") == guard_pattern
            for branch in guard.get("anyOf", ())
        )

    custom = load("custom_residues.schema.json")
    custom_description = custom["description"]
    assert "newline/CR/U+2028/U+2029 guard" in custom_description
    assert "bounded-width fields also carry `maxLength`" in custom_description
    assert "unbounded strict patterns" in custom_description
    assert "have the guard only with no `maxLength`" in custom_description
    assert (
        "paired with maxLength bounds and a newline/CR/Unicode-line-separator guard"
        not in custom_description
    )
    custom_defs = custom["$defs"]
    custom_id = custom_defs["custom_id"]
    assert has_guard(custom_id)
    assert "maxLength" not in custom_id
    residue_mapping = custom_defs["residue_mapping"]
    assert has_guard(residue_mapping["propertyNames"])
    assert "maxLength" not in residue_mapping["propertyNames"]
    entry_props = custom_defs["custom_residue_entry"]["properties"]
    assert entry_props["key"]["$ref"] == "#/$defs/custom_id"
    for field_name in ("method", "site"):
        assert has_guard(entry_props[field_name])
        assert "maxLength" not in entry_props[field_name]
    assert entry_props["pdb_name"]["maxLength"] == 3
    assert has_guard(entry_props["pdb_name"])
    assert entry_props["parent"]["maxLength"] == 1
    assert has_guard(entry_props["parent"])
    atom_props = custom_defs["atom"]["properties"]
    assert atom_props["name"]["maxLength"] == 4
    assert has_guard(atom_props["name"])
    for bounded in (
        atom_props["refs"]["items"],
        custom_defs["rotamer_dihedral"]["items"],
    ):
        assert bounded["maxLength"] == 4
        assert has_guard(bounded)

    job = load("job_spec.schema.json")
    job_description = job["description"]
    assert "newline/CR/U+2028/U+2029 guard" in job_description
    assert "chain_id` has bounded width 1" in job_description
    assert (
        "rotamer/stereoisomer index-key patterns have the guard only with no `maxLength`"
        in job_description
    )
    assert "paired with maxLength/newline guards" not in job_description
    job_defs = job["$defs"]
    job_chain_id = job_defs["chain"]["properties"]["chain_id"]
    assert job_chain_id["maxLength"] == 1
    assert has_guard(job_chain_id)
    for mapping_name in ("rotamers", "stereoisomers"):
        key_schema = job_defs[mapping_name]["propertyNames"]
        assert has_guard(key_schema)
        assert "maxLength" not in key_schema

    manifest = load("manifest.schema.json")
    manifest_description = manifest["description"]
    assert "newline/CR/U+2028/U+2029 guard" in manifest_description
    assert "chain_id` has bounded width 1" in manifest_description
    assert (
        "mapping-key patterns have the guard only with no `maxLength`"
        in manifest_description
    )
    assert "paired with maxLength/newline guards" not in manifest_description
    manifest_chain_id = manifest["$defs"]["chain_entry"]["properties"][
        "chain_id"
    ]
    assert manifest_chain_id["maxLength"] == 1
    assert has_guard(manifest_chain_id)
    for mapping_name in (
        "rotamers_mapping",
        "stereoisomers_mapping",
    ):
        key_schema = manifest["$defs"][mapping_name]["propertyNames"]
        assert has_guard(key_schema)
        assert "maxLength" not in key_schema

    readme = " ".join(
        (SCHEMA_DIR / "README.md").read_text(encoding="utf-8").split()
    )
    for fragment in (
        "(`chain_id` 1, `pdb_name` 3, `parent` 1, "
        "atom/ref/rotamer-dihedral atom names 4)",
        "residue-ID keys, `key`, `method`, `site`, atom names, `refs` items "
        "and `rotamer_dihedrals` atom names carry the newline/line-separator "
        "guard, and atom/ref/rotamer-dihedral atom names have `maxLength` 4",
        "chain entry `chain_id` has `maxLength` 1 plus the newline guard, "
        "and rotamers/stereoisomers mapping keys carry the newline guard",
    ):
        assert fragment in readme, fragment


def test_job_spec_coordinate_iteration_maxima_and_chemistry_semantics(
    workdir,
):
    jsonschema, schema = _load_schema("job_spec.schema.json")
    validator = jsonschema.Draft202012Validator(schema)
    base_job = {
        "schema_version": 1,
        "residues": "AK",
        "output": "out.pdb",
    }

    valid_documents = [
        {**base_job, "spacing": 0},
        {**base_job, "spacing": 1000000},
        {**base_job, "spacing": 1000000.0},
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "offset": [-1000000, 0, 1000000],
                }
            ],
        },
        {**base_job, "layout": "  X\t"},
        {**base_job, "layout": "\nOrIgIn "},
        {**base_job, "chemistry": {}},
        {**base_job, "chemistry": {"add_hydrogens": False}},
        {
            **base_job,
            "chemistry": {
                "add_hydrogens": True,
                "optimize": True,
                "max_iters": 1000000,
            },
        },
    ]
    for document in valid_documents:
        assert validator.is_valid(document), document

    invalid_documents = [
        {**base_job, "spacing": -0.001},
        {**base_job, "spacing": 1000000.1},
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "offset": [1000001, 0, 0],
                }
            ],
        },
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "offset": [0, -1000001, 0],
                }
            ],
        },
        {
            **base_job,
            "chemistry": {
                "add_hydrogens": True,
                "optimize": True,
                "max_iters": 1000001,
            },
        },
        {**base_job, "chemistry": {"max_iters": 10}},
        {
            **base_job,
            "chemistry": {"optimize": True, "add_hydrogens": False},
        },
    ]
    for document in invalid_documents:
        assert not validator.is_valid(document), document

    # JSON Schema treats 1.0 as an integer; the strict loader requires the
    # integer token and rejects the schema-valid document.
    float_version = {
        "schema_version": 1.0,
        "residues": "AK",
        "output": "out.pdb",
    }
    assert validator.is_valid(float_version)
    spec_path = _write_json(workdir / "float_version.json", float_version)
    with pytest.raises(PCcli.CLIError, match="schema_version"):
        load_spec(str(spec_path))

    # The loader normalizes layout spelling while the schema accepts it.
    layout_spec = {
        "schema_version": 1,
        "residues": "A",
        "layout": "  OrIgIn\t",
        "output": str(workdir / "layout.pdb"),
    }
    assert validator.is_valid(layout_spec)
    layout_path = _write_json(workdir / "layout.json", layout_spec)
    loaded = load_spec(str(layout_path))
    assert loaded["layout"] == "origin"


def test_custom_schema_element_enum_matches_loader_and_rejects_unknown(
    workdir,
):
    jsonschema, schema = _load_schema("custom_residues.schema.json")
    validator = jsonschema.Draft202012Validator(schema)
    element_schema = schema["$defs"]["atom"]["properties"]["element"]
    assert element_schema["type"] == "string"
    assert "enum" in element_schema
    enum_values = set(element_schema["enum"])
    heavy_symbols = residue_catalog._ELEMENT_SYMBOLS - {"H"}
    expected = {
        "".join(chars)
        for symbol in heavy_symbols
        for chars in itertools.product(
            *[(char.lower(), char.upper()) for char in symbol]
        )
    }
    assert enum_values == expected
    assert len(enum_values) == 442

    def element_document(element):
        entry = _custom_entry(
            atoms=[
                {
                    "name": "CB",
                    "element": element,
                    "refs": ["N", "C", "CA"],
                    "length": 1.53,
                    "angle": 111.0,
                    "dihedral": 122.0,
                }
            ]
        )
        return _custom_doc(entry)

    for element in ("C", "c", "Cl", "cl", "CL", "cL", "Og", "og", "U"):
        assert validator.is_valid(element_document(element)), element
    for element in (
        "H",
        "h",
        "D",
        "d",
        "T",
        "t",
        "Hh",
        "Qq",
        "Xx",
        "Zz",
        "Carbon",
        "C1",
        "",
    ):
        assert not validator.is_valid(element_document(element)), element

    # Loader agreement for representative lowercase/uppercase forms.
    for raw_element, canonical in (("cl", "CL"), ("og", "OG"), ("c", "C")):
        path = _write_json(
            workdir / "element_{}.json".format(raw_element),
            element_document(raw_element),
        )
        catalog = ResidueCatalog.from_files([str(path)])
        spec = catalog.get_residue_spec("custom:MYRES")
        assert spec.atoms[0].element == canonical
    for bad_element in ("Hh", "Qq", "Xx", "H"):
        path = _write_json(
            workdir / "bad_element_{}.json".format(bad_element),
            element_document(bad_element),
        )
        with pytest.raises(ValueError, match="element"):
            ResidueCatalog.from_files([str(path)])


def test_custom_schema_pdb_name_excludes_exact_reserved_set(workdir):
    jsonschema, schema = _load_schema("custom_residues.schema.json")
    validator = jsonschema.Draft202012Validator(schema)
    pdb_schema = schema["$defs"]["custom_residue_entry"]["properties"][
        "pdb_name"
    ]
    pdb_validator = jsonschema.Draft202012Validator(pdb_schema)

    builtin_products = {
        entry["pdb_name"]
        for entry in residue_library.list_library_products()
        if entry.get("equivalent_to") is None
    }
    expected_products = {
        prefix + middle + last
        for prefix in "QR"
        for middle in "01234"
        for last in "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    } | {
        prefix + "5" + last
        for prefix in "QR"
        for last in "0123456789AB"
    }
    assert builtin_products == expected_products
    assert len(builtin_products) == 384
    # Use the canonical shared tables for the standard 20 + caps.
    from PeptideConstructor.constants import (
        CAP_RESIDUE_SET,
        STANDARD_PDB_NAMES,
    )

    reserved = set(STANDARD_PDB_NAMES) | set(CAP_RESIDUE_SET) | builtin_products
    assert len(reserved) == 406
    for name in sorted(reserved):
        assert not pdb_validator.is_valid(name), name

    for name in ("Q5C", "R5C", "Q5Z", "R5Z", "Q6A", "MYR", "X01", "ZZZ", "9ZZ"):
        assert pdb_validator.is_valid(name), name

    # Schema and loader reject representative reserved names.
    for reserved_name in ("ALA", "ACE", "NME", "Q00", "Q5B", "R5B"):
        document = _custom_doc(_custom_entry(pdb_name=reserved_name))
        assert not validator.is_valid(document), reserved_name
        path = _write_json(
            workdir / "reserved_{}.json".format(reserved_name), document
        )
        with pytest.raises(ValueError, match="collides"):
            ResidueCatalog.from_files([str(path)])

    # Non-reserved lookalike and ordinary names are accepted by both.
    valid_entries = {
        "ONE": _custom_entry(pdb_name="Q5C"),
        "TWO": _custom_entry(pdb_name="R5C"),
        "THREE": _custom_entry(pdb_name="MYR"),
        "FOUR": _custom_entry(pdb_name="X01"),
    }
    valid_doc = {"schema_version": 1, "residues": valid_entries}
    assert validator.is_valid(valid_doc)
    valid_path = _write_json(workdir / "custom_valid.json", valid_doc)
    loaded = ResidueCatalog.from_files([str(valid_path)])
    for key in ("custom:ONE", "custom:TWO", "custom:THREE", "custom:FOUR"):
        assert loaded.is_custom_key(key)

    # Reserved backbone atom names and ref uniqueness remain schema-enforced.
    reserved_atom = _custom_doc(
        _custom_entry(
            atoms=[
                {
                    "name": "N",
                    "element": "C",
                    "refs": ["N", "C", "CA"],
                    "length": 1.53,
                    "angle": 111.0,
                    "dihedral": 122.0,
                }
            ]
        )
    )
    assert not validator.is_valid(reserved_atom)


# ---------------------------------------------------------------------------
# Real manifest validation
# ---------------------------------------------------------------------------


def test_real_cli_manifests_validate_against_manifest_schema(workdir, capsys):
    jsonschema, manifest_schema = _load_schema("manifest.schema.json")
    _, job_schema = _load_schema("job_spec.schema.json")
    manifest_validator = _manifest_validator(jsonschema, manifest_schema)
    job_validator = jsonschema.Draft202012Validator(job_schema)

    def validate_manifest(path, label):
        data = json.loads(path.read_text(encoding="utf-8"))
        _assert_schema_valid(manifest_validator, data, label)
        return data

    # Single-chain manifest.
    single_manifest = workdir / "single.manifest.json"
    code, stdout, stderr = _run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(workdir / "single.pdb"),
            "--manifest",
            str(single_manifest),
        ],
        capsys,
    )
    assert code == 0, (stdout, stderr)
    single = validate_manifest(single_manifest, "single")
    assert single["layout"] == "x"
    assert single["chemistry"] is None

    # Single-chain multi-model spec with whitespace/case layout input.
    models_spec = {
        "schema_version": 1,
        "residues": "AK",
        "secondary_structure": "a",
        "cap": 1,
        "models": 2,
        "spacing": 4.0,
        "layout": "  OrIgIn\t",
        "output": str(workdir / "models.pdb"),
        "manifest": str(workdir / "models.manifest.json"),
    }
    assert job_validator.is_valid(models_spec)
    models_spec_path = _write_json(workdir / "models.spec.json", models_spec)
    code, stdout, stderr = _run_cli(
        ["build", "--spec", str(models_spec_path)], capsys
    )
    assert code == 0, (stdout, stderr)
    models_data = validate_manifest(
        workdir / "models.manifest.json", "models"
    )
    assert models_data["layout"] == "origin"
    assert models_data["models"] == 2
    assert len(models_data["chains"]) == 1

    # Multi-chain multi-model build with custom, CCD, stereoisomer, rotamers,
    # offsets and mmCIF output.
    custom_path = _write_json(
        workdir / "custom.json",
        _custom_doc(_custom_entry()),
    )
    multi_spec = {
        "schema_version": 1,
        "chains": [
            {
                "chain_id": "A",
                "residues": "A,custom:MYRES,K",
                "cap": 1,
                "secondary_structure": "a",
                "rotamers": {"2": [60.0, 180.0, -60.0, 120.0]},
                "offset": [1.0, 2.0, 3.0],
            },
            {
                "chain_id": "B",
                "residues": ["G", "P:hydroxylation", "ccd:SEP"],
                "secondary_structure": ["l", "a", [60.0, 120.0]],
                "stereoisomers": {"1": "alternate"},
            },
        ],
        "models": 2,
        "spacing": 5.0,
        "layout": "origin",
        "ccd_cache": str(CCD_FIXTURES),
        "ccd_offline": True,
        "residue_files": [str(custom_path)],
        "output": str(workdir / "multi.cif"),
        "manifest": str(workdir / "multi.manifest.json"),
        "format": "mmcif",
        "validate": True,
    }
    assert job_validator.is_valid(multi_spec)
    multi_spec_path = _write_json(workdir / "multi.spec.json", multi_spec)
    code, stdout, stderr = _run_cli(
        ["build", "--spec", str(multi_spec_path)], capsys
    )
    assert code == 0, (stdout, stderr)
    multi = validate_manifest(workdir / "multi.manifest.json", "multi")
    kinds = {
        entry["kind"]
        for chain in multi["chains"]
        for entry in chain["residues"]
    }
    assert {"standard", "library", "custom", "ccd"} <= kinds
    assert multi["chains"][0]["offset"] == [1.0, 2.0, 3.0]
    assert multi["catalog"]["ccd"]["resolved_count"] >= 1
    assert multi["catalog"]["custom_count"] == 1
    stereo_entries = [
        entry
        for chain in multi["chains"]
        for entry in chain["residues"]
        if entry.get("stereoisomer") == "alternate"
    ]
    assert stereo_entries

    # Validation warnings via a real inter-chain clash manifest.
    clash_spec = {
        "schema_version": 1,
        "chains": [
            {"chain_id": "A", "residues": "A"},
            {"chain_id": "B", "residues": "A"},
        ],
        "spacing": 0.0,
        "output": str(workdir / "clash.pdb"),
        "manifest": str(workdir / "clash.manifest.json"),
    }
    assert job_validator.is_valid(clash_spec)
    clash_spec_path = _write_json(workdir / "clash.spec.json", clash_spec)
    code, stdout, stderr = _run_cli(
        ["build", "--spec", str(clash_spec_path)], capsys
    )
    assert code == 0, (stdout, stderr)
    assert "warning" in stderr.lower()
    clash = validate_manifest(workdir / "clash.manifest.json", "clash")
    assert clash["validation"]["warnings"] > 0
    assert clash["validation"]["interchain_clashes"]
    assert all(
        issue["code"] == "clash"
        for issue in clash["validation"]["interchain_clashes"]
    )


def test_chemistry_noop_and_active_manifests_validate(workdir, capsys):
    jsonschema, manifest_schema = _load_schema("manifest.schema.json")
    _, job_schema = _load_schema("job_spec.schema.json")
    manifest_validator = _manifest_validator(jsonschema, manifest_schema)
    job_validator = jsonschema.Draft202012Validator(job_schema)

    for label, chemistry_options in (
        ("noop_empty", {}),
        ("noop_false", {"add_hydrogens": False}),
    ):
        spec = {
            "schema_version": 1,
            "residues": "A",
            "output": str(workdir / (label + ".pdb")),
            "manifest": str(workdir / (label + ".manifest.json")),
            "chemistry": chemistry_options,
        }
        assert job_validator.is_valid(spec)
        spec_path = _write_json(workdir / (label + ".spec.json"), spec)
        code, stdout, stderr = _run_cli(
            ["build", "--spec", str(spec_path)], capsys
        )
        assert code == 0, (label, stdout, stderr)
        manifest = json.loads(
            (workdir / (label + ".manifest.json")).read_text(
                encoding="utf-8"
            )
        )
        _assert_schema_valid(manifest_validator, manifest, label)
        assert manifest["chemistry"] is None

    if not chemistry.rdkit_available():
        pytest.skip("RDKit not available for active chemistry manifest test")
    active_spec = {
        "schema_version": 1,
        "residues": "A",
        "output": str(workdir / "chem.pdb"),
        "manifest": str(workdir / "chem.manifest.json"),
        "chemistry": {
            "add_hydrogens": True,
            "optimize": True,
            "max_iters": 1,
        },
    }
    assert job_validator.is_valid(active_spec)
    active_path = _write_json(workdir / "chem.spec.json", active_spec)
    code, stdout, stderr = _run_cli(
        ["build", "--spec", str(active_path)], capsys
    )
    assert code == 0, (stdout, stderr)
    active_manifest = json.loads(
        (workdir / "chem.manifest.json").read_text(encoding="utf-8")
    )
    _assert_schema_valid(manifest_validator, active_manifest, "chemistry")
    payload = active_manifest["chemistry"]
    assert payload["backend"] == "rdkit"
    assert payload["add_hydrogens"] is True
    assert payload["optimize"] is True
    assert payload["max_iters"] == 1
    assert payload["reports"]
    assert payload["reports"][0]["backend"] == "rdkit"


def test_manifest_schema_accepts_validation_errors_and_new_issue_codes():
    jsonschema, schema = _load_schema("manifest.schema.json")
    payload_schema = {
        "$schema": schema["$schema"],
        "$defs": schema["$defs"],
        "$ref": "#/$defs/validation_payload",
    }
    validator = jsonschema.Draft202012Validator(payload_schema)
    report = validation.ValidationReport(
        issues=[
            validation.ValidationIssue(
                "warning", "clash", 1, "clash", 1.5, 1.8
            ),
            validation.ValidationIssue(
                "error", "new_round2_issue_code", 2, "new issue"
            ),
            validation.ValidationIssue(
                "error", "bond_length", 3, "bad length", 2.0, 1.5
            ),
            validation.ValidationIssue(
                "error", "nonfinite_coordinate", None, "nan"
            ),
        ]
    )
    documents = [
        manifest_module.validation_payload(report),
        manifest_module.validation_payload(None),
        manifest_module.single_model_validation_payload(
            [(0, report), (1, validation.ValidationReport())]
        ),
        manifest_module.multi_validation_payload(
            [("A", report), ("B", None)]
        ),
        manifest_module.multi_model_validation_payload(
            ["A", "B"],
            [0, 1],
            {
                "A": {0: report, 1: validation.ValidationReport()},
                "B": {0: validation.ValidationReport(), 1: report},
            },
            interchain_reports=[
                (0, validation.ValidationReport(report.issues[:1])),
                (1, validation.ValidationReport()),
            ],
        ),
    ]
    for document in documents:
        _assert_schema_valid(validator, document, "validation payload")


# ---------------------------------------------------------------------------
# PCcli show completeness
# ---------------------------------------------------------------------------


def test_show_spec_payloads_include_kind_rotamer_count_and_dihedrals(
    workdir, capsys
):
    expected_spec_keys = {
        "key",
        "source",
        "kind",
        "pdb_name",
        "parent",
        "chirality",
        "method",
        "site",
        "atoms",
        "rotamer_count",
        "rotamer_source",
        "rotamer_dihedrals",
        "provenance",
        "equivalent_to",
    }

    code, stdout, stderr = _run_cli(
        ["show", "S:phosphorylation", "--json"], capsys
    )
    assert code == 0 and stderr == ""
    library = json.loads(stdout)
    assert set(library) == expected_spec_keys
    assert library["source"] == "builtin"
    assert library["kind"] == "library"
    assert library["rotamer_count"] == 1
    assert library["rotamer_source"] == "parent"
    assert library["rotamer_dihedrals"] == []
    json.dumps(library, allow_nan=False)

    code, stdout, stderr = _run_cli(
        ["show", "S:phosphorylation"], capsys
    )
    assert code == 0 and stderr == ""
    assert "Type       : library" in stdout
    assert "Source     : builtin" in stdout
    assert "Rotamers   : 1 (parent)" in stdout.splitlines()

    custom_path = _write_json(
        workdir / "custom_show.json",
        _custom_doc(
            _custom_entry(rotamer_dihedrals=[["N", "CA", "CB", "CG"]])
        ),
    )
    code, stdout, stderr = _run_cli(
        [
            "show",
            "custom:MYRES",
            "--residue-file",
            str(custom_path),
            "--json",
        ],
        capsys,
    )
    assert code == 0 and stderr == ""
    custom = json.loads(stdout)
    assert set(custom) == expected_spec_keys
    assert custom["source"] == "custom"
    assert custom["kind"] == "custom"
    assert custom["rotamer_count"] == 1
    assert custom["rotamer_source"] == "explicit"
    assert custom["rotamer_dihedrals"] == [["N", "CA", "CB", "CG"]]
    json.dumps(custom, allow_nan=False)

    code, stdout, stderr = _run_cli(
        ["show", "custom:MYRES", "--residue-file", str(custom_path)],
        capsys,
    )
    assert code == 0 and stderr == ""
    lines = stdout.splitlines()
    assert "Type       : custom" in lines
    assert "Rotamers   : 1 (explicit)" in lines
    assert "  - N, CA, CB, CG" in lines

    code, stdout, stderr = _run_cli(
        [
            "show",
            "ccd:SEP",
            "--json",
            "--ccd-cache",
            str(CCD_FIXTURES),
            "--ccd-offline",
        ],
        capsys,
    )
    assert code == 0 and stderr == ""
    ccd = json.loads(stdout)
    assert set(ccd) == expected_spec_keys
    assert ccd["source"] == "ccd"
    assert ccd["kind"] == "ccd"
    assert ccd["rotamer_count"] == 3
    assert ccd["rotamer_source"] == "explicit"
    assert ccd["rotamer_dihedrals"] == [
        ["N", "CA", "CB", "OG"],
        ["CA", "CB", "OG", "P"],
        ["CB", "OG", "P", "O1P"],
    ]
    assert all(
        isinstance(dihedral, list) and len(dihedral) == 4
        for dihedral in ccd["rotamer_dihedrals"]
    )
    json.dumps(ccd, allow_nan=False)

    code, stdout, stderr = _run_cli(
        ["show", "ccd:SEP", "--ccd-cache", str(CCD_FIXTURES), "--ccd-offline"],
        capsys,
    )
    assert code == 0 and stderr == ""
    lines = stdout.splitlines()
    assert "Type       : ccd" in lines
    assert "Rotamers   : 3 (explicit)" in lines
    assert "  - N, CA, CB, OG" in lines

    code, stdout, stderr = _run_cli(["show", "A", "--json"], capsys)
    assert code == 0
    assert json.loads(stdout) == {
        "key": "A",
        "kind": "standard",
        "pdb_name": "ALA",
        "chirality": "L",
        "rotamer_count": 0,
        "rotamer_source": "none",
        "rotamer_dihedrals": [],
    }
    code, stdout, stderr = _run_cli(
        ["show", "N:deamidation", "--json"], capsys
    )
    assert code == 0
    alias = json.loads(stdout)
    assert alias["kind"] == "alias"
    assert alias["rotamer_count"] == 2
    assert alias["rotamer_source"] == "standard"
    assert alias["rotamer_dihedrals"] == []


# ---------------------------------------------------------------------------
# Docstrings, setup metadata, dead branch, warning wording and doctests
# ---------------------------------------------------------------------------


def test_pccli_and_residue_spec_docstrings_are_accurate():
    import PeptideConstructor

    pccli_doc = PCcli.__doc__ or ""
    assert "cli.compat" in pccli_doc
    assert "live monkeypatch hooks" in pccli_doc
    normalized_doc = " ".join(pccli_doc.split())
    assert "not guaranteed to intercept internal" in normalized_doc
    assert "keep working unchanged" not in normalized_doc

    seam_names = set()
    for path in sorted((REPO_ROOT / "PeptideConstructor" / "cli").glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr in ("call_legacy", "resolve_legacy")
                and node.args
                and isinstance(node.args[0], ast.Constant)
                and isinstance(node.args[0].value, str)
            ):
                seam_names.add(node.args[0].value)
    assert seam_names
    documented = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", pccli_doc))
    assert seam_names <= documented

    spec_doc = residue_spec.__doc__ or ""
    assert "Frozen descriptor dataclasses" in spec_doc
    assert "Immutable descriptors" not in spec_doc
    assert "read-only" in spec_doc
    residue_spec_doc = residue_spec.ResidueSpec.__doc__ or ""
    assert "frozen dataclass" in residue_spec_doc
    assert "read-only" in residue_spec_doc
    assert "provenance" in residue_spec_doc
    assert "schemas/" in (PeptideConstructor.__doc__ or "")


def test_catalog_for_command_force_ccd_is_deprecated_noop(monkeypatch):
    calls = []

    def fake_load_catalog(*args, **kwargs):
        calls.append((args, kwargs))
        return SimpleNamespace(tag="catalog")

    monkeypatch.setattr(PCcli, "_load_catalog", fake_load_catalog)

    args = SimpleNamespace()
    assert (
        catalog_module.catalog_for_command(args, ["custom.json"], force_ccd=True)
    ).tag == "catalog"
    assert (
        catalog_module.catalog_for_command(
            args, ["custom.json"], force_ccd=False
        )
    ).tag == "catalog"
    assert calls == [
        ((["custom.json"],), {}),
        ((["custom.json"],), {}),
    ]

    calls.clear()
    flagged_args = SimpleNamespace(
        ccd_cache="some-cache", ccd_offline=True
    )
    catalog_module.catalog_for_command(
        flagged_args, ["custom.json"], force_ccd=False
    )
    assert calls == [
        (
            (["custom.json"],),
            {"ccd_cache": "some-cache", "ccd_offline": True},
        )
    ]


def test_warn_proline_wording_uses_preset_name(capsys):
    modifications.warn_proline("P", ["a"], None)
    captured = capsys.readouterr()
    output = captured.err
    assert captured.out == ""
    assert "Applying helix preset 'a' to Proline or D-Proline" in output
    assert "Appling" not in output
    assert "Alpha Helix" not in output
    assert output.startswith("\n=== Warning : ")
    assert output.endswith(" ===\n\n")

    modifications.warn_proline(["p"], ["la"], None)
    captured_la = capsys.readouterr()
    assert captured_la.out == ""
    output_la = captured_la.err
    assert "Applying helix preset 'la' to Proline or D-Proline" in output_la

    modifications.warn_proline("P", ["b"], None)
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err == ""
    modifications.warn_proline("A", ["a"], None)
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err == ""


def test_setup_description_mentions_pdb_and_mmcif():
    source = (REPO_ROOT / "setup.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    setup_calls = [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "setup"
    ]
    assert len(setup_calls) == 1
    keywords = {
        keyword.arg: keyword.value
        for keyword in setup_calls[0].keywords
        if keyword.arg is not None
    }
    assert (
        ast.literal_eval(keywords["description"])
        == "Create (DL-) peptide PDB/mmCIF files with specified secondary structures"
    )


def test_validation_docstring_examples_are_executable():
    result = doctest.testmod(validation, verbose=False)
    assert result.failed == 0
    assert result.attempted >= 3
