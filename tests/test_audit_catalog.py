"""Regression tests for the adversarial audit fixes in ResidueCatalog.

Temporary files are created inside a temporary directory under ``tests/``
and cleaned up automatically.
"""

import copy
import hashlib
import json
import os
import tempfile
from pathlib import Path

import pytest

from PeptideConstructor import (
    ResidueCatalog,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor import residue_catalog as residue_catalog_module
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec

TESTS_DIR = Path(__file__).resolve().parent
BUILTIN_DATA_PATH = (
    Path(__file__).resolve().parent.parent
    / "PeptideConstructor"
    / "data"
    / "residue_library.json"
)


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=TESTS_DIR) as directory:
        yield Path(directory)


def atom_spec(
    name="CB",
    element="C",
    refs=("N", "C", "CA"),
    length=1.52,
    angle=109.5,
    dihedral=122.5,
):
    return AtomSpec(
        name=name,
        element=element,
        refs=refs,
        length=length,
        angle=angle,
        dihedral=dihedral,
    )


def valid_spec(**overrides):
    values = {
        "key": "custom:MYRES",
        "pdb_name": "MYR",
        "parent": "A",
        "chirality": "L",
        "method": "custom",
        "site": "CB",
        "atoms": (atom_spec(),),
        "provenance": {"mode": "user", "notes": "inline"},
        "equivalent_to": None,
    }
    values.update(overrides)
    return ResidueSpec(**values)


def expect_programmatic_error(spec, *substrings, key=None):
    if key is None:
        key = spec.key
    if isinstance(key, str) and not key.startswith("custom:"):
        key = "custom:" + key
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog(custom_specs={key: spec})
    message = str(excinfo.value)
    for text in substrings:
        assert text in message, "expected {!r} in {!r}".format(text, message)
    return message


def atom_dict(
    name="C1",
    element="C",
    refs=("N", "CA", "C"),
    length=1.5,
    angle=110.0,
    dihedral=180.0,
):
    return {
        "name": name,
        "element": element,
        "refs": list(refs),
        "length": length,
        "angle": angle,
        "dihedral": dihedral,
    }


def file_entry(
    pdb_name="MYR",
    parent="A",
    chirality="L",
    atoms=None,
    **overrides,
):
    entry = {
        "pdb_name": pdb_name,
        "parent": parent,
        "chirality": chirality,
        "atoms": [atom_dict()] if atoms is None else atoms,
    }
    entry.update(overrides)
    return entry


def custom_document(entries=None, section="residues"):
    if entries is None:
        entries = {"MYRES": file_entry()}
    return {"schema_version": 1, section: entries}


def write_custom(temp_dir, payload, name="custom.json"):
    path = temp_dir / name
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def expect_file_error(temp_dir, payload, *substrings, name="invalid.json"):
    path = write_custom(temp_dir, payload, name=name)
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([path])
    message = str(excinfo.value)
    assert str(path) in message
    for text in substrings:
        assert text in message, "expected {!r} in {!r}".format(text, message)
    return message


def expect_raw_file_error(temp_dir, text, *substrings, name="raw.json"):
    path = temp_dir / name
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([path])
    message = str(excinfo.value)
    assert str(path) in message
    for text in substrings:
        assert text in message, "expected {!r} in {!r}".format(text, message)
    return message


# ---------------------------------------------------------------------------
# Issue 1: programmatic ResidueSpec validation
# ---------------------------------------------------------------------------


def test_constructor_custom_paths_rejected_and_valid_spec_accepted():
    with pytest.raises(ValueError, match="from_files"):
        ResidueCatalog(custom_paths=["custom.json"])
    spec = valid_spec()
    catalog = ResidueCatalog(custom_specs={"custom:MYRES": spec})
    assert catalog.get_residue_spec("custom:MYRES") is spec
    assert catalog.catalog_info()["custom_files"] == []
    with pytest.raises(ValueError, match="from_files"):
        ResidueCatalog(
            custom_specs={"custom:MYRES": spec}, custom_paths=["x.json"]
        )
    normalized = valid_spec(
        method=None,
        site=None,
        atoms=(atom_spec(element="cl"),),
    )
    normalized_catalog = ResidueCatalog(
        custom_specs={"custom:MYRES": normalized}
    )
    stored = normalized_catalog.get_residue_spec("custom:MYRES")
    assert stored.method == "custom"
    assert stored.site == ""
    assert stored.atoms[0].element == "CL"
    assert stored.atoms[0].name == "CB"


def test_programmatic_core_field_validation():
    expect_programmatic_error(valid_spec(parent="Z"), "parent", "Z")
    expect_programmatic_error(valid_spec(parent="ACE"), "parent")
    expect_programmatic_error(
        valid_spec(parent="A", chirality="D"),
        "chirality",
        "does not match parent",
    )
    expect_programmatic_error(
        valid_spec(parent="a", chirality="L"),
        "chirality",
        "does not match parent",
    )
    expect_programmatic_error(
        valid_spec(chirality="X"), "chirality"
    )
    expect_programmatic_error(
        valid_spec(equivalent_to="A"),
        "equivalent_to",
        "aliases",
    )
    expect_programmatic_error(
        valid_spec(equivalent_to=""), "equivalent_to", "aliases"
    )
    for bad_pdb in ("myr", "MY", "M-R", ""):
        expect_programmatic_error(
            valid_spec(pdb_name=bad_pdb), "invalid pdb_name"
        )
    expect_programmatic_error(
        valid_spec(pdb_name="ALA"),
        "pdb_name",
        "standard residue or cap",
        "ALA",
    )
    expect_programmatic_error(
        valid_spec(pdb_name="ACE"), "pdb_name", "standard residue or cap", "ACE"
    )
    builtin_pdb = residue_library.pdb_name_for_key("S:phosphorylation")
    expect_programmatic_error(
        valid_spec(pdb_name=builtin_pdb),
        "built-in library product",
        builtin_pdb,
    )
    first = valid_spec(key="custom:FIRST", pdb_name="MYR")
    second = valid_spec(key="custom:SECOND", pdb_name="MYR")
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog(
            custom_specs={
                "custom:FIRST": first,
                "custom:SECOND": second,
            }
        )
    message = str(excinfo.value)
    assert "share pdb_name" in message
    assert "collides" in message


def test_programmatic_atom_ref_element_geometry_validation():
    expect_programmatic_error(
        valid_spec(
            atoms=(
                atom_spec(),
                atom_spec(name="CB", refs=("N", "CA", "C")),
            )
        ),
        "duplicate atom name",
        "atom index 1",
        "CB",
    )
    for reserved in ("N", "CA", "C", "O"):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(name=reserved),)),
            "reserved backbone",
            reserved,
        )
    expect_programmatic_error(
        valid_spec(atoms=(atom_spec(name="OXT"),)),
        "OXT",
        "reserved",
        "terminal carbonyl oxygen",
        "atom index 0",
    )
    for bad_name in ("cb", "1C", "ABCDE", "", "C-1"):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(name=bad_name),)),
            "atom name",
            "atom index 0",
        )
    expect_programmatic_error(
        valid_spec(atoms=({"name": "CB"},)),
        "AtomSpec",
        "atom index 0",
    )
    for bad_refs in (("N", "CA"), ("N", "CA", 1), ("N", "CA", "CA")):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(refs=bad_refs),)),
            "refs",
        )
    expect_programmatic_error(
        valid_spec(atoms=(atom_spec(refs=("N", "CA", "ZZ")),)),
        "unplaced",
        "ZZ",
        "atom index 0",
        "CB",
        "programmatic ResidueSpec",
    )
    # Programmatic specs do not perform delta expansion.
    expect_programmatic_error(
        valid_spec(
            parent="K",
            atoms=(
                atom_spec(
                    name="C1", refs=("CD", "CE", "NZ")
                ),
            ),
        ),
        "unplaced",
        "CD",
        "programmatic ResidueSpec",
        "delta expansion is only supported for custom JSON files",
    )
    expect_programmatic_error(
        valid_spec(
            parent="g",
            chirality="D",
            atoms=(
                atom_spec(
                    name="C1", refs=("CD", "CE", "NZ")
                ),
            ),
        ),
        "unplaced",
        "parent 'g'",
        "complete atom list",
    )
    # Self-contained atoms for parent g (including empty) are complete mode.
    g_catalog = ResidueCatalog(
        custom_specs={
            "custom:GMY": valid_spec(
                key="custom:GMY",
                pdb_name="GMY",
                parent="g",
                chirality="D",
                atoms=(atom_spec(name="C1", refs=("N", "CA", "C")),),
            ),
            "custom:GBARE": valid_spec(
                key="custom:GBARE",
                pdb_name="GBR",
                parent="g",
                chirality="D",
                atoms=(),
            ),
        }
    )
    assert g_catalog.is_custom_key("custom:GMY")
    assert g_catalog.is_custom_key("custom:GBARE")

    for bad_element in ("Xx", "Qq", "Zz", "Carbon", "C1", "", 6):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(element=bad_element),)),
            "element",
        )
    for bad_isotope, name in (
        ("H", "hydrogen"),
        ("h", "hydrogen"),
        ("D", "deuterium"),
        ("d", "deuterium"),
        ("T", "tritium"),
        ("t", "tritium"),
        ("1H", "hydrogen"),
        ("2H", "deuterium"),
        ("3H", "tritium"),
    ):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(element=bad_isotope),)),
            "element",
            "heavy-atom",
            name,
            "rejected",
        )
    for bad_length in (True, "1.5", None, float("nan"), float("inf"), 0.4, 3.6):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(length=bad_length),)),
            "length",
        )
    for bad_angle in (True, "110", float("-inf"), 29.9, 180.1):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(angle=bad_angle),)),
            "angle",
        )
    for bad_dihedral in (True, None, float("nan"), -360.1, 360.1):
        expect_programmatic_error(
            valid_spec(atoms=(atom_spec(dihedral=bad_dihedral),)),
            "dihedral",
        )


def test_programmatic_method_site_and_provenance_validation():
    for bad_method in ("", "bad method", "bad\nmethod", "a,b", "a(b)", "café", 1):
        expect_programmatic_error(
            valid_spec(method=bad_method), "method"
        )
    for bad_site in ("bad site", "a\nb", "a,b", "a(b)", "café", 1):
        expect_programmatic_error(valid_spec(site=bad_site), "site")
    for bad_method, bad_site in (
        ("my_method.v1+2-3", "S_1.2+3-4"),
        ("custom", ""),
    ):
        catalog = ResidueCatalog(
            custom_specs={
                "custom:MYRES": valid_spec(
                    method=bad_method, site=bad_site
                )
            }
        )
        spec = catalog.get_residue_spec("custom:MYRES")
        assert spec.method == bad_method
        assert spec.site == bad_site

    cyclic = {}
    cyclic["self"] = cyclic
    invalid_provenance_cases = [
        ("text", "provenance"),
        ([], "provenance"),
        ({1: "x"}, "string key"),
        ({"x": {1, 2}}, "set"),
        ({"x": (1, 2)}, "tuple"),
        ({"x": object()}, "object"),
        ({"x": float("nan")}, "non-finite"),
        ({"x": float("inf")}, "non-finite"),
        ({"x": [1, float("-inf")]}, "non-finite"),
        ({"a": {"b": {2: 3}}}, "string key"),
        (cyclic, "cyclic"),
    ]
    for provenance, expected in invalid_provenance_cases:
        expect_programmatic_error(
            valid_spec(provenance=provenance),
            "provenance",
            expected,
        )

    safe_provenance = {
        "mode": "user",
        "flag": True,
        "count": 3,
        "score": 1.25,
        "empty": None,
        "nested": {"list": ["a", 1, False, None]},
    }
    catalog = ResidueCatalog(
        custom_specs={
            "custom:MYRES": valid_spec(provenance=copy.deepcopy(safe_provenance))
        }
    )
    metadata = catalog.list_modified_residues()
    custom_meta = metadata[-1]
    assert custom_meta["source"] == "custom"
    assert custom_meta["provenance"] == safe_provenance
    json.dumps(custom_meta, allow_nan=False)
    json.dumps(catalog.catalog_info(), allow_nan=False)


def test_file_method_and_site_restricted_to_safe_tokens(temp_dir):
    bad_methods = (
        "",
        "bad method",
        "bad\nmethod",
        "bad\n",
        "bad\r\nmethod",
        "bad\\method",
        "bad,method",
        "bad(method)",
        "bad;method",
        "café",
        1,
        None,
        True,
    )
    for value in bad_methods:
        expect_file_error(
            temp_dir,
            custom_document({"MYRES": file_entry(method=value)}),
            "method",
        )
    bad_sites = (
        "bad site",
        "bad\nsite",
        "bad\n",
        "bad\\site",
        "bad,site",
        "bad(site)",
        "bad;site",
        "café",
        1,
        None,
        [],
    )
    for value in bad_sites:
        expect_file_error(
            temp_dir,
            custom_document({"MYRES": file_entry(site=value)}),
            "site",
        )

    payload = custom_document(
        {
            "ONE": file_entry(
                pdb_name="ON1",
                method="my_method.v1+2-3",
                site="S_1.2+3-4",
            ),
            "TWO": file_entry(
                pdb_name="TW2",
                method="custom",
                site="",
            ),
        }
    )
    catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, payload, name="safe_tokens.json")]
    )
    assert catalog.get_residue_spec("custom:ONE").method == "my_method.v1+2-3"
    assert catalog.get_residue_spec("custom:ONE").site == "S_1.2+3-4"
    assert catalog.get_residue_spec("custom:TWO").method == "custom"
    assert catalog.get_residue_spec("custom:TWO").site == ""


def test_file_elements_real_heavy_atoms_only(temp_dir):
    elements = ["C", "Cl", "cl", "Br", "br", "I", "Se", "fe"]
    atoms = [
        atom_dict(name="C{}".format(index + 1), element=element)
        for index, element in enumerate(elements)
    ]
    payload = custom_document({"MYRES": file_entry(atoms=atoms)})
    catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, payload, name="elements.json")]
    )
    spec = catalog.get_residue_spec("custom:MYRES")
    assert [atom.element for atom in spec.atoms] == [
        "C",
        "CL",
        "CL",
        "BR",
        "BR",
        "I",
        "SE",
        "FE",
    ]

    for bad_element in ("Xx", "Qq", "Zz", "Carbon", "C1", ""):
        expect_file_error(
            temp_dir,
            custom_document(
                {"MYRES": file_entry(atoms=[atom_dict(element=bad_element)])}
            ),
            "element",
        )
    for isotope, name in (
        ("H", "hydrogen"),
        ("h", "hydrogen"),
        ("D", "deuterium"),
        ("d", "deuterium"),
        ("T", "tritium"),
        ("t", "tritium"),
        ("1H", "hydrogen"),
        ("2H", "deuterium"),
        ("3H", "tritium"),
    ):
        expect_file_error(
            temp_dir,
            custom_document(
                {"MYRES": file_entry(atoms=[atom_dict(element=isotope)])}
            ),
            "element",
            "heavy-atom",
            name,
            "rejected",
        )


def test_provenance_strict_json_file_and_programmatic(temp_dir):
    raw_nonfinite = (
        '{"schema_version": 1, "residues": {"MYRES": '
        '{"pdb_name": "MYR", "parent": "A", "chirality": "L", '
        '"atoms": [{"name": "C1", "element": "C", '
        '"refs": ["N", "CA", "C"], "length": 1.5, "angle": 110.0, '
        '"dihedral": 180.0}], '
        '"provenance": {"nested": [1, 1e999]}}}}'
    )
    expect_raw_file_error(
        temp_dir,
        raw_nonfinite,
        "non-finite",
        "must be finite",
        "provenance",
        name="prov_overflow.json",
    )
    raw_nan = (
        '{"schema_version": 1, "residues": {"MYRES": '
        '{"pdb_name": "MYR", "parent": "A", "chirality": "L", '
        '"atoms": [{"name": "C1", "element": "C", '
        '"refs": ["N", "CA", "C"], "length": 1.5, "angle": 110.0, '
        '"dihedral": 180.0}], '
        '"provenance": {"value": NaN}}}}'
    )
    expect_raw_file_error(
        temp_dir,
        raw_nan,
        "non-finite",
        "NaN",
        name="prov_nan.json",
    )
    safe_provenance = {
        "mode": "user",
        "flag": True,
        "count": 2,
        "score": 0.5,
        "empty": None,
        "nested": {"list": ["a", 1, False, None]},
    }
    payload = custom_document(
        {"MYRES": file_entry(provenance=safe_provenance)}
    )
    catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, payload, name="prov_safe.json")]
    )
    entry = catalog.list_modified_residues()[-1]
    assert entry["provenance"] == safe_provenance
    json.dumps(entry, allow_nan=False)
    assert catalog.get_residue_spec("custom:MYRES").provenance == safe_provenance


def test_strict_json_nonfinite_anywhere_and_oserror_wrapping(
    temp_dir, monkeypatch
):
    raw_schema_overflow = '{"schema_version": 1e999, "residues": {}}'
    expect_raw_file_error(
        temp_dir,
        raw_schema_overflow,
        "non-finite",
        "must be finite",
        "schema_version",
        name="schema_overflow.json",
    )
    raw_negative_overflow = (
        '{"schema_version": 1, "residues": {"MYRES": '
        '{"pdb_name": "MYR", "parent": "A", "chirality": "L", '
        '"atoms": [{"name": "C1", "element": "C", '
        '"refs": ["N", "CA", "C"], "length": -1e999, "angle": 110.0, '
        '"dihedral": 180.0}]}}}'
    )
    expect_raw_file_error(
        temp_dir,
        raw_negative_overflow,
        "non-finite",
        "must be finite",
        "length",
        "atom index 0",
        "C1",
        name="atom_negative_overflow.json",
    )

    missing = temp_dir / "missing.json"
    with pytest.raises(FileNotFoundError) as excinfo:
        ResidueCatalog.from_files([missing])
    assert str(missing) in str(excinfo.value)

    directory = temp_dir / "a_directory"
    directory.mkdir()
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([directory])
    message = str(excinfo.value)
    assert str(directory) in message
    assert "cannot read file" in message
    assert not isinstance(excinfo.value, OSError)

    target = write_custom(
        temp_dir, custom_document(), name="permission.json"
    )
    real_open = Path.open

    def deny_open(self, *args, **kwargs):
        if self == target:
            raise PermissionError("permission denied")
        return real_open(self, *args, **kwargs)

    monkeypatch.setattr(Path, "open", deny_open)
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([target])
    message = str(excinfo.value)
    assert str(target) in message
    assert "cannot read file" in message
    assert "permission denied" in message.lower()


def test_delta_mode_missing_or_corrupt_builtin_data(temp_dir):
    orig_data_path = residue_library.DATA_PATH
    orig_data_bytes = Path(orig_data_path).read_bytes()
    orig_catalog = residue_library._CATALOG
    orig_specs = residue_library._SPECS
    orig_pdb_map = residue_library._PDB_NAME_MAP

    delta_path = write_custom(
        temp_dir,
        custom_document(
            {
                "MYLYS": file_entry(
                    pdb_name="DLK",
                    parent="K",
                    atoms=[
                        atom_dict(
                            name="C1",
                            refs=("CD", "CE", "NZ"),
                            length=1.46,
                            angle=112.0,
                            dihedral=180.0,
                        )
                    ],
                )
            }
        ),
        name="delta.json",
    )
    full_path = write_custom(
        temp_dir,
        custom_document(
            {"FULL": file_entry(pdb_name="FUL", parent="A", atoms=[])}
        ),
        name="full.json",
    )

    library_path = temp_dir / "library_copy.json"
    corrupt_path = temp_dir / "library_corrupt.json"
    corrupt_path.write_text("{not valid json", encoding="utf-8")
    try:
        residue_library.DATA_PATH = library_path
        residue_library._CATALOG = None
        residue_library._SPECS = None
        residue_library._PDB_NAME_MAP = None
        residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()

        standard = build_peptide("A")
        assert validate_structure(standard, sequence="A").ok
        assert ResidueCatalog.default().resolve_key("A") == ("standard", "A")
        full_catalog = ResidueCatalog.from_files([full_path])
        assert (
            build_peptide(["custom:FULL"], catalog=full_catalog)[0]["A"]
            .child_list[0]
            .get_resname()
            == "FUL"
        )

        with pytest.raises(FileNotFoundError) as excinfo:
            ResidueCatalog.from_files([delta_path])
        message = str(excinfo.value)
        assert str(library_path) in message
        assert "parent 'K'" in message
        assert "delta" in message.lower()
        assert "delta mode cannot be used" not in message

        library_path.write_bytes(orig_data_bytes)
        catalog = ResidueCatalog.from_files([delta_path])
        spec = catalog.get_residue_spec("custom:MYLYS")
        assert [atom.name for atom in spec.atoms] == [
            "CB",
            "CG",
            "CD",
            "CE",
            "NZ",
            "C1",
        ]
        built = build_peptide(["custom:MYLYS"], catalog=catalog)
        assert built[0]["A"].child_list[0].get_resname() == "DLK"

        residue_library.DATA_PATH = corrupt_path
        residue_library._CATALOG = None
        residue_library._SPECS = None
        residue_library._PDB_NAME_MAP = None
        with pytest.raises(ValueError) as excinfo:
            ResidueCatalog.from_files([delta_path])
        message = str(excinfo.value)
        assert str(corrupt_path) in message
        assert "Could not read residue library data" in message
        assert "delta mode cannot be used" not in message
    finally:
        residue_library.DATA_PATH = orig_data_path
        residue_library._CATALOG = orig_catalog
        residue_library._SPECS = orig_specs
        residue_library._PDB_NAME_MAP = orig_pdb_map
        residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()


def test_from_files_dedupes_path_spellings_and_symlinks(temp_dir):
    payload = custom_document()
    path = write_custom(temp_dir, payload, name="res.json")
    relative = os.path.relpath(str(path), str(Path.cwd()))
    dot_relative = "./" + relative

    catalog = ResidueCatalog.from_files(
        [str(path), str(path.resolve()), dot_relative]
    )
    assert catalog.catalog_info()["custom_files"] == [str(path)]
    assert catalog.catalog_info()["custom_count"] == 1
    assert catalog.catalog_info()["custom_keys"] == ["custom:MYRES"]

    relative_catalog = ResidueCatalog.from_files([relative, str(path)])
    assert relative_catalog.catalog_info()["custom_files"] == [relative]
    assert relative_catalog.catalog_info()["custom_count"] == 1

    link = temp_dir / "link.json"
    link.symlink_to(path)
    link_catalog = ResidueCatalog.from_files([str(link), str(path)])
    assert link_catalog.catalog_info()["custom_files"] == [str(link)]
    assert link_catalog.catalog_info()["custom_count"] == 1
    assert link_catalog.get_residue_spec("custom:MYRES").pdb_name == "MYR"

    target_catalog = ResidueCatalog.from_files([str(path), str(link)])
    assert target_catalog.catalog_info()["custom_files"] == [str(path)]
    assert target_catalog.catalog_info()["custom_count"] == 1

    duplicate_path = write_custom(temp_dir, payload, name="res_copy.json")
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([str(path), str(duplicate_path)])
    message = str(excinfo.value)
    assert "duplicate custom residue ID" in message
    assert "custom:MYRES" in message
    assert str(duplicate_path) in message
    assert str(path) in message


def test_spec_for_pdb_name_is_case_insensitive_and_stripped(temp_dir):
    catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, custom_document())]
    )
    spec = catalog.get_residue_spec("custom:MYRES")
    for query in ("MYR", "myr", "Myr", " myr ", "  MYR\t"):
        assert catalog.spec_for_pdb_name(query) is spec

    builtin_key = "S:phosphorylation"
    builtin_pdb = residue_library.pdb_name_for_key(builtin_key)
    builtin_spec = residue_library.spec_for_pdb_name(builtin_pdb)
    for query in (builtin_pdb, builtin_pdb.lower(), " " + builtin_pdb.lower()):
        assert catalog.spec_for_pdb_name(query) is builtin_spec

    for reserved_query in ("ala", "ALA", "Ala", "ace", "nme", "ser"):
        assert catalog.spec_for_pdb_name(reserved_query) is None
    assert catalog.spec_for_pdb_name("zzz") is None
    assert catalog.spec_for_pdb_name("") is None
    assert catalog.spec_for_pdb_name("   ") is None
    assert catalog.spec_for_pdb_name(None) is None


def test_catalog_info_propagates_missing_or_corrupt_builtin_data(temp_dir):
    orig_data_path = residue_library.DATA_PATH
    orig_data_bytes = Path(orig_data_path).read_bytes()
    orig_catalog = residue_library._CATALOG
    orig_specs = residue_library._SPECS
    orig_pdb_map = residue_library._PDB_NAME_MAP

    full_path = write_custom(
        temp_dir,
        custom_document(
            {"FULL": file_entry(pdb_name="FUL", parent="A", atoms=[])}
        ),
        name="full_meta.json",
    )
    missing_path = temp_dir / "missing_library.json"
    corrupt_json_path = temp_dir / "corrupt_json_library.json"
    corrupt_json_path.write_text("{not valid json", encoding="utf-8")
    corrupt_schema_path = temp_dir / "corrupt_schema_library.json"
    corrupt_schema_path.write_text(
        json.dumps(
            {
                "schema_version": 2,
                "parents": {},
                "methods": {},
                "products": {},
            }
        ),
        encoding="utf-8",
    )

    def reset_library_state(data_path):
        residue_library.DATA_PATH = data_path
        residue_library._CATALOG = None
        residue_library._SPECS = None
        residue_library._PDB_NAME_MAP = None
        residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()

    try:
        # Missing built-in data.
        reset_library_state(missing_path)
        with pytest.raises(FileNotFoundError) as excinfo:
            ResidueCatalog.default().catalog_info()
        message = str(excinfo.value)
        assert str(missing_path) in message
        assert "not found" in message.lower()
        with pytest.raises(FileNotFoundError) as excinfo:
            ResidueCatalog().catalog_info()
        assert str(missing_path) in str(excinfo.value)
        standard = build_peptide("A")
        assert validate_structure(standard, sequence="A").ok
        full_catalog = ResidueCatalog.from_files([full_path])
        built = build_peptide(["custom:FULL"], catalog=full_catalog)
        assert built[0]["A"].child_list[0].get_resname() == "FUL"

        # Failure is not cached: once the data file appears, metadata loads.
        missing_path.write_bytes(orig_data_bytes)
        residue_library._CATALOG = None
        residue_library._SPECS = None
        residue_library._PDB_NAME_MAP = None
        info = ResidueCatalog.default().catalog_info()
        assert info["sha256"] == hashlib.sha256(orig_data_bytes).hexdigest()
        assert info["builtin_counts"]["products"] > 0
        assert info["custom_count"] == 0

        # Corrupt JSON built-in data.
        reset_library_state(corrupt_json_path)
        with pytest.raises(ValueError) as excinfo:
            ResidueCatalog.default().catalog_info()
        message = str(excinfo.value)
        assert str(corrupt_json_path) in message
        assert "residue library" in message.lower()
        with pytest.raises(ValueError) as excinfo:
            ResidueCatalog().catalog_info()
        assert str(corrupt_json_path) in str(excinfo.value)
        standard = build_peptide("A")
        assert validate_structure(standard, sequence="A").ok
        full_catalog = ResidueCatalog.from_files([full_path])
        built = build_peptide(["custom:FULL"], catalog=full_catalog)
        assert built[0]["A"].child_list[0].get_resname() == "FUL"

        # Valid JSON with invalid built-in schema also reports path context.
        reset_library_state(corrupt_schema_path)
        with pytest.raises(ValueError) as excinfo:
            ResidueCatalog.default().catalog_info()
        message = str(excinfo.value)
        assert str(corrupt_schema_path) in message
        assert "schema_version" in message
        with pytest.raises(ValueError) as excinfo:
            ResidueCatalog().catalog_info()
        assert str(corrupt_schema_path) in str(excinfo.value)
        standard = build_peptide("A")
        assert validate_structure(standard, sequence="A").ok
        full_catalog = ResidueCatalog.from_files([full_path])
        built = build_peptide(["custom:FULL"], catalog=full_catalog)
        assert built[0]["A"].child_list[0].get_resname() == "FUL"
    finally:
        residue_library.DATA_PATH = orig_data_path
        residue_library._CATALOG = orig_catalog
        residue_library._SPECS = orig_specs
        residue_library._PDB_NAME_MAP = orig_pdb_map
        residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()
        residue_catalog_module._BUILTIN_METADATA_CACHE.clear()
