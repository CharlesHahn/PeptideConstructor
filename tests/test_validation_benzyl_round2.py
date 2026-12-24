"""Round-2 regression tests for benzyl ring-closure validation cache keys.

Custom specs that reuse a benzylation product's atoms without ``method`` must
receive the same implicit phenyl C2-C7 closure as the library product in any
validation order. All fixtures are read-only built-in library data; no
temporary files or network access are used.
"""

from __future__ import annotations

from PeptideConstructor import (
    ResidueCatalog,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor import validation
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec


def _benzylation_keys():
    return [
        key
        for key in residue_library.product_keys()
        if key.endswith(":benzylation")
    ]


def _custom_benzyl_spec(key):
    spec = residue_library.get_residue_spec(key)
    return ResidueSpec(
        key="custom:MYBZ",
        pdb_name="MBZ",
        parent=spec.parent,
        chirality=spec.chirality,
        atoms=spec.atoms,
    )


def _validate(sequence, catalog=None):
    structure = build_peptide(sequence, catalog=catalog)
    return validate_structure(
        structure, sequence=sequence, catalog=catalog
    )


def test_custom_benzyl_spec_and_library_product_clean_in_both_orders():
    library_key = "C:benzylation"
    custom = _custom_benzyl_spec(library_key)
    catalog = ResidueCatalog(custom_specs={"MYBZ": custom})
    library_spec = residue_library.get_residue_spec(library_key)

    custom_signature = validation._spec_reference_signature(custom)
    library_signature = validation._spec_reference_signature(library_spec)
    assert custom_signature == library_signature
    assert ("C2", "C7") in custom_signature[2]

    # Fresh cache: custom clone (method None) validated first, then library.
    validation._SPEC_REFERENCE_CACHE.clear()
    custom_report = _validate(["custom:MYBZ"], catalog=catalog)
    library_report = _validate([library_key])
    assert custom_report.issues == [], custom_report.summary()
    assert library_report.issues == [], library_report.summary()
    reference = validation._SPEC_REFERENCE_CACHE[custom_signature]
    assert ("C2", "C7") in reference.edges

    # Reverse order in a fresh cache.
    validation._SPEC_REFERENCE_CACHE.clear()
    library_report = _validate([library_key])
    custom_report = _validate(["custom:MYBZ"], catalog=catalog)
    assert library_report.issues == [], library_report.summary()
    assert custom_report.issues == [], custom_report.summary()
    assert all(
        not (
            issue.code == "intra_residue_clash"
            and "C2" in issue.message
            and "C7" in issue.message
        )
        for report in (library_report, custom_report)
        for issue in report.issues
    )


def test_all_library_benzylation_products_clean_in_both_orders():
    keys = _benzylation_keys()
    assert len(keys) == 18
    for custom_first in (True, False):
        validation._SPEC_REFERENCE_CACHE.clear()
        if custom_first:
            for key in keys:
                catalog = ResidueCatalog(
                    custom_specs={"MYBZ": _custom_benzyl_spec(key)}
                )
                report = _validate(["custom:MYBZ"], catalog=catalog)
                assert report.issues == [], (
                    "custom-first",
                    key,
                    report.summary(),
                )
        for key in keys:
            report = _validate([key])
            assert report.issues == [], (
                "custom-first" if custom_first else "library-first",
                key,
                report.summary(),
            )
        if not custom_first:
            for key in keys:
                catalog = ResidueCatalog(
                    custom_specs={"MYBZ": _custom_benzyl_spec(key)}
                )
                report = _validate(["custom:MYBZ"], catalog=catalog)
                assert report.issues == [], (
                    "library-first",
                    key,
                    report.summary(),
                )


def test_broken_c2_c7_chain_does_not_get_benzyl_closure():
    base_atoms = residue_library.get_residue_spec("C:benzylation").atoms
    broken_atoms = tuple(
        AtomSpec(
            "C7",
            atom.element,
            ("C1", "C2", "C5"),
            atom.length,
            atom.angle,
            atom.dihedral,
        )
        if atom.name == "C7"
        else atom
        for atom in base_atoms
    )
    spec = ResidueSpec(
        key="custom:NOBZ",
        pdb_name="NBZ",
        parent="C",
        chirality="L",
        atoms=broken_atoms,
    )
    assert validation._spec_extra_bonds(spec) == ()
    assert validation._spec_reference_signature(spec)[2] == ()

    # Unrelated library atoms containing only C1/C2 or C2/C3 are not
    # mistaken for the six-membered benzyl ring.
    for key in ("K:acetylation", "K:malonylation"):
        unrelated = ResidueSpec(
            key="custom:NOBZ",
            pdb_name="NBZ",
            parent="K",
            chirality="L",
            atoms=residue_library.get_residue_spec(key).atoms,
        )
        assert validation._spec_extra_bonds(unrelated) == ()


def test_shorthand_c2_c7_chain_without_c1_gets_benzyl_closure():
    atoms = (
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, -123.0),
        AtomSpec("SG", "S", ("N", "CA", "CB"), 1.808, 113.8, -65.0),
        AtomSpec("C2", "C", ("CA", "CB", "SG"), 1.51, 112.0, -180.0),
        AtomSpec("C3", "C", ("CB", "SG", "C2"), 1.395, 120.0, 0.0),
        AtomSpec("C4", "C", ("SG", "C2", "C3"), 1.395, 120.0, -180.0),
        AtomSpec("C5", "C", ("C2", "C3", "C4"), 1.395, 120.0, 0.0),
        AtomSpec("C6", "C", ("C3", "C4", "C5"), 1.395, 120.0, 0.0),
        AtomSpec("C7", "C", ("C4", "C5", "C6"), 1.395, 120.0, 0.0),
    )
    spec = ResidueSpec(
        key="custom:SHBZ",
        pdb_name="SBZ",
        parent="C",
        chirality="L",
        atoms=atoms,
    )
    assert ("C2", "C7") in validation._spec_extra_bonds(spec)
