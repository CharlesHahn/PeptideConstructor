"""``PeptideConstructor`` package for creating (DL-)peptide models in PDB/mmCIF format based on geometrical parameters.
Written by Charles Hahn. This package is based on Lun4m/PeptideBuilder.git and clauswilke/PeptideBuilder.git. 
Python modules
----------------
The package consists of the following Python modules:
* PeptideBuilder
* Geometry
* constants
* structure_utils
* modifications
* cli (command line implementation package)
* PCcli (compatibility shim re-exporting cli/API entry points and legacy
  helpers)
* api
* append
* validation
* residue_spec
* residue_library
* residue_catalog
* rotamers
* ccd_provider
* io
* stereochemistry
* chemistry

Formal JSON Schemas for job specs, custom residue files, manifests, rotamers
and stereoisomers live under ``PeptideConstructor/schemas/``.

Library constants (``PARENT_KEYS``, ``METHOD_KEYS``, ``PRODUCT_KEYS``,
``PARENT_RESIDUES``, ``MODIFICATION_METHODS``) are loaded lazily on first
access, so importing the package does not require the residue library data
file to exist.
"""

__version__ = "0.2.1"
from .PeptideBuilder import *
from .Geometry import *
from .api import build_multi_chain, build_peptide, seq2pep
from .append import (
    append_residue,
    append_residues,
    insert_residue,
    insert_residues,
)
from .io import (
    infer_cap_info,
    infer_chain_metadata,
    infer_sequence_tokens,
)
from .residue_spec import AtomSpec, ResidueSpec, SpecGeo
from .residue_library import (
    chirality_for_key,
    equivalent_standard_key,
    expected_atom_names,
    expected_sidechain_atom_names,
    geometry_for_key,
    get_parent_sidechain_atoms,
    get_residue_spec,
    is_alias_key,
    is_library_key,
    is_standard_key,
    list_library_products,
    list_modified_residues,
    load_catalog,
    method_keys,
    parent_keys,
    pdb_name_for_key,
    product_keys,
    resolve_key,
    spec_for_pdb_name,
)
from .residue_catalog import ResidueCatalog
from . import chemistry, stereochemistry
from .stereochemistry import (
    ALTERNATE_VARIANT,
    DEFAULT_VARIANT,
    STEREOISOMER_VARIANTS,
    alternate_stereoisomer_spec,
    apply_stereoisomer,
    has_alternate_stereoisomer,
    stereoisomer_eligibility,
    stereoisomer_geo,
    stereoisomer_variants,
    validate_stereoisomer_variant,
)
from .chemistry import (
    chemistry_metadata_for_key,
    postprocess_structure,
    postprocess_structure_with_report,
    rdkit_available,
    run_postprocessor,
    validate_postprocessed_structure,
)

_LAZY_LIBRARY_ATTRS = (
    "PARENT_KEYS",
    "METHOD_KEYS",
    "PRODUCT_KEYS",
    "PARENT_RESIDUES",
    "MODIFICATION_METHODS",
)


def __getattr__(name):
    if name == "PCcli":
        from importlib import import_module

        return import_module(".PCcli", __name__)
    if name in ("CCDProvider", "CCDComponent"):
        from . import ccd_provider

        return getattr(ccd_provider, name)
    if name in (
        "RING_PLANARITY_TOLERANCE",
        "PeptideValidationError",
        "ValidationIssue",
        "ValidationReport",
        "check_interchain_clashes",
        "validate_structure",
        "validate_structure_chains",
        "validate_structure_models",
    ):
        from . import validation

        return getattr(validation, name)
    if name in _LAZY_LIBRARY_ATTRS:
        from . import residue_library

        return getattr(residue_library, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
