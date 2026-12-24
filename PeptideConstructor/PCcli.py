"""Compatibility shim for the historical :mod:`PeptideConstructor.PCcli` module.

The command line implementation lives in the :mod:`PeptideConstructor.cli`
package.  This module re-exports the public entry points (``main``, ``seq2pep``,
``CLIError``, ``validate_structure``) and the historical module-level helper,
class and constant names so existing imports, ``python -m
PeptideConstructor.PCcli`` and the ``PCcli`` console script keep working.

Only the runtime seams routed through :mod:`PeptideConstructor.cli.compat` are
live monkeypatch hooks: they resolve the active attribute on this shim when it
is loaded and fall back to the canonical ``cli`` implementation otherwise.  The
supported seams (the authoritative list is the set of names passed to
``cli.compat.call_legacy``/``resolve_legacy``) are:

``CCDProvider``, ``ResidueCatalog``, ``_COMMAND_HANDLERS``,
``_build_multi_chain_pdb_header``, ``_build_pdb_header``,
``_capped_sequence_tokens``, ``_catalog_error_detail``,
``_catalog_for_command``, ``_command_build``, ``_format_provenance``,
``_is_alias_key``, ``_is_custom_key``, ``_is_valid_ccd_key``, ``_json_safe``,
``_legacy_residue_infos``, ``_load_catalog``, ``_load_rotamers_file``,
``_load_spec``, ``_load_stereoisomers_file``, ``_metadata_index``,
``_parse_cli_ss``, ``_parse_sequence_value``, ``_parse_structure_input``,
``_parse_token``, ``_print_error``, ``_resolve_known_token``,
``_resolve_output_format``, ``_safe_suggestions``, ``_serialize_structure``,
``_wrap_user_record``, ``_write_text_atomic``, ``append_residues``,
``build_multi_chain``, ``build_peptide``, ``check_interchain_clashes``,
``insert_residues``, ``is_finite_real_number``,
``postprocess_structure_with_report``, ``validate_rotamer_mapping``,
``validate_stereoisomers_mapping`` and ``validate_structure``.

Other re-exported helpers and constants are direct imports/rewires for import
and attribute compatibility only; monkeypatching them on this shim is not
guaranteed to intercept internal ``cli`` calls.  Importing this module does not
load residue-library data, touch the network, or create cache directories.
"""

from . import __version__
from .api import (
    build_multi_chain,
    build_peptide,
    seq2pep,
    validate_stereoisomers_mapping,
)
from .append import append_residues, insert_residue, insert_residues
from .ccd_provider import CCDProvider
from .chemistry import (
    postprocess_structure,
    postprocess_structure_with_report,
    rdkit_available,
)
from .residue_catalog import ResidueCatalog
from .rotamers import is_finite_real_number, validate_rotamer_mapping

from . import cli as _cli
from .cli import append as _cli_append
from .cli import build as _cli_build
from .cli import catalog as _cli_catalog
from .cli import common as _cli_common
from .cli import headers as _cli_headers
from .cli import list_show as _cli_list_show
from .cli import manifest as _cli_manifest
from .cli import main
from .cli import parse as _cli_parse
from .cli import parsers as _cli_parsers
from .cli import spec as _cli_spec
from .cli import validate as _cli_validate

__all__ = ["CLIError", "main", "seq2pep", "validate_structure"]

# ---------------------------------------------------------------------------
# Historical constants, classes, and error types
# ---------------------------------------------------------------------------
_PRESETS = _cli_common.PRESETS
_PRESET_SET = _cli_common.PRESET_SET
_SUBCOMMANDS = _cli_common.SUBCOMMANDS
_SPEC_KEYS = _cli_common.SPEC_KEYS
_CHAIN_SPEC_KEYS = _cli_common.CHAIN_SPEC_KEYS
_OUTPUT_FORMATS = _cli_common.OUTPUT_FORMATS
_TERMINI = _cli_common.TERMINI
_ROTAMER_KEY_RE = _cli_common.ROTAMER_KEY_RE
_TOKEN_SPLIT_RE = _cli_common.TOKEN_SPLIT_RE
_ASCII_LETTERS_RE = _cli_common.ASCII_LETTERS_RE
_ONE_LETTER_RE = _cli_common.ONE_LETTER_RE
_CAPS = _cli_common.CAPS
_CUSTOM_PREFIX = _cli_common.CUSTOM_PREFIX
_CCD_PREFIX = _cli_common.CCD_PREFIX
_CONTROL_CHARS_RE = _cli_common.CONTROL_CHARS_RE

CLIError = _cli_common.CLIError
_StrictJSONError = _cli_common.StrictJSONError
_ResidueInfo = _cli_catalog.ResidueInfo
_ParsedSequence = _cli_parse.ParsedSequence
_BuildInputs = _cli_build.BuildInputs

# ---------------------------------------------------------------------------
# Common helpers
# ---------------------------------------------------------------------------
_print_error = _cli_common.print_error
_sanitize_display = _cli_common.sanitize_display
_format_suggestions = _cli_common.format_suggestions
_strip_embedded_suggestions = _cli_common.strip_embedded_suggestions
_call_or_none = _cli_common.call_or_none
_provenance_to_dict = _cli_common.provenance_to_dict
_format_provenance = _cli_common.format_provenance
_json_safe = _cli_common.json_safe
_issue_to_dict = _cli_common.issue_to_dict
_validation_summary_text = _cli_common.validation_summary_text
validate_structure = _cli_common.validate_structure
check_interchain_clashes = _cli_common.check_interchain_clashes
_dedupe_strings = _cli_common.dedupe_strings
_dedupe_residue_paths = _cli_common.dedupe_residue_paths
_has_trailing_path_separator = _cli_common.has_trailing_path_separator
_default_output_mode = _cli_common.default_output_mode
_target_output_mode = _cli_common.target_output_mode
_ensure_parent_dir = _cli_common.ensure_parent_dir
_path_identity = _cli_common.path_identity
_write_text_atomic = _cli_common.write_text_atomic
_parse_structure_input = _cli_common.parse_structure_input
_parse_pdb_structure = _cli_common.parse_pdb_structure
_serialize_structure = _cli_common.serialize_structure
_resolve_output_format = _cli_common.resolve_output_format

# ---------------------------------------------------------------------------
# Catalog and token parsing helpers
# ---------------------------------------------------------------------------
_safe_suggestions = _cli_catalog.safe_suggestions
_metadata_index = _cli_catalog.metadata_index
_is_custom_key = _cli_catalog.is_custom_key
_is_alias_key = _cli_catalog.is_alias_key
_is_library_key = _cli_catalog.is_library_key
_is_valid_ccd_key = _cli_catalog.is_valid_ccd_key
_catalog_error_detail = _cli_catalog.catalog_error_detail
_load_catalog = _cli_catalog.load_catalog
_catalog_for_command = _cli_catalog.catalog_for_command
_resolve_known_token = _cli_catalog.resolve_known_token

_parse_token = _cli_parse.parse_token
_parse_sequence_value = _cli_parse.parse_sequence_value
_legacy_residue_infos = _cli_parse.legacy_residue_infos
_capped_sequence_tokens = _cli_parse.capped_sequence_tokens
_parse_cli_ss = _cli_parse.parse_cli_ss
_json_object_no_duplicates = _cli_spec.json_object_no_duplicates
_reject_json_constant = _cli_spec.reject_json_constant
_strict_json_float = _cli_spec.strict_json_float
_find_non_finite_json = _cli_spec.find_non_finite_json
_is_non_finite_number = _cli_spec.is_non_finite_number
_load_strict_json_document = _cli_spec.load_strict_json_document
_validate_rotamers_mapping_value = _cli_spec.validate_rotamers_mapping_value
_load_rotamers_file = _cli_spec.load_rotamers_file
_rotamers_to_manifest = _cli_spec.rotamers_to_manifest
_validate_stereoisomers_mapping_value = (
    _cli_spec.validate_stereoisomers_mapping_value
)
_load_stereoisomers_file = _cli_spec.load_stereoisomers_file
_stereoisomers_to_manifest = _cli_spec.stereoisomers_to_manifest
_validate_spec_chemistry = _cli_spec.validate_spec_chemistry
_validate_spec_secondary_structure = _cli_spec.validate_spec_secondary_structure
_validate_spec_chain_id = _cli_spec.validate_spec_chain_id
_load_spec = _cli_spec.load_spec

# ---------------------------------------------------------------------------
# Headers, build, append, validate, list/show, and parser helpers
# ---------------------------------------------------------------------------
_wrap_user_record = _cli_headers.wrap_user_record
_format_map_entry = _cli_headers.format_map_entry
_build_map_entries = _cli_headers.build_map_entries
_build_pdb_header = _cli_headers.build_pdb_header
_build_multi_chain_pdb_header = _cli_headers.build_multi_chain_pdb_header

_check_build_path_collisions = _cli_build.check_build_path_collisions
_resolve_build_inputs = _cli_build.resolve_build_inputs
_manifest_residue_entry = _cli_manifest.manifest_residue_entry
_validation_payload = _cli_manifest.validation_payload
_multi_validation_payload = _cli_manifest.multi_validation_payload
_multi_validation_summary_text = _cli_manifest.multi_validation_summary_text
_chain_manifest_entry = _cli_manifest.chain_manifest_entry
_catalog_payload = _cli_manifest.catalog_payload
_build_single_manifest = _cli_manifest.build_single_manifest
_build_multi_manifest = _cli_manifest.build_multi_manifest
_command_build = _cli_build.command_build
_extract_output_settings = _cli_build.extract_output_settings
_build_single_chain_command = _cli_build.build_single_chain_command
_build_multi_chain_command = _cli_build.build_multi_chain_command

_modified_terminal_message = _cli_append.modified_terminal_message
_check_append_output_collisions = _cli_append.check_append_output_collisions
_command_append = _cli_append.command_append
_command_validate = _cli_validate.command_validate

_entry_is_custom = _cli_list_show.entry_is_custom
_entry_search_text = _cli_list_show.entry_search_text
_cell = _cli_list_show.cell
_entry_mode_eq = _cli_list_show.entry_mode_eq
_list_overview = _cli_list_show.list_overview
_list_table = _cli_list_show.list_table
_command_list = _cli_list_show.command_list
_command_show = _cli_list_show.command_show

_positive_int_arg = _cli_parsers.positive_int_arg
_nonnegative_finite_float_arg = _cli_parsers.nonnegative_finite_float_arg
_terminus_arg = _cli_parsers.terminus_arg
_force_field_arg = _cli_parsers.force_field_arg
_max_iters_arg = _cli_parsers.max_iters_arg
_add_ccd_arguments = _cli_parsers.add_ccd_arguments
_add_build_arguments = _cli_parsers.add_build_arguments
_create_build_parser = _cli_parsers.create_build_parser
_add_append_parser = _cli_parsers.add_append_parser
_add_validate_parser = _cli_parsers.add_validate_parser
_add_list_parser = _cli_parsers.add_list_parser
_add_show_parser = _cli_parsers.add_show_parser
_create_root_parser = _cli_parsers.create_root_parser

_COMMAND_HANDLERS = _cli._COMMAND_HANDLERS


if __name__ == "__main__":
    raise SystemExit(main())
