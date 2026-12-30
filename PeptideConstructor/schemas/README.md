# PeptideConstructor JSON Schemas

This directory contains formal [JSON Schema](https://json-schema.org/)
definitions (draft 2020-12, `$schema:
https://json-schema.org/draft/2020-12/schema`) for the JSON documents accepted
and emitted by PeptideConstructor's Python API and `PCcli` command line
interface:

| File | Document | Producer / consumer |
| --- | --- | --- |
| `job_spec.schema.json` | `schema_version` 1 build job spec | `PCcli build --spec FILE`, `PeptideConstructor.cli.spec.load_spec` |
| `custom_residues.schema.json` | `schema_version` 1 custom residue file | `--residue-file`, `ResidueCatalog.from_files`, `load_custom_residues` |
| `manifest.schema.json` | build manifest (single-chain and multi-chain, including `chain_id` and `position_base`) | `build --manifest`, `PeptideConstructor.cli.manifest` |
| `append_manifest.schema.json` | append/prepend/insert manifest (`append --manifest`) | `PCcli append --manifest` |
| `rotamers.schema.json` | rotamers file / mapping | `--rotamers`, `rotamers` spec field, `load_rotamers_file` |
| `stereoisomers.schema.json` | stereoisomers file / mapping | `--stereoisomers`, `stereoisomers` spec field, `load_stereoisomers_file` |

The standalone `rotamers.schema.json` and `stereoisomers.schema.json` files
describe the same mapping shape and strict key guard embedded in `$defs` of
`job_spec.schema.json` and `manifest.schema.json`, so they can be used
directly to validate those files or mappings.

`manifest.schema.json` and `append_manifest.schema.json` describe emitted CLI
manifests (the latter for `PCcli append --manifest` append/prepend/insert
operations); the other schemas describe JSON documents accepted by the
loaders (job specs, custom residue files, rotamers and stereoisomers files)
as well as manifest payload subsets.

These schemas are documentation and validation aids. The runtime loaders in
`PeptideConstructor.cli.spec`, `PeptideConstructor.residue_catalog` and
`PeptideConstructor.cli.build` remain the authoritative validators; the
schemas do not replace them.

## Integer tokens vs JSON Schema numbers

JSON Schema (draft 2020-12) defines an integer mathematically, so a JSON
number with zero fractional part such as `1.0` is considered an integer by
`jsonschema`. The strict runtime loaders parse JSON with Python's `json`
module and require actual JSON **integer tokens** for `schema_version`
(job specs and custom residue files), `cap`, `models` and
`chemistry.max_iters`: `1.0` is parsed as a float and rejected. JSON Schema
cannot express this token distinction, so schema-valid documents using `1.0`
in those positions can still be rejected by the runtime. Do not weaken the
strict loaders for this; treat the runtime loader as authoritative. Similarly,
JSON Schema cannot express strict-JSON rejection of duplicate object keys,
non-finite/overflowing numbers or UTF-8 errors, all of which the strict
loaders enforce.

## Anchored patterns and trailing newlines

Python's `jsonschema` evaluates `pattern` with `re.search`, where `$` also
matches just before a single trailing newline; the strict loaders instead use
`fullmatch`/explicit length checks. To keep schema and loader behavior
aligned, strict anchored field patterns in `job_spec.schema.json`,
`custom_residues.schema.json`, `manifest.schema.json`,
`append_manifest.schema.json`, `rotamers.schema.json` and
`stereoisomers.schema.json` are paired with bounded `maxLength` where the
value has a maximum width (`chain_id` 1, `pdb_name` 3, `parent` 1,
atom/ref/rotamer-dihedral atom names 4) and with a
`"not": {"pattern": "[\\n\\r\\u2028\\u2029]"}` guard that rejects newlines,
carriage returns and Unicode line separators (U+2028/U+2029). This applies to:

* `job_spec.schema.json`: `chains[*].chain_id` and rotamers/stereoisomers
  mapping keys;
* `custom_residues.schema.json`: residue-ID mapping keys and `key` field,
  `pdb_name`, `parent`, `method`, `site`, atom `name`, `refs` items and
  `rotamer_dihedrals` atom names;
* `manifest.schema.json`: `chain_entry.chain_id` and rotamers/stereoisomers
  mapping keys, plus the optional single-chain top-level `chain_id`
  (`maxLength` 1 and the newline guard);
* `append_manifest.schema.json`: top-level `chain_id` (`maxLength` 1 and the
  newline guard);
* `rotamers.schema.json` and `stereoisomers.schema.json`: mapping keys.

Fields whose runtime loaders intentionally accept or trim arbitrary text
(`residue_files`, `output`, `manifest`, `residues`, `ccd_cache`) and
`layout`/`force_field` (matched after `strip()`, so surrounding whitespace
including newlines is accepted by both schema and loader) keep their existing
patterns.

## Draft version and validating documents

All schemas use JSON Schema **draft 2020-12**. `jsonschema` (4.x) is an
optional development/test dependency; schema tests skip gracefully when it is
not installed. Example validation in Python:

```python
import json
import jsonschema

with open(
    "PeptideConstructor/schemas/job_spec.schema.json", encoding="utf-8"
) as handle:
    schema = json.load(handle)
jsonschema.Draft202012Validator.check_schema(schema)
jsonschema.validate(document, schema)
```

## `job_spec.schema.json`

The job spec schema enforces:

* required `schema_version` equal to integer `1` and rejection of unknown
  top-level fields (integer-token caveat above);
* exactly one of `residues` or `chains` (they are mutually exclusive);
* when `chains` is used, chain-only fields live inside each chain entry and
  top-level `secondary_structure`, `cap`, `rotamers` and `stereoisomers` are
  rejected; chain entries require `chain_id` and `residues`, reject unknown
  fields, and validate `secondary_structure`, `cap`, `rotamers`,
  `stereoisomers` and a 3-number `offset` whose components each lie in
  `[-1000000, 1000000]`;
* canonical non-negative integer index keys (`^(0|[1-9][0-9]*)$`) for
  `rotamers` and `stereoisomers` (with the newline/line-separator guard);
  rotamer values are numeric arrays and stereoisomer values are `"default"`
  or `"alternate"`;
* `secondary_structure` preset names (`l`, `a`, `b`, `la`, `lb`) or a list of
  preset names and/or explicit `[phi, psi_im1]` pairs of exactly two numbers;
* types, ranges, patterns and enums for `residue_files`, `output`, `manifest`,
  `validate`, `format` (`pdb`/`mmcif`), `ccd_cache`, `ccd_offline`, `models`
  (integer >= 1), `spacing` (number in `[0, 1000000]`) and `layout`
  (`x`/`origin`, case-insensitive with surrounding whitespace; the loader
  normalizes the parsed spec to lowercase `x`/`origin`); `residue_files`
  items and `residues` token strings must contain non-whitespace characters,
  `residues` arrays and `chains` must be non-empty, and `chain_id` must be a
  single printable non-whitespace ASCII character (maxLength 1 plus the
  newline/line-separator guard);
* the optional `chemistry` object fields (`add_hydrogens`, `optimize`,
  `force_field`, `max_iters`) and its dependencies: `optimize: true` requires
  `add_hydrogens: true`, and a present `max_iters` requires `optimize: true`;
  `max_iters` is an integer in `[1, 1000000]`; `force_field` accepts
  case-insensitive `MMFF94`/`UFF` names with surrounding whitespace via the
  schema pattern (the loader defaults it to `MMFF94` and normalizes to
  uppercase). An empty `chemistry` object `{}` or
  `{"add_hydrogens": false}` is a valid no-op request: `optimize` defaults to
  `false`, RDKit is skipped, and the resulting manifest has
  `"chemistry": null`.

Constraints checked semantically by the loader/CLI/API rather than by the
schema:

* strict JSON parsing rejects duplicate object keys and non-finite numbers
  (`NaN`, `Infinity`) and requires actual integer tokens for `schema_version`,
  `cap`, `models` and `chemistry.max_iters` (JSON Schema cannot express
  these);
* residue token syntax and catalog lookup (the schema enforces non-empty
  `residues`/`chains` lists, non-whitespace token strings and the
  single-character printable-ASCII `chain_id` pattern, but not token syntax
  or chain-ID uniqueness);
* secondary-structure list length must equal the residue count, and explicit
  pairs must contain finite real numbers; the loader early-validates each
  entry as a preset or a pair of two finite reals and reports the spec path
  (`secondary_structure[i]`, `chains[i]['secondary_structure'][j]`);
* rotamers/stereoisomers index bounds, residue rotamer support and expected
  angle counts, and stereoisomer eligibility;
* `force_field` defaults to `MMFF94`; RDKit availability is checked at run
  time;
* residue-file existence/collisions, output/manifest/input path collisions,
  CCD cache/offline fetch policy and chemistry backend/force-field
  availability.

## `custom_residues.schema.json`

The custom residue schema enforces:

* top-level object with required `schema_version` integer `1` and exactly one
  of `residues` or `products` (never both), and no other top-level fields;
* residue-ID keys matching `^(?:custom:)?[A-Za-z0-9_-]+$`;
* required entry fields `pdb_name`, `parent`, `chirality`, `atoms`; optional
  `method`, `site`, `provenance`, `equivalent_to`, `key`, `rotamer_dihedrals`;
  unknown fields rejected;
* `pdb_name` pattern `^[A-Z0-9]{3}$`, excluding reserved names: the 20
  standard amino-acid PDB names, the cap names `ACE`/`NME`, and the shipped
  built-in novel product PDB names. The built-in product exclusions are
  exactly the current 384 names matching
  `^[QR](?:[0-4][0-9A-Z]|5[0-9AB])$` (`Q00`-`Q4Z`, `Q50`-`Q5B`, `R00`-`R4Z`,
  `R50`-`R5B`; names such as `Q5C` or `R5C` are not built-in and remain
  available to custom residues). `parent` is restricted to the standard L/D
  one-letter amino-acid codes and matched to `chirality` (`L` for uppercase
  parents, `D` for lowercase parents) via conditional schemas;
  `pdb_name` has `maxLength` 3 and `parent` `maxLength` 1, each with the
  newline/line-separator guard; `chirality` is an exact `enum` (`"L"`/`"D"`);
* `method`/`site` token patterns, `key` pattern and null-only `equivalent_to`;
  residue-ID keys, `key`, `method`, `site`, atom names, `refs` items and
  `rotamer_dihedrals` atom names carry the newline/line-separator guard,
  and atom/ref/rotamer-dihedral atom names have `maxLength` 4;
* atom entries require `name`, `element`, `refs`, `length`, `angle`,
  `dihedral`; reserved backbone names (`N`, `CA`, `C`, `O`, `OXT`) are
  rejected for side-chain atoms, `refs` is exactly three distinct atom name
  strings, and geometry ranges are `length` in `[0.5, 3.5]`, `angle` in
  `[30, 180]`, `dihedral` in `[-360, 360]`;
* `element` is an enum of the 117 recognized non-hydrogen chemical element
  symbols in any letter case (442 strings; for example `C`, `c`, `Cl`, `cl`,
  `CL`, `Og`, `og`). Unknown symbols (`Qq`, `Xx`, `Zz`, `Hh`, ...) and
  hydrogen isotopes (`H`, `h`, `D`, `d`, `T`, `t`) are rejected; the loader
  canonicalizes accepted symbols to uppercase;
* `rotamer_dihedrals` entries are four distinct atom-name strings;
* `provenance` is a JSON object (the loader additionally enforces string keys
  and recursively finite JSON-safe values).

Constraints checked semantically by `ResidueCatalog`/`load_custom_residues`:

* strict JSON parsing rejects duplicate keys and `NaN`/`Infinity` numbers;
  `schema_version` must be an actual JSON integer token (see caveat above);
* residue-ID normalization (`MYRES` and `custom:MYRES` normalize to the same
  ID), uniqueness within a file and across loaded files, and `key` field
  equality with the normalized residue ID;
* `pdb_name` collisions with other custom residues (standard/cap/built-in
  collisions are now rejected by the schema as well as the loader);
* atom names must be unique (reserved backbone names are rejected by the
  schema); `refs` must refer to distinct already-placed backbone/earlier atoms
  (either a complete self-contained side chain or a parent delta adding new
  atoms only, with special handling for parent `g`);
* placement-tree cycles and `rotamer_dihedrals` ancestry/reference rules
  (acyclic parent bond oriented from backbone outward, `A` on the `B` side and
  `D` downstream of `C`, and no ring bonds);
* provenance values must be JSON-safe and finite.

## `manifest.schema.json`

The manifest schema covers both emitted top-level shapes:

* **Single-chain manifest** (including legacy one-letter sequences and
  single-chain builds with `models > 1`): top-level `residues`, `cap`,
  `secondary_structure`, `rotamers`, `stereoisomers`, `models`, `spacing`,
  `layout`, `format`, `output`, `catalog`, `validation`, `chemistry`, and an
  optional single `chains` entry for multi-model single-chain builds. It also
  accepts optional top-level `chain_id` (a single printable non-whitespace
  ASCII character `^[!-~]$`, `maxLength` 1 plus the newline/CR/U+2028/U+2029
  guard; emitted by current builds as `"A"` by default or the `--chain-id`
  value) and optional `position_base` constrained to integer `0`;
* **Multi-chain manifest**: top-level `input` list and `chains` entries (each
  with `chain_id`, `input`, `cap`, `secondary_structure`, `rotamers`,
  `stereoisomers`, `offset`, `residues`), plus the shared settings,
  `catalog`, `validation` and `chemistry` fields, and optional top-level
  `position_base` constrained to integer `0`. Multi-chain manifests have no
  top-level `chain_id`; each chain entry carries its own guarded `chain_id`.

Current runtime manifests always emit `chain_id` for single-chain builds
(including non-`A` `--chain-id` builds) and `position_base: 0` for both
single-chain and multi-chain builds. The schema keeps `chain_id` and
`position_base` optional so manifests emitted by earlier versions remain
schema-valid. Schema validation does not check cross-field consistency: for
example, that a single-chain manifest's `chain_id` matches the chain used in
validation annotations or the generated PDB header, that `chains[0].chain_id`
equals top-level `chain_id` for multi-model single-chain builds, or that
residue `position` values are actually contiguous 0-based indices (the schema
only requires non-negative integers for `position` and const `0` for
`position_base`; the runtime always emits 0-based positions while PDB
residue numbers and `USER` headers remain 1-based).

It also describes:

* manifest residue entries (required `position`, `input_key`, `resolved_key`,
  `kind`, `pdb_name`, `chirality`, `parent`, `method`, `site`,
  `equivalent_to`, `provenance`, plus optional `stereoisomer: "alternate"`);
  `position` is an integer >= 0 whose base is documented by `position_base:
  0`; chain entry `chain_id` has `maxLength` 1 plus the newline guard, and
  rotamers/stereoisomers mapping keys carry the newline guard; the optional
  single-chain top-level `chain_id` likewise has `maxLength` 1 plus the
  newline guard;
* single/multi-model and per-chain validation payloads: `ok` may be `null`
  when validation was skipped or no report exists, issues include
  `severity`, `code`, `residue_id`, `message`, `value`, `expected` and optional
  `chain_id`/`model_id`; nested `chains`, `models`, `interchain_clashes`
  variants are accepted;
* the optional `chemistry` payload (`backend`, `add_hydrogens`, `optimize`,
  `force_field`, `max_iters`, `reports`, plus single-report top-level fields
  such as `rdkit_version`, `model_id`, `chain_id`, counts, energies,
  `converged`, `optimization_return_code`, `restriction`, `notes`), and `null`
  when chemistry post-processing was not requested or the request was a no-op
  (`chemistry: {}` / `{"add_hydrogens": false}`); active payloads require
  `reports` with at least one entry and `max_iters` is `null` or an integer in
  `[1, 1000000]`;
* normalized settings emitted by the runtime: `layout` is exactly `"x"` or
  `"origin"` (lowercase), `spacing` is a number in `[0, 1000000]`, and chain
  `offset` is `null` or three numbers each in `[-1000000, 1000000]`;
* validation issue `code` is an open-ended string (no enum), so new validation
  issue codes require no schema update; `severity` is `"error"` or
  `"warning"`; rotamers and stereoisomers use the same canonical mapping
  shapes as the job spec;
* flexible catalog metadata: `catalog` may be `{}` (fallback) or the full
  `ResidueCatalog.catalog_info()` object, including CCD configuration and
  resolved CCD entries with arbitrarily nested provenance/chem_comp_metadata;
  those nested metadata objects allow additional properties.

Semantic/runtime facts not enforced by the schema: coordinate and validation
results themselves, catalog hashes/counts, actual CCD cache contents, and
cross-field consistency between requested chemistry options and report values
(only their types and nullable shapes are enforced). Likewise the schema
does not enforce `chain_id`/`position_base` emission for legacy-compatible
documents or cross-field consistency of chain annotations.

## `append_manifest.schema.json`

This schema describes the JSON manifest emitted by `PCcli append --manifest
FILE` for append, prepend (`--terminus N`) and internal insertion
(`--insert-after RESNUM`) operations. It is an output-only schema (no runtime
loader parses append manifests back), and it enforces:

* a strict top-level object (`additionalProperties: false`) with all required
  fields:
  * `schema_version`: integer const `1`;
  * `tool_version`: non-empty string (currently `"0.2.1"`);
  * `command`: string const `"append"`;
  * `action`: enum `"append"`, `"prepend"` or `"insert"`;
  * `input`, `output`: non-empty strings;
  * `format`: enum `"pdb"` or `"mmcif"`;
  * `model_id`: integer >= 0 (0-based selected model index);
  * `chain_id`: single printable non-whitespace ASCII character
    (`^[!-~]$`, `maxLength` 1, plus newline/CR/U+2028/U+2029 guard);
  * `sequence`: non-empty array of non-empty strings (the resolved added
    residue tokens);
  * `input_sequence`: non-empty string (the raw `-s/--sequence` value);
  * `residue_count`: integer >= 0;
  * `insert_after`: integer or `null`;
  * `terminus`: `"C"`, `"N"` or `null`;
  * `preserve_oxt`: boolean;
  * `header_mode`: enum `"preserve"`, `"drop"` or `"rewrite"`;
  * `in_place`: boolean;
  * `catalog`: JSON object (additional properties allowed; catalog metadata
    from the same `catalog_info` payload as build manifests);
  * `validation`: `null` or a strict validation payload object;
* the nested validation payload (`oneOf` `null` or object,
  `additionalProperties: false`): required `ok` (boolean or `null`), `errors`
  (integer >= 0), `warnings` (integer >= 0) and `issues` (array). Each issue
  is a strict object with required `severity` (`"error"`/`"warning"`),
  `code` (open-ended string), `residue_id` (integer or `null`), `message`
  (string), `value` (number or `null`), `expected` (number or `null`) and
  optional `chain_id` (string or `null`) and `model_id` (integer or `null`).
  `validation` is `null` when `--no-validate` skips validation; otherwise it
  carries `{ok, errors, warnings, issues}` without the build manifest's
  multi-chain/model decompositions.

Constraints checked semantically by `PCcli append` rather than by this
schema (absorbed into the schema only as basic types/enums):

* path collision and in-place identity checks (`-o`/`--output` versus input,
  manifest, `--residue-file`, `--rotamers`, `--stereoisomers`; in-place
  same-file identity rules);
* input/output format inference from suffixes, explicit `--input-format` and
  `--format` precedence, and `--format`/`--input-format` case normalization;
* cross-field consistency between options and emitted fields: insertion emits
  `terminus: null` and `insert_after` set to the anchor number, while
  append/prepend emit `insert_after: null` and `terminus: "C"`/`"N"`;
  `in_place` is `true` only when output and input name the same file;
  `header_mode` reflects the selected `--preserve-header`/`--no-preserve-header`/
  `--rewrite-header` choice; `sequence` and `residue_count` reflect the parsed
  added tokens; `preserve_oxt` reflects the `--preserve-oxt`/
  `--no-preserve-oxt`/default (and is ignored for N prepends);
* actual residue geometry/extension results, validation issue contents and
  counts, catalog/CCD cache contents, and whether writing succeeded (a
  manifest is emitted only after the output/manifest pair is prepared and
  validation passes or is skipped; `--fail-on-warnings` prevents writing).

The schema does not enforce that `terminus`/`insert_after`/`action` are
mutually consistent, or that `residue_count` equals `len(sequence)`, because
JSON Schema cannot express those cross-field relationships; the runtime
emitter is authoritative.

## `rotamers.schema.json` and `stereoisomers.schema.json`

Both files describe a JSON object mapping canonical index strings
(`^(0|[1-9][0-9]*)$`, plus the newline/line-separator guard) to:

* `rotamers`: an array of numbers (angles in degrees);
* `stereoisomers`: `"default"` or `"alternate"`.

Semantic rules enforced by the strict file loaders (`load_rotamers_file`,
`load_stereoisomers_file`) and API/CLI validation, but not expressible in JSON
Schema: duplicate JSON keys and non-finite numbers are rejected, and the
mapping is validated against the actual sequence (index bounds, rotamer
support/angle counts, stereoisomer eligibility).

## Examples and tests

Representative real job specs, custom residue files, manifests (single-chain,
multi-model, multi-chain, CCD/custom/stereoisomer/chemistry variants),
rotamers/stereoisomers documents and negative cases are constructed and
validated against these schemas in `tests/test_architecture_round2.py`.
Real build manifests generated by `PCcli build` (single-chain with default
`A` and non-`A` `--chain-id`, multi-chain, no-validate, no-op and active
chemistry) are checked against `manifest.schema.json` (including the
`chain_id`/`position_base` additions and negative `position_base`/`chain_id`
cases) in `tests/test_cli_ux_build.py`. Real `PCcli append` manifests for
append, prepend (`--terminus N`), insert (`--insert-after`), in-place,
no-validate, `--preserve-header`/`--no-preserve-header`/`--rewrite-header`
and `--no-preserve-oxt` modes are checked against
`append_manifest.schema.json`, together with schema negative cases, in
`tests/test_cli_ux_append.py`.
The round-2 schema tightening and architecture/CLI checks (coordinate and
iteration maxima, integer-token caveat, heavy-element enum exactness,
reserved-PDB-name exclusions, real chemistry no-op/active manifests,
`show` completeness, doctest examples and warning wording) live in
`tests/test_schema_arch_round2.py`.
The trailing-newline anchoring, `show` rotamer-source/error wording, C1
header rejection and final coordinate-bound regression checks live in
`tests/test_api_show_schema_round2.py`.
Additional CLI integration examples live in `tests/test_cli_extensions.py`,
`tests/test_cli_wave2.py` and `tests/test_stereo_chemistry_integration.py`.
The CLI UX contract tests (`tests/test_cli_ux_parser.py`,
`tests/test_cli_ux_build.py`, `tests/test_cli_ux_append.py`,
`tests/test_cli_ux_validate_list.py`, `tests/test_cli_ux_misc.py`) also
exercise warning streams, error wording, completion scripts and JSON
payload/error-envelope behavior. `jsonschema` remains an optional test
dependency; schema assertions skip when it is not installed.
