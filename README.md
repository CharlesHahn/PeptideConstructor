# PeptideConstructor: A simple Python library to generate model (DL-) peptides with different secondary structure.


[![PyPI version](https://badge.fury.io/py/PeptideConstructor.svg)](https://badge.fury.io/py/PeptideConstructor)
![PyPI - Downloads](https://img.shields.io/pypi/dm/PeptideConstructor)
![PyPI - License](https://img.shields.io/pypi/l/PeptideConstructor)

![cover](./cover.png)


## Still working on this:

- [x] add D amino acids support
- [x] add command-line interface support (build/append/validate/list/show, modified and custom residues, JSON spec and manifest)
- [x] add support of more amino acids (built-in modified-residue library: 39 parents and 20 methods → 390 products; 38 productive parents, glycine has no side-chain product; see Modified residue library)
- [x] add support of adding amino acids to existing protein
- [ ] add energy minimization or conformation optimization support
- [ ] further more, add DNA/RNA support

## Installation

You can easily install PeptideConstructor with pip:

```
pip install PeptideConstructor
```

or just clone this repo and run:

```
python setup.py build
python setup.py install
```

PeptideConstructor has two required dependencies:
- `Biopython` for PDB IO.
- `Numpy` for coordinates calculation.

## Command line interface (PCcli)

After installation, the `PCcli` command can be called from your terminal. It
builds single-chain (DL-)peptide PDB models, appends residues to an existing
chain, validates structures and inspects the modified-residue library.
Invocations without a subcommand default to `build`, so the historical
`PCcli -s ... -o ...` usage keeps working.

```
PCcli --help            # root help (bare `PCcli` also prints it and exits 0)
PCcli --version         # prints "PCcli 0.2.1"
PCcli COMMAND --help    # help for a subcommand
```

| Command | Purpose |
|---|---|
| `build` | Build a peptide PDB from a sequence or a JSON job spec (default command) |
| `append` | Append residues to the C terminus of an existing PDB chain |
| `validate` | Validate geometry and stereochemistry of a PDB structure |
| `list` | List, filter or search modified-residue library entries |
| `show` | Show details of one standard, library, alias or custom residue key |

Quick start:

```
PCcli -s AKSK -o standard.pdb
PCcli -s A,S:phosphorylation,K -o modified.pdb
PCcli build -s A,S:phosphorylation,K -o modified.pdb --cap 1 --ss a,b,l
PCcli -s A,custom:MYRES,K --residue-file my_residues.json --manifest build.json -o custom.pdb
PCcli list --method phosphorylation
PCcli show S:phosphorylation
PCcli validate modified.pdb -s A,S:phosphorylation,K
PCcli append -i in.pdb -o out.pdb -s S:phosphorylation,K
PCcli build --spec job.json
```

The input files `my_residues.json` and `job.json` are described in the
Custom residue files and JSON job spec sections below.

### Legacy usage

The historical invocation syntax is accepted unchanged:

```
PCcli -s AaDdKSQym -o test.pdb
```

which generates a `test.pdb` file in the current working directory, containing
a peptide with the sequence `AaDdKSQym`. Uppercase letters indicate L amino
acids and lowercase letters indicate D amino acids.

Secondary structure and capping can also be applied through `PCcli`:

```
PCcli -s AaDdKSQym -o test.pdb -ss a -cap 1
```

**parameters** :

- `-s` / `--sequence` : peptide sequence. A letters-only value is read as a
  legacy one-letter sequence (uppercase = L, lowercase = D); library and
  custom tokens are described under Sequence syntax below.
- `-o` / `--output` : output PDB file name
- `-ss` / `--ss` / `--secondary-structure` : (optional) secondary structure:
  - `l` for no secondary structure assignment (default)
  - `a` for alpha helix
  - `b` for beta sheet
  - `la` for left hand helix
  - `lb` for mirror inverted beta sheet

  One preset applies to every residue. A comma- or whitespace-separated list
  (for example `-ss a,b,l`) provides one preset per input residue; explicit
  `(phi, psi_im1)` pairs are accepted only in a `--spec` file.
- `-cap` / `--cap` : (optional) capping:
  - `0` for no capping (default)
  - `1` for capping (`ACE` at the N terminal and `NME` at the C terminal)
  - `2` for adding only `ACE` to the N terminal
  - `3` for adding only `NME` at the C terminal

Legacy invocations keep the historical `USER  Sequence : ...` and
`USER  generated at ...` header format (the `Sequence` line is not wrapped to
80 columns; both historical lines end with a trailing space before the
newline), the historical PDB layout and success message. Coordinates for
standard Lys, Tyr, Trp and Leu now follow the corrected parent side-chain
geometry (see Scientific notes), and capped D-peptide terminal ψ follows the
correction described under Capping.

Peptides can also be generated programmatically. See the `examples/` directory
for more examples of generating peptides in code, and see
[PeptideBuilder](https://github.com/clauswilke/PeptideBuilder) for more
information.

### Sequence syntax (`-s/--sequence`)

`build`, `append` and `validate` share the same sequence parser; a spec file's
`residues` string follows the same rules.

- **Leading and trailing whitespace is stripped before legacy detection.**
  After stripping, if the whole value contains only ASCII letters (no comma,
  space or colon), it stays in legacy one-letter mode: each character is a
  standard L residue (uppercase) or D residue (lowercase). For example,
  `-s SEP` builds S-Glu-Pro and is **not** interpreted as the CCD component
  `SEP`; a bare letters-only `-s ACE` builds Ala-Cys-Glu and `-s NME` builds
  Asn-Met-Glu (the token-level `ACE`/`NME` rejection below applies only when
  the value is parsed into tokens, e.g. `-s A,ACE`). A trailing newline such
  as `$'A\n'` is stripped and builds one Ala; an internal newline such as
  `"A\nK"` makes the value non-letters-only, so it is split into the two
  standard tokens `A` and `K`. Whitespace-only values are rejected.
- **Legacy letters are validated one by one.** An invalid letter reports its
  1-based position and suggestions like any token; for example `-s AB` fails
  with `invalid residue token 'B' at position 2`.
- **Any other value is split on commas and/or whitespace into tokens.**
  Comma-separated tokens need no shell quoting (`-s A,S:phosphorylation,K`);
  whitespace-separated tokens must be quoted (`-s "A S:phosphorylation K"`).
  Each token must be one of:
  - a single letter: standard L/D amino acid (`A` = L-Ala, `a` = D-Ala);
  - a built-in library key `parent:method`, e.g. `S:phosphorylation` (L) or
    `s:phosphorylation` (D); the six aliases such as `N:deamidation` are also
    accepted;
  - `custom:<ID>` for a custom residue loaded with `--residue-file`;
  - `ACE`/`NME` tokens are rejected when the value is parsed into tokens
    (for example `-s A,ACE` or a token list in a spec): caps are controlled
    with `--cap`;
  - `ccd:<ID>` is explicitly rejected: the CCD residue provider is not
    available in this version; use a built-in key or `--residue-file` with
    `custom:<ID>`;
  - a multi-letter token without `:` is rejected with an explanation that a
    bare letters-only string is a legacy one-letter sequence and custom
    residues require the `custom:` prefix.
- Empty or separator-only sequences are rejected. Unknown keys (including
  invalid legacy letters) report the 1-based token position and suggestions
  (for example `did you mean 'S:phosphorylation'?`). A `custom:<ID>` key
  without a file defining it includes a hint to pass `--residue-file`; a
  missing residue file is reported as a file-not-found error.
- In a `--spec` file, `residues` may also be a JSON list of residue tokens;
  surrounding whitespace is stripped from each token and empty tokens are
  rejected.

### `build`

`build` is also the default when no subcommand is given.

| Option | Description |
|---|---|
| `-s`, `--sequence SEQ` | legacy one-letter sequence or comma/whitespace-separated residue tokens; required unless supplied by `--spec` |
| `-o`, `--output FILE` | output PDB path; required unless supplied by `--spec` |
| `-cap`, `--cap {0,1,2,3}` | capping mode (default `0` unless supplied by `--spec`) |
| `-ss`, `--ss`, `--secondary-structure SS` | one preset for all residues, or one comma/whitespace-separated preset per input residue (e.g. `a,b,l`); numeric `(phi, psi_im1)` pairs only via `--spec` |
| `--residue-file FILE` | JSON custom-residue file; repeatable |
| `--spec FILE` | JSON job spec (schema version 1) |
| `--manifest FILE` | write a JSON manifest describing the build |
| `--no-validate` | skip automatic validation before writing output |

`--spec` and `-s/--sequence` are mutually exclusive. Explicit CLI flags
override the corresponding spec fields (`-o`, `--cap`, `--ss`, `--manifest`,
`--no-validate`); CLI `--residue-file` paths are combined with the spec's
`residue_files` and deduplicated by file identity (same path spelling,
relative path, symlink or hard link; genuinely different files defining the
same ID still error). The overall defaults are `cap` 0 and secondary structure
`"l"`; a missing output path is an error. Relative paths (including paths
inside a spec file) are resolved as given relative to the current working
directory, not relative to the spec file's directory.

#### JSON job spec (`--spec`)

A spec file is a JSON object with `schema_version: 1` and these fields:

| Field | Description |
|---|---|
| `schema_version` | required, must be the integer `1` |
| `residues` | required; a string parsed with the same auto-detect/token rules as `-s`, or a JSON list of residue tokens; list tokens are stripped of surrounding whitespace and empty tokens are rejected |
| `secondary_structure` | optional; one preset string, or a list with one entry per input residue (caps excluded) whose entries are preset strings (`l`, `a`, `b`, `la`, `lb`) or explicit `[phi, psi_im1]` pairs of finite real numbers (booleans and strings rejected) |
| `cap` | optional real integer `0`–`3` (default `0`; booleans rejected) |
| `residue_files` | optional list of custom-residue file paths |
| `output` | optional non-empty output PDB path; required overall if `-o` is not given |
| `manifest` | optional non-empty manifest path |
| `validate` | optional boolean, default `true` |

Spec parsing is strict: duplicate JSON keys at any nesting level, non-finite
constants (`NaN`, `Infinity`, `-Infinity`), overflowing floats (for example
`1e999`), invalid UTF-8, malformed JSON, a missing spec file, unknown fields,
a missing or unsupported `schema_version` and wrong field types are all
rejected with the spec path and exit code 1. Explicit CLI flags override the
spec as noted above; `--no-validate` cannot turn validation back on when the
spec sets `"validate": false`. In the manifest, `input` preserves the supplied
value (including surrounding whitespace), while per-residue `input_key`
values are stripped.

Example `job.json`:

```json
{
  "schema_version": 1,
  "residues": "A,S:phosphorylation,K",
  "secondary_structure": ["a", "b", [-60.0, -50.0]],
  "cap": 1,
  "output": "spec_build.pdb",
  "manifest": "spec_build.json",
  "validate": true
}
```

#### Validation before writing

Build validation is on by default:

- clean structure: no extra output, and the historical success message is
  unchanged;
- warnings only: the full validation report summary is printed to stderr and
  the output (and manifest, if requested) is still written;
- errors: the summary is printed to stderr and **no output and no manifest**
  are written (exit code 1).

`--no-validate` (or `"validate": false` in a spec) skips validation. Skipped
validation is recorded in the manifest with `validation.ok` set to `null`,
zero error/warning counts and an empty `issues` list. Validation is strictly
geometric; see Scientific validation below.

#### Output header and PDB writing

For legacy input (a letters-only string) or a token list containing only
standard one-letter tokens, the historical header is kept:

```
USER  Sequence : 1A-2K-3S-4K
USER  generated at 2026-12-18 14:00:22
```

These two historical lines each end with a single trailing space before the
newline (not visible in the block above), and the `Sequence` line is **not**
wrapped to 80 columns. Only the extended `Residues`/`Map` records described
next are wrapped.

For extended input (any library, alias or custom token), `PCcli` writes a
`Residues` record and a `Map` record instead; caps are included in the
position numbering:

```
USER  Residues : 1A-2S:phosphorylation-3K
USER  Map : 2=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)
USER  generated at 2026-12-18 14:00:22
```

Map entries are separated by `; `. Alias and custom entries look like
`1=N:deamidation(ASP,alias_of=D)` and
`2=custom:MYRES(MYR,parent=K,method=custom,site=NZ)`. Long `Residues` and
`Map` records are wrapped so that every line is at most 80 columns;
continuation lines repeat the `USER  Residues : ` or `USER  Map : ` prefix.
`PCcli` refuses to write a `USER` record containing embedded control
characters.

The PDB body is produced by `Bio.PDB.PDBIO`. The output file is written
atomically (same-directory temporary file plus `os.replace`). Newly created
output/manifest files get mode `0o666 & ~umask`; when overwriting an existing
regular file, its mode is preserved. Output and manifest paths ending in a
directory separator are rejected (no file is created), existing directory
targets are rejected, and parent directories must already exist. If the output
path is a symlink, the symlink itself is replaced by a new regular file (the
symlink target is left untouched) and the replacement gets the default mode;
the path-collision guard resolves real paths conservatively. The guard refuses
(exit code 1) when `output` and `manifest` are the same file or when
`output`/`manifest` resolves to the `--spec` file or any `--residue-file`, so
input files are never overwritten. The output and manifest are each written
atomically, but not as one transaction across both files.
The success message is printed to stdout and keeps the legacy style in both
modes, using capped labels joined by `-`, for example:

```
==> Peptide 1A-2S:phosphorylation-3K has been generated and saved to modified.pdb.
```

#### Manifest (`--manifest`)

`--manifest FILE` writes an optional JSON manifest atomically after the output
file, only when validation does not report errors (or validation is skipped).
It contains:

- `schema_version`: `1`; `tool_version`: `"0.2.1"`.
- `input`: the sequence value as supplied (string or token list, including
  surrounding whitespace).
- `residues`: one object per input residue, with `position` (0-based input
  index), `input_key`, `resolved_key`, `kind` (`standard`, `library`, `alias`
  or `custom`), `pdb_name`, `chirality`, `parent`, `method`, `site`,
  `equivalent_to` and `provenance`. Standard entries have `parent`, `method`,
  `site`, `equivalent_to` and `provenance` set to `null`; alias entries carry
  their metadata, for example `N:deamidation` has `kind: "alias"`,
  `resolved_key: "D"`, `pdb_name: "ASP"`, `parent: "N"`,
  `method: "deamidation"`, `site: "ND2"` and `equivalent_to: "D"`; novel
  library and custom entries carry their spec metadata.
- `cap`, `secondary_structure` and `output` as used for the build.
- `catalog`: catalog metadata from `catalog_info`, including `schema_version`,
  `generated_at`, `sha256`, `sources` (built-in data metadata and custom file
  list), `builtin_counts` (`parents`: 39, `methods`: 20, `products`: 390,
  `novel`: 384, `aliases`: 6), `custom_count`, `custom_keys` and
  `custom_files`.
- `validation`: `{ok, errors, warnings, issues}`; `errors` and `warnings` are
  counts, and `issues` entries have `severity`, `code`, `residue_id`,
  `message`, `value` and `expected`. Issue numeric values are finite,
  JSON-safe Python floats/ints (non-finite values become `null`). When
  validation is skipped, `ok` is `null`, the counts are 0 and `issues` is
  empty.

Abridged manifest example for a build with
`-s A,S:phosphorylation,K -o modified.pdb --manifest build.json` (the
`residues` list and `catalog.sources` are shortened here):

```json
{
  "schema_version": 1,
  "tool_version": "0.2.1",
  "input": "A,S:phosphorylation,K",
  "residues": [
    {
      "position": 0,
      "input_key": "A",
      "resolved_key": "A",
      "kind": "standard",
      "pdb_name": "ALA",
      "chirality": "L",
      "parent": null,
      "method": null,
      "site": null,
      "equivalent_to": null,
      "provenance": null
    },
    {
      "position": 1,
      "input_key": "S:phosphorylation",
      "resolved_key": "S:phosphorylation",
      "kind": "library",
      "pdb_name": "Q3W",
      "chirality": "L",
      "parent": "S",
      "method": "phosphorylation",
      "site": "OG",
      "equivalent_to": null,
      "provenance": {
        "mode": "ccd_reference",
        "reference": "SEP",
        "notes": "..."
      }
    }
  ],
  "cap": 0,
  "secondary_structure": "l",
  "output": "modified.pdb",
  "catalog": {
    "schema_version": 1,
    "generated_at": "2026-12-18",
    "sha256": "...",
    "sources": {},
    "builtin_counts": {
      "parents": 39,
      "methods": 20,
      "products": 390,
      "novel": 384,
      "aliases": 6
    },
    "custom_count": 0,
    "custom_keys": [],
    "custom_files": []
  },
  "validation": {
    "ok": true,
    "errors": 0,
    "warnings": 0,
    "issues": []
  }
}
```

### `append`

```
PCcli append -i INPUT.pdb -o OUTPUT.pdb -s SEQ [--residue-file FILE ...]
             [--chain A] [--preserve-oxt | --no-preserve-oxt]
             [-ss SS] [--validate]
```

- `-i` / `--input` (required) : existing PDB file to extend.
- `-o` / `--output` (required) : output PDB file; may equal `--input` for an
  atomic in-place update, but may not equal a `--residue-file` (path collision
  refused). It follows the same atomic-write mode, trailing-separator and
  symlink policy as `build`.
- `-s` / `--sequence` (required) : residues to append, using the same unified
  parser as `build`. Caps are not accepted as sequence tokens; a bare `-s
  NME` is the legacy sequence Asn-Met-Glu (see Sequence syntax).
- `--residue-file` (repeatable) : JSON custom-residue files.
- `--chain` : chain to extend (default `A`).
- `--preserve-oxt` / `--no-preserve-oxt` : mutually exclusive; the default is
  to preserve `OXT` (`--preserve-oxt`). `OXT` handling follows the same rules
  as the Python API: the old terminus loses its `OXT` (it becomes internal)
  and, if the old terminus had an `OXT` and preservation is enabled, a new
  `OXT` is placed on the new terminus; if the old terminus had none, none is
  added.
- `-ss` / `--ss` / `--secondary-structure` : presets for the appended
  residues: one preset for all appended residues or one per appended residue
  (e.g. `--ss a,b`). Numeric `(phi, psi_im1)` pairs are not accepted here.
- `--validate` : opt-in validation of the resulting whole chain (off by
  default).

The existing chain's **current C-terminal residue must be one of the 20
standard amino acids** (with backbone `N`, `CA`, `C`, `O`); appending to an
`ACE`/`NME` cap, a hetero residue or an incomplete residue is rejected by the
same rules as the Python API. Appended residues may be standard, library,
alias or custom keys. Appending to a recognized library or custom terminal
residue gives an explicit error, for example:

```
error: cannot append to C-terminal modified residue Q3W (library key 'S:phosphorylation', parent S): only the 20 standard amino acids can be extended; replace the terminal residue with a standard amino acid or extend a chain ending in one
```

For custom terminal residues the message follows the same pattern with the
custom PDB name and `(custom key 'custom:MYRES', parent K)`. The output PDB is
written atomically from `Bio.PDB.PDBIO`. Input PDB `USER` headers are not
restored by `PDBIO`, so the output contains the structure only. Output parent
directories must exist and trailing path separators are rejected. Success is
reported on stdout as `Appended N residue(s) -> OUTPUT`.

With `--validate`, the whole chain is validated before writing: errors print
the validation report summary to stderr, no output is written and the exit
code is 1; warnings print the summary to stderr and writing continues. No
sequence is passed to validation, so sequence/chirality are not checked, but
recognized library and custom residues are validated using the catalog (pass
`--residue-file` for custom residues).

### `validate`

```
PCcli validate INPUT.pdb [-s SEQ] [--residue-file FILE ...] [--json]
                         [--fail-on-warnings] [--chain A] [--model 0]
```

- `INPUT` : positional PDB file to validate.
- `-s` / `--sequence` (optional) : expected uncapped sequence in structure
  order (`ACE`/`NME` caps are excluded), using the same unified parser as
  `build` (legacy one-letter string or token list). Built-in aliases are
  supported automatically, and custom residues (`custom:<ID>`) are supported
  when their `--residue-file` is supplied.
- `--residue-file` (repeatable) : JSON custom-residue files.
- `--json` : print only a machine-readable JSON object.
- `--fail-on-warnings` : exit 1 when warnings are present (errors always exit
  1).
- `--chain` : chain to validate (default `A`).
- `--model` : model index to validate (default `0`).

Without `-s`, sequence and chirality are not checked, but recognized library
and custom residues are still validated for backbone geometry and side-chain
atoms. With `-s`, residue count, residue identity (PDB name), CA chirality and
aliases are checked as described in Scientific validation.

Non-finite atom coordinates (NaN/Infinity) are reported as
`non_finite_coordinate` errors: affected residues are skipped for geometry,
chirality and clash warnings, the report is invalid and the exit code is 1.

Human-readable output is printed to stdout. A clean structure prints
`Validation OK: 0 errors, 0 warnings`; otherwise the report summary is
printed, for example:

```
Validation: 1 error(s), 0 warning(s).
- [error] sequence_mismatch @ structure: Sequence has 3 residue(s) but the structure has 2 residue(s)
```

`--json` prints only this JSON object to stdout:

```json
{
  "ok": true,
  "summary": "Validation OK: 0 errors, 0 warnings",
  "errors": 0,
  "warnings": 0,
  "issues": []
}
```

`errors` and `warnings` are counts; each `issues` entry has fields `severity`,
`code`, `residue_id`, `message`, `value` and `expected`; numeric values are
finite JSON-safe Python floats/ints or `null`. `ok` follows the Python API
semantics (no errors), so under `--fail-on-warnings` the report may have
`"ok": true` while the process exits 1 because warnings are present. Exit code
is 0 for clean or warning-only reports (unless `--fail-on-warnings` is set)
and 1 for errors or warnings with `--fail-on-warnings`.

### `list`

```
PCcli list [--parent KEY] [--method METHOD] [--search TEXT]
           [--format {table,json,csv}] [--residue-file FILE ...]
```

- With no filters and the default `table` format, `PCcli list` prints a compact
  overview rather than 390 rows: built-in counts (390 products, 384 novel, 6
  aliases), 39 parents (20 L + 19 D), 20 methods, the six aliases, any loaded
  custom count/keys and usage hints.
- `--parent KEY` filters by exact parent key (e.g. `S` or `s`);
  `--method METHOD` filters by exact method key. `--search TEXT` performs a
  case-insensitive substring search across key, `pdb_name`, parent, method,
  site and string provenance values. An empty or whitespace-only `--search`
  text is an error (exit 1).
- With filters and `table` format, columns are `KEY`, `PDB`, `PARENT`,
  `CHIRALITY`, `METHOD`, `SITE` and `MODE/EQ` (showing `alias-><standard key>`,
  `custom` or a non-user custom provenance mode for custom entries, and the
  provenance mode such as `template` or `ccd_reference` for novel built-in
  products), followed by the matching count. Built-in aliases display
  `alias-><standard>` rather than `standard_alias`; `standard_alias` appears
  only in provenance metadata, the CSV `provenance_mode` column and search
  text. No matches prints `No matching residues.` and exits 0.
- `--format json` prints only a JSON list (all entries when no filters are
  given); custom entries include `"source": "custom"`.
- `--format csv` prints only CSV with header
  `key,pdb_name,parent,chirality,method,site,equivalent_to,source,provenance_mode`;
  `source` is `builtin` or `custom`. With no filters, JSON and CSV include all
  entries (including loaded custom entries).
- `--residue-file` (repeatable) includes custom residue entries in the
  listing/search.

Table and CSV display fields replace control characters with spaces.

### `show`

```
PCcli show KEY [--json] [--residue-file FILE ...]
```

`KEY` may be a standard one-letter key (e.g. `A`; `ACE` and `NME` also resolve
as standard keys), a built-in library key (`S:phosphorylation`), an alias
(`N:deamidation`) or a custom key (`custom:MYRES`) loaded with
`--residue-file`. Human-readable output prints labelled fields: for standard
keys `Key`, `Type`, `PDB name`, `Chirality`; for aliases `Key`, `Type`,
`PDB name`, `Chirality`, `Parent`, `Method`, `Site`, `Equivalent`,
`Provenance`; and for novel/custom residues `Key`, `Type`, `Source`,
`PDB name`, `Parent`, `Chirality`, `Method`, `Site`, `Equivalent`,
`Provenance`, `Backbone` and the atom list. Human output replaces control
characters in displayed fields with spaces. With `--json`, only the
machine-readable JSON object is printed:

- standard: `{"key": ..., "kind": "standard", "pdb_name": ..., "chirality": ...}`;
- alias: includes `"kind": "alias"`, `pdb_name`, `chirality`, `parent`,
  `method`, `site`, `equivalent_to`, `provenance` and a `standard` subobject
  with `key`, `pdb_name` and `chirality`;
- novel library or custom residue: top-level keys `key`, `source`, `pdb_name`,
  `parent`, `chirality`, `method`, `site`, `atoms`, `provenance`,
  `equivalent_to`, where `source` is `builtin` or `custom` and each atom is
  `{name, element, refs, length, angle, dihedral}`.

Unknown keys exit 1 with a concise message and suggestions, for example:

```
error: unknown residue key 'S:phosphorilation'; did you mean 'S:phosphorylation'? (other close matches: 's:phosphorylation', 'C:phosphorylation')
```

`ccd:` keys are reserved and rejected with an explicit message; an unknown
`custom:<ID>` key includes a hint to supply `--residue-file`.

### Custom residue files (`--residue-file`)

`--residue-file FILE` (repeatable) attaches user-defined modified residues to
`build`, `append`, `validate`, `list` and `show`; multiple files are combined.
Paths are resolved as given relative to the current working directory.
Repeated references to the same file are deduplicated by resolved file
identity (relative spellings, symlinks and hard links), keeping the first
spelling in `catalog.custom_files`; genuinely different files defining the
same custom ID or PDB name are rejected.

The file must be a JSON object with `schema_version: 1` and exactly one of
`residues` (canonical) or `products` (built-in-style synonym). Unknown
top-level keys, missing or unsupported `schema_version`, malformed JSON,
duplicate JSON keys at any nesting level, invalid UTF-8, and non-finite or
overflowing numbers anywhere (`NaN`, `Infinity`, `-Infinity`, `1e999`, ...)
are rejected with the file path in the error message. A missing file raises
`FileNotFoundError`; unreadable paths (directories, permission errors and
other `OSError`s) are reported as `ValueError` with path context. In `PCcli`,
these failures are printed as `error: ...` and exit 1.

Each key in the mapping is a residue ID, optionally prefixed with `custom:`
(the runtime key is always normalized to `custom:<ID>`). IDs must match
`^[A-Za-z0-9_-]+$`; duplicate IDs within a file or across files are rejected.
Allowed entry fields are:

- required: `pdb_name`, `parent`, `chirality`, `atoms`;
- optional: `method` (default `"custom"`; non-empty safe token matching
  `^[A-Za-z0-9_.+-]+$`), `site` (default `""`; safe token matching
  `^[A-Za-z0-9_.+-]*$`, empty allowed), `provenance` (a JSON object with
  string keys and recursively finite JSON-safe values, default
  `{"mode": "user", "notes": "custom residue from <file>"}`), `equivalent_to`
  (must be omitted or `null`; custom aliases are not supported), and `key`
  (if present, must normalize to the same ID).

Unknown entry fields are rejected. The `method`/`site` safe-token rules forbid
whitespace, commas, parentheses, control characters and non-ASCII characters,
which also prevents header/table injection. Further constraints:

- `pdb_name` must be exactly three uppercase ASCII alphanumeric characters
  (`[A-Z0-9]{3}`). It must not collide with a standard residue name, `ACE`/
  `NME`, a built-in novel PDB name, or another custom residue.
- `parent` is any single-letter standard amino acid, uppercase for L or
  lowercase for D (40 possible parents; `ACE`/`NME` are not allowed).
  `chirality` must be `"L"` for an uppercase parent and `"D"` for a lowercase
  parent. Lowercase `g` is accepted for a complete atom list, but delta mode
  is unavailable because no built-in `g` side-chain tree exists.
- `atoms` is a list of atom objects with exactly `name`, `element`, `refs`,
  `length`, `angle` and `dihedral`. Atom names must match `^[A-Z][A-Z0-9]{0,3}$`,
  be unique, and not be `N`, `CA`, `C`, `O` (backbone) or `OXT`. `element`
  must be a real chemical element symbol (1–2 letters, normalized uppercase);
  custom residues are heavy-atom only, so `H` (hydrogen) and the hydrogen
  isotope spellings `D`, `T`, `1H`, `2H`, `3H` are rejected while the other
  element symbols are accepted. `refs` must contain three distinct atom names;
  `length` must
  be in [0.5, 3.5] Å, `angle` in [30, 180]° and `dihedral` in [−360, 360]°;
  all numbers must be finite (booleans are rejected). Unknown atom fields are
  rejected. An empty `atoms` list defines a backbone-only residue in full-tree
  mode.

There are two atom-list modes:

- **Full-tree (complete) mode.** Every atom's references resolve from the
  backbone (`N`, `CA`, `C`, `O`) and earlier atoms in the same list, so the
  list is self-contained and is used unchanged (for example listing `CB`...
  `NZ` plus a new atom for parent `K`, or an empty list for backbone only).
- **Delta mode.** The list contains only new atoms and may reference heavy
  side-chain atoms of the standard parent. The loader prepends the parent's
  built-in side-chain atom tree (available for the 39 built-in parent keys;
  parent `g` is not one of them), rejects redeclaration or collision with
  parent atom names, and stores the complete atom tree. Parent `g` does not
  support delta mode and requires a complete atom list; the error message
  explains this. If the built-in library data file is missing or corrupt
  while resolving delta-mode parent atoms, loading raises `FileNotFoundError`
  or `ValueError` with the built-in data path and parent context; complete
  custom files do not need the built-in data file.

Custom residues live in the separate `custom:` namespace and do not override
built-in keys. Multiple custom files are combined; duplicate custom IDs or
PDB names across distinct files are still rejected. Example
`my_residues.json` using delta mode on parent `K`:

```json
{
  "schema_version": 1,
  "residues": {
    "MYRES": {
      "pdb_name": "MYR",
      "parent": "K",
      "chirality": "L",
      "method": "custom",
      "site": "NZ",
      "atoms": [
        {"name": "C1", "element": "C", "refs": ["CD", "CE", "NZ"], "length": 1.46, "angle": 112.0, "dihedral": 180.0}
      ],
      "provenance": {"mode": "user", "notes": "example"}
    }
  }
}
```

```
PCcli -s A,custom:MYRES,K --residue-file my_residues.json -o custom.pdb
PCcli list --residue-file my_residues.json --search MYR
PCcli show custom:MYRES --residue-file my_residues.json
```

### Exit codes

- `0` : success (including `PCcli`, `PCcli --help`, `PCcli --version` and
  warning-only validation).
- `1` : input, parse, resolution, I/O or validation failure. Expected CLI
  errors print a concise `error: ...` message to stderr with no traceback.
  Validation failures print the report instead: `PCcli validate` prints the
  report to stdout (or JSON with `--json`), while `build` and
  `append --validate` print the summary to stderr; all exit 1. Semantic errors
  such as `--spec` with `-s`, bad tokens, secondary-structure mismatches and
  path collisions also exit 1.
- `2` : argparse usage errors, including unknown options, missing required
  arguments (`append` requires `-i`, `-o`, `-s`; `validate` requires `INPUT`;
  `show` requires `KEY`), invalid `--cap`/`--format` choices and mutually
  exclusive `--preserve-oxt`/`--no-preserve-oxt` flags.

### CLI limitations

- The `ccd:` residue provider is not available in this version; `ccd:<ID>` is
  reserved and rejected with an explicit error. Use built-in keys or a custom
  residue file.
- There is no `--rotamers` CLI flag and no rotamers field in spec files.
  Rotamers are only available through the Python API for standard residues
  and built-in aliases; novel library products and custom residues reject
  rotamers.
- Custom residue files are strict JSON and heavy-atom only: `method`/`site`
  are restricted to safe tokens (`^[A-Za-z0-9_.+-]+$` and
  `^[A-Za-z0-9_.+-]*$`), elements must be real chemical element symbols
  (hydrogen isotopes `H`/`D`/`T` and `1H`/`2H`/`3H` are rejected), custom
  aliases are not supported (`equivalent_to` must be omitted or `null`), and
  duplicate JSON keys, non-finite/overflow numbers and invalid UTF-8 are
  rejected.
- `make_structure` and `make_extended_structure` remain standard one-letter
  only and do not accept library keys.
- `PCcli` builds a single chain and single model in PDB format only; there is
  no multi-chain/multi-model build and no mmCIF output.
- `append` does not preserve input PDB `USER` headers (`PDBIO` writes the
  structure only), and the old terminus must be one of the 20 standard amino
  acids.
- Build output and manifest are each written atomically, but not as a single
  transaction across both files: if the manifest write fails after the output
  is written, the output may remain.
- If the built-in residue library data file is missing or corrupt,
  catalog-backed operations and delta-mode custom residue loading fail with
  path context, while standard builds and complete custom residue files still
  work.
- The Biopython 1.86 `PDBIO` two-letter element column quirk for Cl/Br remains
  (see Modified residue library Limitations below).
- Validation is geometric and stereochemical only; it does not use a force
  field, evaluate energies or prove physical stability, does not check
  side-chain bond lengths/angles or template heavy-atom contacts, and does not
  re-validate the corrected parent side-chain geometry at side-chain level.

## Python API

`build_peptide` builds a peptide directly from a one-letter sequence or a
list/tuple of residue keys (standard one-letter codes and/or modified-residue
library keys, plus custom keys when a `ResidueCatalog` is passed with
`catalog=`) and returns a `Bio.PDB` structure:

```python
from PeptideConstructor import build_peptide

linear = build_peptide("AKlsDe")                  # no cap, adds a terminal OXT
helix = build_peptide("AKlsDe", secondary_structure="a")
capped = build_peptide("AKlsDe", secondary_structure="a", cap=1)

modified = build_peptide(["A", "S:phosphorylation", "K"])
```

The `PCcli` command-line interface also accepts library and custom residue
keys through its unified `-s/--sequence` syntax and subcommands `build`,
`append`, `validate`, `list` and `show`; see
[Command line interface (PCcli)](#command-line-interface-pccli).

Arguments:

- `sequence` : one-letter sequence, or a list/tuple of residue keys. In a
  string, uppercase letters are L amino acids and lowercase letters are D
  amino acids. In a list/tuple, each item is a standard one-letter key or a
  modified-residue library key such as `"S:phosphorylation"` (L) or
  `"s:phosphorylation"` (D); custom keys such as `"custom:MYRES"` are accepted
  when `catalog=` is supplied. `ACE`/`NME` are controlled by `cap` and
  rejected as sequence items. One-letter inputs and the return contract remain
  supported; see Scientific notes for corrected Lys/Tyr/Trp/Leu geometry.
- `secondary_structure` : `"l"` (keep the geometry defaults, default), `"a"` (alpha helix), `"b"` (beta sheet), `"la"` (left-handed helix), `"lb"` (mirror beta sheet), or a list/tuple with one entry per input residue. Each per-residue entry is a preset string (`"l"` keeps the geometry defaults for that residue) or an explicit `(phi, psi_im1)` pair of finite real numbers (booleans and strings are rejected):

  ```python
  mixed = build_peptide(
      "ACDE", secondary_structure=["a", "b", (-60.0, -50.0), "l"]
  )
  ```

  Presets are assigned directly only to the input residues; the `NME` cap's `psi_im1` carries the ψ of the last input residue.
- `cap` : real integer `0` no capping (adds terminal `OXT`), `1` `ACE` and `NME`, `2` `ACE` only (adds terminal `OXT`), `3` `NME` only; booleans, floats, strings and other values raise `ValueError`.
- `rotamers` : optional mapping from 0-based input-residue index to a list/tuple of finite real side-chain dihedral angles (booleans are rejected), passed to that residue's geometry:

  ```python
  rotated = build_peptide("AV", rotamers={1: [70.0, -170.0]})
  ```

  Residues without rotamer support (for example Ala, Gly and Pro) raise `ValueError`. Rotamers are supported for standard amino acids only: novel library and custom residues raise `ValueError`, while aliases resolve to their equivalent standard residue and follow its rotamer support. A finite numeric list shorter than the residue's expected rotamer count retains the legacy upstream behavior: the geometry prints `Input Rotamers List: not long enough` and keeps its default angles.

Structures can be written with the standard Biopython writer:

```python
import Bio.PDB

out = Bio.PDB.PDBIO()
out.set_structure(capped)
out.save("capped.pdb")
```

`seq2pep` remains available as a compatibility entry point. It accepts the same
string or list/tuple inputs as `build_peptide` and returns the structure
together with the capped residue list. It also accepts `catalog=` for custom
residues:

```python
from PeptideConstructor import seq2pep

structure, capped_sequence = seq2pep("AKlsDe", cap=1, ss="a")
modified, capped_keys = seq2pep(["A", "S:phosphorylation", "K"], cap=1, ss="l")
```

### Custom residue catalogs

Custom residues are supplied through a `ResidueCatalog`, usually loaded from
the same JSON format as the CLI `--residue-file` option (see Custom residue
files):

```python
from PeptideConstructor import ResidueCatalog, build_peptide, validate_structure

catalog = ResidueCatalog.from_files(["my_residues.json"])
custom = build_peptide(["A", "custom:MYRES", "K"], catalog=catalog)
report = validate_structure(
    custom, sequence=["A", "custom:MYRES", "K"], catalog=catalog
)
```

`catalog=` is accepted by `build_peptide`, `seq2pep`, `validate_structure`,
`append_residue` and `append_residues`; without it only standard residues/
caps and the built-in library are recognized. `ResidueCatalog.default()`
(module helper `residue_catalog.default_catalog()`) returns the cached
built-in-only catalog, and `residue_catalog.load_custom_residues(paths)` is a
helper equivalent to `ResidueCatalog.from_files(paths)`. `from_files` accepts
relative or absolute paths, loads and validates files in order, and
deduplicates identical files by resolved file identity (path spellings,
relative paths, symlinks and hard links), keeping the first spelling for
`catalog_info()["custom_files"]`; genuinely different files defining the same
custom ID or PDB name are rejected. Missing files raise `FileNotFoundError`;
unreadable paths (directories, permission errors) and invalid JSON/schema
content raise `ValueError` with path context.

`ResidueCatalog(custom_specs={key: ResidueSpec(...)})` constructs a catalog
from programmatic `ResidueSpec`/`AtomSpec` objects. It enforces the same
schema invariants as JSON files (key, PDB name, parent/chirality, atom names/
refs/elements/geometry ranges, safe `method`/`site`, JSON-safe `provenance`,
no `equivalent_to`) and requires complete, self-contained atom lists: delta
expansion is only performed for custom JSON files. `method=None`/`site=None`
normalize to `"custom"`/`""`, and lowercase element symbols normalize to
uppercase. A non-empty `custom_paths=` argument to the constructor raises
`ValueError` directing callers to `ResidueCatalog.from_files(paths)`. For
example:

```python
from PeptideConstructor import AtomSpec, ResidueCatalog, ResidueSpec, build_peptide

spec = ResidueSpec(
    key="custom:MYRES",
    pdb_name="MYR",
    parent="A",
    chirality="L",
    method="custom",
    site="CB",
    atoms=(AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.5),),
    provenance={"mode": "user", "notes": "inline"},
)
catalog = ResidueCatalog(custom_specs={"custom:MYRES": spec})
built = build_peptide(["A", "custom:MYRES"], catalog=catalog)
```

If the built-in residue library data file is missing or corrupt,
catalog-backed operations and delta-mode custom loading raise
`FileNotFoundError`/`ValueError` with the data path (and parent context for
delta mode), while standard-residue builds and complete custom-residue
catalogs/files still work.

`ResidueCatalog.spec_for_pdb_name(name)` strips surrounding whitespace and
normalizes case (`"myr"`, `"Myr"` and `" MYR "` all match); standard residue
names, `ACE`/`NME`, alias PDB names, empty strings and unknown names return
`None`.

## Modified residue library (39 parents, 20 modification methods, 390 products)

PeptideConstructor includes a built-in, data-driven library of modified
residues in `PeptideConstructor/data/residue_library.json` (schema version 1,
about 970 KB), generated by `scripts/build_residue_library.py`. The catalog
covers 39 parent residues (the 20 standard L-amino acids plus 19 D-amino
acids; there is no D-glycine), 20 modification methods and 390 products;
38 parent keys are productive (glycine `G` has no side-chain product).
Product keys have the form `"<parent>:<method>"`, for example
`S:phosphorylation` (L-serine phosphorylation) and `s:phosphorylation` (its D
counterpart; D parents use lowercase keys). Standard one-letter keys
(`A`...`Y`, `a`...`y`) and the `ACE`/`NME` caps continue to be accepted.

- **Coverage.** The 390 products are 195 L + 195 D: 384 novel modified
  residues (192 L + 192 D) and 6 aliases to standard residues. Glycine (`G`)
  is a parent but has no side-chain products. Proline is modified only at
  `CG` (C-H substitution methods) and does not appear in heteroatom methods.
- **Aliases.** Six products resolve to an equivalent standard residue during
  building instead of generating new atoms:
  `N:deamidation` -> `D` (`ASP`), `n:deamidation` -> `d` (`ASP`),
  `Q:deamidation` -> `E` (`GLU`), `q:deamidation` -> `e` (`GLU`),
  `A:hydroxylation` -> `S` (`SER`) and `a:hydroxylation` -> `s` (`SER`).
  Alias builds are atom-for-atom identical to building the equivalent
  standard key.
- **PDB residue names.** Novel L products receive catalog-assigned PDB names
  `Q00`..`Q5B`; novel D products receive `R00`..`R5B` (two-character base36
  indices, 192 each, sorted by product key). Aliases keep the standard PDB
names `ASP`, `GLU` and `SER`. The `Q`/`R` names are opaque catalog IDs: the
`Q` series holds novel L products and the `R` series novel D products, but
the name does not encode the parent residue or modification method. Use
`spec_for_pdb_name` or the catalog to map a PDB name back to its key, and
note that external tools may not recognize these residue names.
`ResidueCatalog.spec_for_pdb_name` strips whitespace and is case-insensitive
(standard residue names, caps and alias PDB names return `None`); the
top-level `spec_for_pdb_name` helper strips whitespace and matches exact-case
novel PDB names.

### Usage

```python
from PeptideConstructor import (
    append_residue,
    build_peptide,
    get_residue_spec,
    list_modified_residues,
    validate_structure,
)

# Mixed sequences combine standard one-letter keys and library keys.
mixed = build_peptide(["A", "S:phosphorylation", "K"], cap=1)
mixed_ss = build_peptide(
    ["A", "S:phosphorylation", "K"],
    secondary_structure=["a", "b", "l"],
    cap=1,
)

# Aliases resolve to their equivalent standard residue (here L-ASP).
deamidated = build_peptide(["N:deamidation", "K"])

report = validate_structure(
    mixed_ss, sequence=["A", "S:phosphorylation", "K"]
)
print(report.ok, report.summary())

# Query the catalog: 390 metadata entries; get_residue_spec returns a spec.
entries = list_modified_residues()
spec = get_residue_spec("S:phosphorylation")
print(spec.pdb_name, spec.parent, spec.chirality, spec.method, spec.site)
print([atom.name for atom in spec.atoms])

# Append a library residue to a standard C terminus, then validate.
chain = build_peptide("AK")
append_residue(chain, "S:phosphorylation", chain_id="A")
report = validate_structure(chain, sequence=["A", "K", "S:phosphorylation"])
```

`get_residue_spec` returns a `ResidueSpec` for novel products only; standard
keys and aliases raise `ValueError` (use `resolve_key` or `geometry_for_key`
to resolve an alias to its standard key). `list_modified_residues()` returns
metadata dictionaries for all 390 entries, including provenance.

The high-level API (`build_peptide`, `seq2pep`, `append_residue`,
`append_residues`, `validate_structure`) accepts library keys and custom
`custom:<ID>` keys when a `ResidueCatalog` is passed with `catalog=`. The
lower-level builder accepts standard/cap keys and built-in library key strings
via `initialize_res`/`add_residue`, and accepts custom residues only as a
`SpecGeo`/`Geo` (for example `catalog.geometry_for_key("custom:MYRES")`), not
as raw `custom:` key strings. Lower-level `getReferenceResidue` and
`add_terminal_OXT` recognize standard residues, caps, built-in library PDB
names and in-memory custom residues that still carry their internal spec
marker; after a PDB save/reload that marker is lost and custom PDB names are
not auto-recognized by those lower-level helpers (use catalog-aware
high-level validation/append APIs or built-in keys instead).

Other exports from `PeptideConstructor` include `ResidueCatalog`,
`geometry_for_key`, `resolve_key`, `PARENT_KEYS`, `METHOD_KEYS`,
`PRODUCT_KEYS`, `PARENT_RESIDUES`, `MODIFICATION_METHODS`, `AtomSpec`,
`ResidueSpec` and `SpecGeo`, plus helpers such as `pdb_name_for_key`,
`chirality_for_key`, `is_standard_key`, `is_library_key`, `is_alias_key`,
`expected_atom_names`, `expected_sidechain_atom_names` and
`spec_for_pdb_name`. `default_catalog` and `load_custom_residues` are
available from `PeptideConstructor.residue_catalog`. Catalog constants are
loaded lazily on first access, so importing the package does not require the
JSON file to exist.

From the command line, `PCcli` accepts library keys and custom residues
(`custom:<ID>` with `--residue-file`) through its unified `-s` token syntax and
subcommands; see
[Command line interface (PCcli)](#command-line-interface-pccli).

### Modification methods

Sites are shown for the L parent; the D product (`<lowercase parent>:<method>`)
applies the same method at the mirrored site. Product counts include both L
and D.

| Method | Target chemistry / sites | Products (L+D) |
|---|---|---|
| `methylation` | O/N/S heteroatom `-CH3`: C `SG`, D `OD2`, E `OE2`, H `ND1`, K `NZ`, M `SD`, N `ND2`, Q `NE2`, R `NH1`, S `OG`, T `OG1`, W `NE1`, Y `OH` | 26 |
| `ethylation` | O/N/S heteroatom `-CH2CH3`: same 13 sites as methylation | 26 |
| `formylation` | O/N/S heteroatom `-CHO`: C `SG`, H `ND1`, K `NZ`, N `ND2`, Q `NE2`, R `NH1`, S `OG`, T `OG1`, W `NE1`, Y `OH` | 20 |
| `acetylation` | O/N/S heteroatom `-COCH3`: same 10 sites as formylation | 20 |
| `carboxymethylation` | O/N/S heteroatom `-CH2COOH`: same 10 sites as formylation | 20 |
| `carbamoylation` | O/N/S heteroatom `-CONH2`: same 10 sites as formylation | 20 |
| `phosphorylation` | O/N/S heteroatom `-PO3H2`: C `SG`, D `OD2`, E `OE2`, H `ND1`, K `NZ`, S `OG`, T `OG1`, Y `OH` | 16 |
| `sulfation` | O/N heteroatom `-SO3H`: D `OD2`, E `OE2`, H `ND1`, K `NZ`, R `NH1`, S `OG`, T `OG1`, Y `OH` | 16 |
| `malonylation` | O/N/S heteroatom `-COCH2COOH`: C `SG`, H `ND1`, K `NZ`, N `ND2`, Q `NE2`, S `OG`, T `OG1`, W `NE1`, Y `OH` | 18 |
| `benzylation` | O/N/S heteroatom `-CH2C6H5`: same 9 sites as malonylation | 18 |
| `hydroxylation` | C-H substitution `-OH`: aromatic F `CE1`, H `CE1`, W `CZ2`, Y `CE1`; P `CG`; T `CG2`; aliphatic `CB` of A, D, E, I, K, L, M, N, Q, R, V (A `CB` is the Ser alias) | 34 |
| `fluorination` | C-H substitution `-F`: same 17 C-H sites as hydroxylation (A `CB` is a novel product, not an alias) | 34 |
| `chlorination` | C-H substitution `-Cl`: same 17 C-H sites | 34 |
| `bromination` | C-H substitution `-Br`: same 17 C-H sites | 34 |
| `iodination` | C-H substitution `-I`: same 17 C-H sites | 34 |
| `nitration` | aromatic C-H substitution `-NO2`: F `CE1`, H `CE1`, W `CZ2`, Y `CE1` | 8 |
| `deamidation` | Asn `ND2` -> Asp, Gln `NE2` -> Glu (standard aliases only) | 4 |
| `citrullination` | Arg guanidino -> citrulline: `NH1` replaced by carbonyl `O1` on `CZ` | 2 |
| `oxidation` | Cys `SG` -> sulfenic acid (+O); Met `SD` -> sulfoxide (+O) | 4 |
| `sulfhydration` | Cys `SG` -> persulfide (`-SSH`, +S) | 2 |
| **Total** | **20 methods, 39 parents (glycine has no products)** | **390** |

Serine and cysteine are deliberately excluded from the C-H substitution
methods, and glycine has no products. The D counterparts use the same
chemistry on the mirrored parent geometry. The K, Y, W and L parent side
chains use corrected CCD-referenced geometry (see Provenance and scientific
boundary below), and products embedding those parent atoms inherit the
corrections.

### Provenance and scientific boundary

The catalog is reproducible from `scripts/build_residue_library.py`; no raw
CCD files are stored. Product entries record provenance in
`provenance.mode`, and each method records `source` and `reference_ccd` in the
catalog. CCD ideal coordinates were fetched in memory on 2026-12-18 and used
for the nine components listed in `sources.ccd_reference_components` (`SEP`,
`TPO`, `PTR`, `TYS`, `ALY`, `MLY`, `CSO`, `MHO` and `CIR`) and as the geometric
reference for the corrected parent Lys/Tyr/Trp/Leu side chains. The JSON
`sources.ccd_reference_usage` field records this usage.

- **`ccd_reference` (16 products: 8 L + 8 D).** Internal length/angle/dihedral
  constants were computed from wwPDB Chemical Component Dictionary (CCD)
  ideal coordinates (fetched in memory on 2026-12-18) for:
  K methylation (`MLY`, N,N-dimethyl-L-lysine; one methyl geometry is reused
  for the monomethyl product while the parent Lys `NZ` and side-chain
  geometry are retained), K acetylation (`ALY`, N-acetyl-L-lysine; the parent
  Lys side-chain geometry is retained, including corrected `CE-NZ` 1.469 Å,
  `CD-CE` 1.529 Å and `CD-CE-NZ` 109.5°), S/T/Y phosphorylation (`SEP`,
  `TPO`, `PTR`), Y sulfation (`TYS`, O-sulfo-L-tyrosine), R citrullination
  (`CIR`, citrulline), and C oxidation (`CSO`, S-hydroxycysteine). The D
  counterparts are mirror constructions of the L atom lists (dihedrals
  negated).
- **`template` (368 products).** Explicit standard covalent geometry
  templates for heteroatom additions, C-H substitution directions,
  halogen/nitro geometries, and phosphate/sulfate/acetate/methyl/malonyl/
  benzyl groups. Some template entries reuse named CCD-adapted constants
  rather than being individually CCD-extracted: all 16 sulfation products use
  TYS-derived relative O/S geometry (2 `ccd_reference` for Y and 14
  `template` for D/E/H/K/R/S/T, L+D); Met oxidation (`M:oxidation`/
  `m:oxidation`) reuses the CCD `MHO` (S-oxymethionine) S=O length and angle
  with an adapted dihedral; the 10 template phosphorylation products
  (C/D/E/H/K, L+D) use a standard phosphate template adapted from CCD
  `SEP`/`TPO`/`PTR` P-O geometry; and the 18 non-K acetylation products use a
  standard acetyl template adapted from CCD `ALY` carbonyl geometry. The
  remaining template parameters are explicit standard covalent geometry
  templates and are not claimed as individually CCD-extracted.
- **`standard_alias` (6 products).** The aliases listed above, which build as
  the equivalent standard residue.

The per-method `source` is `mixed` for methylation, acetylation,
phosphorylation, sulfation and oxidation, `ccd_reference` for citrullination,
and `standard_geometry` for the other 14 methods.

**Parent geometry.** Parent backbone geometry is inherited from the existing
builder, and all parent side-chain geometry is inherited except for the Lys,
Tyr, Trp and Leu side chains, which were corrected on 2026-12-18 using wwPDB
CCD ideal internal geometry (`LYS`, `TYR`, `TRP`, `LEU`) as the geometric
reference: Lys `CE-NZ` 1.469 Å, `CD-CE` 1.529 Å and `CD-CE-NZ` 109.5°; Tyr
regular planar ring with symmetric `CG` exocyclic angles, `CZ-CE2` closure
1.39 Å and `CZ-OH` 1.36 Å; Trp regularized planar fused indole ring with
five-ring lengths/angles based on CCD `TRP`, `CH2-CZ3` closure 1.39 Å,
`NE1-CE2` 1.382 Å and a regular 1.39 Å/120° benzene ring; Leu tetrahedral
`CA-CB-CG` 109.5° and `CD1-CG-CD2` 109.5°. The catalog was regenerated, so
standard K/Y/W/L builds and all products embedding those parent atoms reflect
the corrected geometry.

**Scientific boundary.** The library is not a database of experimentally
observed or experimentally validated modifications. Of the 384 novel
products, 16 are marked `ccd_reference` and 368 `template` (including the
named CCD-adapted sulfate/phosphate/acetyl/Met-oxidation templates described
above); the remaining template parameters are explicit standard covalent
geometry templates. They are synthetic model combinations, and even the
CCD-derived entries borrow ideal internal coordinates only. All entries
contain heavy atoms only: no hydrogens, formal charges, protonation states or
bond orders are represented. Structures are neither energy-minimized nor
parameterized against a force field, and validation is geometric only (and
does not re-check side-chain bond lengths or angles; see Scientific
validation).

Geometry caveats:

- C-H substitution at aliphatic `CH2` sites chooses one of the two
  symmetry-related tetrahedral directions deterministically, producing one
  epimer only; no biological stereospecificity is implied. For proline `CG`
  hydroxylation, an audit cross-check against the CCD `HYP`
  (4-hydroxyproline) geometry found that the selected epimer matches natural
  4R-hydroxyproline geometry; the product is still marked `template` and is
  not energy-minimized.
- S-alkylated Met products (`M:methylation`, `M:ethylation` and their D
  counterparts) are sulfonium species: sulfur stereochemistry is unspecified
  and the positive charge is not represented in the heavy-atom model. The
  sulfur stereochemistry of the Met sulfoxide product (`M:oxidation`/
  `m:oxidation`) is also unspecified.
- O-linked products on Asp/Glu (`D`/`E` at `OD2`/`OE2`) retain the parent
  carboxylate C-O distance of 1.25 Å rather than a lengthened ester C-O bond.
- Template products use rigid placements and are not energy-minimized; some
  contain close nonbonded heavy-atom contacts in the ~2.31–2.43 Å range (for
  example malonyl `O1`···`O2` = 2.348 Å).
- Inherited model representations remain: the saturated proline ring stays
  puckered, and resonance delocalization (for example Arg guanidinium,
  Asp/Glu carboxylate) is represented by one localized heavy-atom geometry
  without bond orders or charges.

### Limitations

- `PCcli` accepts library and custom keys through its unified `-s/--sequence`
  syntax and subcommands (see
  [Command line interface (PCcli)](#command-line-interface-pccli)), while
  `make_structure` and `make_extended_structure` remain standard one-letter
  only and do not accept library keys. Use the high-level API or the
  lower-level builder (`initialize_res`/`add_residue`/`SpecGeo`) for modified
  residues.
- `append_residue` and `append_residues` accept library keys (and custom keys
  when `catalog` is supplied), but the existing chain's current C terminus
  must be one of the 20 standard amino acids: a chain ending in a library or
  custom residue cannot be extended further.
- Novel library products do not support `rotamers` and raise `ValueError` if
  a rotamer is requested; custom residues also reject rotamers; aliases
  resolve to their equivalent standard residue and follow normal rotamer
  support.
- Lower-level `initialize_res`/`add_residue` do not resolve raw `custom:<ID>`
  key strings (pass a `SpecGeo`/`Geo` from `ResidueCatalog` instead), and
  after a PDB save/reload custom residues are not auto-recognized by
  lower-level `getReferenceResidue`/`add_terminal_OXT`; use catalog-aware
  high-level APIs or built-in keys.
- Novel and custom side-chain bond lengths and angles are not validated by
  `validate_structure`; validation checks side-chain atom presence and
  backbone geometry only. The corrected parent Lys/Tyr/Trp/Leu geometry is
  therefore not re-validated at side-chain level, and template close contacts
  are not detected.
- PDB names for novel products are catalog IDs (`Qxx`/`Rxx`), not standard
  PDB chemical codes, and do not encode the parent or method; aliases reuse
  standard PDB names (`ASP`/`GLU`/`SER`) for both L and D, so chirality must
  be read from coordinates or the catalog.
- With Biopython 1.86 (the tested environment), `Bio.PDB.PDBIO` writes the
  two-letter element column for Cl and Br one column to the left, so a
  `PDBIO` -> `PDBParser` round-trip reads Cl/Br atoms as element `X`.
  Coordinates and atom names survive and `validate_structure` is unaffected,
  but element metadata may be lost in that round-trip; prefer atom
  names/coordinates or verify element fields when writing Cl/Br products.
  This is a Biopython PDBIO formatting limitation, not a library-data issue.
- The catalog file `PeptideConstructor/data/residue_library.json` must be
  included in installed distributions; `setup.py` declares it as package data
  (`package_data={"PeptideConstructor": ["data/*.json"]}` with
  `include_package_data=True`) and `MANIFEST.in` includes it. Without the
  file, catalog-backed operations (library keys, `list_modified_residues`,
  `get_residue_spec`) raise `FileNotFoundError` with the data path, while
  standard one-letter paths continue to work. If the file is corrupt or
  invalid, they raise `ValueError` with path context. Delta-mode custom
  residue loading also fails with the data path and parent context in either
  case, while complete custom residue files and standard builds still work.

## Extending an existing structure

Residues can be appended to the C terminus of an existing chain with
`append_residues` (a one-letter sequence or a list/tuple of standard and/or
library residue keys, plus custom keys when `catalog=` is supplied) or
`append_residue` (a single one-letter code, `NME`, library key or `Geometry`
object; custom `custom:<ID>` keys work when `catalog=` is supplied). The
structure is modified in place:

```python
from Bio.PDB import PDBIO, PDBParser
from PeptideConstructor import (
    append_residue,
    append_residues,
    validate_structure,
)

structure = PDBParser(QUIET=True).get_structure("input", "input.pdb")
append_residues(structure, "AG", chain_id="A", secondary_structure="l")
append_residue(structure, "S:phosphorylation", chain_id="A")

report = validate_structure(structure)
print(report.ok, report.summary())

out = PDBIO()
out.set_structure(structure)
out.save("extended.pdb")
```

The same C-terminal extension is available from the command line as
`PCcli append` (see
[Command line interface (PCcli)](#command-line-interface-pccli)).

`validate_structure` checks the whole chain, so the report may also contain
pre-existing deviations from the input structure itself (for example
non-ideal bond lengths or missing atoms in the original PDB), which are not
necessarily caused by the append. Prefer comparing the new terminus or the
whole-chain result against the expected structure.

Arguments mirror the builder: `chain_id`/`model_id` select the chain to
extend, `sequence` accepts a one-letter string or a list/tuple of standard
one-letter and/or library residue keys (custom keys with `catalog=`),
`secondary_structure` accepts the same presets or finite `(phi, psi_im1)`
pairs (or one entry per appended residue), `rotamers` maps 0-based indices in
the appended sequence to finite rotamer angles, and `catalog` supplies custom
residues. Library aliases resolve to their equivalent standard residue; novel
library and custom residues do not support rotamers and raise `ValueError` if
selected. `append_residue` additionally accepts `phi`, `psi_im1` and `omega`
overrides when the residue is given as a string, and `preserve_oxt` controls
the terminal `OXT` (default `True`).

Rules and limitations:

- Only C-terminal extension is supported. The chain's last residue must be
  one of the 20 standard amino acids and must contain `N`, `CA`, `C` and `O`;
  `ACE`/`NME` caps, hetero residues, incomplete residues, novel library
  residues and custom residues raise `ValueError`. Library and custom keys can
  therefore be appended to a standard terminus, but a chain that ends in a
  library or custom residue cannot be extended further. N-terminal extension,
  insertion into a chain, and alternate-location handling are not implemented.
- New residues are numbered consecutively from the old terminal residue
  number + 1 and use an empty insertion code. Existing residues keep their
  numbers; a number collision raises `ValueError`.
- Appending necessarily changes the old terminal residue's carbonyl `O`: it
  is recomputed so that the new peptide bond stays planar. If the old
  terminus carries an `OXT`, it is removed (the old terminus is now
  internal) and, when `preserve_oxt=True`, a new `OXT` is placed on the new
  terminus; with `preserve_oxt=False` the new terminus gets no `OXT`. If the
  old terminus had no `OXT`, none is added. All other existing atoms,
  residue numbers, chains and models are left unchanged.
- No energy minimization, geometry optimization or missing-atom repair is
  performed. `NME` is not added automatically: use
  `append_residue(structure, "NME")`, and pass `preserve_oxt=False` (or
  remove the `OXT` first) when the old terminus has an `OXT`, because an
  `OXT` cannot be preserved on an `NME` cap.
- After appending, `validate_structure` can check the local geometry of the
  new terminus or the whole chain when the complete sequence is supplied.
  Passing structural checks does not imply energetic or conformational
  stability.

**Scientific boundary (P1).** This extension feature only places new
residues using the same rigid peptide-bond geometry as the builder; it does
not sample or optimize conformations, does not model protonation, solvation
or environment effects, and makes no claim that the extended structure is
physically realistic beyond the reported geometry checks.

## Scientific notes

- **D amino acids.** Lowercase letters (for example `a`) select D-amino-acid geometry: the chirality is encoded in the generated coordinates, not in the residue names. For standard residues, PDB files therefore still use the standard three-letter residue names (for example `ALA`) for both L and D residues. `PCcli` preserves the original input tokens and case in its header records (`USER  Sequence` for standard-only input, `USER  Residues`/`USER  Map` for extended input; see [Command line interface (PCcli)](#command-line-interface-pccli)), so D residues remain identifiable. For library products, lowercase parent keys (for example `s:phosphorylation`) select the D product: novel D products use the catalog `R00`..`R5B` PDB names (novel L products use `Q00`..`Q5B`), and aliases use the standard PDB names with chirality encoded in the coordinates.
- **Modified-residue library and provenance.** The built-in library is a data-driven geometry catalog (`PeptideConstructor/data/residue_library.json`), generated by `scripts/build_residue_library.py` and checked into the repository. It contains 384 novel modified residues and 6 aliases to standard residues; of the 384 novel products, 16 are marked `ccd_reference` (internal geometry from wwPDB CCD ideal coordinates; 8 L + 8 D) and 368 are marked `template`. Some template entries reuse named CCD-adapted constants: TYS-derived sulfate geometry for all 16 sulfation products (14 `template` + 2 `ccd_reference`), `MHO` S=O length/angle with an adapted dihedral for Met oxidation, a standard phosphate template adapted from `SEP`/`TPO`/`PTR` P-O geometry for the 10 template phosphorylation products, and a standard acetyl template adapted from `ALY` carbonyl geometry for the 18 non-K acetylation products; the remaining template parameters are explicit standard covalent geometry templates (see Provenance and scientific boundary above and the JSON `sources.ccd_reference_usage`). The library is a model-construction resource, not a record of experimentally observed or validated modifications. All library entries are heavy-atom-only (no hydrogens, formal charges, protonation states or bond orders), are not energy-minimized, and are not parameterized against a force field. Caveats include single-epimer C-H substitution at aliphatic `CH2` sites (no biological stereospecificity implied), Pro `CG` hydroxylation (an audit cross-check against CCD `HYP` found the selected epimer matches natural 4R-hydroxyproline geometry, but it remains a `template` product and is not minimized), unspecified sulfur stereochemistry for Met sulfoxide and S-alkylated Met sulfonium products (whose positive charge is not represented), retained parent carboxylate C-O 1.25 Å in D/E O-linked products, and close nonbonded heavy-atom contacts ~2.31–2.43 Å in some templates (for example malonyl `O1`···`O2` 2.348 Å). Inherited model representations remain: proline's saturated ring stays puckered, and Arg/Asp/Glu resonance is represented by one localized heavy-atom geometry.
- **Parent geometry corrections.** On 2026-12-18 the Lys, Tyr, Trp and Leu parent side-chain geometry in `Geometry.py` was corrected using wwPDB CCD ideal geometry (`LYS`, `TYR`, `TRP`, `LEU`) as the reference: Lys `CE-NZ` 1.469 Å, `CD-CE` 1.529 Å and `CD-CE-NZ` 109.5°; Tyr regular planar ring (`CZ-CE2` closure 1.39 Å, `CZ-OH` 1.36 Å); Trp regularized planar fused indole (`CH2-CZ3` closure 1.39 Å, `NE1-CE2` 1.382 Å, CCD-derived five-ring parameters and regular 1.39 Å/120° benzene ring); Leu tetrahedral `CA-CB-CG` 109.5° and `CD1-CG-CD2` 109.5°. The catalog was regenerated, so standard K/Y/W/L builds and products inheriting those parent atoms reflect the corrections. Backbone geometry and all other parent side-chain geometries are unchanged. `validate_structure` does not check side-chain bond lengths or angles, so these corrections are not re-validated at side-chain level and template close contacts are not detected.
- **Secondary-structure presets.** `-ss a/b/la/lb` assigns one uniform backbone dihedral preset (`phi`/`psi_im1`) to every residue. The `a` preset is the right-handed alpha-helix preset, and `b` uses the standard L-residue beta values. Because these presets are defined for L residues, D-rich peptides are usually better described with `-ss la`/`-ss lb`, with per-residue presets (`-ss la,lb,...`), or with `phi`/`psi_im1` set for each residue through the lower-level `PeptideBuilder` API (or explicit `(phi, psi_im1)` pairs in a `--spec` file); explicit pairs must be finite real numbers. `build_peptide`/`PCcli` warn when the `a` or `b` preset is applied to D residues and do not modify any dihedral angles automatically.
- **Capping.** `-cap 1` and `-cap 3` add `NME` at the C terminus, which already provides the C-terminal methylamide; an `OXT` atom should not be added in that case. `PCcli` adds `OXT` only when the C terminus is not capped. `NME`'s `psi_im1` in the builder is the preceding residue's ψ, so a capped C terminus carries the ψ of the last input residue. For a default D terminal residue, the capped terminal ψ is therefore the D default -140° rather than the legacy L-type +140°; this is an intentional scientific-consistency correction, and `build_peptide`, `seq2pep`/`PCcli`, and `make_extended_structure(capping=True)` now agree on it.
- **Proline.** The `a` (right-handed) and `la` (left-handed) helix presets can produce coordinate conflicts for proline, D-proline, and modified residues whose parent is proline; `build_peptide`/`PCcli` print a warning for these presets. Structures containing proline in a helix should be repaired or energy-minimized with an external tool before use.

## Scientific validation

`validate_structure` checks an already built structure for geometric and stereochemical problems and never modifies it:

```python
from PeptideConstructor import build_peptide, validate_structure

structure = build_peptide("AKlsDe", cap=1)
report = validate_structure(structure, sequence="AKlsDe")

print(report.ok)         # True when no error was found
print(report.errors)     # list of ValidationIssue with severity "error"
print(report.warnings)   # list of ValidationIssue with severity "warning"
print(report.summary())  # human-readable summary
print(report.to_dict())  # JSON-serializable dict: ok, summary, errors, warnings, issues
```

`sequence` is the uncapped sequence in structure order (`ACE`/`NME` caps are
excluded). It may be a one-letter string, where uppercase letters expect L
residues and lowercase letters expect D residues, or a list/tuple of standard
one-letter and/or library keys (for example `["A", "S:phosphorylation", "K"]`),
or custom keys such as `"custom:MYRES"` when a `ResidueCatalog` is passed via
`catalog=`. When supplied, the residue count, residue identity (PDB residue
name) and CA chirality are checked; aliases expect their equivalent standard
residue, and novel library/custom residues expect their catalog PDB name and
chirality. When `sequence=None`, sequence and chirality are not checked, but
recognized library residues (and custom residues when `catalog=` is supplied)
are still validated for side-chain atoms and backbone geometry. Pass
`catalog=` (for example a catalog built with `ResidueCatalog.from_files`) to
recognize custom residue keys and custom PDB names; without it, unrecognized
non-standard residues produce an `unsupported_residue` warning and are
skipped.

From the command line, `PCcli validate` (options in
[Command line interface (PCcli)](#command-line-interface-pccli)) runs the same
checks on a PDB file and adds no new validation semantics. `-s` accepts the
same unified token syntax (legacy one-letter string or token list) and gives
the uncapped sequence; built-in aliases are recognized automatically and
custom residues when their `--residue-file` is supplied. Without `-s`,
sequence and chirality are not checked, but recognized library/custom
residues are still validated for backbone geometry and side-chain atom
completeness (novel library residues against their catalog atom lists; custom
residues against the complete atom tree stored from their `--residue-file`).
Non-finite atom coordinates (NaN/Infinity) are reported as
`non_finite_coordinate` errors; affected residues are skipped for geometry,
chirality and clash checks, so they do not generate misleading warnings.
Human-readable output is printed to stdout. A clean structure prints
`Validation OK: 0 errors, 0 warnings`; otherwise the report summary is printed,
and `--json` prints only a JSON object with `ok`, `summary`, `errors`,
`warnings` and `issues` (the same key structure as `report.to_dict()`; for a
clean report the CLI uses the `Validation OK: 0 errors, 0 warnings` summary
string, whereas `report.summary()`/`to_dict()` uses `Validation: 0 error(s),
0 warning(s).`). Issue numeric values are finite, JSON-safe Python floats/ints
or `null`. Errors exit 1;
warnings exit 0 unless `--fail-on-warnings` is given. Use `PCcli list` and
`PCcli show` to inspect catalog definitions, PDB names and provenance before
building or validating.

The checks are:

- missing backbone/capping atoms and duplicated atom names (standard residues, including aliases, are checked for backbone/capping atoms only; novel library and custom residues are additionally checked against the complete heavy side-chain atom list from their catalog specification);
- non-finite atom coordinates (`non_finite_coordinate` errors; affected residues are skipped for the remaining geometry/chirality/clash checks);
- an empty chain (no ATOM residues after HETATM records are skipped);
- `ACE`/`NME` cap placement and cap atoms that must not be present;
- `OXT` placement (last residue only and never on a cap; a missing `OXT` is not an error);
- backbone bond lengths and angles against the reference values in `PeptideConstructor.Geometry` (novel library and custom residues use their parent standard residue's reference values; corrected parent side-chain geometry is not re-validated at side-chain level);
- peptide-bond planarity; both cis and trans are accepted, so a Pro cis bond is not flagged;
- CA chirality against the supplied sequence (case of a one-letter string, or the catalog chirality for a list/tuple of keys);
- simple heavy-atom clashes between non-adjacent residues in chain order (enabled by default). Adjacency is based on order in the chain (adjacent index pairs are skipped), not on residue numbers, so a numbering gap does not create a false peptide-bond clash while non-adjacent residues that share residue numbers/insertion codes are still checked.

The default tolerances are `bond_tolerance=0.05` Å, `angle_tolerance=5.0`°, `omega_tolerance=30.0`° and `clash_cutoff=1.8` Å; the clash scan can be disabled with `check_clashes=False`.

Errors mark structurally invalid features (for example missing backbone/capping atoms, non-finite coordinates, an empty chain, misplaced caps/OXT, sequence or chirality mismatches). Warnings mark deviations that may be intentional (bond-length/angle drift, a non-planar peptide bond, a clash, an unsupported residue (`unsupported_residue`)). Problems are only reported by default; `strict=True` raises `PeptideValidationError` when the report contains an error.

The side-chain check for novel library and custom residues verifies that the catalog-listed heavy side-chain atoms are present; it does not validate side-chain bond lengths or angles, template close contacts, or the corrected parent Lys/Tyr/Trp/Leu side-chain geometry. This validation is a geometry and stereochemistry self-check only. It does **not** use a force field, evaluate energies or prove that a structure is stable or physically favorable.

## Evaluation

The structure-reconstruction benchmark is run from the repository root:

```
python examples/evaluation.py
```

The script reads the input structures from `examples/PDBs/`, writes the generated and aligned models into `examples/PDBs/`, and writes the RMSD table to `examples/reconstructed_RMSDs.txt`. The checked-in `reconstructed_RMSDs.txt` contains only the header: the historical results have been cleared and must be regenerated by re-running the script.

## Post-processing Tools Recommendation:

1. add hydrogens : reduce, PyMol, TINKER
2. structure optimization: Avogadro/EM, PyMol/sculpt, ModRefiner, TINKER/minimize

## Contributing

Pull requests are welcome on GitHub. However, to be accepted, contributions must:

1. Be styled with [`black`](https://black.readthedocs.io/en/stable/)
2. Be linted with `pylint`
3. Be type-checked with `mypy`
4. Pass the `pytest` unit tests

Thus, before contributing code make sure the following commands exit without errors when run from the root directory of the PeptideConstructor project:

- `pytest`
- `black .`
- `mypy PeptideConstructor/`
- `pylint --rcfile=setup.cfg PeptideConstructor/`

`pytest.ini` configures the test paths, options, and `pythonpath`, so running `pytest` directly from the project root works whether the package is installed or not; no extra flags are needed.

## Others

This repo is based on [Lun4m/PeptideBuilder.git](https://github.com/Lun4m/PeptideBuilder) and [clauswilke/PeptideBuilder.git](https://github.com/clauswilke/PeptideBuilder). 

**Cite the original paper**:

M. Z. Tien, D. K. Sydykova, A. G. Meyer, C. O. Wilke (2013). PeptideBuilder:
A simple Python library to generate model peptides. PeerJ 1:e80.
