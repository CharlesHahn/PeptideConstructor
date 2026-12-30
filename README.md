# PeptideConstructor: A simple Python library to generate model (DL-) peptides with different secondary structure.


[![PyPI version](https://badge.fury.io/py/PeptideConstructor.svg)](https://badge.fury.io/py/PeptideConstructor)
![PyPI - Downloads](https://img.shields.io/pypi/dm/PeptideConstructor)
![PyPI - License](https://img.shields.io/pypi/l/PeptideConstructor)

![cover](./cover.png)


## Still working on this:

- [x] add D amino acids support
- [x] add command-line interface support (build/append/validate/list/show/help, modified, custom and CCD residues, JSON spec and manifests, `--dry-run`/`--quiet`/`--verbose`, build/append manifests and shell completion scripts)
- [x] add support of more amino acids (built-in modified-residue library: 39 parents and 20 methods → 390 products; 38 productive parents, glycine has no side-chain product; see Modified residue library)
- [x] add support of adding amino acids to existing protein (C- and N-terminal extension)
- [x] add wwPDB CCD residues (`ccd:<ID>` with cache/offline, cached auto-recognition, inferred generic rotamers, metadata), rotamers for library/custom/CCD residues and CLI rotamers, PDB/mmCIF I/O (including `#PCHEADER` metadata), multi-chain/multi-model builds with layout/offsets
- [x] add side-chain validation for standard and spec residues (bond lengths/angles, ring closures/planarity), multi-model/chain validation APIs, alternate stereoisomer variants, internal insertion (`insert_residue(s)` / `append --insert-after`) with rigid-suffix relocation, insertion/header rewriting, and optional RDKit hydrogenation/optimization
- [x] add formal JSON Schemas (draft 2020-12) for specs, custom residue files, build/append manifests, rotamers and stereoisomers, and document the cleaned-up package architecture and public API
- [ ] add HETATM/hetero-residue policy and broader non-peptide/ligand chemistry support (see Limitations)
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

PeptideConstructor has two required runtime dependencies:
- `Biopython` for PDB/mmCIF IO.
- `Numpy` for coordinates calculation.

Optional dependencies are not in `install_requires`:

- Chemistry post-processing uses RDKit (tested here with RDKit 2025.09.3). It
  is imported lazily only when an *active* chemistry request
  (`add_hydrogens=True` or `optimize=True`) needs it; no-op requests
  (`chemistry: {}` or `{"add_hydrogens": false}`) skip RDKit entirely (see
  [Chemistry post-processing](#chemistry-post-processing)). Active chemistry
  commands fail with a clear error without RDKit; all other features work.
- JSON Schema validation (and the schema tests) uses `jsonschema` (4.x), an
  optional development/test dependency; the schema tests skip when it is
  absent. See [Formal JSON Schemas](#formal-json-schemas).

Python 3.10–3.13 are supported (`python_requires=">=3.10"`; classifiers list
3.10–3.13). Runtime test verification in this environment ran on Python
3.12.12; package and test sources (82 files) were AST-checked with
`feature_version=(3, 10)` and compile-checked in memory with Python 3.13
(whose Bio/numpy/pytest dependencies were unavailable, so the suite did not
run there), while Python 3.10/3.11 interpreters were unavailable.
`setup.cfg` configures mypy with `python_version = 3.10`. Earlier Python
versions are not supported or claimed. Version remains `0.2.1`;
packaging/release is deferred.

## Command line interface (PCcli)

After installation, the `PCcli` command can be called from your terminal. It
builds (DL-)peptide structures in PDB or mmCIF format (single- or multi-chain,
single- or multi-model), appends, prepends or inserts residues in an existing
chain, validates structures (single model/chain, all models, all chains with
inter-chain clashes), and inspects the modified-residue library/CCD cache.
Invocations without a subcommand default to `build`, so the historical
`PCcli -s ... -o ...` usage keeps working. Legacy build mode is selected only
when the first non-global argument starts with `-`; an unknown word such as
`buid` is reported as an unknown command (with a suggestion) instead of being
treated as a legacy build, and `buid -h` no longer prints build help.

```
PCcli --help                  # root help (bare `PCcli` also prints it and exits 0)
PCcli --version               # prints "PCcli 0.2.1" (also per subcommand/legacy)
PCcli COMMAND --help          # help for a subcommand
PCcli help                    # root help
PCcli help COMMAND            # same as `PCcli COMMAND --help`
```

| Command | Purpose |
|---|---|
| `build` | Build a peptide PDB/mmCIF from a sequence or JSON job spec (default command; supports CCD/custom keys, rotamers, stereoisomers, chemistry, multi-chain/multi-model layouts) |
| `append` | Append/prepend/insert residues in an existing PDB/mmCIF chain (C terminus by default; headers preserved or rewritten with `--rewrite-header`) |
| `validate` | Validate geometry, side chains, rings, chirality and clashes of a PDB or mmCIF structure (`--all-models`, `--all-chains`, inter-chain clashes) |
| `list` | List, filter or search built-in/custom entries, optionally cached CCD entries (`--include-ccd`) |
| `show` | Show details of one standard, library, alias, custom or `ccd:<ID>` residue key |
| `help` | Show root help or help for one command (`PCcli help [COMMAND]`) |

Quick start:

```
PCcli build -s AKSK -o standard.pdb
PCcli build -s A,S:phosphorylation,K -o modified.pdb
PCcli build -s A,S:phosphorylation,K -o modified.pdb --cap 1 --ss a,b,l
PCcli build -s A,custom:MYRES,K --residue-file my_residues.json --manifest build.json -o custom.pdb
PCcli build -s A,ccd:SEP,K --ccd-cache ccd_cache --ccd-offline -o ccd.cif
PCcli build -s A,S:phosphorylation,K --rotamers rotamers.json --format mmcif -o modified.cif
PCcli build -s P:hydroxylation --stereoisomers stereoisomers.json -o alt.pdb
PCcli build -s AK --add-hydrogens --optimize MMFF94 -o hydrogenated.pdb
PCcli build -s AK -o out.pdb --chain-id X --validate --manifest build.json
PCcli build -s AK -o out.pdb --dry-run --verbose
PCcli build --spec job.json
PCcli build --spec multi_chain.json
PCcli list --method phosphorylation
PCcli list --search phosphorylation --output-format json
PCcli list --include-ccd --source ccd --ccd-cache ccd_cache --ccd-offline
PCcli show S:phosphorylation
PCcli show ccd:SEP --ccd-cache ccd_cache --ccd-offline
PCcli validate modified.pdb -s A,S:phosphorylation,K
PCcli validate modified.cif -s A,S:phosphorylation,K
PCcli validate multi.cif --all-models --all-chains --ccd-cache ccd_cache --ccd-offline --json
PCcli validate modified.pdb --format json --output report.json
PCcli append -i in.pdb -o out.pdb -s S:phosphorylation,K
PCcli append -i in.pdb -o out.pdb -s A,G --terminus N
PCcli append -i in.pdb -o out.pdb -s G --insert-after 1 --rewrite-header
PCcli append -i in.pdb -o out.pdb -s A --no-preserve-header
PCcli append -i in.pdb -o out.pdb -s K --in-place --no-validate
```

The helper files (`my_residues.json`, `rotamers.json`, `stereoisomers.json`,
`job.json`, `multi_chain.json`) are described in the Custom/CCD residue,
[Stereoisomers](#stereoisomers) and JSON job spec sections below.
`--ccd-offline` requires the referenced CIF files to be present in the cache
directory (see CCD residues). Chemistry flags and the `chemistry` spec object
are described under [Chemistry post-processing](#chemistry-post-processing).

### Help, dispatch and global flags

- **Help and version.** `PCcli` with no arguments, `PCcli --help`, `PCcli -h`,
  `PCcli help` and `PCcli help --help` print the root help and exit 0. Every
  subcommand has `-h/--help`, `Examples:` in its help, and `--version`
  (`PCcli build --version`, `PCcli --version build`, `PCcli -s AK --version`,
  `PCcli help --version` all print `PCcli 0.2.1` and exit 0). `PCcli help
  COMMAND` (and `PCcli help COMMAND --help`) prints that command's help;
  `PCcli help UNKNOWN` reports `PCcli: error: unknown command 'UNKNOWN'` with
  a suggestion and exits 2. Root help documents examples, the exit-code
  convention, `PEPTIDECONSTRUCTOR_CCD_CACHE`, the shell completion scripts and
  legacy mode.
- **Unknown commands and options.** An unknown subcommand reports
  `PCcli: error: unknown command '<name>' (did you mean '<close match>'?)`
  (or `supported commands: ...` when there is no close match) on stderr and
  exits 2. Unknown options are reported with the subcommand usage line
  (`usage: PCcli build ...`, `PCcli build: error: unrecognized arguments:
  --model (did you mean '--models'?)`) and exit 2. Options are pre-scanned
  before argparse validation, so an unknown option is reported even when
  required arguments are missing (`PCcli append --bogus` reports
  `unrecognized arguments: --bogus`, not a missing-argument error). Help and
  version actions still work when an unknown option is present
  (`PCcli append --bogus --help` exits 0). Use `--` to treat a following token
  as a positional value (for example `PCcli show -- --bogus`).
- **Option abbreviation is disabled on every parser** (root, legacy build and
  all subcommands). Abbreviated spellings such as `build --model 2`, `--seq`,
  `--no-valid` or `show A --j` are rejected as unrecognized arguments (with a
  suggestion such as `did you mean '--models'?`), not auto-expanded. Only the
  documented full names and aliases work: `-s/--sequence`, `-o/--output`,
  `-i/--input`, `-cap/--cap`, `-ss/--ss/--secondary-structure`,
  `--model/--model-index` (`append`, `validate`), `--format`, `--output-format`
  (`list`; `--format` retained as alias), `--json`, `-q/--quiet`,
  `-v/--verbose` and `--version`.
- **Global flags.** `-q/--quiet` and `-v/--verbose` are accepted before or
  after the subcommand and in legacy mode, and are mutually exclusive
  (`PCcli build -q -v ...` exits 2 with `PCcli build: error: --quiet and
  --verbose are mutually exclusive`; legacy reports `PCcli: error: ...`).
  `--dry-run` is accepted by `build`, `append` and `validate` (before or after
  the subcommand, and by legacy build) and is rejected for `list`/`show`
  (`PCcli list: error: --dry-run is not supported for 'list'`, exit 2).
  `--quiet` suppresses informational stdout (success banners, bare-sequence
  notes, auto-selection notes, build's single-chain `--layout`/`--spacing`
  note, list's missing-CCD-cache note); validation warnings/errors, composer
  warnings and `error:` messages still go to stderr. Dry-run plans are printed
  even with `--quiet`. `--verbose` prints
  an effective-configuration line to stderr for `build`, `append`, `validate`
  and `list` (`verbose: list format=...`); `show` accepts `-q/-v` without
  extra output. `validate --json` and `validate -o FILE` output is not
  suppressed by `--quiet`; `list`/`show` primary output is not suppressed
  either.
- **Case and whitespace normalization.** `--format` and `--input-format`
  accept case-insensitive `pdb`/`mmcif` (and `--format text|json` on
  `validate`/`show`, `--output-format/--format table|json|csv` on `list`)
  with surrounding whitespace stripped and normalized to lowercase.
  `--optimize` accepts `MMFF94`/`UFF` case-insensitively (normalized
  uppercase), `--terminus {C,N}` is case-insensitive (normalized uppercase),
  `--layout {x,origin}` is case- and whitespace-insensitive (normalized
  lowercase), and `--cap` accepts `0`/`1`/`2`/`3` or the case-insensitive
  names `none`/`ace_nme`/`ace`/`nme` (normalized to integer `0`..`3`).
  `-ss` preset names (`l`, `a`, `b`, `la`, `lb`) remain case-sensitive; the
  spec file's `format` field remains strict lowercase `pdb`/`mmcif`, and
  `--source` choices remain lowercase `all`/`builtin`/`custom`/`ccd`.
- **Environment.** `PEPTIDECONSTRUCTOR_CCD_CACHE` sets the default CCD CIF
  cache directory (`<cache_dir>/<ID>.cif`); an explicit `--ccd-cache DIR` (or
  spec `ccd_cache`) overrides it, and otherwise the platform user cache is
  used. See [CCD residues](#ccd-residues-ccdid).

### Shell completion scripts

Optional completion scripts live in `scripts/`:

- `scripts/PCcli_completion.bash`: bash 3.2+ completion (no bash-completion
  package required) covering subcommands, options, option values and file/
  directory paths. Source it in the current shell with
  `source scripts/PCcli_completion.bash`; it registers
  `complete -F _pccli PCcli`. For permanent installation copy it to
  `/usr/local/etc/bash_completion.d/PCcli` or
  `~/.local/share/bash-completion/completions/PCcli` and start a new shell.
  For `python -m PeptideConstructor.PCcli`, register the same `_pccli`
  function on a wrapper name of your choice (as documented in the script
  header). The script syntax is checked with `bash -n` and completion behavior
  (subcommands, options, file/directory completion) is exercised by tests.
- `scripts/PCcli_completion.zsh`: zsh completion starting with
  `#compdef PCcli`, using `_arguments`, `_files` and `_describe` for
  subcommands, options and paths. Run `autoload -Uz compinit && compinit`
  then `source scripts/PCcli_completion.zsh`; for permanent installation
  source it from `~/.zshrc` after `compinit`, or copy/symlink it onto your
  `$fpath` as `_PCcli` and rerun `compinit`. The script is present and its
  content is covered by tests; its `zsh -n` syntax test skips when zsh is not
  installed (zsh was not installed in this environment, so zsh runtime
  behavior was not exercised here).

Both scripts are documentation/ergonomics helpers only; they do not change
`PCcli` behavior.

### Legacy usage

The historical invocation syntax (first argument starts with `-`) is accepted:

```
PCcli -s AaDdKSQym -o test.pdb
```

which generates a `test.pdb` file in the current working directory, containing
a peptide with the sequence `AaDdKSQym`. Uppercase letters indicate L amino
acids and lowercase letters indicate D amino acids. Legacy mode uses the same
`build` parser options, so the full option set below (including `--chain-id`,
`--validate`/`--no-validate`, `--fail-on-warnings`, `--ccd-online`,
`--dry-run`, `-q/--quiet`, `-v/--verbose`, `--version`) is available; option
abbreviation is disabled, and unknown options report the `PCcli:` / build
parser usage. The historical `success` banner is replaced by the unified
summary described under [Output header and PDB writing](#output-header-and-pdb-writing),
for example `==> Peptide 1A-2a-3D-4d-5K-6S-7Q-8y-9m has been generated and
saved to test.pdb (chain A, models: 1, validation: 0 error(s), 0 warning(s)).`
(the `==> May you good day !` line is no longer printed).

Secondary structure and capping can also be applied through `PCcli`:

```
PCcli -s AaDdKSQym -o test.pdb -ss a -cap 1
PCcli -s AKSK -o out.pdb --cap ace_nme --chain-id A --dry-run
```

**parameters** :

- `-s` / `--sequence` : peptide sequence. A letters-only value is read as a
  legacy one-letter sequence (uppercase = L, lowercase = D); library, custom
  and CCD tokens are described under Sequence syntax below. Bare
  letters-only values such as `ACE`, `NME` or a cached CCD ID (for example
  `SEP` when `SEP.cif` is cached) emit a non-fatal stderr note unless
  `--quiet` is given.
- `-o` / `--output` : output structure file name; PDB by default, or mmCIF when
  the suffix is `.cif`/`.mmcif` or `--format mmcif` is given
- `-ss` / `--ss` / `--secondary-structure` : (optional) secondary structure:
  - `l` for keeping the geometry defaults (default)
  - `a` for right-handed alpha-helix
  - `b` for beta sheet
  - `la` for left-handed helix
  - `lb` for mirror beta sheet

  Presets are case-sensitive. One preset applies to every residue. A comma- or
  whitespace-separated list (for example `-ss a,b,l`) provides one preset per
  input residue; explicit `(phi, psi_im1)` pairs are accepted only in a
  `--spec` file.
- `-cap` / `--cap` : (optional) capping; accepts integers or case-insensitive
  names (with surrounding whitespace stripped), normalized to integers:
  - `0` / `none` for no capping (default)
  - `1` / `ace_nme` for capping (`ACE` at the N terminal and `NME` at the C
    terminal)
  - `2` / `ace` for adding only `ACE` to the N terminal
  - `3` / `nme` for adding only `NME` at the C terminal
- `--format {pdb,mmcif}` : output format, case-insensitive with surrounding
  whitespace stripped.
- `--validate` / `--no-validate` : force validation on or off (mutually
  exclusive; validation is on by default). `--fail-on-warnings` exits 1 when
  validation warnings are reported (requires validation).
- `--dry-run` : print the resolved build plan without writing output/manifest
  (validation still runs in memory).
- `-q/--quiet`, `-v/--verbose` : suppress informational stdout or print the
  effective build configuration to stderr (mutually exclusive).

Legacy invocations keep the historical `USER  Sequence : ...` and
`USER  generated at ...` header format for single-chain, single-model PDB
output and the historical PDB layout; the success message is the unified
summary described above (it starts with `==> Peptide` and has no leading
space). Short `Sequence`
lines remain byte-identical to the historical format, and the historical
`USER  Sequence`, `USER  Models` and `USER  generated at` records end with a
trailing space before the newline. Every generated `USER` line is at most
80 columns: long `Sequence`/`Residues` records wrap only between complete
residue labels (`-`) or chains (`; `), `Map` records wrap only between
entries (`; `) and fields (`,`), and overlong indivisible tokens/fields use
a backslash continuation convention; multi-chain `Residues`/`Map` prefixes
percent-encode header-unsafe chain IDs (normal alphanumeric IDs are
unchanged). Newly generated headers always use the percent-encoded form;
`--rewrite-header` additionally recognizes legacy raw single-character
printable ASCII chain prefixes for compatibility (see Output header and PDB
writing). Coordinates
for standard Lys, Tyr, Trp and Leu follow the
corrected parent side-chain geometry (see Scientific notes), and capped
D-peptide terminal ψ follows the correction described under Capping. New
manifest fields are additive; mmCIF output stores generated/preserved header
lines as leading `#PCHEADER ` comment metadata (not native mmCIF categories),
and multi-chain/multi-model PDB output uses multi-chain headers (see Output
header and PDB writing).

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
  `-s/--sequence` help states this explicitly: bare letters-only strings
  including `ACE`, `NME` and `SEP` are legacy one-letter sequences
  (Ala-Cys-Glu, Asn-Met-Glu, Ser-Glu-Pro); use `--cap` for ACE/NME caps,
  `ccd:<ID>` for CCD components, `parent:method` for library residues, or
  comma/space-separated tokens for mixed sequences.
- **Bare-sequence stderr note (build and append only).** When `build` or
  `append` receives a legacy letters-only `-s` value that is `ACE`, `NME`, or
  the ID of a **cached** CCD component (for example `-s SEP` with `SEP.cif`
  present in the configured cache; checking the cache never accesses the
  network), it prints a non-fatal note to stderr and still builds/appends the
  legacy sequence:
  - build: `note: '-s ACE' is interpreted as the legacy one-letter sequence
    1A-2C-3E; use --cap for ACE/NME caps or 'ccd:ACE' for a CCD component`
    (the same wording is used when `ACE` comes from a spec `residues` value);
  - append: `note: '-s ACE' is interpreted as the legacy one-letter sequence
    1A-2C-3E; use ccd:ACE if you meant a CCD component (caps are not added by
    append)`.

  `--quiet` suppresses these notes. `validate` does not print this note; an
  uncached CCD ID does not trigger it, and ordinary legacy sequences such as
  `AKSK` produce no note.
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
  - `ccd:<ID>` for an on-demand wwPDB CCD component (see CCD residues). The
    component ID is normalized (surrounding whitespace stripped, uppercased)
    and must be exactly three ASCII alphanumeric characters (`[A-Z0-9]{3}`),
    for example `ccd:SEP` or `ccd:sep` resolving to `ccd:SEP`. Resolution
    requires a configured CCD provider: `PCcli` configures one automatically
    and resolves explicit `ccd:<ID>` keys from `--ccd-cache DIR` (default:
    `PEPTIDECONSTRUCTOR_CCD_CACHE` or the user cache) or, unless
    `--ccd-offline` is given (and unless a spec sets `ccd_offline: true`
    without `--ccd-online`), by fetching
    `https://files.rcsb.org/ligands/view/<ID>.cif`. Missing offline cache
    entries, invalid IDs, unsupported components and PDB-name collisions are
    errors (see CCD residues);
  - `ACE`/`NME` tokens are rejected when the value is parsed into tokens
    (for example `-s A,ACE` or a token list in a spec): caps are controlled
    with `--cap`;
  - a multi-letter token without `:` is rejected with an explanation that a
    bare letters-only string is a legacy one-letter sequence and custom
    residues/CCD components require the `custom:`/`ccd:` prefix.
- Empty or separator-only sequences are rejected. Unknown keys (including
  invalid legacy letters) report the 1-based token position and suggestions
  (for example `did you mean 'S:phosphorylation'?`). A `custom:<ID>` key
  without a file defining it includes a hint to pass `--residue-file`; a
  missing residue file is reported as a file-not-found error. A `ccd:<ID>` key
  error includes CCD cache/offline guidance.
- In a `--spec` file, `residues` may also be a JSON list of residue tokens;
  surrounding whitespace is stripped from each token and empty tokens are
  rejected.

### `build`

`build` is also the default when no subcommand is given.

| Option | Description |
|---|---|
| `-s`, `--sequence SEQ` | legacy one-letter sequence or comma/whitespace-separated residue tokens (standard/library/alias/`custom:<ID>`/`ccd:<ID>`); required unless supplied by `--spec` |
| `-o`, `--output FILE` | output structure path; required unless supplied by `--spec`. PDB by default; `.cif`/`.mmcif` suffix infers mmCIF; `--format` overrides |
| `-cap`, `--cap {0,1,2,3,none,ace_nme,ace,nme}` | capping mode: none/0 none, ace_nme/1 ACE+NME, ace/2 ACE only, nme/3 NME only; names are case-insensitive with surrounding whitespace stripped and are normalized to integer `0`..`3`; default `0` unless supplied by `--spec` |
| `-ss`, `--ss`, `--secondary-structure SS` | preset(s) (case-sensitive): `l` keep geometry defaults, `a` right-handed alpha-helix, `b` beta sheet, `la` left-handed helix, `lb` mirror beta sheet; one preset for all residues, or one comma/whitespace-separated preset per input residue (e.g. `a,b,l`); explicit `(phi, psi_im1)` pairs only via `--spec` |
| `--residue-file FILE` | JSON custom-residue file; repeatable |
| `--rotamers FILE` | JSON object mapping canonical 0-based input residue index strings (not 1-based PDB residue numbers/header positions; e.g. `"1"`) to lists of finite rotamer angles; applies to input residues and overrides spec `rotamers` |
| `--stereoisomers FILE` | strict JSON object mapping canonical 0-based input residue index strings (not 1-based PDB residue numbers/header positions) to `"default"` or `"alternate"`; eligible built-in library products only; overrides spec `stereoisomers` |
| `--add-hydrogens` | optional RDKit post-processing: add explicit hydrogens to all standard, uncapped, OXT-terminated chains/models (heavy-atom coordinates unchanged) |
| `--optimize {MMFF94,UFF}` | optional RDKit force-field optimization (case-insensitive; implies `--add-hydrogens`); all chains/models must be standard uncapped peptides |
| `--max-iters N` | integer in `1..1000000` (default `200`); only valid with `--optimize` or spec `chemistry.optimize`. Values above `1000000` are semantic errors (exit 1) rejected before RDKit or input validation |
| `--format {pdb,mmcif}` | output format (case-insensitive with surrounding whitespace normalized to lowercase); overrides spec `format` and `.cif`/`.mmcif` suffix inference |
| `--models N` | number of models to write (count, integer >= 1, default `1`); values > 1 use the multi-model builder/header; may come from spec `models`. Contrast with `append`/`validate` `--model`/`--model-index`, which select a single 0-based model index |
| `--spacing ANGSTROM` | gap in Angstrom between consecutive chains along +x (finite real in `[0, 1000000]`, default `10.0`; values above `1000000` are rejected cleanly as semantic errors, exit 1); may come from spec `spacing`. Has no effect for a single-chain build (a note is printed to stderr; used to position multiple chains). Final coordinates after layout/offset/models are separately validated against `|coord| <= 1000000` (see Coordinate bounds) |
| `--layout {x,origin}` | multi-chain placement: `x` (default) packs chains along +x with `--spacing`; `origin` builds every chain at its own coordinates (spacing ignored); per-chain `offset` applies after layout. Has no effect for a single-chain build (a note is printed to stderr; used to position multiple chains). Matching is case-insensitive with surrounding whitespace stripped and is normalized to lowercase in the manifest |
| `--chain-id ID` | chain ID for a single-chain build (default `A`). Must be a single printable non-whitespace ASCII character (`[!-~]`); invalid values exit 1 with `chain_id must be a single printable non-whitespace ASCII character, got ...`. Cannot be combined with a multi-chain `chains` spec (`--chain-id cannot be used with a spec file that defines 'chains'; set chain_id on each chain entry instead`); multi-chain definitions and per-chain `offset` remain spec-only. A non-`A` single-chain build uses the multi-chain builder/header with chain-prefixed `X=...`/`X:...` records (punctuation IDs percent-encoded), sets manifest `chain_id` to `X`, and validates/reports chain `X` |
| `--ccd-cache DIR` | wwPDB CCD `<ID>.cif` cache directory for `ccd:<ID>` keys (default: `PEPTIDECONSTRUCTOR_CCD_CACHE` or the user cache; created only when a fetched CIF is written) |
| `--ccd-offline` / `--ccd-online` | mutually exclusive. `--ccd-offline` never accesses the network for `ccd:<ID>` keys (missing cache entries are errors); `--ccd-online` allows network access when a cached CIF is missing and overrides a spec `"ccd_offline": true`. Without either flag, a spec's `ccd_offline` value is used (default `false`) |
| `--spec FILE` | JSON job spec (schema version 1) |
| `--manifest FILE` | write a JSON manifest describing the build |
| `--validate` / `--no-validate` | mutually exclusive; force automatic validation on (default, and overrides a spec `"validate": false`) or skip it. Validation is on by default unless the spec sets `"validate": false` |
| `--fail-on-warnings` | exit 1 when validation reports warnings (requires validation; no output or manifest is written on failure, and existing output/manifest files are left untouched). Combining with `--no-validate` or spec `"validate": false` is an error: `--fail-on-warnings requires validation (do not combine with --no-validate / spec validate: false)` |
| `--dry-run` | print the resolved build plan to stdout without writing output or manifest (validation still runs in memory; parent directories are not created; a missing output path is still an error; `--quiet` does not suppress the plan, while the single-chain `--layout`/`--spacing` stderr note is still printed unless `--quiet`) |
| `-q`, `--quiet` | suppress informational stdout (success banner, bare-sequence notes) and the single-chain `--layout`/`--spacing` stderr note; warnings and errors still go to stderr; dry-run plans are still printed |
| `-v`, `--verbose` | print the effective build settings line to stderr (for example `verbose: build chains=1 output=out.pdb format=pdb models=1 layout=x spacing=10.0 cap=0 validation=on chemistry=off chain=A`) |
| `--version` | print `PCcli 0.2.1` and exit 0 |

`--spec` and `-s/--sequence` are mutually exclusive. Explicit CLI flags
override the corresponding spec fields (`-o`, `--cap`, `--ss`, `--manifest`,
`--validate`/`--no-validate`, `--rotamers`, `--stereoisomers`, `--format`,
`--models`, `--spacing`, `--layout`, chemistry flags, `--ccd-cache`,
`--ccd-offline`/`--ccd-online`). Validation flags override the spec's
`validate` boolean: `--validate` forces validation on even when the spec sets
`"validate": false`, and `--no-validate` skips it; without either flag the
spec value (default `true`) wins. `--ccd-offline` forces offline resolution
and `--ccd-online` forces online resolution; without either flag a spec's
`"ccd_offline"` value (default `false`) is used. CLI chemistry flags merge
with spec `chemistry` and CLI values win; `--max-iters` without optimization
or optimization without hydrogens is a semantic error (exit 1). CLI
`--residue-file` paths are combined with the spec's `residue_files` and
deduplicated by file identity (same path spelling, relative path, symlink or
hard link; genuinely different files defining the same ID still error). When
the spec defines `chains`, global `--cap`, `--ss/--secondary-structure` and
`--rotamers`/`--stereoisomers` flags are rejected (set them per chain), and
`--chain-id` is rejected (set `chain_id` on each chain entry); `--models`,
`--spacing`, `--layout`, `--format`, `-o`, `--manifest`,
`--validate`/`--no-validate`, `--fail-on-warnings`, chemistry flags and CCD
flags still apply globally. The overall defaults are `cap` 0, secondary
structure `"l"`, `models` 1, `spacing` 10.0, `layout` `"x"`, chain ID `"A"`
and PDB output; a missing output path is an error. Output, manifest, spec,
residue files and rotamers/stereoisomers files are checked for path collisions
before writing. Relative
paths (including paths inside a spec file and the CCD cache path) are resolved
as given relative to the current working directory, not relative to the spec
file's directory. A literal `-` is not accepted for any build path option
(`--output`, `--manifest`, `--spec`, `--residue-file`, `--rotamers`,
`--stereoisomers`, `--ccd-cache`): it fails with exit code 1 and
`<what> '-' is not supported: provide a file path (stdin/stdout conventions
are not implemented)` (for example `--output '-' is not supported: provide a
file path (stdin/stdout conventions are not implemented)`), and no file named
`-` is created. A spec whose `output`, `manifest`, `residue_files[i]` or
`ccd_cache` is `"-"` is rejected with the same wording using
`spec 'output'`, `spec 'manifest'`, `spec 'residue_files[0]'` or
`spec 'ccd_cache'`; stdin/stdout conventions are not implemented. The same
literal-`-` rejection with the standard `<what> '-' is not supported: provide
a file path (stdin/stdout conventions are not implemented)` message applies to
`validate`, `list` and `show` (see their sections).

For a single-chain build (`residues`/`-s`, including `models > 1` or a non-`A`
`--chain-id`, or a `chains` spec with exactly one chain), `--layout` and
`--spacing` have no effect because they position multiple chains relative to
each other. If the effective `layout` is not `x` or the effective `spacing` is
not `10.0` (whether from CLI flags or spec fields), a non-fatal note is
printed once to stderr:
`note: --layout/--spacing have no effect for a single-chain build (they position multiple chains relative to each other)`. The note is suppressed by
`--quiet`, is still printed by `--dry-run` (the plan still shows the resolved
`layout` and `spacing` values), and is printed after the `--verbose` line when
both are used. Multi-chain builds (two or more chains) and default values
(`layout: x`, `spacing: 10.0`) never print the note.

#### JSON job spec (`--spec`)

A spec file is a JSON object with `schema_version: 1` and these fields:

| Field | Description |
|---|---|
| `schema_version` | required, must be the integer `1` |
| `residues` | single-chain mode: required unless `chains` is used, mutually exclusive with `chains`. A string parsed with the same auto-detect/token rules as `-s`, or a JSON list of residue tokens; list tokens are stripped of surrounding whitespace and empty tokens are rejected |
| `chains` | multi-chain mode: optional non-empty list of chain objects with keys `chain_id`, `residues` and optional `secondary_structure`, `cap`, `rotamers`, `stereoisomers`, `offset`. `chain_id` must be a unique single printable non-whitespace ASCII character; per-chain fields follow the same rules as top-level single-chain fields. With `chains`, top-level `residues`, `secondary_structure`, `cap`, `rotamers` and `stereoisomers` are rejected; `chemistry` still applies globally to all chains/models; schema errors use `chains[i]` context |
| `secondary_structure` | optional; one preset string, or a list with one entry per input residue (caps excluded) whose entries are preset strings (`l`, `a`, `b`, `la`, `lb`) or explicit `[phi, psi_im1]` pairs of finite real numbers (booleans and strings rejected) |
| `cap` | optional real integer `0`–`3` (default `0`; booleans rejected) |
| `rotamers` | optional JSON object mapping canonical non-negative integer strings (`"0"`, `"2"`; no signs or leading zeros) to lists of finite real numbers (booleans/strings rejected). Single-chain mode only; indices are 0-based input residues. Values must match each residue's expected count; CCD inferred generic rotamers are usable where available. `--rotamers FILE` overrides this field |
| `stereoisomers` | optional JSON object mapping canonical non-negative integer strings to `"default"` or `"alternate"`; single-chain mode only (use per-chain fields with `chains`), indices are 0-based input residues; only eligible built-in library products accept `"alternate"`. `--stereoisomers FILE` overrides this field |
| `chemistry` | optional object for optional RDKit post-processing with fields `add_hydrogens` (bool, default `false`), `optimize` (bool, default `false`), `force_field` (`"MMFF94"` or `"UFF"`, default `"MMFF94"`, matched case-insensitively with surrounding whitespace stripped), `max_iters` (integer in `1..1000000`, default `200`). Unknown fields/wrong types are rejected; `optimize: true` requires `add_hydrogens: true`, and a present `max_iters` requires `optimize: true`. `max_iters` out of range is rejected during spec validation (exit 1, no output) before RDKit or input validation. An empty `{}` or `{"add_hydrogens": false}` (no active flag; a `force_field`-only object is also accepted) is a true no-op: RDKit is not imported or required, the standard-only chain restriction is not applied, no hydrogens are added, validation is unchanged and manifest `chemistry` is `null`. Active requests apply to all chains/models, which must all be standard uncapped 20-residue peptides with terminal OXT |
| `residue_files` | optional list of custom-residue file paths |
| `output` | optional non-empty output structure path; required overall if `-o` is not given |
| `manifest` | optional non-empty manifest path |
| `validate` | optional boolean, default `true`. `build --validate` overrides `"validate": false`; `build --no-validate` skips validation |
| `format` | optional strict-lowercase `"pdb"` or `"mmcif"` (the spec field is not case-normalized; CLI `--format` is); overrides `.cif`/`.mmcif` suffix inference. Without it, `.cif`/`.mmcif` output suffixes select mmCIF and all other suffixes default to PDB |
| `models` | optional integer >= 1 (default `1`; booleans rejected). Values > 1 duplicate the chains into models 0..`models`-1 |
| `spacing` | optional finite real number in `[0, 1000000]` (default `10.0`; booleans rejected). Minimum x-axis gap between consecutive chains; values above `1000000` are rejected cleanly. Final coordinates after layout/offset/models must also satisfy `|coord| <= 1000000` (see Coordinate bounds) |
| `layout` | optional `"x"` (default; bounding-box packing along +x with `spacing`) or `"origin"` (no automatic chain translation; `spacing` ignored); per-chain `offset` is applied after either layout. Matching is case-insensitive with surrounding whitespace stripped; the parsed spec and manifest store lowercase `"x"`/`"origin"` |
| `ccd_cache` | optional non-empty string; CCD cache directory (same semantics as `--ccd-cache`) |
| `ccd_offline` | optional boolean (default `false`); forbids network access for CCD resolution (same semantics as `--ccd-offline`). `build --ccd-online` overrides `"ccd_offline": true`; without either CLI flag the spec value applies |

Per-chain `offset` (in `chains`, not top-level single-chain mode) is an
optional list/tuple of three finite real numbers `[dx, dy, dz]`, each with
absolute value `<= 1000000`, added to every atom of that chain after layout
placement; offsets do not shift the packing positions computed for subsequent
chains. Each individual `spacing`/offset value being in range does not
guarantee that the resulting final coordinates stay in range; the final
coordinate bound is validated separately (see Coordinate bounds). Chain
`chemistry` is not allowed (it is top-level only).

Spec parsing is strict: duplicate JSON keys at any nesting level, non-finite
constants (`NaN`, `Infinity`, `-Infinity`), overflowing floats (for example
`1e999`), invalid UTF-8, malformed JSON, a missing spec file, unknown fields,
a missing or unsupported `schema_version` and wrong field types are all
rejected with the spec path and exit code 1. `secondary_structure` is
early-validated entry by entry with the spec path (`secondary_structure[i]`,
or `chains[i]['secondary_structure'][j]`), rejecting unknown presets and
malformed/non-finite explicit pairs before building. Preset errors read for
example `spec file '<path>': invalid secondary_structure: 'secondary_structure' must be one of 'l', 'a', 'b', 'la' or 'lb', got 'alpha'` (or `chains[0]['secondary_structure'] must be one of ...` for a per-chain preset),
with no duplicated allowed-preset list. A length mismatch detected during
build also carries the spec path and, for per-chain entries, chain context:
top-level `spec file '<path>': invalid secondary_structure: secondary_structure must contain one entry per input residue: expected N, got M`, and per-chain `spec file '<path>': chains[0] (chain_id='A'): invalid secondary_structure: secondary_structure must contain one entry per input residue: expected N, got M`. Field paths such as
`chains[0]['secondary_structure'][1]` are quoted cleanly (no malformed nested
quotes). The Python API `build_peptide` raises the corresponding legacy
`ValueError` messages (`ss must be one of ...`, `secondary_structure must contain one entry per input residue: ...`) without the spec/chain prefix.
The `--rotamers` JSON file uses the same strict JSON parser, and `--stereoisomers` uses it too;
their errors likewise exit 1 before any output is written. Setup/chemistry
semantic errors (for example `--max-iters` without optimization or above
`1000000`, spacing/offset beyond `1000000`, invalid stereoisomer eligibility
or unsupported chemistry residues/caps, and final coordinate-bound violations
after layout/offset/models) are also reported as `error: ...`
with exit code 1; chemistry limits are checked before RDKit or input
validation. Validation flags override the spec: `--validate` turns validation
on even when the spec sets `"validate": false`, and `--no-validate` skips
validation regardless of the spec (mutually exclusive with `--validate`).
`--fail-on-warnings` with `"validate": false` (or `--no-validate`) is a
semantic error (exit 1). Likewise `--ccd-online` overrides spec
`"ccd_offline": true`. In the manifest, `input` preserves the supplied
value (including surrounding whitespace), while per-residue `input_key`
values are stripped.

Example `job.json`:

```json
{
  "schema_version": 1,
  "residues": "A,S:phosphorylation,K",
  "secondary_structure": ["a", "b", [-60.0, -50.0]],
  "rotamers": {"1": [60.0]},
  "cap": 1,
  "format": "pdb",
  "output": "spec_build.pdb",
  "manifest": "spec_build.json",
  "validate": true
}
```

Example `multi_chain.json` (chains, models, spacing, CCD, mmCIF):

```json
{
  "schema_version": 1,
  "chains": [
    {
      "chain_id": "A",
      "residues": "A,S:phosphorylation,K",
      "rotamers": {"1": [60.0]}
    },
    {
      "chain_id": "B",
      "residues": ["G", "ccd:SEP"],
      "cap": 1,
      "secondary_structure": "b"
    }
  ],
  "models": 2,
  "spacing": 5.0,
  "layout": "x",
  "format": "mmcif",
  "ccd_cache": "ccd_cache",
  "ccd_offline": true,
  "output": "multi.cif",
  "manifest": "multi.json"
}
```

Example `rotamers.json` for `--rotamers` on a single-chain build (indices
refer to 0-based uncapped input residues; each value must match the residue's
expected angle count):

```json
{
  "1": [60.0]
}
```

Example `stereoisomers.json` (0-based uncapped input residues; only eligible
built-in library products accept `"alternate"`):

```json
{
  "0": "alternate"
}
```

#### Validation before writing

Build validation is on by default (a spec may opt out with `"validate": false`;
`--validate` forces it on, `--no-validate` skips it, and the two flags are
mutually exclusive). `--fail-on-warnings` requires validation and turns
warning-only results into a failure:

- single-chain, single-model builds (`residues` or `-s`, `models` 1): clean →
  no extra output and the success summary (see Output header and PDB
  writing); warnings only → full validation summary to stderr and
  output/manifest still written; errors → summary to stderr and **no output
  and no manifest** written (exit code 1, existing output/manifest files left
  untouched). The manifest `validation` object is
  `{ok, errors, warnings, issues}`. With `--fail-on-warnings`, warnings also
  exit 1 with no output/manifest written and existing files untouched; the
  validation summary is still printed to stderr and the success summary is
  not printed.
- single-chain builds with `models > 1`: the built chain (default `A`, or the
  `--chain-id` value) is validated in every model; issue entries carry
  `chain_id` (the built chain ID) and `model_id`; summary starts `Validation:
  X error(s), Y warning(s) across N model(s).` and issue lines include
  `model M chain <chain_id>`. The manifest uses the four-key aggregate shape
  `{ok, errors, warnings, issues}` with those annotations on each issue. A
  single-model build with `--chain-id X` validates and reports chain `X`
  (standard single-chain summary) and stores the chain ID at manifest
  `chain_id`; its manifest `validation` object is the standard four-key
  aggregate.
- `chains` builds: every chain is validated in every model, and inter-chain
  heavy-atom clashes are
  checked in every model with the clash cutoff. For `models == 1` the manifest
  `validation` object aggregates results as
  `{ok, errors, warnings, issues, chains: [{chain_id, ok, errors, warnings, issues}, ...]}`
  and adds `interchain_clashes` when inter-chain clashes occur; aggregate
  per-residue issues carry `chain_id`, and the stderr summary reads
  `Validation: E error(s), W warning(s) across N chain(s).` with per-chain
  issue lines `@ chain <ID> residue ...` and inter-chain clash lines
  `@ interchain: ...`. For `models > 1` the payload additionally contains a
  `models` decomposition list (each entry has `model_id`, `ok`, `errors`,
  `warnings`, `issues`, `chains`) and each chain entry has a `models` list
  (per-model `{model_id, ok, errors, warnings, issues}`); inter-chain clash
  entries have `chain_id: null` and `model_id`; the stderr summary reads
  `Validation: E error(s), W warning(s) across C chain(s) and M model(s).`
  with `@ chain <ID> model <M> ...` and `@ model <M> interchain: ...` issue
  lines.
- Per-chain/model error context: errors → summary to stderr, no output and no
  manifest, exit code 1; warnings → summary to stderr, output/manifest
  written. Clean → no extra output. `--fail-on-warnings` also fails on
  warnings (including multi-chain inter-chain clash warnings), exits 1, and
  writes neither output nor manifest.

`--no-validate` (or `"validate": false` in a spec) skips validation. Skipped
validation is recorded with `ok: null`, zero error/warning counts and empty
`issues` lists at the top level and per reported chain/model entry (legacy
shapes retained). The success summary then reports `validation: skipped`.
`--validate` overrides a spec `"validate": false`; `--fail-on-warnings` with
`--no-validate` or spec `"validate": false` is a semantic error (exit 1,
message `--fail-on-warnings requires validation (do not combine with
--no-validate / spec validate: false)`).

`--dry-run` performs the in-memory build and validation, prints the
deterministic plan to stdout (see below), and returns 1 if validation would
block writing (errors, or warnings with `--fail-on-warnings`) without creating
output or manifest or parent directories. Plan fields are:

```
Dry run: build
sequence: 1A-2K (chain A)
output: out.pdb (pdb)
manifest: none
models: 1
layout: x spacing: 10.0
validation: on (warnings fail: false)
chemistry: off
```

For `chains` specs the plan instead starts `Dry run: build`, `chains: N`, then
one `chain <id>: <labels> cap=<n> ss=<arg>` line per chain (with
`offset=[dx, dy, dz]` when set), followed by the same `output`/`manifest`/
`models`/`layout`/`validation`/`chemistry` lines. `validation: off` appears
with `--no-validate` (or spec `"validate": false`), `validation: on (warnings
fail: true)` with `--fail-on-warnings`, and active chemistry renders as
`chemistry: add_hydrogens=True optimize=False force_field=MMFF94
max_iters=200`. Validation warnings/errors are printed to stderr during
dry-run; `--quiet` does not suppress the plan. For a single-chain build with
non-default effective `layout`/`spacing`, the single-chain note above is also
printed to stderr during dry-run unless `--quiet`; the plan still shows the
resolved `layout`/`spacing` values. A missing output path is still an error,
and output/manifest parent directories must already exist.

`--quiet` suppresses the success summary, bare-sequence notes and the
single-chain `--layout`/`--spacing` note (validation warnings/errors remain on
stderr). `--verbose` prints the effective build configuration line to stderr
before building; when both `--verbose` and the single-chain note apply, the
note follows the verbose line. Neither flag changes the validation exit code
or the manifest content.

Build order is: stereoisomer variant → secondary structure → rotamers →
caps → optional chemistry post-processing → validation → output write. When
active chemistry is requested, validation therefore checks the post-processed
hydrogenated/optimized structure: optimization may produce warning-level
geometry deviations (or errors), and errors still block output/manifest.
Chemistry scope errors (caps, modified/CCD/custom residues, missing OXT,
input hydrogens/altlocs, non-standard chains/models) fail before validation
and before any file is written. A no-op chemistry request (`{}` or
`{"add_hydrogens": false}`) skips chemistry entirely, so validation checks
the unchanged structure and manifest `chemistry` is `null`. Validation
includes backbone geometry, standard side-chain atom presence and geometry,
spec-residue side-chain geometry, sibling bond-angle checks, OXT geometry,
ring-closure/planarity checks, chirality, intra-residue and intra-chain
clashes and (for multi-chain builds) inter-chain clashes; it is strictly
geometric (see Scientific validation).

#### Output header and PDB writing

For legacy input (a letters-only string) or a token list containing only
standard one-letter tokens, the historical header is kept:

```
USER  Sequence : 1A-2K-3S-4K
USER  generated at 2026-12-18 14:00:22
```

These two historical lines each end with a single trailing space before the
newline (not visible in the block above), and `USER  Models` records also end
with a trailing space. Short `USER  Sequence : ...` records stay
byte-identical to the historical format. Every generated `USER` line is at
most 80 columns and wraps only at safe boundaries:

- `Residues` and `Sequence` wrap only between complete residue labels (`-`)
  and chains (`; `); a custom ID containing hyphens (for example
  `custom:MY-RES`) is never split at its internal hyphen.
- CLI builders pass structured token boundaries to the wrapper, so the
  splits above are exact. Calling the raw wrapper (`wrap_user_record`, the
  `_wrap_user_record` compatibility seam) with an unstructured `Residues`
  string is a best-effort fallback: raw text carries no token boundaries, so
  a hyphenated `custom:` ID followed by a label-like suffix (for example
  `1custom:A-2B-3K`) is ambiguous between one custom token and several
  residue labels. The fallback uses a conservative longest custom-ID
  interpretation: it keeps a hyphenated `custom:` entry as one atom (so
  `1custom:A-2B-3K` is not split after `custom:A-` or `custom:A-2B`) and
  reconstructs the full content, which may keep what were separate labels in
  one atom. CLI output is unaffected because it always supplies structured
  atoms.
- `Map` wraps only between map entries (`; `) and fields (`,`); continuation
  lines repeat the `USER  Map : ` prefix (not the chain or entry prefix).
- An indivisible token or field that is longer than the available width on a
  line by itself uses a reserved backslash continuation convention: the
  preceding physical line's content ends with `\` and each continuation
  line's content begins with `\` (an intermediate continuation line both
  begins and ends with `\`). To recover the exact logical content, strip a
  trailing `\` from each physical line body and a leading `\` from
  continuation line bodies, then concatenate in order. Generated residue
  keys, methods and sites never contain a backslash; overlong custom IDs,
  methods and sites are tested.

For the standard-only sequence used above, the final trailing space is
preserved at the end of the record (for example 18 alanines still form one
80-column line, whereas 19 or more residues wrap; a wrap leaves the `-`
delimiter at the end of the preceding line).

For extended input (any library, alias, custom or CCD token), `PCcli` writes a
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
characters. CCD entries appear in `Map` with their normalized key, for
example `2=ccd:SEP(SEP,parent=A,method=ccd)`; `Residues` keeps the input
spelling (`2ccd:sep` for `-s ccd:sep`), while `Map` and manifest
`resolved_key` use `ccd:SEP`. When an alternate stereoisomer is selected for
an eligible product, its `Map` entry appends `,stereoisomer=alternate`
(for example `1=P:hydroxylation(...,site=CG,stereoisomer=alternate)`);
default-variant entries are unchanged.

Multi-chain PDBs (any `chains`-based spec, including a single chain,
single-chain builds with `--models > 1`, and single-chain builds using a
non-`A` `--chain-id`) use chain-prefixed headers instead of `USER  Sequence`:
single-chain `chains` specs and non-`A` `--chain-id` builds write `Residues`
records starting with `<chain>=` and `Map` records starting with
`<chain>:` (for example `USER  Residues : X=1A-2K` or, for chain `:`,
`USER  Residues : %3A=1A-2K:fluorination-3K`). The default single-chain
single-model build with chain `A` keeps the unprefixed legacy `Sequence`
(or `Residues`/`Map` for extended tokens) records. In
multi-chain `Residues` records (`chain=...`) and `Map` records
(`chain:position=...`), chain IDs are percent-encoded: characters in
`[A-Za-z0-9_-]` are written unchanged and every other UTF-8 byte is written
as uppercase `%XX` (so `%` becomes `%25`). For example `:`→`%3A`, `=`→`%3D`,
`;`→`%3B`, `,`→`%2C`, `(`→`%28`, `)`→`%29`, and `\`→`%5C`; normal
alphanumeric IDs (`A`, `B`, ...) are unchanged. New headers always emit this
encoded form. `--rewrite-header` decodes the prefix to match the raw chain
ID and detects whether the original header used the chain-prefixed style,
preserving it for single-chain `chains` specs while plain single-chain
headers keep the unprefixed `Sequence`/`Residues`/`Map` style. For rewrite
compatibility it also recognizes legacy raw single-character printable ASCII
chain prefixes (`!`..`~`, including `\`, `%`, `!`, `"`, `;`, `:`, `=`, etc.)
on `Residues`/`Map` entry starts, both on the first entry and after a `; `
chain separator; old legacy lines are replaced rather than duplicated, and
all 94 printable ASCII chain IDs rewrite idempotently to the encoded style.
A legacy raw `\` chain ID is disambiguated statefully from the backslash
continuation marker (for example `USER  Residues : \=...` / `USER  Map :
\:...` is a legacy raw `\` chain entry and rewrites to `%5C=` / `%5C:`,
whereas a leading `\` is a continuation marker only after an open trailing
`\` or when the content is not a legacy entry start). For a build with chain A
`A,N:deamidation`, chain B `G,ccd:SEP` (`cap: 1`) and `models: 2`:

```
USER  Residues : A=1A-2N:deamidation; B=1ACE-2G-3ccd:SEP-4NME
USER  Map : A:2=N:deamidation(ASP,alias_of=D); B:3=ccd:SEP(SEP,parent=A,
USER  Map : method=ccd)
USER  Models : 2
USER  generated at 2026-12-18 14:00:22
```

Map entries are prefixed with the chain ID (`A:`, `B:`) and appear only for
non-standard residues (aliases, library, custom, CCD); `USER  Models : N` is
written only when `models > 1`. All multi-chain `Residues`/`Map` records are
wrapped so that every line is at most 80 columns (continuation lines repeat
the `USER  Residues : ` or `USER  Map : ` prefix); embedded control
characters are refused. `mmCIF` output never
contains PDB `USER` records; instead, generated/preserved/rewritten header
lines are written verbatim as leading mmCIF comment lines
`#PCHEADER <line>` before `data_` (see mmCIF `#PCHEADER` metadata below), and
the same metadata is also available in the manifest.

The PDB body is produced by `Bio.PDB.PDBIO`, which writes a PDB `MODEL` block
per model when `models > 1`; mmCIF output uses `Bio.PDB.MMCIFIO` and mmCIF
input uses `MMCIFParser`, which avoids the Biopython 1.86 PDBIO Cl/Br element
column quirk (see Limitations). `--format`/spec `format` wins over suffix
inference; otherwise `.cif`/`.mmcif` output suffixes select mmCIF and all
other suffixes default to PDB. Input files for `append` and `validate` infer
the format from `.pdb`/`.ent` vs `.cif`/`.mmcif` suffix (or `--input-format`
for `validate`); unknown input suffixes are errors. Malformed or
coordinate-less PDB inputs (empty, whitespace-only, `REMARK`-only, or
`MODEL`/`ENDMDL` blocks with no atoms) produce a clear parse error such as
`no models or atoms were parsed` / `no atoms were parsed` (exit 1) instead of
an internal `Model 0 not found` error.

The output file is written atomically (same-directory temporary file plus
`os.replace`). Newly created output/manifest files get mode `0o666 & ~umask`;
when overwriting an existing regular file, its mode is preserved. Output and
manifest paths ending in a directory separator are rejected (no file is
created), existing directory targets are rejected, and parent directories
must already exist. If the output path is a symlink, the symlink itself is
replaced by a new regular file (the symlink target is left untouched) and the
replacement gets the default mode; the path-collision guard resolves real
paths conservatively. The guard refuses (exit code 1) when `output` and
`manifest` are the same file or when `output`/`manifest` resolves to the
`--spec` file, any `--residue-file`, the `--rotamers` file or the
`--stereoisomers` file, so input files are never overwritten.
When both `output` and `--manifest` are requested, the two temporary files
are prepared before either target is replaced: a manifest preparation failure
(for example an over-long manifest name or a missing manifest directory)
leaves no new output, removes temporary files and leaves any existing output
untouched. The final two `os.replace` calls are still sequential rather than a
single atomic swap across both paths: if the second replacement itself fails,
the output may already have been replaced while the manifest was not. Output
and manifest are both written only after validation succeeds (or is skipped);
validation errors or `--fail-on-warnings` leave existing files untouched.

The success message is printed to stdout unless `--quiet` is given. It uses
capped labels joined by `-` (multi-chain labels are `CHAIN:...` separated by
`; `), has no leading space, no `May you good day` line, and reports the
effective chain(s), model count and validation status:

```
==> Peptide 1A-2S:phosphorylation-3K has been generated and saved to modified.pdb (chain A, models: 1, validation: 0 error(s), 0 warning(s)).
```

With `--chain-id X` the message reads `(chain X, models: 1, validation: ...)`;
multi-chain builds read `(chains: A, B, models: 1, validation: ...)`; skipped
validation reports `validation: skipped`; and active chemistry appends
`, chemistry: enabled` inside the parentheses. `--verbose` additionally prints
the effective build configuration line to stderr; validation warnings/errors
are also printed to stderr (the success line is not printed when validation
errors or `--fail-on-warnings` prevent writing).

Coordinate bounds and serialization validation: `io.MAX_COORDINATE_MAGNITUDE`
is `1000000.0`. Multi-chain `spacing` must lie in `[0, 1000000]`, chain
`offset` components must satisfy `|component| <= 1000000`, and the CLI,
spec loader and Python API reject larger/non-finite input values before
serialization. Those individual input bounds do not guarantee that the final
coordinates stay in range: `build_multi_chain` validates every final atom
coordinate after layout placement, per-chain offsets and model duplication;
any non-finite coordinate or one with `abs(coord) > 1000000` raises
`ValueError` naming the chain, model, residue, atom, coordinate and limit:
finite overflow uses `Final coordinate bound exceeded for chain 'B' model 0 residue 'ALA' (id=(' ', 1, ' ')) atom 'N': coordinate x=... exceeds the safe magnitude limit 1000000 (MAX_COORDINATE_MAGNITUDE); reduce spacing/offset`; non-finite values use `Final coordinate bound validation failed for chain ... coordinate x=nan is not finite (safe magnitude limit 1000000); reduce spacing/offset` (malformed coordinate arrays report `invalid coordinates` with the same context). CLI `build`
prefixes the spec path where applicable (`spec file '<path>': Final coordinate bound exceeded ...`) and exits 1 without writing output or
manifest (an existing output file is left untouched). Consequently
`spacing=1000000` with two chains fails the final-coordinate build check for
both PDB and mmCIF even though each input value is individually valid, while
`spacing=9999` with two chains stays within the final bound and succeeds in
mmCIF but fails PDB serialization (chain B x coordinates exceed the PDB
`9999.999` field limit). Serialization additionally validates coordinates:
`structure_to_text(..., "pdb")` refuses coordinates whose 3-decimal rounded
value falls outside the Biopython `%8.3f` field range `-999.999 .. 9999.999`
(raises `ValueError` naming the atom/residue/chain, suggesting mmCIF output or
smaller spacing/offset; the CLI exits 1, writes no output/manifest and leaves
any existing output file untouched). mmCIF accepts finite coordinates with
`|coord| <= 1000000` that convert to finite `numpy.float32`, and rejects
larger, non-finite or float32-overflowing values with `ValueError` and no
`RuntimeWarning` leak. Thus a build with `spacing=10000` can fail PDB
serialization cleanly while mmCIF succeeds, while `spacing=1e308` is rejected
for both formats.

mmCIF `#PCHEADER` metadata: when a structure is serialized to mmCIF with
header lines (build headers, append preserved headers or `--rewrite-header`
output), each validated header line is prepended as an mmCIF comment line
`"#PCHEADER " + line`, preserving the line content and original line ending.
`io.read_structure_header_lines` / `io.read_pdb_header_lines` recover only
leading `#PCHEADER` comment lines that occur before the first non-comment
mmCIF content (`data_`, `_`, `loop_`, `save_`) — ordinary comments and blank
lines before `data_` are skipped, and lines that merely look like
`#PCHEADER ` inside the mmCIF body (for example in a semicolon text field)
are ignored. They strip the prefix and preserve line endings verbatim,
`MMCIFParser` and `parse_structure` ignore them, and normal mmCIF input
without such comments returns `[]`. These are comments, not native mmCIF
categories or an official mmCIF standard; other mmCIF consumers may ignore
them. Build and append preserve or rewrite headers for both PDB and mmCIF.
Header readers use strict UTF-8 decoding and raise `ValueError` naming the
path for invalid UTF-8 (CLI parse errors report `utf-8` context and exit 1).
Header lines are still restricted to single lines without embedded newlines,
NUL, or control/separator characters: all C0 controls except tab, DEL
(`U+007F`), all C1 control characters (`U+0080`–`U+009F`, including
`U+0085`), and Unicode line separators (`U+2028`/`U+2029`) are rejected,
while tab and non-control Unicode characters above `U+009F` are preserved.
The error names `header_lines[i]` and reports `control characters (C0, DEL or C1) or Unicode line separators`; malformed metadata is rejected before
writing. The same rules apply to PDB and mmCIF headers.

`append --rewrite-header` on a multi-chain structure rebuilds the generated
`USER` metadata for **all polymer chains** in the selected model, not only the
selected chain. Generated-line recognition matches the generated
`Sequence`/`Residues`/`Map`/`Models`/`generated at` grammar, including
backslash continuation lines and legacy raw single-character printable ASCII
chain prefixes (`!`..`~`, including `\`, `%`, `!`, `"`, `;`, `:` and `=`) on
`Residues`/`Map` entry starts (first entry and after `; `). Exactly one final
set of generated lines is kept: previously generated lines, legacy raw
lines, their continuation lines and stale fragments are replaced rather than
duplicated, and repeated rewrites are idempotent without header growth (the
result matches a fresh build of the same final sequence apart from the
timestamp). Original header style is preserved: a single-chain build from a
`chains` spec keeps its chain-prefixed `Residues`/`Map` records (`X=...` /
`X:...`, with punctuation chain IDs percent-encoded such as `%5C=`), while
plain single-chain headers keep the unprefixed `Sequence`/`Residues`/`Map`
style. Chain prefixes are decoded and compared against raw chain IDs; a
legacy raw `\` chain ID such as `USER  Map : \:2=...` is disambiguated
statefully from the backslash continuation marker, keeps its annotation and
rewrites to `%5C:...`. Valid original `Map` `alias_of=` alias entries are
validated through the catalog and preserved when the chain position, PDB name
and chirality still match the structure; valid alternate
`stereoisomer=alternate` annotations are recovered the same way, including
from legacy raw-prefix headers. Alias tokens newly added or inserted by the
CLI are captured directly, so for example rewriting after appending `G` to
`A,N:deamidation,K` yields `USER  Residues : 1A-2N:deamidation-3K-4G` and
`USER  Map : 2=N:deamidation(ASP,alias_of=D)`, matching a fresh build. When
no valid original alias `Map` entry exists (for example a structure-only PDB without
header annotations, or a stale/invalid/unmatched entry), a
standard-equivalent alias is indistinguishable from its standard residue
from the structure alone, and rewrite normalizes it to the inferred standard
token (for example `1A-2D-3K`; documented limitation). Custom non-generated
header lines are preserved, including same-label custom lines such as
`USER  Sequence : custom user line`; legacy custom non-generated lines are
also preserved. Three documented caveats: manual lines that intentionally
mimic the generated grammar (for example
`USER  Map : 2=old(Q3W,parent=S,method=phosphorylation)`) are treated as
generated records and replaced; custom lines whose content starts or ends
with the reserved `\` continuation marker are treated as generated
continuations/fragments and replaced; and unmarked pre-backslash-wrapper
hard-split fragments that do not themselves match the generated grammar (for
example an unmarked mid-field continuation line) cannot be distinguished
from custom same-label lines and are preserved verbatim. If any polymer chain
cannot be inferred/rewritten, the command fails with a clear error naming
that chain (`cannot rewrite header for chain 'A' ... could not infer final sequence`) and writes no
output; an existing output file is left untouched. Missing or corrupt
built-in residue library data needed during rewrite propagates as a clean
data-path error instead of being reported as an inference/unknown-residue
failure (see CLI limitations).

Alternate locations (altlocs): `append`/prepend/insertion preserve all
alternate atom conformers (`DisorderedAtom`) and alternate residue conformers
(`DisorderedResidue`) of existing residues. Boundary geometry uses the
Bio.PDB-selected altloc; repositioning the terminal/prefix carbonyl `O` moves
only the selected altloc child; insertion's rigid transform moves every
altloc child of the suffix together; newly added residues have blank altloc
and are not disordered; `DisorderedResidue` OXT removal removes all altloc
children. Serialized PDB/mmCIF output preserves existing altloc children and
their identifiers. Insertion is atomic on failure.

#### Manifest (`--manifest`)

`--manifest FILE` writes an optional JSON manifest (schema
`manifest.schema.json`) together with the output. Both temporary files are
prepared before either target is replaced (see Output header and PDB
writing), and the manifest is written only when validation does not report
errors (or validation is skipped, and not when `--fail-on-warnings` fails on
warnings). It contains:

- `schema_version`: `1`; `tool_version`: `"0.2.1"`.
- `input`: single-chain mode: the sequence value as supplied (string or token
  list, including surrounding whitespace); multi-chain mode: a list of the
  chain inputs in order.
- `chain_id` (single-chain mode only): the built chain ID, `"A"` by default or
  the `--chain-id` value (single printable non-whitespace ASCII character);
  multi-chain manifests have no top-level `chain_id` (each `chains[i]` entry
  carries its own). The schema treats top-level `chain_id` as optional for
  backward compatibility with manifests from earlier versions, while the
  current runtime always emits it for single-chain builds.
- `position_base`: `0` in both single-chain and multi-chain manifests. It
  documents that manifest residue `position` values are 0-based input-residue
  indices; PDB residue numbers and `USER` header positions remain 1-based.
  Like `chain_id`, the schema property is optional for legacy manifests, but
  the current runtime always emits `position_base: 0`.
- `residues` (single-chain): one object per input residue with `position`
  (0-based input index; see `position_base`), `input_key`, `resolved_key`,
  `kind` (`standard`,
  `library`, `alias`, `custom` or `ccd`), `pdb_name`, `chirality`, `parent`,
  `method`, `site`, `equivalent_to` and `provenance`. Standard entries have
  `parent`, `method`, `site`, `equivalent_to` and `provenance` set to `null`;
  alias entries carry metadata (for example `N:deamidation`: `kind: "alias"`,
  `resolved_key: "D"`, `pdb_name: "ASP"`, `parent: "N"`,
  `method: "deamidation"`, `site: "ND2"`, `equivalent_to: "D"`); novel
  library/custom entries carry spec metadata; CCD entries have `kind: "ccd"`,
  normalized `resolved_key` (e.g. `ccd:SEP` for input `ccd:sep`), `pdb_name`
  equal to the component ID, `parent` `A` (L) or `a` (D), `chirality`
  `L`/`D`, `method: "ccd"`, `site: ""`, `equivalent_to: null`, and a
  `provenance` object with `mode: "ccd"`, provider fields, `chem_comp_metadata`
  and `rotamers` metadata listed under CCD residues. Entries selected as an
  alternate stereoisomer gain `"stereoisomer": "alternate"` (default entries
  have no such field).
- `chains` (chains-based specs, and single-chain builds with `models > 1`):
  list of chain objects with `chain_id`, `input`, `cap`,
  `secondary_structure`, `rotamers`, `stereoisomers`, `offset` (three floats
  each with absolute value `<= 1000000`, or `null`) and `residues`.
  Top-level `rotamers` and `stereoisomers` are `null` for chains-based builds
  and per-chain mappings are normalized objects or `null`; single-chain
  builds with `models > 1` retain top-level
  `residues`/`cap`/`secondary_structure`/`rotamers`/`stereoisomers` and add a
  one-entry `chains` list (with the built chain ID, including a non-`A`
  `--chain-id`). Per-chain `position` values are also 0-based
  (`position_base: 0`); single-chain builds with a non-`A` `--chain-id` and
  `models == 1` keep the single-chain manifest shape (top-level `residues`,
  `chain_id`, `position_base`).
- `rotamers`: normalized object mapping index strings to float lists, or
  `null` (always `null` for chains-based builds); `stereoisomers`: normalized
  object mapping index strings to `"default"`/`"alternate"`, or `null`.
- `cap`, `secondary_structure`, `output`: as used for single-chain builds;
  chains-based builds put per-chain values in `chains` and keep top-level
  `output` only.
- `models`: integer >= 1; `spacing`: float in `[0, 1000000]`; `layout`:
  normalized lowercase `"x"` or `"origin"`; `format`: `"pdb"` or `"mmcif"`;
  `chemistry`: `null` when no chemistry was requested **or the request was a
  no-op** (`{}` / `{"add_hydrogens": false}`), otherwise the payload described
  under Chemistry post-processing (shared `backend`, options and `reports`,
  with `max_iters` in `1..1000000` or `null`; for a single processed
  model/chain the report fields are also promoted to the top level).
- `catalog`: catalog metadata from `catalog_info`, including `schema_version`,
  `generated_at`, `sha256`, `sources` (built-in data metadata and custom file
  list), `builtin_counts` (`parents`: 39, `methods`: 20, `products`: 390,
  `novel`: 384, `aliases`: 6), `custom_count`, `custom_keys`, `custom_files`
  and `ccd` (`enabled`, `cache_dir`, `offline`, `cached_count`, `cached_ids`,
  `resolved_count`, `resolved_ids`, `resolved_keys`, `resolved` mapping each
  resolved `ccd:<ID>` to `{key, pdb_name, parent, chirality, method, site,
  source, atom_count, atom_names, rotamer_count, rotamer_dihedrals,
  provenance, chem_comp_metadata}`, and `notes`).
- `validation`: single-chain builds use `{ok, errors, warnings, issues}`;
  chains-based builds add `chains: [{chain_id, ok, errors, warnings, issues,
  models?}, ...]`, aggregate issues carry `chain_id`, and inter-chain clashes
  add `interchain_clashes`; chains-based builds with `models > 1` add a
  top-level `models` decomposition list and a per-chain `models` list (see
  Validation before writing). Single-chain multi-model builds keep the four-key
  aggregate with issue entries annotated by `model_id` and `chain_id` (the
  built chain ID). `errors` and
  `warnings` are counts, and `issues` entries have `severity`, `code`,
  `residue_id`, `message`, `value` and `expected` (plus optional
  `chain_id`/`model_id` annotations). `code` is an open-ended string, so new
  validation issue codes (`missing_atom`, `intra_residue_clash`, etc.) need
  no manifest-schema change. Issue numeric values are finite, JSON-safe
  Python floats/ints (non-finite values become `null`). When validation is
  skipped, `ok` is `null`, counts are 0 and `issues` is empty (top level and
  per reported chain/model entry).

Abridged manifest example for a build with
`-s A,S:phosphorylation,K -o modified.pdb --manifest build.json` (the
`residues` list, `catalog.sources` and catalog CCD metadata/cache path are
shortened here):

```json
{
  "schema_version": 1,
  "tool_version": "0.2.1",
  "input": "A,S:phosphorylation,K",
  "chain_id": "A",
  "position_base": 0,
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
  "rotamers": null,
  "stereoisomers": null,
  "models": 1,
  "spacing": 10.0,
  "layout": "x",
  "format": "pdb",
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
    "custom_files": [],
    "ccd": {
      "enabled": true,
      "cache_dir": "/path/to/ccd_cache",
      "offline": false,
      "cached_count": 0,
      "cached_ids": [],
      "resolved_count": 0,
      "resolved_ids": [],
      "resolved_keys": [],
      "resolved": {}
    }
  },
  "validation": {
    "ok": true,
    "errors": 0,
    "warnings": 0,
    "issues": []
  },
  "chemistry": null
}
```

Abridged multi-chain manifest shape for a `chains` spec with `ccd_cache:
"ccd_cache"`, `ccd_offline: true`, chain `A` (`A,S:phosphorylation,K` with
rotamer index 1) and chain `B` (`A,ccd:SEP,K`); `catalog.sources`,
most `catalog.ccd` metadata and all but one residue entry per chain are
shortened here:

```json
{
  "schema_version": 1,
  "tool_version": "0.2.1",
  "input": ["A,S:phosphorylation,K", "A,ccd:SEP,K"],
  "position_base": 0,
  "chains": [
    {
      "chain_id": "A",
      "input": "A,S:phosphorylation,K",
      "cap": 0,
      "secondary_structure": "l",
      "rotamers": {"1": [60.0]},
      "stereoisomers": null,
      "offset": null,
      "residues": [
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
            "notes": "Internal length/angle/dihedral values computed from CCD SEP ideal coordinates (fetched 2026-12-18); product names map P->P1 and O1P/O2P/O3P->O1/O2/O3."
          }
        }
      ]
    },
    {
      "chain_id": "B",
      "input": "A,ccd:SEP,K",
      "cap": 0,
      "secondary_structure": "l",
      "rotamers": null,
      "stereoisomers": null,
      "offset": null,
      "residues": [
        {
          "position": 1,
          "input_key": "ccd:SEP",
          "resolved_key": "ccd:SEP",
          "kind": "ccd",
          "pdb_name": "SEP",
          "chirality": "L",
          "parent": "A",
          "method": "ccd",
          "site": "",
          "equivalent_to": null,
          "provenance": {
            "mode": "ccd",
            "component_id": "SEP",
            "component_name": "PHOSPHOSERINE",
            "formula": "C3 H8 N O6 P",
            "source": "wwPDB CCD"
          }
        }
      ]
    }
  ],
  "rotamers": null,
  "stereoisomers": null,
  "models": 1,
  "spacing": 10.0,
  "layout": "x",
  "format": "pdb",
  "output": "multi.pdb",
  "catalog": {
    "schema_version": 1,
    "generated_at": "2026-12-18",
    "sha256": "c694a3d76bb248dd4dc508a1cc855ba71f3f74a880cfa94a90faff57ba9ebf09",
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
    "custom_files": [],
    "ccd": {
      "enabled": true,
      "cache_dir": "ccd_cache",
      "offline": true,
      "cached_count": 8,
      "cached_ids": ["CSO", "DAL", "GLY", "HYP", "MLY", "MSE", "SEP", "TPO"],
      "resolved_count": 1,
      "resolved_ids": ["SEP"],
      "resolved_keys": ["ccd:SEP"],
      "resolved": {
        "ccd:SEP": {
          "key": "ccd:SEP",
          "pdb_name": "SEP",
          "parent": "A",
          "chirality": "L",
          "rotamer_count": 3,
          "rotamer_dihedrals": [
            ["N", "CA", "CB", "OG"],
            ["CA", "CB", "OG", "P"],
            ["CB", "OG", "P", "O1P"]
          ]
        }
      },
      "notes": "CCD components are resolved on demand from explicit 'ccd:<ID>' keys and lazily recognized by spec_for_pdb_name() when <ID>.cif already exists in the provider cache or is resolved in memory; spec_for_pdb_name() never triggers a network fetch for missing cache entries."
    }
  },
  "validation": {
    "ok": true,
    "errors": 0,
    "warnings": 0,
    "issues": [],
    "chains": [
      {"chain_id": "A", "ok": true, "errors": 0, "warnings": 0, "issues": []},
      {"chain_id": "B", "ok": true, "errors": 0, "warnings": 0, "issues": []}
    ]
  },
  "chemistry": null
}
```

### Stereoisomers

Built-in novel library products whose modification creates a single new
tetrahedral stereocenter with four distinct ligands have an opt-in
**alternate** variant in addition to the default geometry. Variant data is
generated deterministically by `PeptideConstructor.stereochemistry`; it is
not a conformational search and makes **no absolute R/S descriptor or
biological stereospecificity claim**. The eligible set is 94 products
(verified structurally from the library spec data, not from key-name
assumptions):

- 90 C-H substitution products (5 methods: `hydroxylation`, `fluorination`,
  `chlorination`, `bromination`, `iodination` at the 9 aliphatic `CH2` sites
  Pro `CG` and `CB` of Arg, Asn, Asp, Gln, Glu, Leu, Lys and Met; L + D),
  which replace one of two diastereotopic hydrogens and create a tetrahedral
  stereocenter with three distinct heavy substituents plus one implied H;
- 2 Met oxidation products (`M:oxidation`, `m:oxidation`), a stereogenic
  sulfoxide sulfur; and
- 2 Met ethylation products (`M:ethylation`, `m:ethylation`), a sulfonium
  sulfur with three distinct carbon substituents plus a lone pair.

Products explicitly **not** eligible include `M:methylation`/`m:methylation`
(CE and the new C1 are both terminal methyls, so the sulfonium center is
achiral), Ile `CB` C-H substitution products (the substituted Ile CB is a
quaternary center with three parent heavy neighbors, outside the supported
two-parent-neighbor CH2 construction), aromatic C-H sites (planar; reflection
is degenerate), Ala/Thr methyl C-H sites (not stereogenic), Val CB (two
identical methyl groups), the `A:hydroxylation`/`a:hydroxylation` Ser
aliases, Cys sulfenic acid `C:oxidation`/`c:oxidation` (only one heavy
neighbor), and all other methods, standard residues, caps, aliases, custom
residues and CCD components.

All 94 eligible products retain their alternate variant and the reflection
math is unchanged. For an eligible default product the alternate is built by
reflecting the new substituent (and all downstream new atoms) across the
plane through the site atom and its two parent heavy neighbors, keeping all
bond lengths, angles and other internal geometry; only the reflected atoms'
`AtomSpec` values are recomputed (rounded to 6 decimals). The alternate spec
is verified by reconstruction, bond-length/angle invariance, chirality volume
flip, unchanged CA chirality and no nonbonded heavy-atom contact below the
1.8 Å near-overlap guard, and differs from the default only in reflected
geometry plus a `provenance["stereoisomer"]` record; `key`, `pdb_name`,
`parent`, `chirality`, `method`, `site` and atom order/elements/refs are
unchanged. The alternate is a single reflected epimer, not an experimentally
validated structure and **not energy-minimized**. The 1.8 Å guard only rejects
near-overlapping atoms; it is not proof of a physically clash-free structure.
Fixed-template reflected epimers can retain short nonbonded heavy-atom
contacts inherited from the template/refinement and may require rotamer
adjustment or external minimization before use.

**Honest steric-contact audit.** `provenance["stereoisomer"]` records a full
heavy-atom contact audit for both the alternate and the default variant in
`steric_contacts` / `default_steric_contacts`. The audit is defined on the
isolated residue geometry in the standard builder local frame
(`initialize_res(SpecGeo(spec, geometry(parent)))`), before peptide-embedded
repositioning of backbone `O`; it includes all heavy atoms (backbone
`N`/`CA`/`C`/`O` plus every side-chain atom), excludes 1-2 and 1-3 pairs
(graph distance >= 3 bonds), and computes a vdW ratio
`distance / (r_i + r_j)` using Bondi radii (`C` 1.70, `N` 1.55, `O` 1.52,
`S` 1.80, `P` 1.80, `F` 1.47, `Cl` 1.75, `Br` 1.85, `I` 1.98 Å; other
elements fall back to 1.70 Å). Each record reports the definition,
`min_distance_angstrom`, `min_vdw_ratio`, minimizing pairs, pair counts,
entries below 2.7 Å (`pairs_below_2_7_angstrom`) and below vdW ratio 0.85
(`pairs_below_vdw_ratio_0_85`), and `has_short_contacts`. The metadata also
stores `clash_warning` / `clash_warning_message` for the alternate,
`default_clash_warning` / `default_clash_warning_message` for the default,
`min_nonbonded_distance_angstrom`, `clash_cutoff_angstrom` and
`clash_cutoff_note`, which states that the 1.8 Å cutoff is only a
near-overlap guard and **not a physical clash-free guarantee**. Short
contacts are reported honestly rather than silently rejected (only the 1.8 Å
near-overlap guard rejects a variant). Current audit statistics over the 94
eligible products:

- alternate variant: 0/94 have minimum distance < 2.5 Å; 28/94 < 2.7 Å;
  86/94 < 3.0 Å; 14/94 have minimum vdW ratio < 0.8 and 40/94 < 0.85;
  `clash_warning` (either threshold) is set for 56/94;
- default variant: 0/94 have minimum distance < 2.7 Å; 6/94 have minimum vdW
  ratio < 0.85 (`D`/`d` bromination and chlorination, and `N`/`n`
  chlorination; `default_clash_warning` is set for those 6/94, with minimum
  distance ~2.91-2.92 Å and ratios 0.8457-0.8483).

Representative alternate short contacts in the isolated local frame:
`P`/`p:bromination` `O···Br1` 2.5116 Å (ratio 0.7453);
`P`/`p:iodination` `O···I1` 2.5208 Å (0.7202);
`P`/`p:chlorination` `O···Cl1` 2.5162 Å (0.7695);
`P`/`p:hydroxylation` `O···O1` 2.5616 Å (0.8426);
`P`/`p:fluorination` `O···F1` 2.5677 Å (0.8588);
`N`/`n:fluorination` `ND2···F1` 2.5792 Å (0.8540);
`D`/`d:fluorination` `OD2···F1` 2.5930 Å (0.8672);
`Q`/`E` fluorination/hydroxylation `O···F1`/`O···O1` ~2.648-2.674 Å;
`M`/`m:iodination` `CE···I1` 2.7377 Å (0.7439);
`M`/`m:bromination` and `M`/`m:chlorination` `CE···Br1`/`CE···Cl1`
2.7235/2.7228 Å (ratios 0.7672/0.7892, both < 0.8). For the L product
`P:fluorination` embedded in a standard peptide context
(`A,P:fluorination,K`), peptide-embedded repositioning of the local
carbonyl `O` raises the `O···F1` separation to ~2.6245 Å, while the audit
above remains the isolated-frame reference. These values are geometric
diagnostics, not energy or experimental evidence; rotamer adjustment or
external minimization is recommended before using flagged alternates.

Python API (`PeptideConstructor.stereochemistry`; the listed names are
exported at package top level):

- `stereoisomer_eligibility(residue, catalog=None)` returns a JSON-safe dict
  with `key`, `pdb_name`, `kind`, `eligible`, `variants`
  (`["default", "alternate"]` or `[]`), `category`
  (`c_h_substitution`/`sulfoxide`/`sulfonium`/`null`), `site_atom`,
  `reference_atoms`, `new_atoms`, `reflected_atoms` and `reason`. Unknown keys
  raise `ValueError`; ineligible resolvable residues are reported with an
  explanation.
- `stereoisomer_variants(residue, catalog=None)` returns
  `("default", "alternate")` or `()`; `has_alternate_stereoisomer(...)`
  returns a bool; `alternate_stereoisomer_spec(...)` returns the alternate
  `ResidueSpec` (rejecting ineligible or already-alternate inputs);
  `stereoisomer_geo(residue, variant="alternate", catalog=None)` and
  `apply_stereoisomer(geo_or_key, variant="alternate", *, catalog=None)`
  materialise a fresh `SpecGeo` without mutating inputs;
  `validate_stereoisomer_variant(...)` builds one residue and returns its
  `ValidationReport`; constants `DEFAULT_VARIANT`, `ALTERNATE_VARIANT` and
  `STEREOISOMER_VARIANTS` are exported.
- `build_peptide(sequence, ..., stereoisomers={index: "default"|"alternate"})`,
  `seq2pep(..., stereoisomers=...)`, `build_multi_chain` per-chain
  `stereoisomers`, `append_residue`/`append_residues(..., stereoisomers=...)`
  and `insert_residue`/`insert_residues(..., stereoisomers=...)` accept
  0-based indices into the uncapped input/added/inserted residues (caps are
  excluded from index numbering). Variant names are strict lowercase and only
  eligible built-in library products may be selected; even an explicit
  `"default"` entry for a standard, alias, custom, CCD or ineligible product
  is rejected with context naming the index, residue and reason. `"alternate"`
  is applied before secondary-structure presets and rotamers; omitted or
  `"default"` entries keep the historical geometry and produce no alternate
  metadata.

CLI: `PCcli build ... --stereoisomers FILE` and `PCcli append ...
--stereoisomers FILE` (including `--insert-after`) load a strict JSON object
mapping canonical 0-based index strings to `"default"` or `"alternate"` (same
shape as the `stereoisomers.json` example above, for example
`{"1": "alternate"}` for index 1); `--stereoisomers` overrides a single-chain
spec's `stereoisomers` field, while `chains` specs take per-chain
`stereoisomers` (global CLI `--stereoisomers` is rejected with `chains`).
For example, `PCcli build -s A,P:hydroxylation,K --stereoisomers
stereoisomers.json -o alt.pdb` with `{"1": "alternate"}` selects the
alternate `P:hydroxylation`. Invalid JSON, wrong types/variants, non-canonical
keys, out-of-range indices, ineligible residues, path collisions with input
files and append/insertion errors fail with exit 1 before any output or
mutation.

Header and manifest behavior:

- PDB `USER  Map` entries for an alternate selection append
  `,stereoisomer=alternate` inside the entry parentheses, for example
  `2=P:hydroxylation(Q2W,parent=P,method=hydroxylation,site=CG,stereoisomer=alternate)`.
  Long Map records wrap at 80 columns with the `USER  Map : ` prefix repeated
  on continuation lines, so the annotation may be split across lines (for
  `-s P:hydroxylation` the output is
  `USER  Map : 1=P:hydroxylation(Q2W,parent=P,method=hydroxylation,site=CG,`
  followed by `USER  Map : stereoisomer=alternate)`). Default and omitted
  selections are unchanged.
- The manifest stores the normalized mapping in top-level `stereoisomers`
  (`{"1": "alternate"}` or `null`; always `null` for `chains` builds, which
  store it per chain) and adds `"stereoisomer": "alternate"` to the affected
  `residues[i]` entry; default entries have no such field. Single-chain
  multi-model builds carry the mapping at top level, in the one-entry
  `chains[0]` and in `residues[i]`.
- mmCIF stores headers only as `#PCHEADER` comments (see Output header and
  PDB writing); the structure itself carries no variant marker, so reloaded
  residues are validated from coordinates/catalog rather than header text.
- `append --rewrite-header` regenerates the annotation for appended/inserted
  alternate residues and preserves an existing `,stereoisomer=alternate`
  annotation of pre-existing residues by matching input `USER  Map` position
  and PDB residue name (including after prepend/insertion shifts, and from
  legacy raw single-character chain-prefix headers). The same rewrite
  recovers valid original `alias_of=` entries and retains alias tokens newly
  appended/inserted by the CLI; stale/invalid/unmatched alias annotations
  normalize to the inferred standard token (see Output header and PDB
  writing). The default
  `--preserve-header` copies the input header verbatim and does not add
  annotations for newly added residues. On a multi-chain structure,
  `--rewrite-header` rebuilds generated metadata for all polymer chains (see
  Output header and PDB writing).

### Chemistry post-processing

`PeptideConstructor.chemistry` provides an optional RDKit-backed
hydrogenation/force-field post-processor, a pluggable post-processor
contract and chemistry metadata access. RDKit is optional (tested here with
RDKit 2025.09.3; not in `install_requires`), imported lazily inside the
functions that need it, and never at package or CLI import time. If RDKit is
missing, *active* chemistry calls raise `ImportError` (CLI: `error: chemistry
post-processing failed: ...`, exit 1, no output or manifest written);
no-op requests (`add_hydrogens=False` and `optimize=False`) do not import or
require RDKit; `rdkit_available()` returns `False` for introspection.

Scope of the built-in RDKit backend (for active requests): exactly one selected standard
20-amino-acid peptide chain per API call, with the standard heavy-atom set
and a terminal `OXT` on the last residue. Caps (`ACE`/`NME`), hetero
atoms/waters, novel library/custom/CCD residues (for example Qxx/Rxx
products, `SEP`, `HYP`, `MSE`), missing/extra heavy atoms, input hydrogens,
alternate locations, non-standard elements and non-zero perceived formal
charges are rejected with a clear `ValueError` naming the offending
residue/atom. Standard-equivalent library aliases (`N:deamidation`,
`Q:deamidation`, `A:hydroxylation` and their D counterparts) resolve to
standard `ASP`/`GLU`/`SER` PDB names and standard geometry, so a chain built
from an alias is accepted by active chemistry as a standard residue chain
when it satisfies the standard uncapped OXT-terminated heavy-atom contract
(novel `Qxx`/`Rxx` products, custom and CCD residues remain rejected). This
is a neutral-valence convenience interface: no
pH/protonation/tautomer model is applied (RDKit's neutral valence perception
is used), only neutral chains are accepted (any perceived non-zero formal
charge is rejected), and modified/ligand chemistry would require external
tools and parameterised force fields. D residues use
the standard PDB names with chirality encoded in coordinates; the backend
checks the signed `N-CA-C-CB` volume before and after optimization so a
force field cannot silently invert a CA center, and never relabels residue
names.

Python API (top-level exports `postprocess_structure`,
`postprocess_structure_with_report`, `rdkit_available`, `run_postprocessor`,
`validate_postprocessed_structure`, `chemistry_metadata_for_key`; module
`PeptideConstructor.chemistry`):

- `postprocess_structure(structure, *, backend="rdkit",
  add_hydrogens=True, optimize=False, force_field="MMFF94", max_iters=200,
  model_id=0, chain_id=None)` returns a new structure; the input is never
  mutated (a deep copy is returned) and other chains/models are preserved
  unchanged in the copy. `postprocess_structure_with_report` returns
  `(new_structure, report)`. The backend processes one selected chain in one
  selected model; when `chain_id=None`, the selected model must contain
  exactly one chain or a `ValueError` asks for an explicit chain id. For a
  no-op request (`add_hydrogens=False, optimize=False`), the selected scope
  is still resolved (so a multi-chain model without an explicit `chain_id`
  still raises `ValueError`), non-standard/capped structures are accepted
  (the standard-chain restriction is not applied), and an unmodified deep
  copy is returned. The JSON-safe no-op report has `backend: "rdkit"` (the
  requested/default backend; the only schema enum value), `rdkit_version: null`, `max_iters: null`, `hydrogens_added: 0`, energy fields
  (`energy_before`, `energy_after`, `energy_delta`, `energy_unit`),
  `converged` and `optimization_return_code` set to `null`,
  `restriction: "none (no-op: standard-chain restriction not applied)"`, and
  `notes` explaining that it is a no-op returned without importing RDKit or
  applying standard-chain restrictions, that `backend` records the
  requested/default backend, and that `rdkit_version` is null because RDKit
  was not imported. RDKit is not imported on the no-op path.
- `add_hydrogens=True` uses RDKit `AddHs(addCoords=True)` to add explicit
  hydrogens with generic unique per-residue names `H1`, `H2`, ... (avoiding
  existing heavy-atom names), element `H`, occupancy `1.0` and B-factor
  `0.0`. Existing heavy atoms keep names, order, elements, occupancy and
  B-factor; their coordinates stay bit-identical when `optimize=False` and
  are updated from RDKit when `optimize=True`. `add_hydrogens=False` returns
  an unmodified deep copy without adding atoms, requires `optimize=False`,
  and skips RDKit and the standard-chain restriction (no-op path).
- `optimize=True` requires `add_hydrogens=True` and minimizes the
  hydrogenated structure with RDKit `MMFF94` (default) or `UFF`
  (`force_field` case-insensitive; `max_iters` integer in `1..1000000`,
  default 200; out-of-range values raise `ValueError` before RDKit or
  standard-chain validation).
  The report is a JSON-safe dict with `backend`, `rdkit_version`, `model_id`,
  `chain_id`, `residue_count`, `heavy_atom_count`, `add_hydrogens`,
  `optimize`, `force_field`, `max_iters` (`null` when not optimizing),
  `hydrogens_added`, `energy_before`, `energy_after`, `energy_delta`,
  `energy_unit` (`kcal/mol` when optimizing, else `null`), `converged`,
  `optimization_return_code`, `restriction` and `notes`. Active reports keep
  `restriction: "selected standard 20-amino-acid chain only; no caps, hetero, modified/library/CCD/custom residues or input hydrogens"`, `backend: "rdkit"` and a non-null `rdkit_version` string. Energies are RDKit
  MMFF94/UFF single-point values in `kcal/mol`; they are not a validation of
  conformational quality, energetic ranking or physical accuracy.
- `validate_postprocessed_structure(original, processed)` checks the
  structural contract used by the pluggable post-processor: model/chain/
  residue IDs, order and names, original atom names/order/elements preserved,
  finite coordinates, unique atom names per residue, and allows additional
  atoms (for example hydrogens); it returns a JSON-safe summary.
  `run_postprocessor(structure, postprocessor, *, validate=True)` calls a
  callable or an object with `.postprocess(structure)` on a deep copy and
  validates the returned structure when `validate=True`. This contract is for
  external minimizers (see Post-processing Tools Recommendation); failures
  raise a clear `ValueError` and the original structure is never passed to the
  post-processor.
- `chemistry_metadata_for_key(key, catalog=None)` returns a JSON-safe summary
  for a standard key, cap, library product/alias, custom residue, resolved CCD
  component or `ResidueSpec`: parsed `chem_comp_metadata` (formal charges,
  leaving atoms, bond orders, aromatic bonds) is copied as stored metadata,
  not a protonation/charge model; built-in library and custom specs report
  absent metadata unless custom provenance carries `chem_comp_metadata`.

CLI build flags and spec: `--add-hydrogens`, `--optimize {MMFF94,UFF}`
(implies `--add-hydrogens`), `--max-iters N` (integer in `1..1000000`,
default 200, requires optimization), and the spec `chemistry` object
(`add_hydrogens`, `optimize`, `force_field`, `max_iters`; strict JSON types,
unknown fields rejected; `optimize: true` requires `add_hydrogens: true`,
`max_iters` requires `optimize: true`; `max_iters` in `1..1000000`, values
outside the range or non-integer/boolean values are rejected during spec
validation with exit 1 before RDKit or input validation). An empty `{}` or
`{"add_hydrogens": false}` (no active flag) is a **true no-op**: it does not
import or require RDKit, does not enforce the standard-only chain restriction,
adds no hydrogens, leaves validation unchanged and writes manifest
`"chemistry": null`. CLI flags merge with spec `chemistry` and CLI values
win; `--max-iters` without optimization or optimization without hydrogens is
an error (exit 1), and CLI `--max-iters` above `1000000` is rejected as a
semantic error (exit 1) before RDKit or input validation (while non-integer
or `< 1` values are argparse exit-2 errors). Example spec:

```json
{
  "schema_version": 1,
  "residues": "AK",
  "chemistry": {
    "add_hydrogens": true,
    "optimize": true,
    "force_field": "MMFF94",
    "max_iters": 200
  },
  "output": "hydrogenated.pdb",
  "manifest": "hydrogenated.json"
}
```

Unlike a single API call, CLI build applies chemistry to **every chain in
every model** (models outer, chains inner) for active requests and requires
every one to be a standard uncapped OXT-terminated chain (standard-equivalent
aliases build as standard residues and are accepted); any unsupported
chain/residue fails atomically before output or manifest is written. A no-op
request skips this step entirely (so caps/modified/CCD chains are not
rejected). Build order is stereoisomer variant → secondary structure →
rotamers → caps → chemistry → validation → output write. Validation
therefore inspects post-processed coordinates:
optimization commonly produces warning-level geometry deviations (printed as
a validation summary to stderr while output/manifest are written and exit
code is 0); any error still blocks output and manifest (exit 1). For example
`PCcli build -s AK --add-hydrogens --optimize MMFF94 -o hydrogenated.pdb`
completed here with exit 0 and emitted three warning-level geometry
deviations to stderr: `C-OXT` bond length, `CA-C-OXT` bond angle and `CA-C-O`
bond angle (the latter reflects the optimized coordinates; the first two are
the terminal-OXT geometry checks). Hydrogens are not added to headers/Map
records (the header describes residue tokens only), and `--no-validate` still
runs chemistry while recording skipped validation (`ok: null`).

Manifest `chemistry`: `null` when no chemistry was requested **or the
request was a no-op** (`{}` / `{"add_hydrogens": false}`). Otherwise the
payload has shared `backend`, `add_hydrogens`, `optimize`, `force_field`,
`max_iters` (in `1..1000000`) and a `reports` list with one report per
processed model/chain pair (ordered by model, then chain; for example 2
models × 2 chains gives 4 reports). When there is exactly one report, its
fields (for example
`rdkit_version`, `model_id`, `chain_id`, `hydrogens_added`, energies,
`converged`, `restriction`, `notes`) are also promoted to the top level of
the chemistry object; with multiple reports only the shared fields and
`reports` are present at top level. `manifest.schema.json` describes both
forms. Python API example:

```python
from PeptideConstructor import build_peptide, chemistry

structure = build_peptide("AK")
if chemistry.rdkit_available():
    hydrogenated, report = chemistry.postprocess_structure_with_report(
        structure, add_hydrogens=True, optimize=False
    )
    print(report["hydrogens_added"])
```

### `append`

```
PCcli append -i INPUT -o FILE -s SEQ [--residue-file FILE ...]
             [--chain CHAIN] [--model INDEX | --model-index INDEX]
             [--terminus {C,N}] [--insert-after RESNUM]
             [--preserve-oxt | --no-preserve-oxt] [-ss SS]
             [--validate | --no-validate] [--fail-on-warnings]
             [--rotamers FILE] [--stereoisomers FILE]
             [--format {pdb,mmcif}] [--input-format {pdb,mmcif}]
             [--manifest FILE] [--in-place]
             [--preserve-header | --no-preserve-header | --rewrite-header]
             [--ccd-cache DIR] [--ccd-offline | --ccd-online]
             [-q | -v] [--dry-run] [--version]
```

- `-i` / `--input` (required) : existing PDB (`.pdb`/`.ent`) or mmCIF
  (`.cif`/`.mmcif`) file. Input format is inferred from the suffix
  (`.pdb`/`.ent` → PDB, `.cif`/`.mmcif` → mmCIF); for other suffixes pass
  `--input-format {pdb,mmcif}` (case-insensitive, whitespace normalized), or
  the error reads `Cannot infer structure format from path '...': expected a
  .pdb, .ent, .cif or .mmcif suffix; pass format explicitly ('pdb' or
  'mmcif') (use --input-format pdb|mmcif for other suffixes)`.
- `-o` / `--output` (required) : output structure file; format follows
  `--format` or suffix inference (`.cif`/`.mmcif` → mmCIF, all other suffixes
  → PDB). It may equal `--input` for an atomic in-place update (an in-place
  `.cif` stays mmCIF) and is subject to the in-place rules below. It may not
  equal a `--residue-file`, `--rotamers`, `--stereoisomers` or `--manifest`
  file, and `--manifest` may not equal `--input`/`--output` (path collisions
  refused). It follows the same atomic-write mode (including output+manifest
  pair preparation; see `build`), trailing-separator and symlink policy as
  `build`.
- `-s` / `--sequence` (required) : residues to add, using the same unified
  parser as `build` (standard, library, alias, custom and CCD tokens; CCD
  resolved with `--ccd-cache`/`--ccd-offline` or online, custom with
  `--residue-file`). Caps are not accepted as sequence tokens; a bare `-s
  NME` is the legacy sequence Asn-Met-Glu (see Sequence syntax). A bare
  letters-only `-s ACE`/`NME` or cached CCD ID (for example `SEP` with a
  cached `SEP.cif`) prints the append-specific stderr note (unless `--quiet`):
  `note: '-s ACE' is interpreted as the legacy one-letter sequence 1A-2C-3E;
  use ccd:ACE if you meant a CCD component (caps are not added by append)`.
- `--residue-file` (repeatable) : JSON custom-residue files. A literal `-`
  is rejected with `--residue-file '-' is not supported: provide a file path
  (stdin/stdout conventions are not implemented)` (exit 1); stdin/stdout
  conventions are not implemented.
- `--ccd-cache DIR` / `--ccd-offline` / `--ccd-online` : CCD cache/offline/
  online options (as in `build`; `--ccd-offline` and `--ccd-online` are
  mutually exclusive).
- `--chain` : chain to modify. If omitted, a structure with a single chain
  auto-selects that chain (for example chain `X`); a multi-chain structure
  selects `A` and prints
  `note: structure has N chains (A, B); using chain 'A' in model 0 (use
  --chain ID to select another)` to stderr unless `--quiet`. If the structure
  has multiple chains and no `A`, the command fails with `Chain 'A' not found
  in model M (available chains: [...]); use --chain ID`; an explicit
  `--chain ID` that is absent fails with `Chain 'ID' not found in model M
  (available chains: [...])`.
- `--model` / `--model-index` : 0-based model index containing the chain to
  modify (integer >= 0, default `0`; `--model-index` is an alias). Only the
  selected model/chain is modified; other models and chains are preserved
  unchanged. Non-integer or negative values are argparse errors (exit 2,
  `model index must be an integer >= 0`); a missing model is a CLI error
  (exit 1, `Model 5 not found in the structure (available models: [0])`).
- `--input-format {pdb,mmcif}` : explicit input format overriding suffix
  inference; case-insensitive with surrounding whitespace stripped; invalid
  choices are argparse errors (exit 2).
- `--manifest FILE` : write a JSON append manifest atomically together with
  the output (pair temp files prepared before either replace). Shape
  (`schemas/append_manifest.schema.json`): `schema_version: 1`,
  `tool_version: "0.2.1"`, `command: "append"`, `action` (`append`,
  `prepend` or `insert`), `input`, `output`, `format` (`pdb`/`mmcif`),
  `model_id`, `chain_id`, `sequence` (list of added residue tokens),
  `input_sequence` (raw `-s` value), `residue_count`, `insert_after`
  (integer or `null`), `terminus` (`"C"`, `"N"` or `null` for insertion),
  `preserve_oxt` (boolean), `header_mode` (`preserve`, `drop` or `rewrite`),
  `in_place` (boolean), `catalog` (catalog metadata) and `validation`
  (`null` with `--no-validate`, otherwise `{ok, errors, warnings, issues}`).
  Manifest path collisions with output, input, `--residue-file`,
  `--rotamers` or `--stereoisomers` files are refused before writing.
- `--terminus {C,N}` : which terminus to extend (`C` default; case- and
  whitespace-insensitive, normalized uppercase; an explicit `--terminus`
  cannot be combined with `--insert-after`, any value including `C` is
  rejected with `--insert-after cannot be combined with --terminus; insertion
  is strictly internal between residues (omit --terminus or use --terminus N
  without --insert-after to prepend)`). N prepends new residues before the
  existing first residue and can produce negative residue numbers when the
  chain starts at 1: prepended residues are numbered `old_first-n`..`old_first-1`
  (for example prepending `G` to a chain starting at residue 1 gives residue 0,
  and prepending `AG` gives -1 and 0 for `A` and `G`); use `--rewrite-header`
  to update header records for the extended chain.
  For `C`, the current last residue must be one of the 20 standard amino
  acids with `N`/`CA`/`C`/`O`; its carbonyl `O` is re-placed to keep the new
  peptide bond planar, and `OXT` moves as described below. For `N`, the new
  residues are prepended before the current first residue, which must be one
  of the 20 standard amino acids with `N`/`CA`/`C`/`O`; every existing
  atom/residue number/insertion code (including a C-terminal `OXT`) is left
  untouched, new prefix residues are numbered `old_first-n`..`old_first-1`
  (zero/negative numbers are allowed; collisions with existing numbers are
  errors), and the new backbone is placed backwards from the fixed existing
  `N`/`CA`/`C` using standard peptide-bond constants and the existing first
  residue's **matching L or D geometry defaults**, inferred from declared
  spec chirality (when a standard-named spec residue carries one) or from the
  CA signed volume `N-CA-C-CB` relative to the builder's L-alanine reference.
  L behavior is preserved; glycine (no `CB`; D-glycine is indistinguishable
  from L-glycine by coordinates) and non-glycine first residues with missing
  `CB` or degenerate signed volume fall back to L junction defaults
  (documented fallback). Forward-build congruence is geometric rather than
  coordinate-identical: existing atoms (including the terminal `O`/`OXT`)
  are not moved, and each prepended residue keeps its own carbonyl `O` angle
  default, so `CA-C-O` can differ from a forward build by the small
  per-residue default spread while other backbone metrics agree. Multiple
  prepends preserve input order
  (`-s AG` yields A-G-original). Caps (`ACE`/`NME`), hetero, incomplete,
  library, custom and CCD terminal residues are rejected at either terminus
  with an explicit error, before mutation. Added residues may be standard,
  library, alias, custom or CCD keys; `--preserve-oxt`/`--no-preserve-oxt` is
  ignored for `N`.
- `--insert-after RESNUM` : insert the new residues strictly inside the chain
  immediately after the unique residue whose sequence number
  (`residue.id[1]`, insertion codes ignored) equals `RESNUM`, instead of
  extending a terminus. `--insert-after` cannot be combined with any explicit
  `--terminus` value or with `--preserve-oxt`/`--no-preserve-oxt` (`--insert-after
  cannot be combined with --preserve-oxt/--no-preserve-oxt; OXT is carried
  with the rigid suffix`); a C-terminal anchor is rejected with a hint to use
  `--terminus C` for append. The anchor must be a non-hetero, non-cap
  standard amino acid and the following residue must be a standard amino acid
  with `N`/`CA`/`C`/`O`; missing residue numbers (the error lists available
  numbers), ambiguous numbers shared by insertion codes (the error lists the
  insertion codes), hetero/cap anchors and non-standard following residues are
  rejected before mutation. New residues may be standard/library/alias/custom/
  CCD keys (not caps); `--ss`, `--rotamers`, `--stereoisomers`, validation
  (default on; `--no-validate`/`--fail-on-warnings`), `--model`/
  `--model-index` and header options apply to the final structure. Numbering,
  rigid-suffix relocation, atom preservation and altloc behavior are described
  under [Extending an existing structure](#extending-an-existing-structure):
  existing residue numbers/insertion codes are never renumbered, the suffix
  moves as one proper rigid body preserving its internal geometry/IDs/`OXT`,
  and failures are atomic. Success is reported as
  `Inserted N residue(s) after residue R of chain A (model 0) -> OUTPUT
  (validation: 0 error(s), 0 warning(s))` (see the success-message list
  below).
- `--preserve-oxt` / `--no-preserve-oxt` : mutually exclusive; the default is
  to preserve `OXT` (`--preserve-oxt`). `OXT` handling follows the same rules
  as the Python API: the old terminus loses its `OXT` (it becomes internal)
  and, if the old terminus had an `OXT` and preservation is enabled, a new
  `OXT` is placed on the new terminus; if the old terminus had none, none is
  added.
- `-ss` / `--ss` / `--secondary-structure` : presets for the added/inserted
  residues: one preset for all of them or one per residue (e.g. `--ss a,b`);
  numeric `(phi, psi_im1)` pairs are not accepted here.
- `--rotamers FILE` : JSON object mapping canonical 0-based input residue
  index strings for the appended/inserted residues (not 1-based PDB residue
  numbers/header positions) to lists of finite rotamer angles (same strict
  format as `build --rotamers`); unsupported residues/wrong counts fail before
  mutation. Out-of-range indices report, for example, `rotamers index 3 is
  out of range for a sequence of length 2 (indices are 0-based input residue
  indices, not 1-based header/PDB residue numbers; valid indices 0..1)`.
- `--stereoisomers FILE` : JSON object mapping canonical 0-based input
  residue index strings for the added/inserted residues (not 1-based PDB
  residue numbers/header positions) to `"default"` or `"alternate"` for
  eligible built-in library products (see [Stereoisomers](#stereoisomers));
  invalid files, indices or eligibility fail before mutation. Out-of-range
  indices report, for example, `stereoisomers index 3 is out of range for a
  sequence of length 2 (0-based input residue indices; not 1-based header/PDB
  residue numbers; valid indices 0..1)`.
- `--validate` / `--no-validate` : mutually exclusive; validation of the
  resulting selected chain in the selected model is **on by default**, and
  `--no-validate` skips it. The final chain sequence is inferred from the
  structure (uncapped tokens, including caps/modified residues and recognized
  custom/CCD residues) and passed to sequence-aware validation; if inference
  fails, a note is printed to stderr (`note: sequence identity check skipped
  for chain 'A' (model M): could not infer final sequence (...); validating
  structure geometry only`) and geometry-only validation runs instead.
  Errors print the validation summary to stderr, write no output/manifest and
  exit 1; warnings print the summary to stderr and writing continues unless
  `--fail-on-warnings` is given. In-place updates keep the input untouched on
  any failure. Missing or corrupt built-in residue library data needed for
  inference is not treated as an inference failure: it propagates as a clean
  data-path error (exit 1, no output created and existing output untouched,
  input unchanged) and no `sequence identity check skipped` note is printed.
- `--fail-on-warnings` : exit 1 when validation reports warnings (requires
  validation; combining with `--no-validate` is an error:
  `--fail-on-warnings requires validation (do not combine with
  --no-validate)`). Warnings are printed to stderr, no output/manifest is
  written, an existing output file and the input are left untouched.
- `--in-place` : explicit safety flag for same-file updates (`-o`/`--output`
  must name the same file as `-i`/`--input`; using `--in-place` with a
  different output path is an error: `--in-place requires -o/--output to name
  the same file as -i/--input`). With validation enabled (the default), an
  in-place update works without the flag for backward compatibility; with
  `--no-validate`, an in-place update requires `--in-place`, otherwise the
  command fails with `in-place update with --no-validate requires --in-place`.
  Same-file identity is resolved via normalized real paths (for example
  `./in.pdb` and `dir/../in.pdb` match). The success message appends
  `, in place` inside the validation parentheses (for example
  `(validation: 0 error(s), 0 warning(s), in place)` or
  `(validation: skipped, in place)`), and manifest `in_place` is `true`.
- `--format {pdb,mmcif}` : explicit output format overriding the output suffix
  (case-insensitive with surrounding whitespace normalized to lowercase;
  choices are only `pdb` or `mmcif`, invalid values are argparse exit-2
  errors).
- `--dry-run` : run the in-memory extension and validation (so terminal,
  boundary and validation failures still exit 1 and never write files), then
  print a deterministic plan to stdout without writing output/manifest,
  creating parent directories or modifying the input:

  ```
  Dry run: append
    action: append
    input: in.pdb
    output: out.pdb (pdb)
    manifest: none
    model: 0
    chain: A
    sequence: A-K (2 residue(s))
    insert_after: none
    preserve_oxt: true
    header_mode: preserve
    validate: on
    in_place: false
  ```

  The first line is `Dry run: append`, `Dry run: prepend` or
  `Dry run: insert` according to the action; `insert_after` shows the anchor
  or `none`, `header_mode` is `preserve`/`drop`/`rewrite`, and `validate` is
  `on`/`off`. Output and manifest parent directories must already exist
  (dry-run validates them too, without creating anything). `--quiet` still
  prints the plan; warnings/errors from the in-memory validation are printed
  to stderr.
- `-q/--quiet` / `-v/--verbose` / `--version` : `--quiet` suppresses the
  success message and informational stderr notes (bare-sequence and
  auto-chain-selection notes) while keeping validation warnings/errors on
  stderr; `--verbose` prints
  `verbose: append action=... chain=... model=... format=... validate=...
  header=... in_place=... output=... manifest=... preserve_oxt=...
  insert_after=... dry_run=...` to stderr; `-q` and `-v` are mutually
  exclusive (exit 2); `--version` prints `PCcli 0.2.1` and exits 0.
- A literal `-` path is rejected for `--input`, `--output`, `--manifest`,
  `--residue-file`, `--rotamers`, `--stereoisomers` and `--ccd-cache` with
  exit 1 and `<what> '-' is not supported: provide a file path (stdin/stdout
  conventions are not implemented)` (for example `--input '-' is not
  supported: ...`); no file named `-` is created and the input is unchanged.
- `--preserve-header` / `--no-preserve-header` / `--rewrite-header` : mutually
  exclusive header modes; default is `--preserve-header`. Input metadata is
  read from the input file: from the PDB preamble (`HEADER`, `TITLE`, `REMARK`,
  `USER`, `CRYST1`, `SEQRES`, ... before the first
  `ATOM`/`HETATM`/`MODEL`/`TER`/`END`/`CONECT`/`MASTER` record) or, for mmCIF
  input, from leading `#PCHEADER ` comment lines written by this package.
  Header reading uses strict UTF-8 decoding and fails cleanly on invalid
  UTF-8 (exit 1, no output); malformed coordinate-less PDB inputs also fail
  with a parse error rather than `Model 0 not found`. With
  `--preserve-header` the lines are prepended verbatim for PDB output (or
  written as `#PCHEADER ` comments for mmCIF output), including for in-place
  updates; they are **not** regenerated or updated for added/inserted
  residues, so they may describe only the original input. Preserved lines are
  re-validated on output (embedded newlines, NUL, C0 controls other than tab,
  DEL, C1 controls and `U+2028`/`U+2029` are rejected; exit 1 before writing,
  leaving any existing output untouched).
  `--no-preserve-header` drops the input metadata (structure only).
  `--rewrite-header` regenerates `USER Sequence` or `USER Residues`/`USER Map`
  (and `USER Models` for multi-model input) records for the final selected
  chain in final chain order, including caps/modified/CCD residues and
  stereoisomer alternate annotations. Valid original `Map` `alias_of=` alias
  entries are validated through the catalog and preserved when position, PDB
  name and chirality match; alias tokens newly appended/inserted by the CLI
  are retained too, while stale/invalid/unmatched alias annotations normalize
  to the inferred standard token (documented limitation: without a valid
  original alias entry, a standard-equivalent alias cannot be distinguished
  from its standard residue from the structure alone). For a multi-chain structure,
  `--rewrite-header` rebuilds generated metadata for **all polymer chains** in
  the selected model, not only the selected chain. Original header style is
  preserved: a single-chain build from a `chains` spec keeps chain-prefixed
  `Residues`/`Map` records (`X=`/`X:`; punctuation chain IDs are
  percent-encoded, e.g. `%5C=`), while plain single-chain headers keep
  unprefixed `Sequence`/`Residues`/`Map` records. Non-generated original
  header lines (including unrelated `USER` annotations and custom same-label
  lines such as `USER  Sequence : custom user line`, plus legacy custom
  non-generated lines) are preserved; previously
  generated `USER` records, including their backslash continuation lines,
  legacy raw single-character printable ASCII chain-prefixed records (`!`..`~`)
  and any stale fragments, are replaced (not duplicated), and repeated
  rewrites are idempotent (no header growth; result matches a fresh build
  apart from the timestamp). Manual lines that intentionally mimic the
  generated grammar and custom lines starting/ending with the reserved `\`
  continuation marker are treated as generated and replaced; unmarked
  pre-backslash hard-split fragments that do not match the generated grammar
  are indistinguishable from custom same-label lines and are preserved
  verbatim (caveats; see Output header and PDB writing). Chain prefixes are
  decoded to match raw chain IDs, including legacy raw single-character
  printable ASCII chain prefixes on `Residues`/`Map` entry starts (first entry
  and after `; `); a leading `\` is disambiguated statefully from the
  backslash continuation marker. The result is written as
  PDB `USER` records or mmCIF `#PCHEADER ` comments. If any polymer chain's
  final sequence cannot be inferred (for example an unknown internal residue
  `UNK`), rewriting fails atomically with a clear error naming that chain
  (`cannot rewrite header for chain 'A' ... could not infer final sequence`)
  before writing output; no output is written and an existing output file is
  left untouched. Missing or corrupt built-in residue library data needed
  during inference propagates as a clean data-path error with the same
  no-output/atomic guarantees instead of being reported as an inference
  failure.

Recognized library, custom or CCD terminal residues give an explicit error,
for example:

```
error: cannot append to C-terminal modified residue Q3W (library key 'S:phosphorylation', parent S): only the 20 standard amino acids can be extended; replace the terminal residue with a standard amino acid or extend a chain ending in one
```

Custom terminal residues use `(custom key 'custom:MYRES', parent K)`, and CCD
terminal residues use `(CCD key 'ccd:SEP', parent A)`; the N-terminus message
starts `cannot prepend to N-terminal modified residue ...` and ends `extend a
chain starting with one`. The output is written atomically (PDB via
`Bio.PDB.PDBIO`, mmCIF via `MMCIFIO`); output parent directories must exist
and trailing path separators are rejected. Success is reported on stdout
unless `--quiet` is given, using action-specific messages with the model and
validation status:

- append: `Appended N residue(s) to chain A (model 0) -> OUTPUT
  (validation: 0 error(s), 0 warning(s))`;
- prepend: `Prepended N residue(s) to N-terminus of chain A (model 0) ->
  OUTPUT (validation: 0 error(s), 0 warning(s))`;
- insert: `Inserted N residue(s) after residue R of chain A (model 0) ->
  OUTPUT (validation: 0 error(s), 0 warning(s))`.

With `--no-validate` the status is `validation: skipped`; an in-place update
adds `, in place` inside the parentheses (for example
`(validation: 0 error(s), 0 warning(s), in place)`). `--quiet` suppresses
these messages but not validation warnings/errors on stderr.

An abridged append manifest from
`PCcli append -i in.pdb -o out.pdb -s A,K --manifest append.json` (the
`catalog` payload is shortened to `{}` here):

```json
{
  "schema_version": 1,
  "tool_version": "0.2.1",
  "command": "append",
  "action": "append",
  "input": "in.pdb",
  "output": "out.pdb",
  "format": "pdb",
  "model_id": 0,
  "chain_id": "A",
  "sequence": ["A", "K"],
  "input_sequence": "A,K",
  "residue_count": 2,
  "insert_after": null,
  "terminus": "C",
  "preserve_oxt": true,
  "header_mode": "preserve",
  "in_place": false,
  "catalog": {},
  "validation": {"ok": true, "errors": 0, "warnings": 0, "issues": []}
}
```

Append/insert validation is sequence-aware and **on by default**: the whole
selected chain is validated before writing using the inferred uncapped
sequence and catalog (pass `--residue-file` for custom residues; CCD
cache/offline flags and provider resolution apply; cached CCD PDB names can
be recognized from the cache without network access). Errors print the
validation report summary to stderr, no output/manifest is written and the
exit code is 1; warnings print the summary to stderr and writing continues
unless `--fail-on-warnings` is given (then exit 1 and no output/manifest
write; existing output and input remain untouched). `--no-validate` skips
validation and records manifest `validation: null`. If sequence inference
fails, the stderr note is printed and only geometry/atom checks run. Missing
or corrupt built-in residue library data required to resolve a library/CCD
residue propagates as a clean data-path error (exit 1, no output created,
existing output untouched, input unchanged) without the skip note.

### `validate`

```
PCcli validate INPUT [-s SEQ] [--residue-file FILE ...]
                     [--json] [--format {text,json}] [-o FILE]
                     [--fail-on-warnings] [--chain CHAIN]
                     [--model INDEX | --model-index INDEX]
                     [--all-models] [--all-chains]
                     [--input-format {pdb,mmcif}]
                     [--ccd-cache DIR] [--ccd-offline | --ccd-online]
                     [-q | -v] [--dry-run] [--version]
```

- `INPUT` : positional PDB or mmCIF file to validate. Format is inferred from
  `.pdb`/`.ent` vs `.cif`/`.mmcif`; `--input-format {pdb,mmcif}` overrides
  the suffix (case-insensitive with surrounding whitespace stripped; invalid
  choices are argparse exit-2 errors). Unknown suffixes without
  `--input-format` are errors whose message includes
  `(use --input-format pdb|mmcif for other suffixes)`. Input `-` is rejected
  before format inference or parsing with `input '-' is not supported: provide
  a file path (stdin/stdout conventions are not implemented)` (exit 1; JSON
  mode prints the JSON error envelope to stdout; `--input-format` does not
  bypass the check). The same early `-` rejection applies to `--residue-file`,
  `--ccd-cache` and `--output` (below) before any catalog loading or file
  access, and never creates a file named `-`.
- `-s` / `--sequence` (optional) : expected uncapped sequence in structure
  order (`ACE`/`NME` caps are excluded), using the same unified parser as
  `build` (legacy one-letter string or token list). Built-in aliases are
  supported automatically, and custom residues (`custom:<ID>`) are supported
  when their `--residue-file` is supplied. CCD keys (`ccd:<ID>`) are resolved
  through the CCD provider using `--ccd-cache`/`--ccd-offline` (or online
  fetch by default); `ccd:<ID>` must resolve for identity/chirality checks.
  `validate` does not print the build/append bare-sequence note.
- `--residue-file` (repeatable) : JSON custom-residue files. A literal `-`
  is rejected with `--residue-file '-' is not supported: provide a file path
  (stdin/stdout conventions are not implemented)` (exit 1; JSON mode emits the
  JSON error envelope).
- `--ccd-cache DIR` / `--ccd-offline` / `--ccd-online` : CCD cache/offline/
  online options (`--ccd-offline` and `--ccd-online` are mutually exclusive;
  `--ccd-online` matches the default online behavior, while `--ccd-offline`
  forbids network access and makes missing cache entries errors). A missing
  `--ccd-cache` directory is allowed until a CCD lookup needs it; a cache
  path that exists as a non-directory is rejected as `invalid CCD options:
  CCD cache path ... is not a directory`. A literal `--ccd-cache -` is always
  rejected before catalog loading with `--ccd-cache '-' is not supported:
  provide a file path (stdin/stdout conventions are not implemented)` (exit 1;
  JSON mode emits the JSON error envelope).
- `--json` / `--format {text,json}` : report format. `text` is the default
  human-readable report; `json` is the machine-readable report; both values
  are case-insensitive with surrounding whitespace stripped. `--json` is an
  alias for `--format json` (`--json --format json` is accepted). Combining
  `--json` with `--format text` is a semantic error (exit 1, plain stderr
  `error: --json cannot be combined with --format text`, no JSON envelope);
  invalid format choices are argparse exit-2 errors. JSON mode prints only
  the JSON object to stdout (or writes it to `-o FILE`), with no extra text.
- `-o` / `--output FILE` : write the validation report (text or JSON
  according to `--format`/`--json`) atomically to FILE instead of stdout;
  stdout stays empty. The parent directory must already exist; trailing
  separators, directory targets and empty paths are rejected. `-o -` is
  rejected with the standard `--output '-' is not supported: provide a file
  path (stdin/stdout conventions are not implemented)` (exit 1; JSON mode
  emits the JSON error envelope), and `-o` naming the same file as the input
  (path identity) is rejected with `--output path must not be the same as the
  input path: '<path>'`; the input is never overwritten. Operational errors
  (missing input, parse/scope/sequence errors, failing `--fail-on-warnings`,
  JSON mode included) never create the `-o` file; in JSON mode they emit the
  JSON error envelope to stdout (see below). With `--quiet` and a failed text
  report written to a file, the report summary is also printed to stderr.
- `--fail-on-warnings` : exit 1 when warnings are reported (errors always
  exit 1). In text mode the report is still printed (or written to `-o`); in
  JSON mode `ok` remains `true` while `passed` becomes `false` and
  `warnings_as_errors` is `true`.
- `--chain` : chain to validate. When omitted, a structure with a single
  chain auto-selects it (including non-`A` chains such as `X`); a multi-chain
  structure selects `A` and prints
  `note: structure has N chains (A, B); validating chain 'A' in model M only
  (use --all-chains to validate all chains, or --chain ID)` to stderr unless
  `--quiet` (with `--all-models` the wording is `validating chain 'A' across
  all models only (...)`). If the structure has multiple chains and no `A`,
  the command fails with `Chain 'A' not found in model M (available chains:
  [...]); use --chain ID or --all-chains`; an explicit missing chain fails
  with `Chain 'ID' not found in model M (available chains: [...]); use
  --chain ID or --all-chains`. `--chain` cannot be combined with
  `--all-chains` (semantic error, exit 1: `--chain cannot be combined with
  --all-chains; omit --chain to validate every chain`).
- `--model` / `--model-index` : 0-based model index to validate (integer >=
  0; default is model `0` when omitted; `--model-index` is an alias).
  Negative or non-integer values are argparse errors (exit 2, `model index
  must be an integer >= 0`). A missing model is a semantic error (exit 1:
  `Model 5 not found in the structure (available models: [0])`). When the
  structure has multiple models and neither `--model` nor `--all-models` is
  given, model `0` is validated and a note is printed to stderr unless
  `--quiet`: `note: structure has N models; validating model 0 only (use
  --all-models to validate every model)`. `--model` cannot be combined with
  `--all-models` (semantic error, exit 1: `--model cannot be combined with
  --all-models; omit --model to validate every model`).
- `--all-models` : validate every model in the structure for the selected
  chain (default chain `A`, or use `--chain`; `-s` is allowed). Cannot be
  combined with `--model` (semantic error, exit 1). Combined with
  `--all-chains`, validates every chain in every model. When the chain is
  defaulted to `A` in a multi-chain structure, a stderr note (suppressed by
  `--quiet`) explains that only chain `A` is validated across all models.
- `--all-chains` : validate every chain in the selected model (default model
  `0`, or use `--model`) and report inter-chain heavy-atom clashes. Combined
  with `--all-models`, validates every chain in every model and reports
  inter-chain clashes per model. Cannot be combined with `--chain` or
  `-s/--sequence` (semantic errors, exit 1: `-s/--sequence cannot be combined
  with --all-chains; validate individual chains with --chain and -s, or omit
  -s to validate every chain`). When multiple models exist and `--all-models`
  is not given, the model-0 note is printed (unless `--quiet`).
- `--dry-run` : print the resolved validation plan to stdout without running
  validation or writing `-o`; catalog loading, input parsing and scope
  resolution still run, so missing/corrupt inputs, invalid scope or invalid
  sequence/residue-file options still exit 1 (JSON mode emits the JSON error
  envelope). `--dry-run --json` prints the text plan with `json: true`
  rather than a JSON report. Plan fields:

  ```
  Dry run: validate
    input: peptide.pdb
    format: pdb
    model: 0
    chain: 'A'
    sequence: none
    fail_on_warnings: false
    output: stdout
    json: false
  ```

  `model`/`chain` show `all` in the corresponding all-modes; `sequence` shows
  `none` or the supplied value; `output` shows `stdout` or the `-o` path;
  `json` reflects `--json`/`--format json`. `--quiet` does not suppress the
  plan. Output path policy (including `-o -`/input collision/missing parent)
  is still validated before the plan.
- `-q/--quiet` : suppress human success/warning stdout and automatic scope
  notes. On errors or `--fail-on-warnings` (exit 1), the summary is printed to
  stderr. `--json` output and `-o FILE` reports are still produced; with
  `--quiet` and a failed text report written to `-o`, the summary is also
  printed to stderr.
- `-v/--verbose` : print the effective configuration line to stderr, for
  example `verbose: validate input=peptide.pdb format=pdb model=0 chain=A
  sequence=none fail_on_warnings=false output=stdout json=false` (in
  all-modes `model`/`chain` show `all`). `-q` and `-v` are mutually exclusive
  (exit 2); `--version` prints `PCcli 0.2.1` and exits 0.

Without `-s`, sequence and chirality are not checked, but standard residues
and recognized library/custom residues and CCD residues whose PDB name is
resolvable from the catalog are still validated for backbone geometry,
side-chain atom presence, standard/spec side-chain bond lengths/angles,
sibling bond angles, OXT geometry, ring geometry/planarity and intra-residue
clashes.
`spec_for_pdb_name()` never fetches the network: it lazily recognizes cached
`<ID>.cif` files (and components resolved in provider memory), so with a
configured cache (for example `--ccd-cache ccd_cache`) a cached CCD PDB name
such as `SEP` is auto-resolved offline and validated without `-s`. An
uncached/unknown non-standard PDB name still produces an
`unsupported_residue` warning and is skipped; a cached but malformed or
unsupported CIF raises a clear error (exit 1). A missing or corrupt built-in
library data file is not an unsupported residue: resolving a library/CCD PDB
name propagates the data-path error instead (see below). With `-s`, residue count,
residue identity (PDB name), CA chirality and aliases are checked as described
in Scientific validation; explicit `ccd:<ID>` keys must resolve through the
CCD provider using the cache/offline flags (or online fetch by default) and
fail if they cannot. Because skipped unsupported non-standard residues do not
participate in sequence length matching, a supplied sequence that omits such
a residue can still match the remaining recognized residues and produce only
the warning, not a `sequence_mismatch`; include the resolved `ccd:<ID>` in
`-s` to validate its identity and chirality.

The built-in residue library data file (`residue_library.DATA_PATH`) is
required to resolve library-product and CCD PDB names and to validate their
catalog specs. When it is missing or corrupt, resolution in
`validate_structure` and `infer_sequence_tokens` propagates
`FileNotFoundError`/`ValueError` with the data path (and read context), and
CLI `validate` (also `append` default validation/`--validate`/`--rewrite-header`)
exits 1 with a concise `error:` message on stderr (or, for `validate --json`,
the JSON error envelope on stdout), no traceback, and no
output created or existing output modified; the input structure is unchanged
and no `unsupported_residue` warning or `note: sequence identity check
skipped ...` is emitted. Standard/cap structures and complete custom
definitions still validate and append without the library data (standard
side-chain checks skip gracefully); library/CCD residues require it.

Side-chain atom presence: standard residues (including aliases) now report
`missing_atom` **errors** for missing side-chain atoms when the built-in
library data is available (Gly has no side-chain atoms, so only its backbone
is required); novel library, custom and CCD residues check the complete heavy
side-chain atom list from their catalog specification. If the built-in
library data is missing/unreadable, standard side-chain atom presence and
side-chain geometry checks are skipped gracefully (no stale catalog errors);
library/CCD residues require the data and propagate the missing/corrupt
error with `DATA_PATH` context instead.

Side-chain bond lengths and angles are checked for standard residues (against
the parent build trees in the residue library, for both L and D coordinates)
and for novel library, custom and CCD `SpecGeo` residues against each
`AtomSpec` (`length` for `atom–refs[2]`, `angle` for `refs[1]–refs[2]–atom`)
using `bond_tolerance` (default 0.05 Å) and `angle_tolerance` (default 5.0°);
deviations are warnings with codes `bond_length` / `bond_angle`. In addition:

- **Sibling bond angles** at every multi-neighbour heavy atom are checked
  against the reference builder geometry for standard, library, custom and
  CCD residues; deviations emit `bond_angle` warnings (for example
  `Angle OG1-CB-CG2 deviates from the reference value`).
- **OXT geometry** is checked when the last residue carries `OXT`: the
  `C-OXT` length against the reference 1.23 Å and the `CA-C-OXT` angle
  against the parent reference `CA-C-O` angle, emitting `bond_length` /
  `bond_angle` warnings. A missing `OXT` is not an error.
- **Intra-residue clashes**: nonbonded heavy-atom pairs in the same residue
  closer than `clash_cutoff` (default 1.8 Å) emit `intra_residue_clash`
  warnings; directly bonded pairs from the reference graph (including
  `C-OXT`) are excluded, so 1-3 and longer nonbonded pairs are checked.
  Hydrogens and non-finite residues are skipped, and the selected altloc
  child is used; `check_clashes=False` disables both intra-residue and
  intra-chain checks.
- **Ring checks**: parent ring-closure bonds for F/Y/H/W/P, aromatic ring
  planarity for F/Y/H/W, the implicit benzyl phenyl closure `C2-C7`
  (recognized cache-order-independently from the `C2-C3-C4-C5-C6-C7`
  placement chain with `C3` anchored on `C2` through `C7` on `C6`, whether
  `C2` anchors on `C1` or another atom, so shorthand custom benzyl-like specs
  get the same closure; broken/unrelated chains get none; the validation
  reference graph also retains it for `method == "benzylation"`) and CCD provenance
  heavy-atom bonds (`chem_comp_metadata.heavy_bond_orders`) are included in
  the reference bond graph. Ring closures of other arbitrary custom/CCD
  specs are not inferred (limitation).

Checks are skipped for residues with missing/non-finite coordinates or
malformed spec entries; spec dihedral values are not checked. Default clean
builds — all standard L/D residues, caps, OXT termini, aliases, all 390
library products, all 94 alternate stereoisomers and the bundled CCD
fixtures — produce zero issues.

All validation entrypoints (`validate_structure`,
`validate_structure_models`, `validate_structure_chains`,
`check_interchain_clashes`) validate their parameters and raise a clear
`ValueError` naming the parameter for non-finite or negative tolerances,
non-positive `clash_cutoff`, or non-boolean flags (`check_clashes`,
`strict`); booleans are rejected where real numbers are required.

Non-finite atom coordinates (NaN/Infinity) are reported as
`non_finite_coordinate` errors: affected residues are skipped for geometry,
chirality and clash warnings, the report is invalid and the exit code is 1.

Human-readable output is printed to stdout (or written to `-o FILE`) and
always states the validation scope. A clean single-chain/single-model report
prints `Validation OK: 0 errors, 0 warnings (model 0, chain 'A')` (no trailing
period). A report with issues prints the scoped summary line first followed
by the unchanged issue lines, for example:

```
Validation: 1 error(s), 0 warning(s) (model 0, chain 'A').
- [error] sequence_mismatch @ structure: Sequence has 3 residue(s) but the structure has 2 residue(s)
```

Issue lines use `@ residue <n>` or `@ structure` in single-chain mode, and
add `chain <ID>`/`model <M>` context in the all-modes; inter-chain clash lines
start `@ interchain model <M>: ...`. The all-mode summaries are:

- `--all-models`: `Validation OK: 0 errors, 0 warnings across N model(s) for
  chain 'A'.` when clean, or `Validation: E error(s), W warning(s) across N
  model(s) for chain 'A'.` with issue lines annotated by model/chain;
- `--all-chains`: `Validation OK: 0 errors, 0 warnings across N chain(s) in
  model M.` when clean, or `Validation: E error(s), W warning(s) across N
  chain(s) in model M.` (inter-chain clash lines use `@ interchain model M`);
- `--all-models --all-chains`: `Validation OK: 0 errors, 0 warnings across N
  chain(s) and M model(s).` when clean, or `Validation: E error(s), W
  warning(s) across N chain(s) and M model(s).`.

`--json`/`--format json` prints only a JSON object to stdout (or writes it to
`-o FILE`). A clean single-chain/single-model report is:

```json
{
  "schema_version": 1,
  "ok": true,
  "passed": true,
  "warnings_as_errors": false,
  "summary": "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')",
  "errors": 0,
  "warnings": 0,
  "issues": [],
  "model_id": 0,
  "chain_id": "A"
}
```

`summary` carries the scoped human-readable report text (for issue reports it
is multi-line: the summary line followed by the issue lines, matching text
mode). `errors` and `warnings` are counts. Each single-mode `issues` entry has
exactly `severity`, `code`, `residue_id`, `message`, `value` and `expected`;
all-mode aggregate issues additionally carry `chain_id`/`model_id`
annotations (inter-chain clash issues have `chain_id: null` and `model_id`).
Numeric values are finite JSON-safe Python floats/ints or `null`. `ok` follows
the Python API semantics (no errors); `warnings_as_errors` is `true` when
`--fail-on-warnings` is given; `passed` is `ok and not (warnings_as_errors
and warnings > 0)`. Thus under `--fail-on-warnings` a warning-only report has
`"ok": true`, `"passed": false`, `"warnings_as_errors": true` and exits 1.
Exit code is 0 for clean or warning-only reports (unless `--fail-on-warnings`
is set) and 1 for errors or warnings with `--fail-on-warnings`.

The `--all-models`/`--all-chains` modes extend the JSON object as follows
(JSON-only output; errors still exit 1):

- `--all-models` (selected chain): `model_id` is `null`, `chain_id` is the
  selected chain, payload adds `model_ids: [0, 1, ...]` and retains
  `models: [{model_id, chain_id, ok, errors, warnings, issues}, ...]`;
  top-level `issues` aggregate every model and are annotated with `chain_id`
  and `model_id`.
- `--all-chains` (selected model): `model_id` is the selected model,
  `chain_id` is `null`, payload adds `chain_ids: ["A", ...]` and retains
  `chains: [{chain_id, ok, errors, warnings, issues}, ...]` plus
  `interchain_clashes: [...]` (always present, empty when clean); top-level
  `issues` aggregate chain issues (annotated `chain_id`, `model_id`) plus
  inter-chain clash issues (`chain_id: null`, `model_id`). Sequence checking
  is disabled in this mode (no `-s`).
- `--all-models --all-chains`: `model_id` and `chain_id` are `null`; payload
  adds both `model_ids` and `chain_ids` and retains both decompositions: each
  `chains[i]` entry has a `models` list of per-model
  `{model_id, ok, errors, warnings, issues}` entries (issues annotated with
  `model_id`), each `models[i]` entry has a `chains` list of per-chain
  `{chain_id, ok, errors, warnings, issues}` entries (issues annotated with
  `chain_id`), top-level `issues` are annotated with `chain_id` and
  `model_id`, and `interchain_clashes` entries carry `chain_id: null` and
  `model_id`.

Operational errors in JSON mode (missing/unreadable input, parse/format
errors, missing chain/model, invalid sequence/residue-file, invalid output
path, scope/conflict errors, etc.) emit a JSON error envelope to stdout and
exit 1, with empty stderr and no `-o` file created:

```json
{
  "schema_version": 1,
  "ok": false,
  "passed": false,
  "warnings_as_errors": false,
  "summary": "error: input PDB file not found: 'missing.pdb'",
  "errors": 1,
  "warnings": 0,
  "issues": [
    {
      "severity": "error",
      "code": "cli_error",
      "residue_id": null,
      "message": "input PDB file not found: 'missing.pdb'",
      "value": null,
      "expected": null
    }
  ],
  "model_id": null,
  "chain_id": null,
  "error": "input PDB file not found: 'missing.pdb'"
}
```

`error` is the plain error message (also messages the single `cli_error`
issue); `summary` is `"error: <message>"`. `warnings_as_errors` reflects
`--fail-on-warnings`. Argparse/usage errors remain plain stderr exit-2 errors
even with `--json` (for example invalid `--format` choices or `--model -1`),
and the `--json --format text` conflict is a plain stderr `error:` exit-1
error rather than an envelope. A JSON envelope is not written to `-o`; `-o`
is used only for normal validation reports.

The option conflicts above (`--all-chains` with `--chain` or `-s`,
`--all-models` with `--model`) are semantic errors (exit 1). Without those
flags, `validate` checks only the selected `--chain`/`--model` (auto-selected
single chain, otherwise `A`, and model `0`). Build commands validate
separately: `chains` builds validate every chain in every model (and
inter-chain clashes), single-chain `--models > 1` builds validate the built
chain in every model, and the manifest records those payloads (see Validation
before writing and Manifest).

### `list`

```
PCcli list [--parent KEY] [--method METHOD] [--search TEXT]
           [--output-format {table,json,csv}] [--format {table,json,csv}]
           [--json] [--residue-file FILE ...]
           [--ccd-cache DIR] [--ccd-offline | --ccd-online]
           [--include-ccd | --ccd] [--include-unsupported-ccd]
           [--source {all,builtin,custom,ccd}]
           [-q | -v] [--version]
```

- With no filters and the default `table` format, `PCcli list` prints a compact
  overview rather than 390 rows: built-in counts (390 products, 384 novel, 6
  aliases), 39 parents (20 L + 19 D), 20 methods, the six aliases, any loaded
  custom count/keys and usage hints. With `--include-ccd`/`--source ccd`, the
  overview additionally lists cached CCD entries (`CCD (N cached[, M
  unsupported]): ...`).
- `--parent KEY` filters by exact parent key (e.g. `S` or `s`);
  `--method METHOD` filters by exact method key. `--search TEXT` performs a
  case-insensitive substring search across key, `pdb_name`, parent, method,
  site, CCD component name/formula/type and string provenance values. An
  empty or whitespace-only `--search` text is an error (exit 1).
- With filters and `table` format, columns are `KEY`, `PDB`, `PARENT`,
  `CHIRALITY`, `METHOD`, `SITE` and `MODE/EQ` (showing `alias-><standard key>`,
  `custom` or a non-user custom provenance mode for custom entries, and the
  provenance mode such as `template`, `ccd_reference` or `ccd` for novel
  built-in/CCD entries), followed by the matching count. Built-in aliases display
  `alias-><standard>` rather than `standard_alias`; `standard_alias` appears
  only in provenance metadata, the CSV `provenance_mode` column and search
  text. No matches prints `No matching residues.` and exits 0.
- `--output-format {table,json,csv}` selects the output format (default
  `table`; case-insensitive with surrounding whitespace normalized to
  lowercase); `--format` is retained as an alias. `--json` is a shortcut for
  `--output-format json`; combining `--json` with `--format table` or
  `--format csv` is a semantic error (exit 1, `error: --json cannot be
  combined with --format table` / `... csv`), while `--json --format json`
  is accepted. Invalid choices are argparse exit-2 errors. Human `table`
  output with no filters remains the compact overview described above; JSON
  and CSV output always lists all matching entries, including the full
  built-in library when no filters are given (plus loaded custom entries and,
  with `--include-ccd`, cached CCD entries). Every JSON entry includes
  `"source"` (`builtin`, `custom` or `ccd`), and CCD entries retain their
  extra fields.
- `--format csv` (or `--output-format csv`) prints only CSV with header
  `key,pdb_name,parent,chirality,method,site,equivalent_to,source,provenance_mode`;
  `source` is `builtin`, `custom` or `ccd` (and `provenance_mode` is `ccd` for
  CCD entries). With no filters, JSON and CSV include all listed entries
  (including loaded custom entries and, with `--include-ccd`, cached CCD
  entries).
- `--residue-file` (repeatable) includes custom residue entries in the
  listing/search. A literal `-` is always rejected before catalog loading with
  `--residue-file '-' is not supported: provide a file path (stdin/stdout
  conventions are not implemented)` (exit 1, no file read and no file named `-`
  created).
- `--include-ccd` (alias `--ccd`) includes cached/resolved CCD components from
  the configured CCD cache (or resolved in memory) in the listing. Cached
  components are lazily parsed/verified; malformed or unsupported cached CIFs
  (for example `GLY`, or IDs colliding with standard/custom/built-in names)
  are skipped by default; `--include-unsupported-ccd` implies `--include-ccd`
  and includes them as error entries with `supported: false` and an `error`
  message. CCD JSON entries include `key` (`ccd:<ID>`), `pdb_name`, `parent`,
  `chirality`, `method`, `site`, `equivalent_to`, `source` (`ccd`),
  `supported`, `provenance`, `component_name`, `formula`, `component_type`,
  `atom_count`, `atom_names`, `rotamer_count`, `rotamer_dihedrals`,
  `cache_path` and `chem_comp_metadata` (parsed metadata summary, no
  protonation/charge model). `list` never fetches missing CCD entries from the
  network; `--ccd-cache`/`--ccd-offline`/`--ccd-online` configure the
  cache/provider used. `--ccd-offline` and `--ccd-online` are accepted for
  consistency with other commands but are effectively no-ops for listing:
  `list` never accesses the network and never fetches missing entries (an
  offline provider still records its offline flag in CCD provenance, while
  the listed cached entries are the same).
- CCD cache path rules when CCD listing is requested (`--include-ccd`,
  `--include-unsupported-ccd` or `--source ccd`): an explicit `--ccd-cache`
  directory that does not exist fails with
  `CCD cache directory does not exist: '<path>'` (exit 1, directory is not
  created); an explicit path that exists but is not a directory fails with
  `CCD cache path is not a directory: '<path>'`. A literal `--ccd-cache -` is
  always rejected with `--ccd-cache '-' is not supported: provide a file path
  (stdin/stdout conventions are not implemented)` (exit 1), regardless of
  whether CCD listing is requested, before any catalog or network access.
  When the default cache directory is
  used and does not exist, `--include-ccd` prints
  `note: CCD cache directory '<dir>' does not exist; no CCD entries listed`
  to stderr (suppressed by `--quiet`) and does not create the directory; an
  existing (even empty) cache directory suppresses the note. Without CCD
  listing flags, `list` output is unchanged and a missing `--ccd-cache`
  directory is accepted as provider configuration (an existing non-directory
  cache path still fails in catalog construction with `invalid CCD options:
  CCD cache path ... is not a directory`), but a literal `-` for `--ccd-cache`
  or `--residue-file` is still always rejected with the standard message
  above.
- `--quiet` suppresses the missing-default-CCD-cache note but not the listing
  output itself; `--verbose` prints `verbose: list format=<table|json|csv>`
  to stderr; `-q` and `-v` are mutually exclusive (exit 2); `--version`
  prints `PCcli 0.2.1` and exits 0.
- `--source {all,builtin,custom,ccd}` filters by source; `--source ccd`
  implies `--include-ccd`, `--source all` is the default and `--source
  builtin`/`custom` list only that source. Without `--include-ccd` (and
  without `--source ccd`), `list` output is unchanged even when CCD flags are
  supplied. `--source` values are lowercase choices (uppercase values are
  argparse exit-2 errors). Corrupt or missing built-in residue library data
  propagation is unchanged from earlier behavior (reported as a clean
  `error:` exit-1 message with path context).

Table and CSV display fields replace control characters with spaces.

### `show`

```
PCcli show KEY [--json] [--format {text,json}] [--residue-file FILE ...]
           [--ccd-cache DIR] [--ccd-offline | --ccd-online]
           [-q | -v] [--version]
```

`KEY` may be a standard one-letter key (e.g. `A`; `ACE` and `NME` also resolve
as standard keys), a built-in library key (`S:phosphorylation`), an alias
(`N:deamidation`) or a custom key (`custom:MYRES`) loaded with
`--residue-file`, or a CCD key `ccd:<ID>` resolved with
`--ccd-cache`/`--ccd-offline` (or online fetch by default; `--ccd-online`
matches the default online behavior and is mutually exclusive with
`--ccd-offline`). CCD component IDs are normalized uppercase (`ccd:sep` →
`ccd:SEP`); empty/invalid IDs, PDB-name collisions and missing offline cache
entries are concise errors (offline missing cache wording is documented under
CCD residues). `--format {text,json}` selects human-readable text (default)
or JSON output (case-insensitive with surrounding whitespace normalized to
lowercase); `--json` is an alias for `--format json`, `--json --format json`
is accepted, and `--json --format text` is a semantic error (exit 1, plain
stderr `error: --json cannot be combined with --format text`, no JSON error
envelope). Invalid `--format` values are argparse exit-2 errors. `--quiet`
and `--verbose` are accepted as global flags; `show` has no extra verbose
line and its primary output is not suppressed by `--quiet`. `--version`
prints `PCcli 0.2.1` and exits 0. A literal `-` is not accepted as a
`--residue-file` (it fails with `--residue-file '-' is not supported: provide
a file path (stdin/stdout conventions are not implemented)`, exit 1), and
`--ccd-cache -` is rejected with `--ccd-cache '-' is not supported: provide a
file path (stdin/stdout conventions are not implemented)` (exit 1), regardless
of the key being shown and before any catalog/file/network access. The
positional `KEY` is a residue key, not a path: `show -` reports an unknown
residue key rather than reading stdin (there is no stdin/stdout convention).
Human-readable output prints labelled fields:

- standard keys: `Key`, `Type`, `PDB name`, `Chirality`, and `Rotamers` (for
  example `Rotamers   : 2 (standard)` for `V`, or `Rotamers   : 0 (none)` for
  `A`, `P`, `ACE`, `NME` and `G`);
- aliases: `Key`, `Type`, `PDB name`, `Chirality`, `Rotamers`, `Parent`,
  `Method`, `Site`, `Equivalent`, `Provenance` (for example
  `PCcli show N:deamidation` shows `Rotamers   : 2 (standard)`);
- novel/custom/CCD residues: `Key`, `Type`, `Source`, `PDB name`, `Parent`,
  `Chirality`, `Method`, `Site`, `Equivalent`, `Provenance`, `Backbone`,
  `Rotamers   : N (<source>)`, followed by `  - A, B, C, D` lines only when
  the rotamer source is explicit, and then the atom list (`Atoms (N):` lines,
  or `Atoms (0): none`).

`Type` is `library`, `custom` or `ccd` consistently with the JSON `kind`; CCD
shows `Type: ccd`, `Source: ccd`, `Method: ccd`, `Site: none`,
`Equivalent: none`. For example `PCcli show S:phosphorylation` has
`Rotamers   : 1 (parent)` followed by `Atoms (6):` (no dihedral lines, because
its rotamers are parent-mapped), while `PCcli show ccd:SEP` shows
`Rotamers   : 3 (explicit)` and the three `  - N, CA, CB, OG` /
`  - CA, CB, OG, P` / `  - CB, OG, P, O1P` lines. `PCcli show R:citrullination`
has `Rotamers   : 6 (parent)`, and `PCcli show ccd:HYP` has
`Rotamers   : 0 (none)`.
Human output replaces control characters in displayed fields with spaces.
With `--json` or `--format json`, only the machine-readable JSON object is
printed:

- standard: exact keys `key`, `kind` (`"standard"`), `pdb_name`, `chirality`,
  `rotamer_count`, `rotamer_source` (`"standard"` when count > 0, else
  `"none"`), `rotamer_dihedrals` (always `[]`). For `V`:
  `{"key": "V", "kind": "standard", "pdb_name": "VAL", "chirality": "L",
  "rotamer_count": 2, "rotamer_source": "standard",
  "rotamer_dihedrals": []}`; `A`/`P`/`ACE`/`NME`/`G` report
  `rotamer_count: 0`, `rotamer_source: "none"`, `rotamer_dihedrals: []`;
- alias: includes `key`, `kind: "alias"`, `pdb_name`, `chirality`,
  `rotamer_count`, `rotamer_source` (`"standard"` when the equivalent
  standard residue has rotamers; e.g. `N:deamidation` has count 2),
  `rotamer_dihedrals` (`[]`), `parent`, `method`, `site`, `equivalent_to`,
  `provenance` and a `standard` subobject with `key`, `pdb_name` and
  `chirality`;
- novel library, custom or CCD spec payloads all share the same exact
  14 top-level keys: `key`, `source`, `kind`, `pdb_name`, `parent`,
  `chirality`, `method`, `site`, `atoms`, `rotamer_count`, `rotamer_source`,
  `rotamer_dihedrals`, `provenance`, `equivalent_to`. Here `source` is
  `builtin`, `custom` or `ccd`; `kind` is `library`, `custom` or `ccd`; each
  atom is `{name, element, refs, length, angle, dihedral}`. `rotamer_count` is
  the expected accepted count for the residue, not merely the length of
  `rotamer_dihedrals`: `S:phosphorylation` 1, `R:citrullination` 6, a custom
  delta-mode residue on parent `K` 4, CCD `SEP` 3 and `HYP` 0.
  `rotamer_source` is `"explicit"` when the spec declares explicit
  `rotamer_dihedrals`, `"parent"` when rotamers are parent-mapped, or
  `"none"` for a zero count. `rotamer_dihedrals` lists only explicit
  4-atom-name dihedrals and is `[]` for parent-mapped, standard, alias and
  no-rotamer residues (for example CCD `SEP` lists its three dihedrals,
  `HYP` reports `[]`, and a custom residue with explicit
  `["N", "CA", "CB", "CG"]` reports `[["N", "CA", "CB", "CG"]]`). For CCD
  residue `ccd:SEP`, `key` is normalized (`ccd:SEP`), `source: "ccd"`,
  `kind: "ccd"`, `method: "ccd"`, `site: ""`, `equivalent_to: null` and
  `provenance.mode: "ccd"`; CCD `provenance` includes component
  metadata/cache information, `chem_comp_metadata` (parsed formal
  charges/leaving atoms/bond orders/aromatic flags, metadata only), the
  heavy-atom `geometry_sanity` summary and the inferred `rotamers` summary
  (see CCD residues).

Unknown keys exit 1 with a concise message and suggestions, for example:

```
error: unknown residue key 'S:phosphorilation'; did you mean 'S:phosphorylation'? (other close matches: 's:phosphorylation', 'C:phosphorylation')
```

Three-letter bare names are residue names rather than `show` keys, and the
error message explains the expected spelling:

- `PCcli show SEP` reports `error: unknown residue key 'SEP' (did you mean
  'ccd:SEP'?; bare three-letter names are residue names, not show keys; for a
  CCD component use 'ccd:<ID>')`;
- `PCcli show ALA` (or lower/mixed case `ala`) suggests the standard
  one-letter key and the CCD alias, echoing the supplied key and using the
  uppercase CCD ID: `error: unknown residue key '<KEY>'; for the standard
  residue use its one-letter key 'A', or for a CCD component use
  'ccd:ALA'`;
- `PCcli show ZZZ` reports `error: unknown residue key 'ZZZ' (did you mean
  'ccd:ZZZ'?; bare three-letter names are residue names, not show keys; for a
  CCD component use 'ccd:<ID>')`;
- existing library/alias/custom suggestions are preserved (for example
  `show S:phosphorilation` suggests `S:phosphorylation` without a bare-
  three-letter hint).

An unknown `custom:<ID>` key includes a hint to supply `--residue-file`; a
`ccd:<ID>` error includes CCD cache/offline guidance (for example an offline
missing cache entry reports `error: invalid residue key 'ccd:SEP': CCD
component 'SEP' CIF not found in cache at <cache>/SEP.cif and offline mode
forbids network access. Place SEP.cif in <cache> or enable network access
(CLI: omit --ccd-offline; API: offline=False) to fetch
https://files.rcsb.org/ligands/view/SEP.cif.`). In JSON mode, unknown-key and
other operational errors still print a plain `error:` message to stderr with
exit 1 and empty stdout (no JSON error envelope). If the built-in residue
library data file is missing or corrupt, `show` reports that library data
error (with path/read context) for any key instead of misreporting it as an
unknown key; when the library is readable, genuine unknown keys keep the
unknown-key wording, suggestions and custom-residue hint.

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
  (if present, must normalize to the same ID), and optional
  `rotamer_dihedrals` (list of four-atom dihedral lists; see below).

Unknown entry fields are rejected. The `method`/`site` safe-token rules forbid
whitespace, commas, parentheses, control characters and non-ASCII characters,
which also prevents header/table injection. Anchored string fields also reject
trailing newline/CR/Unicode-line-separator characters in both schema and
loader. The formal schema pairs every strict anchored pattern with a
`[\n\r\u2028\u2029]` newline guard; bounded-width fields additionally carry
`maxLength` (`pdb_name` 3, `parent` 1 including the chirality-conditional
parent patterns, atom/ref/rotamer-dihedral atom names 4), while unbounded
strict patterns (`custom_id`/`key`, residue-ID mapping keys, `method`, `site`)
have the guard only and no `maxLength`; `chirality` is an exact `L`/`D` enum
(see Formal JSON Schemas). Further constraints:

- `pdb_name` must be exactly three uppercase ASCII alphanumeric characters
  (`[A-Z0-9]{3}`). The exact reserved set is 406 names: the 20 standard
  amino-acid PDB names, the caps `ACE`/`NME` (22), and the 384 built-in novel
  product PDB names (`Q00`-`Q4Z`, `Q50`-`Q5B`, `R00`-`R4Z`, `R50`-`R5B`).
  Those names are rejected (by both schema and loader), as are collisions
  with another custom residue; lookalikes such as `Q5C` and `R5C` are not
  built-in products and remain available to custom residues.
- `parent` is any single-letter standard amino acid, uppercase for L or
  lowercase for D (40 possible parents; `ACE`/`NME` are not allowed).
  `chirality` must be `"L"` for an uppercase parent and `"D"` for a lowercase
  parent. Lowercase `g` is accepted for a complete atom list, but delta mode
  is unavailable because no built-in `g` side-chain tree exists.
- `atoms` is a list of atom objects with exactly `name`, `element`, `refs`,
  `length`, `angle` and `dihedral`. Atom names must match `^[A-Z][A-Z0-9]{0,3}$`,
  be unique, and not be `N`, `CA`, `C`, `O` (backbone) or `OXT`. `element`
  must be one of the exact enum of 442 strings: the 117 recognized
  non-hydrogen chemical element symbols in any letter case (for example `C`,
  `c`, `Cl`, `cl`, `CL`, `Og`, `og`; the loader canonicalizes accepted
  symbols to uppercase). Custom residues are heavy-atom only: hydrogen (`H`,
  `h`) and the hydrogen isotope spellings `D`, `d`, `T`, `t` are rejected, as
  are unknown/non-element strings such as `Qq`, `Xx`, `Zz`, `Hh`, `Carbon`,
  `C1` and the empty string. `refs` must contain three distinct atom names;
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

Optional `rotamer_dihedrals` enables generic rotamers for a custom residue:
each entry is a four-atom dihedral `[A, B, C, D]` rotating the bond `B-C`.
All four atom names must be distinct existing backbone (`N`, `CA`, `C`, `O`)
or side-chain atoms of the residue, and the `B-C` bond must be an acyclic
placement-tree edge (one endpoint is a strict ancestor of the other via
`AtomSpec.refs[2]`). In addition, `B-C` must not belong to a ring in the
product heavy-atom graph: the graph adds backbone bonds, placement edges,
the parent ring-closure bonds for the spec's **explicit** `parent` key (F/Y
`CE2-CZ`, H `CE1-NE2`, W `NE1-CE2`/`CH2-CZ3`, P `N-CD`; no parent closure
edges are inferred from side-chain atom names when `parent` is unspecified or
`None`) and the benzyl phenyl closure `C2-C7`
(detected whenever the `C2-C3-C4-C5-C6-C7` placement chain is present with
`C3` anchored on `C2` through `C7` anchored on `C6`, regardless of whether
`C2` hangs from `C1` or another atom and independently of `parent`; shorthand
custom benzyl chains without `C1` and OG-anchored rings get the same closure,
while broken or unrelated chains receive none; the validation reference graph
also retains the closure for `method == "benzylation"`), and any bond whose
endpoints remain connected after removing it is rejected as a ring bond
(rotating it would open/distort the ring). Tuples are canonicalized so `B`
is toward the backbone and `C` downstream (reversed input is normalized);
reference `A` must lie on the `B` side and `D` must be strictly downstream of
`C`. Duplicate canonical dihedrals (including reversed `(A, B, C, D)` /
`(D, C, B, A)` spellings) are rejected with a `duplicate rotamer dihedral`
message at normalization, JSON load, programmatic catalog construction and
`apply_rotamers` time. Invalid names, duplicate atoms, ring bonds,
non-ancestor bonds and unsupported reference positions are rejected with
context (at normalization,
JSON load, programmatic `ResidueCatalog` construction and `apply_rotamers`
time). The same validation applies to programmatic
`ResidueSpec(rotamer_dihedrals=...)`; without explicit `rotamer_dihedrals`,
custom `SpecGeo` residues use parent-mapped rotamers implemented by rigid
subtree rotations (see Python API rotamers). CCD components use inferred
generic `rotamer_dihedrals` (see CCD residues). The custom JSON loader,
programmatic `ResidueCatalog(custom_specs=...)` validation and the CCD
converter all pass the explicit `parent` key consistently. Consequently an
acyclic custom residue with a three-carbon `CB`/`CG`/`CD` side chain and an
explicit parent such as `G`/`A`/`S`/`K` (L or D) plus explicit
`rotamer_dihedrals` (for example `[["CA", "CB", "CG", "CD"]]`) loads, builds,
rotates and validates cleanly; previously it was falsely rejected as a
`chemical ring`. A parent `P`/`p` ring bond (`CA-CB-CG-CD`, closed by the
proline `N-CD` closure) and shorthand benzyl ring bonds are still rejected.
With `parent=None`, parent closures are not inferred (a Pro-like atom list
without a parent does not receive the `N-CD` closure), while the benzyl
`C2-C7` closure is still detected.

`AtomSpec`/`ResidueSpec` are frozen dataclasses, but `ResidueSpec.provenance`
is a mutable mapping that may be shared with cached library specs; treat it
as read-only and do not mutate it in place.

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

### CCD residues (`ccd:<ID>`)

`PeptideConstructor.ccd_provider.CCDProvider` resolves wwPDB Chemical
Component Dictionary (CCD) components into ordinary `ResidueSpec` objects for
explicit `ccd:<ID>` keys. It is deliberately strict and never fabricates
fallback geometry:

- **Keys and IDs.** Component IDs are stripped of surrounding whitespace and
  uppercased to exactly three ASCII alphanumeric characters
  (`^[A-Z0-9]{3}$`); `ccd:sep` resolves to `ccd:SEP`. Empty/invalid IDs and
  PDB-name collisions (standard residues/caps, custom residues or built-in
  library products) are rejected; CCD keys never override standard/cap/
  built-in keys. `normalize_ccd_id` accepts the IDs with or without a
  `ccd:` prefix; `ResidueCatalog.is_ccd_key(key)` checks syntactic validity.
- **Provider/cache.** `CCDProvider(cache_dir=None, offline=False,
  timeout=30.0)` resolves the cache directory as: explicit `cache_dir` >
  non-empty `PEPTIDECONSTRUCTOR_CCD_CACHE` environment variable > platform
  user cache (`$XDG_CACHE_HOME/PeptideConstructor/ccd` if `XDG_CACHE_HOME` is
  set, otherwise `~/.cache/PeptideConstructor/ccd` on POSIX,
  `~/Library/Caches/PeptideConstructor/ccd` on macOS,
  `%LOCALAPPDATA%/PeptideConstructor/ccd` on Windows). CIF files live at
  `<cache_dir>/<ID>.cif`. Existing cache files are read offline-first and
  never overwritten. If absent and `offline=False`, the provider fetches
  `https://files.rcsb.org/ligands/view/<ID>.cif` (timeout default 30 s),
  validates the CIF and only then atomically writes the cache file (cache
  directory created lazily on first fetch only). Malformed/unsupported cached
  CIFs raise a clear `ValueError` naming the component and cache path and are
  not repaired or silently re-fetched: parse errors use the concise prefix
  `CCD cached CIF at <path> for component 'X': ...`, and conversion/geometry
  errors use `CCD component 'X' from cached CIF at <path>: ...` (no duplicated
  component context); the cache file is left unchanged. An existing cache path that is a
  regular file (not a directory) is rejected cleanly by `CCDProvider` and
  CLI commands with a `ValueError`/`error:` naming the path and saying it is
  not a directory; a missing cache directory is allowed and created only on
  a successful fetch. An offline provider (`offline=True` in the API or
  `--ccd-offline` in the CLI) never requests the network; a missing cache
  file raises `FileNotFoundError` with the component ID, cache path, the
  offline policy, the exact place to put the CIF and CLI/API guidance to
  enable network access instead:
  `CCD component 'SEP' CIF not found in cache at <cache>/SEP.cif and offline
  mode forbids network access. Place SEP.cif in <cache> or enable network
  access (CLI: omit --ccd-offline; API: offline=False) to fetch
  https://files.rcsb.org/ligands/view/SEP.cif.` There is no silent fallback
  between network and cache. Requesting an explicit `ccd:<ID>` key through a
  catalog that has no configured CCD provider raises a `ValueError` with
  CLI/API guidance:
  `CCD residue key 'ccd:SEP' requires a configured CCD provider (CLI: pass
  --ccd-cache DIR, and omit --ccd-offline to allow fetching; API:
  configure ResidueCatalog(ccd_provider=CCDProvider(...))).`
  For cache hits, `retrieved_at`/`retrieved_date` are the cached CIF file
  modification time in UTC with `retrieved_at_source: "cache_file_mtime"`;
  newly fetched components use the actual fetch time with
  `retrieved_at_source: "fetch_time"`. `resolve_spec`/`get_spec` return the `ResidueSpec`;
  `load_component`/`component`/`get_component` return a `CCDComponent`;
  `normalize_id`, `cache_path_for`, `is_cached` and the `resolved_ids`
  property provide introspection. Module constants:
  `CCD_CACHE_ENV_VAR = "PEPTIDECONSTRUCTOR_CCD_CACHE"` and
  `CCD_SOURCE_URL_TEMPLATE`; `CCDProvider`/`CCDComponent` are lazily exported
  from the top-level package.
- **Supported subset.** Required peptide backbone atoms `N`, `CA`, `C`, `O`
  with bonds `N-CA`, `CA-C`, `C-O` and valid ideal heavy-atom Cartesian
  coordinates; every other heavy atom must be bonded into the peptide
  backbone and have a PDB-style atom name matching `^[A-Z][A-Z0-9]{0,3}$`
  (not a reserved backbone/OXT name) and a valid heavy element symbol. `OXT`
  and all hydrogens (H/D/T and isotope spellings) are skipped and recorded in
  provenance (`skipped_atoms`, `skipped_atom_details`). The component must
  have a chiral `CA` (a non-backbone heavy neighbor bonded to `CA`, preferring
  `CB`): achiral/glycine-like components (for example `GLY`) are rejected.
  Chirality is inferred from the signed volume of `N-CA-C-<neighbor>`
  relative to the builder's L-alanine frame; `parent` is `A` for L and `a`
  for D. CCD backbone internal geometry is never used: CCD ideal N/CA/C
  coordinates are rigidly aligned to the builder parent backbone with a
  proper-rotation Kabsch fit, the builder's standard O is used only as a
  placement reference, and connected side-chain atoms are converted to an
  ordered `AtomSpec` tree by BFS from backbone `N/CA/C/O`. Length/angle/
  dihedral values are rounded to 6 decimals, checked against catalog ranges,
  and reconstruction must reproduce every aligned CCD side-chain atom within
  `1e-3` Å. Before chirality/alignment, the parsed CCD `N`/`CA`/`C`
  coordinates must form a non-degenerate triangle: every pairwise distance
  must be at least `0.5` Å and the triangle area at least `0.1` Å²
  (coincident/collinear backbones are rejected as degenerate); after
  chirality inference, the proper-rotation Kabsch RMSD of the aligned
  `N`/`CA`/`C` triangle to the selected parent builder frame must be at most
  `0.25` Å. More distorted backbones are rejected as unsupported rather than
  silently accepted; the bundled real wwPDB fixtures align at
  0.011-0.015 Å (`SEP` 0.015254, `TPO` 0.014952, `HYP` 0.011442, `MSE`
  0.014581, `MLY` 0.014857, `CSO` 0.014398, `DAL` 0.014510 Å).
  Acyclic peptide-like side chains (for example live wwPDB `NLE`, `NVA`,
  `ORN`, `DAB`, `ABA` and `AIB`) are supported: parent ring-closure edges are
  applied only for the explicit CCD-derived parent (`A`/`a`) and are never
  inferred from `CB`/`CG`/`CD` atom names, so these components are no longer
  falsely closed as proline rings. Components lacking the required backbone
  atoms (for example `CIT`) remain unsupported and raise the missing-backbone
  error.

  **Heavy-atom geometry sanity.** After connectivity/backbone checks and
  before side-chain conversion, the parsed CIF ideal heavy-atom geometry is
  validated: every heavy-atom bond among non-hydrogen atoms with ideal
  coordinates (including `OXT` when present) must have a length within
  `0.65–1.25 ×` the sum of Cordero covalent radii (a conservative `1.5 Å`
  fallback radius is used for elements outside the table), and every
  heavy-atom bond angle at a center with at least two heavy neighbors must be
  at least `75°` (`50°` only when the two neighbors are themselves bonded,
  allowing closed three-membered rings) and at most `180°`. Hydrogens are
  excluded. Violations raise a clear `ValueError` naming the component, cache
  source/path, offending atoms, observed value and expected bounds before any
  cache write; the cached CIF is left unchanged and the component is not
  recorded as resolved. The provenance `geometry_sanity` object records the
  method (`heavy_atom_bond_graph_sanity`), checked bond/angle counts, allowed
  and observed bond-length-ratio ranges, angle bounds, observed minimum angle,
  covalent-radii source/fallback and notes. For example, shifting the `CSO`
  `OD` ideal coordinate by `+0.1–+0.3 Å` remains within the bounds and is
  accepted, while `+1.0 Å` is rejected by the angle bound and `+3.0 Å` by the
  bond bound; the test suite verifies these cases along with the
  bundled fixtures (observed bond ratios `0.850–1.015`, per-fixture minimum
  angles `95.05°–109.42°`). These bounds are coarse chemical sanity guards,
  not a force-field/energy validation: small distortions inside the bounds
  are accepted, and cached CIFs are trusted beyond these bounds.

  Rotatable side-chain dihedrals are inferred deterministically from
  the CCD heavy-atom topology and parsed bond orders: candidate bonds are
  single (`SING`), non-aromatic, acyclic placement-tree bonds (terminal-axis
  and otherwise unsuitable bonds are excluded under documented selection
  rules). The inferred four-atom dihedrals are stored in
  `ResidueSpec.rotamer_dihedrals`, and their count is the residue's expected
  rotamer angle count. For the bundled fixtures the inferred counts are
  `SEP` 3, `TPO` 3, `HYP` 0, `MSE` 3, `MLY` 5, `CSO` 2 and `DAL` 0; live
  peptide-like components resolve with `NLE` 3, `NVA` 2, `ORN` 3, `DAB` 2,
  `ABA` 1, `AIB` 0, etc. `HYP`, `DAL` and `AIB` therefore reject rotamers
  (`does not support rotamers`), while components with inferred dihedrals
  accept generic rotamer angle lists (`--rotamers`/spec `rotamers`, API
  `rotamers=...`). Rotamer inference is topology/bond-order based, not a
  force-field rotamer library or energy model; user-supplied angles are not
  validated for conformational plausibility, and validation does not check
  spec dihedrals.
- **Provenance.** `provenance.mode` is `"ccd"` with `component_id`,
  `component_name`, `formula`, `component_type`, `source`, `source_url`,
  `cache_path`, `cache_status` (`cache_hit` or fetched), `offline`,
  `retrieved_at`/`retrieved_date`, `retrieved_at_source`
  (`cache_file_mtime` or `fetch_time`), `sha256`, `skipped_atoms`/
  `skipped_atom_details`, `chem_comp_metadata`, `rotamers`,
  `backbone_policy`, `chirality_method`, `rounding`,
  `max_reconstruction_error_angstrom`, `verification`, `geometry_sanity`
  and `notes`.
  `backbone_policy` records the Kabsch proper-rotation fit, including
  `kabsch_rmsd_angstrom` and `max_kabsch_rmsd_angstrom` (`0.25`);
  `chem_comp_metadata` records parsed CCD formal charges (`_chem_comp_atom.
  charge`), charged atom names, leaving-atom flags/details, bond value-order
  counts, heavy-atom bond orders and aromatic bond flags. These are parsed
  metadata for inference/audit only: no protonation state, tautomer,
  partial-charge or full charge model is applied, and heavy leaving atoms are
  retained under the existing hydrogen/`OXT`-only skip policy. The `rotamers`
  summary records method `ccd_acyclic_single_bond_inference`, count,
  dihedrals, selection rules, excluded bonds, atom-choice policy and notes.
  `geometry_sanity` is JSON-safe and records `method`, `checked_heavy_bonds`,
  `checked_heavy_bond_angles`, `bond_length_ratio_range` (`[0.65, 1.25]`),
  `observed_bond_length_ratio_range`, `min_angle_degrees` (`75.0`),
  `min_three_membered_ring_angle_degrees` (`50.0`), `max_angle_degrees`
  (`180.0`), `observed_min_angle_degrees`, `covalent_radii` and `notes`;
  `provenance.notes` mentions the heavy-atom geometry sanity checks.
- **Catalog/listing/validation semantics.** Configure via
  `ResidueCatalog(ccd_provider=CCDProvider(...))` or
  `ResidueCatalog.from_files(paths, ccd_provider=...)`; `ResidueCatalog.default()`
  remains built-in-only. `ccd:<ID>` keys resolve on demand; `show ccd:<ID>`
  resolves explicitly through the provider (cache/offline or online fetch);
  `list --include-ccd` (or `--source ccd`/`--include-unsupported-ccd`)
  enumerates cached/resolved CCD components without fetching missing entries;
  default `list` output excludes CCD entries. `spec_for_pdb_name` strips
  whitespace and uppercases, then checks custom, already-resolved CCD,
  built-in and finally cached CCD CIFs from the provider cache/memory; it
  lazily parses/verifies/records a cached component and never triggers a
  network fetch for a missing cache file. Malformed/unsupported cached CIFs
  propagate a clear `ValueError` (with the concise cached-CIF wording above)
  instead of being silently skipped.
  `catalog_info()["ccd"]` reports `enabled`, `cache_dir`, `offline`,
  `cached_count`, `cached_ids`, `resolved_count`, `resolved_ids`,
  `resolved_keys`, `resolved` (per-key metadata including `rotamer_count`,
  `rotamer_dihedrals`, `provenance`, `chem_comp_metadata`) and `notes`.
  `PCcli` supplies `--ccd-cache DIR`/`--ccd-offline`/`--ccd-online` on
  `build`, `append`, `validate`, `list` and `show`; specs accept
  `ccd_cache`/`ccd_offline`; CLI `--ccd-cache` overrides the spec, and on
  `build` `--ccd-online` overrides spec `"ccd_offline": true` while
  `--ccd-offline` forces offline resolution (`--ccd-offline` and
  `--ccd-online` are mutually exclusive). `list` accepts both flags as
  compatibility no-ops (it never networks); `validate`/`show` default to
  online and `--ccd-online` matches that default. Build/append emit
  `USER  Map` entries such as
  `2=ccd:SEP(SEP,parent=A,method=ccd)` and manifest entries with
  `kind: "ccd"`. `validate` resolves explicit `ccd:<ID>` keys in `-s`
  (cache/offline/network), and without `-s` still auto-recognizes **cached**
  CCD PDB names through `spec_for_pdb_name` (no network fetch); an uncached
  unknown non-standard PDB name produces an `unsupported_residue` warning and
  is skipped. Supplying a sequence that omits an unresolved residue can
  therefore length-match the remaining recognized residues with only that
  warning, not `sequence_mismatch`; `append` (validation on by default, or
  `--validate`) and `append --rewrite-header` use the same cached CCD
  inference.

```python
from PeptideConstructor import (
    CCDProvider,
    ResidueCatalog,
    append_residues,
    build_peptide,
    validate_structure,
)

provider = CCDProvider(cache_dir="ccd_cache", offline=True)
catalog = ResidueCatalog(ccd_provider=provider)
built = build_peptide(["A", "ccd:SEP", "K"], catalog=catalog)
report = validate_structure(
    built, sequence=["A", "ccd:SEP", "K"], catalog=catalog
)
```

The example assumes `ccd_cache/SEP.cif` already exists (copy it from
`tests/ccd_fixtures/`, or use an online provider to allow a one-time fetch);
an offline provider never makes a network request. With a provider configured,
`validate_structure(built, catalog=catalog)` without `sequence=` also
recognizes the cached `SEP` PDB name offline.

The bundled offline fixtures in `tests/ccd_fixtures/` contain real wwPDB CIFs
for `SEP`, `TPO`, `HYP`, `MSE`, `MLY`, `CSO`, `DAL` and `GLY` (URLs and
SHA-256 values are listed in `tests/ccd_fixtures/README.md`); tests use them
without network access.

### Exit codes

The root help, every subcommand help and `PCcli` error handling use the
convention: **0 success; 1 runtime/data/validation failure; 2 usage/argument
error; `--fail-on-warnings` exits 1 on warnings**.

- `0` : success, including `PCcli` (no arguments), `PCcli --help`,
  `PCcli -h`, `PCcli help [COMMAND]`, `--version` (global, per-subcommand,
  `help --version`, legacy), `list`, `show`, successful `build`/`append`
  (including dry-run when validation would not block writing), clean
  `validate`, and warning-only `validate` without `--fail-on-warnings`.
  Validation warning-only `validate --json` still exits 0 with `"passed":
  true` unless `--fail-on-warnings` is given.
- `1` : runtime, data, semantic or validation failure. Expected CLI errors
  print a concise `error: ...` message to stderr with no traceback. Validation
  failures print the report: `validate` prints its text report to stdout (or
  to `-o FILE`, or JSON with `--format json`/`--json`) or, under `--quiet` on
  error/fail-on-warnings, the summary to stderr; `build` and `append` print
  the validation summary to stderr and write no output/manifest (existing
  files and the append input stay untouched). In `validate` JSON mode,
  operational errors emit the JSON error envelope to stdout with empty stderr
  and exit 1 (no `-o` file); `--json --format text` conflicts instead exit 1
  with a plain stderr `error:`; `list`/`show` `--json` conflicts are plain
  stderr `error:` exit-1 errors as well. Other exit-1 cases include:
  `--spec` with `-s`, bad tokens, `--chain-id` invalid or combined with a
  `chains` spec, `--fail-on-warnings` with `--no-validate`/spec
  `"validate": false`, `--in-place` rule violations, `--insert-after`
  conflicts/not-found/ambiguous/C-terminal/boundary errors, rotamers with
  chains/unknown residues/wrong counts/out-of-range indices, stereoisomer
  file/eligibility/index errors, chemistry spec/flag/scope errors and missing
  RDKit, `chemistry.max_iters` or `--max-iters` above `1000000`, `spacing`/
  offset beyond `1000000`, final coordinate-bound and PDB
  coordinate-serialization overflow (no output/manifest, existing output
  untouched), malformed/coordinate-less PDB parse errors, strict-UTF-8
  header/input errors, missing/corrupt built-in residue library data errors
  in validation/inference/append (clean `error:` with `DATA_PATH` context; no
  output written and existing output/input untouched), CCD
  resolution/offline/collision/cache-path errors, spec/rotamers/
  stereoisomers/chemistry strict-JSON errors, format-inference errors
  (unknown input suffix without `--input-format`), path collisions, empty
  `--search` text, `--all-chains` with `-s`/`--chain`, `--all-models` with
  `--model`, missing chain/model (`Chain 'B' not found...`, `Model 5 not
  found...`), `--json` combined with `--format text` (`validate`/`show`) or
  `--format table`/`csv` (`list`), list explicit `--ccd-cache` errors when
  CCD listing is requested, `--rewrite-header` inference failures, and
  build/append `--dry-run` when validation reports errors (or warnings with
  `--fail-on-warnings`). Literal `-` path errors also exit 1 and use the same
  standard message across all commands:
  `<what> '-' is not supported: provide a file path (stdin/stdout conventions
  are not implemented)`. The `<what>` labels are `--output`, `--manifest`,
  `--spec`, `--residue-file`, `--rotamers`, `--stereoisomers` and
  `--ccd-cache` for `build` (plus `spec 'output'`, `spec 'manifest'`,
  `spec 'residue_files[0]'` and `spec 'ccd_cache'` when the dash comes from a
  spec); `--input`, `--output`, `--manifest`, `--residue-file`, `--rotamers`,
  `--stereoisomers` and `--ccd-cache` for `append`; `input`,
  `--residue-file`, `--ccd-cache` and `--output` for `validate`; and
  `--residue-file` and `--ccd-cache` for `list` and `show`. `validate` checks
  all dash paths before parsing input (so `--input-format` does not bypass
  it); its JSON mode emits the JSON error envelope to stdout (empty stderr)
  and its text mode prints `error: ...` to stderr. `list` and `show` reject
  dash `--residue-file`/`--ccd-cache` values always (even without CCD listing
  flags), with plain stderr `error: ...` and exit 1. No command creates a file
  named `-`, and positional `show -` is an unknown residue key (not stdin).
- `2` : usage/argument (argparse) errors, including unknown options (reported
  with subcommand usage and optional suggestion, before missing-required
  checks), unknown subcommands (`PCcli: error: unknown command '...'` with a
  suggestion or supported-command list), `help UNKNOWN`/extra `help`
  arguments, missing required arguments (`append` requires `-i`, `-o`, `-s`;
  `validate` requires `INPUT`; `show` requires `KEY`), rejected abbreviations
  such as `--model` on `build` or `--seq`/`--no-valid`/`--j`, invalid
  `--cap`/`--format`/`--terminus`/`--input-format`/`--layout`/`--source`/
  `--optimize` choices, invalid `--models`/`--model`/`--model-index`/
  `--insert-after` integer values (including negative model indices, reported
  as `model index must be an integer >= 0`), non-numeric or `< 1`
  `--max-iters` values, non-finite/negative `--spacing` values, mutually
  exclusive `--validate`/`--no-validate`, `--ccd-offline`/`--ccd-online`,
  `--preserve-oxt`/`--no-preserve-oxt`, header-mode flags,
  `--quiet`/`--verbose` conflicts, and `--dry-run` with `list`/`show`
  (`PCcli list: error: --dry-run is not supported for 'list'`). `--help` and
  `--version` still exit 0 when combined with an unknown option (for example
  `PCcli append --bogus --help`).

### CLI limitations

- CLI argument parsing intentionally has no option abbreviations and no
  stdin/stdout (`-`) conventions. Only documented full names/aliases work;
  unknown options, unknown commands and invalid choices exit 2 (unknown
  commands/options include a suggestion when available). Literal `-` is not a
  supported path anywhere; all commands reject it for their path inputs with
  the uniform `<what> '-' is not supported: provide a file path (stdin/stdout
  conventions are not implemented)` message (exit 1; `validate` JSON mode uses
  its JSON error envelope), before reading or creating any file. `show -`
  treats `-` as a residue key (unknown key), not stdin. `build` prints a
  non-fatal `note: --layout/--spacing have no effect for a single-chain build (they position multiple chains relative to each other)` to stderr when
  exactly one chain is built with non-default effective `layout`/`spacing`
  (from CLI flags or spec fields); the note is suppressed by `--quiet`, is
  still printed during `--dry-run` unless `--quiet`, follows the `--verbose`
  line when both apply, and is never printed for multi-chain builds or default
  values. `--dry-run` is not supported by `list`/`show`; `--quiet` suppresses
  informational output/notes (including the single-chain layout/spacing note)
  but never dry-run plans, validation warnings/errors, primary list/show
  output or validate JSON/`-o` output;
  `show` accepts `-q/-v` without extra output, and `list --verbose` only
  prints `verbose: list format=...`. `validate` JSON operational errors use a
  JSON envelope on stdout, whereas `show --json`/`list --json` errors,
  `--json --format text` (`validate`/`show`) conflicts and all argparse
  errors remain stderr messages. `append`/`build` output+manifest pair
  preparation makes both temp files before either replacement, but the final
  two `os.replace` calls are not one atomic swap across both paths (if the
  second replacement fails, the output may already be new while the manifest
  is not). Shell completion scripts are optional; bash completion is tested,
  while zsh completion could not be runtime-tested here (zsh is not
  installed).
- CCD support covers only the strict peptide-like subset (chiral `CA`,
  connected heavy atoms, ideal coordinates, backbone `N`/`CA`/`C`/`O` and
  bonds); `OXT`/hydrogens are skipped and recorded, achiral components such
  as `GLY` are rejected, degenerate/collinear `N`/`CA`/`C` triangles
  (pairwise distance < 0.5 Å or area < 0.1 Å²) and backbones with Kabsch
  alignment RMSD > 0.25 Å are rejected as unsupported, and explicit
  `ccd:<ID>` keys resolve on demand.
  `list` enumerates cached/resolved CCD components only with
  `--include-ccd`/`--source ccd`/`--include-unsupported-ccd` and never fetches
  missing entries; `spec_for_pdb_name` lazily recognizes cached CIFs but never
  fetches the network. `validate` and `append` (default validation or
  `--validate`; also `--rewrite-header`)
  auto-recognizes cached CCD PDB names offline when a cache/provider is
  configured; uncached unknown non-standard PDB names produce
  `unsupported_residue`, and an expected sequence omitting such an unresolved
  residue can pass with only that warning instead of a mismatch. A missing or
  corrupt built-in residue library data file is not `unsupported_residue`; it
  propagates the data-path error cleanly (see the library-data bullet below).
  CCD rotamers are inferred from topology/bond orders (`SEP` 3, `TPO` 3,
  `HYP` 0, `MSE` 3, `MLY` 5, `CSO` 2, `DAL` 0 for the fixtures; live
  peptide-like `NLE` 3, `NVA` 2, `ORN` 3, `DAB` 2, `ABA` 1, `AIB` 0, etc.),
  not from a force-field rotamer library; parsed `chem_comp_metadata` is
  metadata only. Live acyclic peptide-like components such as `NLE`, `NVA`
  and `ORN` resolve/build/validate cleanly because parent ring-closure edges
  apply only for the explicit CCD-derived parent (`A`/`a`), never from
  side-chain atom names; a component missing required backbone atoms (for
  example `CIT`) still raises the missing-backbone error. Parsed heavy-atom
  ideal geometry is also sanity-checked before conversion: heavy bonds must
  be `0.65–1.25 ×` the Cordero covalent-radii sum (`1.5 Å` fallback radius),
  heavy-atom angles at centers with ≥2 heavy neighbors must be `75°–180°`
  (`50°–180°` only for closed three-membered rings), `OXT` is included when
  ideal coordinates are present, and H is excluded. Errors use the concise
  cached-CIF wording (`CCD cached CIF at <path> for component 'X': ...` or
  `CCD component 'X' from cached CIF at <path>: ...`), leave the cache file
  unchanged and do not record the rejected component as resolved. These
  bounds are coarse: small distortions within the bounds are accepted, cached
  CIFs are trusted beyond these bounds, and arbitrary custom/CCD ring
  closures are not inferred (only explicit-parent, benzyl or CCD-provenance
  bonds are checked). Tests run offline
  against `tests/ccd_fixtures/`.
- Rotamers are strict: finite real numbers, canonical index keys, exact
  expected counts, and no legacy short-list fallback in the high-level API.
  Out-of-range rotamer/stereoisomer indices report the index base explicitly
  (for example `rotamers index 5 is out of range for a sequence of length 2
  (indices are 0-based input residue indices, not 1-based header/PDB residue
  numbers; valid indices 0..1)` and `stereoisomers index 5 is out of range
  for a sequence of length 2 (0-based input residue indices; not 1-based
  header/PDB residue numbers; valid indices 0..1)`; an empty sequence reports
  `no valid residue indices`). Rotamer/stereoisomer input mappings use
  0-based input/added/inserted residue indices (not 1-based PDB residue
  numbers or header positions).
  Standard residues and aliases delegate to `Geometry.inputRotamers`, which
  validates all supplied values (including extra trailing values) as finite
  real numbers atomically (`<Class>.inputRotamers: <attr> must be a finite
  number, got ...`; booleans/NaN/Inf/str/None rejected) while a finite short
  list keeps the legacy `Input Rotamers List: not long enough` no-op/print and
  finite extra values are ignored. It also rejects inconsistent full lists on
  shared-axis dihedrals (Val/Thr/Ile/Leu/Arg L/D; equal deltas modulo 360°,
  tolerance `1e-3°` from defaults); high-level API/library/append/insert/CLI/
  spec errors carry `residue '<key>' at index <i>: ...` context while direct
  `Geometry.inputRotamers` raises without that location prefix. Novel
  library, custom and CCD `SpecGeo` residues use explicit
  `rotamer_dihedrals` when present, or parent-mapped rotamers implemented by
  rigid subtree rotations for library products (including
  `R`/`r:citrullination`, 6 rotamers); custom/CCD explicit rotation bonds in
  a chemical ring are rejected, and duplicate canonical explicit dihedrals
  (including reversed tuples) are rejected with `duplicate rotamer dihedral`
  at normalization/load/catalog/apply time. Parent ring-closure edges
  (F/Y/H/W/P) are added only when the spec's explicit `parent` key is known
  (the custom JSON loader, programmatic `ResidueCatalog(custom_specs=...)`
  validation and the CCD converter all pass it consistently), never by
  side-chain atom-name subset inference; acyclic custom three-carbon
  `CB`/`CG`/`CD` side chains on parents such as G/A/S/K and live peptide-like
  CCD chains (`NLE`, `NVA`, `ORN`, `DAB`, `ABA`, `AIB`) are therefore accepted
  rather than falsely rejected as Pro rings. Explicit parent `P`/`p` ring-bond
  rotamers are still rejected as `chemical ring`. The implicit benzyl
  `C2-C7` closure is detected consistently for shorthand custom `C2..C7`
  chains without `C1` independently of parent (ring-bond rotamers rejected,
  exocyclic accepted; broken or unrelated chains get no closure).
  Unsupported/0-count residues (for example `HYP`, `DAL`, `AIB`) fail with
  `ValueError`/CLI error before output or mutation.
  Rotamer dihedral values are not checked by validation, and rotamer
  application performs no clash or energy screening: arbitrary angles are
  torsional targets only and can create severe nonbonded heavy-atom overlaps.
  An independent round-2 audit of random rotamer trials found about 5.7% had
  `< 1.8 Å` heavy-atom contacts (minimum ~0.42 Å), with about 28% for generic
  CCD components. Validation reports such overlaps only as
  `intra_residue_clash` warnings (not errors); `strict=True` does not raise on
  warnings. Inspect warnings, run `PCcli validate --fail-on-warnings`, and/or
  minimize externally before use.
- Custom residue files are strict JSON and heavy-atom only: `method`/`site`
  are restricted to safe tokens (`^[A-Za-z0-9_.+-]+$` and
  `^[A-Za-z0-9_.+-]*$`), elements must be one of the exact 442-case-variant
  enum of the 117 non-hydrogen element symbols (hydrogen and isotopes
  `H`/`h`/`D`/`d`/`T`/`t` are rejected), `pdb_name` excludes the exact 406
  reserved names (standard 20 + caps 2 + built-in products 384; `Q5C`/`R5C`
  are available), custom aliases are not supported (`equivalent_to` must be
  omitted or `null`), optional `rotamer_dihedrals` entries must be four
  distinct existing atoms on an acyclic placement-tree bond, not a ring
  bond, with valid reference positions and no duplicate canonical dihedral;
  duplicate JSON keys, non-finite/overflow numbers and invalid UTF-8 are
  rejected. Anchored fields reject trailing newline/CR/`U+2028`/`U+2029`
  consistently in schema and loader; the schema pairs every strict anchored
  pattern with the newline guard and adds `maxLength` only to bounded fields
  (`pdb_name` 3, `parent` 1 including chirality-conditional patterns,
  atom/ref/rotamer-dihedral names 4, and `chain_id` 1 in job specs/build
  manifests/append manifests),
  while unbounded strict patterns (`custom_id`/`key`, residue-ID mapping keys,
  `method`, `site`, rotamer/stereoisomer mapping keys) have the guard only and
  no `maxLength`; `chirality` is an exact `L`/`D` enum.
- `make_structure` and `make_extended_structure` remain standard one-letter
  only and do not accept library keys.
- C-/N-terminal extension requires the existing terminal residue at the
  extended end to be one of the 20 standard amino acids with `N`/`CA`/`C`/`O`
  (caps, hetero, incomplete, library, custom and CCD terminal residues are
  rejected). Internal insertion is implemented via `insert_residue`/
  `insert_residues` and `append --insert-after RESNUM` using the rigid-suffix
  policy (both boundary residues must be standard amino acids; existing
  residue numbers/insertion codes are never renumbered; the suffix keeps its
  internal geometry/IDs/`OXT`; failures are atomic). Only the selected
  model/chain is modified (`append --model`, default 0). Default
  `--preserve-header` does not regenerate or update PDB/mmCIF header records
  for added/inserted residues (use `--rewrite-header` to regenerate USER
  records for all polymer chains in the selected model); mmCIF stores headers
  as leading `#PCHEADER` comments, not native categories. Header reading is
  strict UTF-8; output header validation rejects embedded newlines, NUL, C0
  controls other than tab, DEL, C1 controls (`U+0080`–`U+009F`, including
  `U+0085`) and `U+2028`/`U+2029`, while preserving tab and non-control
  Unicode. Custom non-generated header lines, including same-label
  lines such as `USER  Sequence : custom user line` and legacy custom
  non-generated lines, are preserved by rewriting; generated-line grammar
  includes backslash continuation lines and legacy raw single-character
  printable ASCII chain prefixes (`!`..`~`) on `Residues`/`Map` entry starts
  (first entry and after `; `), a leading `\` is disambiguated statefully from
  the continuation marker, repeated rewrite is idempotent, and manual lines
  mimicking the generated grammar or custom lines starting/ending `\` are
  replaced; unmarked pre-backslash hard-split fragments that do not match the
  grammar cannot be distinguished from same-label custom lines and are
  preserved (caveats; see Output header and PDB writing). Original header
  style is preserved on rewrite (single-chain `chains` specs keep
  chain-prefixed `Residues`/`Map` records; plain single-chain headers keep
  unprefixed `Sequence`/`Residues`/`Map`). Valid original `Map` `alias_of=`
  entries and CLI-added alias tokens are retained on rewrite when position,
  PDB name and chirality match; without a valid original alias entry rewrite
  normalizes to the inferred standard token (limitation). Every generated
  `USER` line is at most 80 columns and wraps only between complete residue
  labels/chains (`Residues`/`Sequence`) or entries/fields (`Map`); overlong
  tokens/fields use the backslash continuation convention and multi-chain
  `Residues`/`Map` prefixes percent-encode header-unsafe chain IDs
  (`[A-Za-z0-9_-]` unchanged, others uppercase `%XX`, `%`→`%25`; new headers
  always use the encoded form, and legacy raw single-character printable ASCII
  prefixes are recognized only for rewrite compatibility). Calling the raw
  wrapper with unstructured content is best-effort (see Output header and PDB
  writing). Final coordinates after layout/offset/models must be finite and
  `<= 1000000` (`build_multi_chain` raises `ValueError` naming
  chain/model/residue/atom/coordinate/limit; CLI exits 1 with no output/
  manifest); PDB output additionally validates coordinates against
  `-999.999 .. 9999.999` after 3-decimal formatting, while mmCIF accepts
  finite coordinates `<= 1000000` that fit float32.
- Builds validate all models and chains: `chains` builds validate every chain
  in every model and check inter-chain clashes per model; single-chain builds
  with `--models > 1` validate the built chain (default `A`, or `--chain-id`)
  in every model; a non-`A` single-model `--chain-id` validates that chain.
  `append` validates by default (only the selected model/chain, using the
  inferred sequence, falling back to geometry-only with a stderr note if
  inference fails); `--no-validate` skips validation, and `--fail-on-warnings`
  makes warnings fail without writing. Standalone `validate` modes are as
  documented (`--all-models`, `--all-chains`, inter-chain clashes; JSON
  payload/error-envelope shapes). `manifest.schema.json` allows legacy
  single-chain manifests without `chain_id`/`position_base`; current builds
  always emit them.
- Build/append output and manifest are each written atomically, and both
  temporary files are prepared before either target is replaced (a manifest
  preparation failure leaves no output and keeps existing files). The final
  two `os.replace` calls are not one atomic swap across both paths: if the
  second replacement fails after the first succeeds, the output may already
  be updated while the manifest is not.
- If the built-in residue library data file is missing or corrupt,
  all catalog-backed lookups and listings (`resolve_key`, `geometry_for_key`,
  `pdb_name_for_key`, `chirality_for_key`, `get_residue_spec`,
  `is_library_key`, `is_alias_key`, `equivalent_standard_key`,
  `spec_for_pdb_name`, `product_keys`, `parent_keys`, `method_keys`,
  `list_modified_residues`), delta-mode custom residue loading, and
  library/CCD/PDB-name resolution in `infer_sequence_tokens`,
  `validate_structure`, CLI `validate`, `append --rewrite-header` and
  `append` validation propagate the missing/corrupt library error with
  data-path context instead of masking it as an unknown/unsupported residue
  or a skipped sequence check. CLI `build`, `validate`, `show`,
  `append --rewrite-header` and `append` validation report these as clean
  `error: ...` exit-1 messages with path/read context and no traceback;
  `validate`/`append` write no output (existing output and input stay
  untouched; `validate --json` emits its JSON error envelope on stdout) and
  print no `note: sequence identity check skipped ...`;
  `show` no longer misreports them as unknown keys. Genuine unknown keys with
  a readable library keep unknown-key wording, suggestions and the
  custom-residue hint. Standard/cap structures, complete custom residue files
  and standard-residue validation (which skips standard side-chain checks
  gracefully) still work without the library data; library/CCD residues
  require it.
- The Biopython 1.86 `PDBIO` two-letter element column quirk for Cl/Br remains
  for PDB output/input (see Modified residue library Limitations below);
  mmCIF avoids it.
- Validation is geometric and stereochemical only; it does not use a force
  field, evaluate energies or prove physical stability. Backbone geometry,
  caps/OXT, chirality, non-finite coordinates, standard side-chain atom
  presence (`missing_atom` errors when library data is available), sibling
  bond angles, OXT geometry, intra-residue and intra-/inter-chain heavy-atom
  clashes, standard-residue side-chain bond lengths/angles (against parent
  build trees), spec-residue side-chain bond lengths/angles (from `AtomSpec`),
  parent ring-closure bonds, the graph-detected benzyl `C2-C7` closure, CCD
  provenance heavy bonds and aromatic ring planarity are checked; spec
  dihedral values, within-residue template close contacts and ring closures
  of arbitrary custom/CCD specs (not inferred from an explicit standard parent,
  benzyl chain or CCD provenance) are not checked, and no coordinates are
  modified. The benzyl `C2-C7` closure is detected for both library
  benzylation products and shorthand custom `C2..C7` chains (whether or not
  `C1` is present), with no closure for broken/unrelated chains. Parent
  ring closures require the spec's explicit parent (never inferred from atom
  names), so acyclic custom three-carbon side chains and peptide-like CCD
  chains such as `NLE`/`NVA`/`ORN` validate cleanly; missing/corrupt built-in
  library data needed to resolve a library/CCD PDB name raises
  `FileNotFoundError`/`ValueError` with `DATA_PATH` context instead of
  `unsupported_residue`, while standard/cap structures and complete custom
  definitions still validate. Arbitrary
  rotamer angles are not screened during application; severe nonbonded
  overlaps surface as `intra_residue_clash` warnings, and `strict=True` raises
  only on errors. CCD heavy-atom geometry sanity bounds are coarse (small
  distortions within bounds are accepted; cached CIFs are trusted beyond the
  bounds).
- HETATM/hetero-residue policy is not implemented: water/ligand/non-peptide
  chemistry is unsupported; non-standard residues parsed as HETATM are
  treated as hetero (skipped by validation/sequence inference and rejected as
  append/insertion boundaries), and there is no opt-in HETATM rewrite policy
  for generated caps/modified/custom/CCD records (they are written as ATOM
  records with blank hetero flags).
- Remaining internal debt (documented, not behavior changes): the
  lower-level `PeptideBuilder` still contains historical literal standard-
  residue construction code instead of being fully data-driven from the
  catalog; element tables (heavy-element symbol sets in
  `residue_catalog.py`/`ccd_provider.py` and the backbone element mapping in
  `chemistry.py`) are duplicated rather than shared in `constants.py`;
  ring-closure bond lists overlap between
  `validation.py` (`_RING_CLOSURE_BONDS`) and `chemistry.py`
  (`_STANDARD_RING_CLOSURE_BONDS`); optional dependencies (RDKit 2025.09.3,
  dev/test `jsonschema` 4.x) are intentionally not in `install_requires`.

## Formal JSON Schemas

Formal [JSON Schema](https://json-schema.org/) definitions (draft 2020-12,
`$schema: https://json-schema.org/draft/2020-12/schema`) for the JSON
documents accepted and emitted by the API and `PCcli` live in
[`PeptideConstructor/schemas/`](PeptideConstructor/schemas/), with detailed
per-schema notes in
[`PeptideConstructor/schemas/README.md`](PeptideConstructor/schemas/README.md):

| Schema | Document | Consumed / emitted by |
| --- | --- | --- |
| [`job_spec.schema.json`](PeptideConstructor/schemas/job_spec.schema.json) | `schema_version` 1 build job spec | `PCcli build --spec`, `PeptideConstructor.cli.spec.load_spec` |
| [`custom_residues.schema.json`](PeptideConstructor/schemas/custom_residues.schema.json) | `schema_version` 1 custom residue file | `--residue-file`, `ResidueCatalog.from_files`, `load_custom_residues` |
| [`manifest.schema.json`](PeptideConstructor/schemas/manifest.schema.json) | build manifest (single-chain and multi-chain, `chain_id`/`position_base`, multi-model, stereoisomer/chemistry/validation payloads) | `build --manifest`, `PeptideConstructor.cli.manifest` |
| [`append_manifest.schema.json`](PeptideConstructor/schemas/append_manifest.schema.json) | append/prepend/insert manifest (`schema_version` 1, action, terminus/insert_after, header mode, in-place flag, validation payload or `null`) | `append --manifest` |
| [`rotamers.schema.json`](PeptideConstructor/schemas/rotamers.schema.json) | rotamers file / mapping | `--rotamers`, spec `rotamers`, `load_rotamers_file` |
| [`stereoisomers.schema.json`](PeptideConstructor/schemas/stereoisomers.schema.json) | stereoisomers file / mapping | `--stereoisomers`, spec `stereoisomers`, `load_stereoisomers_file` |

Strict anchored patterns are paired with a
`"not": {"pattern": "[\\n\\r\\u2028\\u2029]"}` newline guard so trailing
newline (`\n`), carriage return (`\r`) and Unicode line separators
(`U+2028`/`U+2029`) are rejected consistently with the strict loaders (Python
`jsonschema` evaluates `pattern` with `re.search`, where `$` can match before
a single trailing newline). Bounded-width fields additionally carry
`maxLength`: `job_spec.schema.json` `chains[*].chain_id` (`maxLength` 1);
`manifest.schema.json` single-chain top-level `chain_id` and
`chain_entry.chain_id` (`maxLength` 1); `append_manifest.schema.json`
top-level `chain_id` (`maxLength` 1). Validation/chemistry payload
`chain_id` annotations (manifest `issue`, `chain_validation_entry`,
`chemistry_report`/`chemistry_payload`, and append-manifest `issue`) are
plain string/nullable annotations without the `maxLength` 1 pattern;
`custom_residues.schema.json` `pdb_name` (`maxLength` 3), `parent`
(`maxLength` 1, including the chirality-conditional `parent` patterns), atom
`name`, `refs` items and `rotamer_dihedrals` atom names (`maxLength` 4);
`chirality` is an exact `L`/`D` enum. Unbounded strict patterns carry the
newline guard only and no `maxLength`: `custom_residues.schema.json`
residue-ID mapping keys and `key` (`custom_id`), `method` and `site`, plus
the rotamers/stereoisomers index-key patterns in `job_spec.schema.json`,
`manifest.schema.json` and the standalone
`rotamers.schema.json`/`stereoisomers.schema.json` `propertyNames`. Fields
whose loaders intentionally accept arbitrary text or strip surrounding
whitespace (`residue_files`, `output`, `manifest`, `residues`, `ccd_cache`,
`layout`, `force_field`) keep their existing patterns. The `schemas/README.md`
section "Anchored patterns and trailing newlines" documents this in detail.

The schemas enforce JSON shape: allowed/required fields, extra-field
rejection, types, patterns/enums, numeric ranges, `residues`/`chains` mutual
exclusion, non-empty residue lists/chains, non-whitespace residue-token
strings, single printable non-whitespace ASCII `chain_id` pattern (`maxLength`
1 plus newline guard; optional top-level `chain_id` in single-chain build
manifests, and `position_base` const `0` in both build-manifest shapes),
top-level vs per-chain field placement, canonical
index keys (plus newline guard), the anchored-field newline guards and
bounded-field `maxLength` values above, preset/explicit secondary-structure pair shapes, custom `rotamer_dihedrals`
four-distinct-atom entries, the custom atom `element` enum (exact 442
case-variant strings of the 117 non-hydrogen element symbols; hydrogen and
hydrogen isotopes rejected), the exact
`pdb_name` exclusion list (20 standard + 2 caps + 384 built-in products = 406
reserved names; `Q5C`/`R5C` valid), and chemistry-option dependencies
(`optimize: true` requires `add_hydrogens: true`; `max_iters` requires
`optimize: true`). Numeric bounds include `job_spec` `spacing` in
`[0, 1000000]`, chain `offset` components in `[-1000000, 1000000]`,
`chemistry.max_iters` in `[1, 1000000]`, manifest normalized `layout`
(`"x"`/`"origin"`) and manifest coordinate/iteration bounds; empty
`chemistry: {}` / `{"add_hydrogens": false}` is schema-valid. Job-spec
`layout` accepts case-insensitive spellings with surrounding whitespace,
while the parser normalizes it to lowercase; `force_field` is matched
case-insensitively with surrounding whitespace. `append_manifest.schema.json`
enforces the exact append-manifest shape (`additionalProperties: false`),
required fields (`schema_version` const 1, `tool_version` non-empty string,
`command` const `"append"`, `action` in `append`/`prepend`/`insert`,
non-empty `input`/`output`, `format` in `pdb`/`mmcif`, `model_id` integer >=
0, single printable ASCII `chain_id`, non-empty `sequence` string list,
non-empty `input_sequence`, `residue_count` integer >= 0, `insert_after`
integer or `null`, `terminus` `"C"`/`"N"`/`null`, boolean `preserve_oxt`,
`header_mode` in `preserve`/`drop`/`rewrite`, boolean `in_place`, `catalog`
object, and `validation` `null` or the strict validation payload
`{ok, errors, warnings, issues}` with open-ended issue codes). These schemas are
documentation and validation aids, not the authoritative runtime validators.
Semantic rules remain enforced by the record loaders/CLI/API:

- strict JSON parsing (duplicate keys and non-finite/overflow numbers
  rejected); JSON Schema draft 2020-12 treats a number such as `1.0` as an
  integer mathematically, whereas the strict loaders require actual JSON
  integer tokens for `schema_version`, `cap`, `models` and
  `chemistry.max_iters`, so schema-valid `1.0` documents can be rejected at
  runtime (the runtime loader is authoritative; duplicate keys, non-finite
  numbers and UTF-8 errors also cannot be expressed in JSON Schema);
- residue token syntax and catalog lookup (the schema enforces non-empty
  `residues`/`chains` lists, non-whitespace token strings and the
  `chain_id` pattern, but not token syntax or chain-ID uniqueness);
- secondary-structure list length equal to the residue count, early
  per-entry validation of presets/two-finite-real pairs with spec path
  (`secondary_structure[i]`, `chains[i]['secondary_structure'][j]`);
  spec error messages carry `spec file '<path>':` context, with
  `chains[i] (chain_id='...')` context for per-chain length mismatches
  detected during build;
- rotamer/stereoisomer index bounds, residue rotamer support and angle
  counts, shared-axis consistency, stereoisomer eligibility and the
  `Geometry.inputRotamers` finite-real checks;
- custom residue ID normalization/uniqueness, `key` equality with normalized
  ID, PDB-name collision with other custom residues, atom-name uniqueness,
  `refs` ancestry/placement-tree rules, `rotamer_dihedrals` ring/ancestry/
  reference rules and duplicate canonical dihedral rejection, provenance
  JSON-safety and duplicate custom files/IDs;
- residue-file existence/collisions, output/manifest/input path collisions,
  `-` path rejection, `--chain-id` validity/conflict with `chains` specs,
  `--validate`/`--no-validate`/`--fail-on-warnings` and in-place safety
  rules, CCD cache/offline/online policy, chemistry backend (RDKit)/force-field
  availability and active chemistry scope, including acceptance of
  standard-equivalent aliases as standard residues;
- final coordinate bound validation after layout/offset/models in
  `build_multi_chain` (all final coordinates finite and `|coord| <= 1000000`,
  raising `ValueError` naming chain/model/residue/atom/coordinate/limit);
- residue library load-integrity propagation from catalog-backed lookups,
  sequence inference, validation and append/rewrite.

`manifest.schema.json` enforces payload shapes but not actual
coordinates/validation results, catalog hashes/counts, CCD cache contents, or
cross-field consistency between requested chemistry options and report values;
validation issue `code` is an open-ended string, so new validation codes need
no schema change. Current single-chain builds always emit `chain_id` and
`position_base: 0`, and multi-chain builds always emit `position_base: 0`;
both properties remain optional in the schema so manifests emitted by earlier
versions remain schema-valid. `append_manifest.schema.json` describes emitted
append manifests; it does not enforce cross-field action/option consistency
(for example `action: "insert"` emitting `terminus: null` and `insert_after`
set, `action: "append"`/`"prepend"` emitting `insert_after: null` and
`terminus` `C`/`N`, `in_place: true` matching `output == input`, header mode
matching the chosen header flag, or `residue_count` matching
`len(sequence)`), path collision/in-place identity checks, input/output format
inference, or actual validation results/catalog contents. `PCcli show --json`
output, `list --json` entries, and `validate --json` payloads/error envelopes
are not JSON Schema targets; their exact payloads are documented under
`show`, `list` and `validate`. The API no-op chemistry report (which may
contain `backend: "rdkit"` with `rdkit_version: null`) is not a manifest
payload; manifests store `"chemistry": null` for no-op requests, while active
reports follow the `chemistry_report` shape.

`jsonschema` (4.x) is an optional development/test dependency, not a runtime
`install_requires` entry; the schema tests in
`tests/test_architecture_round2.py`, `tests/test_schema_arch_round2.py` and
the trailing-newline tests in `tests/test_api_show_schema_round2.py`, plus the
generated build/append manifest checks in `tests/test_cli_ux_build.py`,
`tests/test_cli_ux_append.py` and `tests/test_cli_ux_validate_list.py`, use
`pytest.importorskip("jsonschema")` and skip when it is absent;
`tests/test_schema_arch_round2.py` also checks the bounded `maxLength`
versus guard-only pattern descriptions. Validate
documents in Python with `jsonschema.Draft202012Validator`:

```python
import json
from pathlib import Path

import jsonschema

schema_dir = Path("PeptideConstructor/schemas")
schema = json.loads(
    (schema_dir / "job_spec.schema.json").read_text(encoding="utf-8")
)
jsonschema.Draft202012Validator.check_schema(schema)
validator = jsonschema.Draft202012Validator(schema)
document = json.loads(Path("job.json").read_text(encoding="utf-8"))
errors = sorted(
    validator.iter_errors(document), key=lambda error: list(error.path)
)
if errors:
    raise SystemExit(
        "job.json: {} at {}".format(
            errors[0].message, list(errors[0].path)
        )
    )
```

Packaging: `setup.py` uses
`find_packages(include=["PeptideConstructor", "PeptideConstructor.*"])`, which
includes `PeptideConstructor.cli` as a package, and declares
`package_data={"PeptideConstructor": ["data/*.json", "schemas/*.json", "schemas/*.md"]}`
with `include_package_data=True`; `MANIFEST.in` includes
`PeptideConstructor/data/residue_library.json` and
`recursive-include PeptideConstructor/schemas *.json *.md`. The schema files
`append_manifest.schema.json` (matched by `schemas/*.json`) and
`schemas/README.md` are therefore package data; all schemas use draft
2020-12 and carry repository `$id` URLs. `setup.py` description is
"Create (DL-) peptide PDB/mmCIF files with specified secondary structures".

## Python API

`build_peptide` builds a peptide directly from a one-letter sequence or a
list/tuple of residue keys (standard one-letter codes and/or modified-residue
library keys, plus custom/CCD keys when a `ResidueCatalog` is passed with
`catalog=`) and returns a `Bio.PDB` structure. Signature:
`build_peptide(sequence, secondary_structure="l", cap=0, rotamers=None,
stereoisomers=None, *, catalog=None)`.

```python
from PeptideConstructor import build_peptide

linear = build_peptide("AKlsDe")                  # no cap, adds a terminal OXT
helix = build_peptide("AKlsDe", secondary_structure="a")
capped = build_peptide("AKlsDe", secondary_structure="a", cap=1)

modified = build_peptide(["A", "S:phosphorylation", "K"])
alternate = build_peptide(
    ["A", "P:hydroxylation", "K"], stereoisomers={1: "alternate"}
)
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
  `"s:phosphorylation"` (D); custom keys such as `"custom:MYRES"` and resolved
  CCD keys such as `"ccd:SEP"` are accepted when `catalog=` is supplied (the
  catalog needs a `CCDProvider` for CCD keys). `ACE`/`NME` are controlled by
  `cap` and rejected as sequence items. One-letter inputs and the return
  contract remain supported; see Scientific notes for corrected Lys/Tyr/Trp/
  Leu geometry.
- `secondary_structure` : `"l"` (keep the geometry defaults, default), `"a"` (alpha helix), `"b"` (beta sheet), `"la"` (left-handed helix), `"lb"` (mirror beta sheet), or a list/tuple with one entry per input residue. Each per-residue entry is a preset string (`"l"` keeps the geometry defaults for that residue) or an explicit `(phi, psi_im1)` pair of finite real numbers (booleans and strings are rejected):

  ```python
  mixed = build_peptide(
      "ACDE", secondary_structure=["a", "b", (-60.0, -50.0), "l"]
  )
  ```

  Presets are assigned directly only to the input residues; the `NME` cap's `psi_im1` carries the ψ of the last input residue. Invalid values raise `ValueError` using the legacy API wording (`ss must be one of 'l', 'a', 'b', 'la' or 'lb'`, `secondary_structure must contain one entry per input residue: expected N, got M`, or `secondary_structure[i] must be one of ...`), without the CLI spec/chain prefix (see JSON job spec for CLI error wording).
- `cap` : real integer `0` no capping (adds terminal `OXT`), `1` `ACE` and `NME`, `2` `ACE` only (adds terminal `OXT`), `3` `NME` only; booleans, floats, strings and other values raise `ValueError`.
- `rotamers` : optional mapping from 0-based input-residue index to a list/tuple of finite real side-chain dihedral angles (booleans, strings and non-finite values are rejected), passed to that residue's geometry:

  ```python
  rotated = build_peptide("AV", rotamers={1: [70.0, -170.5]})
  ```

  Every list must contain exactly the number of angles expected for that
  residue; wrong counts raise
  `ValueError("rotamers[i] for residue '...': expected N rotamer angle(s), got M")`
  (there is no legacy short-list fallback in the high-level API; direct
  `Geometry.inputRotamers` keeps its historical "not long enough" print/no-op
  for finite short lists). `Geometry.inputRotamers` validates all supplied
  values, including any extra trailing values, as finite real numbers before
  mutating: booleans, `NaN`, `Inf`, strings and `None` raise
  `<Class>.inputRotamers: <attr> must be a finite number, got ...` atomically
  (invalid extras are also rejected; finite extras are ignored). Direct
  `Geometry.inputRotamers` failures do not carry a residue/index prefix;
  high-level API, library-product, append/insert and CLI/spec paths add
  `residue '<key>' at index <i>: ...` context. Out-of-range mapping indices
  are rejected with the index base spelled out, for example `rotamers index
  5 is out of range for a sequence of length 2 (indices are 0-based input
  residue indices, not 1-based header/PDB residue numbers; valid indices
  0..1)`; an empty sequence reports `no valid residue indices` instead of a
  `0..N-1` range.
  Residues without rotamer support (for example Ala, Gly, Pro, and CCD
  components with 0 inferred dihedrals such as `HYP`/`DAL`) raise
  `ValueError` with `does not support rotamers`.

  **Shared-axis consistency rule.** Parent geometries whose rotamer list
  controls more than one dihedral about the same bond (Val, Thr, Ile, Leu,
  Arg, L and D; counts unchanged: Val 2, Thr 2, Ile/Leu 3, Arg 6) require a
  full angle list to describe one rigid rotation: dihedrals sharing an axis
  must have equal rotation deltas modulo 360° from the geometry defaults
  (tolerance `1e-3°`). Both direct `Geometry.inputRotamers(...)` and the
  high-level API/library-product rotamer paths reject inconsistent lists
  atomically with a clear `ValueError` naming the geometry, attributes,
  defaults, deltas, bond and tolerance; high-level/library/append/insert/CLI/
  spec errors add `residue '<key>' at index <i>: ...`, while direct
  `Geometry.inputRotamers` omits that location prefix. Consistent examples (L geometries;
  D geometries have mirrored defaults and mirrored target angles):
  `Val [70.0, -170.5]` (deltas -107.2°/-107.2°), `Thr [70.0, -50.3]`
  (+10°/+10°), `Leu [70.0, -170.0, -49.9082]` (shared `CB-CG` deltas
  +10.0147°), `Arg [..., 120.0, -60.0]` (shared `NE-CZ` deltas +120°/+120°
  from defaults `0.0`/`180.0`); inconsistent shared-axis lists are rejected
  with a clear `ValueError`. Other residues (for example Ser, Cys, Lys,
  Asp, Asn, Glu, Gln, Met, His, Phe, Tyr, Trp) rotate independent bonds and
  keep their independent angles.

  Standard residues and aliases are supported. Novel library, custom and CCD
  `SpecGeo` residues support two paths:

  1. **Explicit generic `rotamer_dihedrals`** (custom JSON field/`ResidueSpec`
     argument; CCD inferred generic dihedrals): each target absolute dihedral
     is applied sequentially by a proper Rodrigues rotation of the downstream
     `C` subtree, then every `AtomSpec` value is recomputed from rotated
     coordinates. Explicit rotation bonds that belong to a chemical ring
     (placement-tree cycles, parent F/Y/H/W/P ring closures only when the
     spec's explicit `parent` is known, benzyl `C2-C7` closure) are rejected
     because rotating them would open the ring. Parent ring-closure edges are
     never inferred from side-chain atom names when `parent` is
     unspecified/`None`, so acyclic custom three-carbon `CB`/`CG`/`CD` side
     chains on explicit parents G/A/S/K and acyclic CCD chains (`NLE`, `NVA`,
     `ORN`, ...) are accepted; a parent `P`/`p` ring bond is still rejected as
     `chemical ring`. Duplicate canonical dihedrals (including reversed
     tuples) are rejected
     at normalization/load/catalog/apply time with a `duplicate rotamer
     dihedral` message; the implicit benzyl closure is detected for shorthand
     `C2..C7` chains without `C1` and independently of parent, and exocyclic
     bonds such as `C2-C3`/`C1-C2` are accepted.
  2. **Parent-mapped rotamers** when the spec has no explicit
     `rotamer_dihedrals`: changed parent dihedral attributes are grouped by
     rotation bond `(B, C)` using parent geometry deltas, and each bond is
     rotated once by its common delta (backbone-outward) as a rigid subtree
     rotation of the product's default coordinates. All bond lengths, angles,
     sibling angles and chirality are preserved; newly added substituents
     attached to rotated axis atoms move rigidly with their parent; every
     `AtomSpec` value is recomputed and verified. Parent attributes sharing a
     bond must have equal deltas modulo 360° (tolerance `1e-3°`). Parent
     reference atom `D` may be absent from the product: `R`/`r:citrullination`
     now works with 6 rotamers (parent `NH1` is replaced by `O1`, while the
     `CZ` subtree includes retained `NH2` and new `O1`). The CA chirality
     check compares the pre-rotation coordinates with the final rotated
     coordinates (not reconstructed coordinates against themselves).

  Unsupported custom geometries raise a clear `ValueError`. Rotamer angles
  are torsional targets only: rotamer application performs no clash or
  energy screening, so arbitrary angles can produce severe nonbonded
  heavy-atom overlaps. Validation reports these as `intra_residue_clash`
  warnings (never errors by default), and `strict=True` does not raise on
  warnings; inspect warnings, run `PCcli validate --fail-on-warnings`, and/or
  minimize externally. The `catalog` keyword is forwarded for custom/CCD keys.
- `stereoisomers` : optional mapping from 0-based input-residue index
  (uncapped sequence) to `"default"` or `"alternate"` for eligible built-in
  library products (see [Stereoisomers](#stereoisomers)). Strict lowercase
  values, ineligible/standard/alias/custom/CCD selections and explicit
  `"default"` for ineligible residues raise `ValueError` naming the index and
  reason before building; out-of-range indices report the index base, for
  example `stereoisomers index 5 is out of range for a sequence of length 2
  (0-based input residue indices; not 1-based header/PDB residue numbers;
  valid indices 0..1)` (or `no valid residue indices` for an empty sequence).
  Alternate geometry is applied before secondary-structure presets and
  rotamers.
- `catalog` : optional `ResidueCatalog` supplying custom `custom:<ID>` and
  CCD `ccd:<ID>` keys (and resolved/cached CCD PDB names). Keyword-only;
  without it, only standard residues/caps and the built-in library are
  recognized.

Structures can be written with the standard Biopython writer:

```python
import Bio.PDB

out = Bio.PDB.PDBIO()
out.set_structure(capped)
out.save("capped.pdb")
```

`seq2pep(sequence, cap=0, ss="l", stereoisomers=None, *, rotamers=None,
catalog=None)` remains available as a compatibility entry point. It accepts
the same string or list/tuple inputs as `build_peptide`, forwards
`stereoisomers`, keyword-only `rotamers` and `catalog`, and returns the
structure together with the capped residue list:

```python
from PeptideConstructor import seq2pep

structure, capped_sequence = seq2pep("AKlsDe", cap=1, ss="a")
modified, capped_keys = seq2pep(
    ["A", "S:phosphorylation", "K"], cap=1, ss="l",
    rotamers={1: [60.0]},
)
```

`build_multi_chain(chains, *, catalog=None, spacing=10.0, models=1,
layout="x")` builds one structure with multiple chains and/or models:

```python
from PeptideConstructor import build_multi_chain

structure = build_multi_chain(
    [
        {"chain_id": "A", "sequence": "AK", "secondary_structure": "a"},
        {
            "chain_id": "B",
            "sequence": ["A", "K:fluorination", "k"],
            "cap": 1,
            "rotamers": {1: [60.0, 180.0, -60.0, 120.0]},
            "stereoisomers": {1: "alternate"},
            "offset": [0.0, 0.0, 0.0],
        },
    ],
    spacing=5.0,
    models=2,
    layout="x",
)
```

`chains` is a non-empty list of mappings with required `chain_id` (unique
single printable non-whitespace ASCII character) and `sequence` (same types
as `build_peptide`), and optional `secondary_structure`, `cap`, `rotamers`,
`stereoisomers` and `offset` (`[dx, dy, dz]` of three finite reals, each with
absolute value `<= 1000000`, added to every atom after layout). `layout="x"`
(default) lays chains out deterministically along `+x`: chain 0 is unchanged;
each later chain is translated so its minimum x coordinate is
`previous_max_x + spacing` (computed before offsets); `spacing` is a finite
real in `[0, 1000000]` (default 10.0; values outside the range are rejected
with `ValueError` even when layout is `origin`). `layout="origin"` builds
every chain at its own coordinates (spacing ignored); per-chain `offset`
applies after either layout. Layout matching is case-insensitive with
surrounding whitespace stripped and returns normalized lowercase. `models` is
an integer >= 1 (default 1, booleans rejected); each model contains
independent deep copies of all chains, with model IDs `0`..`models-1` and
serial numbers `1`..`models`. After layout, offsets and model construction,
`build_multi_chain` validates every final atom coordinate: each coordinate
must be finite and have absolute value `<= 1000000.0`; violations raise
`ValueError` naming chain/model/residue/atom/coordinate and the limit
(`Final coordinate bound exceeded ...` or `... is not finite ...`; for
example `spacing=1000000` with two chains fails even though the spacing value
itself is in range). It returns the structure without running geometry
validation or producing a validation report; CLI `build` validates every
chain in every model and checks inter-chain clashes.

Structure I/O helpers live in `PeptideConstructor.io` (not re-exported at top
level; `MAX_COORDINATE_MAGNITUDE = 1000000.0` is exported from `io`):
`STRUCTURE_FORMATS = ("pdb", "mmcif")`, `format_from_path(path,
explicit=None)` (explicit format wins; suffix aliases `.pdb`/`.ent` → PDB,
`.cif`/`.mmcif` → mmCIF, unknown suffixes raise `ValueError` with hint),
`structure_format_description(format)`, `parse_structure(path, format=None)`,
`structure_to_text(structure, format, header_lines=None)` (PDB prepends
validated verbatim preamble lines after newline normalization; mmCIF writes
each line as a leading `#PCHEADER ` comment, preserving content/line ending;
PDB rejects coordinates whose 3-decimal rounded value falls outside
`-999.999..9999.999`, mmCIF rejects non-finite/`|coord| > 1000000`/
float32-overflowing values with `ValueError` and no RuntimeWarning leak),
`read_pdb_header_lines(path)` / `read_structure_header_lines(path)` (for PDB,
read lines before the first `ATOM`/`HETATM`/`MODEL`/`TER`/`END`/`CONECT`/
`MASTER` record; for mmCIF, recover only leading `#PCHEADER ` comments before
the first non-comment mmCIF content (`data_`/`_`/`loop_`/`save_`), stripping
the prefix and ignoring body lines; normal mmCIF without metadata or files
starting with coordinate records return `[]`). Header reading uses strict
UTF-8 and raises `ValueError` naming the path on invalid bytes.
`parse_structure` raises a clear `ValueError` for malformed/coordinate-less
PDB/mmCIF files (`no models or atoms were parsed` / `no atoms were parsed`).
Header lines must be single lines without embedded newlines or NUL; all C0
controls except tab, DEL (`U+007F`), all C1 controls (`U+0080`–`U+009F`,
including `U+0085`), and `U+2028`/`U+2029` are rejected, while tab and
non-control Unicode above `U+009F` are preserved. Sequence/cap inference helpers
`infer_sequence_tokens`, `infer_cap_info` and `infer_chain_metadata` map a
reloaded chain back to tokens/caps (using CA chirality and catalog lookup;
never fetching CCD components). These helpers perform no path policy,
validation or manifest handling. Resolving a non-standard PDB name whose
lookup requires the built-in residue library propagates missing/corrupt
library data errors with `DATA_PATH` context instead of masking them as an
unknown residue; standard/cap residues and complete custom definitions remain
usable without the data.

Rotamer helpers live in `PeptideConstructor.rotamers`:
`is_finite_real_number`, `rotamer_count`, `expected_rotamer_count(geo_or_key,
catalog=None)`, `normalize_rotamer_mapping`, `validate_rotamer_mapping(...)`
and `apply_rotamers(...)`.
`rotamer_count` is also exported at top level from `Geometry` and takes a
`Geo`/`SpecGeo`; `expected_rotamer_count` also accepts standard/library/alias
keys and custom/CCD keys with `catalog`, returning the expected accepted
rotamer count: the explicit `rotamer_dihedrals` count when present (CCD
inferred counts are e.g. `SEP` 3, `HYP` 0, `MLY` 5, `NLE` 3, `NVA` 2,
`ORN` 3, `DAB` 2, `ABA` 1, `AIB` 0), otherwise the parent
geometry count for parent-mapped library/custom products (for example
`S:phosphorylation` 1, `R:citrullination` 6, a custom delta-mode residue on
parent `K` 4). This is the same value `PCcli show` reports as `rotamer_count`.
`validate_rotamer_mapping` enforces canonical
indices, finite real numbers and exact expected counts; `apply_rotamers`
applies them to a geometry either by rotating explicit `rotamer_dihedrals`
subtree bonds or (for parent-mapped `SpecGeo` residues) by rigid subtree
rotations grouped by parent rotation bond with equal-delta checking,
recomposition and verification of all `AtomSpec` values, ring-bond
rejection, duplicate canonical dihedral rejection and pre-rotation vs final
CA chirality checking. `apply_rotamers`
does not mutate on failure, and applying the parent default angles restores
the default product spec exactly. `api.expected_rotamer_count` and
`api.validate_rotamer_mapping` are also exposed for convenience.

Lower-level builder functions `initialize_res`, `add_residue`,
`add_residue_from_geo`, `getReferenceResidue` and `add_terminal_OXT` accept
keyword-only `catalog=None`. With a catalog they resolve raw `custom:<ID>`/
`ccd:<ID>` key strings and recognize PDB-reloaded custom/CCD terminal residues
(by catalog PDB-name lookup); without a catalog raw custom/CCD key strings and
reloaded custom terminals raise clear errors pointing to `catalog=`. The
high-level API, `append_residue`/`append_residues`,
`insert_residue`/`insert_residues` and CLI pass the catalog through.
`append_residue(s)` and `insert_residue(s)` also accept `stereoisomers=...`
mappings for their added/inserted residues. Top-level exports include
`build_multi_chain`, `ResidueCatalog`, `insert_residue`, `insert_residues`,
lazy `CCDProvider`/`CCDComponent`, `load_catalog`,
`get_parent_sidechain_atoms`, `rotamer_count`, `AtomSpec`, `ResidueSpec`,
`SpecGeo`, `stereochemistry`/`chemistry` helpers and modules, and lazy
validation helpers/constants (see Package architecture and compatibility);
`default_catalog` and `load_custom_residues` live in
`PeptideConstructor.residue_catalog`.

`PeptideBuilder.__all__` contains 33 public names, including the new public
helper `recompute_o_dependent_sidechain(residue, spec)`, which recomputes
spec side-chain atoms whose bond/angle placement references carbonyl `O`
after `O` is moved (the historical private name
`_recompute_o_dependent_sidechain` is retained as an alias to the same
function). `append.py` uses the public helper at its call sites;
`stereochemistry.apply_stereoisomer` has a single variant-dispatch branch
(the duplicate branch was removed).

### Custom residue catalogs

Custom and CCD residues are supplied through a `ResidueCatalog`: custom
residues are usually loaded from the same JSON format as the CLI
`--residue-file` option (see Custom residue files), and CCD components are
resolved on demand through an optional `CCDProvider` (see CCD residues):

```python
from PeptideConstructor import (
    CCDProvider,
    ResidueCatalog,
    build_peptide,
    validate_structure,
)

provider = CCDProvider(cache_dir="ccd_cache", offline=True)
catalog = ResidueCatalog.from_files(
    ["my_residues.json"], ccd_provider=provider
)
custom = build_peptide(["A", "custom:MYRES", "K"], catalog=catalog)
report = validate_structure(
    custom, sequence=["A", "custom:MYRES", "K"], catalog=catalog
)
```

`catalog=` is accepted by `build_peptide`, `seq2pep`, `validate_structure`,
`append_residue`, `append_residues`, `insert_residue`, `insert_residues`,
`build_multi_chain` and the lower-level builder helpers; without it only
standard residues/caps and the built-in library are recognized.
`ResidueCatalog.default()` (module helper
`residue_catalog.default_catalog()`) returns the cached built-in-only catalog,
and `residue_catalog.load_custom_residues(paths)` is a helper equivalent to
`ResidueCatalog.from_files(paths)`. `from_files` accepts relative or absolute
paths, loads and validates files in order, and deduplicates identical files by
resolved file identity (path spellings, relative paths, symlinks and hard
links), keeping the first spelling for `catalog_info()["custom_files"]`;
genuinely different files defining the same custom ID or PDB name are
rejected. Missing files raise `FileNotFoundError`; unreadable paths
(directories, permission errors) and invalid JSON/schema content raise
`ValueError` with path context.

`ResidueCatalog(ccd_provider=provider)` / `from_files(..., ccd_provider=
provider)` enable lazy `ccd:<ID>` resolution (with `resolve_spec`,
`get_residue_spec`, `geometry_for_key` and `spec_for_pdb_name` also lazily
recognizing cached `<ID>.cif` files and provider-memory resolved components
without network access); `catalog_info()["ccd"]` reports enabled, cache_dir,
offline, cached_count/ids, resolved_count/ids/keys, per-key resolved metadata
and notes. `list_ccd_residues()` and
`list_modified_residues(include_ccd=True, include_unsupported_ccd=...)` expose
cached/resolved CCD metadata without fetching missing entries (see list).
CCD resolution enforces PDB-name collision checks against standard/caps,
custom residues and built-in products. `ResidueCatalog.is_ccd_key(key)`
checks syntactic `ccd:<ID>` validity.

`ResidueCatalog(custom_specs={key: ResidueSpec(...)})` constructs a catalog
from programmatic `ResidueSpec`/`AtomSpec` objects. It enforces the same
schema invariants as JSON files (key, PDB name, parent/chirality, atom names/
refs/elements/geometry ranges, safe `method`/`site`, JSON-safe `provenance`,
no `equivalent_to`, valid `rotamer_dihedrals`) and requires complete,
self-contained atom lists: delta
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
    site="OG",
    atoms=(
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.5),
        AtomSpec("OG", "O", ("N", "CA", "CB"), 1.42, 109.5, 60.0),
    ),
    rotamer_dihedrals=(("N", "CA", "CB", "OG"),),
    provenance={"mode": "user", "notes": "inline"},
)
catalog = ResidueCatalog(custom_specs={"custom:MYRES": spec})
built = build_peptide(["A", "custom:MYRES"], catalog=catalog)
```

If the built-in residue library data file is missing or corrupt,
catalog-backed operations, delta-mode custom loading and library/CCD PDB-name
resolution in `validate_structure`/`infer_sequence_tokens` raise
`FileNotFoundError`/`ValueError` with the data path (and parent context for
delta mode), while standard/cap builds and validation and complete
custom-residue catalogs/files still work (standard side-chain checks skip
gracefully).

Changing `residue_library.DATA_PATH` invalidates and reloads the catalog
caches and metadata consistently: switching to a different valid file updates
products, parent side-chain atoms, counts, `catalog_info()["sha256"]`/
`["sources"]` and `generated_at` together; pointing `DATA_PATH` at a missing
or corrupt file raises the corresponding `FileNotFoundError`/`ValueError`
without mixing stale counts/SHA/parent data from the previous file.

`ResidueCatalog.spec_for_pdb_name(name)` strips surrounding whitespace and
normalizes case (`"myr"`, `"Myr"` and `" MYR "` all match); standard residue
names, `ACE`/`NME` and alias PDB names always return `None`, as do empty,
unknown, non-CCD-ID and uncached CCD names. Custom specs take precedence over
built-in and resolved/cached CCD specs, and built-in specs take precedence
over cached CCD files. When a CCD provider is configured, the method returns
an already-resolved CCD spec or lazily parses/verifies/records a cached
`<ID>.cif` in the provider cache directory; it never triggers a network fetch.
Malformed/unsupported cached CIFs propagate a clear `ValueError`.

### Package architecture and compatibility

- **CLI package and shim.** Command-line code lives in the cohesive
  `PeptideConstructor/cli/` package: `__init__.py` (argument dispatch, `main`
  and exit-code mapping), `parsers.py` (argparse definitions), `parse.py`
  (sequence/token and `--ss` parsing), `spec.py` (strict JSON, job spec,
  rotamers/stereoisomers/chemistry validation), `build.py` (build commands),
  `append.py` (append/prepend/insert), `validate.py`, `catalog.py` (catalog
  loading/token resolution), `list_show.py`, `manifest.py`, `headers.py`
  (USER header construction/wrapping/rewrite), `common.py` (shared CLI
  primitives) and `compat.py` (monkeypatch seams). The historical
  `PeptideConstructor/PCcli.py` is a thin compatibility shim: it re-exports
  `main`, `seq2pep`, `CLIError`, legacy classes/constants and the historical
  private helper names so existing imports,
  `python -m PeptideConstructor.PCcli` and the `PCcli` console script
  (`PeptideConstructor.PCcli:main`) keep working. Important qualification:
  the shim re-exports are for import/attribute compatibility; **only the 41
  names routed through `cli.compat.call_legacy`/`resolve_legacy`** (the live
  monkeypatch seams listed in the `PCcli` module docstring, e.g.
  `_load_catalog`, `_load_spec`, `_command_build`, `build_peptide`,
  `postprocess_structure_with_report`, `validate_structure`, ...) act as live
  monkeypatch hooks that resolve the shim attribute when loaded. Other
  re-exported names are direct imports/rewires and monkeypatching them on the
  shim is not guaranteed to intercept internal `cli` calls. `PCcli.main is
  cli.main` and `PCcli.seq2pep is api.seq2pep`.
- **Shared modules.** `constants.py` holds canonical pure-data tables
  (`STANDARD_CODES`, `STANDARD_LETTERS`, `THREE_TO_ONE`, `ONE_TO_THREE`,
  `CAP_RESIDUES`, `CAP_RESIDUE_SET`, `STANDARD_PDB_NAMES`,
  `BACKBONE_ATOM_NAMES`); `structure_utils.py` provides the shared
  `get_chain(structure, model_id, chain_id)` used by validation and append
  (with `_get_chain` compatibility wrappers); `modifications.py` centralises
  secondary-structure/stereoisomer/rotamer validation and application shared
  by `api.py` and `append.py`. `append.py` no longer imports private helpers
  from `api`; `api.py` keeps private compatibility aliases (`_apply_ss`,
  `_apply_rotamers`, `_apply_stereoisomer`, etc.).
  `PeptideBuilder.recompute_o_dependent_sidechain` is the public helper used
  by append (`_recompute_o_dependent_sidechain` is retained as an alias), and
  `stereochemistry.apply_stereoisomer` uses a single variant-dispatch branch
  (duplicate branch removed). Other modules:
  `PeptideBuilder.py`, `Geometry.py`, `residue_spec.py`, `residue_library.py`,
  `residue_catalog.py`, `rotamers.py`, `ccd_provider.py`, `io.py`,
  `validation.py`, `stereochemistry.py`, `chemistry.py`.
- **Public loaders and exports.** `residue_library.load_catalog()` is the
  public cached catalog-dict loader and delegates to the historical private
  `_load_catalog()` monkeypatch seam; `get_parent_sidechain_atoms(parent_key)`
  returns the immutable parent side-chain `AtomSpec` tuple (accepts any of the
  40 standard one-letter L/D codes; `G` and `g` return `()`, and the 38
  productive parent keys return their build trees). `residue_library.__all__`
  includes both. `validation.__all__` includes `validate_structure_models`,
  `validate_structure_chains`, `check_interchain_clashes`,
  `RING_PLANARITY_TOLERANCE` (`0.1` Å), `PeptideValidationError`,
  `ValidationIssue`, `ValidationReport` and `validate_structure`. Top-level
  `PeptideConstructor` exports the build/append/insert/validation/library/
  stereochemistry/chemistry APIs and submodules (`chemistry`,
  `stereochemistry`, and directly importable `constants`, `structure_utils`,
  `modifications`); `PCcli`, `CCDProvider`, `CCDComponent`, validation names
  and the library metadata constants (`PARENT_KEYS`, `METHOD_KEYS`,
  `PRODUCT_KEYS`, `PARENT_RESIDUES`, `MODIFICATION_METHODS`) are resolved
  lazily so importing the package or CLI does not read
  `residue_library.json`, import RDKit, touch the network or create cache
  directories.
- **Packaging/development.** `setup.py` finds `PeptideConstructor` and
  `PeptideConstructor.*` (including `PeptideConstructor.cli`), includes
  `data/*.json`, `schemas/*.json` and `schemas/*.md` as package data
  (`include_package_data=True`), declares `python_requires=">=3.10"` and
  Python 3.10–3.13 classifiers, and has an entry point
  `PCcli = PeptideConstructor.PCcli:main`. Its description is "Create (DL-)
  peptide PDB/mmCIF files with specified secondary structures". `setup.cfg` sets mypy
  `python_version = 3.10`. `jsonschema` 4.x and RDKit 2025.09.3 are optional
  (dev/test and chemistry respectively) and are not in `install_requires`.

## Modified residue library (39 parents, 20 modification methods, 390 products)

PeptideConstructor includes a built-in, data-driven library of modified
residues in `PeptideConstructor/data/residue_library.json` (schema version 1,
about 0.97 MiB / 1,019,398 bytes; SHA-256
`c694a3d76bb248dd4dc508a1cc855ba71f3f74a880cfa94a90faff57ba9ebf09`),
generated by `scripts/build_residue_library.py`. The catalog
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
novel PDB names and never resolves CCD components.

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

The high-level API (`build_peptide`, `seq2pep`, `build_multi_chain`,
`append_residue`, `append_residues`, `insert_residue`, `insert_residues`,
`validate_structure`) accepts library keys and custom/CCD
`custom:<ID>`/`ccd:<ID>` keys when a `ResidueCatalog` is passed with
`catalog=`. `append_residue(s)` and `insert_residue(s)` accept
`stereoisomers=...` mappings for added/inserted residues. The lower-level
builder (`initialize_res`,
`add_residue`, `add_residue_from_geo`, `getReferenceResidue`,
`add_terminal_OXT`) accepts keyword-only `catalog=None`: with a catalog it
resolves standard/cap/built-in/custom/CCD key strings and recognizes
PDB-reloaded custom/CCD terminal residues; without a catalog raw
`custom:`/`ccd:` key strings and reloaded custom terminals raise clear errors
pointing to `catalog=`. Passing a `SpecGeo`/`Geo` directly
(`catalog.geometry_for_key(...)`) also works.

Top-level exports from `PeptideConstructor` include `ResidueCatalog`,
lazy `CCDProvider`/`CCDComponent`, `build_multi_chain`, `rotamer_count`,
`load_catalog`, `get_parent_sidechain_atoms`, `insert_residue`,
`insert_residues`, stereochemistry/chemistry APIs and lazy validation
helpers/constants,
`geometry_for_key`, `resolve_key`, `PARENT_KEYS`, `METHOD_KEYS`,
`PRODUCT_KEYS`, `PARENT_RESIDUES`, `MODIFICATION_METHODS`, `AtomSpec`,
`ResidueSpec` and `SpecGeo`, plus helpers such as `pdb_name_for_key`,
`chirality_for_key`, `is_standard_key`, `is_library_key`, `is_alias_key`,
`expected_atom_names`, `expected_sidechain_atom_names` and
`spec_for_pdb_name`. Module-level helpers live in
`PeptideConstructor.residue_catalog` (`default_catalog`,
`load_custom_residues`), `PeptideConstructor.io`, `PeptideConstructor.rotamers`
and `PeptideConstructor.ccd_provider`. Catalog constants are loaded lazily on
first access, so importing the package does not require the JSON file to
exist. `residue_library.load_catalog()` returns the cached catalog dict and
`get_parent_sidechain_atoms(parent_key)` exposes the parent side-chain
`AtomSpec` trees (see Package architecture and compatibility).

From the command line, `PCcli` accepts library keys and custom/CCD residues
(`custom:<ID>` with `--residue-file`; `ccd:<ID>` with
`--ccd-cache`/`--ccd-offline` or online fetch) through its unified `-s` token
syntax and subcommands; see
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
| **Total** | **20 methods, 39 parents (38 productive; glycine `G` has no products)** | **390** |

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
  (`CIR`, citrulline), and C oxidation (`CSO`, S-hydroxycysteine). For
  citrullination, the live CIR connectivity `CA-C3-C4-C5-N6-C7(=O7)-N8` maps
  to parent Arg as `C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2`.
  `CZ-O1` comes from the CCD CIR ideal coordinates with O7 geometry derived
  from the bonded `C5-N6-C7-O7` reference (= parent `CD-NE-CZ-O1`; 1.215 Å,
  119.988°, 0.009°), not the nonbonded `C4-N6` improper; parent `NH1` is
  omitted/replaced by `O1`. The parent Arg `NH2` is retained (it is
  geometrically equivalent and trans-oriented to CCD CIR N8; the rounded CIR
  N8 constants 1.347 Å/119.959°/-179.990° differ slightly from the retained
  parent NH2 constants 1.33 Å/119.63°/-180.0°). The D counterparts are mirror
  constructions of the L atom lists (dihedrals negated, so `R:citrullination`
  O1 dihedral is `0.009°` and `r:citrullination` is `-0.009°`). The 16
  `ccd_reference` product records remain 16; apart from this round-2 CIR
  provenance/O1-reference correction, their extracted constants are unchanged
  by the later parent/template refinements (in particular the Y/y sulfation
  `CZ···O2` 2.6237 Å and K/k acetylation `CE···O1` 2.6974 Å contacts are
  inherent extracted TYS/ALY geometry).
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
  templates and are not claimed as individually CCD-extracted. Product/method
  provenance notes also record the localized D/E product carboxyl geometry
  and the round 1/round 2 contact/angle/dihedral refinements described under
  Geometry caveats.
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
`NE1-CE2` 1.382 Å and a regular 1.39 Å/120° benzene ring; Leu uses the CCD
LEU ideal internal geometry `CA-CB-CG` 109.5°, `CB-CG-CD1` 109.5°,
`CB-CG-CD2` 109.5008°, `CA-CB-CG-CD1` 179.9853°, `CA-CB-CG-CD2` -59.9229°
(D mirrored: `-179.9853°`/`+59.9229°`), giving `CD1-CG-CD2` 109.5169° and
`N···CD2` 1-5 contact 3.4994 Å (relieving the earlier short parent contact). The catalog was
regenerated, so standard K/Y/W/L builds and all products embedding those
parent atoms reflect the corrected geometry, including the relieved Leu
`N···CD2` contact.

**Scientific boundary.** The library is not a database of experimentally
observed or experimentally validated modifications. Of the 384 novel
products, 16 are marked `ccd_reference` and 368 `template` (including the
named CCD-adapted sulfate/phosphate/acetyl/Met-oxidation templates described
above); the remaining template parameters are explicit standard covalent
geometry templates. They are synthetic model combinations, and even the
CCD-derived entries borrow ideal internal coordinates only. All entries
contain heavy atoms only: no hydrogens, formal charges, protonation states or
bond orders are represented. Structures are neither energy-minimized nor
parameterized against a force field. Product counts (39 parents, 20 methods,
390 products = 384 novel + 6 aliases), aliases and PDB names (`Q00`..`Q5B`,
`R00`..`R5B`, standard names for aliases) are unchanged by the refinements.
Validation is geometric only and checks standard- and spec-residue side-chain
bond lengths/angles and sibling bond angles, standard side-chain atom
presence, OXT geometry, intra-residue clashes, parent ring closure/aromatic
planarity, the graph-detected benzyl closure and CCD provenance heavy bonds;
it does not check spec dihedrals or template close contacts (see Scientific
validation).

Geometry caveats:

- C-H substitution at aliphatic `CH2` sites chooses one of the two
  symmetry-related tetrahedral directions deterministically, producing one
  epimer per product; no biological stereospecificity is implied. By default
  the more negative dihedral candidate (in the L template) is chosen, except
  for the Asp/Asn/Glu `CB` products (`D`/`N`/`E` and their D counterparts,
  five C-H methods, 30 products) where the alternate (more positive in the L
  template) tetrahedral epimer is chosen to reduce the worst short
  parent-substituent contact: the default epimer's closest parent contact is
  `OD2` in Asp, `ND2` in Asn and `OE1` in Glu (provenance notes record this
  rationale). The minimum new-atom contact among these 30 products is
  2.735 Å (`D:fluorination`). For proline `CG` hydroxylation, an audit
  cross-check against the CCD `HYP` (4-hydroxyproline) geometry found that the
  selected epimer matches natural 4R-hydroxyproline geometry; the product is
  still marked `template` and is not energy-minimized. (Opt-in alternate
  stereoisomer variants for eligible products are documented under
  [Stereoisomers](#stereoisomers).)
- S-alkylated Met products (`M:methylation`, `M:ethylation` and their D
  counterparts) are sulfonium species with refined `SD` angles
  `100.61`/`104.00`/`106.36°` (`CG-SD-CE` 100.61°, `CG-SD-C1` 104.00°,
  `CE-SD-C1` 106.36°); sulfur stereochemistry is unspecified and the positive
  charge is not represented in the heavy-atom model. The sulfur
  stereochemistry of the Met sulfoxide product (`M:oxidation`/`m:oxidation`)
  is also unspecified.
- O-linked products on Asp/Glu (`D`/`E` at `OD2`/`OE2` in methylation,
  ethylation, phosphorylation and sulfation, L+D; 16 products) use a
  localized product carboxyl geometry: carbonyl C-O 1.23 Å (angle ~125°) and
  ester/anhydride C-O 1.35 Å (angle ~112°), planar carboxyl; the unmodified
  standard D/E parent geometry stays symmetric at 1.25 Å. D/E sulfation puts
  the anchor S dihedrals at ±90° (O2···OD1/OE1 = 2.994 Å).
- Template products use rigid placements and are not energy-minimized. The
  retained first-pass refinements rotated the malonyl terminal carboxyl
  (O2/O3 dihedrals relative to C1-C2-C3 = 90°/-90°, giving O1···O2/O3 = 3.263
  Å; no malonyl nonbonded contact < 2.5 Å), twisted the Tyr nitration nitro
  group 45° from the ring plane (locally planar nitro: C-N 1.47 Å, N-O 1.22 Å,
  O-N-O 124°, C-N-O 118°), and set the Lys template-acyl anchor angle
  `CE-NZ-C1` to 120° (formylation/carbamoylation/malonylation; K acetylation
  is `ccd_reference` from `ALY`). Second-pass refinements:
  - Ser/Thr O-acyl products (formylation, acetylation, carbamoylation,
    malonylation; 16 L/D products) use the ester-like anchor angle
    `CB-OG-C1`/`CB-OG1-C1` 118° with planar s-trans acyl geometry (O1 at 180°,
    opposite substituent at 0°), giving `CB···O1` 3.495 Å (Ser)/3.507 Å (Thr)
    and Thr `CG2···O1` 4.006 Å.
  - His ND1 and Trp NE1 N-acyl products (same four methods) twist the acyl
    group 90° about `N-C1` (O1 at ±90°, opposite substituent at ∓90°, mirrored
    for D), keeping the local acyl group planar; formyl/acetyl/carbamoyl
    N-acyl-group minima are 2.981 Å (His) and 3.098 Å (Trp), while the
    malonyl products also contain the inherent malonyl `O1···C3` 1-4 contact
    at ~2.722 Å.
  - Tyr OH acyl and malonyl products use `CZ-OH-C1` 121° and anchor torsion
    `CE1-CZ-OH-C1` 90° (O1/opposite substituent 180°/0°); `CZ···N1` is 2.716 Å
    in Tyr carbamoylation.
  - Asn/Gln imide acyl products use `CG-ND2-C1`/`CD-NE2-C1` 130° and O1/
    opposite substituent 180°/0° (minimum new-atom contact 2.711 Å in
    carbamoylation); Arg N-acylguanidine formyl/acetyl/carbamoyl products use
    `CZ-NH1-C1` 132° and 180°/0° (minimum new-atom contact 2.720 Å in
    carbamoylation).
  - Arg sulfation keeps the TYS-derived relative O/S geometry and rotates the
    sulfate +105° about the `NH1-S1` bond; `NH2···O2` is 2.972 Å and the
    inherent 1-4 `NH2···S1` contact is 2.828 Å.
  - Carboxymethylation rotates the terminal carboxyl about `C1-C2` so O1/O2
    dihedrals relative to `anchor-C1-C2` are 90°/-90° (mirrored for D),
    keeping the carboxyl planar; `anchor···O1` is ≥ 3.181 Å and the minimum
    new-atom contact is 2.727 Å (Arg carboxymethylation).
  - Across all 390 products the global minimum nonbonded heavy-atom distance
    is 2.6237 Å, the `Y:sulfation`/`y:sulfation` `CZ···O2` 1-4 contact
    (unchanged `ccd_reference` TYS geometry). Template added/refined atoms
    are ≥ 2.6801 Å and no added/refined atom is < 2.6 Å. Exactly 16 nonbonded
    contacts are below 2.7 Å: 12 template contacts — 8 D/E methyl/ethyl
    `OD1`/`OE1···C1` inherent 1-4 ester contacts (2.6801 Å) and 4 S/T
    carbamoylation `CB···N1` inherent 1-4 contacts (2.6821 Å Ser / 2.6886 Å
    Thr) — plus 4 `ccd_reference` contacts — 2 Y/y sulfation `CZ···O2`
    (2.6237 Å) and 2 K/k acetylation `CE···O1` (2.6974 Å). No nonbonded
    heavy-atom contact is below 2.5 Å. The Leu parent `N···CD2` contact is
    relieved to 3.4994 Å, so no Leu product appears in the < 2.7 Å list; the
    minimum contact among the 10 L/l C-H Leu products is 2.8356 Å
    (`L:fluorination` `N···F1`).
- Inherited model representations remain: the saturated proline ring stays
  puckered, and resonance delocalization (for example Arg guanidinium,
  Asp/Glu carboxylate) is represented by one localized heavy-atom geometry
  without bond orders or charges.

### Limitations

- `PCcli` accepts library, custom and CCD keys through its unified
  `-s/--sequence` syntax and subcommands (see
  [Command line interface (PCcli)](#command-line-interface-pccli)), while
  `make_structure` and `make_extended_structure` remain standard one-letter
  only and do not accept library keys. Use the high-level API or the
  lower-level builder (`initialize_res`/`add_residue`/`SpecGeo`) for modified
  residues.
- `append_residue` and `append_residues` accept library keys and custom/CCD
  keys when `catalog` is supplied, at either terminus (`terminus="C"` default
  or `"N"`), and accept `stereoisomers=...` mappings; the terminal residue
  being extended must be one of the 20
  standard amino acids: a chain ending (or starting, for N) in a library,
  custom or CCD residue cannot be extended further. Internal insertion is
  supported through `insert_residue`/`insert_residues` (strictly internal
  rigid-suffix relocation; both boundary residues must be standard amino
  acids) and CLI `append --insert-after`; see
  [Extending an existing structure](#extending-an-existing-structure).
- Rotamers are supported for standard residues, aliases, and novel
  library/custom/CCD `SpecGeo` residues. Standard residues/aliases use
  `Geometry.inputRotamers`, which enforces shared-axis consistency (equal
  deltas modulo 360°, tolerance `1e-3°`) for Val/Thr/Ile/Leu/Arg L/D and
  validates all supplied values as finite real numbers atomically (finite
  short lists keep the legacy print/no-op, finite extras are ignored).
  High-level/library/append/insert/CLI/spec shared-axis errors carry
  `residue '<key>' at index <i>: ...` context; direct `Geometry.inputRotamers`
  omits the location prefix. Novel
  library and custom residues without explicit `rotamer_dihedrals` use
  parent-mapped rigid subtree rotations grouped by rotation bond (all
  lengths/angles/chirality preserved, newly added substituents move rigidly,
  same-bond deltas must agree; `R`/`r:citrullination` works with 6 rotamers).
  Custom/CCD explicit `rotamer_dihedrals` use the generic subtree-rotation
  path; rotation bonds in a chemical ring (parent ring closures for the
  explicit parent only, benzyl `C2-C7`) are rejected, duplicate canonical
  explicit dihedrals are rejected with `duplicate rotamer dihedral`, and
  shorthand custom `C2..C7` chains without `C1` receive the same benzyl
  closure consistently and independently of parent (exocyclic bonds accepted;
  broken/unrelated chains get no closure). Parent ring closures are never
  inferred from atom names when `parent` is unspecified/`None`, so acyclic
  custom three-carbon `CB`/`CG`/`CD` side chains with explicit parents
  G/A/S/K and live peptide-like CCD chains (`NLE`, `NVA`, `ORN`, ...) are
  accepted; explicit parent `P`/`p` ring bonds are still rejected. 0 counts
  such as `HYP`/`DAL`/`AIB` reject rotamers;
  unsupported geometries raise `ValueError`. Lists must have the exact
  expected count (no legacy short-list fallback in the high-level API), and
  dihedral rotamer values are not checked by validation. Rotamer angles are
  torsional targets only and are not screened for clashes or energy:
  arbitrary angles can create severe nonbonded heavy-atom overlaps (an
  independent round-2 audit of random trials found ~5.7% with `< 1.8 Å`
  contacts, minimum ~0.42 Å; ~28% for generic CCD components). Validation
  reports overlaps only as `intra_residue_clash` warnings, and `strict=True`
  does not raise on warnings; inspect warnings, use
  `PCcli validate --fail-on-warnings`, and/or minimize externally.
- Lower-level `initialize_res`/`add_residue`/`add_residue_from_geo`/
  `getReferenceResidue`/`add_terminal_OXT` accept keyword-only `catalog=None`:
  with a catalog they resolve raw `custom:<ID>`/`ccd:<ID>` key strings and
  recognize PDB-reloaded custom/CCD terminal residues; without a catalog those
  operations raise clear errors pointing to `catalog=`.
- `validate_structure` validates standard-residue side-chain atom presence
  and bond lengths/angles against the parent build trees (so corrected
  Lys/Tyr/Trp/Leu side chains are checked when the library data is present),
  spec-residue (novel library, custom, CCD) side-chain atom presence and bond
  lengths/angles from each `AtomSpec` (`atom–refs[2]` length and
  `refs[1]–refs[2]–atom` angle), sibling bond angles against reference
  geometry, terminal `C-OXT` length/angle geometry, intra-residue nonbonded
  clashes below `clash_cutoff` (default 1.8 Å; direct bonds excluded), parent
  ring-closure bonds/aromatic ring planarity for F/Y/H/W/P (spec parent
  closures apply only when the explicit `parent` is known), the benzyl
  `C2-C7` closure (graph-detected for library and shorthand custom `C2..C7`
  chains whether or not `C1` is present, with no closure for broken or
  unrelated chains) and CCD provenance heavy bonds; spec
  dihedrals, within-residue template close contacts and arbitrary ring
  closures of custom/CCD specs not inferred from an explicit parent/benzyl/CCD graph
  are not validated. Acyclic custom three-carbon side chains and peptide-like
  CCD chains such as `NLE`/`NVA`/`ORN` therefore validate cleanly. Missing or
  corrupt built-in library data needed to resolve a library/CCD PDB name
  raises `FileNotFoundError`/`ValueError` with `DATA_PATH` context instead of
  reporting `unsupported_residue`, while standard/cap structures and complete
  custom definitions still validate (standard side-chain checks skip
  gracefully). Arbitrary rotamer angles can produce severe
  `intra_residue_clash` warnings that do not fail validation by default;
  `strict=True` raises only on errors. CCD heavy-atom ideal-geometry sanity
  bounds are coarse (small distortions within bounds are accepted; cached
  CIFs are trusted beyond the bounds).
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
  This is a Biopython PDBIO formatting limitation, not a library-data issue;
  mmCIF I/O avoids it.
- The catalog file `PeptideConstructor/data/residue_library.json` must be
  included in installed distributions; `setup.py` declares package data
  `package_data={"PeptideConstructor": ["data/*.json", "schemas/*.json",
  "schemas/*.md"]}` with `include_package_data=True` and `MANIFEST.in`
  includes it (and `recursive-include PeptideConstructor/schemas *.json
  *.md`). Without the file, all catalog-backed lookups and listings
  (`resolve_key`, `geometry_for_key`, `pdb_name_for_key`, `chirality_for_key`,
  `get_residue_spec`, `is_library_key`, `is_alias_key`,
  `equivalent_standard_key`, `spec_for_pdb_name`, `product_keys`,
  `parent_keys`, `method_keys`, `list_modified_residues`) propagate the
  library data error (FileNotFoundError/`ValueError` with the data path),
  while standard one-letter paths continue to work; corrupt/invalid files
  likewise raise `ValueError` with path context. Genuine unknown keys with a
  readable library still report unknown-key wording, suggestions and the
  custom-residue hint. Delta-mode custom residue loading also fails with the
  data path and parent context in either case, while complete custom residue
  files and standard builds still work; standard-residue validation skips
  side-chain checks gracefully when the library data is unavailable.
  Library/CCD/PDB-name resolution in `infer_sequence_tokens`,
  `validate_structure`, CLI `validate`, `append --rewrite-header` and
  `append` validation propagates the same missing/corrupt data error instead
  of masking it as an unknown/unsupported residue or skipping sequence
  identity checking; CLI commands exit 1 with a concise `error:` message
  with `DATA_PATH` context and no traceback (or, for `validate --json`, the
  JSON error envelope on stdout), write no output (existing output and input
  stay untouched), and print no
  `sequence identity check skipped` note.
  `residue_library.load_catalog()` raises the same
  `FileNotFoundError`/`ValueError`, and CLI `build`/`validate`/`show` (as
  well as append) report these errors as clean `error: ...` exit-1 messages
  with path/read context (no traceback; `show` propagates the library data
  error instead of reporting an unknown key).

## Extending an existing structure

Residues can be added at the C terminus (default) or N terminus
`terminus="N"`) of an existing chain with `append_residues`/`append_residue`,
or strictly inside a chain with `insert_residues`/`insert_residue`. All four
functions modify the structure in place and return the same `Structure`:

```python
from PeptideConstructor import (
    append_residue,
    append_residues,
    insert_residue,
    insert_residues,
    validate_structure,
)
from PeptideConstructor.io import parse_structure, structure_to_text

structure = parse_structure("input.pdb")
append_residues(structure, "AG", chain_id="A", secondary_structure="l")
append_residue(structure, "S:phosphorylation", chain_id="A")
append_residues(structure, "G", terminus="N")
insert_residues(structure, ["S:phosphorylation", "G"], 2, chain_id="A")
# stereoisomers={0: "alternate"} selects an eligible inserted/added product;
# rotamers={0: [...]} applies rotamers; model_id selects a model (default 0).

report = validate_structure(structure)
print(report.ok, report.summary())

text = structure_to_text(structure, "pdb")  # or "mmcif"
```

The same operations are available from the command line as `PCcli append`
(C-/N-terminal extension and `--insert-after RESNUM`, PDB/mmCIF I/O, CLI
rotamers/stereoisomers, `--model`/`--model-index`, validation on by default
with `--no-validate`/`--fail-on-warnings`, `--input-format`, `--manifest`,
`--in-place`, `--dry-run`, auto chain selection, CCD flags and header
preservation/rewriting; see [Command line interface (PCcli)](#command-line-interface-pccli)).

`validate_structure` checks the whole chain, so the report may also contain
pre-existing deviations from the input structure itself (for example
non-ideal bond lengths or missing atoms in the original PDB), which are not
necessarily caused by the extension/insertion. Prefer comparing the new
terminus/inserted region or the whole-chain result against the expected
structure.

Arguments mirror the builder: `chain_id`/`model_id` select the chain/model to
modify, `terminus` is `"C"` (default) or `"N"` (case/whitespace normalized),
`sequence` accepts a one-letter string or a list/tuple of standard
one-letter and/or library residue keys (custom/CCD keys with `catalog=`),
`secondary_structure` accepts presets or finite `(phi, psi_im1)` pairs (one
entry per added/inserted residue; for `insert_residues`, `None`/`"l"` keeps
defaults), `rotamers` maps 0-based indices in the added/inserted sequence to
finite rotamer angles with exact expected counts, `stereoisomers` maps the
same indices to `"default"`/`"alternate"` (applied before secondary structure
and rotamers), and `catalog` supplies custom/CCD residues. Library aliases
resolve to their equivalent standard residue; standard residues, aliases and
library/custom/CCD `SpecGeo` residues support rotamers (standard/alias
shared-axis consistency rules; parent-mapped rigid subtree rotations for
library/custom residues without explicit dihedrals; generic explicit
`rotamer_dihedrals` with ring-bond rejection for custom/CCD specs); 0-count
residues raise `ValueError`.
`append_residue` additionally accepts `phi`, `psi_im1` and `omega` overrides
when the residue is given as a string, and `preserve_oxt` controls the
C-terminal `OXT` (default `True`; ignored for N-terminal prepends).
`insert_residue` accepts either a mapping `{0: angles}` or a direct
list/tuple of finite angles for its single residue. The Python API operates
on in-memory `Structure` objects and never reads/writes file headers; PDB/
mmCIF header preservation/rewriting is a `PCcli append` file-output step.

Rules and limitations:

- **Boundary restrictions.** For terminal extension the existing terminal
  residue at the extended end must be one of the 20 standard amino acids and
  contain `N`, `CA`, `C`, `O`; `ACE`/`NME` caps, hetero residues, incomplete
  residues, and novel library/custom/CCD residues raise `ValueError` before
  mutation (C extension checks the last residue; N extension the first);
  standard-equivalent aliases resolve to standard residue names/geometry and
  are accepted as standard residues.
  Library/custom/CCD keys can be added to a standard terminus, but a chain
  ending (or starting, for N) in a modified residue cannot be extended
  further. For internal insertion, `position` is a 0-based index equal to the
  number of existing residues before the inserted block and must satisfy
  `1 <= position < len(chain)` (position 0 is rejected: use N prepend;
  `position >= len(chain)` is rejected: use C append; booleans/non-integers
  are rejected). Both the prefix residue at `position - 1` and the suffix
  residue at `position` must be non-hetero, non-cap standard amino acids with
  `N`/`CA`/`C`/`O` and non-degenerate backbone geometry; caps, hetero,
  incomplete, novel library, custom and CCD boundary residues raise
  `ValueError` before mutation. Inserted residues may be standard, library,
  alias, custom or CCD keys (with catalog for custom/CCD), but `ACE`/`NME`
  caps are rejected inside a chain.
- **Numbering and insertion codes.** C-terminal additions are numbered
  consecutively from old last residue number + 1; N-terminal additions are
  numbered `old_first-n`..`old_first-1` (zero/negative numbers allowed), all
  with empty insertion codes. Existing residue numbers/insertion codes are
  never changed; a number collision raises `ValueError`. Insertion is
  deterministic and collision-free: if the prefix and suffix boundary residue
  numbers leave an integer gap large enough for all inserted residues, the
  smallest unused integer numbers in that gap are assigned with blank
  insertion codes; otherwise single-character insertion codes at the prefix
  boundary residue number are assigned in ascending order after the prefix
  insertion code (and before the suffix insertion code when both boundaries
  share the same number), using `A-Z` then `a-z`. If neither enough integer
  gap nor enough unused insertion codes exist, `ValueError` is raised before
  any change. Prefix, inserted and suffix residues keep that order and
  PDB/mmCIF round-trips preserve assigned IDs and order.
- C extension re-places the old terminal carbonyl `O` to keep the new peptide
  bond planar. If the old C terminus carries an `OXT`, it is removed (now
  internal) and, when `preserve_oxt=True`, a new `OXT` is placed on the new C
  terminus; with `preserve_oxt=False` the new terminus gets no `OXT`; if the
  old terminus had no `OXT`, none is added. N extension places the new prefix
  backwards from the fixed existing first residue's `N`/`CA`/`C` using
  standard peptide-bond constants and the existing first residue's matching
  L or D geometry defaults (inferred from declared spec chirality or the CA
  signed volume `N-CA-C-CB`; Gly/missing-CB/degenerate-volume first residues
  fall back to L defaults, including D-glycine, which is indistinguishable
  from L-glycine by coordinates; preserving trans peptide geometry); all existing atoms,
  residue IDs/insertion codes and any C-terminal `OXT` stay untouched, and
  `preserve_oxt` is ignored. The match to a forward build is geometric
  (existing coordinates, including terminal `O`/`OXT`, are not moved; each
  prepended residue keeps its own carbonyl `O` angle default, so `CA-C-O` can
  differ from a forward build by the small per-residue default spread while
  other backbone metrics agree). Multiple N-prepends preserve sequence order.
- **Internal insertion (rigid-suffix policy).** Insertion is the opt-in
  rigid-suffix relocation operation (the only insertion mode). Inserted
  residues are built sequentially onto the fixed prefix using normal
  C-terminal builder geometry; the last inserted residue's carbonyl `O` is
  then repositioned anti to the suffix `N` (and any spec side-chain atoms
  whose bond/angle references moved `O` are recomputed). The prefix before
  `position` keeps every atom coordinate, residue ID and insertion code,
  except that the prefix terminal residue's carbonyl `O` is repositioned
  exactly as by normal C-terminal extension so the first new peptide bond is
  planar. Every suffix residue from `position` to the end is moved as one
  proper rigid body (proper rotation plus translation) derived from the
  suffix first residue's `N`/`CA`/`C` and the new terminal residue's
  `N`/`CA`/`C`, so the new peptide bond has the suffix residue's standard
  length/angles, a trans omega near 180° and a planar peptide group; the
  remaining torsional degrees of freedom preserve the original backbone
  torsions adjacent to the replaced bond (new
  `N_new-CA_new-C_new-N_suffix` dihedral equals original prefix ψ
  `N_prefix-CA_prefix-C_prefix-N_suffix`; new
  `C_new-N_suffix-CA_suffix-C_suffix` dihedral equals original suffix φ
  `C_prefix-N_suffix-CA_suffix-C_suffix`). Every suffix internal distance,
  angle, dihedral, rotamer, atom name/element, residue ID/insertion code,
  `OXT` and altloc child is preserved; newly inserted residues have blank
  altloc and are not disordered. Only the requested model/chain is modified;
  other models/chains are unchanged. All validation, numbering, geometry
  construction and rigid-transform derivation happen before mutation, so
  failures are atomic and the input structure is unchanged; the header is not
  modified by the API.
- No energy minimization, geometry optimization or missing-atom repair is
  performed. `NME` is not added automatically: use
  `append_residue(structure, "NME")`, and pass `preserve_oxt=False` (or
  remove the `OXT` first) when the old terminus has an `OXT`, because an
  `OXT` cannot be preserved on an `NME` cap (`NME` cannot be prepended at the
  N terminus).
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

- **D amino acids.** Lowercase letters (for example `a`) select D-amino-acid geometry: the chirality is encoded in the generated coordinates, not in the residue names. For standard residues, PDB files therefore still use the standard three-letter residue names (for example `ALA`) for both L and D residues. `PCcli` preserves the original input tokens and case in PDB header records (legacy `USER  Sequence` for standard-only single-chain/single-model input, `USER  Residues`/`USER  Map` for extended input, chain-prefixed `Residues`/`Map` (`X=`/`X:`) for `chains`-based specs including single-chain builds, and `USER  Residues`/`USER  Map`/`USER  Models` for multi-chain/multi-model PDB output; mmCIF stores header lines as `#PCHEADER ` comments rather than `USER` records; see [Command line interface (PCcli)](#command-line-interface-pccli)), so D residues remain identifiable. For library products, lowercase parent keys (for example `s:phosphorylation`) select the D product: novel D products use the catalog `R00`..`R5B` PDB names (novel L products use `Q00`..`Q5B`), and aliases use the standard PDB names with chirality encoded in the coordinates. CCD components also use the component ID as PDB name with chirality inferred from the CCD `CA` geometry (`parent` `A` for L, `a` for D).
- **Modified-residue library and provenance.** The built-in library is a data-driven geometry catalog (`PeptideConstructor/data/residue_library.json`), generated by `scripts/build_residue_library.py` and checked into the repository (1,019,398 bytes; SHA-256 `c694a3d76bb248dd4dc508a1cc855ba71f3f74a880cfa94a90faff57ba9ebf09`). It contains 384 novel modified residues and 6 aliases to standard residues; of the 384 novel products, 16 are marked `ccd_reference` (internal geometry from wwPDB CCD ideal coordinates; 8 L + 8 D) and 368 are marked `template`. Some template entries reuse named CCD-adapted constants: TYS-derived sulfate geometry for all 16 sulfation products (14 `template` + 2 `ccd_reference`), `MHO` S=O length/angle with an adapted dihedral for Met oxidation, a standard phosphate template adapted from `SEP`/`TPO`/`PTR` P-O geometry for the 10 template phosphorylation products, and a standard acetyl template adapted from `ALY` carbonyl geometry for the 18 non-K acetylation products; the remaining template parameters are explicit standard covalent geometry templates (see Provenance and scientific boundary above and the JSON `sources.ccd_reference_usage`). The library is a model-construction resource, not a record of experimentally observed or validated modifications. All library entries are heavy-atom-only (no hydrogens, formal charges, protonation states or bond orders), are not energy-minimized, and are not parameterized against a force field. Caveats include single-epimer C-H substitution at aliphatic `CH2` sites (no biological stereospecificity implied; by default the more negative dihedral candidate is chosen, while Asp/Asn/Glu `CB` products use the opposite/alternate epimer chosen to reduce the worst short parent-substituent contact—the default epimer's closest parent contact is OD2 in Asp, ND2 in Asn and OE1 in Glu—and the minimum new-atom contact among those 30 products is 2.735 Å in `D:fluorination`), Pro `CG` hydroxylation (an audit cross-check against CCD `HYP` found the selected epimer matches natural 4R-hydroxyproline geometry, but it remains a `template` product and is not minimized), unspecified sulfur stereochemistry for Met sulfoxide and S-alkylated Met sulfonium products (whose positive charge is not represented; their `SD` angle set is `100.61`/`104.00`/`106.36°`, including `CE-SD-C1` 106.36°), localized D/E O-linked product carboxyl geometry (C=O 1.23 Å, ester/anhydride C-O 1.35 Å; unmodified standard D/E parent remains symmetric 1.25 Å), and rigid template placements with no minimization: retained first-pass refinements include malonyl terminal carboxyl rotation (O1···O2/O3 = 3.263 Å; no malonyl nonbonded contact < 2.5 Å), 45°-twisted locally planar Tyr nitration nitro, and 120° Lys `CE-NZ-C1` template-acyl anchor angle; second-pass refinements include 118° s-trans Ser/Thr O-acyl anchors (`CB···O1` 3.495/3.507 Å; Thr `CG2···O1` 4.006 Å), 90°-twisted His/Trp N-acyl groups (formyl/acetyl/carbamoyl N-acyl-group minima 2.981/3.098 Å; malonyl products also contain the inherent malonyl `O1···C3` 1-4 contact ~2.722 Å), 121° Tyr OH acyl/malonyl anchors (`CZ···N1` 2.716 Å in carbamoylation), 130° Asn/Gln imide and 132° Arg N-acyl anchors (minima 2.711/2.720 Å), Arg sulfation rotated +105° about `NH1-S1` (`NH2···O2` 2.972 Å, inherent 1-4 `NH2···S1` 2.828 Å), and carboxymethylation 90°/-90° terminal-carboxyl rotation (`anchor···O1` ≥ 3.181 Å, new-atom minimum 2.727 Å). The global minimum nonbonded heavy-atom distance is 2.6237 Å (`Y:sulfation`/`y:sulfation` `CZ···O2` 1-4 contact, unchanged TYS `ccd_reference`); template added/refined atoms are ≥ 2.6801 Å, no added/refined atom is < 2.6 Å, and exactly 16 nonbonded contacts are below 2.7 Å: 12 template contacts (8 D/E methyl/ethyl `OD1`/`OE1···C1` inherent 1-4 esters at 2.6801 Å; 4 S/T carbamoylation `CB···N1` inherent 1-4 contacts at 2.6821 Å Ser / 2.6886 Å Thr) and 4 `ccd_reference` contacts (2 Y/y sulfation `CZ···O2` 2.6237 Å; 2 K/k acetylation `CE···O1` 2.6974 Å). No nonbonded heavy-atom contact is below 2.5 Å; the Leu parent `N···CD2` contact is relieved to 3.4994 Å, so no Leu product is in that list and the minimum contact among the 10 L/l C-H Leu products is 2.8356 Å (`L:fluorination` `N···F1`). Inherited model representations remain: proline's saturated ring stays puckered, and Arg/Asp/Glu resonance is represented by one localized heavy-atom geometry.
- **Parent geometry corrections.** On 2026-12-18 the Lys, Tyr, Trp and Leu parent side-chain geometry in `Geometry.py` was corrected using wwPDB CCD ideal geometry (`LYS`, `TYR`, `TRP`, `LEU`) as the reference: Lys `CE-NZ` 1.469 Å, `CD-CE` 1.529 Å and `CD-CE-NZ` 109.5°; Tyr regular planar ring (`CZ-CE2` closure 1.39 Å, `CZ-OH` 1.36 Å); Trp regularized planar fused indole (`CH2-CZ3` closure 1.39 Å, `NE1-CE2` 1.382 Å, CCD-derived five-ring parameters and regular 1.39 Å/120° benzene ring); Leu uses the CCD LEU ideal internal geometry `CA-CB-CG` 109.5°, `CB-CG-CD1` 109.5°, `CB-CG-CD2` 109.5008°, `CA-CB-CG-CD1` 179.9853°, `CA-CB-CG-CD2` -59.9229° (D mirrored), giving `CD1-CG-CD2` 109.5169° and `N···CD2` 3.4994 Å (relieving the earlier short parent contact). The catalog was regenerated, so standard K/Y/W/L builds and products inheriting those parent atoms reflect the corrections. Backbone geometry and all other parent side-chain geometries are unchanged. `validate_structure` checks standard-residue side-chain atom presence and bond lengths/angles against the parent build trees (so the corrected parent Lys/Tyr/Trp/Leu side chains are re-validated when the library data is present), spec-residue side-chain atom presence and bond lengths/angles against each `AtomSpec`, sibling bond angles, terminal OXT length/angle geometry, intra-residue and intra-chain clashes, parent ring-closure bonds/aromatic ring planarity, the graph-detected benzyl C2-C7 closure and CCD provenance heavy bonds; spec dihedrals, template close contacts and arbitrary custom/CCD ring closures not inferred from an explicit parent/benzyl/CCD graph are not checked.
- **Secondary-structure presets.** `-ss l/a/b/la/lb` assigns one uniform backbone dihedral preset (`phi`/`psi_im1`) to every residue: `l` keeps geometry defaults, `a` is the right-handed alpha-helix preset, `b` is the beta sheet preset (standard L-residue beta values), `la` is the left-handed helix preset and `lb` is the mirror beta sheet preset; preset names are case-sensitive and one preset may be given per residue (`-ss a,b,l`). Because these presets are defined for L residues, D-rich peptides are usually better described with `-ss la`/`-ss lb`, with per-residue presets (`-ss la,lb,...`), or with `phi`/`psi_im1` set for each residue through the lower-level `PeptideBuilder` API (or explicit `(phi, psi_im1)` pairs in a `--spec` file); explicit pairs must be finite real numbers. When the `a` or `b` preset is applied to D residues, `build_peptide`/`seq2pep`/`append_residues` and CLI `build`/`append` print the legacy warning block to **stderr** (format unchanged: leading blank line, `=== Warning : ... ===`, trailing blank line) and do not modify any dihedral angles automatically. The warning is informational only (it is not a validation warning, so it does not affect `validation: 0 error(s), 0 warning(s)` or `--fail-on-warnings`), and `--quiet` does not suppress it; clean builds print no warning.
- **Capping.** `-cap 1` and `-cap 3` add `NME` at the C terminus, which already provides the C-terminal methylamide; an `OXT` atom should not be added in that case. `PCcli` adds `OXT` only when the C terminus is not capped. `NME`'s `psi_im1` in the builder is the preceding residue's ψ, so a capped C terminus carries the ψ of the last input residue. For a default D terminal residue, the capped terminal ψ is therefore the D default -140° rather than the legacy L-type +140°; this is an intentional scientific-consistency correction, and `build_peptide`, `seq2pep`/`PCcli`, and `make_extended_structure(capping=True)` now agree on it.
- **Proline.** The `a` (right-handed) and `la` (left-handed) helix presets can produce coordinate conflicts for proline, D-proline, and modified residues whose parent is proline; `build_peptide`/`seq2pep`/`append_residues` and CLI `build`/`append` print the legacy warning block to **stderr** with the exact wording `Applying helix preset '<preset>' to Proline or D-Proline may cause coordinates conflicts...` (the warning typo is fixed and the actual preset name `a`/`la` is shown; full line: `=== Warning : Applying helix preset 'a' to Proline or D-Proline may cause coordinates conflicts. Structure Repair or Energy Minimization may be needed ! ===`). It is informational only (not a validation warning), is not suppressed by `--quiet`, and clean builds print no warning. Structures containing proline in a helix should be repaired or energy-minimized with an external tool before use.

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
print(report.to_dict())  # JSON-serializable dict: ok, summary, errors (count), warnings (count), issues
```

`sequence` is the uncapped sequence in structure order (`ACE`/`NME` caps are
excluded). It may be a one-letter string, where uppercase letters expect L
residues and lowercase letters expect D residues, or a list/tuple of standard
one-letter and/or library keys (for example `["A", "S:phosphorylation", "K"]`),
or custom/CCD keys such as `"custom:MYRES"`/`"ccd:SEP"` when a
`ResidueCatalog` (with a CCD provider for CCD keys) is passed via `catalog=`.
When supplied, the residue count, residue identity (PDB residue name) and CA
chirality are checked; aliases expect their equivalent standard residue, and
novel library/custom/CCD residues expect their catalog PDB name and
chirality. When `sequence=None`, sequence and chirality are not checked, but
standard and recognized library/custom residues (and resolved/cached CCD PDB
names) are still validated for backbone geometry, side-chain atom presence,
side-chain bond lengths/angles and ring geometry/planarity. Pass `catalog=`
(for example a catalog built with `ResidueCatalog.from_files(...,
ccd_provider=...)`) to recognize custom residue keys, custom PDB names and
CCD names; a configured provider cache allows cached CCD PDB names to be
recognized/validated offline without `sequence=`. Without a catalog/cache, or
for an uncached CCD PDB name, unrecognized non-standard residues produce an
`unsupported_residue` warning and are skipped (`spec_for_pdb_name` never
triggers a CCD fetch). A missing or corrupt built-in residue library data
file is not reported as `unsupported_residue`: resolving a library/CCD PDB
name raises `FileNotFoundError`/`ValueError` with `DATA_PATH` context, while
standard/cap structures and complete custom definitions still validate
(standard side-chain checks skip gracefully).

From the command line, `PCcli validate` (options in
[Command line interface (PCcli)](#command-line-interface-pccli)) runs the same
checks on a PDB or mmCIF file and adds no new validation semantics. Input
format is inferred from the suffix or set with `--input-format {pdb,mmcif}`.
`-s` accepts the same unified token syntax (legacy one-letter string or token
list) and gives the uncapped sequence; built-in aliases are recognized
automatically, custom residues when their `--residue-file` is supplied, and
CCD residues through the provider (`--ccd-cache`/`--ccd-offline`, or online
fetch by default; `--ccd-online` is the explicit online form). Scope
selection is transparent: a single-chain structure auto-selects its chain
(including non-`A` chains), a multi-chain/multi-model structure defaults to
chain `A`/model `0` and prints a stderr note (suppressed by `--quiet`), and a
missing default chain is an error listing available chains and suggesting
`--chain ID` or `--all-chains`. Without `-s`, sequence and chirality are not
checked, but standard,
recognized library/custom and cached/resolved CCD PDB names are still
validated for backbone geometry, side-chain atom presence, side-chain bond
lengths/angles, sibling angles, OXT geometry, ring geometry/planarity and
intra-residue clashes; cached CCD names are auto-recognized
offline, while uncached unknown non-standard PDB names produce
`unsupported_residue`. Because skipped non-standard residues do not
participate in sequence length matching, a `-s` sequence that omits an
unresolved residue can pass with only that warning rather than a mismatch;
include the resolved `ccd:<ID>` key to validate it. Missing or corrupt
built-in library data needed to resolve a library/CCD PDB name is a data
error, not `unsupported_residue`: `validate` (and `append` default
validation/`--validate`/`--rewrite-header`) exits 1 with a concise data-path
`error:` on stderr (or, for `validate --json`, the JSON error envelope on
stdout) and no traceback, writing no output and leaving the input/existing
output untouched; standard/cap structures and complete custom definitions
still validate. The `--all-models`/`--all-chains`/`--dry-run`/`--quiet`/
`--verbose` modes, their JSON payloads/error envelopes, and `-o/--output`
report writing are documented under `validate` above; `--all-chains` also
runs inter-chain clash checks (`clash` warnings).
Non-finite atom coordinates (NaN/Infinity) are reported as
`non_finite_coordinate` errors; affected residues are skipped for geometry,
chirality and clash checks, so they do not generate misleading warnings.
Human-readable output is printed to stdout (or written to `-o FILE`) with an
explicit scope: a clean single-chain/single-model report prints
`Validation OK: 0 errors, 0 warnings (model 0, chain 'A')`; an issue report
starts `Validation: E error(s), W warning(s) (model 0, chain 'A').` followed
by the unchanged issue lines. All-mode summaries read `... across N model(s)
for chain 'A'.`, `... across N chain(s) in model M.` or `... across N
chain(s) and M model(s).` as documented under `validate`. `--format json`
(alias `--json`) prints only a JSON object with `schema_version`, `ok`,
`passed`, `warnings_as_errors`, `summary` (the scoped human report text),
`errors`, `warnings`, `issues`, `model_id` and `chain_id`, plus
`models`/`model_ids`, `chains`/`chain_ids` and `interchain_clashes` in the
all-modes; operational errors in JSON mode use a JSON error envelope on
stdout. These CLI payloads extend, but are not identical to, the Python
`report.to_dict()` keys (`ok`, `summary`, `errors`, `warnings`, `issues`);
`report.summary()` keeps the unscoped `Validation: 0 error(s), 0 warning(s).`
wording. Issue numeric values are finite, JSON-safe Python floats/ints or
`null`. Errors exit 1; warnings exit 0 unless `--fail-on-warnings` is given
(then exit 1; JSON keeps `ok: true` but sets `passed: false`). Use `PCcli list`
and `PCcli show` to inspect catalog definitions, PDB names and provenance
before building or validating.

The checks are:

- missing backbone/capping atoms, missing standard side-chain atoms and
  duplicated atom names. Standard residues (including aliases) report
  `missing_atom` **errors** for missing backbone/capping and side-chain
  atoms when the built-in library data is available (Gly has no side-chain
  atoms); if the library data is missing/unreadable, standard side-chain
  atom-presence and geometry checks are skipped gracefully. Library/CCD
  residues require the data and propagate the missing/corrupt error with
  `DATA_PATH` context instead of being skipped. Novel library, custom and CCD
  residues check the complete heavy side-chain atom list from their catalog
  specification;
- side-chain bond lengths and angles for standard residues against the
  parent build trees in the residue library (there are no separate D side
  chain trees: the L parent tree is used for both L and D because bond
  lengths/angles are mirror invariant; includes the corrected
  Lys/Tyr/Trp/Leu geometry; skipped gracefully if the library data is
  missing/unreadable, for standard/cap residues) and for novel
  library/custom/CCD `SpecGeo` residues,
  comparing `atom–refs[2]` with `AtomSpec.length` and
  `refs[1]–refs[2]–atom` with `AtomSpec.angle` within `bond_tolerance`
  (default 0.05 Å) / `angle_tolerance` (default 5.0°) as warnings
  (`bond_length` / `bond_angle`); sibling bond angles at every
  multi-neighbour heavy atom are checked against the reference default
  geometry for standard/library/custom/CCD residues, emitting `bond_angle`
  warnings (not duplicating already-checked `AtomSpec` angles); checks are
  skipped for missing/non-finite coordinates or malformed spec entries; spec
  dihedrals are not checked;
- terminal `OXT` geometry: `C-OXT` length against 1.23 Å and `CA-C-OXT`
  angle against the parent reference `CA-C-O` angle, emitting `bond_length`
  / `bond_angle` warnings (missing `OXT` is not an error);
- parent ring-closure bonds for F (PHE `CE2-CZ` 1.39 Å), Y (TYR `CE2-CZ`
  1.39 Å), H (HIS `CE1-NE2` 1.3528 Å), W (TRP `NE1-CE2` 1.3818 Å and
  `CH2-CZ3` 1.39 Å) and P (PRO `N-CD` 1.4802 Å) are checked within
  `bond_tolerance` (warning `bond_length`); the implicit benzyl phenyl
  closure `C2-C7` (1.395 Å, recognized cache-order-independently from the
  `C2-C3-C4-C5-C6-C7` placement chain with `C3` anchored on `C2` through `C7`
  on `C6`, regardless of whether `C2` hangs from `C1` or another atom; the
  validation reference graph also retains it for `method == "benzylation"`;
  broken/unrelated chains get no closure) and CCD provenance
  heavy-atom bonds (`chem_comp_metadata.heavy_bond_orders`) are included in
  the reference graph; aromatic rings of F/Y/H/W are checked for planarity
  (max out-of-plane deviation ≤ `RING_PLANARITY_TOLERANCE` = 0.1 Å, warning
  `ring_nonplanar`); proline's saturated ring is checked for closure only
  (puckered). Checks apply to standard and spec residues when the required
  ring atoms are present with finite coordinates; ring closures of arbitrary
  custom/CCD specs not inferred from an explicit parent/benzyl/CCD graph are not
  inferred; parent ring closures apply only for the spec's explicit parent
  (never inferred from atom names), so acyclic custom three-carbon side
  chains and peptide-like CCD chains such as `NLE`/`NVA`/`ORN` validate
  cleanly;
- intra-residue nonbonded heavy-atom clashes below `clash_cutoff` (default
  1.8 Å; directly bonded pairs from the reference graph including `C-OXT`
  excluded, so 1-3 and longer pairs are checked; hydrogens and non-finite
  residues skipped; selected altloc used) emit `intra_residue_clash`
  warnings and are disabled with `check_clashes=False`. Arbitrary rotamer
  angles are not screened when applied, so they can produce severe
  `intra_residue_clash` warnings; warnings do not fail validation by default
  and `strict=True` does not raise on them (inspect warnings or use
  `PCcli validate --fail-on-warnings`, and/or minimize externally);
- non-finite atom coordinates (`non_finite_coordinate` errors; affected residues are skipped for the remaining geometry/chirality/clash checks);
- an empty chain (no ATOM residues after HETATM records are skipped);
- `ACE`/`NME` cap placement and cap atoms that must not be present;
- `OXT` placement (last residue only and never on a cap; a missing `OXT` is
  not an error);
- backbone bond lengths and angles against the reference values in `PeptideConstructor.Geometry` (novel library, custom and CCD residues use their parent standard residue's reference values);
- peptide-bond planarity; both cis and trans are accepted, so a Pro cis bond is not flagged;
- CA chirality against the supplied sequence (case of a one-letter string, or the catalog chirality for a list/tuple of keys);
- simple heavy-atom clashes (hydrogen atoms excluded) between non-adjacent residues in chain order (enabled by default; code `clash`). Adjacency is based on order in the chain (adjacent index pairs are skipped), not on residue numbers, so a numbering gap does not create a false peptide-bond clash while non-adjacent residues that share residue numbers/insertion codes are still checked. Inter-chain clashes are not part of `validate_structure`; use `check_interchain_clashes` or CLI `--all-chains`.

The default tolerances are `bond_tolerance=0.05` Å (backbone, standard/spec
side-chain, ring-closure and `C-OXT` lengths), `angle_tolerance=5.0`°
(backbone, standard/spec side-chain, sibling and `CA-C-OXT` angles),
`omega_tolerance=30.0`° (peptide-bond planarity deviation from 0 or 180°),
`clash_cutoff=1.8` Å and `RING_PLANARITY_TOLERANCE = 0.1` Å; the intra-chain
and intra-residue clash scans can be disabled with `check_clashes=False`.
All validation entrypoints reject non-finite/negative tolerances,
non-positive `clash_cutoff` and non-boolean flags with `ValueError` naming the
parameter (see `validate` above).

Errors mark structurally invalid features (for example missing
backbone/capping/side-chain atoms (`missing_atom`), non-finite coordinates
(`non_finite_coordinate`), an empty chain, misplaced caps/OXT, sequence or
chirality mismatches). Warnings mark deviations that may be intentional
(bond-length/angle drift `bond_length`/`bond_angle`, ring closure deviations,
a non-planar ring (`ring_nonplanar`), peptide-bond planarity
+(`omega_nonplanar`), a
clash (`clash`), an intra-residue clash (`intra_residue_clash`), an
unsupported residue (`unsupported_residue`)). Problems are only reported by
default; `strict=True` raises `PeptideValidationError` when the report
contains an error. Warnings alone (including `intra_residue_clash` warnings
from arbitrary rotamer angles, `bond_length`/`bond_angle` drift or `clash`)
do not raise under `strict=True`; standalone `PCcli validate
--fail-on-warnings` exits 1 when warnings are present. Rotamer application
does no clash/energy screening; an independent round-2 audit found about 5.7%
of random rotamer trials had `< 1.8 Å` heavy-atom contacts (minimum ~0.42 Å),
and about 28% for generic CCD components.

Multi-model/chain validation helpers (exported from `PeptideConstructor` and
`PeptideConstructor.validation`):

- `validate_structure_models(structure, sequence=None, *, model_ids=None,
  chain_id="A", bond_tolerance=0.05, angle_tolerance=5.0,
  omega_tolerance=30.0, check_clashes=True, clash_cutoff=1.8, catalog=None)`
  validates one chain across several models and returns an insertion-ordered
  `dict` `model_id -> ValidationReport`. `model_ids=None` validates every
  model in structure order; provided ids are validated in order with
  duplicates once at first position; an empty sequence returns `{}`; missing
  models raise `ValueError` listing available model ids.
- `validate_structure_chains(structure, sequences=None, *, model_id=0,
  chain_ids=None, bond_tolerance=0.05, angle_tolerance=5.0,
  omega_tolerance=30.0, check_clashes=True, clash_cutoff=1.8, catalog=None)`
  validates each selected chain of one model and returns an insertion-ordered
  `dict` `chain_id -> ValidationReport`. `sequences` optionally maps chain IDs
  to expected sequences (chains absent from the mapping are validated without
  sequence/chirality checks); `chain_ids=None` selects every chain in model
  order; duplicates are ignored. It does **not** check inter-chain clashes.
- `check_interchain_clashes(structure, *, model_id=0, chain_ids=None,
  clash_cutoff=1.8, report=None)` compares heavy atoms (H and non-finite
  coordinates skipped) across distinct chains of one model; no covalent
  cross-chain bond is assumed, so every cross-chain pair is a candidate.
  Pairs strictly below `clash_cutoff` are warning issues with code `clash`
  whose message names both chain IDs/atoms/residues and the distance;
  an existing `report` is appended to and returned.

The side-chain check for standard residues verifies each parent build-tree
bond length/angle, and for novel library, custom and CCD residues verifies
that the catalog-listed heavy side-chain atoms are present and that each
`AtomSpec` bond length/angle matches its reference within `bond_tolerance`/
`angle_tolerance`; sibling angles, terminal OXT geometry, intra-residue
clashes, parent ring-closure bonds, benzyl/CCD reference bonds and aromatic
planarity are checked as described above. It does not validate spec dihedral
values, template close contacts or arbitrary ring closures of custom/CCD
specs not inferred from an explicit parent/benzyl/CCD graph, and it never modifies
coordinates. This validation is a geometry and stereochemistry self-check
only. It does **not** use a force field, evaluate energies or prove that a
structure is stable or physically favorable. CCD heavy-atom geometry sanity
bounds are coarse (small distortions within bounds are accepted; cached CIFs
are trusted beyond the bounds), and arbitrary rotamer angles are not
screened beyond reporting `intra_residue_clash` warnings.

## Evaluation

The structure-reconstruction benchmark is run from the repository root:

```
python examples/evaluation.py
```

The script reads the input structures from `examples/PDBs/`, writes the generated and aligned models into `examples/PDBs/`, and writes the RMSD table to `examples/reconstructed_RMSDs.txt`. The checked-in `reconstructed_RMSDs.txt` contains only the header: the historical results have been cleared and must be regenerated by re-running the script.

## Tests

Run the full suite from the repository root:

```
python -m pytest -q -p no:cacheprovider
```

Current result in this environment (Python 3.12.12): **1783 passed, 1 skipped,
3 warnings**. The single skip is the zsh completion syntax test
(`tests/test_cli_ux_misc.py`), skipped because zsh is not installed here; bash
completion syntax and completion behavior are tested. The three warnings are
pre-existing `Bio.PDB` RuntimeWarnings
(`invalid value encountered in scalar divide` in `Bio/PDB/vectors.py`) raised
during append/insertion and IO validation tests. Tests requiring `jsonschema`
or RDKit skip gracefully when those optional dependencies are absent. The
suite was not run on Python 3.10/3.11/3.13 (see Installation for the AST/compile
checks performed there).

Recent regression coverage includes:

- `tests/test_cli_ux_parser.py` — option abbreviation rejection, unknown
  option/subcommand error routing and suggestions, help/version commands,
  global flags (`-q/-v`, `--dry-run` routing), enum/cap/model-index
  normalization, namespace contracts and help-text examples/documentation;
- `tests/test_cli_ux_build.py` — success/quiet summaries, validation toggle
  and `--fail-on-warnings` behavior/atomic output, `--chain-id` headers/
  validation/manifest, `--ccd-online` precedence over specs, dry-run plans,
  quiet/verbose and bare-sequence notes, the single-chain
  `--layout`/`--spacing` stderr note (dry-run/quiet/verbose/multi-chain/
  single-chain `chains` spec/help wording), output+manifest pair transaction,
  reserved `-` paths and `manifest.schema.json` validation of generated
  manifests;
- `tests/test_cli_ux_append.py` — default validation and fail-on-warnings,
  `--input-format`, append manifest shape/schema/collisions/atomic pair
  writing, in-place rules, auto/explicit chain selection, insert conflicts,
  action-specific success messages, dry-run plans, bare-sequence notes, `-`
  path rejection, model selection and clean library/CCD/custom appends;
- `tests/test_cli_ux_validate_list.py` — validate scope summaries, JSON
  payload fields, JSON error envelopes, `--fail-on-warnings`/quiet/verbose/
  dry-run/output-file behavior, format aliases/conflicts, unified literal `-`
  path rejection across validate/list/show (plain stderr, validate JSON error
  envelope, `--input-format` non-bypass, no `-` file), list format
  aliases/JSON `source`/CCD cache rules/offline no-op/verbose, and show
  format aliases/bare-three-letter hints;
- `tests/test_cli_ux_misc.py` — D/Pro warning streams (stderr), rotamer/
  stereoisomer index-error wording, CCD offline/provider error wording, and
  shell completion scripts (bash syntax + behavior; zsh syntax skipped when
  zsh is absent);
- `tests/test_round3_header_io.py` — legacy raw single-character printable
  ASCII chain prefixes across all 94 ASCII chain IDs in generated-line
  grammar/rewrite, alternate/alias preservation and standard-token
  normalization, single-chain `chains`-spec header style, missing/corrupt
  built-in library propagation through validate/append/rewrite, raw
  `Residues` wrap fallback and unmarked fragment preservation;
- `tests/test_round3_rotamer_ccd.py` — acyclic three-carbon custom side chains
  with explicit parent, parent-`None` no-closure versus benzyl `C2-C7`,
  parent-Pro ring rejection, and synthetic peptide-like `NLE`/`NVA`/`ORN`
  CCD chains;
- `tests/test_header_rotamer_round2.py` — safe-boundary header wrapping and
  backslash continuation tokens/fields, chain-ID percent-encoding and
  generated-line grammar/idempotent rewrite, `Geometry.inputRotamers` finite
  validation, shared-axis error context, duplicate rotamer dihedrals and
  shorthand benzyl `C2-C7` closure;
- `tests/test_api_show_schema_round2.py` — `show` rotamer count/source/
  dihedral metadata for standard/alias/library/custom/CCD keys, chemistry
  no-op report accuracy, C1/DEL/Unicode header rejection, secondary-structure
  and final-coordinate-bound error wording/context (API and CLI), and JSON
  Schema trailing-newline anchoring/loader agreement;
- `tests/test_data_ccd_round2.py` — CIR provenance mapping/O1 dihedral, CCD
  heavy-atom geometry sanity (including CSO distortions, OXT and
  three-membered rings), concise cached-CIF error wording, and corrupt/missing
  library error propagation through catalog lookups and CLI
  `build`/`validate`/`show`;
- `tests/test_geometry_leu_round2.py` — CCD-LEU parent geometry, `N···CD2`
  relief, exact D/L mirror and the shared-axis `Geometry.inputRotamers`
  consistency guard;
- `tests/test_rotamer_science_round2.py` — rigid subtree parent-mapped
  rotamers across the library, `R`/`r:citrullination`, ring-bond rejection,
  pre-rotation/final CA chirality, D/L mirror consistency and
  stereoisomer+rotamer combinations;
- `tests/test_validation_ccd_round2.py` — standard missing side-chain atom
  errors, validation parameter checks, sibling/OXT/intra-residue checks, CCD
  alignment/degeneracy/mtime/cache semantics and `DATA_PATH` cache
  invalidation;
- `tests/test_validation_benzyl_round2.py` — graph-detected benzyl `C2-C7`
  closure and cache-order independence;
- `tests/test_append_stereo_round2.py` — D-residue N-terminal prepend
  geometry, public `recompute_o_dependent_sidechain` helper and honest
  stereoisomer steric-contact audit metadata;
- `tests/test_cli_io_round2.py` — header wrapping/rewrite, coordinate
  bounds/serialization, chemistry no-op and
  `max_iters`, layout/secondary-structure early validation, malformed
  PDB/mmCIF/UTF-8 cases;
- `tests/test_io_round2.py` — mmCIF `#PCHEADER` metadata, layout/offset and
  altloc behavior;
- `tests/test_schema_arch_round2.py` — schema tightening, bounded `maxLength`
  versus guard-only pattern descriptions (top-level schemas and
  `schemas/README.md`), `show` completeness, docstring/setup metadata,
  warning wording and executable validation doctests
  (`doctest.testmod(validation)` asserted there).

## Post-processing Tools Recommendation:

For built-in, optional post-processing of standard uncapped OXT-terminated
peptide chains, this package can use RDKit (tested with 2025.09.3) through
`PCcli build --add-hydrogens`/`--optimize` or
`PeptideConstructor.chemistry.postprocess_structure` (see
[Chemistry post-processing](#chemistry-post-processing)); RDKit is optional
and not in `install_requires`. For broader chemistry, protonation states,
modified residues or other force fields, external tools remain recommended:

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
