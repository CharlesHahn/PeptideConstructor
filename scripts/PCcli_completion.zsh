#compdef PCcli
#
# zsh completion for PCcli (PeptideConstructor command line interface).
#
# Installation:
#   autoload -Uz compinit && compinit
#   source /path/to/scripts/PCcli_completion.zsh
#
# Sourcing defines `_pccli` and registers it with `compdef _pccli PCcli` when
# the zsh completion system is already initialized.  To install permanently,
# source this file from ~/.zshrc after `compinit`, or copy/symlink it onto your
# $fpath as `_PCcli` and run `compinit` again.
#
# Only standard zsh completion helpers are used (_arguments, _files,
# _describe).  The legacy no-subcommand build invocation uses the same
# options as `build`.

_pccli_build_args() {
  _arguments -s \
    '(-h --help)-h[show help]' \
    '(-h --help)--help[show help]' \
    '(-q --quiet)-q[suppress non-essential output]' \
    '(-q --quiet)--quiet[suppress non-essential output]' \
    '(-v --verbose)-v[enable verbose output]' \
    '(-v --verbose)--verbose[enable verbose output]' \
    '--version[show PCcli version]' \
    '(-s --sequence)-s[one-letter sequence or residue tokens]:sequence:' \
    '(-s --sequence)--sequence[one-letter sequence or residue tokens]:sequence:' \
    '(-o --output)-o[output structure file]:file:_files' \
    '(-o --output)--output[output structure file]:file:_files' \
    '(-cap --cap)-cap[capping mode]:mode:(0 1 2 3 none ace_nme ace nme)' \
    '(-cap --cap)--cap[capping mode]:mode:(0 1 2 3 none ace_nme ace nme)' \
    '(-ss --ss --secondary-structure)-ss[secondary structure preset(s)]:preset:(l a b la lb)' \
    '(-ss --ss --secondary-structure)--ss[secondary structure preset(s)]:preset:(l a b la lb)' \
    '(-ss --ss --secondary-structure)--secondary-structure[secondary structure preset(s)]:preset:(l a b la lb)' \
    '*--residue-file=[JSON file defining custom residues]:file:_files' \
    '--spec=[JSON job spec]:file:_files' \
    '--manifest=[write a JSON manifest describing the build]:file:_files' \
    '--no-validate[skip automatic structure validation]' \
    '--validate[validate the resulting structure]' \
    '--fail-on-warnings[exit 1 when validation warnings are reported]' \
    '--rotamers=[JSON file mapping residue indices to rotamer angles]:file:_files' \
    '--stereoisomers=[JSON file mapping residue indices to stereoisomer variants]:file:_files' \
    '--add-hydrogens[add explicit hydrogens with RDKit]' \
    '--optimize=[optimize hydrogenated coordinates with a force field]:force field:(MMFF94 UFF)' \
    '--max-iters=[maximum force-field minimization iterations]:iterations:' \
    '--format=[output structure format]:format:(pdb mmcif)' \
    '--models=[number of models to write]:models:' \
    '--spacing=[gap between consecutive chains in Angstrom]:angstrom:' \
    '--layout=[chain placement layout]:layout:(x origin)' \
    '--chain-id=[chain identifier]:chain:' \
    '--dry-run[report planned actions without writing output]' \
    '--ccd-cache=[directory holding wwPDB CCD <ID>.cif cache files]:directory:_files -/' \
    '--ccd-offline[never access the network for ccd:<ID> residues]' \
    '--ccd-online[allow network access for ccd:<ID> residues]' \
    "$@"
}

_pccli_build() {
  _pccli_build_args
}

_pccli_append() {
  _arguments -s \
    '(-h --help)-h[show help]' \
    '(-h --help)--help[show help]' \
    '(-q --quiet)-q[suppress non-essential output]' \
    '(-q --quiet)--quiet[suppress non-essential output]' \
    '(-v --verbose)-v[enable verbose output]' \
    '(-v --verbose)--verbose[enable verbose output]' \
    '--version[show PCcli version]' \
    '(-i --input)-i[existing PDB or mmCIF file to extend]:input:_files' \
    '(-i --input)--input[existing PDB or mmCIF file to extend]:input:_files' \
    '(-o --output)-o[output structure file]:file:_files' \
    '(-o --output)--output[output structure file]:file:_files' \
    '(-s --sequence)-s[residues to add]:sequence:' \
    '(-s --sequence)--sequence[residues to add]:sequence:' \
    '*--residue-file=[JSON file defining custom residues]:file:_files' \
    '--chain=[chain to extend]:chain:' \
    '--model=[model index containing the chain]:model:' \
    '--model-index=[model index containing the chain]:model:' \
    '--insert-after=[insert after this residue number]:resnum:' \
    '--preserve-oxt[re-add OXT to the new C-terminus (default)]' \
    '--no-preserve-oxt[remove the old OXT and do not add a new one]' \
    '(-ss --ss --secondary-structure)-ss[secondary structure preset(s) for appended residues]:preset:(l a b la lb)' \
    '(-ss --ss --secondary-structure)--ss[secondary structure preset(s) for appended residues]:preset:(l a b la lb)' \
    '(-ss --ss --secondary-structure)--secondary-structure[secondary structure preset(s) for appended residues]:preset:(l a b la lb)' \
    '--validate[validate the resulting structure before writing]' \
    '--no-validate[skip validation of the resulting structure]' \
    '--fail-on-warnings[exit 1 when validation warnings are reported]' \
    '--rotamers=[JSON rotamer mapping file]:file:_files' \
    '--stereoisomers=[JSON stereoisomer mapping file]:file:_files' \
    '--format=[output structure format]:format:(pdb mmcif)' \
    '--input-format=[input structure format]:format:(pdb mmcif)' \
    '--terminus=[terminus to extend]:terminus:(C N)' \
    '--manifest=[write a JSON manifest describing the append]:file:_files' \
    '--preserve-header[preserve input header metadata (default)]' \
    '--no-preserve-header[drop input header metadata]' \
    '--rewrite-header[regenerate USER header records]' \
    '--in-place[update the input file in place]' \
    '--dry-run[report planned actions without writing output]' \
    '--ccd-cache=[directory holding wwPDB CCD <ID>.cif cache files]:directory:_files -/' \
    '--ccd-offline[never access the network for ccd:<ID> residues]' \
    '--ccd-online[allow network access for ccd:<ID> residues]'
}

_pccli_validate() {
  _arguments -s \
    '(-h --help)-h[show help]' \
    '(-h --help)--help[show help]' \
    '(-q --quiet)-q[suppress non-essential output]' \
    '(-q --quiet)--quiet[suppress non-essential output]' \
    '(-v --verbose)-v[enable verbose output]' \
    '(-v --verbose)--verbose[enable verbose output]' \
    '--version[show PCcli version]' \
    '(-s --sequence)-s[expected uncapped sequence]:sequence:' \
    '(-s --sequence)--sequence[expected uncapped sequence]:sequence:' \
    '*--residue-file=[JSON file defining custom residues]:file:_files' \
    '--json[print a machine-readable JSON report only]' \
    '--format=[report format]:format:(text json)' \
    '(-o --output)-o[write the report to a file]:file:_files' \
    '(-o --output)--output[write the report to a file]:file:_files' \
    '--fail-on-warnings[exit 1 when warnings are reported]' \
    '--chain=[chain to validate]:chain:' \
    '--model=[model index to validate]:model:' \
    '--model-index=[model index to validate]:model:' \
    '--all-models[validate every model in the structure]' \
    '--all-chains[validate every chain in the selected model]' \
    '--input-format=[explicit input structure format]:format:(pdb mmcif)' \
    '--dry-run[print the resolved validation plan without writing files]' \
    '--ccd-cache=[directory holding wwPDB CCD <ID>.cif cache files]:directory:_files -/' \
    '--ccd-offline[never access the network for ccd:<ID> residues]' \
    '--ccd-online[allow network access for ccd:<ID> residues]' \
    '1:input file:_files'
}

_pccli_list() {
  _arguments -s \
    '(-h --help)-h[show help]' \
    '(-h --help)--help[show help]' \
    '(-q --quiet)-q[suppress non-essential output]' \
    '(-q --quiet)--quiet[suppress non-essential output]' \
    '(-v --verbose)-v[enable verbose output]' \
    '(-v --verbose)--verbose[enable verbose output]' \
    '--version[show PCcli version]' \
    '--parent=[filter by exact parent residue key]:parent:' \
    '--method=[filter by exact modification method key]:method:' \
    '--search=[case-insensitive substring search]:text:' \
    '--format=[output format]:format:(table json csv)' \
    '--output-format=[output format]:format:(table json csv)' \
    '--json[print a machine-readable JSON report only]' \
    '*--residue-file=[JSON file defining custom residues]:file:_files' \
    '--include-ccd[include cached CCD components in the listing]' \
    '--ccd[alias for --include-ccd]' \
    '--include-unsupported-ccd[also include unsupported cached CCD components]' \
    '--source=[filter listed entries by source]:source:(all builtin custom ccd)' \
    '--ccd-cache=[directory holding wwPDB CCD <ID>.cif cache files]:directory:_files -/' \
    '--ccd-offline[never access the network for ccd:<ID> residues]' \
    '--ccd-online[allow network access for ccd:<ID> residues]'
}

_pccli_show() {
  _arguments -s \
    '(-h --help)-h[show help]' \
    '(-h --help)--help[show help]' \
    '(-q --quiet)-q[suppress non-essential output]' \
    '(-q --quiet)--quiet[suppress non-essential output]' \
    '(-v --verbose)-v[enable verbose output]' \
    '(-v --verbose)--verbose[enable verbose output]' \
    '--version[show PCcli version]' \
    '--json[print a machine-readable JSON object only]' \
    '--format=[output format]:format:(text json)' \
    '*--residue-file=[JSON file defining custom residues]:file:_files' \
    '--ccd-cache=[directory holding wwPDB CCD <ID>.cif cache files]:directory:_files -/' \
    '--ccd-offline[never access the network for ccd:<ID> residues]' \
    '--ccd-online[allow network access for ccd:<ID> residues]'
}

_pccli() {
  local -a commands
  commands=(
    'build:build a peptide structure (PDB/mmCIF) from a sequence or JSON job spec'
    'append:append, prepend or insert residues in an existing PDB/mmCIF chain'
    'validate:check geometry and stereochemistry of a PDB or mmCIF structure'
    'list:list or search modified-residue library entries'
    'show:show details of one standard, library, alias, custom or CCD residue key'
    'help:show help for PCcli or a subcommand'
  )
  local word
  word="${words[2]:-}"

  if (( CURRENT == 2 )); then
    if [[ -z "$word" || "$word" != -* ]]; then
      _describe -t commands 'PCcli command' commands
      return 0
    fi
    _pccli_build
    return 0
  fi

  case "$word" in
    build)
      _pccli_build
      return 0
      ;;
    append)
      _pccli_append
      return 0
      ;;
    validate)
      _pccli_validate
      return 0
      ;;
    list)
      _pccli_list
      return 0
      ;;
    show)
      _pccli_show
      return 0
      ;;
    help)
      _describe -t commands 'PCcli command' commands
      return 0
      ;;
    -*)
      # Legacy no-subcommand build invocation: build options.
      _pccli_build
      return 0
      ;;
  esac
  return 0
}

if (( $+functions[compdef] )); then
  compdef _pccli PCcli
fi
