# bash completion for PCcli (PeptideConstructor command line interface).
#
# Installation:
#   source /path/to/scripts/PCcli_completion.bash
#
# Permanent installation:
#   copy this file to /usr/local/etc/bash_completion.d/PCcli or
#   ~/.local/share/bash-completion/completions/PCcli and start a new shell.
#
# The function is registered for the `PCcli` console script:
#   complete -F _pccli PCcli
#
# For `python -m PeptideConstructor.PCcli`, register the same function on a
# wrapper name of your choice, e.g.:
#   complete -F _pccli my_pccli
# (registering it on `python` directly would override general Python
# completion).  The completion is written for bash 3.2+ and does not require
# bash-completion, associative arrays or mapfile.

_pccli_commands="build append validate list show help"

_pccli_global_opts="-h --help"

_pccli_build_opts="-h --help -q --quiet -v --verbose --version -s --sequence -o --output -cap --cap -ss --ss --secondary-structure --residue-file --spec --manifest --validate --no-validate --fail-on-warnings --rotamers --stereoisomers --add-hydrogens --optimize --max-iters --format --models --spacing --layout --chain-id --dry-run --ccd-cache --ccd-offline --ccd-online"

_pccli_root_opts="${_pccli_build_opts}"

_pccli_append_opts="-h --help -q --quiet -v --verbose --version -i --input -o --output -s --sequence --residue-file --chain --model --model-index --insert-after --preserve-oxt --no-preserve-oxt -ss --ss --secondary-structure --validate --no-validate --fail-on-warnings --rotamers --stereoisomers --format --input-format --terminus --manifest --in-place --preserve-header --no-preserve-header --rewrite-header --dry-run --ccd-cache --ccd-offline --ccd-online"

_pccli_validate_opts="-h --help -q --quiet -v --verbose --version -s --sequence --residue-file --json --format --fail-on-warnings -o --output --chain --model --model-index --all-models --all-chains --input-format --dry-run --ccd-cache --ccd-offline --ccd-online"

_pccli_list_opts="-h --help -q --quiet -v --verbose --version --parent --method --search --format --output-format --json --residue-file --include-ccd --ccd --include-unsupported-ccd --source --ccd-cache --ccd-offline --ccd-online"

_pccli_show_opts="-h --help -q --quiet -v --verbose --version --json --format --residue-file --ccd-cache --ccd-offline --ccd-online"

# Options that consume the following word as a value (used to find a
# subcommand without mistaking an option value for one).
_pccli_value_opts="-s --sequence -o --output -cap --cap -ss --ss --secondary-structure --residue-file --spec --manifest --rotamers --stereoisomers --optimize --max-iters --format --output-format --models --spacing --layout --ccd-cache -i --input --chain --chain-id --model --model-index --insert-after --terminus --input-format --parent --method --search --source"

_pccli_complete_files() {
    local cur="$1"
    local line
    COMPREPLY=()
    while IFS= read -r line; do
        COMPREPLY+=("$line")
    done < <(compgen -f -- "$cur")
    _pccli_filenames_opt
    return 0
}

_pccli_complete_dirs() {
    local cur="$1"
    local line
    COMPREPLY=()
    while IFS= read -r line; do
        COMPREPLY+=("$line")
    done < <(compgen -d -- "$cur")
    _pccli_filenames_opt
    return 0
}

_pccli_filenames_opt() {
    if type compopt >/dev/null 2>&1; then
        compopt -o filenames 2>/dev/null
    fi
    return 0
}

_pccli_words() {
    local cur="$1"
    local words="$2"
    COMPREPLY=( $(compgen -W "$words" -- "$cur") )
    return 0
}

# Set _PCCLI_CMD to the first subcommand appearing before the current word,
# or to the empty string for the legacy no-subcommand build invocation.
_pccli_detect_command() {
    local i word skip=0
    _PCCLI_CMD=""
    for ((i = 1; i < COMP_CWORD; i++)); do
        word="${COMP_WORDS[i]}"
        if [[ $skip -eq 1 ]]; then
            skip=0
            continue
        fi
        case "$word" in
            build|append|validate|list|show|help)
                _PCCLI_CMD="$word"
                return 0
                ;;
            --*=*)
                continue
                ;;
        esac
        case " ${_pccli_value_opts} " in
            *" ${word} "*)
                skip=1
                continue
                ;;
        esac
    done
    return 0
}

_pccli() {
    local cur prev cmd want_options=0
    COMPREPLY=()

    cur="${COMP_WORDS[COMP_CWORD]}"
    prev=""
    if (( COMP_CWORD > 0 )); then
        prev="${COMP_WORDS[COMP_CWORD - 1]}"
    fi

    _pccli_detect_command
    cmd="${_PCCLI_CMD}"

    # Complete the value of an option that takes an argument.
    if (( COMP_CWORD > 0 )); then
        case "$prev" in
            --ccd-cache)
                _pccli_complete_dirs "$cur"
                return 0
                ;;
            -o|--output|--manifest|-i|--input|--spec|--residue-file|--rotamers|--stereoisomers)
                _pccli_complete_files "$cur"
                return 0
                ;;
            -ss|--ss|--secondary-structure)
                _pccli_words "$cur" "l a b la lb"
                return 0
                ;;
            -cap|--cap)
                _pccli_words "$cur" "0 1 2 3 none ace_nme ace nme"
                return 0
                ;;
            --format|--output-format)
                case "$cmd" in
                    list)
                        _pccli_words "$cur" "table json csv"
                        ;;
                    validate|show)
                        _pccli_words "$cur" "text json"
                        ;;
                    *)
                        _pccli_words "$cur" "pdb mmcif"
                        ;;
                esac
                return 0
                ;;
            --input-format)
                _pccli_words "$cur" "pdb mmcif"
                return 0
                ;;
            --layout)
                _pccli_words "$cur" "x origin"
                return 0
                ;;
            --optimize)
                _pccli_words "$cur" "MMFF94 UFF"
                return 0
                ;;
            --terminus)
                _pccli_words "$cur" "C N"
                return 0
                ;;
            --source)
                _pccli_words "$cur" "all builtin custom ccd"
                return 0
                ;;
        esac
    fi

    # Complete options when the current word starts with a dash, or on an
    # empty word for commands that take no positional arguments.
    if [[ "$cur" == -* ]]; then
        want_options=1
    elif [[ -z "$cur" ]]; then
        case "$cmd" in
            build|append|list|show)
                want_options=1
                ;;
        esac
    fi

    if [[ $want_options -eq 1 ]]; then
        case "$cmd" in
            build)
                _pccli_words "$cur" "$_pccli_build_opts"
                ;;
            append)
                _pccli_words "$cur" "$_pccli_append_opts"
                ;;
            validate)
                _pccli_words "$cur" "$_pccli_validate_opts"
                ;;
            list)
                _pccli_words "$cur" "$_pccli_list_opts"
                ;;
            show)
                _pccli_words "$cur" "$_pccli_show_opts"
                ;;
            help)
                _pccli_words "$cur" "$_pccli_global_opts"
                ;;
            *)
                _pccli_words "$cur" "$_pccli_root_opts"
                ;;
        esac
        return 0
    fi

    # Positional arguments and subcommands.
    case "$cmd" in
        "")
            if (( COMP_CWORD == 1 )); then
                _pccli_words "$cur" "$_pccli_commands"
            fi
            return 0
            ;;
        help)
            _pccli_words "$cur" "$_pccli_commands"
            return 0
            ;;
        validate)
            _pccli_complete_files "$cur"
            return 0
            ;;
        *)
            return 0
            ;;
    esac
}

complete -F _pccli PCcli
