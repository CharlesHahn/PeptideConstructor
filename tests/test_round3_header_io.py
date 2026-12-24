"""Round-3 regression tests for legacy header chain prefixes, built-in
library data error propagation, single-chain chains-style header rewriting,
alias preservation in header rewrite, and raw Residues wrap fallback.

All temporary files are created in auto-cleaned directories inside ``tests``.
"""

from __future__ import annotations

import contextlib
import io
import json
import tempfile
from pathlib import Path

import pytest

from PeptideConstructor import (
    PCcli,
    ResidueCatalog,
    build_multi_chain,
    residue_library,
    residue_catalog as residue_catalog_module,
    validate_structure,
)
from PeptideConstructor import io as pc_io
from PeptideConstructor.cli import append as append_module
from PeptideConstructor.cli import headers as headers_module
from PeptideConstructor.cli.append import (
    _original_header_alias_entries,
    _original_header_alternate_positions,
    _rewrite_header_lines,
)
from PeptideConstructor.cli.headers import (
    build_multi_chain_pdb_header,
    build_pdb_header,
    encode_chain_id,
    is_generated_user_line,
    merge_rewritten_header_lines,
    wrap_user_record,
)
from PeptideConstructor.cli.parse import parse_sequence_value


TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"
FIXTURE_ARGS = ["--ccd-cache", str(FIXTURES), "--ccd-offline"]
PRINTABLE_ASCII = [chr(code) for code in range(33, 127)]


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


def run_cli(argv):
    stdout = io.StringIO()
    stderr = io.StringIO()
    try:
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(
            stderr
        ):
            code = PCcli.main(list(argv))
    except SystemExit as exc:
        if exc.code is None:
            code = 0
        elif isinstance(exc.code, int):
            code = exc.code
        else:
            code = 1
    return code, stdout.getvalue(), stderr.getvalue()


def assert_clean_error(code, stdout, stderr, *substrings):
    assert code == 1, (code, stdout, stderr)
    assert stdout == ""
    assert stderr.startswith("error: ")
    assert "Traceback" not in stderr
    for text in substrings:
        assert text in stderr, (text, stderr)


def read_header_lines(path):
    return [
        line.rstrip("\r\n") for line in pc_io.read_pdb_header_lines(str(path))
    ]


def reconstruct_content(lines, prefix):
    fragments = []
    for line in lines:
        text = line.rstrip("\r\n")
        if not text.startswith(prefix):
            continue
        body = text[len(prefix):]
        if body.startswith("\\"):
            body = body[1:]
        if body.endswith("\\"):
            body = body[:-1]
        fragments.append(body)
    return "".join(fragments)


def generated_lines(lines):
    return [
        line
        for line in lines
        if is_generated_user_line(line)
        and not line.startswith("USER  generated at ")
    ]


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


@contextlib.contextmanager
def temporary_library_path(path):
    original = residue_library.DATA_PATH
    residue_library.DATA_PATH = path
    try:
        yield
    finally:
        residue_library.DATA_PATH = original
        residue_library._CATALOG = None
        residue_library._SPECS = None
        residue_library._PDB_NAME_MAP = None
        residue_library._LOADED_DATA_PATH_KEY = None
        residue_library._LOADED_DATA_PATH_TEXT = None
        residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()
        residue_catalog_module._BUILTIN_METADATA_CACHE.clear()


# ---------------------------------------------------------------------------
# F1: legacy raw single-character printable ASCII chain prefixes
# ---------------------------------------------------------------------------


def test_legacy_raw_chain_prefix_grammar_all_printable_ascii():
    for chain in PRINTABLE_ASCII:
        residues_single = (
            "USER  Residues : {}=1A-2K:fluorination-3K".format(chain)
        )
        residues_second = (
            "USER  Residues : A=1G-2A; {}=1A-2custom:MY-RES-3K".format(chain)
        )
        map_single = (
            "USER  Map : {}:3=K:fluorination("
            "Q1V,parent=K,method=fluorination,site=CB,"
            "stereoisomer=alternate)".format(chain)
        )
        map_first = (
            "USER  Map : {}:3=K:fluorination("
            "Q1V,parent=K,method=fluorination,site=CB,"
            "stereoisomer=alternate); B:3=ccd:SEP(SEP,parent=A,method=ccd)"
        ).format(chain)
        map_second = (
            "USER  Map : B:1=S:phosphorylation("
            "Q3W,parent=S,method=phosphorylation,site=OG); "
            "{}:2=custom:MY-RES(MYR,parent=K,method=custom); "
            "{}:3=N:deamidation(ASP,alias_of=D)"
        ).format(chain, chain)
        for line in (
            residues_single,
            residues_second,
            map_single,
            map_first,
            map_second,
        ):
            assert is_generated_user_line(line), (chain, line)

    custom_lines = [
        "USER  Sequence : custom user line",
        "USER  Residues : custom user line",
        "USER  Map : custom user line",
        "USER  Models : custom user line",
        "USER  generated at custom",
        "USER  CustomHeader : preserved value",
        "USER  Map : 1=foo; don't touch",
        "USER  Map : uorination,site=CB)",
    ]
    for line in custom_lines:
        assert not is_generated_user_line(line), line

    # Old marked continuation lines remain recognized, including a legacy raw
    # backslash chain entry start (recognized before marker interpretation).
    for line in (
        "USER  Residues : 2custom:LONG_TOKEN\\",
        "USER  Residues : \\TAIL_OF_TOKEN",
        "USER  Map : method=fluorination\\",
        "USER  Map : \\mmmmmmmm,site=OG)",
        "USER  Map : \\:2=K:fluorination("
        "Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)",
    ):
        assert is_generated_user_line(line), line


def test_original_header_parsers_legacy_raw_chain_prefixes_all_ascii():
    for chain in PRINTABLE_ASCII:
        first = (
            "USER  Map : {}:2=K:fluorination("
            "Q1V,parent=K,method=fluorination,site=CB,"
            "stereoisomer=alternate); "
            "B:1=S:phosphorylation("
            "Q3W,parent=S,method=phosphorylation,site=OG)"
        ).format(chain)
        second = (
            "USER  Map : B:1=S:phosphorylation("
            "Q3W,parent=S,method=phosphorylation,site=OG); "
            "{}:2=K:fluorination("
            "Q1V,parent=K,method=fluorination,site=CB,"
            "stereoisomer=alternate)"
        ).format(chain)
        assert _original_header_alternate_positions([first], chain) == [
            (2, "Q1V")
        ]
        assert _original_header_alternate_positions([second], chain) == [
            (2, "Q1V")
        ]
        alias_first = (
            "USER  Map : {}:2=N:deamidation(ASP,alias_of=D); "
            "B:1=S:phosphorylation("
            "Q3W,parent=S,method=phosphorylation,site=OG)"
        ).format(chain)
        alias_second = (
            "USER  Map : B:1=S:phosphorylation("
            "Q3W,parent=S,method=phosphorylation,site=OG); "
            "{}:2=N:deamidation(ASP,alias_of=D)"
        ).format(chain)
        expected_alias = [(2, "N:deamidation", "ASP", "D")]
        assert _original_header_alias_entries([alias_first], chain) == expected_alias
        assert _original_header_alias_entries([alias_second], chain) == expected_alias

    # Marked continuation lines still reconstruct across wrapped lines.
    wrapped = [
        "USER  Map : %3A:2=custom:LONG_ID(XXX,parent=K,\\",
        "USER  Map : \\method=custom,site=OG,\\",
        "USER  Map : \\stereoisomer=alternate); B:1=S:phosphorylation("
        "Q3W,parent=S,\\",
        "USER  Map : \\method=phosphorylation,site=OG)",
    ]
    assert _original_header_alternate_positions(wrapped, ":") == [
        (2, "XXX")
    ]
    assert _original_header_alternate_positions(wrapped, "B") == []

    # Leading backslash state: continuation only after an open line; a fresh
    # legacy raw backslash chain line keeps its chain prefix, while a legacy
    # backslash chain after another entry in the same line is also parsed.
    legacy_backslash = [
        "USER  Map : \\:2=K:fluorination("
        "Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ]
    assert _original_header_alternate_positions(
        legacy_backslash, "\\"
    ) == [(2, "Q1V")]
    wrapped_backslash = [
        "USER  Map : \\:2=custom:LONG_ID(XXX,parent=K,\\",
        "USER  Map : \\method=custom,site=OG,\\",
        "USER  Map : \\stereoisomer=alternate)",
    ]
    assert _original_header_alternate_positions(
        wrapped_backslash, "\\"
    ) == [(2, "XXX")]
    mixed_backslash = [
        "USER  Map : A:2=K:fluorination("
        "Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate); "
        "\\:2=K:fluorination("
        "Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)"
    ]
    assert _original_header_alternate_positions(
        mixed_backslash, "\\"
    ) == [(2, "Q1V")]
    assert _original_header_alternate_positions(
        mixed_backslash, "A"
    ) == [(2, "Q1V")]


def test_legacy_raw_headers_rewrite_all_ascii_via_api_helper():
    catalog = ResidueCatalog()
    parsed = parse_sequence_value(
        ["A", "K:fluorination", "K"], catalog
    )
    for chain in PRINTABLE_ASCII:
        structure = build_multi_chain(
            [
                {
                    "chain_id": chain,
                    "sequence": ["A", "K:fluorination", "K"],
                    "cap": 2,
                    "stereoisomers": {1: "alternate"},
                }
            ],
            catalog=catalog,
        )
        original = [
            "HEADER    ROUND3",
            "USER  CustomHeader : preserved value",
            "USER  Map : custom user line",
            "USER  Residues : custom user line",
            "USER  Map : uorination,site=CB)",
            "USER  Residues : {}=1ACE-2A-3K:fluorination-4K".format(chain),
            "USER  Map : {}:3=K:fluorination("
            "Q1V,parent=K,method=fluorination,site=CB,"
            "stereoisomer=alternate)".format(chain),
        ]
        rewritten = list(
            _rewrite_header_lines(
                structure, catalog, chain, 0, original
            )
        )
        for preserved in (
            "HEADER    ROUND3",
            "USER  CustomHeader : preserved value",
            "USER  Map : custom user line",
            "USER  Residues : custom user line",
            "USER  Map : uorination,site=CB)",
        ):
            assert preserved in rewritten, (chain, preserved, rewritten)
        encoded = encode_chain_id(chain)
        assert reconstruct_content(
            generated_lines(rewritten), "USER  Residues : "
        ) == "{}=1ACE-2A-3K:fluorination-4K".format(encoded)
        assert reconstruct_content(
            generated_lines(rewritten), "USER  Map : "
        ) == (
            "{}:3=K:fluorination("
            "Q1V,parent=K,method=fluorination,site=CB,"
            "stereoisomer=alternate)"
        ).format(encoded)
        if encoded != chain:
            assert (
                "USER  Residues : {}=1ACE-2A-3K:fluorination-4K".format(
                    chain
                )
                not in rewritten
            )
        expected_header = build_multi_chain_pdb_header(
            [
                {
                    "chain_id": chain,
                    "capped_sequence": [
                        "ACE",
                        "A",
                        "K:fluorination",
                        "K",
                    ],
                    "token_infos": parsed.tokens,
                    "cap": 2,
                    "stereoisomers": {1: "alternate"},
                }
            ],
            1,
        )
        assert generated_lines(rewritten) == generated_lines(
            expected_header.splitlines()
        )
        again = list(
            _rewrite_header_lines(
                structure, catalog, chain, 0, rewritten
            )
        )
        assert generated_lines(again) == generated_lines(rewritten)
        assert again.count("USER  CustomHeader : preserved value") == 1


@pytest.mark.parametrize(
    "chain", ["!", '"', "%", "\\", ";", "(", ")", ",", "=", "~", ":", "-"]
)
def test_cli_legacy_raw_rich_multi_chain_rewrite_matches_fresh(
    workdir, chain
):
    custom_file = workdir / "custom.json"
    write_json(
        custom_file,
        {
            "schema_version": 1,
            "residues": {
                "MYRES": {
                    "pdb_name": "MYR",
                    "parent": "K",
                    "chirality": "L",
                    "atoms": [],
                }
            },
        },
    )
    built = workdir / "built.pdb"
    rewritten = workdir / "rewritten.pdb"
    fresh = workdir / "fresh.pdb"
    spec = workdir / "spec.json"
    fresh_spec = workdir / "fresh.json"
    chains = [
        {
            "chain_id": "A",
            "residues": "A,N:deamidation,K:fluorination,K",
            "cap": 2,
            "stereoisomers": {"2": "alternate"},
        },
        {
            "chain_id": chain,
            "residues": "K:fluorination,G,ccd:SEP,custom:MYRES,A",
            "cap": 0,
            "stereoisomers": {"0": "alternate"},
        },
    ]
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": chains,
            "output": str(built),
            "validate": False,
        },
    )
    code, _out, err = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "--residue-file",
            str(custom_file),
        ]
        + FIXTURE_ARGS
    )
    assert code == 0, err
    encoded = encode_chain_id(chain)
    lines = built.read_text(encoding="utf-8").splitlines(keepends=True)
    atom_index = next(
        index
        for index, line in enumerate(lines)
        if line.startswith(("ATOM", "HETATM", "MODEL"))
    )
    header_lines = [
        line for line in lines[:atom_index] if line.startswith("USER")
    ]
    residues_content = reconstruct_content(
        header_lines, "USER  Residues : "
    )
    map_content = reconstruct_content(header_lines, "USER  Map : ")
    if encoded != chain:
        residues_content = residues_content.replace(
            encoded + "=", chain + "="
        ).replace(encoded + ":", chain + ":")
        map_content = map_content.replace(
            encoded + "=", chain + "="
        ).replace(encoded + ":", chain + ":")
    custom_header = (
        "HEADER    ROUND3\n"
        "USER  CustomHeader : preserved value\n"
        "USER  Map : custom user line\n"
        "USER  Residues : custom user line\n"
        "USER  Map : uorination,site=CB)\n"
    )
    legacy_header = (
        "USER  Residues : {}\nUSER  Map : {}\n".format(
            residues_content, map_content
        )
    )
    built.write_text(
        custom_header + legacy_header + "".join(lines[atom_index:]),
        encoding="utf-8",
    )
    input_text = built.read_text(encoding="utf-8")
    code, _out, err = run_cli(
        [
            "append",
            "-i",
            str(built),
            "-o",
            str(rewritten),
            "-s",
            "G",
            "--chain",
            "A",
            "--rewrite-header",
            "--residue-file",
            str(custom_file),
        ]
        + FIXTURE_ARGS
    )
    assert code == 0, err
    assert built.read_text(encoding="utf-8") == input_text
    output_lines = read_header_lines(rewritten)
    for preserved in (
        "HEADER    ROUND3",
        "USER  CustomHeader : preserved value",
        "USER  Map : custom user line",
        "USER  Residues : custom user line",
        "USER  Map : uorination,site=CB)",
    ):
        assert preserved in output_lines
    write_json(
        fresh_spec,
        {
            "schema_version": 1,
            "chains": [
                dict(chains[0], residues=chains[0]["residues"] + ",G"),
                chains[1],
            ],
            "output": str(fresh),
            "validate": False,
        },
    )
    code, _out, err = run_cli(
        [
            "build",
            "--spec",
            str(fresh_spec),
            "--residue-file",
            str(custom_file),
        ]
        + FIXTURE_ARGS
    )
    assert code == 0, err
    assert generated_lines(output_lines) == generated_lines(
        read_header_lines(fresh)
    )


# ---------------------------------------------------------------------------
# F3: missing/corrupt built-in library data must not be masked
# ---------------------------------------------------------------------------


def _missing_or_corrupt_library(workdir):
    missing = workdir / "missing_library.json"
    corrupt = workdir / "corrupt_library.json"
    corrupt.write_text("{not valid json", encoding="utf-8")
    return {
        "missing": (
            missing,
            FileNotFoundError,
            "Residue library data file not found",
        ),
        "corrupt": (
            corrupt,
            ValueError,
            "Could not read residue library data",
        ),
    }


def test_missing_or_corrupt_library_propagates_from_cli_and_api(workdir):
    ccd_pdb = workdir / "ccd.pdb"
    q3w_pdb = workdir / "q3w.pdb"
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,ccd:SEP,G",
            "-o",
            str(ccd_pdb),
            "--no-validate",
        ]
        + FIXTURE_ARGS
    )
    assert code == 0, err
    code, _out, err = run_cli(
        ["build", "-s", "S:phosphorylation,G", "-o", str(q3w_pdb), "--no-validate"]
    )
    assert code == 0, err

    for case, (library_path, error_type, detail) in (
        _missing_or_corrupt_library(workdir)
    ).items():
        for structure_name, pdb_path, extra_args in (
            ("ccd", ccd_pdb, FIXTURE_ARGS),
            ("library", q3w_pdb, []),
        ):
            original_text = pdb_path.read_text(encoding="utf-8")
            with temporary_library_path(library_path):
                # CLI validate must fail cleanly with the data path; no false
                # unsupported_residue warning and no stdout payload.
                code, stdout, stderr = run_cli(
                    ["validate", str(pdb_path)] + extra_args
                )
                assert_clean_error(
                    code, stdout, stderr, str(library_path), detail
                )
                assert "unsupported_residue" not in stderr

                # API validation and inference propagate the real load error.
                structure = pc_io.parse_structure(str(pdb_path))
                with pytest.raises(error_type) as excinfo:
                    validate_structure(structure)
                assert str(library_path) in str(excinfo.value)
                assert detail in str(excinfo.value)
                with pytest.raises(error_type) as excinfo:
                    validate_structure(
                        structure, catalog=ResidueCatalog()
                    )
                assert str(library_path) in str(excinfo.value)
                for catalog in (None, ResidueCatalog()):
                    with pytest.raises(error_type) as excinfo:
                        pc_io.infer_sequence_tokens(
                            structure, chain_id="A", catalog=catalog
                        )
                    assert str(library_path) in str(excinfo.value)
                    assert detail in str(excinfo.value)

                # append --rewrite-header is atomic: clean error, no output,
                # input unchanged, pre-existing output sentinel untouched.
                out_rewrite = workdir / "out_rewrite_{}_{}.pdb".format(
                    structure_name, case
                )
                code, stdout, stderr = run_cli(
                    [
                        "append",
                        "-i",
                        str(pdb_path),
                        "-o",
                        str(out_rewrite),
                        "-s",
                        "G",
                        "--rewrite-header",
                    ]
                    + extra_args
                )
                assert_clean_error(
                    code, stdout, stderr, str(library_path), detail
                )
                assert not out_rewrite.exists()
                assert pdb_path.read_text(encoding="utf-8") == original_text

                # append --validate is atomic too (no sequence-check skip note).
                out_validate = workdir / "out_validate_{}_{}.pdb".format(
                    structure_name, case
                )
                out_validate.write_text("SENTINEL", encoding="utf-8")
                code, stdout, stderr = run_cli(
                    [
                        "append",
                        "-i",
                        str(pdb_path),
                        "-o",
                        str(out_validate),
                        "-s",
                        "G",
                        "--validate",
                    ]
                    + extra_args
                )
                assert_clean_error(
                    code, stdout, stderr, str(library_path), detail
                )
                assert out_validate.read_text(encoding="utf-8") == "SENTINEL"
                assert "sequence identity check skipped" not in stderr
                assert pdb_path.read_text(encoding="utf-8") == original_text


def test_bad_library_schema_and_structure_errors_include_data_path(workdir):
    ccd_pdb = workdir / "ccd.pdb"
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,ccd:SEP,G",
            "-o",
            str(ccd_pdb),
            "--no-validate",
        ]
        + FIXTURE_ARGS
    )
    assert code == 0, err
    cases = {
        "wrong_schema": json.dumps(
            {
                "schema_version": 2,
                "parents": {},
                "methods": {},
                "products": {},
            }
        ),
        "bad_structure": json.dumps(
            {
                "schema_version": 1,
                "parents": [],
                "methods": {},
                "products": {},
            }
        ),
    }
    structure = pc_io.parse_structure(str(ccd_pdb))
    for name, text in cases.items():
        path = workdir / (name + ".json")
        path.write_text(text, encoding="utf-8")
        with temporary_library_path(path):
            for operation in (
                lambda: validate_structure(structure),
                lambda: pc_io.infer_sequence_tokens(
                    structure, chain_id="A"
                ),
            ):
                with pytest.raises(ValueError) as excinfo:
                    operation()
                assert str(path) in str(excinfo.value)
                assert "Could not read residue library data" in str(
                    excinfo.value
                )
            code, stdout, stderr = run_cli(
                ["validate", str(ccd_pdb)] + FIXTURE_ARGS
            )
            assert_clean_error(
                code,
                stdout,
                stderr,
                str(path),
                "Could not read residue library data",
            )


def test_standard_and_custom_full_still_work_without_library(
    workdir, monkeypatch
):
    standard_pdb = workdir / "standard.pdb"
    custom_pdb = workdir / "custom.pdb"
    full_file = workdir / "full.json"
    write_json(
        full_file,
        {
            "schema_version": 1,
            "residues": {
                "FULL": {
                    "pdb_name": "FUL",
                    "parent": "A",
                    "chirality": "L",
                    "atoms": [],
                }
            },
        },
    )
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "AK",
            "--cap",
            "2",
            "-o",
            str(standard_pdb),
            "--no-validate",
        ]
    )
    assert code == 0, err
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "custom:FULL,G",
            "--residue-file",
            str(full_file),
            "-o",
            str(custom_pdb),
            "--no-validate",
        ]
    )
    assert code == 0, err
    missing = workdir / "missing_library.json"
    corrupt = workdir / "corrupt_library.json"
    corrupt.write_text("{not valid json", encoding="utf-8")
    for kind, data_path in (("missing", missing), ("corrupt", corrupt)):
        with temporary_library_path(data_path):
            standard_structure = pc_io.parse_structure(
                str(standard_pdb)
            )
            assert validate_structure(standard_structure).ok
            assert pc_io.infer_sequence_tokens(
                standard_structure, chain_id="A"
            ) == ["A", "K"]
            code, stdout, stderr = run_cli(
                ["validate", str(standard_pdb)]
            )
            assert code == 0, stderr
            assert "Validation OK" in stdout
            out_rewrite = workdir / ("std_rewrite_" + kind + ".pdb")
            code, _out, err = run_cli(
                [
                    "append",
                    "-i",
                    str(standard_pdb),
                    "-o",
                    str(out_rewrite),
                    "-s",
                    "G",
                    "--rewrite-header",
                ]
            )
            assert code == 0, err
            assert reconstruct_content(
                read_header_lines(out_rewrite), "USER  Sequence : "
            ) == "1ACE-2A-3K-4G "
            out_validate = workdir / ("std_validate_" + kind + ".pdb")
            code, _out, err = run_cli(
                [
                    "append",
                    "-i",
                    str(standard_pdb),
                    "-o",
                    str(out_validate),
                    "-s",
                    "G",
                    "--validate",
                ]
            )
            assert code == 0, err
            assert out_validate.is_file()

            # Self-contained custom definitions stay usable offline.
            code, stdout, err = run_cli(
                [
                    "validate",
                    str(custom_pdb),
                    "--residue-file",
                    str(full_file),
                ]
            )
            assert code == 0, err
            assert "Validation OK" in stdout
            out_custom = workdir / ("custom_" + kind + ".pdb")
            code, _out, err = run_cli(
                [
                    "append",
                    "-i",
                    str(custom_pdb),
                    "-o",
                    str(out_custom),
                    "-s",
                    "G",
                    "--rewrite-header",
                    "--residue-file",
                    str(full_file),
                ]
            )
            assert code == 0, err
            assert reconstruct_content(
                read_header_lines(out_custom), "USER  Residues : "
            ) == "1custom:FULL-2G-3G"
            out_custom_validate = workdir / (
                "custom_validate_" + kind + ".pdb"
            )
            code, _out, err = run_cli(
                [
                    "append",
                    "-i",
                    str(custom_pdb),
                    "-o",
                    str(out_custom_validate),
                    "-s",
                    "G",
                    "--validate",
                    "--residue-file",
                    str(full_file),
                ]
            )
            assert code == 0, err
            assert out_custom_validate.is_file()


def test_present_library_ccd_and_library_validation_unchanged(workdir):
    for name, sequence, extra in (
        ("ccd", "A,ccd:SEP,G", FIXTURE_ARGS),
        ("library", "S:phosphorylation,G", []),
    ):
        pdb = workdir / (name + ".pdb")
        code, _out, err = run_cli(
            ["build", "-s", sequence, "-o", str(pdb), "--no-validate"]
            + extra
        )
        assert code == 0, err
        code, stdout, err = run_cli(["validate", str(pdb)] + extra)
        assert code == 0, err
        assert "Validation OK: 0 errors, 0 warnings" in stdout


# ---------------------------------------------------------------------------
# F4: single-chain chains-spec header style preservation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "chain,residues,cap,stereoisomers,added,terminus",
    [
        ("X", "A,K", 0, {}, "G", "C"),
        ("X", "A,K:fluorination,K", 2, {"1": "alternate"}, "G", "C"),
        ("%", "A,ccd:SEP,G", 0, {}, "G", "C"),
        ("\\", "A,ccd:SEP,G", 2, {}, "G", "C"),
        (";", "A,K:fluorination,K", 2, {"1": "alternate"}, "G", "C"),
        ("(", "A,N:deamidation,K", 0, {}, "G", "C"),
        ("X", "A,K", 3, {}, "G", "N"),
        ("\\", "A,K", 2, {}, "G", "C"),
    ],
)
def test_single_chain_chains_spec_rewrite_matches_fresh_build(
    workdir,
    chain,
    residues,
    cap,
    stereoisomers,
    added,
    terminus,
):
    built = workdir / "built.pdb"
    rewritten = workdir / "rewritten.pdb"
    fresh = workdir / "fresh.pdb"
    chain_entry = {
        "chain_id": chain,
        "residues": residues,
        "cap": cap,
    }
    if stereoisomers:
        chain_entry["stereoisomers"] = stereoisomers
    spec = write_json(
        workdir / "spec.json",
        {
            "schema_version": 1,
            "chains": [chain_entry],
            "output": str(built),
            "validate": False,
        },
    )
    code, _out, err = run_cli(
        ["build", "--spec", str(spec)] + FIXTURE_ARGS
    )
    assert code == 0, err
    code, _out, err = run_cli(
        [
            "append",
            "-i",
            str(built),
            "-o",
            str(rewritten),
            "-s",
            added,
            "--chain",
            chain,
            "--terminus",
            terminus,
            "--rewrite-header",
        ]
        + FIXTURE_ARGS
    )
    assert code == 0, err
    encoded = encode_chain_id(chain)
    output_lines = read_header_lines(rewritten)
    assert any(
        "USER  Residues : {}=".format(encoded) in line
        for line in output_lines
    )
    assert not any(
        line.startswith("USER  Sequence : ") for line in output_lines
    )
    rewritten_residues = reconstruct_content(
        generated_lines(output_lines), "USER  Residues : "
    )
    assert rewritten_residues.startswith(encoded + "=")
    map_content = reconstruct_content(
        generated_lines(output_lines), "USER  Map : "
    )
    if map_content:
        assert map_content.startswith(encoded + ":")
    # Fresh build of the final chain sequence (same chains style).
    if terminus == "C":
        final_residues = residues + "," + added
    else:
        final_residues = added + "," + residues
    fresh_entry = dict(chain_entry, residues=final_residues)
    fresh_spec = write_json(
        workdir / "fresh.json",
        {
            "schema_version": 1,
            "chains": [fresh_entry],
            "output": str(fresh),
            "validate": False,
        },
    )
    code, _out, err = run_cli(
        ["build", "--spec", str(fresh_spec)] + FIXTURE_ARGS
    )
    assert code == 0, err
    assert generated_lines(output_lines) == generated_lines(
        read_header_lines(fresh)
    )


def test_single_chain_chain_style_detection_via_api_helper():
    catalog = ResidueCatalog()
    structure = build_multi_chain(
        [
            {
                "chain_id": "X",
                "sequence": ["A", "K:fluorination", "K"],
                "cap": 2,
                "stereoisomers": {1: "alternate"},
            }
        ],
        catalog=catalog,
    )
    parsed = parse_sequence_value(
        ["A", "K:fluorination", "K"], catalog
    )
    original_text = build_multi_chain_pdb_header(
        [
            {
                "chain_id": "X",
                "capped_sequence": [
                    "ACE",
                    "A",
                    "K:fluorination",
                    "K",
                ],
                "token_infos": parsed.tokens,
                "cap": 2,
                "stereoisomers": {1: "alternate"},
            }
        ],
        1,
    )
    original_lines = original_text.splitlines()
    rewritten = list(
        _rewrite_header_lines(
            structure, catalog, "X", 0, original_lines
        )
    )
    assert generated_lines(rewritten) == generated_lines(original_lines)
    assert reconstruct_content(
        rewritten, "USER  Residues : "
    ).startswith("X=")
    # Plain single-chain build (non-chains style) stays unprefixed.
    plain = build_pdb_header(
        False, ["A", "K:fluorination", "K"], parsed.tokens, 0,
        stereoisomers={1: "alternate"},
    ).splitlines()
    plain_structure = build_multi_chain(
        [
            {
                "chain_id": "A",
                "sequence": ["A", "K:fluorination", "K"],
                "stereoisomers": {1: "alternate"},
            }
        ],
        catalog=catalog,
    )
    rewritten_plain = list(
        _rewrite_header_lines(
            plain_structure, catalog, "A", 0, plain
        )
    )
    assert generated_lines(rewritten_plain) == generated_lines(plain)
    assert reconstruct_content(
        rewritten_plain, "USER  Residues : "
    ).startswith("1A-")


# ---------------------------------------------------------------------------
# F5: alias preservation in header rewrite
# ---------------------------------------------------------------------------


def test_alias_rewrite_preserves_alias_and_matches_fresh_build(workdir):
    built = workdir / "alias.pdb"
    appended = workdir / "alias_appended.pdb"
    fresh = workdir / "alias_fresh.pdb"
    code, _out, err = run_cli(
        ["build", "-s", "A,N:deamidation,K", "-o", str(built), "--no-validate"]
    )
    assert code == 0, err
    assert reconstruct_content(
        read_header_lines(built), "USER  Residues : "
    ) == "1A-2N:deamidation-3K"
    assert reconstruct_content(
        read_header_lines(built), "USER  Map : "
    ) == "2=N:deamidation(ASP,alias_of=D)"
    code, _out, err = run_cli(
        [
            "append",
            "-i",
            str(built),
            "-o",
            str(appended),
            "-s",
            "G",
            "--rewrite-header",
        ]
    )
    assert code == 0, err
    output_lines = read_header_lines(appended)
    assert reconstruct_content(
        output_lines, "USER  Residues : "
    ) == "1A-2N:deamidation-3K-4G"
    assert reconstruct_content(
        output_lines, "USER  Map : "
    ) == "2=N:deamidation(ASP,alias_of=D)"
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,N:deamidation,K,G",
            "-o",
            str(fresh),
            "--no-validate",
        ]
    )
    assert code == 0, err
    assert generated_lines(output_lines) == generated_lines(
        read_header_lines(fresh)
    )

    # Appending another alias directly also matches a fresh build.
    appended2 = workdir / "alias_appended2.pdb"
    fresh2 = workdir / "alias_fresh2.pdb"
    code, _out, err = run_cli(
        [
            "append",
            "-i",
            str(appended),
            "-o",
            str(appended2),
            "-s",
            "N:deamidation",
            "--rewrite-header",
        ]
    )
    assert code == 0, err
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,N:deamidation,K,G,N:deamidation",
            "-o",
            str(fresh2),
            "--no-validate",
        ]
    )
    assert code == 0, err
    assert generated_lines(read_header_lines(appended2)) == generated_lines(
        read_header_lines(fresh2)
    )


def test_alias_rewrite_caps_insertion_wrapped_and_invalid_normalization(
    workdir,
):
    catalog = ResidueCatalog()
    # Caps offset and alias position survive rewrite and match fresh build.
    built_cap = workdir / "alias_cap.pdb"
    out_cap = workdir / "alias_cap_out.pdb"
    fresh_cap = workdir / "alias_cap_fresh.pdb"
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,N:deamidation,K",
            "--cap",
            "2",
            "-o",
            str(built_cap),
            "--no-validate",
        ]
    )
    assert code == 0, err
    assert reconstruct_content(
        read_header_lines(built_cap), "USER  Map : "
    ) == "3=N:deamidation(ASP,alias_of=D)"
    code, _out, err = run_cli(
        [
            "append",
            "-i",
            str(built_cap),
            "-o",
            str(out_cap),
            "-s",
            "G",
            "--rewrite-header",
        ]
    )
    assert code == 0, err
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,N:deamidation,K,G",
            "--cap",
            "2",
            "-o",
            str(fresh_cap),
            "--no-validate",
        ]
    )
    assert code == 0, err
    assert generated_lines(read_header_lines(out_cap)) == generated_lines(
        read_header_lines(fresh_cap)
    )

    # Insertion before the alias shifts its position and keeps the alias.
    built_ins = workdir / "alias_insert.pdb"
    out_ins = workdir / "alias_insert_out.pdb"
    fresh_ins = workdir / "alias_insert_fresh.pdb"
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,N:deamidation,K",
            "-o",
            str(built_ins),
            "--no-validate",
        ]
    )
    assert code == 0, err
    code, _out, err = run_cli(
        [
            "append",
            "-i",
            str(built_ins),
            "-o",
            str(out_ins),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--rewrite-header",
        ]
    )
    assert code == 0, err
    code, _out, err = run_cli(
        [
            "build",
            "-s",
            "A,G,N:deamidation,K",
            "-o",
            str(fresh_ins),
            "--no-validate",
        ]
    )
    assert code == 0, err
    assert generated_lines(read_header_lines(out_ins)) == generated_lines(
        read_header_lines(fresh_ins)
    )

    # Wrapped/backslash-continued alias entries are reconstructed by the API
    # helper even when the caller passes no original residue snapshot.
    structure = pc_io.parse_structure(str(built_ins))
    wrapped_alias_header = [
        "USER  Residues : 1A-2N:deamidation-3K",
        "USER  Map : 2=N:deamidation(ASP,\\",
        "USER  Map : \\alias_of=D)",
    ]
    rewritten = list(
        _rewrite_header_lines(
            structure, catalog, "A", 0, wrapped_alias_header
        )
    )
    assert reconstruct_content(
        rewritten, "USER  Residues : "
    ) == "1A-2N:deamidation-3K"
    assert reconstruct_content(
        rewritten, "USER  Map : "
    ) == "2=N:deamidation(ASP,alias_of=D)"

    # Invalid/stale alias annotations normalize to the inferred standard
    # token instead of failing or preserving a wrong alias.
    stale_header = [
        "USER  Residues : 1A-2N:deamidation-3K",
        "USER  Map : 2=N:deamidation(ASP,alias_of=wrong)",
    ]
    normalized = list(
        _rewrite_header_lines(
            structure, catalog, "A", 0, stale_header
        )
    )
    assert reconstruct_content(
        normalized, "USER  Sequence : "
    ) == "1A-2D-3K "


# ---------------------------------------------------------------------------
# F6/F8: raw fallback caveat and unmarked legacy fragments
# ---------------------------------------------------------------------------


def test_raw_wrap_user_record_custom_hyphen_suffix_and_docstring():
    content = "1custom:A-2B-3K"
    wide = [
        line.rstrip("\n")
        for line in wrap_user_record("Residues", content, ("-",), width=80)
    ]
    assert len(wide) == 1 and content in wide[0]
    assert reconstruct_content(wide, "USER  Residues : ") == content
    assert all(is_generated_user_line(line) for line in wide)

    narrow = [
        line.rstrip("\n")
        for line in wrap_user_record("Residues", content, ("-",), width=20)
    ]
    assert all(len(line) <= 20 for line in narrow)
    assert all(is_generated_user_line(line) for line in narrow)
    assert reconstruct_content(narrow, "USER  Residues : ") == content
    # The hyphenated custom ID is one atomic token; no physical line ends
    # with the old split custom prefix.
    assert not any("custom:A-" in line for line in narrow)

    standard = [
        line.rstrip("\n")
        for line in wrap_user_record("Residues", "1A-2K-3G", ("-",), width=20)
    ]
    assert all(is_generated_user_line(line) for line in standard)
    assert reconstruct_content(standard, "USER  Residues : ") == "1A-2K-3G"

    doc = wrap_user_record.__doc__ or ""
    assert "ambiguous" in doc
    assert "best-effort" in doc
    assert "custom:" in doc
    assert "unmarked" in (append_module.__doc__ or "").lower()
    assert "unmarked" in (headers_module.__doc__ or "").lower()


def test_unmarked_legacy_fragment_and_custom_lines_are_preserved():
    original = [
        "HEADER    ROUND3",
        "USER  CustomHeader : preserved value",
        "USER  Map : custom user line",
        "USER  Map : uorination,site=CB)",
        "USER  Residues : custom user line",
        "USER  Sequence : custom user line",
        "USER  Map : %21:3=K:fluorination("
        "Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)",
        "USER  generated at 2020-01-01 00:00:00 ",
    ]
    merged = merge_rewritten_header_lines(
        original, ["USER  Residues : X=1A"]
    )
    assert merged == original[:6] + ["USER  Residues : X=1A"]
    for line in original[1:6]:
        assert not is_generated_user_line(line)


def test_original_header_map_records_do_not_strip_raw_backslash_entry():
    # A raw backslash chain entry on a new line is not a continuation marker;
    # an actual continuation line following an open trailing backslash is.
    lines = [
        "USER  Map : \\:2=K:fluorination("
        "Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate)",
    ]
    assert _original_header_alternate_positions(lines, "\\") == [
        (2, "Q1V")
    ]
    opened = [
        "USER  Map : %3A:1=custom:LONG_ID(XXX,parent=K,\\",
        "USER  Map : \\method=custom,stereoisomer=alternate)",
    ]
    assert _original_header_alternate_positions(opened, ":") == [
        (1, "XXX")
    ]
