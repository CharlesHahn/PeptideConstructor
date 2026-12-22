"""Format-aware structure input/output helpers.

This module contains pure helpers for detecting, parsing and serializing
peptide structures in PDB and mmCIF format. It intentionally contains no
command-line logic, no output-path policy and no manifest handling; callers
(the CLI and higher-level APIs) remain responsible for file writing,
collision checks, validation and metadata.

Supported formats are listed in :data:`STRUCTURE_FORMATS` and are identified
by the canonical names ``"pdb"`` and ``"mmcif"``. Format aliases are accepted
for convenience (``.pdb``/``.ent`` for PDB and ``.cif``/``.mmcif`` for mmCIF,
case-insensitive).
"""

import io
import os
from typing import List, Optional, Sequence

from Bio.PDB import MMCIFIO, MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Structure import Structure

__all__ = [
    "STRUCTURE_FORMATS",
    "format_from_path",
    "structure_format_description",
    "parse_structure",
    "structure_to_text",
    "read_pdb_header_lines",
]

STRUCTURE_FORMATS = ("pdb", "mmcif")

_FORMAT_ALIASES = {
    "pdb": "pdb",
    ".pdb": "pdb",
    "ent": "pdb",
    ".ent": "pdb",
    "mmcif": "mmcif",
    ".mmcif": "mmcif",
    "cif": "mmcif",
    ".cif": "mmcif",
}

_FORMAT_DESCRIPTIONS = {
    "pdb": "PDB",
    "mmcif": "mmCIF",
}

# A PDB preamble ends at the first coordinate, connectivity, model or
# termination record. Header records such as HEADER, TITLE, REMARK, USER,
# CRYST1 and SEQRES are kept verbatim.
_PDB_HEADER_END_RECORDS = frozenset(
    ("ATOM", "HETATM", "MODEL", "TER", "END", "CONECT", "MASTER")
)

_MMCIF_KEYWORDS = ("data_", "_", "loop_", "save_")


def _normalize_path(path, what: str = "Structure path") -> str:
    try:
        text = os.fspath(path)
    except TypeError as error:
        raise ValueError(
            "{} must be a string or path-like object, got {}".format(
                what, type(path).__name__
            )
        ) from error
    if not isinstance(text, str):
        raise ValueError(
            "{} must be a string path, got {}".format(
                what, type(text).__name__
            )
        )
    if not text.strip():
        raise ValueError("{} must not be empty".format(what))
    return text


def _normalize_format(format_value, *, label: str = "format") -> str:
    if not isinstance(format_value, str):
        raise ValueError(
            "{} must be a string ('pdb' or 'mmcif'), got {}".format(
                label, type(format_value).__name__
            )
        )
    key = format_value.strip().lower()
    if key not in _FORMAT_ALIASES:
        raise ValueError(
            "Unsupported structure {} {!r}; supported formats: 'pdb' "
            "(aliases: '.pdb', 'ent', '.ent') and 'mmcif' (aliases: "
            "'cif', '.cif', '.mmcif')".format(label, format_value)
        )
    return _FORMAT_ALIASES[key]


def format_from_path(path, explicit=None) -> str:
    """Return the canonical structure format for ``path``.

    An explicit format always wins over path inference. ``explicit`` is
    matched case-insensitively and accepts the canonical names ``"pdb"`` and
    ``"mmcif"`` as well as the aliases ``.pdb``/``ent``/``.ent`` and
    ``cif``/``.cif``/``.mmcif``. When ``explicit`` is None, the path suffix is
    used: ``.cif``/``.mmcif`` map to ``"mmcif"`` and ``.pdb``/``.ent`` map to
    ``"pdb"``. Unknown or missing suffixes raise ``ValueError`` with a hint to
    pass ``format`` explicitly; no content sniffing is performed here.
    """
    path_text = _normalize_path(path)
    if explicit is not None:
        return _normalize_format(explicit, label="explicit format")
    suffix = os.path.splitext(path_text)[1].lower()
    if suffix in _FORMAT_ALIASES:
        return _FORMAT_ALIASES[suffix]
    raise ValueError(
        "Cannot infer structure format from path {!r}: expected a .pdb, "
        ".ent, .cif or .mmcif suffix; pass format explicitly ('pdb' or "
        "'mmcif')".format(path_text)
    )


def structure_format_description(format="pdb") -> str:
    """Return the display name (``"PDB"`` or ``"mmCIF"``) of a format."""
    canonical = _normalize_format(format)
    return _FORMAT_DESCRIPTIONS[canonical]


def parse_structure(path, format=None) -> Structure:
    """Parse a PDB or mmCIF file into a ``Bio.PDB.Structure.Structure``.

    ``format`` may be omitted to infer the format from the path suffix (see
    :func:`format_from_path`); an unknown suffix therefore requires an
    explicit ``format``. Parsing happens on a fresh structure and never
    mutates existing objects. Missing files raise ``FileNotFoundError``;
    unreadable files raise ``OSError`` with the path and format in the
    message; parse failures raise ``ValueError`` with the path and format in
    the message.
    """
    path_text = _normalize_path(path)
    canonical = format_from_path(path_text, explicit=format)
    if not os.path.exists(path_text):
        raise FileNotFoundError(
            "Structure file not found: {!r}".format(path_text)
        )
    if not os.path.isfile(path_text):
        raise ValueError(
            "Structure path is not a regular file: {!r}".format(path_text)
        )
    description = structure_format_description(canonical)
    parser_class = MMCIFParser if canonical == "mmcif" else PDBParser
    try:
        parser = parser_class(QUIET=True)
        return parser.get_structure("structure", path_text)
    except OSError as error:
        raise OSError(
            "Could not read {} structure from {!r}: {}".format(
                description, path_text, error
            )
        ) from error
    except Exception as error:
        raise ValueError(
            "Could not parse {} structure from {!r}: {}".format(
                description, path_text, error
            )
        ) from error


def _normalize_header_lines(header_lines) -> List[str]:
    """Validate PDB header lines and ensure each ends with a newline.

    Strings are preserved verbatim apart from adding a terminating newline
    when missing. Embedded newlines and NUL characters are rejected so a
    single entry cannot inject extra records.
    """
    if header_lines is None:
        return []
    if isinstance(header_lines, (str, bytes)) or not isinstance(
        header_lines, (list, tuple)
    ):
        raise ValueError(
            "header_lines must be a list or tuple of strings, or None"
        )
    normalized = []
    for index, line in enumerate(header_lines):
        if not isinstance(line, str):
            raise ValueError(
                "header_lines[{}] must be a string, got {}".format(
                    index, type(line).__name__
                )
            )
        if "\x00" in line:
            raise ValueError(
                "header_lines[{}] must not contain a NUL character".format(
                    index
                )
            )
        if line.endswith("\r\n"):
            body = line[:-2]
            ending = "\r\n"
        elif line.endswith("\n"):
            body = line[:-1]
            ending = "\n"
        else:
            body = line
            ending = "\n"
        if "\n" in body or "\r" in body:
            raise ValueError(
                "header_lines[{}] must be a single line without embedded "
                "newlines".format(index)
            )
        normalized.append(body + ending)
    return normalized


def structure_to_text(
    structure: Structure,
    format: str = "pdb",
    header_lines: Optional[Sequence[str]] = None,
) -> str:
    """Serialize ``structure`` to PDB or mmCIF text.

    PDB output is produced with :class:`Bio.PDB.PDBIO` into a ``StringIO``
    buffer. When ``header_lines`` is provided, those lines are validated with
    :func:`_normalize_header_lines` and prepended verbatim (each line is
    guaranteed to end with a newline) before the PDB coordinate records.
    Callers are responsible for validating any metadata they place in header
    lines beyond the single-line/no-NUL checks performed here.

    mmCIF output is produced with :class:`Bio.PDB.MMCIFIO` into a
    ``StringIO`` buffer. PDB ``USER``/``REMARK`` header lines cannot be
    represented by the mmCIF writer, so ``header_lines`` is ignored for
    mmCIF output; callers that need to record generation metadata should
    write it to their manifest instead.
    """
    if structure is None or not hasattr(structure, "get_models"):
        raise ValueError(
            "structure must be a Bio.PDB Structure-like object with "
            "get_models()"
        )
    canonical = _normalize_format(format)
    if canonical == "mmcif":
        header_prefix = ""
    else:
        header_prefix = "".join(_normalize_header_lines(header_lines))
    description = structure_format_description(canonical)
    buffer = io.StringIO()
    try:
        if canonical == "mmcif":
            writer = MMCIFIO()
            writer.set_structure(structure)
            writer.save(buffer)
        else:
            writer = PDBIO()
            writer.set_structure(structure)
            writer.save(buffer)
        body = buffer.getvalue()
    except Exception as error:
        raise ValueError(
            "Could not serialize structure as {}: {}".format(
                description, error
            )
        ) from error
    if not isinstance(body, str):
        raise ValueError(
            "Could not serialize structure as {}: writer did not return "
            "text".format(description)
        )
    return header_prefix + body


def _looks_like_mmcif(lines: Sequence[str]) -> bool:
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        return stripped.startswith(_MMCIF_KEYWORDS)
    return False


def read_pdb_header_lines(path) -> List[str]:
    """Return the PDB preamble lines that precede the first data record.

    Lines are returned verbatim (including their original line endings),
    starting at the beginning of the file and stopping at the first record
    whose name is one of ``ATOM``, ``HETATM``, ``MODEL``, ``TER``, ``END``,
    ``CONECT`` or ``MASTER``. Header/annotation records such as ``HEADER``,
    ``TITLE``, ``REMARK``, ``USER``, ``CRYST1`` and ``SEQRES`` are kept.

    Empty files, mmCIF files (judged by suffix or by content when the suffix
    is unknown) and files that begin with a data record return ``[]``. A
    missing file raises ``FileNotFoundError`` and unreadable files raise
    ``OSError`` with the path in the message.
    """
    path_text = _normalize_path(path)
    if not os.path.exists(path_text):
        raise FileNotFoundError(
            "Structure file not found: {!r}".format(path_text)
        )
    if not os.path.isfile(path_text):
        raise ValueError(
            "Structure path is not a regular file: {!r}".format(path_text)
        )
    suffix = os.path.splitext(path_text)[1].lower()
    if suffix in (".cif", ".mmcif"):
        return []
    try:
        with open(
            path_text,
            "r",
            encoding="utf-8",
            errors="replace",
            newline="",
        ) as handle:
            raw_lines = handle.readlines()
    except OSError as error:
        raise OSError(
            "Could not read structure file {!r} for header lines: {}".format(
                path_text, error
            )
        ) from error
    if not raw_lines:
        return []
    if not any(line.strip() for line in raw_lines):
        return []
    if _looks_like_mmcif(raw_lines):
        return []
    header_lines = []
    for line in raw_lines:
        record = line[:6].strip().upper()
        if record in _PDB_HEADER_END_RECORDS:
            break
        header_lines.append(line)
    return header_lines
