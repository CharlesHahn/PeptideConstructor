"""Format-aware structure input/output and sequence inference helpers.

This module contains pure helpers for detecting, parsing and serializing
peptide structures in PDB and mmCIF format, and for mapping an existing
structure chain back to PeptideConstructor residue tokens for header rewrite
or round-trip workflows. It intentionally contains no command-line logic, no
output-path policy and no manifest handling; callers (the CLI and
higher-level APIs) remain responsible for file writing, collision checks,
validation and metadata formatting.

Supported formats are listed in :data:`STRUCTURE_FORMATS` and are identified
by the canonical names ``"pdb"`` and ``"mmcif"``. Format aliases are accepted
for convenience (``.pdb``/``.ent`` for PDB and ``.cif``/``.mmcif`` for mmCIF,
case-insensitive).

Sequence inference (:func:`infer_sequence_tokens`) maps standard residues back
to uppercase/lowercase one-letter keys using CA chirality inferred from
coordinates (Gly always returns ``"G"`` because it has no heavy-atom chiral
center), and maps library/custom/resolved-CCD residues back to their
``ResidueSpec.key``. Caps are excluded by default and included in chain order
with ``include_caps=True``; :func:`infer_cap_info` and
:func:`infer_chain_metadata` provide terminal-cap and combined metadata for
header rewriting. Inference never fetches CCD components and never modifies
the structure. Resolving a non-standard residue whose PDB name requires the
built-in residue library (a library product or a CCD/catalog lookup that
falls through to the built-in library) propagates missing/corrupt built-in
data errors with the ``DATA_PATH`` context instead of masking them as an
unknown residue; standard residues and caps need no library lookup, and
resolved custom definitions or in-memory spec markers remain usable without
the built-in data file.

Metadata/header lines round-trip through both formats: for mmCIF they are
stored as leading ``#PCHEADER `` comment lines (see
:func:`structure_to_text` and :func:`read_structure_header_lines`). Residue
hetero flags are preserved as stored; this module intentionally provides no
opt-in HETATM rewrite policy for non-standard/custom/CCD residues or caps,
because PDB/mmCIF parsers mark HETATM residues hetero and current validation,
append and sequence-inference paths only recognize blank-hetero residues.
"""

import io
import math
import os
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import MMCIFIO, MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Structure import Structure

from .constants import BACKBONE_ATOM_NAMES, CAP_RESIDUES, THREE_TO_ONE

__all__ = [
    "MAX_COORDINATE_MAGNITUDE",
    "STRUCTURE_FORMATS",
    "format_from_path",
    "structure_format_description",
    "parse_structure",
    "structure_to_text",
    "read_pdb_header_lines",
    "read_structure_header_lines",
    "infer_sequence_tokens",
    "infer_cap_info",
    "infer_chain_metadata",
]

STRUCTURE_FORMATS = ("pdb", "mmcif")

# Safe magnitude limit (Angstrom) for explicit chain offsets/spacing and for
# mmCIF serialization checks.  PDB output is stricter because Biopython writes
# coordinates with ``%8.3f`` (range -999.999 .. 9999.999 after rounding).
MAX_COORDINATE_MAGNITUDE = 1_000_000.0
_PDB_COORDINATE_RANGE_TEXT = "-999.999 .. 9999.999"
_MMCIF_COORDINATE_RANGE_TEXT = "-1000000 .. 1000000"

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

# PDB-style header/preamble lines cannot be represented as native mmCIF
# categories by Bio.PDB's MMCIFIO. They are stored as leading mmCIF comment
# lines carrying a fixed, reserved prefix followed by the header line
# verbatim (including its line ending). Comments are ignored by MMCIFParser
# and by other mmCIF readers, and the prefix lets read helpers recover the
# exact metadata without mistaking ordinary mmCIF comments for headers.
_MMCIF_HEADER_COMMENT_PREFIX = "#PCHEADER "

# Backward-compatible aliases for the shared symbol tables in
# :mod:`PeptideConstructor.constants`.
_STANDARD_PDB_TO_ONE = THREE_TO_ONE
_CAP_RESIDUES = CAP_RESIDUES
_BACKBONE_ATOM_NAMES = BACKBONE_ATOM_NAMES
# Tetrahedral signed volume at CA is about 2.5 A^3 for proteinogenic
# residues; values below this threshold are treated as planar/ambiguous.
_CHIRALITY_VOLUME_EPSILON = 0.05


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
    message; parse failures (including empty files and files with no parsed
    models or atoms) raise ``ValueError`` with the path and format in the
    message.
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
        structure = parser.get_structure("structure", path_text)
    except OSError as error:
        raise OSError(
            "Could not read {} structure from {!r}: {}".format(
                description, path_text, error
            )
        ) from error
    except Exception as error:
        if str(error).strip().lower() == "empty file.":
            raise ValueError(
                "Could not parse {} structure from {!r}: no models or atoms "
                "were parsed (file is empty)".format(
                    description, path_text
                )
            ) from None
        raise ValueError(
            "Could not parse {} structure from {!r}: {}".format(
                description, path_text, error
            )
        ) from error
    _check_parsed_structure_content(structure, description, path_text)
    return structure


def _check_parsed_structure_content(
    structure: Structure, description: str, path_text: str
) -> None:
    """Reject empty/coordinate-less structures produced by permissive parsers."""
    models = list(structure.get_models())
    if not models:
        raise ValueError(
            "Could not parse {} structure from {!r}: no models or atoms were "
            "parsed (file contains no coordinate records)".format(
                description, path_text
            )
        )
    has_atoms = False
    for model in models:
        for chain in model.get_chains():
            for residue in chain.get_residues():
                for _atom in residue.get_atoms():
                    has_atoms = True
                    break
                if has_atoms:
                    break
            if has_atoms:
                break
        if has_atoms:
            break
    if not has_atoms:
        raise ValueError(
            "Could not parse {} structure from {!r}: no atoms were parsed "
            "(file contains no coordinate records)".format(
                description, path_text
            )
        )


def _normalize_header_lines(header_lines) -> List[str]:
    """Validate PDB header lines and ensure each ends with a newline.

    Strings are preserved verbatim apart from adding a terminating newline
    when missing. Embedded newlines, NUL/C0 control characters (other than
    tab), DEL (U+007F), all C1 control characters (U+0080-U+009F, including
    U+0085) and Unicode line separators (U+2028/U+2029) are rejected so a
    single entry cannot inject extra records; non-control Unicode characters
    above U+009F are preserved, and tab remains allowed. The same validation
    applies to PDB and mmCIF header lines.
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
        if any(
            (ord(character) < 0x20 and character != "\t")
            or 0x7F <= ord(character) <= 0x9F
            or character in ("\u2028", "\u2029")
            for character in body
        ):
            raise ValueError(
                "header_lines[{}] must not contain control characters "
                "(C0, DEL or C1) or Unicode line separators".format(index)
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
    represented by the mmCIF writer as native categories, so when
    ``header_lines`` is provided each validated header line is prepended as
    an mmCIF comment line ``"#PCHEADER " + line``; the header line's content
    and original line ending are preserved verbatim after the reserved
    comment prefix. mmCIF comments are ignored by ``MMCIFParser`` and
    ``parse_structure``, so parsing is unaffected, while
    :func:`read_structure_header_lines` and :func:`read_pdb_header_lines`
    recover the exact header lines by stripping the prefix. Header lines
    are validated with the same single-line/no-NUL/C0/DEL/C1/Unicode-line-
    separator rules for PDB and mmCIF; a line without a trailing newline
    receives ``\n`` as for PDB. When ``header_lines`` is ``None`` or empty,
    the mmCIF output is identical to the output without the argument.

    All atom coordinates are validated before serialization: they must be
    finite. PDB coordinates must fit Biopython's ``%8.3f`` fields after
    3-decimal rounding (``-999.999 <= coord <= 9999.999``) and otherwise a
    ``ValueError`` suggests mmCIF output or a smaller spacing/offset. mmCIF
    coordinates must have magnitude at most
    :data:`MAX_COORDINATE_MAGNITUDE` and convert to finite ``numpy.float32``.
    """
    if structure is None or not hasattr(structure, "get_models"):
        raise ValueError(
            "structure must be a Bio.PDB Structure-like object with "
            "get_models()"
        )
    canonical = _normalize_format(format)
    normalized_header = _normalize_header_lines(header_lines)
    _validate_structure_coordinates(structure, canonical)
    if canonical == "mmcif":
        header_prefix = "".join(
            _MMCIF_HEADER_COMMENT_PREFIX + line
            for line in normalized_header
        )
    else:
        header_prefix = "".join(normalized_header)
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


def _validate_structure_coordinates(
    structure: Structure, canonical: str
) -> None:
    """Reject non-finite or format-unrepresentable atom coordinates."""
    description = structure_format_description(canonical)
    try:
        for model in structure.get_models():
            model_label = getattr(model, "id", "?")
            for chain in model.get_chains():
                chain_label = getattr(chain, "id", "?")
                for residue in chain.get_residues():
                    residue_name = residue.get_resname().strip()
                    residue_id = residue.get_id()
                    if hasattr(residue, "get_unpacked_list"):
                        atoms = residue.get_unpacked_list()
                    else:
                        atoms = list(residue.get_atoms())
                    for atom in atoms:
                        atom_name = atom.get_name().strip()
                        raw_coord = atom.get_coord()
                        try:
                            coords = [
                                float(raw_coord[axis]) for axis in range(3)
                            ]
                        except (
                            IndexError,
                            TypeError,
                            ValueError,
                            OverflowError,
                        ) as error:
                            raise ValueError(
                                "Invalid coordinates for atom {!r} in "
                                "residue {!r} (id={!r}, chain={!r}, "
                                "model={})".format(
                                    atom_name,
                                    residue_name,
                                    residue_id,
                                    chain_label,
                                    model_label,
                                )
                            ) from error
                        for axis_name, value in zip(("x", "y", "z"), coords):
                            if not math.isfinite(value):
                                raise ValueError(
                                    "Refusing to serialize {} output: "
                                    "coordinate {}={!r} for atom {!r} in "
                                    "residue {!r} (id={!r}, chain={!r}, "
                                    "model={}) is not finite".format(
                                        description,
                                        axis_name,
                                        value,
                                        atom_name,
                                        residue_name,
                                        residue_id,
                                        chain_label,
                                        model_label,
                                    )
                                )
                            if canonical == "pdb":
                                if len("{:.3f}".format(value)) > 8:
                                    raise ValueError(
                                        "Refusing to serialize PDB output: "
                                        "coordinate {}={!r} for atom {!r} "
                                        "in residue {!r} (id={!r}, "
                                        "chain={!r}, model={}) does not fit "
                                        "the PDB %8.3f field ({} after "
                                        "3-decimal rounding); use mmCIF "
                                        "output or a smaller spacing/offset".format(
                                            axis_name,
                                            value,
                                            atom_name,
                                            residue_name,
                                            residue_id,
                                            chain_label,
                                            model_label,
                                            _PDB_COORDINATE_RANGE_TEXT,
                                        )
                                    )
                            else:
                                if abs(value) > MAX_COORDINATE_MAGNITUDE:
                                    raise ValueError(
                                        "Refusing to serialize mmCIF "
                                        "output: coordinate {}={!r} for "
                                        "atom {!r} in residue {!r} "
                                        "(id={!r}, chain={!r}, model={}) "
                                        "exceeds the safe magnitude range "
                                        "{}".format(
                                            axis_name,
                                            value,
                                            atom_name,
                                            residue_name,
                                            residue_id,
                                            chain_label,
                                            model_label,
                                            _MMCIF_COORDINATE_RANGE_TEXT,
                                        )
                                    )
                                with np.errstate(
                                    over="ignore", invalid="ignore"
                                ):
                                    converted = np.float32(value)
                                if not bool(np.isfinite(converted)):
                                    raise ValueError(
                                        "Refusing to serialize mmCIF "
                                        "output: coordinate {}={!r} for "
                                        "atom {!r} in residue {!r} "
                                        "(id={!r}, chain={!r}, model={}) "
                                        "is not representable as a finite "
                                        "float32".format(
                                            axis_name,
                                            value,
                                            atom_name,
                                            residue_name,
                                            residue_id,
                                            chain_label,
                                            model_label,
                                        )
                                    )
    except ValueError:
        raise
    except Exception as error:
        raise ValueError(
            "Could not validate coordinates for {} output: {}".format(
                description, error
            )
        ) from error


def _looks_like_mmcif(lines: Sequence[str]) -> bool:
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        return stripped.startswith(_MMCIF_KEYWORDS)
    return False


def _extract_mmcif_header_lines(raw_lines: Sequence[str]) -> List[str]:
    """Recover leading ``#PCHEADER `` mmCIF comment lines only.

    Header comments are recognized only before the first non-comment content
    (normally the ``data_`` block); ordinary comments and blank lines before
    that boundary are skipped.  Lines that merely look like ``#PCHEADER `` in
    the mmCIF body (for example inside a semicolon text field) are ignored.
    """
    prefix = _MMCIF_HEADER_COMMENT_PREFIX
    header_lines = []
    for line in raw_lines:
        if line.startswith(prefix):
            content = line[len(prefix):]
            if not content.endswith("\n"):
                content += "\n"
            header_lines.append(content)
            continue
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        break
    return header_lines


def _read_header_lines(path) -> List[str]:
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
    is_mmcif_suffix = suffix in (".cif", ".mmcif")
    try:
        with open(
            path_text,
            "r",
            encoding="utf-8",
            errors="strict",
            newline="",
        ) as handle:
            raw_lines = handle.readlines()
    except UnicodeDecodeError as error:
        raise ValueError(
            "Could not decode structure file {!r} as UTF-8 while reading "
            "header lines: {}".format(path_text, error)
        ) from error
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
    if is_mmcif_suffix or _looks_like_mmcif(raw_lines):
        return _extract_mmcif_header_lines(raw_lines)
    header_lines = []
    for line in raw_lines:
        record = line[:6].strip().upper()
        if record in _PDB_HEADER_END_RECORDS:
            break
        header_lines.append(line)
    return header_lines


def read_pdb_header_lines(path) -> List[str]:
    """Return metadata/header lines preserved in a PDB or mmCIF file.

    For PDB files, lines are returned verbatim (including their original
    line endings), starting at the beginning of the file and stopping at
    the first record whose name is one of ``ATOM``, ``HETATM``, ``MODEL``,
    ``TER``, ``END``, ``CONECT`` or ``MASTER``. Header/annotation records
    such as ``HEADER``, ``TITLE``, ``REMARK``, ``USER``, ``CRYST1`` and
    ``SEQRES`` are kept.

    For mmCIF files (judged by suffix or by content when the suffix is
    unknown), only leading ``#PCHEADER `` comment lines emitted by
    :func:`structure_to_text` for ``format="mmcif"`` and ``header_lines``
    (before the first non-comment mmCIF content, normally ``data_``) are
    returned with the comment prefix stripped; line endings are preserved
    and a missing final newline is normalized to ``\\n``. ``#PCHEADER``
    lines in the mmCIF body are ignored. Normal mmCIF files without preserved
    header comments return ``[]``. Empty files and files that begin with a
    PDB data record also return ``[]``. A missing file raises
    ``FileNotFoundError``, invalid UTF-8 raises ``ValueError`` naming the
    path, and unreadable files raise ``OSError`` with the path in the
    message.
    """
    return _read_header_lines(path)


def read_structure_header_lines(path) -> List[str]:
    """Return metadata/header lines for a PDB or mmCIF structure file.

    This format-aware helper uses the same detection and extraction rules as
    :func:`read_pdb_header_lines`: PDB preambles are returned verbatim
    (including original line endings), while leading mmCIF ``#PCHEADER ``
    comment lines written by :func:`structure_to_text(...,
    header_lines=...)` are returned with the comment prefix stripped and line
    endings preserved. Normal mmCIF files without preserved header comments
    return ``[]``; invalid UTF-8 raises ``ValueError`` naming the path. It is
    the recommended reader paired with :func:`structure_to_text` when
    metadata must round-trip through both PDB and mmCIF output.
    """
    return _read_header_lines(path)


# ---------------------------------------------------------------------------
# Sequence and cap inference
# ---------------------------------------------------------------------------


def _get_inference_chain(
    structure: Structure, model_id: int, chain_id: str
):
    """Return the requested chain with clear ValueError messages."""
    if structure is None or not hasattr(structure, "__getitem__"):
        raise ValueError(
            "structure must be a Bio.PDB Structure-like object"
        )
    try:
        model = structure[model_id]
    except (IndexError, KeyError, TypeError) as error:
        raise ValueError(
            "Model {} not found in the structure".format(model_id)
        ) from error
    try:
        chain = model[chain_id]
    except (IndexError, KeyError, TypeError) as error:
        try:
            available = [item.id for item in model.get_chains()]
        except Exception:
            available = []
        raise ValueError(
            "Chain {!r} not found in model {} (available chains: {})".format(
                chain_id, model_id, available
            )
        ) from error
    if not getattr(chain, "child_list", None):
        raise ValueError(
            "Chain {!r} in model {} contains no residues".format(
                chain_id, model_id
            )
        )
    return chain


def _residue_description(
    residue, chain_id: str, model_id: int
) -> str:
    return "residue {!r} (id={!r}, chain={!r}, model={})".format(
        residue.get_resname(), residue.get_id(), chain_id, model_id
    )


def _atom_coord_for_inference(
    atom, description: str
) -> Tuple[float, float, float]:
    try:
        raw = atom.get_coord() if hasattr(atom, "get_coord") else atom.coord
        if len(raw) != 3:
            raise ValueError("coordinate length is not 3")
        values = (
            float(raw[0]),
            float(raw[1]),
            float(raw[2]),
        )
    except (AttributeError, IndexError, OverflowError, TypeError, ValueError) as error:
        raise ValueError(
            "{} has invalid coordinates".format(description)
        ) from error
    if not all(math.isfinite(value) for value in values):
        raise ValueError(
            "{} has non-finite coordinates".format(description)
        )
    return values


def _residue_atom_coords(
    residue,
    atom_names: Sequence[str],
    residue_label: str,
) -> Dict[str, Tuple[float, float, float]]:
    missing = [name for name in atom_names if name not in residue]
    if missing:
        raise ValueError(
            "Cannot infer sequence token for {}: missing atom(s) {}".format(
                residue_label, ", ".join(missing)
            )
        )
    return {
        name: _atom_coord_for_inference(
            residue[name],
            "{} atom {}".format(residue_label, name),
        )
        for name in atom_names
    }


def _signed_volume(
    point_a: Sequence[float],
    point_b: Sequence[float],
    point_c: Sequence[float],
    point_d: Sequence[float],
) -> float:
    """Return ``dot(cross(b - a, c - a), d - a)`` without numpy."""
    b = (
        point_b[0] - point_a[0],
        point_b[1] - point_a[1],
        point_b[2] - point_a[2],
    )
    c = (
        point_c[0] - point_a[0],
        point_c[1] - point_a[1],
        point_c[2] - point_a[2],
    )
    d = (
        point_d[0] - point_a[0],
        point_d[1] - point_a[1],
        point_d[2] - point_a[2],
    )
    normal = (
        b[1] * c[2] - b[2] * c[1],
        b[2] * c[0] - b[0] * c[2],
        b[0] * c[1] - b[1] * c[0],
    )
    return float(normal[0] * d[0] + normal[1] * d[1] + normal[2] * d[2])


@lru_cache(maxsize=None)
def _l_chirality_sign() -> float:
    """Return the signed-volume sign of the builder's L-alanine."""
    from . import PeptideBuilder

    try:
        alanine_structure = PeptideBuilder.initialize_res("A")
        alanine = alanine_structure[0]["A"].child_list[0]
        coords = _residue_atom_coords(
            alanine,
            ("N", "CA", "C", "CB"),
            "reference L-alanine",
        )
    except (AttributeError, IndexError, KeyError, TypeError, ValueError) as error:
        raise ValueError(
            "Could not compute the L-alanine chirality reference: {}".format(
                error
            )
        ) from error
    volume = _signed_volume(
        coords["N"], coords["CA"], coords["C"], coords["CB"]
    )
    if (
        not math.isfinite(volume)
        or abs(volume) < _CHIRALITY_VOLUME_EPSILON
    ):
        raise ValueError(
            "Could not compute the L-alanine chirality reference: "
            "degenerate signed volume"
        )
    return 1.0 if volume > 0.0 else -1.0


def _chirality_from_coords(
    coords: Dict[str, Tuple[float, float, float]],
    residue_label: str,
) -> str:
    volume = _signed_volume(
        coords["N"], coords["CA"], coords["C"], coords["CB"]
    )
    if (
        not math.isfinite(volume)
        or abs(volume) < _CHIRALITY_VOLUME_EPSILON
    ):
        raise ValueError(
            "Cannot infer sequence token for {}: ambiguous CA chirality "
            "(signed volume {:.6g} A^3 is too close to zero)".format(
                residue_label, volume
            )
        )
    expected_l_sign = _l_chirality_sign()
    return "L" if volume * expected_l_sign > 0.0 else "D"


def _infer_standard_token(
    name: str,
    residue,
    residue_label: str,
) -> str:
    if name == "GLY":
        _residue_atom_coords(
            residue, _BACKBONE_ATOM_NAMES, residue_label
        )
        # Glycine has no heavy-atom chiral center; D-Gly and L-Gly are
        # indistinguishable from coordinates, so the default is "G".
        return "G"
    coords = _residue_atom_coords(
        residue,
        _BACKBONE_ATOM_NAMES + ("CB",),
        residue_label,
    )
    chirality = _chirality_from_coords(coords, residue_label)
    letter = _STANDARD_PDB_TO_ONE[name]
    return letter.upper() if chirality == "L" else letter.lower()


_LIBRARY_DATA_ERROR_MARKERS = (
    "Residue library data file not found at ",
    "Could not read residue library data from ",
    "Residue library data at ",
    "Unsupported residue library schema_version",
    "Residue library data is missing the ",
    "Residue library product entries must be mappings",
    "uses standard PDB name",
    "share PDB name",
)


def _is_library_data_error(error: BaseException) -> bool:
    """Return True when *error* was raised while loading built-in data.

    Missing data files surface as ``FileNotFoundError`` and corrupt/invalid
    data as ``ValueError``; catalog resolution wrappers may add their own
    message on top of either, so the cause/context chain is inspected as
    well as the message text.  This predicate lets callers that offer
    best-effort fallbacks (such as append validation/header rewriting)
    distinguish a built-in data load failure from a genuine unknown residue
    or geometry inference error.
    """
    seen = set()
    current: Optional[BaseException] = error
    while current is not None and id(current) not in seen:
        seen.add(id(current))
        if isinstance(current, FileNotFoundError):
            return True
        if isinstance(current, ValueError):
            text = str(current)
            if any(marker in text for marker in _LIBRARY_DATA_ERROR_MARKERS):
                return True
        current = current.__cause__ or current.__context__
    return False


def _resolve_spec_for_inference(
    residue,
    name: str,
    catalog,
):
    """Resolve a library/custom/resolved-CCD spec without network fetches.

    Genuine unknown PDB names return ``None`` so :func:`infer_sequence_tokens`
    can report an unknown residue.  Missing or corrupt built-in residue
    library data is not masked as unknown: ``FileNotFoundError`` and data
    load ``ValueError`` propagate with the ``DATA_PATH`` context (when the
    direct library lookup lacks a path in its message, it is added here).
    """
    spec = None
    if catalog is not None:
        lookup = getattr(catalog, "spec_for_pdb_name", None)
        if not callable(lookup):
            raise ValueError(
                "Residue catalog must provide spec_for_pdb_name(pdb_name)"
            )
        spec = lookup(name)
    else:
        from . import residue_library

        try:
            spec = residue_library.spec_for_pdb_name(name)
        except ValueError as error:
            path_text = _library_data_path_text(residue_library)
            if path_text in str(error):
                raise
            raise ValueError(
                "Could not read residue library data from {}: {}".format(
                    path_text, error
                )
            ) from error
    if spec is None:
        marker = getattr(
            residue, "_peptideconstructor_residue_spec", None
        )
        marker_name = getattr(marker, "pdb_name", None)
        marker_key = getattr(marker, "key", None)
        if (
            marker is not None
            and isinstance(marker_name, str)
            and marker_name.strip().upper() == name.upper()
            and isinstance(marker_key, str)
            and bool(marker_key)
        ):
            spec = marker
    return spec


def _library_data_path_text(residue_library) -> str:
    try:
        return str(residue_library.DATA_PATH)
    except Exception:
        return repr(getattr(residue_library, "DATA_PATH", "<unknown>"))


def _infer_spec_token(
    spec,
    residue,
    residue_label: str,
) -> str:
    key = getattr(spec, "key", None)
    if not isinstance(key, str) or not key:
        raise ValueError(
            "Cannot infer sequence token for {}: resolved residue spec "
            "has no valid key".format(residue_label)
        )
    coords = _residue_atom_coords(
        residue, _BACKBONE_ATOM_NAMES, residue_label
    )
    if "CB" in residue:
        coords["CB"] = _atom_coord_for_inference(
            residue["CB"],
            "{} atom CB".format(residue_label),
        )
        volume = _signed_volume(
            coords["N"], coords["CA"], coords["C"], coords["CB"]
        )
        if (
            not math.isfinite(volume)
            or abs(volume) < _CHIRALITY_VOLUME_EPSILON
        ):
            raise ValueError(
                "Cannot infer sequence token for {}: ambiguous CA "
                "chirality (signed volume {:.6g} A^3 is too close to "
                "zero)".format(residue_label, volume)
            )
        expected_chirality = getattr(spec, "chirality", None)
        if expected_chirality in ("L", "D"):
            expected_sign = (
                _l_chirality_sign()
                if expected_chirality == "L"
                else -_l_chirality_sign()
            )
            if volume * expected_sign <= 0.0:
                raise ValueError(
                    "Cannot infer sequence token for {}: CA chirality "
                    "does not match the {} configuration of residue "
                    "spec {!r}".format(
                        residue_label, expected_chirality, key
                    )
                )
    return key


def infer_sequence_tokens(
    structure: Structure,
    *,
    chain_id: str = "A",
    model_id: int = 0,
    catalog=None,
    include_caps: bool = False,
) -> List[str]:
    """Map a structure chain back to PeptideConstructor residue keys.

    Residues are inspected in chain order. Standard PDB residues map to their
    one-letter code in uppercase (L) or lowercase (D), decided from the signed
    volume at CA using ``N``, ``CA``, ``C`` and ``CB`` and the L-alanine
    chirality sign of the builder. Glycine has no heavy-atom chiral center,
    so ``GLY`` always maps to ``"G"`` regardless of whether it was built from
    ``"G"`` or ``"g"``. Built-in library products, custom residues and
    resolved catalog-backed CCD residues map to their ``ResidueSpec.key``
    (for example ``"S:phosphorylation"``, ``"custom:MYRES"`` or
    ``"ccd:SEP"``). Library aliases use their equivalent standard PDB name and
    therefore infer as the standard one-letter residue.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure containing the chain to inspect; it is never modified.
    chain_id : str, optional
        Chain to inspect (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    catalog : ResidueCatalog, optional
        Optional residue catalog used to recognize custom PDB names,
        catalog-resolved CCD PDB names, and to execute any cached auto lookup
        provided by the catalog. Without a catalog, standard residues, the
        built-in residue library and in-memory residue-spec markers are
        recognized. A custom or CCD residue reloaded from a file requires a
        catalog that resolves its PDB name; no CCD network fetch is attempted
        here.
    include_caps : bool, optional
        When False (default), ``ACE`` and ``NME`` caps are omitted from the
        returned list. When True, caps are included in chain order as
        ``"ACE"``/``"NME"``. Caps are recognized only with a blank hetero
        flag, matching built structures and :func:`validate_structure`.

    Returns
    -------
    list of str
        Residue tokens in chain order.

    Raises
    ------
    ValueError
        If the model or chain is missing or empty, if ``include_caps`` is
        not a bool, if a residue is hetero (non-blank hetero flag), unknown
        or unsupported, if a standard or spec residue is missing required
        backbone atoms (``N``, ``CA``, ``C``, ``O``) or, for a non-glycine
        standard residue or a spec residue carrying ``CB``, is missing
        ``CB`` or has non-finite coordinates, if CA chirality is ambiguous
        (signed volume magnitude below 0.05 A^3), if a spec residue's CA
        chirality contradicts its spec chirality, or if built-in residue
        library data needed to resolve a non-standard PDB name is
        corrupt/invalid (the message includes the data path). Error messages
        identify the residue name and residue ID. A missing built-in library
        data file raises ``FileNotFoundError`` naming the data path instead
        of being reported as an unknown residue.
    FileNotFoundError
        If resolving a non-standard residue requires the built-in residue
        library and its data file (``residue_library.DATA_PATH``) does not
        exist; the message includes the attempted path.
    """
    if not isinstance(include_caps, bool):
        raise ValueError(
            "include_caps must be a bool, got {}".format(
                type(include_caps).__name__
            )
        )
    chain = _get_inference_chain(structure, model_id, chain_id)
    tokens: List[str] = []
    for residue in chain.child_list:
        residue_id = residue.get_id()
        name = residue.get_resname().strip()
        label = _residue_description(residue, chain_id, model_id)
        if residue_id[0] != " ":
            raise ValueError(
                "Cannot infer sequence token for hetero {!r} "
                "(id={!r}, chain={!r}, model={}): only standard, library, "
                "custom and resolved CCD residues are supported".format(
                    name, residue_id, chain_id, model_id
                )
            )
        if name in _CAP_RESIDUES:
            if include_caps:
                tokens.append(name)
            continue
        if name in _STANDARD_PDB_TO_ONE:
            tokens.append(_infer_standard_token(name, residue, label))
            continue
        if not name:
            raise ValueError(
                "Cannot infer sequence token for unknown residue {!r} "
                "(id={!r}, chain={!r}, model={}): residue name is "
                "empty".format(name, residue_id, chain_id, model_id)
            )
        spec = _resolve_spec_for_inference(residue, name, catalog)
        if spec is None:
            raise ValueError(
                "Cannot infer sequence token for unknown residue {!r} "
                "(id={!r}, chain={!r}, model={}): not a standard amino "
                "acid, built-in library product, in-memory spec residue or "
                "catalog-resolved custom/CCD residue; pass a residue "
                "catalog that recognizes this PDB name".format(
                    name, residue_id, chain_id, model_id
                )
            )
        tokens.append(_infer_spec_token(spec, residue, label))
    return tokens


def infer_cap_info(
    structure: Structure,
    *,
    chain_id: str = "A",
    model_id: int = 0,
) -> Dict[str, object]:
    """Return terminal cap metadata for the requested chain and model.

    ACE/NME caps are recognized only when their residue hetero flag is blank
    (the same convention used by built structures and
    :func:`validate_structure`). The returned dictionary contains:

    ``n_cap``
        ``"ACE"`` when the chain's first residue is an ``ACE`` cap, else
        ``None``.
    ``c_cap``
        ``"NME"`` when the chain's last residue is an ``NME`` cap, else
        ``None``.
    ``caps``
        List of all ``ACE``/``NME`` cap names found in chain order.
    ``capped``
        Boolean, True when any cap residue is present.

    This helper inspects only the first/last residue names and cap flags; it
    does not validate residue geometry or infer sequence tokens. Use
    :func:`infer_sequence_tokens` or :func:`infer_chain_metadata` for that.
    """
    chain = _get_inference_chain(structure, model_id, chain_id)
    residues = list(chain.child_list)
    caps: List[str] = []
    for residue in residues:
        residue_id = residue.get_id()
        name = residue.get_resname().strip()
        if residue_id[0] == " " and name in _CAP_RESIDUES:
            caps.append(name)
    first = residues[0]
    last = residues[-1]
    first_name = first.get_resname().strip()
    last_name = last.get_resname().strip()
    n_cap = (
        "ACE"
        if first.get_id()[0] == " " and first_name == "ACE"
        else None
    )
    c_cap = (
        "NME"
        if last.get_id()[0] == " " and last_name == "NME"
        else None
    )
    return {
        "n_cap": n_cap,
        "c_cap": c_cap,
        "caps": caps,
        "capped": bool(caps),
    }


def infer_chain_metadata(
    structure: Structure,
    *,
    chain_id: str = "A",
    model_id: int = 0,
    catalog=None,
) -> Dict[str, object]:
    """Return sequence tokens and cap metadata for header rewriting.

    This convenience helper combines :func:`infer_sequence_tokens` (both
    without and with caps) and :func:`infer_cap_info` into one dictionary with
    keys ``model_id``, ``chain_id``, ``sequence_tokens`` (uncapped tokens),
    ``capped_tokens`` (tokens including ACE/NME in chain order), ``n_cap``,
    ``c_cap``, ``caps`` and ``capped``. Formatting into PDB header records
    remains the caller's responsibility.
    """
    sequence_tokens = infer_sequence_tokens(
        structure,
        chain_id=chain_id,
        model_id=model_id,
        catalog=catalog,
        include_caps=False,
    )
    capped_tokens = infer_sequence_tokens(
        structure,
        chain_id=chain_id,
        model_id=model_id,
        catalog=catalog,
        include_caps=True,
    )
    cap_info = infer_cap_info(
        structure, chain_id=chain_id, model_id=model_id
    )
    return {
        "model_id": model_id,
        "chain_id": chain_id,
        "sequence_tokens": sequence_tokens,
        "capped_tokens": capped_tokens,
        "n_cap": cap_info["n_cap"],
        "c_cap": cap_info["c_cap"],
        "caps": cap_info["caps"],
        "capped": cap_info["capped"],
    }
