"""Runtime provider for wwPDB Chemical Component Dictionary (CCD) residues.

The provider turns a real wwPDB CCD CIF file for a peptide-like component into
a :class:`~PeptideConstructor.residue_spec.ResidueSpec` that can be built with
the standard PeptideConstructor machinery. It is deliberately strict about the
supported subset of CCD components:

* Standard peptide backbone atoms ``N``, ``CA``, ``C`` and ``O`` are required
  with heavy elements N, C, C and O and standard backbone bonds N-CA, CA-C and
  C-O.
* ``OXT`` and all hydrogens (elements H, D, T and isotopes such as 1H/2H/3H)
  are skipped and recorded in the provenance ``skipped_atoms`` fields.
* Every other heavy atom must be connected to the peptide backbone, have a
  PDB-style atom name matching ``^[A-Z][A-Z0-9]{0,3}$`` and a valid heavy
  element symbol. Disconnected heavy fragments and unsupported names are
  rejected with a clear ``ValueError``.
* The component must have a chiral ``CA``: a non-backbone heavy atom bonded to
  ``CA`` (preferring ``CB``, otherwise the nearest bonded heavy neighbour) must
  exist and the signed volume of ``N-CA-C-<neighbour>`` relative to the
  builder's standard L-alanine frame must exceed a small achirality threshold.
  The inferred configuration selects ``parent="A"`` (L) or ``parent="a"`` (D).
* ``_chem_comp_atom.charge``, ``_chem_comp_atom.pdbx_leaving_atom_flag``,
  ``_chem_comp_bond.value_order`` and ``_chem_comp_bond.pdbx_aromatic_flag``
  are parsed into JSON-safe :class:`CCDAtom`/:class:`CCDBond` metadata and a
  provenance ``chem_comp_metadata`` summary. These are parsed metadata only;
  no protonation, tautomer or full charge model is applied.
* Rotatable side-chain dihedrals are inferred deterministically from acyclic
  single bonds in the selected heavy-atom graph (ring bridges only, excluding
  non-single/aromatic bonds and terminal-axis bonds whose rotation would not
  move a heavy atom). They are stored on
  ``ResidueSpec.rotamer_dihedrals`` and summarized in provenance
  ``rotamers``.

Coordinate and backbone policy
------------------------------
CCD backbone internal geometry is never used. The CCD ideal heavy-atom
Cartesian coordinates (``pdbx_model_Cartn_x_ideal`` / ``y`` / ``z``) are
rigidly aligned to the builder's standard parent backbone by a proper-rotation
Kabsch fit on ``N``, ``CA`` and ``C``. The builder's standard ``O`` position
(``Geometry.geometry(parent)`` via ``PeptideBuilder.initialize_res``) is used
only as a placement reference when selected; CCD ``O`` is not aligned and is
never used to place side-chain atoms. The aligned CCD side-chain coordinates
are converted to ordered internal coordinates by a BFS spanning tree rooted at
the already placed backbone atoms ``CA``, ``N``, ``C`` and ``O``. Every atom
reference triple consists of three distinct, already placed, non-collinear
atoms with the parent atom at ``refs[2]``; lengths, angles and dihedrals use
the exact convention of :func:`PeptideConstructor.PeptideBuilder.calculateCoordinates`.
Values are rounded to 6 decimal places and checked against the catalog ranges
(length [0.5, 3.5] Angstrom, angle [30, 180] degrees, dihedral [-360, 360]
degrees). Every generated spec is reconstructed through
``PeptideBuilder.initialize_res(SpecGeo(spec, geometry(parent)))`` and must
reproduce each aligned CCD side-chain atom within ``1e-3`` Angstrom. No
approximate, fabricated or fallback geometry is ever produced.

Heavy-atom geometry sanity
--------------------------
Before side-chain conversion (after connectivity and backbone chirality/
alignment validation), the parsed ``_chem_comp_bond`` heavy-atom graph is
checked against the CIF ideal coordinates. Heavy-atom bonds (all non-hydrogen
atoms with ideal coordinates, including ``OXT`` when its ideal coordinates
are present) must have lengths within ``[0.65, 1.25]`` times the sum of
Cordero covalent radii (a conservative 1.5 Angstrom fallback is used for
elements outside the table), and heavy-atom bond angles at centres with at
least two heavy neighbours must be at least ``75`` degrees (``50`` degrees is
allowed only when the two neighbours are themselves bonded, i.e. a closed
three-membered ring). Real peptide-like CCD fixtures/components span about
0.83-1.02 times the covalent-radii sum and 95-134 degrees. Malformed or
hostile side-chain geometry therefore raises a clear ``ValueError`` naming
the component, cache path/source, offending atoms and expected bounds before
any cache write.

The parsed CCD ``N``, ``CA`` and ``C`` coordinates must form a non-degenerate
triangle before chirality inference: every pairwise distance must be at least
``0.5`` Angstrom and the triangle area must be at least ``0.1`` Angstrom^2
(so coincident or collinear backbones are rejected instead of producing a
meaningless chirality/alignment). After chirality inference, the proper-rotation
Kabsch RMSD of the aligned ``N``/``CA``/``C`` triangle to the selected parent
builder frame must be at most ``0.25`` Angstrom (real wwPDB CCD peptide-like
fixtures align at about 0.011-0.015 Angstrom); more distorted backbones are
rejected as unsupported rather than silently accepted with poor geometry.

Cache and offline policy
------------------------
The cache directory is resolved in this order:

1. explicit ``cache_dir`` passed to :class:`CCDProvider`;
2. environment variable ``PEPTIDECONSTRUCTOR_CCD_CACHE`` when non-empty;
3. the platform user cache directory:
   ``$XDG_CACHE_HOME/PeptideConstructor/ccd`` if ``XDG_CACHE_HOME`` is set,
   otherwise ``~/.cache/PeptideConstructor/ccd`` on POSIX,
   ``~/Library/Caches/PeptideConstructor/ccd`` on macOS and
   ``%LOCALAPPDATA%/PeptideConstructor/ccd`` on Windows.

CIF files live at ``<cache_dir>/<ID>.cif``. Existing cache files are always
read offline-first and never overwritten. When a file is absent and
``offline=False``, ``https://files.rcsb.org/ligands/view/<ID>.cif`` is fetched
and validated before the cache file is written atomically (unique temporary
file in the cache directory created with mode 0o666 subject to the process
umask, followed by ``os.replace``; failed writes leave no temporary file). A
malformed or unsupported cached CIF raises a clear ``ValueError`` naming the
component and cache path and is not repaired or re-fetched silently. With
``offline=True`` no network request is ever made; a missing cache file raises
``FileNotFoundError`` with the component ID, cache path and a hint.
An existing cache path that is not a directory is rejected by
:class:`CCDProvider` construction with a clear ``ValueError`` naming the path;
a missing cache directory remains allowed and is created lazily only when a
fetched CIF is written.
:meth:`CCDProvider.resolve_cached_spec` resolves strictly from cache or
in-memory results and never accesses the network regardless of ``offline``.
:meth:`CCDProvider.list_cached_ids` lists valid ``<ID>.cif`` cache names
without parsing, fetching or creating the cache directory.

Component IDs are normalized by stripping surrounding whitespace and
uppercasing to exactly three ASCII alphanumeric characters ``[A-Z0-9]``.
An optional lowercase ``ccd:`` key prefix is accepted by
:func:`normalize_ccd_id` and the provider helpers.

Provenance
----------
Every resolved spec carries a JSON-safe ``provenance`` dictionary with
``mode="ccd"``, component ID/name/formula/type, source URL, cache path and
status (``"fetched"`` or ``"cache_hit"``), the offline flag, UTC retrieval
timestamp/date, SHA-256 of the CIF bytes, skipped atoms, backbone alignment
policy, chirality method, numeric rounding/verification policy, parsed
chemical metadata summary, rotamer inference summary and notes.
For cached components (``cache_status="cache_hit"``) the retrieval
timestamp/date is the cache file modification time in UTC and
``retrieved_at_source`` is ``"cache_file_mtime"``; for newly fetched
components it is the actual fetch time and ``retrieved_at_source`` is
``"fetch_time"``.
"""

import copy
import hashlib
import math
import os
import re
import sys
import urllib.error
import urllib.request
from collections import deque
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from .constants import BACKBONE_ATOM_NAMES
from .Geometry import geometry
from .residue_spec import (
    AtomSpec,
    ResidueSpec,
    SpecGeo,
    normalize_rotamer_dihedrals,
)

__all__ = [
    "CCDAtom",
    "CCDBond",
    "CCDComponent",
    "CCDProvider",
    "CCD_CACHE_ENV_VAR",
    "CCD_SOURCE_URL_TEMPLATE",
    "normalize_ccd_id",
]

CCD_CACHE_ENV_VAR = "PEPTIDECONSTRUCTOR_CCD_CACHE"
CCD_SOURCE_URL_TEMPLATE = "https://files.rcsb.org/ligands/view/{component_id}.cif"

_CCD_PREFIX = "ccd:"
_CCD_ID_RE = re.compile(r"^[A-Z0-9]{3}$")
_ATOM_NAME_RE = re.compile(r"^[A-Z][A-Z0-9]{0,3}$")
_ELEMENT_RE = re.compile(r"^[A-Za-z]{1,2}$")

# Mirror of the catalog's heavy-element validation. Kept local so this module
# does not import residue_catalog (which imports this module).
_ELEMENT_SYMBOLS = frozenset(
    "H HE LI BE B C N O F NE NA MG AL SI P S CL AR K CA SC TI V CR MN "
    "FE CO NI CU ZN GA GE AS SE BR KR RB SR Y ZR NB MO TC RU RH PD AG "
    "CD IN SN SB TE I XE CS BA LA CE PR ND PM SM EU GD TB DY HO ER TM "
    "YB LU HF TA W RE OS IR PT AU HG TL PB BI PO AT RN FR RA AC TH PA "
    "U NP PU AM CM BK CF ES FM MD NO LR RF DB SG BH HS MT DS RG CN NH "
    "FL MC LV TS OG".split()
)
_HYDROGEN_ELEMENTS = frozenset({"H", "D", "T", "1H", "2H", "3H"})

_BACKBONE_ATOMS = BACKBONE_ATOM_NAMES
_BACKBONE_SET = frozenset(_BACKBONE_ATOMS)
_BACKBONE_ELEMENTS = dict(zip(BACKBONE_ATOM_NAMES, ("N", "C", "C", "O")))
_REQUIRED_BACKBONE_BONDS = (("N", "CA"), ("CA", "C"), ("C", "O"))
_OXT_NAME = "OXT"
_SINGLE_BOND_ORDER = "SING"
_BACKBONE_A_PRIORITY = BACKBONE_ATOM_NAMES

_LENGTH_RANGE = (0.5, 3.5)
_ANGLE_RANGE = (30.0, 180.0)
_DIHEDRAL_RANGE = (-360.0, 360.0)
_ROUND_DECIMALS = 6
_RECONSTRUCTION_TOLERANCE = 1e-3
_ACHIRAL_VOLUME_THRESHOLD = 0.05
_MIN_REFERENCE_AREA = 0.1
_MIN_BACKBONE_PAIR_DISTANCE = 0.5
_MIN_BACKBONE_TRIANGLE_AREA = 0.1
_MAX_BACKBONE_ALIGNMENT_RMSD = 0.25

# Heavy-atom geometry sanity bounds applied to the parsed CCD bond graph.
# Covalent radii follow Cordero et al. (2008, Dalton Trans., 2832-2838),
# rounded to 0.01 Angstrom; a conservative 1.5 Angstrom fallback is used for
# elements outside this table. The factor range spans triple bonds (~0.77x)
# and weak single bonds such as F-F (~1.24x). Angles in real peptide-like
# CCD components span ~95-134 degrees; 75 degrees is a conservative lower
# bound, relaxed to 50 degrees only for closed three-membered-ring centres.
_COVALENT_RADII = {
    "B": 0.84,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "SI": 1.11,
    "P": 1.07,
    "S": 1.05,
    "CL": 1.02,
    "AS": 1.19,
    "SE": 1.20,
    "BR": 1.20,
    "TE": 1.38,
    "I": 1.39,
    "NA": 1.66,
    "MG": 1.41,
    "AL": 1.21,
    "K": 2.03,
    "CA": 1.76,
    "SC": 1.70,
    "TI": 1.60,
    "V": 1.53,
    "CR": 1.39,
    "MN": 1.39,
    "FE": 1.32,
    "CO": 1.26,
    "NI": 1.24,
    "CU": 1.32,
    "ZN": 1.22,
    "GA": 1.22,
    "GE": 1.20,
    "RB": 2.20,
    "SR": 1.95,
    "Y": 1.90,
    "ZR": 1.75,
    "NB": 1.64,
    "MO": 1.54,
    "TC": 1.47,
    "RU": 1.46,
    "RH": 1.42,
    "PD": 1.39,
    "AG": 1.45,
    "CD": 1.44,
    "IN": 1.42,
    "SN": 1.39,
    "SB": 1.39,
    "CS": 2.44,
    "BA": 2.15,
    "LA": 2.07,
    "CE": 2.04,
    "PR": 2.03,
    "ND": 2.01,
    "PM": 1.99,
    "SM": 1.98,
    "EU": 1.98,
    "GD": 1.96,
    "TB": 1.94,
    "DY": 1.92,
    "HO": 1.92,
    "ER": 1.89,
    "TM": 1.90,
    "YB": 1.87,
    "LU": 1.87,
    "HF": 1.75,
    "TA": 1.70,
    "W": 1.62,
    "RE": 1.51,
    "OS": 1.44,
    "IR": 1.41,
    "PT": 1.36,
    "AU": 1.36,
    "HG": 1.32,
    "TL": 1.45,
    "PB": 1.46,
    "BI": 1.48,
    "PO": 1.40,
    "AT": 1.50,
    "RN": 1.50,
    "FR": 2.60,
    "RA": 2.21,
    "AC": 2.15,
    "TH": 2.06,
    "PA": 2.00,
    "U": 1.96,
    "NP": 1.90,
    "PU": 1.87,
    "AM": 1.80,
    "CM": 1.69,
}
_FALLBACK_COVALENT_RADIUS = 1.5
_BOND_LENGTH_RATIO_RANGE = (0.65, 1.25)
_MIN_HEAVY_ATOM_ANGLE_DEGREES = 75.0
_MIN_THREE_MEMBERED_RING_ANGLE_DEGREES = 50.0


@dataclass(frozen=True)
class CCDAtom:
    """One atom row parsed from ``_chem_comp_atom``.

    ``coord`` is the ideal Cartesian coordinate triple, or ``None`` when the
    CIF row marks the ideal coordinate as missing (``?`` or ``.``).
    ``charge`` is the parsed integer formal charge from
    ``_chem_comp_atom.charge`` (``None`` when absent/missing) and
    ``leaving_flag`` is the parsed ``pdbx_leaving_atom_flag`` boolean
    (``True`` for ``Y``, ``False`` for ``N``, ``None`` when absent/missing).
    These are parsed metadata only; no charge/protonation model is applied.
    """

    name: str
    element: str
    coord: Optional[Tuple[float, float, float]]
    charge: Optional[int] = None
    leaving_flag: Optional[bool] = None


@dataclass(frozen=True)
class CCDBond:
    """One bond parsed from ``_chem_comp_bond``.

    ``order`` is the uppercased ``value_order`` token (``"SING"``,
    ``"DOUB"``, ..., or ``""`` when absent/missing) and ``aromatic_flag`` is
    the parsed ``pdbx_aromatic_flag`` boolean (``None`` when absent/missing).
    """

    atom1: str
    atom2: str
    order: str = ""
    aromatic_flag: Optional[bool] = None


@dataclass(frozen=True)
class CCDComponent:
    """Parsed CCD component plus source/cache metadata."""

    component_id: str
    name: str
    formula: str
    component_type: str
    atoms: Tuple[CCDAtom, ...]
    bonds: Tuple[CCDBond, ...]
    source_url: str
    cache_path: str
    sha256: str
    cache_status: str
    offline: bool
    retrieved_at: str
    retrieved_date: str
    provenance: Mapping[str, Any]


@dataclass(frozen=True)
class _ParsedCCD:
    component_id: str
    name: str
    formula: str
    component_type: str
    atoms: Tuple[CCDAtom, ...]
    bonds: Tuple[CCDBond, ...]
    ideal_coordinates_missing: bool


def normalize_ccd_id(
    component_id: str, *, allow_key_prefix: bool = True
) -> str:
    """Normalize and validate a CCD component ID.

    Surrounding whitespace is stripped, an optional lowercase ``ccd:`` prefix
    is removed when ``allow_key_prefix`` is True, and the ID is uppercased.
    The result must be exactly three ASCII uppercase letters/digits
    (``[A-Z0-9]{3}``). Empty, non-string, unsafe (path-like) or otherwise
    invalid IDs raise ``ValueError`` with a clear explanation.
    """
    if not isinstance(component_id, str):
        raise ValueError(
            "CCD component ID must be a string, got {}".format(
                type(component_id).__name__
            )
        )
    raw = component_id
    text = component_id.strip()
    if allow_key_prefix and text.startswith(_CCD_PREFIX):
        text = text[len(_CCD_PREFIX):].strip()
    normalized = text.upper()
    if not normalized or not _CCD_ID_RE.fullmatch(normalized):
        raise ValueError(
            "invalid CCD component ID {!r}: expected exactly 3 ASCII "
            "uppercase alphanumeric characters [A-Z0-9] after normalization "
            "(surrounding whitespace is stripped, case is normalized to "
            "uppercase, and an optional lowercase 'ccd:' prefix is "
            "accepted)".format(raw)
        )
    return normalized


def _utc_timestamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _cache_file_mtime_timestamp(cache_path: Path) -> str:
    """Return the UTC modification time of a cached CIF as an ISO timestamp."""
    try:
        mtime = cache_path.stat().st_mtime
        return datetime.fromtimestamp(mtime, tz=timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"
        )
    except (OSError, OverflowError, ValueError):
        return _utc_timestamp()


def _default_cache_dir() -> Path:
    xdg = os.environ.get("XDG_CACHE_HOME")
    if xdg is not None and xdg.strip():
        return Path(xdg).expanduser() / "PeptideConstructor" / "ccd"
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Caches" / "PeptideConstructor" / "ccd"
    if os.name == "nt":
        local = os.environ.get("LOCALAPPDATA")
        base = (
            Path(local)
            if local is not None and local.strip()
            else Path.home() / "AppData" / "Local"
        )
        return base / "PeptideConstructor" / "ccd"
    return Path.home() / ".cache" / "PeptideConstructor" / "ccd"


def _resolve_cache_dir(cache_dir: Any) -> Path:
    if cache_dir is not None:
        if not isinstance(cache_dir, (str, os.PathLike)):
            raise ValueError(
                "cache_dir must be a path string or pathlib.Path, got "
                "{}".format(type(cache_dir).__name__)
            )
        raw = os.fspath(cache_dir)
        if not isinstance(raw, str):
            raise ValueError("cache_dir must resolve to a text path")
        if not raw.strip():
            raise ValueError("cache_dir must be a non-empty path")
        path = Path(raw).expanduser()
    else:
        env_value = os.environ.get(CCD_CACHE_ENV_VAR)
        if env_value is not None and env_value.strip():
            path = Path(env_value).expanduser()
        else:
            path = _default_cache_dir()
    return Path(os.path.abspath(str(path)))


def _signed_volume(
    point_a: Sequence[float],
    point_b: Sequence[float],
    point_c: Sequence[float],
    point_d: Sequence[float],
) -> float:
    """Return ``dot(cross(b - a, c - a), d - a)`` as a Python float."""
    a = np.asarray(point_a, dtype=float)
    b = np.asarray(point_b, dtype=float) - a
    c = np.asarray(point_c, dtype=float) - a
    d = np.asarray(point_d, dtype=float) - a
    return float(np.dot(np.cross(b, c), d))


def _kabsch_proper(
    source: np.ndarray, target: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Return a proper rotation ``R``, translation ``t`` and RMSD.

    ``source`` and ``target`` are ``(n, 3)`` coordinate arrays with the same
    row count (``n >= 3``). ``R`` and ``t`` minimize
    ``sum_i ||R @ source[i] + t - target[i]||**2`` with ``det(R) = +1``.
    """
    src = np.asarray(source, dtype=float)
    tgt = np.asarray(target, dtype=float)
    if src.shape != tgt.shape or src.ndim != 2 or src.shape[1] != 3:
        raise ValueError("Kabsch alignment requires matching (n, 3) arrays")
    src_centroid = src.mean(axis=0)
    tgt_centroid = tgt.mean(axis=0)
    p = src - src_centroid
    q = tgt - tgt_centroid
    h_matrix = p.T @ q
    u, _singular, vt = np.linalg.svd(h_matrix)
    v = vt.T
    sign = 1.0 if float(np.linalg.det(v @ u.T)) >= 0.0 else -1.0
    correction = np.diag([1.0, 1.0, sign])
    rotation = v @ correction @ u.T
    translation = tgt_centroid - rotation @ src_centroid
    aligned = src @ rotation.T + translation
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - tgt) ** 2, axis=1))))
    return rotation, translation, rmsd


@lru_cache(maxsize=None)
def _builder_backbone_frame(parent: str) -> Dict[str, Tuple[float, float, float]]:
    """Return the builder's standard N/CA/C/O frame for a parent key."""
    from .PeptideBuilder import initialize_res

    structure = initialize_res(parent)
    residue = next(iter(structure[0]["A"]))
    return {
        name: tuple(float(value) for value in residue[name].coord)
        for name in _BACKBONE_ATOMS
    }


@lru_cache(maxsize=1)
def _l_chirality_reference() -> Tuple[
    Dict[str, Tuple[float, float, float]], float
]:
    """Return the L-alanine reference N/CA/C frame and signed volume."""
    from .PeptideBuilder import initialize_res

    structure = initialize_res("A")
    residue = next(iter(structure[0]["A"]))
    coords = {
        name: tuple(float(value) for value in residue[name].coord)
        for name in ("N", "CA", "C", "CB")
    }
    volume = _signed_volume(
        coords["N"], coords["CA"], coords["C"], coords["CB"]
    )
    return coords, volume


def _angle_degrees(
    point_a: np.ndarray, point_b: np.ndarray, point_c: np.ndarray
) -> float:
    """Angle at ``point_b`` between ``point_a`` and ``point_c`` in degrees."""
    a = np.asarray(point_a, dtype=float)
    b = np.asarray(point_b, dtype=float)
    c = np.asarray(point_c, dtype=float)
    u = a - b
    v = c - b
    norm_u = float(np.linalg.norm(u))
    norm_v = float(np.linalg.norm(v))
    if norm_u <= 0.0 or norm_v <= 0.0:
        raise ValueError("degenerate angle: coincident reference atoms")
    cosine = float(np.dot(u, v) / (norm_u * norm_v))
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def _dihedral_degrees(
    point_a: np.ndarray,
    point_b: np.ndarray,
    point_c: np.ndarray,
    point_d: np.ndarray,
) -> float:
    """Signed dihedral A-B-C-D in degrees, matching Biopython calc_dihedral."""
    p0 = np.asarray(point_a, dtype=float)
    p1 = np.asarray(point_b, dtype=float)
    p2 = np.asarray(point_c, dtype=float)
    p3 = np.asarray(point_d, dtype=float)
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    norm_b1 = float(np.linalg.norm(b1))
    if norm_b1 <= 0.0:
        raise ValueError("degenerate dihedral: coincident reference atoms")
    b1_unit = b1 / norm_b1
    v = b0 - float(np.dot(b0, b1_unit)) * b1_unit
    w = b2 - float(np.dot(b2, b1_unit)) * b1_unit
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1_unit, v), w))
    if abs(x) < 1e-15 and abs(y) < 1e-15:
        raise ValueError("degenerate dihedral: undefined torsion angle")
    return math.degrees(math.atan2(y, x))


def _cif_error(source_label: str, message: str) -> ValueError:
    return ValueError("{}: {}".format(source_label, message))


def _tokenize_cif(
    text: str, source_label: str
) -> List[Tuple[str, int]]:
    """Tokenize a CIF document into ``(value, line_number)`` pairs."""
    tokens: List[Tuple[str, int]] = []
    i = 0
    length = len(text)
    line = 1
    while i < length:
        ch = text[i]
        if ch == "\r":
            i += 1
            continue
        if ch == "\n":
            line += 1
            i += 1
            continue
        if ch in " \t":
            i += 1
            continue
        if ch == "#" and (i == 0 or text[i - 1] in " \t\r\n"):
            while i < length and text[i] != "\n":
                i += 1
            continue
        if ch == ";" and (i == 0 or text[i - 1] == "\n"):
            start_line = line
            i += 1
            if i < length and text[i] == "\r":
                i += 1
            if i < length and text[i] == "\n":
                i += 1
                line += 1
            chars: List[str] = []
            closed = False
            while i < length:
                if text[i] == ";" and (i == 0 or text[i - 1] == "\n"):
                    closed = True
                    i += 1
                    break
                chars.append(text[i])
                if text[i] == "\n":
                    line += 1
                i += 1
            if not closed:
                raise _cif_error(
                    source_label,
                    "unterminated semicolon text field starting at line "
                    "{}".format(start_line),
                )
            value = "".join(chars)
            if value.endswith("\n"):
                value = value[:-1]
            if value.endswith("\r"):
                value = value[:-1]
            tokens.append((value, start_line))
            continue
        if ch in ("'", '"'):
            quote = ch
            start_line = line
            i += 1
            chars = []
            while i < length:
                current = text[i]
                if current == quote and (
                    i + 1 >= length or text[i + 1] in " \t\r\n"
                ):
                    break
                if current == "\n":
                    line += 1
                chars.append(current)
                i += 1
            if i >= length:
                raise _cif_error(
                    source_label,
                    "unterminated quoted string starting at line {}".format(
                        start_line
                    ),
                )
            i += 1
            tokens.append(("".join(chars), start_line))
            continue
        start_line = line
        start = i
        while i < length and text[i] not in " \t\r\n":
            i += 1
        tokens.append((text[start:i], start_line))
    return tokens


def _is_cif_keyword(token: str) -> bool:
    lowered = token.lower()
    return (
        lowered == "loop_"
        or lowered == "stop_"
        or lowered == "global_"
        or lowered.startswith("data_")
        or lowered.startswith("save_")
    )


def _parse_cif_document(
    text: str, source_label: str
) -> Tuple[Dict[str, str], Dict[str, Tuple[Tuple[str, ...], List[Dict[str, str]]]]]:
    tokens = _tokenize_cif(text, source_label)
    if not tokens:
        raise _cif_error(source_label, "file is empty")
    single_tags: Dict[str, str] = {}
    loops: Dict[str, Tuple[Tuple[str, ...], List[Dict[str, str]]]] = {}
    block_count = 0
    i = 0
    total = len(tokens)
    while i < total:
        token, line = tokens[i]
        lowered = token.lower()
        if lowered.startswith("data_"):
            block_count += 1
            if block_count > 1:
                raise _cif_error(
                    source_label,
                    "multiple data blocks are not supported (second block "
                    "at line {})".format(line),
                )
            i += 1
            continue
        if lowered == "loop_":
            i += 1
            tags: List[str] = []
            while i < total and tokens[i][0].startswith("_"):
                tags.append(tokens[i][0])
                i += 1
            if not tags:
                raise _cif_error(
                    source_label,
                    "loop_ without column tags at line {}".format(line),
                )
            if len(set(tags)) != len(tags):
                raise _cif_error(
                    source_label,
                    "loop_ contains duplicate column tags at line {}".format(
                        line
                    ),
                )
            if any("." not in tag for tag in tags):
                raise _cif_error(
                    source_label,
                    "loop_ at line {} contains an invalid tag".format(line),
                )
            categories = {tag.split(".", 1)[0] for tag in tags}
            if len(categories) != 1:
                raise _cif_error(
                    source_label,
                    "loop_ at line {} mixes multiple categories".format(line),
                )
            category = next(iter(categories))
            if category in loops:
                raise _cif_error(
                    source_label,
                    "duplicate loop category {} at line {}".format(
                        category, line
                    ),
                )
            rows: List[Dict[str, str]] = []
            while i < total:
                value, _value_line = tokens[i]
                if value.startswith("_") or _is_cif_keyword(value):
                    break
                row_values: List[str] = []
                while i < total and len(row_values) < len(tags):
                    item, item_line = tokens[i]
                    if item.startswith("_") or _is_cif_keyword(item):
                        raise _cif_error(
                            source_label,
                            "loop {} starting at line {} has an incomplete "
                            "row at line {}".format(
                                category, line, item_line
                            ),
                        )
                    row_values.append(item)
                    i += 1
                if len(row_values) != len(tags):
                    raise _cif_error(
                        source_label,
                        "loop {} starting at line {} has an incomplete "
                        "row".format(category, line),
                    )
                rows.append(dict(zip(tags, row_values)))
            loops[category] = (tuple(tags), rows)
            continue
        if token.startswith("_"):
            if i + 1 >= total:
                raise _cif_error(
                    source_label,
                    "tag {} at line {} has no value".format(token, line),
                )
            value, _value_line = tokens[i + 1]
            if value.startswith("_") or _is_cif_keyword(value):
                raise _cif_error(
                    source_label,
                    "tag {} at line {} has no value (found {!r})".format(
                        token, line, value
                    ),
                )
            if token in single_tags:
                raise _cif_error(
                    source_label,
                    "duplicate tag {} at line {}".format(token, line),
                )
            single_tags[token] = value
            i += 2
            continue
        if lowered.startswith("save_") or lowered in ("stop_", "global_"):
            i += 1
            continue
        raise _cif_error(
            source_label,
            "unexpected token {!r} at line {}".format(token, line),
        )
    return single_tags, loops


def _metadata_value(
    single_tags: Mapping[str, str], name: str
) -> Optional[str]:
    raw = single_tags.get("_chem_comp." + name)
    if raw is None:
        return None
    cleaned = raw.strip()
    if cleaned in ("", "?", "."):
        return None
    return cleaned


def _parse_ideal_coordinate(
    raw: str, *, source_label: str, atom_name: str, axis: str
) -> Optional[float]:
    value = raw.strip()
    if value in ("", "?", "."):
        return None
    try:
        number = float(value)
    except ValueError as error:
        raise _cif_error(
            source_label,
            "invalid ideal {} coordinate {!r} for atom {!r}".format(
                axis, raw, atom_name
            ),
        ) from error
    if not math.isfinite(number):
        raise _cif_error(
            source_label,
            "non-finite ideal {} coordinate {!r} for atom {!r}".format(
                axis, raw, atom_name
            ),
        )
    return number


def _parse_optional_charge(
    raw: Optional[str],
    *,
    source_label: str,
    row_index: int,
    atom_name: str,
) -> Optional[int]:
    if raw is None:
        return None
    value = raw.strip()
    if value in ("", "?", "."):
        return None
    try:
        return int(value, 10)
    except ValueError as error:
        raise _cif_error(
            source_label,
            "_chem_comp_atom row {} atom {!r} has invalid integer formal "
            "charge {!r}".format(row_index, atom_name, raw),
        ) from error


def _parse_optional_flag(
    raw: Optional[str],
    *,
    source_label: str,
    column: str,
    subject: str,
) -> Optional[bool]:
    if raw is None:
        return None
    value = raw.strip().upper()
    if value in ("", "?", "."):
        return None
    if value in ("Y", "YES", "TRUE", "1"):
        return True
    if value in ("N", "NO", "FALSE", "0"):
        return False
    raise _cif_error(
        source_label,
        "{} has invalid yes/no flag {!r} for {}".format(
            subject, raw, column
        ),
    )


def _parse_ccd_cif(
    text: str, *, expected_id: str, source_label: str
) -> _ParsedCCD:
    if text.startswith("\ufeff"):
        text = text[1:]
    single_tags, loops = _parse_cif_document(text, source_label)

    raw_id = _metadata_value(single_tags, "id")
    if raw_id is None:
        raise ValueError(
            "{} is missing _chem_comp.id".format(source_label)
        )
    try:
        cif_id = normalize_ccd_id(raw_id, allow_key_prefix=False)
    except ValueError as error:
        raise ValueError(
            "{} has invalid _chem_comp.id {!r}: {}".format(
                source_label, raw_id, error
            )
        ) from error
    if cif_id != expected_id:
        raise ValueError(
            "{} declares _chem_comp.id {!r}, expected {!r}".format(
                source_label, cif_id, expected_id
            )
        )

    name = _metadata_value(single_tags, "name") or ""
    formula = _metadata_value(single_tags, "formula") or ""
    component_type = _metadata_value(single_tags, "type") or ""
    missing_flag = _metadata_value(
        single_tags, "pdbx_ideal_coordinates_missing_flag"
    )
    ideal_missing = (
        missing_flag is not None and missing_flag.strip().upper() == "Y"
    )

    atom_loop = loops.get("_chem_comp_atom")
    if atom_loop is None:
        raise ValueError(
            "{} is missing the _chem_comp_atom loop".format(source_label)
        )
    atom_tags, atom_rows = atom_loop
    required_atom_tags = (
        "_chem_comp_atom.atom_id",
        "_chem_comp_atom.type_symbol",
        "_chem_comp_atom.pdbx_model_Cartn_x_ideal",
        "_chem_comp_atom.pdbx_model_Cartn_y_ideal",
        "_chem_comp_atom.pdbx_model_Cartn_z_ideal",
    )
    missing_atom_columns = [
        tag for tag in required_atom_tags if tag not in atom_tags
    ]
    if missing_atom_columns:
        raise ValueError(
            "{} is missing required _chem_comp_atom column(s) {}; ideal "
            "coordinates "
            "(pdbx_model_Cartn_x/y/z_ideal) are required and the non-ideal "
            "coordinate fallback is not supported".format(
                source_label, ", ".join(missing_atom_columns)
            )
        )

    atoms: List[CCDAtom] = []
    seen_atom_names = set()
    for row_index, row in enumerate(atom_rows, start=1):
        row_comp = row.get("_chem_comp_atom.comp_id")
        if (
            row_comp is not None
            and row_comp.strip() not in ("", "?", ".")
            and row_comp.strip() != cif_id
        ):
            raise _cif_error(
                source_label,
                "_chem_comp_atom row {} has comp_id {!r}, expected "
                "{!r}".format(row_index, row_comp, cif_id),
            )
        atom_name = row.get("_chem_comp_atom.atom_id", "").strip()
        if not atom_name:
            raise _cif_error(
                source_label,
                "_chem_comp_atom row {} is missing atom_id".format(
                    row_index
                ),
            )
        if atom_name in seen_atom_names:
            raise _cif_error(
                source_label,
                "duplicate _chem_comp_atom.atom_id {!r}".format(atom_name),
            )
        seen_atom_names.add(atom_name)
        raw_element = row.get("_chem_comp_atom.type_symbol", "").strip()
        if raw_element in ("", "?", "."):
            raise _cif_error(
                source_label,
                "atom {!r} is missing type_symbol".format(atom_name),
            )
        coordinates = [
            _parse_ideal_coordinate(
                row.get(
                    "_chem_comp_atom.pdbx_model_Cartn_{}_ideal".format(
                        axis
                    ),
                    "",
                ),
                source_label=source_label,
                atom_name=atom_name,
                axis=axis,
            )
            for axis in ("x", "y", "z")
        ]
        if all(value is None for value in coordinates):
            coord: Optional[Tuple[float, float, float]] = None
        elif any(value is None for value in coordinates):
            raise _cif_error(
                source_label,
                "atom {!r} has an incomplete ideal coordinate triple".format(
                    atom_name
                ),
            )
        else:
            coord = (
                float(coordinates[0]),
                float(coordinates[1]),
                float(coordinates[2]),
            )
        charge = _parse_optional_charge(
            row.get("_chem_comp_atom.charge"),
            source_label=source_label,
            row_index=row_index,
            atom_name=atom_name,
        )
        leaving_flag = _parse_optional_flag(
            row.get("_chem_comp_atom.pdbx_leaving_atom_flag"),
            source_label=source_label,
            column="pdbx_leaving_atom_flag",
            subject="atom {!r}".format(atom_name),
        )
        atoms.append(
            CCDAtom(
                name=atom_name,
                element=raw_element.upper(),
                coord=coord,
                charge=charge,
                leaving_flag=leaving_flag,
            )
        )
    if not atoms:
        raise ValueError(
            "{} contains no _chem_comp_atom rows".format(source_label)
        )

    bond_loop = loops.get("_chem_comp_bond")
    if bond_loop is None:
        raise ValueError(
            "{} is missing the _chem_comp_bond loop".format(source_label)
        )
    bond_tags, bond_rows = bond_loop
    missing_bond_columns = [
        tag
        for tag in (
            "_chem_comp_bond.atom_id_1",
            "_chem_comp_bond.atom_id_2",
        )
        if tag not in bond_tags
    ]
    if missing_bond_columns:
        raise ValueError(
            "{} is missing required _chem_comp_bond column(s) {}".format(
                source_label, ", ".join(missing_bond_columns)
            )
        )
    bonds: List[CCDBond] = []
    seen_bonds = set()
    for row_index, row in enumerate(bond_rows, start=1):
        row_comp = row.get("_chem_comp_bond.comp_id")
        if (
            row_comp is not None
            and row_comp.strip() not in ("", "?", ".")
            and row_comp.strip() != cif_id
        ):
            raise _cif_error(
                source_label,
                "_chem_comp_bond row {} has comp_id {!r}, expected "
                "{!r}".format(row_index, row_comp, cif_id),
            )
        atom1 = row.get("_chem_comp_bond.atom_id_1", "").strip()
        atom2 = row.get("_chem_comp_bond.atom_id_2", "").strip()
        if not atom1 or not atom2:
            raise _cif_error(
                source_label,
                "_chem_comp_bond row {} is missing atom_id_1/atom_id_2".format(
                    row_index
                ),
            )
        if atom1 == atom2:
            raise _cif_error(
                source_label,
                "_chem_comp_bond row {} is a self-bond on atom {!r}".format(
                    row_index, atom1
                ),
            )
        unknown = [
            name
            for name in (atom1, atom2)
            if name not in seen_atom_names
        ]
        if unknown:
            raise _cif_error(
                source_label,
                "_chem_comp_bond row {} references unknown atom(s) "
                "{}".format(
                    row_index, ", ".join(repr(name) for name in unknown)
                ),
            )
        bond_key = tuple(sorted((atom1, atom2)))
        if bond_key in seen_bonds:
            raise _cif_error(
                source_label,
                "duplicate bond {}-{} in _chem_comp_bond".format(
                    atom1, atom2
                ),
            )
        seen_bonds.add(bond_key)
        raw_order = row.get("_chem_comp_bond.value_order", "").strip()
        order = (
            ""
            if raw_order in ("", "?", ".")
            else raw_order.upper()
        )
        aromatic_flag = _parse_optional_flag(
            row.get("_chem_comp_bond.pdbx_aromatic_flag"),
            source_label=source_label,
            column="pdbx_aromatic_flag",
            subject="bond {}-{}".format(atom1, atom2),
        )
        bonds.append(
            CCDBond(
                atom1=atom1,
                atom2=atom2,
                order=order,
                aromatic_flag=aromatic_flag,
            )
        )
    if not bonds:
        raise ValueError(
            "{} contains no _chem_comp_bond rows".format(source_label)
        )

    return _ParsedCCD(
        component_id=cif_id,
        name=name,
        formula=formula,
        component_type=component_type,
        atoms=tuple(atoms),
        bonds=tuple(bonds),
        ideal_coordinates_missing=ideal_missing,
    )


def _parse_source_label(
    component_id: str,
    cache_path: str,
    cache_status: str,
    source_url: str,
) -> str:
    """Return a concise self-contained CIF source prefix for parse errors."""
    if cache_status == "cache_hit":
        return "CCD cached CIF at {} for component {!r}".format(
            cache_path, component_id
        )
    return (
        "CCD downloaded CIF from {} for component {!r} (cache target {})"
    ).format(source_url, component_id, cache_path)


def _source_context(
    component_id: str,
    cache_path: str,
    cache_status: str,
    source_url: str,
) -> str:
    if cache_status == "cache_hit":
        return "cached CIF at {}".format(cache_path)
    return "downloaded CIF at {} (cache target {})".format(
        source_url, cache_path
    )


def _round_number(value: float, label: str) -> float:
    if not math.isfinite(value):
        raise ValueError("non-finite {} value {!r}".format(label, value))
    rounded = round(float(value), _ROUND_DECIMALS)
    if rounded == 0.0:
        return 0.0
    return float(rounded)


def _validate_geometry_ranges(
    *,
    length: float,
    angle: float,
    dihedral: float,
    component_id: str,
    atom_name: str,
    refs: Tuple[str, str, str],
    source_context: str,
) -> None:
    if not _LENGTH_RANGE[0] <= length <= _LENGTH_RANGE[1]:
        raise ValueError(
            "CCD component {!r} from {}: atom {!r} refs {} has bond "
            "length {!r} outside supported range [{}, {}] Angstrom; the "
            "component geometry is unsupported for the peptide-like "
            "subset".format(
                component_id,
                source_context,
                atom_name,
                list(refs),
                length,
                _LENGTH_RANGE[0],
                _LENGTH_RANGE[1],
            )
        )
    if not _ANGLE_RANGE[0] <= angle <= _ANGLE_RANGE[1]:
        raise ValueError(
            "CCD component {!r} from {}: atom {!r} refs {} has bond angle "
            "{!r} outside supported range [{}, {}] degrees; the component "
            "geometry is unsupported for the peptide-like subset".format(
                component_id,
                source_context,
                atom_name,
                list(refs),
                angle,
                _ANGLE_RANGE[0],
                _ANGLE_RANGE[1],
            )
        )
    if not _DIHEDRAL_RANGE[0] <= dihedral <= _DIHEDRAL_RANGE[1]:
        raise ValueError(
            "CCD component {!r} from {}: atom {!r} refs {} has dihedral "
            "{!r} outside supported range [{}, {}] degrees".format(
                component_id,
                source_context,
                atom_name,
                list(refs),
                dihedral,
                _DIHEDRAL_RANGE[0],
                _DIHEDRAL_RANGE[1],
            )
        )


def _verify_reconstruction(
    spec: ResidueSpec,
    *,
    aligned_coords: Mapping[str, np.ndarray],
    source_context: str,
) -> Tuple[float, Optional[str]]:
    from .PeptideBuilder import initialize_res

    component_id = spec.pdb_name
    try:
        structure = initialize_res(SpecGeo(spec, geometry(spec.parent)))
        residue = next(iter(structure[0]["A"]))
    except Exception as error:
        raise ValueError(
            "CCD component {!r} from {} failed PeptideBuilder "
            "reconstruction through SpecGeo: {}".format(
                component_id, source_context, error
            )
        ) from error

    max_error = 0.0
    worst_atom: Optional[str] = None
    for atom_spec in spec.atoms:
        if atom_spec.name not in residue:
            raise ValueError(
                "CCD component {!r} from {}: reconstructed residue is "
                "missing side-chain atom {!r}".format(
                    component_id, source_context, atom_spec.name
                )
            )
        coord = np.asarray(residue[atom_spec.name].coord, dtype=float)
        if coord.shape != (3,) or not np.isfinite(coord).all():
            raise ValueError(
                "CCD component {!r} from {}: reconstructed atom {!r} has "
                "non-finite coordinates".format(
                    component_id, source_context, atom_spec.name
                )
            )
        target = np.asarray(aligned_coords[atom_spec.name], dtype=float)
        error_value = float(np.linalg.norm(coord - target))
        if not math.isfinite(error_value):
            raise ValueError(
                "CCD component {!r} from {}: non-finite reconstruction "
                "error for atom {!r}".format(
                    component_id, source_context, atom_spec.name
                )
            )
        if error_value > max_error:
            max_error = error_value
            worst_atom = atom_spec.name
    if max_error > _RECONSTRUCTION_TOLERANCE:
        raise ValueError(
            "CCD component {!r} from {} failed geometric verification: "
            "reconstructed atom {!r} deviates from its aligned CCD "
            "coordinate by {:.6g} Angstrom (tolerance {:.3g} Angstrom); "
            "the component is not representable with standard "
            "PeptideBuilder internal coordinates".format(
                component_id,
                source_context,
                worst_atom,
                max_error,
                _RECONSTRUCTION_TOLERANCE,
            )
        )
    return max_error, worst_atom


def _validate_heavy_atom_geometry(
    *,
    component_id: str,
    source_context: str,
    atoms: Sequence[CCDAtom],
    bonds: Sequence[CCDBond],
) -> Dict[str, Any]:
    """Validate parsed CCD heavy-atom bond lengths and angles chemically."""
    coords: Dict[str, np.ndarray] = {}
    elements: Dict[str, str] = {}
    for atom in atoms:
        element = atom.element.strip().upper()
        if element in _HYDROGEN_ELEMENTS or atom.coord is None:
            continue
        coords[atom.name] = np.asarray(atom.coord, dtype=float)
        elements[atom.name] = element
    adjacency: Dict[str, set] = {name: set() for name in coords}
    bond_pairs = set()
    for bond in bonds:
        if bond.atom1 not in coords or bond.atom2 not in coords:
            continue
        first, second = sorted((bond.atom1, bond.atom2))
        bond_pairs.add((first, second))
        adjacency[first].add(second)
        adjacency[second].add(first)

    checked_bonds = 0
    min_ratio = float("inf")
    max_ratio = 0.0
    for atom1, atom2 in sorted(bond_pairs):
        length = float(np.linalg.norm(coords[atom1] - coords[atom2]))
        radius_sum = (
            _COVALENT_RADII.get(
                elements[atom1], _FALLBACK_COVALENT_RADIUS
            )
            + _COVALENT_RADII.get(
                elements[atom2], _FALLBACK_COVALENT_RADIUS
            )
        )
        minimum = _BOND_LENGTH_RATIO_RANGE[0] * radius_sum
        maximum = _BOND_LENGTH_RATIO_RANGE[1] * radius_sum
        if (
            not math.isfinite(length)
            or radius_sum <= 0.0
            or not (minimum <= length <= maximum)
        ):
            raise ValueError(
                "CCD component {!r} from {}: chemically implausible "
                "heavy-atom bond {!r}-{!r} of length {:.3f} Angstrom; "
                "expected length in [{:.3f}, {:.3f}] Angstrom "
                "({:.2f}-{:.2f} x covalent-radii sum {:.3f} Angstrom for "
                "{}-{}); the component side-chain/backbone geometry is "
                "malformed or unsupported for the peptide-like subset".format(
                    component_id,
                    source_context,
                    atom1,
                    atom2,
                    length,
                    minimum,
                    maximum,
                    _BOND_LENGTH_RATIO_RANGE[0],
                    _BOND_LENGTH_RATIO_RANGE[1],
                    radius_sum,
                    elements[atom1],
                    elements[atom2],
                )
            )
        checked_bonds += 1
        ratio = length / radius_sum
        min_ratio = min(min_ratio, ratio)
        max_ratio = max(max_ratio, ratio)

    checked_angles = 0
    min_angle = 180.0
    for center in sorted(adjacency):
        neighbors = sorted(adjacency[center])
        if len(neighbors) < 2:
            continue
        center_coord = coords[center]
        for index in range(len(neighbors)):
            for other_index in range(index + 1, len(neighbors)):
                first = neighbors[index]
                second = neighbors[other_index]
                try:
                    angle = _angle_degrees(
                        coords[first], center_coord, coords[second]
                    )
                except ValueError as error:
                    raise ValueError(
                        "CCD component {!r} from {}: degenerate heavy-atom "
                        "bond angle {}-{}-{}: {}".format(
                            component_id,
                            source_context,
                            first,
                            center,
                            second,
                            error,
                        )
                    ) from error
                three_membered_ring = second in adjacency[first]
                minimum_angle = (
                    _MIN_THREE_MEMBERED_RING_ANGLE_DEGREES
                    if three_membered_ring
                    else _MIN_HEAVY_ATOM_ANGLE_DEGREES
                )
                if not math.isfinite(angle) or angle < minimum_angle:
                    ring_policy = (
                        "three-membered-ring centre minimum {:.1f} "
                        "degrees".format(
                            _MIN_THREE_MEMBERED_RING_ANGLE_DEGREES
                        )
                        if three_membered_ring
                        else "non-three-membered-ring centre minimum {:.1f} "
                        "degrees".format(_MIN_HEAVY_ATOM_ANGLE_DEGREES)
                    )
                    raise ValueError(
                        "CCD component {!r} from {}: chemically implausible "
                        "heavy-atom bond angle {}-{}-{} of {:.2f} degrees; "
                        "expected angle in [{:.1f}, 180.0] degrees ({}); "
                        "the component side-chain/backbone geometry is "
                        "malformed or unsupported for the peptide-like "
                        "subset".format(
                            component_id,
                            source_context,
                            first,
                            center,
                            second,
                            angle,
                            minimum_angle,
                            ring_policy,
                        )
                    )
                checked_angles += 1
                min_angle = min(min_angle, angle)

    return {
        "method": "heavy_atom_bond_graph_sanity",
        "checked_heavy_bonds": checked_bonds,
        "checked_heavy_bond_angles": checked_angles,
        "bond_length_ratio_range": [
            float(_BOND_LENGTH_RATIO_RANGE[0]),
            float(_BOND_LENGTH_RATIO_RANGE[1]),
        ],
        "observed_bond_length_ratio_range": (
            [float(round(min_ratio, 6)), float(round(max_ratio, 6))]
            if checked_bonds
            else None
        ),
        "min_angle_degrees": float(_MIN_HEAVY_ATOM_ANGLE_DEGREES),
        "min_three_membered_ring_angle_degrees": float(
            _MIN_THREE_MEMBERED_RING_ANGLE_DEGREES
        ),
        "max_angle_degrees": 180.0,
        "observed_min_angle_degrees": (
            float(round(min_angle, 6)) if checked_angles else None
        ),
        "covalent_radii": (
            "Cordero et al. (2008) covalent radii in Angstrom; "
            "conservative 1.5 Angstrom fallback for elements outside the "
            "table"
        ),
        "notes": (
            "All parsed non-hydrogen CIF atoms with ideal coordinates "
            "(including OXT when present) are checked: bonded heavy-atom "
            "lengths must lie within 0.65-1.25x the covalent-radii sum and "
            "heavy-atom bond angles at centres with at least two heavy "
            "neighbours must be at least 75 degrees (50 degrees for closed "
            "three-membered rings)."
        ),
    }


def _is_bridge_edge(
    atom1: str, atom2: str, adjacency: Mapping[str, Sequence[str]]
) -> bool:
    """Return True when removing ``atom1-atom2`` disconnects the graph."""
    visited = {atom1}
    stack = [atom1]
    while stack:
        current = stack.pop()
        for neighbor in adjacency[current]:
            if (current == atom1 and neighbor == atom2) or (
                current == atom2 and neighbor == atom1
            ):
                continue
            if neighbor == atom2:
                return False
            if neighbor not in visited:
                visited.add(neighbor)
                stack.append(neighbor)
    return True


def _is_tree_descendant(
    ancestor: str,
    node: str,
    tree_parent: Mapping[str, str],
) -> bool:
    seen = set()
    current = tree_parent.get(node)
    while current is not None:
        if current == ancestor:
            return True
        if current in seen:
            raise ValueError(
                "cyclic CCD placement tree involving atom {!r}".format(
                    current
                )
            )
        seen.add(current)
        current = tree_parent.get(current)
    return False


def _placement_depths(
    tree_parent: Mapping[str, str], sidechain_order: Sequence[str]
) -> Dict[str, int]:
    depths = {name: 0 for name in _BACKBONE_ATOMS}
    for name in sidechain_order:
        depths[name] = depths.get(tree_parent[name], 0) + 1
    return depths


def _placement_subtree_sizes(
    tree_parent: Mapping[str, str], sidechain_order: Sequence[str]
) -> Dict[str, int]:
    sizes = {name: 1 for name in sidechain_order}
    for name in reversed(sidechain_order):
        parent = tree_parent[name]
        if parent in sizes:
            sizes[parent] += sizes[name]
    return sizes


def _choose_rotamer_reference_a(
    atom_b: str,
    atom_c: str,
    adjacency: Mapping[str, Sequence[str]],
    tree_parent: Mapping[str, str],
    depths: Mapping[str, int],
) -> Optional[str]:
    candidates = [
        neighbor for neighbor in adjacency[atom_b] if neighbor != atom_c
    ]
    if not candidates:
        return None
    parent_b = tree_parent.get(atom_b)

    def score(name: str) -> Tuple[int, int, int, str]:
        if parent_b is not None and name == parent_b:
            return (0, 0, depths.get(name, 0), name)
        if name in _BACKBONE_SET:
            return (
                1,
                _BACKBONE_A_PRIORITY.index(name)
                if name in _BACKBONE_A_PRIORITY
                else len(_BACKBONE_A_PRIORITY),
                depths.get(name, 0),
                name,
            )
        return (2, 0, depths.get(name, 0), name)

    return min(candidates, key=score)


def _choose_rotamer_reference_d(
    atom_b: str,
    atom_c: str,
    adjacency: Mapping[str, Sequence[str]],
    tree_parent: Mapping[str, str],
    depths: Mapping[str, int],
    subtree_sizes: Mapping[str, int],
) -> Optional[str]:
    candidates = [
        neighbor
        for neighbor in sorted(adjacency[atom_c])
        if neighbor != atom_b
        and _is_tree_descendant(atom_c, neighbor, tree_parent)
    ]
    if not candidates:
        return None

    def score(name: str) -> Tuple[int, int, int, str]:
        has_further_heavy = any(
            neighbor != atom_c for neighbor in adjacency[name]
        )
        return (
            0 if has_further_heavy else 1,
            -subtree_sizes.get(name, 1),
            depths.get(name, 0),
            name,
        )

    return min(candidates, key=score)


def _infer_rotatable_dihedrals(
    *,
    heavy_names: Sequence[str],
    adjacency: Mapping[str, Sequence[str]],
    sorted_adjacency: Mapping[str, Sequence[str]],
    heavy_bonds: Mapping[Tuple[str, str], CCDBond],
    tree_parent: Mapping[str, str],
    sidechain_order: Sequence[str],
) -> Tuple[Tuple[Tuple[str, str, str, str], ...], Dict[str, Any]]:
    """Infer generic rotamer dihedrals from heavy CCD topology and bond orders.

    Candidate bonds are single, non-aromatic, acyclic (bridge) placement-tree
    bonds involving at least one side-chain atom whose downstream atom ``C``
    has at least one further heavy neighbor beyond ``B``. Candidate dihedrals
    are ordered by the BFS side-chain placement order of their downstream
    atom ``C`` (backbone outward).
    """
    depths = _placement_depths(tree_parent, sidechain_order)
    subtree_sizes = _placement_subtree_sizes(tree_parent, sidechain_order)
    order_index = {name: index for index, name in enumerate(sidechain_order)}
    candidates = []
    excluded_non_single = []
    excluded_ring = []
    excluded_terminal = []
    excluded_non_tree = []
    for pair in sorted(heavy_bonds):
        atom1, atom2 = pair
        bond = heavy_bonds[pair]
        if atom1 in _BACKBONE_SET and atom2 in _BACKBONE_SET:
            continue
        is_single = (
            bond.order == _SINGLE_BOND_ORDER
            and bond.aromatic_flag is not True
        )
        if not is_single:
            excluded_non_single.append([atom1, atom2])
            continue
        if not _is_bridge_edge(atom1, atom2, sorted_adjacency):
            excluded_ring.append([atom1, atom2])
            continue
        if tree_parent.get(atom2) == atom1:
            atom_b, atom_c = atom1, atom2
        elif tree_parent.get(atom1) == atom2:
            atom_b, atom_c = atom2, atom1
        else:
            excluded_non_tree.append([atom1, atom2])
            continue
        if not [
            neighbor
            for neighbor in sorted_adjacency[atom_c]
            if neighbor != atom_b
        ]:
            excluded_terminal.append([atom_b, atom_c])
            continue
        atom_a = _choose_rotamer_reference_a(
            atom_b, atom_c, sorted_adjacency, tree_parent, depths
        )
        atom_d = _choose_rotamer_reference_d(
            atom_b,
            atom_c,
            sorted_adjacency,
            tree_parent,
            depths,
            subtree_sizes,
        )
        if atom_a is None or atom_d is None:
            excluded_non_tree.append([atom_b, atom_c])
            continue
        dihedral = (atom_a, atom_b, atom_c, atom_d)
        candidates.append((order_index[atom_c], dihedral))
    candidates.sort(key=lambda item: (item[0], item[1]))
    dihedrals = tuple(dihedral for _, dihedral in candidates)
    info: Dict[str, Any] = {
        "method": "ccd_acyclic_single_bond_inference",
        "count": len(dihedrals),
        "dihedrals": [list(dihedral) for dihedral in dihedrals],
        "ordered_by": (
            "BFS side-chain placement order of the downstream atom C "
            "(backbone outward, ancestor before descendant)"
        ),
        "selection_rules": [
            "bond value_order must be 'SING' and pdbx_aromatic_flag must "
            "not be 'Y'",
            "bond must be an acyclic bridge in the selected heavy-atom "
            "graph (ring bonds are excluded)",
            "bond must be a parent->child edge of the BFS placement tree "
            "(B toward backbone, C downstream)",
            "the downstream atom C must have at least one heavy neighbor "
            "beyond B (terminal-axis bonds are excluded)",
        ],
        "atom_choice_policy": {
            "A": (
                "placement-tree parent of B when it is a heavy neighbor, "
                "otherwise backbone neighbor priority N, CA, C, O, then "
                "nearest-to-root placement depth and lexicographic atom name"
            ),
            "D": (
                "heavy neighbor of C beyond B that is a placement-tree "
                "descendant of C, preferring an atom with further heavy "
                "neighbors, then larger placement subtree, shallower "
                "depth and lexicographic atom name"
            ),
        },
        "excluded_non_single_bonds": sorted(excluded_non_single),
        "excluded_ring_bonds": sorted(excluded_ring),
        "excluded_terminal_axis_bonds": sorted(excluded_terminal),
        "excluded_non_tree_bonds": sorted(excluded_non_tree),
        "excluded_lists_note": (
            "excluded_non_single_bonds and excluded_ring_bonds contain "
            "sorted atom-name pairs; excluded_terminal_axis_bonds pairs "
            "are oriented [B, C] (B toward backbone, C downstream)"
        ),
        "heavy_atom_count": len(heavy_names),
        "notes": (
            "Rotatable dihedrals are inferred only from the CCD heavy-atom "
            "connectivity, bond orders and aromatic flags; no force-field "
            "rotamer library or conformational energy model is applied."
        ),
    }
    return dihedrals, info


def _convert_parsed_component(
    parsed: _ParsedCCD,
    *,
    cache_path: str,
    source_url: str,
    sha256: str,
    cache_status: str,
    offline: bool,
    retrieved_at: str,
    retrieved_date: str,
    retrieved_at_source: str = "fetch_time",
) -> ResidueSpec:
    component_id = parsed.component_id
    source_context = _source_context(
        component_id, cache_path, cache_status, source_url
    )
    if parsed.ideal_coordinates_missing:
        raise ValueError(
            "CCD component {!r} from {} reports missing ideal coordinates "
            "(pdbx_ideal_coordinates_missing_flag=Y); the supported subset "
            "requires ideal coordinates".format(
                component_id, source_context
            )
        )

    skipped_names: List[str] = []
    skipped_details: List[Dict[str, str]] = []
    heavy_atoms: List[CCDAtom] = []
    atoms_by_name: Dict[str, CCDAtom] = {}
    for atom in parsed.atoms:
        canonical_element = atom.element.strip().upper()
        if canonical_element in _HYDROGEN_ELEMENTS:
            skipped_names.append(atom.name)
            skipped_details.append(
                {
                    "name": atom.name,
                    "element": canonical_element,
                    "reason": "hydrogen",
                }
            )
            continue
        if atom.name == _OXT_NAME:
            if canonical_element != "O":
                raise ValueError(
                    "CCD component {!r} from {}: atom 'OXT' has element "
                    "{!r}, expected oxygen (O); cannot safely skip it as "
                    "the terminal carbonyl oxygen".format(
                        component_id, source_context, atom.element
                    )
                )
            skipped_names.append(atom.name)
            skipped_details.append(
                {"name": atom.name, "element": "O", "reason": "OXT"}
            )
            continue
        if (
            not _ELEMENT_RE.fullmatch(canonical_element)
            or canonical_element not in _ELEMENT_SYMBOLS
        ):
            raise ValueError(
                "CCD component {!r} from {}: atom {!r} has invalid or "
                "unsupported element {!r}; the supported subset requires "
                "valid heavy-element symbols (hydrogen isotopes are "
                "skipped)".format(
                    component_id,
                    source_context,
                    atom.name,
                    atom.element,
                )
            )
        if atom.name in atoms_by_name:
            raise ValueError(
                "CCD component {!r} from {}: duplicate heavy atom name "
                "{!r}".format(component_id, source_context, atom.name)
            )
        atoms_by_name[atom.name] = atom
        heavy_atoms.append(atom)

    for atom in heavy_atoms:
        if not _ATOM_NAME_RE.fullmatch(atom.name):
            raise ValueError(
                "CCD component {!r} from {}: unsupported atom name {!r}; "
                "the supported peptide-like subset uses PDB-style heavy "
                "atom names matching ^[A-Z][A-Z0-9]{{0,3}}$ with standard "
                "backbone N/CA/C/O and no reserved names other than the "
                "skipped OXT".format(
                    component_id, source_context, atom.name
                )
            )
        if atom.name == _OXT_NAME:
            raise ValueError(
                "CCD component {!r} from {}: atom name 'OXT' is reserved "
                "for the skipped terminal carbonyl oxygen".format(
                    component_id, source_context
                )
            )

    missing_backbone = [
        name for name in _BACKBONE_ATOMS if name not in atoms_by_name
    ]
    if missing_backbone:
        raise ValueError(
            "CCD component {!r} from {} is not a supported peptide-like "
            "component: missing required standard backbone atom(s) {}; "
            "the supported subset requires N, CA, C and O".format(
                component_id,
                source_context,
                ", ".join(repr(name) for name in missing_backbone),
            )
        )
    for name, expected_element in _BACKBONE_ELEMENTS.items():
        atom = atoms_by_name[name]
        if atom.element.strip().upper() != expected_element:
            raise ValueError(
                "CCD component {!r} from {}: backbone atom {!r} has "
                "element {!r}, expected {!r}".format(
                    component_id,
                    source_context,
                    name,
                    atom.element,
                    expected_element,
                )
            )
    for atom in heavy_atoms:
        if atom.coord is None:
            raise ValueError(
                "CCD component {!r} from {}: atom {!r} has no ideal "
                "coordinates (pdbx_model_Cartn_x/y/z_ideal); the supported "
                "subset requires ideal coordinates".format(
                    component_id, source_context, atom.name
                )
            )

    heavy_names = [atom.name for atom in heavy_atoms]
    heavy_set = set(heavy_names)
    adjacency: Dict[str, set] = {name: set() for name in heavy_names}
    heavy_bonds: Dict[Tuple[str, str], CCDBond] = {}
    for bond in parsed.bonds:
        if bond.atom1 in heavy_set and bond.atom2 in heavy_set:
            adjacency[bond.atom1].add(bond.atom2)
            adjacency[bond.atom2].add(bond.atom1)
            heavy_bonds[tuple(sorted((bond.atom1, bond.atom2)))] = bond
    for atom1, atom2 in _REQUIRED_BACKBONE_BONDS:
        if atom2 not in adjacency[atom1]:
            raise ValueError(
                "CCD component {!r} from {} is not a supported peptide-like "
                "component: missing required backbone bond {}-{} in "
                "_chem_comp_bond (required bonds: N-CA, CA-C, C-O)".format(
                    component_id, source_context, atom1, atom2
                )
            )
    sorted_adjacency: Dict[str, List[str]] = {
        name: sorted(neighbors)
        for name, neighbors in adjacency.items()
    }

    # BFS spanning tree rooted at the already-placed backbone atoms. CA is
    # processed first so the usual side-chain entry atom CB is discovered
    # early; N/C/O follow for proline-like N-CA-C rings and O-linked groups.
    roots = ("CA", "N", "C", "O")
    placed_names = set(_BACKBONE_ATOMS)
    tree_parent: Dict[str, str] = {}
    sidechain_order: List[str] = []
    queue = deque(roots)
    while queue:
        current = queue.popleft()
        for neighbor in sorted_adjacency[current]:
            if neighbor in placed_names:
                continue
            placed_names.add(neighbor)
            tree_parent[neighbor] = current
            sidechain_order.append(neighbor)
            queue.append(neighbor)
    disconnected = sorted(
        name for name in heavy_names if name not in placed_names
    )
    if disconnected:
        raise ValueError(
            "CCD component {!r} from {} contains disconnected heavy atom "
            "fragment(s) {} not connected to the standard peptide backbone "
            "N/CA/C/O; the supported subset is peptide-like components "
            "whose heavy atoms form a single connected graph rooted at "
            "the backbone".format(
                component_id,
                source_context,
                ", ".join(repr(name) for name in disconnected),
            )
        )

    # Chirality inference relative to the builder's standard L frame.
    l_reference_coords, l_reference_volume = _l_chirality_reference()
    chiral_candidates = [
        name
        for name in sorted_adjacency["CA"]
        if name not in _BACKBONE_SET
    ]
    if not chiral_candidates:
        raise ValueError(
            "CCD component {!r} from {} has no chiral CA centre: no "
            "non-backbone heavy atom is bonded to CA in _chem_comp_bond. "
            "Achiral or non-peptide components such as glycine-like "
            "residues are not supported; the supported subset requires a "
            "chiral CA (e.g. CB or another heavy side-chain atom bonded "
            "to CA) to determine the L/D configuration".format(
                component_id, source_context
            )
        )
    if "CB" in chiral_candidates:
        chiral_atom = "CB"
    else:
        ca_coord = np.asarray(atoms_by_name["CA"].coord, dtype=float)
        chiral_atom = min(
            chiral_candidates,
            key=lambda name: (
                float(
                    np.linalg.norm(
                        np.asarray(atoms_by_name[name].coord, dtype=float)
                        - ca_coord
                    )
                ),
                name,
            ),
        )

    ccd_backbone = np.asarray(
        [
            atoms_by_name[name].coord
            for name in ("N", "CA", "C")
        ],
        dtype=float,
    )
    if ccd_backbone.shape != (3, 3) or not np.isfinite(ccd_backbone).all():
        raise ValueError(
            "CCD component {!r} from {} has a degenerate reference "
            "backbone: N, CA and C coordinates must be finite 3D points; "
            "cannot infer chirality or align the backbone".format(
                component_id, source_context
            )
        )
    backbone_names = ("N", "CA", "C")
    for first_index in range(3):
        for second_index in range(first_index + 1, 3):
            distance = float(
                np.linalg.norm(
                    ccd_backbone[first_index] - ccd_backbone[second_index]
                )
            )
            if (
                not math.isfinite(distance)
                or distance < _MIN_BACKBONE_PAIR_DISTANCE
            ):
                raise ValueError(
                    "CCD component {!r} from {} has a degenerate reference "
                    "backbone: atoms {}-{} are {:.6f} Angstrom apart "
                    "(minimum {:.3f} Angstrom); coincident or collapsed "
                    "N/CA/C atoms cannot define chirality or a backbone "
                    "alignment".format(
                        component_id,
                        source_context,
                        backbone_names[first_index],
                        backbone_names[second_index],
                        distance,
                        _MIN_BACKBONE_PAIR_DISTANCE,
                    )
                )
    backbone_area = 0.5 * float(
        np.linalg.norm(
            np.cross(
                ccd_backbone[1] - ccd_backbone[0],
                ccd_backbone[2] - ccd_backbone[0],
            )
        )
    )
    if (
        not math.isfinite(backbone_area)
        or backbone_area < _MIN_BACKBONE_TRIANGLE_AREA
    ):
        raise ValueError(
            "CCD component {!r} from {} has a degenerate reference "
            "backbone: N, CA and C are nearly collinear (triangle area "
            "{:.6f} Angstrom^2, minimum {:.3f} Angstrom^2); a collinear "
            "backbone cannot define chirality or a proper-rotation "
            "alignment".format(
                component_id,
                source_context,
                backbone_area,
                _MIN_BACKBONE_TRIANGLE_AREA,
            )
        )
    l_target = np.asarray(
        [
            l_reference_coords[name]
            for name in ("N", "CA", "C")
        ],
        dtype=float,
    )
    rotation_l, translation_l, _rmsd_l = _kabsch_proper(
        ccd_backbone, l_target
    )
    aligned_chiral = (
        rotation_l @ np.asarray(atoms_by_name[chiral_atom].coord, dtype=float)
        + translation_l
    )
    observed_volume = _signed_volume(
        l_reference_coords["N"],
        l_reference_coords["CA"],
        l_reference_coords["C"],
        aligned_chiral,
    )
    if (
        not math.isfinite(observed_volume)
        or abs(observed_volume) < _ACHIRAL_VOLUME_THRESHOLD
    ):
        raise ValueError(
            "CCD component {!r} from {} has no chiral CA centre: the signed "
            "volume of N-CA-C-{} in the standard L builder frame is "
            "{:.6f} Angstrom^3 (achirality threshold {:.3f}), indicating "
            "an achiral or planar CA; only peptide-like components with a "
            "chiral CA are supported".format(
                component_id,
                source_context,
                chiral_atom,
                float(observed_volume),
                _ACHIRAL_VOLUME_THRESHOLD,
            )
        )
    if observed_volume * l_reference_volume > 0.0:
        chirality = "L"
        parent = "A"
    else:
        chirality = "D"
        parent = "a"

    parent_frame = _builder_backbone_frame(parent)
    target_backbone = np.asarray(
        [parent_frame[name] for name in ("N", "CA", "C")], dtype=float
    )
    rotation, translation, alignment_rmsd = _kabsch_proper(
        ccd_backbone, target_backbone
    )
    if (
        not math.isfinite(alignment_rmsd)
        or alignment_rmsd > _MAX_BACKBONE_ALIGNMENT_RMSD
    ):
        raise ValueError(
            "CCD component {!r} from {} has a backbone geometry too "
            "distorted for the supported subset: the proper-rotation Kabsch "
            "alignment RMSD of N/CA/C to the builder's standard {!r} frame "
            "is {:.6f} Angstrom (maximum allowed {:.3f} Angstrom); the "
            "component's ideal backbone must match standard peptide "
            "backbone geometry within the alignment tolerance".format(
                component_id,
                source_context,
                parent,
                alignment_rmsd,
                _MAX_BACKBONE_ALIGNMENT_RMSD,
            )
        )
    geometry_sanity = _validate_heavy_atom_geometry(
        component_id=component_id,
        source_context=source_context,
        atoms=parsed.atoms,
        bonds=parsed.bonds,
    )
    aligned_coords: Dict[str, np.ndarray] = {}
    for atom_name in sidechain_order:
        coord = np.asarray(atoms_by_name[atom_name].coord, dtype=float)
        aligned_coords[atom_name] = rotation @ coord + translation

    # Convert aligned side-chain coordinates to internal coordinates on the
    # BFS tree using the exact calculateCoordinates convention:
    #   calculateCoordinates(refA=refs[0], refB=refs[1], refC=refs[2],
    #                        length, angle, dihedral)
    # places the new atom at this distance from refC, this angle between
    # refs[1]-refC-new, and this dihedral refs[0]-refs[1]-refC-new.
    placed_coords: Dict[str, np.ndarray] = {
        name: np.asarray(parent_frame[name], dtype=float)
        for name in _BACKBONE_ATOMS
    }
    placed_set = set(_BACKBONE_ATOMS)
    atom_specs: List[AtomSpec] = []

    def choose_reference(
        candidates: Sequence[str], parent_name: str, base_name: str
    ) -> Optional[Tuple[float, str]]:
        best: Optional[Tuple[float, str]] = None
        base = placed_coords[base_name]
        origin = placed_coords[parent_name]
        for candidate in candidates:
            if candidate in (base_name, parent_name):
                continue
            vector_b = base - origin
            vector_a = placed_coords[candidate] - origin
            area = float(np.linalg.norm(np.cross(vector_b, vector_a)))
            if not math.isfinite(area) or area < _MIN_REFERENCE_AREA:
                continue
            if best is None or area > best[0] + 1e-12:
                best = (area, candidate)
            elif abs(area - best[0]) <= 1e-12 and candidate < best[1]:
                best = (area, candidate)
        return best

    for atom_name in sidechain_order:
        atom = atoms_by_name[atom_name]
        parent_name = tree_parent[atom_name]
        target = aligned_coords[atom_name]

        placed_neighbors = [
            name
            for name in sorted_adjacency[parent_name]
            if name in placed_set
        ]
        if (
            parent_name in tree_parent
            and tree_parent[parent_name] in placed_neighbors
        ):
            ref_b = tree_parent[parent_name]
        elif placed_neighbors:
            ref_b = placed_neighbors[0]
        else:
            fallback = sorted(
                name for name in placed_set if name != parent_name
            )
            if not fallback:
                raise ValueError(
                    "CCD component {!r} from {}: atom {!r} has no placed "
                    "reference neighbour for parent {!r}".format(
                        component_id,
                        source_context,
                        atom_name,
                        parent_name,
                    )
                )
            ref_b = fallback[0]

        tier1 = [
            name
            for name in sorted_adjacency[ref_b]
            if name in placed_set
            and name not in (parent_name, ref_b)
        ]
        selected = choose_reference(tier1, parent_name, ref_b)
        if selected is None:
            tier2 = sorted(
                name
                for name in placed_set
                if name not in (ref_b, parent_name)
            )
            selected = choose_reference(tier2, parent_name, ref_b)
        if selected is None:
            raise ValueError(
                "CCD component {!r} from {}: could not choose three "
                "distinct non-collinear placed reference atoms for atom "
                "{!r} (parent {!r}, candidate {!r}); geometry is "
                "degenerate for the supported subset".format(
                    component_id,
                    source_context,
                    atom_name,
                    parent_name,
                    ref_b,
                )
            )
        ref_a = selected[1]
        refs = (ref_a, ref_b, parent_name)

        pos_a = placed_coords[ref_a]
        pos_b = placed_coords[ref_b]
        pos_c = placed_coords[parent_name]
        try:
            raw_length = float(np.linalg.norm(target - pos_c))
            raw_angle = _angle_degrees(pos_b, pos_c, target)
            raw_dihedral = _dihedral_degrees(
                pos_a, pos_b, pos_c, target
            )
        except ValueError as error:
            raise ValueError(
                "CCD component {!r} from {}: cannot compute internal "
                "coordinates for atom {!r} with refs {}: {}".format(
                    component_id,
                    source_context,
                    atom_name,
                    list(refs),
                    error,
                )
            ) from error
        length = _round_number(raw_length, "bond length")
        angle = _round_number(raw_angle, "bond angle")
        dihedral = _round_number(raw_dihedral, "dihedral")
        _validate_geometry_ranges(
            length=length,
            angle=angle,
            dihedral=dihedral,
            component_id=component_id,
            atom_name=atom_name,
            refs=refs,
            source_context=source_context,
        )
        atom_specs.append(
            AtomSpec(
                name=atom_name,
                element=atom.element.strip().upper(),
                refs=refs,
                length=length,
                angle=angle,
                dihedral=dihedral,
            )
        )
        placed_set.add(atom_name)
        placed_coords[atom_name] = target

    if not atom_specs:
        raise ValueError(
            "CCD component {!r} from {} produced an empty side-chain atom "
            "list; the supported subset requires at least one heavy "
            "side-chain atom bonded to the chiral CA".format(
                component_id, source_context
            )
        )

    atoms_tuple = tuple(atom_specs)
    raw_rotamers, rotamer_info = _infer_rotatable_dihedrals(
        heavy_names=heavy_names,
        adjacency=adjacency,
        sorted_adjacency=sorted_adjacency,
        heavy_bonds=heavy_bonds,
        tree_parent=tree_parent,
        sidechain_order=sidechain_order,
    )
    try:
        rotamer_dihedrals = normalize_rotamer_dihedrals(
            raw_rotamers,
            atoms_tuple,
            context="CCD component {!r} from {}".format(
                component_id, source_context
            ),
            parent=parent,
        )
    except ValueError as error:
        raise ValueError(
            "CCD component {!r} from {}: inferred rotamer_dihedrals are "
            "invalid: {}".format(component_id, source_context, error)
        ) from error
    rotamer_info = dict(rotamer_info)
    rotamer_info["dihedrals"] = [
        list(dihedral) for dihedral in rotamer_dihedrals
    ]
    rotamer_info["count"] = len(rotamer_dihedrals)
    preliminary_spec = ResidueSpec(
        key=_CCD_PREFIX + component_id,
        pdb_name=component_id,
        parent=parent,
        chirality=chirality,
        method="ccd",
        site="",
        atoms=atoms_tuple,
        provenance={},
        equivalent_to=None,
        rotamer_dihedrals=rotamer_dihedrals,
    )
    max_error, worst_atom = _verify_reconstruction(
        preliminary_spec,
        aligned_coords=aligned_coords,
        source_context=source_context,
    )

    skipped_reason_by_name = {
        detail["name"]: detail["reason"] for detail in skipped_details
    }
    formal_charges = {
        atom.name: atom.charge
        for atom in parsed.atoms
        if atom.charge is not None
    }
    charged_atoms = [
        {"name": atom.name, "charge": atom.charge}
        for atom in parsed.atoms
        if atom.charge not in (None, 0)
    ]
    leaving_atom_details = []
    for atom in parsed.atoms:
        if atom.leaving_flag is not True:
            continue
        skipped = atom.name in skipped_reason_by_name
        leaving_atom_details.append(
            {
                "name": atom.name,
                "element": atom.element.strip().upper(),
                "skipped": skipped,
                "status": "skipped" if skipped else "retained",
                "skip_reason": skipped_reason_by_name.get(atom.name),
            }
        )
    bond_order_counts: Dict[str, int] = {}
    for bond in parsed.bonds:
        order_key = bond.order if bond.order else "UNKNOWN"
        bond_order_counts[order_key] = bond_order_counts.get(order_key, 0) + 1
    aromatic_bonds = sorted(
        sorted((bond.atom1, bond.atom2))
        for bond in parsed.bonds
        if bond.aromatic_flag is True
    )
    heavy_bond_orders = {
        "{}-{}".format(atom1, atom2): (bond.order or "UNKNOWN")
        for (atom1, atom2), bond in sorted(heavy_bonds.items())
    }
    chem_comp_metadata: Dict[str, Any] = {
        "formal_charges": formal_charges,
        "charged_atoms": charged_atoms,
        "leaving_atoms": [
            detail["name"] for detail in leaving_atom_details
        ],
        "leaving_atom_details": leaving_atom_details,
        "bond_order_counts": bond_order_counts,
        "heavy_bond_orders": heavy_bond_orders,
        "aromatic_bonds": [list(pair) for pair in aromatic_bonds],
        "notes": (
            "Formal charges, leaving-atom flags, bond value orders and "
            "aromatic flags are recorded as parsed from the wwPDB CCD CIF "
            "for metadata/inference purposes. No protonation state, "
            "tautomer, partial-charge or full charge model is applied; "
            "heavy leaving atoms are retained under the existing "
            "hydrogen/OXT-only skip policy."
        ),
    }

    provenance: Dict[str, Any] = {
        "mode": "ccd",
        "component_id": component_id,
        "component_name": parsed.name,
        "formula": parsed.formula,
        "component_type": parsed.component_type,
        "source": "wwPDB CCD",
        "source_url": source_url,
        "cache_path": cache_path,
        "cache_status": cache_status,
        "offline": bool(offline),
        "retrieved_at": retrieved_at,
        "retrieved_date": retrieved_date,
        "retrieved_at_source": retrieved_at_source,
        "sha256": sha256,
        "skipped_atoms": list(skipped_names),
        "skipped_atom_details": list(skipped_details),
        "chem_comp_metadata": chem_comp_metadata,
        "rotamers": rotamer_info,
        "backbone_policy": {
            "method": "kabsch_proper_rotation",
            "backbone_source": (
                "PeptideConstructor standard parent geometry "
                "(not CCD backbone internal geometry)"
            ),
            "parent_key": parent,
            "builder_frame": "PeptideBuilder.initialize_res({!r})".format(
                parent
            ),
            "aligned_atoms": ["N", "CA", "C"],
            "kabsch_rmsd_angstrom": float(round(alignment_rmsd, 6)),
            "max_kabsch_rmsd_angstrom": float(
                _MAX_BACKBONE_ALIGNMENT_RMSD
            ),
            "o_atom_policy": (
                "Builder standard O is used only as a placement reference "
                "if selected in refs; CCD O coordinates are ignored (not "
                "aligned and never used to place side-chain atoms)"
            ),
            "sidechain_coordinate_source": (
                "CCD ideal coordinates aligned by the N/CA/C Kabsch "
                "transform"
            ),
        },
        "chirality_method": {
            "method": "signed_volume_at_CA",
            "chiral_atom": chiral_atom,
            "reference_frame": (
                "PeptideBuilder.initialize_res('A') standard L backbone "
                "plus CB"
            ),
            "l_reference_signed_volume_angstrom3": float(
                round(l_reference_volume, 6)
            ),
            "observed_signed_volume_angstrom3": float(
                round(observed_volume, 6)
            ),
            "l_reference_sign": (
                1.0 if l_reference_volume > 0.0 else -1.0
            ),
            "achiral_threshold_angstrom3": float(
                _ACHIRAL_VOLUME_THRESHOLD
            ),
            "inferred_chirality": chirality,
            "parent_key": parent,
        },
        "rounding": {
            "decimal_places": int(_ROUND_DECIMALS),
            "length_range_angstrom": [
                float(_LENGTH_RANGE[0]),
                float(_LENGTH_RANGE[1]),
            ],
            "angle_range_degrees": [
                float(_ANGLE_RANGE[0]),
                float(_ANGLE_RANGE[1]),
            ],
            "dihedral_range_degrees": [
                float(_DIHEDRAL_RANGE[0]),
                float(_DIHEDRAL_RANGE[1]),
            ],
            "reconstruction_tolerance_angstrom": float(
                _RECONSTRUCTION_TOLERANCE
            ),
        },
        "max_reconstruction_error_angstrom": float(max_error),
        "verification": {
            "method": (
                "PeptideBuilder.initialize_res(SpecGeo(spec, "
                "geometry(parent)))"
            ),
            "verified_sidechain_atoms": [
                atom.name for atom in atoms_tuple
            ],
            "max_error_angstrom": float(max_error),
            "worst_atom": worst_atom,
            "tolerance_angstrom": float(_RECONSTRUCTION_TOLERANCE),
        },
        "geometry_sanity": geometry_sanity,
        "notes": (
            "Real wwPDB CCD component converted to a PeptideConstructor "
            "ResidueSpec with standard builder backbone geometry; "
            "Kabsch-aligned CCD ideal side-chain coordinates were "
            "converted to ordered internal coordinates on a BFS spanning "
            "tree rooted at backbone N/CA/C/O. OXT and hydrogen atoms are "
            "skipped; CCD backbone internal geometry is not used. "
            "Rotatable side-chain dihedrals are inferred from acyclic "
            "single bonds in the CCD heavy-atom graph; formal charges, "
            "leaving-atom flags and bond orders are recorded as parsed "
            "metadata only (no full charge/protonation model). Heavy-atom "
            "bond lengths and angles are sanity-checked against covalent "
            "radii and angle bounds before conversion (see "
            "geometry_sanity). For cache "
            "hits retrieved_at/retrieved_date are the cached CIF file "
            "modification time in UTC (retrieved_at_source="
            "'cache_file_mtime'); fetched components use the actual fetch "
            "time (retrieved_at_source='fetch_time')."
        ),
    }
    return ResidueSpec(
        key=_CCD_PREFIX + component_id,
        pdb_name=component_id,
        parent=parent,
        chirality=chirality,
        method="ccd",
        site="",
        atoms=atoms_tuple,
        provenance=provenance,
        equivalent_to=None,
        rotamer_dihedrals=rotamer_dihedrals,
    )


class CCDProvider:
    """Resolve wwPDB CCD CIF components into ``ResidueSpec`` objects.

    Parameters
    ----------
    cache_dir : str or pathlib.Path, optional
        Directory holding ``<ID>.cif`` cache files. When omitted the
        ``PEPTIDECONSTRUCTOR_CCD_CACHE`` environment variable is used when
        non-empty, otherwise the platform user cache directory (see module
        docstring). The directory is created lazily only when a fetched CIF
        is written. An existing path that is not a directory raises
        ``ValueError`` during construction; a missing directory is allowed.
    offline : bool, optional
        When True (default False) no network request is ever made; missing
        cache entries raise ``FileNotFoundError`` with a clear hint.
    timeout : float, optional
        Network timeout in seconds for ``urllib.request.urlopen`` (default
        30.0; must be a positive finite number).
    """

    def __init__(
        self,
        cache_dir: Optional[Any] = None,
        offline: bool = False,
        timeout: float = 30.0,
    ):
        if not isinstance(offline, bool):
            raise ValueError(
                "offline must be a bool, got {}".format(
                    type(offline).__name__
                )
            )
        if isinstance(timeout, bool) or not isinstance(timeout, (int, float)):
            raise ValueError(
                "timeout must be a positive finite number of seconds, got "
                "{!r}".format(timeout)
            )
        try:
            timeout_value = float(timeout)
        except OverflowError as error:
            raise ValueError(
                "timeout must be a positive finite number of seconds, got "
                "{!r}".format(timeout)
            ) from error
        if not math.isfinite(timeout_value) or timeout_value <= 0.0:
            raise ValueError(
                "timeout must be a positive finite number of seconds, got "
                "{!r}".format(timeout)
            )
        self.cache_dir: Path = _resolve_cache_dir(cache_dir)
        if self.cache_dir.exists() and not self.cache_dir.is_dir():
            raise ValueError(
                "CCD cache path {} is not a directory".format(
                    self.cache_dir
                )
            )
        self.offline: bool = offline
        self.timeout: float = timeout_value
        self._spec_cache: Dict[str, ResidueSpec] = {}
        self._component_cache: Dict[str, CCDComponent] = {}

    @staticmethod
    def normalize_id(component_id: str) -> str:
        """Normalize and validate a CCD component ID."""
        return normalize_ccd_id(component_id)

    def cache_path_for(self, component_id: str) -> Path:
        """Return the cache CIF path for a component ID (no file access)."""
        normalized = normalize_ccd_id(component_id)
        return self.cache_dir / "{}.cif".format(normalized)

    def is_cached(self, component_id: str) -> bool:
        """Return whether the cache CIF file exists for a component ID."""
        return self.cache_path_for(component_id).is_file()

    def list_cached_ids(self) -> List[str]:
        """Return sorted component IDs for cached ``<ID>.cif`` files.

        Only regular files named exactly ``<ID>.cif`` with an uppercase
        alphanumeric three-character ID are listed; non-CIF files, temporary
        files, directories and lowercase/malformed names are ignored. This
        method never parses CIF content, never performs network access and
        never creates the cache directory. A missing or unreadable cache
        directory returns an empty list.
        """
        try:
            entries = list(self.cache_dir.iterdir())
        except OSError:
            return []
        cached_ids: List[str] = []
        for entry in entries:
            name = entry.name
            if not name.endswith(".cif"):
                continue
            stem = name[: -len(".cif")]
            if not _CCD_ID_RE.fullmatch(stem):
                continue
            try:
                if entry.is_file():
                    cached_ids.append(stem)
            except OSError:
                continue
        return sorted(cached_ids)

    @property
    def resolved_ids(self) -> Tuple[str, ...]:
        """Return normalized component IDs resolved and cached in memory."""
        return tuple(sorted(self._spec_cache))

    def _fetch_bytes(self, component_id: str, url: str) -> bytes:
        cache_path = self.cache_dir / "{}.cif".format(component_id)
        request = urllib.request.Request(
            url,
            headers={"User-Agent": "PeptideConstructor-CCDProvider/1.0"},
        )
        try:
            response = urllib.request.urlopen(
                request, timeout=self.timeout
            )
        except urllib.error.HTTPError as error:
            if error.code in (404, 410):
                raise FileNotFoundError(
                    "CCD component {!r} was not found at RCSB: HTTP {} "
                    "for {} (cache path {}, offline=False). Check the "
                    "component ID or place the CIF file in the cache "
                    "directory.".format(
                        component_id, error.code, url, cache_path
                    )
                ) from error
            raise OSError(
                "Failed to fetch CCD component {!r} from {}: HTTP {} "
                "(cache path {}); retry later, provide a cached CIF, or "
                "use offline=True with a pre-populated cache.".format(
                    component_id, error.code, url, cache_path
                )
            ) from error
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            raise OSError(
                "Failed to fetch CCD component {!r} from {}: {} (cache "
                "path {}); check network access or place {}.cif in the "
                "cache directory for offline use.".format(
                    component_id, url, error, cache_path, component_id
                )
            ) from error
        try:
            with response:
                status = getattr(response, "status", None)
                if isinstance(status, int) and status != 200:
                    raise OSError(
                        "unexpected HTTP status {}".format(status)
                    )
                data = response.read()
        except OSError as error:
            raise OSError(
                "Failed to read CCD response for component {!r} from {}: "
                "{} (cache path {})".format(
                    component_id, url, error, cache_path
                )
            ) from error
        if not isinstance(data, (bytes, bytearray)):
            raise OSError(
                "Failed to fetch CCD component {!r} from {}: response "
                "body is not bytes".format(component_id, url)
            )
        return bytes(data)

    def _atomic_write_cache(
        self, cache_path: Path, data: bytes, component_id: str
    ) -> None:
        cache_dir = cache_path.parent
        try:
            cache_dir.mkdir(parents=True, exist_ok=True)
        except OSError as error:
            raise OSError(
                "Could not create CCD cache directory {} for component "
                "{!r}: {}".format(cache_dir, component_id, error)
            ) from error
        if not cache_dir.is_dir():
            raise OSError(
                "CCD cache path {} for component {!r} is not a "
                "directory".format(cache_dir, component_id)
            )
        temp_path: Optional[Path] = None
        fd: Optional[int] = None
        try:
            for _attempt in range(100):
                candidate = cache_dir / ".{}.{}.{}.tmp".format(
                    cache_path.name, os.getpid(), os.urandom(8).hex()
                )
                try:
                    fd = os.open(
                        str(candidate),
                        os.O_WRONLY | os.O_CREAT | os.O_EXCL,
                        0o666,
                    )
                except FileExistsError:
                    continue
                temp_path = candidate
                break
            if fd is None or temp_path is None:
                raise OSError(
                    "could not allocate a unique temporary file in {}".format(
                        cache_dir
                    )
                )
            handle = os.fdopen(fd, "wb")
            fd = None
            with handle:
                handle.write(data)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(str(temp_path), str(cache_path))
            temp_path = None
        except OSError as error:
            raise OSError(
                "Could not write CCD cache file {} for component {!r}: "
                "{}".format(cache_path, component_id, error)
            ) from error
        finally:
            if fd is not None:
                try:
                    os.close(fd)
                except OSError:
                    pass
            if temp_path is not None:
                try:
                    os.unlink(str(temp_path))
                except OSError:
                    pass

    def _resolve_bytes(
        self,
        normalized: str,
        raw_bytes: bytes,
        *,
        cache_path: Path,
        source_url: str,
        cache_status: str,
        fetched: bool,
    ) -> ResidueSpec:
        source_label = _parse_source_label(
            normalized, str(cache_path), cache_status, source_url
        )
        if cache_status == "cache_hit":
            retrieved_at = _cache_file_mtime_timestamp(cache_path)
            retrieved_at_source = "cache_file_mtime"
        else:
            retrieved_at = _utc_timestamp()
            retrieved_at_source = "fetch_time"
        retrieved_date = retrieved_at[:10]
        sha256 = hashlib.sha256(raw_bytes).hexdigest()
        try:
            text = raw_bytes.decode("utf-8")
        except UnicodeDecodeError as error:
            raise ValueError(
                "{} is not valid UTF-8: {}".format(source_label, error)
            ) from error
        try:
            parsed = _parse_ccd_cif(
                text,
                expected_id=normalized,
                source_label=source_label,
            )
        except ValueError as error:
            message = str(error)
            if normalized in message or str(cache_path) in message:
                raise
            raise ValueError(
                "{} (component {!r}, cache path {})".format(
                    message, normalized, cache_path
                )
            ) from error
        spec = _convert_parsed_component(
            parsed,
            cache_path=str(cache_path),
            source_url=source_url,
            sha256=sha256,
            cache_status=cache_status,
            offline=self.offline,
            retrieved_at=retrieved_at,
            retrieved_date=retrieved_date,
            retrieved_at_source=retrieved_at_source,
        )
        if fetched:
            self._atomic_write_cache(cache_path, raw_bytes, normalized)
        component = CCDComponent(
            component_id=parsed.component_id,
            name=parsed.name,
            formula=parsed.formula,
            component_type=parsed.component_type,
            atoms=parsed.atoms,
            bonds=parsed.bonds,
            source_url=source_url,
            cache_path=str(cache_path),
            sha256=sha256,
            cache_status=cache_status,
            offline=self.offline,
            retrieved_at=retrieved_at,
            retrieved_date=retrieved_date,
            provenance=copy.deepcopy(dict(spec.provenance)),
        )
        self._spec_cache[normalized] = spec
        self._component_cache[normalized] = component
        return spec

    def resolve_spec(self, component_id: str) -> ResidueSpec:
        """Resolve a CCD component into a ``ResidueSpec``.

        The CIF is read from ``<cache_dir>/<ID>.cif`` when present; otherwise
        it is fetched from RCSB when online. Fetched CIFs are parsed,
        converted and geometrically verified before being written atomically
        to the cache, so malformed or unsupported components are never cached
        as valid. Results are cached in memory per normalized component ID.
        """
        normalized = normalize_ccd_id(component_id)
        cached_spec = self._spec_cache.get(normalized)
        if cached_spec is not None:
            return cached_spec
        cache_path = self.cache_dir / "{}.cif".format(normalized)
        source_url = CCD_SOURCE_URL_TEMPLATE.format(component_id=normalized)
        if cache_path.exists():
            if not cache_path.is_file():
                raise ValueError(
                    "CCD cache path {} for component {!r} exists but is "
                    "not a regular file".format(cache_path, normalized)
                )
            try:
                raw_bytes = cache_path.read_bytes()
            except OSError as error:
                raise OSError(
                    "Could not read cached CCD CIF for component {!r} at "
                    "{}: {}".format(normalized, cache_path, error)
                ) from error
            return self._resolve_bytes(
                normalized,
                raw_bytes,
                cache_path=cache_path,
                source_url=source_url,
                cache_status="cache_hit",
                fetched=False,
            )
        if self.offline:
            raise FileNotFoundError(
                "CCD component {!r} CIF not found in cache at {} and "
                "offline mode forbids network access. Place {}.cif in "
                "{} or enable network access (CLI: omit --ccd-offline; "
                "API: offline=False) to fetch {}.".format(
                    normalized,
                    cache_path,
                    normalized,
                    self.cache_dir,
                    source_url,
                )
            )
        raw_bytes = self._fetch_bytes(normalized, source_url)
        return self._resolve_bytes(
            normalized,
            raw_bytes,
            cache_path=cache_path,
            source_url=source_url,
            cache_status="fetched",
            fetched=True,
        )

    def resolve_cached_spec(self, component_id: str) -> ResidueSpec:
        """Resolve a CCD component strictly from cache without network I/O.

        Returns the in-memory resolved spec when the component was already
        resolved, otherwise reads ``<cache_dir>/<ID>.cif`` and applies the
        same parsing, conversion, geometric verification and provenance rules
        as :meth:`resolve_spec` (including ``offline`` provenance reflecting
        the provider's configured flag). No network request is ever made,
        even when ``offline=False``; a missing cache file raises
        :class:`FileNotFoundError` rather than fetching, and malformed or
        unsupported cached CIFs raise the same clear ``ValueError`` naming
        the component and cache path as :meth:`resolve_spec`.
        """
        normalized = normalize_ccd_id(component_id)
        cached_spec = self._spec_cache.get(normalized)
        if cached_spec is not None:
            return cached_spec
        cache_path = self.cache_dir / "{}.cif".format(normalized)
        if not cache_path.exists():
            raise FileNotFoundError(
                "CCD component {!r} has no cached CIF at {}; "
                "resolve_cached_spec() never performs network access. "
                "Place {}.cif in {} or use resolve_spec() with an online "
                "provider.".format(
                    normalized,
                    cache_path,
                    normalized,
                    self.cache_dir,
                )
            )
        if not cache_path.is_file():
            raise ValueError(
                "CCD cache path {} for component {!r} exists but is not a "
                "regular file".format(cache_path, normalized)
            )
        try:
            raw_bytes = cache_path.read_bytes()
        except OSError as error:
            raise OSError(
                "Could not read cached CCD CIF for component {!r} at {}: "
                "{}".format(normalized, cache_path, error)
            ) from error
        source_url = CCD_SOURCE_URL_TEMPLATE.format(component_id=normalized)
        return self._resolve_bytes(
            normalized,
            raw_bytes,
            cache_path=cache_path,
            source_url=source_url,
            cache_status="cache_hit",
            fetched=False,
        )

    def get_spec(self, component_id: str) -> ResidueSpec:
        """Alias of :meth:`resolve_spec`."""
        return self.resolve_spec(component_id)

    def load_component(self, component_id: str) -> CCDComponent:
        """Return the parsed ``CCDComponent`` for a component ID.

        This resolves the component through :meth:`resolve_spec` when needed,
        so the same validation, provenance and caching rules apply.
        """
        normalized = normalize_ccd_id(component_id)
        cached_component = self._component_cache.get(normalized)
        if cached_component is not None:
            return cached_component
        self.resolve_spec(normalized)
        return self._component_cache[normalized]

    def component(self, component_id: str) -> CCDComponent:
        """Alias of :meth:`load_component`."""
        return self.load_component(component_id)

    def get_component(self, component_id: str) -> CCDComponent:
        """Alias of :meth:`load_component`."""
        return self.load_component(component_id)
