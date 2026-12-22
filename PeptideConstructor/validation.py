"""Geometry and stereochemistry checks for built peptide structures.

The checks are deliberately limited to geometry and stereochemistry. They
compare backbone bond lengths and angles against the reference constants in
:mod:`PeptideConstructor.Geometry`, compare spec-residue side-chain bond
lengths and angles against the residue spec, check peptide-bond planarity, cap
and OXT placement, CA chirality against a supplied (optionally D/L) sequence,
and simple heavy-atom clashes. Passing these checks says nothing about
energetics or stability: no force field is evaluated, no energy is computed,
and no coordinate is modified.

Only ``validate_structure(..., strict=True)`` raises an exception; the
default behaviour is to report issues and leave the structure untouched.
"""

import math
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple, Union

from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.vectors import calc_angle, calc_dihedral

from . import PeptideBuilder, residue_library
from .Geometry import Geo, geometry

__all__ = [
    "THREE_TO_ONE",
    "PeptideValidationError",
    "ValidationIssue",
    "ValidationReport",
    "validate_structure",
]

# Standard amino acids only; the deprecated Bio.PDB.Polypeptide helpers
# are intentionally avoided.
THREE_TO_ONE: Dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

_CAP_RESIDUES = ("ACE", "NME")
_STANDARD_BACKBONE = ("N", "CA", "C", "O")
_ONE_TO_THREE = {letter: name for name, letter in THREE_TO_ONE.items()}


@dataclass(frozen=True)
class ValidationIssue:
    """One reported geometry or stereochemistry problem."""

    severity: str
    code: str
    residue_id: Optional[int]
    message: str
    value: Optional[float] = None
    expected: Optional[float] = None


@dataclass
class ValidationReport:
    """Collection of issues found by :func:`validate_structure`."""

    issues: List[ValidationIssue] = field(default_factory=list)

    @property
    def errors(self) -> List[ValidationIssue]:
        return [
            issue for issue in self.issues if issue.severity == "error"
        ]

    @property
    def warnings(self) -> List[ValidationIssue]:
        return [
            issue for issue in self.issues if issue.severity == "warning"
        ]

    @property
    def ok(self) -> bool:
        """True when no error was reported; warnings do not invalidate."""
        return not self.errors

    def summary(self) -> str:
        """Return a human-readable multi-line summary of all issues."""
        lines = [
            "Validation: {} error(s), {} warning(s).".format(
                len(self.errors), len(self.warnings)
            )
        ]
        for issue in self.issues:
            location = (
                "residue {}".format(issue.residue_id)
                if issue.residue_id is not None
                else "structure"
            )
            detail = ""
            if issue.value is not None and issue.expected is not None:
                detail = " (value={:.3f}, expected={:.3f})".format(
                    issue.value, issue.expected
                )
            lines.append(
                "- [{}] {} @ {}: {}{}".format(
                    issue.severity,
                    issue.code,
                    location,
                    issue.message,
                    detail,
                )
            )
        return "\n".join(lines)

    def to_dict(self) -> Dict[str, object]:
        """Return a JSON-serializable dictionary representation."""
        return {
            "ok": self.ok,
            "summary": self.summary(),
            "errors": len(self.errors),
            "warnings": len(self.warnings),
            "issues": [
                {
                    "severity": issue.severity,
                    "code": issue.code,
                    "residue_id": issue.residue_id,
                    "message": issue.message,
                    "value": _normalize_issue_number(issue.value),
                    "expected": _normalize_issue_number(issue.expected),
                }
                for issue in self.issues
            ],
        }

    def raise_if_invalid(self) -> None:
        """Raise :class:`PeptideValidationError` when the report has errors."""
        if not self.ok:
            raise PeptideValidationError(self.summary())


class PeptideValidationError(ValueError):
    """Raised when structural validation finds one or more errors."""


def _get_chain(structure: Structure, model_id: int, chain_id: str) -> Chain:
    """Return ``structure[model_id][chain_id]`` with a clear error message."""
    try:
        model = structure[model_id]
    except KeyError as error:
        raise ValueError(
            "Model {} not found in the structure".format(model_id)
        ) from error
    try:
        return model[chain_id]
    except KeyError as error:
        available = [chain.id for chain in model.get_chains()]
        raise ValueError(
            "Chain {!r} not found in model {} (available chains: {})".format(
                chain_id, model_id, available
            )
        ) from error


def _atom(residue: Residue, name: str) -> Optional[Atom]:
    """Return an atom by name, or ``None`` when the atom is missing."""
    return residue[name] if name in residue else None


def _atoms(residue: Residue, names: Sequence[str]) -> Optional[Tuple[Atom, ...]]:
    """Return all requested atoms, or ``None`` if any of them is missing."""
    atoms = []
    for name in names:
        atom = _atom(residue, name)
        if atom is None:
            return None
        atoms.append(atom)
    return tuple(atoms)


def _distance(atom_a: Atom, atom_b: Atom) -> float:
    a = atom_a.coord
    b = atom_b.coord
    return float(
        math.sqrt(
            (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
        )
    )


def _angle_degrees(atom_a: Atom, atom_b: Atom, atom_c: Atom) -> float:
    return float(
        math.degrees(
            calc_angle(
                atom_a.get_vector(), atom_b.get_vector(), atom_c.get_vector()
            )
        )
    )


def _dihedral_degrees(
    atom_a: Atom, atom_b: Atom, atom_c: Atom, atom_d: Atom
) -> float:
    return float(
        math.degrees(
            calc_dihedral(
                atom_a.get_vector(),
                atom_b.get_vector(),
                atom_c.get_vector(),
                atom_d.get_vector(),
            )
        )
    )


def _signed_volume(
    point_a: Sequence[float],
    point_b: Sequence[float],
    point_c: Sequence[float],
    point_d: Sequence[float],
) -> float:
    """Return ``dot(cross(b - a, c - a), d - a)`` for four points."""
    b = (point_b[0] - point_a[0], point_b[1] - point_a[1], point_b[2] - point_a[2])
    c = (point_c[0] - point_a[0], point_c[1] - point_a[1], point_c[2] - point_a[2])
    d = (point_d[0] - point_a[0], point_d[1] - point_a[1], point_d[2] - point_a[2])
    normal = (
        b[1] * c[2] - b[2] * c[1],
        b[2] * c[0] - b[0] * c[2],
        b[0] * c[1] - b[1] * c[0],
    )
    return float(normal[0] * d[0] + normal[1] * d[1] + normal[2] * d[2])


def _chirality_volume(residue: Residue) -> float:
    """Signed volume of N, CA, C and CB around CA."""
    return float(
        _signed_volume(
            residue["N"].coord,
            residue["CA"].coord,
            residue["C"].coord,
            residue["CB"].coord,
        )
    )


@lru_cache(maxsize=None)
def _l_chirality_sign() -> float:
    """Sign of the CA chirality volume expected for an L residue.

    The reference is computed once from the builder's own L-alanine geometry
    so the sign convention stays tied to the code that generates peptides.
    """
    alanine = next(iter(PeptideBuilder.initialize_res("A")[0]["A"]))
    return 1.0 if _chirality_volume(alanine) > 0 else -1.0


def _normalize_issue_number(value):
    """Return a built-in finite Python float/int (or ``None``) for an issue."""
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if type(value) is int:
        return value
    if type(value) is float:
        return value if math.isfinite(value) else None
    try:
        converted = float(value)
    except (TypeError, ValueError, OverflowError):
        return value
    return converted if math.isfinite(converted) else None


def _add_issue(
    report: ValidationReport,
    severity: str,
    code: str,
    residue_id: Optional[int],
    message: str,
    value: Optional[float] = None,
    expected: Optional[float] = None,
) -> None:
    report.issues.append(
        ValidationIssue(
            severity=severity,
            code=code,
            residue_id=residue_id,
            message=message,
            value=_normalize_issue_number(value),
            expected=_normalize_issue_number(expected),
        )
    )


def _check_duplicate_atoms(
    report: ValidationReport, residue: Residue
) -> None:
    counts: Dict[str, int] = {}
    for atom in residue.get_atoms():
        name = atom.get_name()
        counts[name] = counts.get(name, 0) + 1
    for name in sorted(counts):
        if counts[name] > 1:
            _add_issue(
                report,
                "error",
                "duplicate_atom",
                residue.id[1],
                "Atom {} appears {} times".format(name, counts[name]),
            )


def _check_missing_atoms(
    report: ValidationReport, residue: Residue, required: Sequence[str]
) -> None:
    for name in required:
        if name not in residue:
            _add_issue(
                report,
                "error",
                "missing_atom",
                residue.id[1],
                "Missing required atom {}".format(name),
            )


def _check_oxt_position(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
    is_cap: bool,
) -> None:
    """Check OXT placement; a missing OXT is not an error."""
    if not any(atom.get_name() == "OXT" for atom in residue.get_atoms()):
        return
    if position == n_residues - 1 and not is_cap:
        return
    _add_issue(
        report,
        "error",
        "oxt_position",
        residue.id[1],
        "OXT is only allowed on the last residue of a chain and "
        "must not be placed on an ACE/NME cap",
    )


def _check_standard_residue(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
) -> None:
    _check_duplicate_atoms(report, residue)
    _check_oxt_position(report, residue, position, n_residues, is_cap=False)
    _check_missing_atoms(report, residue, _STANDARD_BACKBONE)


def _check_library_residue(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
    spec,
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    non_finite_residues=None,
) -> None:
    _check_duplicate_atoms(report, residue)
    _check_oxt_position(report, residue, position, n_residues, is_cap=False)
    required = _STANDARD_BACKBONE + tuple(
        atom.name for atom in spec.atoms
    )
    _check_missing_atoms(report, residue, required)
    _check_sidechain_geometry(
        report,
        residue,
        spec,
        bond_tolerance,
        angle_tolerance,
        non_finite_residues,
    )


def _atom_has_finite_coordinates(atom: Atom) -> bool:
    raw_coord = atom.get_coord()
    try:
        coords = tuple(float(raw_coord[index]) for index in range(3))
    except (TypeError, ValueError, IndexError):
        return False
    return all(math.isfinite(value) for value in coords)


def _check_sidechain_geometry(
    report: ValidationReport,
    residue: Residue,
    spec,
    bond_tolerance: float,
    angle_tolerance: float,
    non_finite_residues=None,
) -> None:
    """Check spec side-chain bond lengths and angles against the reference.

    Each spec atom is placed from its three references, so the bond
    ``atom -- refs[2]`` is compared with ``length`` and the angle
    ``refs[1] -- refs[2] -- atom`` with ``angle``. Atoms whose own or
    reference coordinates are missing or non-finite, or whose spec fields are
    malformed, are skipped: their structural problems are reported by the
    atom-presence and non-finite-coordinate checks instead of generating
    misleading geometry warnings.
    """
    if id(residue) in (non_finite_residues or ()):
        return
    atom_specs = getattr(spec, "atoms", None)
    if not atom_specs:
        return
    residue_id = residue.id[1]
    for atom_spec in atom_specs:
        try:
            name = atom_spec.name
            refs = tuple(atom_spec.refs)
            expected_length = float(atom_spec.length)
            expected_angle = float(atom_spec.angle)
        except (AttributeError, OverflowError, TypeError, ValueError):
            continue
        if (
            not isinstance(name, str)
            or not name
            or len(refs) != 3
            or not all(isinstance(ref, str) and ref for ref in refs)
            or len(set(refs)) != 3
            or name in refs
        ):
            continue
        if not (
            math.isfinite(expected_length)
            and math.isfinite(expected_angle)
        ):
            continue

        atom = _atom(residue, name)
        ref_atoms = _atoms(residue, refs)
        if atom is None or ref_atoms is None:
            continue
        if not all(
            _atom_has_finite_coordinates(item)
            for item in (atom,) + ref_atoms
        ):
            continue

        _, ref_b, ref_c = ref_atoms
        try:
            _check_distance(
                report,
                residue_id,
                atom,
                ref_c,
                "{}-{}".format(name, refs[2]),
                expected_length,
                bond_tolerance,
            )
            _check_angle(
                report,
                residue_id,
                ref_b,
                ref_c,
                atom,
                "{}-{}-{}".format(refs[1], refs[2], name),
                expected_angle,
                angle_tolerance,
            )
        except (
            ArithmeticError,
            AttributeError,
            IndexError,
            TypeError,
            ValueError,
        ):
            continue


def _check_cap_residue(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
) -> None:
    name = residue.get_resname().strip()
    residue_id = residue.id[1]
    _check_duplicate_atoms(report, residue)
    _check_oxt_position(report, residue, position, n_residues, is_cap=True)

    if name == "ACE":
        if position != 0:
            _add_issue(
                report,
                "error",
                "cap_position",
                residue_id,
                "ACE must be the first residue of the chain",
            )
        _check_missing_atoms(report, residue, ("CH3", "C", "O"))
        if "N" in residue:
            _add_issue(
                report,
                "error",
                "cap_atoms",
                residue_id,
                "ACE must not contain a backbone N atom",
            )
        return

    if position != n_residues - 1:
        _add_issue(
            report,
            "error",
            "cap_position",
            residue_id,
            "NME must be the last residue of the chain",
        )
    _check_missing_atoms(report, residue, ("N", "CH3"))
    for atom_name in ("C", "O"):
        if atom_name in residue:
            _add_issue(
                report,
                "error",
                "cap_atoms",
                residue_id,
                "NME must not contain a {} atom".format(atom_name),
            )


def _check_non_finite_coordinates(
    report: ValidationReport, chain: Chain
) -> set:
    """Report non-finite atom coordinates and return affected residue ids.

    The returned set contains ``id(residue)`` values so downstream geometry,
    chirality and clash checks can skip residues whose coordinates cannot be
    compared meaningfully.
    """
    affected = set()
    for residue in chain.get_residues():
        residue_id = residue.id[1]
        resname = residue.get_resname().strip()
        for atom in residue.get_atoms():
            raw_coord = atom.get_coord()
            try:
                coords = tuple(
                    float(raw_coord[index]) for index in range(3)
                )
            except (TypeError, ValueError, IndexError):
                coords = None
            finite = coords is not None and all(
                math.isfinite(value) for value in coords
            )
            if finite:
                continue
            affected.add(id(residue))
            if coords is not None:
                coords_text = "({}, {}, {})".format(*coords)
            else:
                coords_text = repr(raw_coord)
            _add_issue(
                report,
                "error",
                "non_finite_coordinate",
                residue_id,
                "Atom {} of residue {} {} has non-finite coordinates "
                "{}".format(
                    atom.get_name(), resname, residue_id, coords_text
                ),
            )
    return affected


def _check_distance(
    report: ValidationReport,
    residue_id: int,
    atom_a: Atom,
    atom_b: Atom,
    label: str,
    expected: float,
    tolerance: float,
) -> None:
    value = _distance(atom_a, atom_b)
    if abs(value - expected) > tolerance:
        _add_issue(
            report,
            "warning",
            "bond_length",
            residue_id,
            "Bond {} deviates from the reference length".format(label),
            value=value,
            expected=expected,
        )


def _check_angle(
    report: ValidationReport,
    residue_id: int,
    atom_a: Atom,
    atom_b: Atom,
    atom_c: Atom,
    label: str,
    expected: float,
    tolerance: float,
) -> None:
    value = _angle_degrees(atom_a, atom_b, atom_c)
    if abs(value - expected) > tolerance:
        _add_issue(
            report,
            "warning",
            "bond_angle",
            residue_id,
            "Angle {} deviates from the reference value".format(label),
            value=value,
            expected=expected,
        )


def _check_backbone_geometry(
    report: ValidationReport,
    standard: Sequence[Tuple[int, Residue, str]],
    bond_tolerance: float,
    angle_tolerance: float,
    omega_tolerance: float,
    non_finite_residues=None,
) -> None:
    bad_residues = non_finite_residues or ()
    for index, (position, residue, one_letter) in enumerate(standard):
        if id(residue) in bad_residues:
            continue
        residue_id = residue.id[1]
        geo = geometry(one_letter)

        n_ca = _atoms(residue, ("N", "CA"))
        if n_ca is not None:
            _check_distance(
                report,
                residue_id,
                n_ca[0],
                n_ca[1],
                "N-CA",
                geo.CA_N_length,
                bond_tolerance,
            )
        ca_c = _atoms(residue, ("CA", "C"))
        if ca_c is not None:
            _check_distance(
                report,
                residue_id,
                ca_c[0],
                ca_c[1],
                "CA-C",
                geo.CA_C_length,
                bond_tolerance,
            )
        c_o = _atoms(residue, ("C", "O"))
        if c_o is not None:
            _check_distance(
                report,
                residue_id,
                c_o[0],
                c_o[1],
                "C-O",
                geo.C_O_length,
                bond_tolerance,
            )

        n_ca_c = _atoms(residue, ("N", "CA", "C"))
        if n_ca_c is not None:
            _check_angle(
                report,
                residue_id,
                n_ca_c[0],
                n_ca_c[1],
                n_ca_c[2],
                "N-CA-C",
                geo.N_CA_C_angle,
                angle_tolerance,
            )
        ca_c_o = _atoms(residue, ("CA", "C", "O"))
        if ca_c_o is not None:
            _check_angle(
                report,
                residue_id,
                ca_c_o[0],
                ca_c_o[1],
                ca_c_o[2],
                "CA-C-O",
                geo.CA_C_O_angle,
                angle_tolerance,
            )

        if index + 1 >= len(standard):
            continue
        next_position, next_residue, next_letter = standard[index + 1]
        if id(next_residue) in bad_residues:
            continue
        if next_position == position + 1:
            _check_peptide_bond(
                report,
                residue,
                next_residue,
                geometry(next_letter),
                bond_tolerance,
                angle_tolerance,
                omega_tolerance,
            )


def _check_peptide_bond(
    report: ValidationReport,
    residue: Residue,
    next_residue: Residue,
    next_geo: Geo,
    bond_tolerance: float,
    angle_tolerance: float,
    omega_tolerance: float,
) -> None:
    """Check the peptide bond between two consecutive standard residues."""
    residue_id = next_residue.id[1]
    previous_ca = _atom(residue, "CA")
    previous_c = _atom(residue, "C")
    next_n = _atom(next_residue, "N")
    next_ca = _atom(next_residue, "CA")

    if previous_c is not None and next_n is not None:
        _check_distance(
            report,
            residue_id,
            previous_c,
            next_n,
            "C-N",
            next_geo.peptide_bond,
            bond_tolerance,
        )
    if previous_ca is not None and previous_c is not None and next_n is not None:
        _check_angle(
            report,
            residue_id,
            previous_ca,
            previous_c,
            next_n,
            "CA-C-N",
            next_geo.CA_C_N_angle,
            angle_tolerance,
        )
    if previous_c is not None and next_n is not None and next_ca is not None:
        _check_angle(
            report,
            residue_id,
            previous_c,
            next_n,
            next_ca,
            "C-N-CA",
            next_geo.C_N_CA_angle,
            angle_tolerance,
        )
    if (
        previous_ca is not None
        and previous_c is not None
        and next_n is not None
        and next_ca is not None
    ):
        omega = _dihedral_degrees(previous_ca, previous_c, next_n, next_ca)
        deviation = min(abs(omega), abs(abs(omega) - 180.0))
        if deviation > omega_tolerance:
            _add_issue(
                report,
                "warning",
                "omega_nonplanar",
                residue_id,
                "Peptide bond deviates from planarity (0 or 180 degrees)",
                value=omega,
                expected=180.0,
            )


def _library_spec_for_pdb_name(name: str, catalog=None):
    effective_catalog = residue_library if catalog is None else catalog
    try:
        return effective_catalog.spec_for_pdb_name(name)
    except FileNotFoundError:
        return None


def _resolve_expected_sequence(
    sequence: Sequence[str],
    catalog=None,
) -> List[Tuple[str, str, str]]:
    """Resolve a list/tuple sequence into expected PDB names and chirality."""
    effective_catalog = residue_library if catalog is None else catalog
    expected = []
    for index, key in enumerate(sequence):
        if not isinstance(key, str):
            raise ValueError(
                "sequence[{}] must be a string residue key, got {}".format(
                    index, type(key).__name__
                )
            )
        if key in _CAP_RESIDUES:
            raise ValueError(
                "sequence must not contain ACE or NME caps; caps are not "
                "part of the uncapped sequence"
            )
        try:
            kind, value = effective_catalog.resolve_key(key)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error
        if kind == "standard":
            if value in _CAP_RESIDUES:
                raise ValueError(
                    "sequence must not contain ACE or NME caps; caps are "
                    "not part of the uncapped sequence"
                )
            expected.append(
                (
                    key,
                    _ONE_TO_THREE[value.upper()],
                    "L" if value.isupper() else "D",
                )
            )
        else:
            spec = value
            expected.append((key, spec.pdb_name, spec.chirality))
    return expected


def _check_sequence_and_chirality(
    report: ValidationReport,
    records: Sequence[Tuple[int, Residue, Optional[str], Optional[object]]],
    sequence: str,
    non_finite_residues=None,
) -> None:
    if len(records) != len(sequence):
        _add_issue(
            report,
            "error",
            "sequence_mismatch",
            None,
            "Sequence has {} residue(s) but the structure has {} standard "
            "residue(s)".format(len(sequence), len(records)),
        )
        return

    bad_residues = non_finite_residues or ()
    expected_sign = _l_chirality_sign()
    for (_, residue, one_letter, spec), letter in zip(records, sequence):
        if spec is not None:
            _add_issue(
                report,
                "error",
                "sequence_mismatch",
                residue.id[1],
                "Structure residue {} ({}) does not match sequence letter "
                "{!r}".format(
                    residue.get_resname().strip(), spec.parent, letter
                ),
            )
            continue
        if letter.upper() != one_letter:
            _add_issue(
                report,
                "error",
                "sequence_mismatch",
                residue.id[1],
                "Structure residue {} ({}) does not match sequence letter "
                "{!r}".format(residue.get_resname().strip(), one_letter, letter),
            )
            continue
        if id(residue) in bad_residues:
            continue
        if one_letter == "G" or "CB" not in residue:
            continue
        if _atoms(residue, ("N", "CA", "C")) is None:
            continue
        sign = expected_sign if letter.isupper() else -expected_sign
        volume = _chirality_volume(residue)
        if volume * sign < 0:
            configuration = "L" if letter.isupper() else "D"
            _add_issue(
                report,
                "error",
                "chirality_mismatch",
                residue.id[1],
                "CA chirality does not match the {} configuration given by "
                "the sequence".format(configuration),
                value=volume,
            )


def _check_sequence_and_chirality_keys(
    report: ValidationReport,
    records: Sequence[Tuple[int, Residue, Optional[str], Optional[object]]],
    expected_items: Sequence[Tuple[str, str, str]],
    non_finite_residues=None,
) -> None:
    if len(records) != len(expected_items):
        _add_issue(
            report,
            "error",
            "sequence_mismatch",
            None,
            "Sequence has {} residue(s) but the structure has {} "
            "residue(s)".format(len(expected_items), len(records)),
        )
        return

    bad_residues = non_finite_residues or ()
    expected_sign = _l_chirality_sign()
    for (_, residue, one_letter, _), (
        key,
        expected_pdb,
        expected_chirality,
    ) in zip(records, expected_items):
        actual_name = residue.get_resname().strip()
        if actual_name != expected_pdb:
            _add_issue(
                report,
                "error",
                "sequence_mismatch",
                residue.id[1],
                "Structure residue {} ({}) does not match sequence residue "
                "{!r}".format(
                    actual_name,
                    one_letter if one_letter is not None else actual_name,
                    key,
                ),
            )
            continue
        if id(residue) in bad_residues:
            continue
        if expected_pdb == "GLY" or "CB" not in residue:
            continue
        if _atoms(residue, ("N", "CA", "C")) is None:
            continue
        sign = expected_sign if expected_chirality == "L" else -expected_sign
        volume = _chirality_volume(residue)
        if volume * sign < 0:
            _add_issue(
                report,
                "error",
                "chirality_mismatch",
                residue.id[1],
                "CA chirality does not match the {} configuration given by "
                "the sequence".format(expected_chirality),
                value=volume,
            )


def _check_clashes(
    report: ValidationReport,
    residues: Sequence[Residue],
    clash_cutoff: float,
    non_finite_residues=None,
) -> None:
    """Report heavy-atom clashes between non-adjacent chain residues.

    Adjacent residues in chain/polymeric order (index difference 1) are
    skipped because they are covalently linked; adjacency is based on order,
    not residue numbers, so numbering gaps do not create false peptide-bond
    clashes and non-adjacent residues that share numbers/insertion codes are
    still checked.
    """
    bad_residues = non_finite_residues or ()
    heavy_atoms = []
    for residue in residues:
        atoms = [
            atom
            for atom in residue.get_atoms()
            if atom.element.strip().upper() != "H"
        ]
        heavy_atoms.append((residue, atoms))

    for index, (residue, atoms) in enumerate(heavy_atoms):
        if id(residue) in bad_residues:
            continue
        for other_index in range(index + 1, len(heavy_atoms)):
            if other_index == index + 1:
                continue
            other_residue, other_atoms = heavy_atoms[other_index]
            if id(other_residue) in bad_residues:
                continue
            for atom in atoms:
                for other in other_atoms:
                    distance = _distance(atom, other)
                    if distance < clash_cutoff:
                        _add_issue(
                            report,
                            "warning",
                            "clash",
                            residue.id[1],
                            "Atom {} of residue {} clashes with atom {} of "
                            "residue {} at {:.3f} A".format(
                                atom.get_name(),
                                residue.id[1],
                                other.get_name(),
                                other_residue.id[1],
                                distance,
                            ),
                            value=distance,
                            expected=clash_cutoff,
                        )


def validate_structure(
    structure: Structure,
    sequence: Optional[Union[str, Sequence[str]]] = None,
    strict: bool = False,
    *,
    model_id: int = 0,
    chain_id: str = "A",
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    omega_tolerance: float = 30.0,
    check_clashes: bool = True,
    clash_cutoff: float = 1.8,
    catalog=None,
) -> ValidationReport:
    """Check a built peptide for geometry and stereochemistry problems.

    The structure is inspected but never modified. Non-finite atom
    coordinates, bond lengths, bond angles, peptide-bond planarity, cap/OXT
    placement, CA chirality, simple heavy-atom clashes, and side-chain bond
    lengths/angles of spec residues (novel library, custom and CCD) are
    reported as warnings or errors. A clean report is not evidence of
    energetic or conformational stability.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to validate.
    sequence : str or list/tuple of str, optional
        Uncapped sequence of residues, in structure order. A string is a
        standard one-letter sequence (uppercase L, lowercase D). A list/tuple
        may contain standard one-letter keys and/or library product/alias
        keys such as ``"S:phosphorylation"`` (and custom keys such as
        ``"custom:MYRES"`` or catalog-resolved CCD keys such as
        ``"ccd:SEP"`` when ``catalog`` is supplied); aliases expect their
        equivalent standard residue. When given, the residue count, residue
        names and CA chirality are checked. When omitted, sequence and
        chirality are not checked (recognized spec residues are still
        validated for atoms, backbone geometry and side-chain geometry when
        their spec is available).
    strict : bool, optional
        When True, raise :class:`PeptideValidationError` if the report
        contains an error. When False (default), only report issues.
    model_id : int, optional
        Model index to validate (default 0).
    chain_id : str, optional
        Chain id to validate (default ``"A"``).
    bond_tolerance : float, optional
        Maximum absolute deviation of a backbone or spec side-chain bond
        length from the reference value, in Angstrom (default 0.05).
    angle_tolerance : float, optional
        Maximum absolute deviation of a backbone or spec side-chain bond
        angle from the reference value, in degrees (default 5.0).
    omega_tolerance : float, optional
        Maximum deviation of the peptide-bond dihedral from planarity, in
        degrees (default 30.0). Both 0 (cis) and 180 (trans) are accepted, so
        proline cis bonds are not flagged.
    check_clashes : bool, optional
        Whether to check heavy-atom clashes between non-adjacent residues
        (default True).
    clash_cutoff : float, optional
        Distance below which two heavy atoms from non-adjacent residues in
        chain order are reported as a clash, in Angstrom (default 1.8).
        Adjacent residue pairs (index difference 1 in the polymeric chain)
        are skipped regardless of residue numbering.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` residue
        keys, custom PDB names and resolved CCD keys/PDB names in addition to
        the built-in residue library. When omitted, only standard residues/
        caps and the built-in library are recognized.

    Returns
    -------
    ValidationReport
        Issues found, with convenient ``errors``, ``warnings`` and ``ok``
        accessors.

    Raises
    ------
    ValueError
        If the requested model or chain does not exist, or if ``sequence``
        is not a string, list/tuple, or ``None``.
    PeptideValidationError
        If ``strict`` is True and the report contains at least one error.
    """
    if sequence is not None and not isinstance(
        sequence, (str, list, tuple)
    ):
        raise ValueError(
            "sequence must be a string or a list/tuple of residue keys, or "
            "None"
        )
    effective_catalog = residue_library if catalog is None else catalog
    expected_items = None
    if isinstance(sequence, (list, tuple)):
        expected_items = _resolve_expected_sequence(
            sequence, effective_catalog
        )

    chain = _get_chain(structure, model_id, chain_id)
    report = ValidationReport()
    non_finite_residues = _check_non_finite_coordinates(report, chain)
    residues = [residue for residue in chain if residue.id[0] == " "]
    if not residues:
        _add_issue(
            report,
            "error",
            "empty_chain",
            None,
            "Chain {!r} contains no residues".format(chain_id),
        )

    # (position in the chain, residue, geometry reference key)
    backbone_records: List[Tuple[int, Residue, str]] = []
    # (position in the chain, residue, standard one-letter or None, spec)
    recognized: List[
        Tuple[int, Residue, Optional[str], Optional[object]]
    ] = []
    polymeric: List[Residue] = []
    for position, residue in enumerate(residues):
        name = residue.get_resname().strip()
        if name in THREE_TO_ONE:
            _check_standard_residue(report, residue, position, len(residues))
            one_letter = THREE_TO_ONE[name]
            backbone_records.append((position, residue, one_letter))
            recognized.append((position, residue, one_letter, None))
            polymeric.append(residue)
        elif name in _CAP_RESIDUES:
            _check_cap_residue(report, residue, position, len(residues))
            polymeric.append(residue)
        else:
            spec = _library_spec_for_pdb_name(name, effective_catalog)
            if spec is None:
                marker = getattr(
                    residue, "_peptideconstructor_residue_spec", None
                )
                if (
                    marker is not None
                    and getattr(marker, "pdb_name", None) == name
                ):
                    spec = marker
            if spec is not None:
                _check_library_residue(
                    report,
                    residue,
                    position,
                    len(residues),
                    spec,
                    bond_tolerance,
                    angle_tolerance,
                    non_finite_residues,
                )
                backbone_records.append((position, residue, spec.parent))
                recognized.append((position, residue, None, spec))
                polymeric.append(residue)
            else:
                _add_issue(
                    report,
                    "warning",
                    "unsupported_residue",
                    residue.id[1],
                    "Unsupported residue {} was skipped".format(name),
                )

    _check_backbone_geometry(
        report,
        backbone_records,
        bond_tolerance,
        angle_tolerance,
        omega_tolerance,
        non_finite_residues,
    )
    if isinstance(sequence, str):
        _check_sequence_and_chirality(
            report, recognized, sequence, non_finite_residues
        )
    elif expected_items is not None:
        _check_sequence_and_chirality_keys(
            report, recognized, expected_items, non_finite_residues
        )
    if check_clashes:
        _check_clashes(
            report, polymeric, clash_cutoff, non_finite_residues
        )

    if strict:
        report.raise_if_invalid()
    return report
