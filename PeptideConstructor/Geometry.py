"""This module is part of the PeptideConstructor library, written (improved) by CharlesHahn. This package is based on Lun4m/PeptideBuilder.git and clauswilke/PeptideBuilder.git. 

The Geometry module contains the default geometries of
all 20 L amino acids and 20 D amino acids (including mirror inverted Glycine). The main function to be used is the geometry() function, which returns the default geometry for the requested amino acid.

Every geometry ``inputRotamers`` method validates all supplied rotamer values
as finite real numbers (rejecting booleans, NaN, infinities, strings and
``None`` with a clear ``ValueError`` naming the geometry class, target
dihedral attribute and offending value) before mutating any dihedral
attribute. Short finite lists keep the historical "not long enough" no-op
behavior; shared-axis consistency (Val/Thr/Ile/Leu/Arg) is checked after
finite validation and before mutation as well.

This file is provided to you under the MIT License."""

import math
import numbers
import random
from typing import List, Tuple

__all__ = [
    "Geo",
    "GlyGeo",
    "DGlyGeo",
    "AceGeo",
    "NmeGeo",
    "AlaGeo",
    "ArgGeo",
    "AsnGeo",
    "AspGeo",
    "CysGeo",
    "GlnGeo",
    "GluGeo",
    "HisGeo",
    "IleGeo",
    "LeuGeo",
    "LysGeo",
    "MetGeo",
    "PheGeo",
    "ProGeo",
    "SerGeo",
    "ThrGeo",
    "TrpGeo",
    "TyrGeo",
    "ValGeo",
    "DAlaGeo",
    "DArgGeo",
    "DAsnGeo",
    "DAspGeo",
    "DCysGeo",
    "DGlnGeo",
    "DGluGeo",
    "DHisGeo",
    "DIleGeo",
    "DLeuGeo",
    "DLysGeo",
    "DMetGeo",
    "DPheGeo",
    "DProGeo",
    "DSerGeo",
    "DThrGeo",
    "DTrpGeo",
    "DTyrGeo",
    "DValGeo",
    "geometry",
    "rotamer_count",
]


class Geo:
    """Geometry base class"""

    residue_name: str
    _rotamer_count: int = 0

    def rotamer_count(self) -> int:
        """Return the number of rotamer angles expected by this geometry.

        Geometries without rotamer support return 0. A modified-residue
        ``SpecGeo`` derives its count from its parent geometry.
        """
        parent_geo = getattr(self, "parent_geo", None)
        if isinstance(parent_geo, Geo):
            return parent_geo.rotamer_count()
        return self._rotamer_count

    # Geometry to bring together residue
    peptide_bond: float
    CA_C_N_angle: float
    C_N_CA_angle: float

    # Backbone coordinates
    N_CA_C_angle: float
    CA_N_length: float
    CA_C_length: float
    phi: float
    psi_im1: float
    omega: float

    # Carbonyl atom
    C_O_length: float
    CA_C_O_angle: float
    N_CA_C_O_diangle: float

    def __repr__(self) -> str:
        repr = ""
        for var in self.__dict__:
            repr += "%s = %s\n" % (var, self.__dict__[var])
        return repr

    def _validate_shared_axis_rotation(
        self,
        axis_bond: str,
        shared_dihedrals: List[Tuple[str, float]],
    ) -> None:
        """Reject rotamers that rotate shared-axis dihedrals independently.

        When two substituents are placed on the same centre by dihedrals
        about one shared bond, a rigid rotation changes both dihedrals by
        the same delta.  The rotamer lists expose both dihedrals, so a full
        list must describe one rigid rotation to avoid collapsing the
        sibling bond angle or chirality.
        """
        if len(shared_dihedrals) < 2:
            return
        defaults = type(self)()
        tolerance = 1e-3
        validated = [
            (attribute, self._finite_rotamer_value(attribute, target))
            for attribute, target in shared_dihedrals
        ]
        reference_attr, reference_target = validated[0]
        reference_default = float(getattr(defaults, reference_attr))
        reference_delta = (reference_target - reference_default) % 360.0
        for attribute, target in validated[1:]:
            default = float(getattr(defaults, attribute))
            delta = (target - default) % 360.0
            difference = abs(
                (delta - reference_delta + 180.0) % 360.0 - 180.0
            )
            if difference > tolerance:
                raise ValueError(
                    "{}: dihedrals {} and {} share one rotation axis ({}); "
                    "multiple dihedrals around the same axis must have equal "
                    "rotation deltas modulo 360 deg from defaults "
                    "({}={}, {}={}); targets {} and {} give deltas "
                    "{:.6f} and {:.6f} deg (difference {:.6f} deg > {:g} deg "
                    "tolerance)".format(
                        type(self).__name__,
                        reference_attr,
                        attribute,
                        axis_bond,
                        reference_attr,
                        reference_default,
                        attribute,
                        default,
                        reference_target,
                        target,
                        reference_delta,
                        delta,
                        difference,
                        tolerance,
                    )
                )

    def _finite_rotamer_value(self, attribute: str, value) -> float:
        """Return ``value`` as a finite float for one rotamer dihedral.

        Rejects booleans, non-real values, NaN and infinities with a clear
        ``ValueError`` naming the geometry class, target dihedral attribute
        and offending value. Called before any geometry attribute is mutated.
        """
        if isinstance(value, bool) or not isinstance(value, numbers.Real):
            raise ValueError(
                "{}.inputRotamers: {} must be a finite number, got {!r}".format(
                    type(self).__name__, attribute, value
                )
            )
        try:
            number = float(value)
        except (OverflowError, TypeError, ValueError):
            raise ValueError(
                "{}.inputRotamers: {} must be a finite number, got {!r}".format(
                    type(self).__name__, attribute, value
                )
            )
        if not math.isfinite(number):
            raise ValueError(
                "{}.inputRotamers: {} must be a finite number, got {!r}".format(
                    type(self).__name__, attribute, value
                )
            )
        return number

    def _validated_rotamer_values(
        self, rotamers, attributes: List[str]
    ) -> List[float]:
        """Validate every supplied rotamer value before any mutation.

        All provided entries are validated, including values beyond the
        expected count, so an invalid trailing value cannot be silently
        ignored. Short finite lists are handled by the caller's legacy
        "not long enough" path.
        """
        if isinstance(rotamers, bytes):
            raise ValueError(
                "{}.inputRotamers: rotamers must be a sequence of finite "
                "numbers, got {!r}".format(type(self).__name__, rotamers)
            )
        try:
            raw_values = list(rotamers)
        except TypeError:
            raise ValueError(
                "{}.inputRotamers: rotamers must be a sequence of finite "
                "numbers, got {!r}".format(type(self).__name__, rotamers)
            )
        values = []
        for index, value in enumerate(raw_values):
            attribute = (
                attributes[index]
                if index < len(attributes)
                else "rotamers[{}]".format(index)
            )
            values.append(self._finite_rotamer_value(attribute, value))
        return values


class GlyGeo(Geo):
    """Geometry of Glycine"""

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.8914

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5117
        self.N_CA_C_O_diangle = 180.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.residue_name = "G"


class DGlyGeo(GlyGeo):
    """Geometry of D-Glycine"""

    def __init__(self):
        super(DGlyGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.residue_name = "g"


class AceGeo(GlyGeo):
    """Geometry of ACE N-terminus"""

    def __init__(self):
        super(AceGeo, self).__init__()
        self.residue_name = "ACE"


class NmeGeo(GlyGeo):
    """Geometry of NME C-terminus"""

    def __init__(self):
        super(NmeGeo, self).__init__()
        self.residue_name = "NME"


class AlaGeo(Geo):
    """Geometry of Alanin"""

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.068

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5
        self.N_CA_C_O_diangle = -60.5

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6860

        self.residue_name = "A"


class DAlaGeo(AlaGeo):
    """Geometry of D-Alanin"""

    def __init__(self):
        super(DAlaGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 60.5
        self.N_C_CA_CB_diangle = -122.6860
        self.residue_name = "a"


class SerGeo(Geo):
    """Geometry of Serine"""

    _rotamer_count = 1

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.2812

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5
        self.N_CA_C_O_diangle = -60.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6618

        self.CB_OG_length = 1.417
        self.CA_CB_OG_angle = 110.773
        self.N_CA_CB_OG_diangle = -63.3

        self.residue_name = "S"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers, ["N_CA_CB_OG_diangle"]
        )
        if len(values) < 1:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_OG_diangle = values[0]


class DSerGeo(SerGeo):
    """Geometry of D-Serine"""

    def __init__(self):
        super(DSerGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 60.0
        self.N_C_CA_CB_diangle = -122.6618
        self.N_CA_CB_OG_diangle = 63.3
        self.residue_name = "s"


class CysGeo(Geo):
    """Geometry of Cystine"""

    _rotamer_count = 1

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.8856

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5
        self.N_CA_C_O_diangle = -60.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.5037

        self.CB_SG_length = 1.808
        self.CA_CB_SG_angle = 113.8169
        self.N_CA_CB_SG_diangle = -62.2

        self.residue_name = "C"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers, ["N_CA_CB_SG_diangle"]
        )
        if len(values) < 1:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_SG_diangle = values[0]


class DCysGeo(CysGeo):
    """Geometry of D-Cystine"""

    def __init__(self):
        super(DCysGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 60.0
        self.N_C_CA_CB_diangle = -122.5037
        self.N_CA_CB_SG_diangle = 62.2
        self.residue_name = "c"


class ValGeo(Geo):
    """Geometry of Valine"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 109.7698

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5686
        self.N_CA_C_O_diangle = -60.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 123.2347

        self.CB_CG1_length = 1.527
        self.CA_CB_CG1_angle = 110.7
        self.N_CA_CB_CG1_diangle = 177.2

        self.CB_CG2_length = 1.527
        self.CA_CB_CG2_angle = 110.4
        self.N_CA_CB_CG2_diangle = -63.3

        self.residue_name = "V"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG1_diangle",
                "N_CA_CB_CG2_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self._validate_shared_axis_rotation(
            "CA-CB",
            [
                ("N_CA_CB_CG1_diangle", values[0]),
                ("N_CA_CB_CG2_diangle", values[1]),
            ],
        )
        self.N_CA_CB_CG1_diangle = values[0]
        self.N_CA_CB_CG2_diangle = values[1]


class DValGeo(ValGeo):
    """Geometry of D-Valine"""

    def __init__(self):
        super(DValGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 60.0
        self.N_C_CA_CB_diangle = -123.2347
        self.N_CA_CB_CG1_diangle = -177.2
        self.N_CA_CB_CG2_diangle = 63.3
        self.residue_name = "v"


class IleGeo(Geo):
    """Geometry of Isoleucine"""

    _rotamer_count = 3

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 109.7202

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5403
        self.N_CA_C_O_diangle = -60.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 123.2347

        self.CB_CG1_length = 1.527
        self.CA_CB_CG1_angle = 110.7
        self.N_CA_CB_CG1_diangle = 59.7

        self.CB_CG2_length = 1.527
        self.CA_CB_CG2_angle = 110.4
        self.N_CA_CB_CG2_diangle = -61.6

        self.CG1_CD1_length = 1.52
        self.CB_CG1_CD1_angle = 113.97
        self.CA_CB_CG1_CD1_diangle = 169.8

        self.residue_name = "I"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG1_diangle",
                "N_CA_CB_CG2_diangle",
                "CA_CB_CG1_CD1_diangle",
            ],
        )
        if len(values) < 3:
            print("Input Rotamers List: not long enough")
            return
        self._validate_shared_axis_rotation(
            "CA-CB",
            [
                ("N_CA_CB_CG1_diangle", values[0]),
                ("N_CA_CB_CG2_diangle", values[1]),
            ],
        )
        self.N_CA_CB_CG1_diangle = values[0]
        self.N_CA_CB_CG2_diangle = values[1]
        self.CA_CB_CG1_CD1_diangle = values[2]


# The following function is commented out, because it is not
# recommended to randomize rotamers for isoleucine. The underlying
# reason for this recommendation is that isoleucine's beta-carbon
# is a chiral center.
##    def generateRandomRotamers(self):
##        rotamer_bins = [-60, 60, 180]
##        tempList = []
##        for i in range(0, 3):
##            tempList.append(random.choice(rotamer_bins))
##        self.inputRotamers(tempList)


class DIleGeo(IleGeo):
    """Geometry of D-Isoleucine"""

    def __init__(self):
        super(DIleGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 60.0
        self.N_C_CA_CB_diangle = -123.2347
        self.N_CA_CB_CG1_diangle = -59.7
        self.N_CA_CB_CG2_diangle = 61.6
        self.CA_CB_CG1_CD1_diangle = -169.8
        self.residue_name = "i"


class LeuGeo(Geo):
    """Geometry of Leucine"""

    _rotamer_count = 3

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.8652

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.4647
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.4948

        # Tetrahedral CB/CG geometry from the wwPDB CCD LEU ideal internal
        # geometry: CB-CG-CD1/CD2 ~109.5 deg with CA-CB-CG-CD1/CD2 of
        # 179.9853/-59.9229 deg give CD1-CG-CD2 ~109.52 deg and keep the
        # 1-5 N...CD2 contact at ~3.50 A (CCD LEU ideal).
        self.CB_CG_length = 1.53
        self.CA_CB_CG_angle = 109.5
        self.N_CA_CB_CG_diangle = -60.1

        self.CG_CD1_length = 1.524
        self.CB_CG_CD1_angle = 109.5
        self.CA_CB_CG_CD1_diangle = 179.9853

        self.CG_CD2_length = 1.525
        self.CB_CG_CD2_angle = 109.5008
        self.CA_CB_CG_CD2_diangle = -59.9229

        self.residue_name = "L"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD1_diangle",
                "CA_CB_CG_CD2_diangle",
            ],
        )
        if len(values) < 3:
            print("Input Rotamers List: not long enough")
            return
        self._validate_shared_axis_rotation(
            "CB-CG",
            [
                ("CA_CB_CG_CD1_diangle", values[1]),
                ("CA_CB_CG_CD2_diangle", values[2]),
            ],
        )
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD1_diangle = values[1]
        self.CA_CB_CG_CD2_diangle = values[2]

    def generateRandomRotamers(self):
        rotamer_bins = [-60, 60, 180]
        defaults = type(self)()
        chi1 = random.choice(rotamer_bins)
        chi2_cd1 = random.choice(rotamer_bins)
        delta = chi2_cd1 - float(defaults.CA_CB_CG_CD1_diangle)
        chi2_cd2 = float(defaults.CA_CB_CG_CD2_diangle) + delta
        chi2_cd2 = (chi2_cd2 + 180.0) % 360.0 - 180.0
        self.inputRotamers([chi1, chi2_cd1, chi2_cd2])


class DLeuGeo(LeuGeo):
    """Geometry of D-Leucine"""

    def __init__(self):
        super(DLeuGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.4948
        self.N_CA_CB_CG_diangle = 60.1
        self.CA_CB_CG_CD1_diangle = -179.9853
        self.CA_CB_CG_CD2_diangle = 59.9229
        self.residue_name = "l"


class ThrGeo(Geo):
    """Geometry of Threonine"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.7014

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5359
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 123.0953

        self.CB_OG1_length = 1.43
        self.CA_CB_OG1_angle = 109.18
        self.N_CA_CB_OG1_diangle = 60.0

        self.CB_CG2_length = 1.53
        self.CA_CB_CG2_angle = 111.13
        self.N_CA_CB_CG2_diangle = -60.3

        self.residue_name = "T"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_OG1_diangle",
                "N_CA_CB_CG2_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self._validate_shared_axis_rotation(
            "CA-CB",
            [
                ("N_CA_CB_OG1_diangle", values[0]),
                ("N_CA_CB_CG2_diangle", values[1]),
            ],
        )
        self.N_CA_CB_OG1_diangle = values[0]
        self.N_CA_CB_CG2_diangle = values[1]


class DThrGeo(ThrGeo):
    """Geometry of D-Threonine"""

    def __init__(self):
        super(DThrGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -123.0953
        self.N_CA_CB_OG1_diangle = -60.0
        self.N_CA_CB_CG2_diangle = 60.3
        self.residue_name = "t"


class ArgGeo(Geo):
    """Geometry of Arginine"""

    _rotamer_count = 6

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.98

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.54
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.76

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 113.83
        self.N_CA_CB_CG_diangle = -65.2

        self.CG_CD_length = 1.52
        self.CB_CG_CD_angle = 111.79
        self.CA_CB_CG_CD_diangle = -179.2

        self.CD_NE_length = 1.46
        self.CG_CD_NE_angle = 111.68
        self.CB_CG_CD_NE_diangle = -179.3

        self.NE_CZ_length = 1.33
        self.CD_NE_CZ_angle = 124.79
        self.CG_CD_NE_CZ_diangle = -178.7

        self.CZ_NH1_length = 1.33
        self.NE_CZ_NH1_angle = 120.64
        self.CD_NE_CZ_NH1_diangle = 0.0

        self.CZ_NH2_length = 1.33
        self.NE_CZ_NH2_angle = 119.63
        self.CD_NE_CZ_NH2_diangle = 180.0

        self.residue_name = "R"

    def inputRotamers(self, rotamers: List[float]) -> None:
        attributes = [
            "N_CA_CB_CG_diangle",
            "CA_CB_CG_CD_diangle",
            "CB_CG_CD_NE_diangle",
            "CG_CD_NE_CZ_diangle",
            "CD_NE_CZ_NH1_diangle",
            "CD_NE_CZ_NH2_diangle",
        ]
        values = self._validated_rotamer_values(rotamers, attributes)
        if len(values) < 6:
            print("Input Rotamers List: not long enough")
            return
        self._validate_shared_axis_rotation(
            "NE-CZ",
            [
                ("CD_NE_CZ_NH1_diangle", values[4]),
                ("CD_NE_CZ_NH2_diangle", values[5]),
            ],
        )
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD_diangle = values[1]
        self.CB_CG_CD_NE_diangle = values[2]
        self.CG_CD_NE_CZ_diangle = values[3]
        self.CD_NE_CZ_NH1_diangle = values[4]
        self.CD_NE_CZ_NH2_diangle = values[5]

    def generateRandomRotamers(self):
        rotamer_bins = [-60, 60, 180]
        defaults = type(self)()
        values = [random.choice(rotamer_bins) for _ in range(5)]
        delta = values[4] - float(defaults.CD_NE_CZ_NH1_diangle)
        nh2 = float(defaults.CD_NE_CZ_NH2_diangle) + delta
        values.append((nh2 + 180.0) % 360.0 - 180.0)
        self.inputRotamers(values)


class DArgGeo(ArgGeo):
    """Geometry of D-Arginine"""

    def __init__(self):
        super(DArgGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.76
        self.N_CA_CB_CG_diangle = 65.2
        self.CA_CB_CG_CD_diangle = 179.2
        self.CB_CG_CD_NE_diangle = 179.3
        self.CG_CD_NE_CZ_diangle = 178.7
        self.CD_NE_CZ_NH1_diangle = -0.0
        self.CD_NE_CZ_NH2_diangle = -180.0
        self.residue_name = "r"


class LysGeo(Geo):
    """Geometry of Lysine"""

    _rotamer_count = 4

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.08

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.54
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.76

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 113.83
        self.N_CA_CB_CG_diangle = -64.5

        self.CG_CD_length = 1.52
        self.CB_CG_CD_angle = 111.79
        self.CA_CB_CG_CD_diangle = -178.1

        # CCD LYS ideal side-chain geometry: CD-CE 1.529 A, CE-NZ 1.469 A,
        # CD-CE-NZ 109.5 deg.
        self.CD_CE_length = 1.529
        self.CG_CD_CE_angle = 111.68
        self.CB_CG_CD_CE_diangle = -179.6

        self.CE_NZ_length = 1.469
        self.CD_CE_NZ_angle = 109.5
        self.CG_CD_CE_NZ_diangle = 179.6

        self.residue_name = "K"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD_diangle",
                "CB_CG_CD_CE_diangle",
                "CG_CD_CE_NZ_diangle",
            ],
        )
        if len(values) < 4:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD_diangle = values[1]
        self.CB_CG_CD_CE_diangle = values[2]
        self.CG_CD_CE_NZ_diangle = values[3]

    def generateRandomRotamers(self):
        rotamer_bins = [-60, 60, 180]
        tempList = []
        for _ in range(0, 4):
            tempList.append(random.choice(rotamer_bins))
        self.inputRotamers(tempList)


class DLysGeo(LysGeo):
    """Geometry of D-Lysine"""

    def __init__(self):
        super(DLysGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.76
        self.N_CA_CB_CG_diangle = 64.5
        self.CA_CB_CG_CD_diangle = 178.1
        self.CB_CG_CD_CE_diangle = 179.6
        self.CG_CD_CE_NZ_diangle = -179.6
        self.residue_name = "k"


class AspGeo(Geo):
    """Geometry of Aspartic Acid"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.03

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.51
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.82

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 113.06
        self.N_CA_CB_CG_diangle = -66.4

        self.CG_OD1_length = 1.25
        self.CB_CG_OD1_angle = 119.22
        self.CA_CB_CG_OD1_diangle = -46.7

        self.CG_OD2_length = 1.25
        self.CB_CG_OD2_angle = 118.218
        self.CA_CB_CG_OD2_diangle = 180 + self.CA_CB_CG_OD1_diangle

        self.residue_name = "D"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_OD1_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_OD1_diangle = values[1]
        if self.CA_CB_CG_OD1_diangle > 0:
            self.CA_CB_CG_OD2_diangle = values[1] - 180.0
        else:
            self.CA_CB_CG_OD2_diangle = values[1] + 180.0


class DAspGeo(AspGeo):
    """Geometry of D-Aspartic Acid"""

    def __init__(self):
        super(DAspGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.82
        self.N_CA_CB_CG_diangle = 66.4
        self.CA_CB_CG_OD1_diangle = 46.7
        self.CA_CB_CG_OD2_diangle = -(180 - self.CA_CB_CG_OD1_diangle)
        self.residue_name = "d"


class AsnGeo(Geo):
    """Geometry of Asparagine"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.5

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.4826
        self.N_CA_C_O_diangle = -60.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 123.2254

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 112.62
        self.N_CA_CB_CG_diangle = -65.5

        self.CG_OD1_length = 1.23
        self.CB_CG_OD1_angle = 120.85
        self.CA_CB_CG_OD1_diangle = -58.3

        self.CG_ND2_length = 1.33
        self.CB_CG_ND2_angle = 116.48
        self.CA_CB_CG_ND2_diangle = 180.0 + self.CA_CB_CG_OD1_diangle

        self.residue_name = "N"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_OD1_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_OD1_diangle = values[1]
        if self.CA_CB_CG_OD1_diangle > 0:
            self.CA_CB_CG_ND2_diangle = values[1] - 180.0
        else:
            self.CA_CB_CG_ND2_diangle = values[1] + 180.0


class DAsnGeo(AsnGeo):
    """Geometry of D-Asparagine"""

    def __init__(self):
        super(DAsnGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 60.0
        self.N_C_CA_CB_diangle = -123.2254
        self.N_CA_CB_CG_diangle = 65.5
        self.CA_CB_CG_OD1_diangle = 58.3
        self.CA_CB_CG_ND2_diangle = -(180.0 - self.CA_CB_CG_OD1_diangle)
        self.residue_name = "n"


class GluGeo(Geo):
    """Geometry of Glutamic Acid"""

    _rotamer_count = 3

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.1703

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.511
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.8702

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 113.82
        self.N_CA_CB_CG_diangle = -63.8

        self.CG_CD_length = 1.52
        self.CB_CG_CD_angle = 113.31
        self.CA_CB_CG_CD_diangle = -179.8

        self.CD_OE1_length = 1.25
        self.CG_CD_OE1_angle = 119.02
        self.CB_CG_CD_OE1_diangle = -6.2

        self.CD_OE2_length = 1.25
        self.CG_CD_OE2_angle = 118.08
        self.CB_CG_CD_OE2_diangle = 180.0 + self.CB_CG_CD_OE1_diangle

        self.residue_name = "E"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD_diangle",
                "CB_CG_CD_OE1_diangle",
            ],
        )
        if len(values) < 3:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD_diangle = values[1]
        self.CB_CG_CD_OE1_diangle = values[2]
        if self.CB_CG_CD_OE1_diangle > 0:
            self.CB_CG_CD_OE2_diangle = values[2] - 180.0
        else:
            self.CB_CG_CD_OE2_diangle = values[2] + 180.0

    def generateRandomRotamers(self):
        rotamer_bins = [-60, 60, 180]
        tempList = []
        for _ in range(0, 3):
            tempList.append(random.choice(rotamer_bins))
        self.inputRotamers(tempList)


class DGluGeo(GluGeo):
    """Geometry of D-Glutamic Acid"""

    def __init__(self):
        super(DGluGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.8702
        self.N_CA_CB_CG_diangle = 63.8
        self.CA_CB_CG_CD_diangle = 179.8
        self.CB_CG_CD_OE1_diangle = 6.2
        self.CB_CG_CD_OE2_diangle = -(180.0 - self.CB_CG_CD_OE1_diangle)
        self.residue_name = "e"


class GlnGeo(Geo):
    """Geometry of Glutamine"""

    _rotamer_count = 3

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.0849

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5029
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.8134

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 113.75
        self.N_CA_CB_CG_diangle = -60.2

        self.CG_CD_length = 1.52
        self.CB_CG_CD_angle = 112.78
        self.CA_CB_CG_CD_diangle = -69.6

        self.CD_OE1_length = 1.24
        self.CG_CD_OE1_angle = 120.86
        self.CB_CG_CD_OE1_diangle = -50.5

        self.CD_NE2_length = 1.33
        self.CG_CD_NE2_angle = 116.50
        self.CB_CG_CD_NE2_diangle = 180 + self.CB_CG_CD_OE1_diangle

        self.residue_name = "Q"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD_diangle",
                "CB_CG_CD_OE1_diangle",
            ],
        )
        if len(values) < 3:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD_diangle = values[1]
        self.CB_CG_CD_OE1_diangle = values[2]
        if self.CB_CG_CD_OE1_diangle > 0:
            self.CB_CG_CD_NE2_diangle = values[2] - 180.0
        else:
            self.CB_CG_CD_NE2_diangle = values[2] + 180.0

    def generateRandomRotamers(self):
        rotamer_bins = [-60, 60, 180]
        tempList = []
        for _ in range(0, 3):
            tempList.append(random.choice(rotamer_bins))
        self.inputRotamers(tempList)


class DGlnGeo(GlnGeo):
    """Geometry of D-Glutamine"""

    def __init__(self):
        super(DGlnGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.8134
        self.N_CA_CB_CG_diangle = 60.2
        self.CA_CB_CG_CD_diangle = 69.6
        self.CB_CG_CD_OE1_diangle = 50.5
        self.CB_CG_CD_NE2_diangle = -(180 - self.CB_CG_CD_OE1_diangle)
        self.residue_name = "q"


class MetGeo(Geo):
    """Geometry of Methionine"""

    _rotamer_count = 3

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.9416

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.4816
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6733

        self.CB_CG_length = 1.52
        self.CA_CB_CG_angle = 113.68
        self.N_CA_CB_CG_diangle = -64.4

        self.CG_SD_length = 1.81
        self.CB_CG_SD_angle = 112.69
        self.CA_CB_CG_SD_diangle = -179.6

        self.SD_CE_length = 1.79
        self.CG_SD_CE_angle = 100.61
        self.CB_CG_SD_CE_diangle = 70.1

        self.residue_name = "M"

    def inputRotamers(self, rotamer: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamer,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_SD_diangle",
                "CB_CG_SD_CE_diangle",
            ],
        )
        if len(values) < 3:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_SD_diangle = values[1]
        self.CB_CG_SD_CE_diangle = values[2]

    def generateRandomRotamers(self):
        rotamer_bins = [-60, 60, 180]
        tempList = []
        for _ in range(0, 3):
            tempList.append(random.choice(rotamer_bins))
        self.inputRotamers(tempList)


class DMetGeo(MetGeo):
    """Geometry of D-Methionine"""

    def __init__(self):
        super(DMetGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.6733
        self.N_CA_CB_CG_diangle = 64.4
        self.CA_CB_CG_SD_diangle = 179.6
        self.CB_CG_SD_CE_diangle = -70.1
        self.residue_name = "m"


class HisGeo(Geo):
    """Geometry of Histidine"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 111.0859

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.4732
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6711

        self.CB_CG_length = 1.49
        self.CA_CB_CG_angle = 113.74
        self.N_CA_CB_CG_diangle = -63.2

        self.CG_ND1_length = 1.38
        self.CB_CG_ND1_angle = 122.85
        self.CA_CB_CG_ND1_diangle = -75.7

        self.CG_CD2_length = 1.35
        self.CB_CG_CD2_angle = 130.61
        self.CA_CB_CG_CD2_diangle = 180.0 + self.CA_CB_CG_ND1_diangle

        self.ND1_CE1_length = 1.32
        self.CG_ND1_CE1_angle = 108.5
        self.CB_CG_ND1_CE1_diangle = 180.0

        self.CD2_NE2_length = 1.35
        self.CG_CD2_NE2_angle = 108.5
        self.CB_CG_CD2_NE2_diangle = 180.0

        self.residue_name = "H"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_ND1_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_ND1_diangle = values[1]
        if self.CA_CB_CG_ND1_diangle > 0:
            self.CA_CB_CG_CD2_diangle = values[1] - 180.0
        else:
            self.CA_CB_CG_CD2_diangle = values[1] + 180.0


class DHisGeo(HisGeo):
    """Geometry of D-Histidine"""

    def __init__(self):
        super(DHisGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.6711
        self.N_CA_CB_CG_diangle = 63.2
        self.CA_CB_CG_ND1_diangle = 75.7
        self.CA_CB_CG_CD2_diangle = -(180.0 - self.CA_CB_CG_ND1_diangle)
        self.CB_CG_ND1_CE1_diangle = -180.0
        self.CB_CG_CD2_NE2_diangle = -180.0
        self.residue_name = "h"


class ProGeo(Geo):
    """Geometry of Proline"""

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 112.7499

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.2945
        self.N_CA_C_O_diangle = -45.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 115.2975

        self.CB_CG_length = 1.49
        self.CA_CB_CG_angle = 104.21
        self.N_CA_CB_CG_diangle = 29.6

        self.CG_CD_length = 1.50
        self.CB_CG_CD_angle = 105.03
        self.CA_CB_CG_CD_diangle = -34.8

        self.residue_name = "P"


class DProGeo(ProGeo):
    """Geometry of D-Proline"""

    def __init__(self):
        super(DProGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = 45.0
        self.N_C_CA_CB_diangle = -115.2975
        self.N_CA_CB_CG_diangle = -29.6
        self.CA_CB_CG_CD_diangle = 34.8
        self.residue_name = "p"


class PheGeo(Geo):
    """Geometry of Phenylalanine"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.7528

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5316
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6054

        self.CB_CG_length = 1.50
        self.CA_CB_CG_angle = 113.85
        self.N_CA_CB_CG_diangle = -64.7

        self.CG_CD1_length = 1.39
        self.CB_CG_CD1_angle = 120.0
        self.CA_CB_CG_CD1_diangle = 93.3

        self.CG_CD2_length = 1.39
        self.CB_CG_CD2_angle = 120.0
        self.CA_CB_CG_CD2_diangle = self.CA_CB_CG_CD1_diangle - 180.0

        self.CD1_CE1_length = 1.39
        self.CG_CD1_CE1_angle = 120.0
        self.CB_CG_CD1_CE1_diangle = 180.0

        self.CD2_CE2_length = 1.39
        self.CG_CD2_CE2_angle = 120.0
        self.CB_CG_CD2_CE2_diangle = 180.0

        self.CE1_CZ_length = 1.39
        self.CD1_CE1_CZ_angle = 120.0
        self.CG_CD1_CE1_CZ_diangle = 0.0

        self.residue_name = "F"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD1_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD1_diangle = values[1]
        if self.CA_CB_CG_CD1_diangle > 0:
            self.CA_CB_CG_CD2_diangle = values[1] - 180.0
        else:
            self.CA_CB_CG_CD2_diangle = values[1] + 180.0


class DPheGeo(PheGeo):
    """Geometry of D-Phenylalanine"""

    def __init__(self):
        super(DPheGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.6054
        self.N_CA_CB_CG_diangle = 64.7
        self.CA_CB_CG_CD1_diangle = -93.3
        self.CA_CB_CG_CD2_diangle = self.CA_CB_CG_CD1_diangle + 180.0
        self.CB_CG_CD1_CE1_diangle = -180.0
        self.CB_CG_CD2_CE2_diangle = -180.0
        self.CG_CD1_CE1_CZ_diangle = -0.0
        self.residue_name = "f"


class TyrGeo(Geo):
    """Geometry of Tyrosine"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.9288

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5434
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6023

        self.CB_CG_length = 1.51
        self.CA_CB_CG_angle = 113.8
        self.N_CA_CB_CG_diangle = -64.3

        # Symmetric exocyclic angles at CG give a regular planar aromatic ring
        # (CD1-CG-CD2 = 120 deg, CZ-CE2 closure = 1.39 A).
        self.CG_CD1_length = 1.39
        self.CB_CG_CD1_angle = 120.0
        self.CA_CB_CG_CD1_diangle = 93.1

        self.CG_CD2_length = 1.39
        self.CB_CG_CD2_angle = 120.0
        self.CA_CB_CG_CD2_diangle = self.CA_CB_CG_CD1_diangle + 180.0

        self.CD1_CE1_length = 1.39
        self.CG_CD1_CE1_angle = 120.0
        self.CB_CG_CD1_CE1_diangle = 180.0

        self.CD2_CE2_length = 1.39
        self.CG_CD2_CE2_angle = 120.0
        self.CB_CG_CD2_CE2_diangle = 180.0

        self.CE1_CZ_length = 1.39
        self.CD1_CE1_CZ_angle = 120.0
        self.CG_CD1_CE1_CZ_diangle = 0.0

        # Phenolic C-O length ~1.36 A (CCD TYR ideal 1.358 A).
        self.CZ_OH_length = 1.36
        self.CE1_CZ_OH_angle = 119.78
        self.CD1_CE1_CZ_OH_diangle = 180.0

        self.residue_name = "Y"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD1_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD1_diangle = values[1]
        if self.CA_CB_CG_CD1_diangle > 0:
            self.CA_CB_CG_CD2_diangle = values[1] - 180.0
        else:
            self.CA_CB_CG_CD2_diangle = values[1] + 180.0


class DTyrGeo(TyrGeo):
    """Geometry of D-Tyrosine"""

    def __init__(self):
        super(DTyrGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.6023
        self.N_CA_CB_CG_diangle = 64.3
        self.CA_CB_CG_CD1_diangle = -93.1
        self.CA_CB_CG_CD2_diangle = self.CA_CB_CG_CD1_diangle - 180.0
        self.CB_CG_CD1_CE1_diangle = -180.0
        self.CB_CG_CD2_CE2_diangle = -180.0
        self.CG_CD1_CE1_CZ_diangle = -0.0
        self.CD1_CE1_CZ_OH_diangle = -180.0
        self.residue_name = "y"


class TrpGeo(Geo):
    """Geometry of Tryptophan"""

    _rotamer_count = 2

    def __init__(self):
        self.CA_N_length = 1.46
        self.CA_C_length = 1.52
        self.N_CA_C_angle = 110.8914

        self.C_O_length = 1.23
        self.CA_C_O_angle = 120.5117
        self.N_CA_C_O_diangle = 120.0

        self.phi = -120
        self.psi_im1 = 140
        self.omega = 180.0
        self.peptide_bond = 1.33
        self.CA_C_N_angle = 116.642992978143
        self.C_N_CA_angle = 121.382215820277

        self.CA_CB_length = 1.52
        self.C_CA_CB_angle = 109.5
        self.N_C_CA_CB_diangle = 122.6112

        self.CB_CG_length = 1.50
        self.CA_CB_CG_angle = 114.10
        self.N_CA_CB_CG_diangle = -66.4

        # Fused indole ring: five-ring non-shared geometry is based on CCD TRP
        # ideal coordinates, while the benzene ring is regular (1.39 A, 120 deg)
        # with CG-CD2-CE3 set so CE2-CD2-CE3 = 120 deg. Ring dihedrals stay
        # planar, closing CH2-CZ3 at 1.39 A and NE1-CE2 at 1.382 A.
        self.CG_CD1_length = 1.3426
        self.CB_CG_CD1_angle = 126.50
        self.CA_CB_CG_CD1_diangle = 96.3

        self.CG_CD2_length = 1.4639
        self.CB_CG_CD2_angle = 126.51
        self.CA_CB_CG_CD2_diangle = self.CA_CB_CG_CD1_diangle - 180.0

        self.CD1_NE1_length = 1.3686
        self.CG_CD1_NE1_angle = 109.93
        self.CB_CG_CD1_NE1_diangle = 180.0

        self.CD2_CE2_length = 1.39
        self.CG_CD2_CE2_angle = 106.08
        self.CB_CG_CD2_CE2_diangle = 180.0

        self.CD2_CE3_length = 1.39
        self.CG_CD2_CE3_angle = 133.92
        self.CB_CG_CD2_CE3_diangle = 0.0

        self.CE2_CZ2_length = 1.39
        self.CD2_CE2_CZ2_angle = 120.0
        self.CG_CD2_CE2_CZ2_diangle = 180.0

        self.CE3_CZ3_length = 1.39
        self.CD2_CE3_CZ3_angle = 120.0
        self.CG_CD2_CE3_CZ3_diangle = 180.0

        self.CZ2_CH2_length = 1.39
        self.CE2_CZ2_CH2_angle = 120.0
        self.CD2_CE2_CZ2_CH2_diangle = 0.0

        self.residue_name = "W"

    def inputRotamers(self, rotamers: List[float]) -> None:
        values = self._validated_rotamer_values(
            rotamers,
            [
                "N_CA_CB_CG_diangle",
                "CA_CB_CG_CD1_diangle",
            ],
        )
        if len(values) < 2:
            print("Input Rotamers List: not long enough")
            return
        self.N_CA_CB_CG_diangle = values[0]
        self.CA_CB_CG_CD1_diangle = values[1]
        if self.CA_CB_CG_CD1_diangle > 0:
            self.CA_CB_CG_CD2_diangle = values[1] - 180.0
        else:
            self.CA_CB_CG_CD2_diangle = values[1] + 180.0


class DTrpGeo(TrpGeo):
    """Geometry of D-Tryptophan"""

    def __init__(self):
        super(DTrpGeo, self).__init__()
        self.phi = 120
        self.psi_im1 = -140
        self.omega = -180.0
        self.N_CA_C_O_diangle = -120.0
        self.N_C_CA_CB_diangle = -122.6112
        self.N_CA_CB_CG_diangle = 66.4
        self.CA_CB_CG_CD1_diangle = -96.3
        self.CA_CB_CG_CD2_diangle = self.CA_CB_CG_CD1_diangle + 180.0
        self.CB_CG_CD1_NE1_diangle = -180.0
        self.CB_CG_CD2_CE2_diangle = -180.0
        self.CB_CG_CD2_CE3_diangle = -0.0
        self.CG_CD2_CE2_CZ2_diangle = -180.0
        self.CG_CD2_CE3_CZ3_diangle = -180.0
        self.CD2_CE2_CZ2_CH2_diangle = -0.0
        self.residue_name = "w"


def geometry(AA: str) -> Geo:
    """Generates the geometry of the requested amino acid.
    The amino acid needs to be specified by its single-letter
    code. If an invalid code is specified, the function
    raises a ValueError."""
    if AA == "ACE":
        return AceGeo()
    elif AA == "NME":
        return NmeGeo()
    elif AA == "G":
        return GlyGeo()
    elif AA == "g":
        return DGlyGeo()
    elif AA == "A":
        return AlaGeo()
    elif AA == "a":
        return DAlaGeo()
    elif AA == "S":
        return SerGeo()
    elif AA == "s":
        return DSerGeo()
    elif AA == "C":
        return CysGeo()
    elif AA == "c":
        return DCysGeo()
    elif AA == "V":
        return ValGeo()
    elif AA == "v":
        return DValGeo()
    elif AA == "I":
        return IleGeo()
    elif AA == "i":
        return DIleGeo()
    elif AA == "L":
        return LeuGeo()
    elif AA == "l":
        return DLeuGeo()
    elif AA == "T":
        return ThrGeo()
    elif AA == "t":
        return DThrGeo()
    elif AA == "R":
        return ArgGeo()
    elif AA == "r":
        return DArgGeo()
    elif AA == "K":
        return LysGeo()
    elif AA == "k":
        return DLysGeo()
    elif AA == "D":
        return AspGeo()
    elif AA == "d":
        return DAspGeo()
    elif AA == "E":
        return GluGeo()
    elif AA == "e":
        return DGluGeo()
    elif AA == "N":
        return AsnGeo()
    elif AA == "n":
        return DAsnGeo()
    elif AA == "Q":
        return GlnGeo()
    elif AA == "q":
        return DGlnGeo()
    elif AA == "M":
        return MetGeo()
    elif AA == "m":
        return DMetGeo()
    elif AA == "H":
        return HisGeo()
    elif AA == "h":
        return DHisGeo()
    elif AA == "P":
        return ProGeo()
    elif AA == "p":
        return DProGeo()
    elif AA == "F":
        return PheGeo()
    elif AA == "f":
        return DPheGeo()
    elif AA == "Y":
        return TyrGeo()
    elif AA == "y":
        return DTyrGeo()
    elif AA == "W":
        return TrpGeo()
    elif AA == "w":
        return DTrpGeo()
    else:
        raise ValueError(f"Invalid amino acid argument: {AA!r}")


def rotamer_count(geo) -> int:
    """Return the number of rotamer angles expected for a geometry object.

    ``geo`` may be a :class:`Geo` instance (including a modified-residue
    ``SpecGeo``) or a standard residue key accepted by :func:`geometry`.
    Geometries/residues without rotamer support (for example Ala, Gly, Pro,
    ACE and NME) return 0.
    """
    if isinstance(geo, str):
        geo = geometry(geo)
    if not isinstance(geo, Geo):
        raise TypeError(
            "geo must be a Geometry.Geo instance or standard residue key, "
            "got {}".format(type(geo).__name__)
        )
    return geo.rotamer_count()
