# PeptideConstructor: A simple Python library to generate model (DL-) peptides with different secondary structure.


[![PyPI version](https://badge.fury.io/py/PeptideConstructor.svg)](https://badge.fury.io/py/PeptideConstructor)
![PyPI - Downloads](https://img.shields.io/pypi/dm/PeptideConstructor)
![PyPI - License](https://img.shields.io/pypi/l/PeptideConstructor)

![cover](./cover.png)


## Still working on this:

- [x] add D amino acids support
- [x] add command-line interface support
- [ ] add support of more amino acids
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

## Usage

After installation, the `PCcli` command can be called from your terminal. `PCcli` can generate peptide PDB files from sequences in a simple way.

For instance:

```
PCcli -s AaDdKSQym -o test.pdb
```
which will generate a `test.pdb` file in the current working directory, containing a peptide with the sequence `AaDdKSQym`. Uppercase letters indicate L amino acids and lowercase letters indicate D amino acids.

Secondary structure and capping can also be applied through `PCcli`.

```
PCcli -s AaDdKSQym -o test.pdb -ss a -cap 1
```

**parameters** : 

- `-s` : peptide sequence. Uppercases indicate L amino acids while lowercases indicate D amino acids
- `-o` : output PDB file name
- `-ss` : (optional) secondary structure you want:
  -  `l` for no secondary structure assignment (default)
  -  `a` for alpha helix 
  -  `b` for beta sheet 
  -  `la` for left hand helix 
  -  `lb` for mirror inverted beta sheet
- `-cap` : (optional) capping:
  - `0` for no capping (default)
  - `1` for capping (`ACE` at the N terminal and `NME` at the C terminal)
  - `2` for adding only `ACE` to the N terminal
  - `3` for adding only `NME` at the C terminal

**Examples** :

Peptides can also be generated programmatically.

See the `examples/` directory for more examples of generating peptides in code.

See [PeptideBuilder](https://github.com/clauswilke/PeptideBuilder) for more information.

## Python API

`build_peptide` builds a peptide directly from a one-letter sequence and returns a `Bio.PDB` structure:

```python
from PeptideConstructor import build_peptide

linear = build_peptide("AKlsDe")                  # no cap, adds a terminal OXT
helix = build_peptide("AKlsDe", secondary_structure="a")
capped = build_peptide("AKlsDe", secondary_structure="a", cap=1)
```

Arguments:

- `sequence` : one-letter sequence. Uppercase letters are L amino acids and lowercase letters are D amino acids.
- `secondary_structure` : `"l"` (keep the geometry defaults, default), `"a"` (alpha helix), `"b"` (beta sheet), `"la"` (left-handed helix), `"lb"` (mirror beta sheet), or a list/tuple with one entry per input residue. Each per-residue entry is a preset string (`"l"` keeps the geometry defaults for that residue) or an explicit `(phi, psi_im1)` pair of numbers:

  ```python
  mixed = build_peptide(
      "ACDE", secondary_structure=["a", "b", (-60.0, -50.0), "l"]
  )
  ```

  Presets are assigned directly only to the input residues; the `NME` cap's `psi_im1` carries the ψ of the last input residue.
- `cap` : `0` no capping (adds terminal `OXT`), `1` `ACE` and `NME`, `2` `ACE` only (adds terminal `OXT`), `3` `NME` only.
- `rotamers` : optional mapping from 0-based input-residue index to a list/tuple of side-chain dihedral angles, passed to that residue's geometry:

  ```python
  rotated = build_peptide("AV", rotamers={1: [70.0, -170.0]})
  ```

  Residues without rotamer support (for example Ala, Gly and Pro) raise `ValueError`.

Structures can be written with the standard Biopython writer:

```python
import Bio.PDB

out = Bio.PDB.PDBIO()
out.set_structure(capped)
out.save("capped.pdb")
```

`seq2pep` remains available as a compatibility entry point and returns the structure together with the capped residue names:

```python
from PeptideConstructor import seq2pep

structure, capped_sequence = seq2pep("AKlsDe", cap=1, ss="a")
```

## Extending an existing structure

Residues can be appended to the C terminus of an existing chain with
`append_residues` (a one-letter sequence) or `append_residue` (a single
one-letter code or `Geometry` object). The structure is modified in place:

```python
from Bio.PDB import PDBIO, PDBParser
from PeptideConstructor import append_residues, validate_structure

structure = PDBParser(QUIET=True).get_structure("input", "input.pdb")
append_residues(structure, "AG", chain_id="A", secondary_structure="l")

report = validate_structure(structure)
print(report.ok, report.summary())

out = PDBIO()
out.set_structure(structure)
out.save("extended.pdb")
```

`validate_structure` checks the whole chain, so the report may also contain
pre-existing deviations from the input structure itself (for example
non-ideal bond lengths or missing atoms in the original PDB), which are not
necessarily caused by the append. Prefer comparing the new terminus or the
whole-chain result against the expected structure.

Arguments mirror the builder: `chain_id`/`model_id` select the chain to
extend, `secondary_structure` accepts the same presets (or one entry per
appended residue), and `rotamers` maps 0-based indices in the appended
sequence to rotamer angles. `append_residue` additionally accepts `phi`,
`psi_im1` and `omega` overrides when the residue is given as a string, and
`preserve_oxt` controls the terminal `OXT` (default `True`).

Rules and limitations:

- Only C-terminal extension is supported. The chain's last residue must be
  one of the 20 standard amino acids and must contain `N`, `CA`, `C` and `O`;
  `ACE`/`NME` caps, hetero residues and incomplete residues raise
  `ValueError`. N-terminal extension, insertion into a chain, and
  alternate-location handling are not implemented.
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

- **D amino acids.** Lowercase letters (for example `a`) select D-amino-acid geometry: the chirality is encoded in the generated coordinates, not in the residue names. PDB files therefore still use the standard three-letter residue names (for example `ALA`) for both L and D residues. The `USER  Sequence` header written by `PCcli` preserves the original case, so D residues remain identifiable.
- **Secondary-structure presets.** `-ss a/b/la/lb` assigns one uniform backbone dihedral preset (`phi`/`psi_im1`) to every residue. The `a` preset is the right-handed alpha-helix preset, and `b` uses the standard L-residue beta values. Because these presets are defined for L residues, D-rich peptides are usually better described with `-ss la`/`-ss lb`, or with `phi`/`psi_im1` set for each residue through the lower-level `PeptideBuilder` API. `PCcli` warns when `-ss a` or `-ss b` is combined with D residues and does not modify any dihedral angles automatically.
- **Capping.** `-cap 1` and `-cap 3` add `NME` at the C terminus, which already provides the C-terminal methylamide; an `OXT` atom should not be added in that case. `PCcli` adds `OXT` only when the C terminus is not capped. `NME`'s `psi_im1` in the builder is the preceding residue's ψ, so a capped C terminus carries the ψ of the last input residue. For a default D terminal residue, the capped terminal ψ is therefore the D default -140° rather than the legacy L-type +140°; this is an intentional scientific-consistency correction, and `build_peptide`, `seq2pep`/`PCcli`, and `make_extended_structure(capping=True)` now agree on it.
- **Proline.** The alpha-helix preset can produce coordinate conflicts for proline (or D-proline). Structures containing proline in a helix should be repaired or energy-minimized with an external tool before use.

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
```

`sequence` is the uncapped one-letter sequence in structure order (`ACE`/`NME` caps are excluded). Uppercase letters expect L residues and lowercase letters expect D residues; when the sequence is supplied, the residue count, residue identity and CA chirality are checked.

The checks are:

- missing backbone/capping atoms and duplicated atom names (side-chain completeness is not checked);
- an empty chain (no ATOM residues after HETATM records are skipped);
- `ACE`/`NME` cap placement and cap atoms that must not be present;
- `OXT` placement (last residue only and never on a cap; a missing `OXT` is not an error);
- backbone bond lengths and angles against the reference values in `PeptideConstructor.Geometry`;
- peptide-bond planarity; both cis and trans are accepted, so a Pro cis bond is not flagged;
- CA chirality against the case of the supplied sequence;
- simple heavy-atom clashes between residues whose residue numbers differ by more than one (enabled by default).

The default tolerances are `bond_tolerance=0.05` Å, `angle_tolerance=5.0`°, `omega_tolerance=30.0`° and `clash_cutoff=1.8` Å; the clash scan can be disabled with `check_clashes=False`.

Errors mark structurally invalid features (for example missing backbone/capping atoms, an empty chain, misplaced caps/OXT, sequence or chirality mismatches). Warnings mark deviations that may be intentional (bond-length/angle drift, a non-planar peptide bond, a clash). Problems are only reported by default; `strict=True` raises `PeptideValidationError` when the report contains an error.

This validation is a geometry and stereochemistry self-check only. It does **not** use a force field, evaluate energies or prove that a structure is stable or physically favorable.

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
