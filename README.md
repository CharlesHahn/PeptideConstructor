# PeptideConstructor: A simple Python library to generate model (DL-) peptides with different secondary structure.


[![PyPI version](https://badge.fury.io/py/PeptideConstructor.svg)](https://badge.fury.io/py/PeptideConstructor)
![PyPI - Downloads](https://img.shields.io/pypi/dm/PeptideConstructor)
![PyPI - License](https://img.shields.io/pypi/l/PeptideConstructor)

![cover](./cover.png)


## Still working on this:

- [x] add D amino acids support
- [x] add command-line interface support
- [x] add support of more amino acids (built-in modified-residue library: 39 parents × 20 methods → 390 products; see Modified residue library)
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

`build_peptide` builds a peptide directly from a one-letter sequence or a
list/tuple of residue keys (standard one-letter codes and/or modified-residue
library keys) and returns a `Bio.PDB` structure:

```python
from PeptideConstructor import build_peptide

linear = build_peptide("AKlsDe")                  # no cap, adds a terminal OXT
helix = build_peptide("AKlsDe", secondary_structure="a")
capped = build_peptide("AKlsDe", secondary_structure="a", cap=1)

modified = build_peptide(["A", "S:phosphorylation", "K"])
```

Arguments:

- `sequence` : one-letter sequence, or a list/tuple of residue keys. In a
  string, uppercase letters are L amino acids and lowercase letters are D
  amino acids. In a list/tuple, each item is a standard one-letter key or a
  modified-residue library key such as `"S:phosphorylation"` (L) or
  `"s:phosphorylation"` (D); `ACE`/`NME` are controlled by `cap` and rejected
  as sequence items. One-letter behavior is unchanged.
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

  Residues without rotamer support (for example Ala, Gly and Pro) raise `ValueError`. Rotamers are supported for standard amino acids only: novel library products raise `ValueError`, while aliases resolve to their equivalent standard residue and follow its rotamer support.

Structures can be written with the standard Biopython writer:

```python
import Bio.PDB

out = Bio.PDB.PDBIO()
out.set_structure(capped)
out.save("capped.pdb")
```

`seq2pep` remains available as a compatibility entry point. It accepts the same
string or list/tuple inputs as `build_peptide` and returns the structure
together with the capped residue list:

```python
from PeptideConstructor import seq2pep

structure, capped_sequence = seq2pep("AKlsDe", cap=1, ss="a")
modified, capped_keys = seq2pep(["A", "S:phosphorylation", "K"], cap=1, ss="l")
```

## Modified residue library (39 parents × 20 modification methods)

PeptideConstructor includes a built-in, data-driven library of modified
residues in `PeptideConstructor/data/residue_library.json` (schema version 1,
about 970 KB), generated by `scripts/build_residue_library.py`. The catalog
covers 39 parent residues (the 20 standard L-amino acids plus 19 D-amino
acids; there is no D-glycine), 20 modification methods and 390 products.
Product keys have the form `"<parent>:<method>"`, for example
`S:phosphorylation` (L-serine phosphorylation) and `s:phosphorylation` (its D
counterpart; D parents use lowercase keys). Standard one-letter keys
(`A`...`Y`, `a`...`y`) and the `ACE`/`NME` caps continue to work unchanged.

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

The high-level API (`build_peptide`, `seq2pep`, `append_residue`,
`append_residues`, `validate_structure`) accepts library keys. The lower-level
builder also accepts them: pass `geometry_for_key(key)` (a `SpecGeo` for novel
products) to `initialize_res`, `add_residue` or `append_residue`. Other
exports from `PeptideConstructor` include `geometry_for_key`, `resolve_key`,
`PARENT_KEYS`, `METHOD_KEYS`, `PRODUCT_KEYS`, `PARENT_RESIDUES`,
`MODIFICATION_METHODS`, `AtomSpec`, `ResidueSpec` and `SpecGeo`, plus helpers
such as `pdb_name_for_key`, `chirality_for_key`, `is_standard_key`,
`is_library_key`, `is_alias_key`, `expected_atom_names`,
`expected_sidechain_atom_names` and `spec_for_pdb_name`. Catalog constants are
loaded lazily on first access, so importing the package does not require the
JSON file to exist.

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
| **Total** | **20 methods, 39 parents (glycine has no products)** | **390** |

Serine and cysteine are deliberately excluded from the C-H substitution
methods, and glycine has no products. The D counterparts use the same
chemistry on the mirrored parent geometry.

### Provenance and scientific boundary

The catalog is reproducible from `scripts/build_residue_library.py`; no raw
CCD files are stored. Product entries record provenance in
`provenance.mode`, and each method records `source` and `reference_ccd` in the
catalog:

- **`ccd_reference` (16 products: 8 L + 8 D).** Internal length/angle/dihedral
  constants were computed from wwPDB Chemical Component Dictionary (CCD)
  ideal coordinates (fetched in memory on 2026-12-18) for:
  K methylation (`MLY`, N,N-dimethyl-L-lysine; one methyl geometry is reused
  for the monomethyl product while the parent Lys `NZ` geometry is retained),
  K acetylation (`ALY`, N-acetyl-L-lysine), S/T/Y phosphorylation (`SEP`,
  `TPO`, `PTR`), Y sulfation (`TYS`, O-sulfo-L-tyrosine), R citrullination
  (`CIR`, citrulline), and C oxidation (`CSO`, S-hydroxycysteine). The D
  counterparts are mirror constructions of the L atom lists (dihedrals
  negated).
- **`template` (368 products).** Explicit standard covalent geometry
  templates (not CCD-extracted) for heteroatom additions, C-H substitution
  directions, halogen/nitro geometries, and phosphate/sulfate/acetate/
  methyl/malonyl/benzyl groups. Met oxidation uses the `MHO`
  (S-oxymethionine) S=O bond length and angle with an adapted dihedral and is
  marked `template`.
- **`standard_alias` (6 products).** The aliases listed above, which build as
  the equivalent standard residue.

The per-method `source` is `mixed` for methylation, acetylation,
phosphorylation, sulfation and oxidation, `ccd_reference` for citrullination,
and `standard_geometry` for the other 14 methods. Apart from the Met oxidation
exception noted above, only the 16 products marked `ccd_reference` use
CCD-derived internal geometry.

**Scientific boundary.** The library is not a database of experimentally
observed or experimentally validated modifications. Of the 384 novel
products, 16 are marked `ccd_reference` and 368 `template` (including Met
oxidation, which reuses the CCD `MHO` S=O length/angle with an adapted
dihedral); all other numerical parameters are explicit standard covalent
geometry templates. They are synthetic model combinations, and even the
CCD-derived entries borrow ideal internal coordinates only. All entries
contain heavy atoms only: no hydrogens, formal charges, protonation states or
bond orders are represented. Structures are neither energy-minimized nor
parameterized against a force field, and validation is geometric only.
Parent backbone and side-chain geometry is inherited from the existing
package (`Geometry.py` is unchanged; parent side-chain reconstruction matches
the existing builder).

Geometry caveats:

- C-H substitution at aliphatic `CH2` sites chooses one of the two
  symmetry-related tetrahedral directions deterministically, producing one
  epimer only; no biological stereospecificity is implied.
- Proline `CG` hydroxylation is a template product and has not been
  cross-checked against the CCD `HYP` (4-hydroxyproline) component.
- The sulfur stereochemistry of the Met sulfoxide product is unspecified.

### Limitations

- `PCcli`, `make_structure` and `make_extended_structure` remain standard
  one-letter only and do not accept library keys. Use the high-level API or
  the lower-level builder (`initialize_res`/`add_residue`/`SpecGeo`) for
  modified residues.
- `append_residue` and `append_residues` accept library keys, but the
  existing chain's current C terminus must be one of the 20 standard amino
  acids: a chain ending in a library residue cannot be extended further.
- Novel library products do not support `rotamers` and raise `ValueError` if
  a rotamer is requested; aliases resolve to their equivalent standard
  residue and follow normal rotamer support.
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
  This is a Biopython PDBIO formatting limitation, not a library-data issue.
- The catalog file `PeptideConstructor/data/residue_library.json` must be
  included in installed distributions; `setup.py` declares it as package data
  (`package_data={"PeptideConstructor": ["data/*.json"]}` with
  `include_package_data=True`) and `MANIFEST.in` includes it. Without the
  file, catalog-backed operations (library keys, `list_modified_residues`,
  `get_residue_spec`) raise `FileNotFoundError`, while standard one-letter
  paths continue to work.

## Extending an existing structure

Residues can be appended to the C terminus of an existing chain with
`append_residues` (a one-letter sequence or a list/tuple of standard and/or
library residue keys) or `append_residue` (a single one-letter code, library
key or `Geometry` object). The structure is modified in place:

```python
from Bio.PDB import PDBIO, PDBParser
from PeptideConstructor import (
    append_residue,
    append_residues,
    validate_structure,
)

structure = PDBParser(QUIET=True).get_structure("input", "input.pdb")
append_residues(structure, "AG", chain_id="A", secondary_structure="l")
append_residue(structure, "S:phosphorylation", chain_id="A")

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
extend, `sequence` accepts a one-letter string or a list/tuple of standard
one-letter and/or library residue keys, `secondary_structure` accepts the same
presets (or one entry per appended residue), and `rotamers` maps 0-based
indices in the appended sequence to rotamer angles. Library aliases resolve to
their equivalent standard residue; novel library products do not support
rotamers and raise `ValueError` if selected. `append_residue` additionally
accepts `phi`, `psi_im1` and `omega` overrides when the residue is given as a
string, and `preserve_oxt` controls the terminal `OXT` (default `True`).

Rules and limitations:

- Only C-terminal extension is supported. The chain's last residue must be
  one of the 20 standard amino acids and must contain `N`, `CA`, `C` and `O`;
  `ACE`/`NME` caps, hetero residues, incomplete residues and novel library
  residues raise `ValueError`. Library keys can therefore be appended to a
  standard terminus, but a chain that ends in a library residue cannot be
  extended further. N-terminal extension, insertion into a chain, and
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

- **D amino acids.** Lowercase letters (for example `a`) select D-amino-acid geometry: the chirality is encoded in the generated coordinates, not in the residue names. For standard residues, PDB files therefore still use the standard three-letter residue names (for example `ALA`) for both L and D residues. The `USER  Sequence` header written by `PCcli` preserves the original case, so D residues remain identifiable. For library products, lowercase parent keys (for example `s:phosphorylation`) select the D product: novel D products use the catalog `R00`..`R5B` PDB names (novel L products use `Q00`..`Q5B`), and aliases use the standard PDB names with chirality encoded in the coordinates.
- **Modified-residue library and provenance.** The built-in library is a data-driven geometry catalog (`PeptideConstructor/data/residue_library.json`), generated by `scripts/build_residue_library.py` and checked into the repository. It contains 384 novel modified residues and 6 aliases to standard residues; of the 384 novel products, 16 are marked `ccd_reference` (internal geometry from wwPDB CCD ideal coordinates; 8 L + 8 D) and 368 are marked `template` (explicit standard covalent geometry templates; Met oxidation reuses CCD `MHO` S=O length/angle with an adapted dihedral). The library is a model-construction resource, not a record of experimentally observed or validated modifications. All library entries are heavy-atom-only (no hydrogens, formal charges, protonation states or bond orders), are not energy-minimized, and are not parameterized against a force field. For C-H substitution at aliphatic `CH2` sites, one of two enantiotopic directions is selected deterministically (a single epimer; no biological stereospecificity is implied); proline `CG` hydroxylation was not cross-checked against CCD `HYP`, and Met sulfoxide sulfur stereochemistry is unspecified.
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

`sequence` is the uncapped sequence in structure order (`ACE`/`NME` caps are
excluded). It may be a one-letter string, where uppercase letters expect L
residues and lowercase letters expect D residues, or a list/tuple of standard
one-letter and/or library keys (for example `["A", "S:phosphorylation", "K"]`).
When supplied, the residue count, residue identity (PDB residue name) and CA
chirality are checked; aliases expect their equivalent standard residue, and
novel library residues expect their catalog PDB name and chirality. When
`sequence=None`, sequence and chirality are not checked, but recognized
library residues are still validated for side-chain atoms and backbone
geometry.

The checks are:

- missing backbone/capping atoms and duplicated atom names (standard residues, including aliases, are checked for backbone/capping atoms only; novel library residues are additionally checked against the complete heavy side-chain atom list from their catalog specification);
- an empty chain (no ATOM residues after HETATM records are skipped);
- `ACE`/`NME` cap placement and cap atoms that must not be present;
- `OXT` placement (last residue only and never on a cap; a missing `OXT` is not an error);
- backbone bond lengths and angles against the reference values in `PeptideConstructor.Geometry` (novel library residues use their parent standard residue's reference values);
- peptide-bond planarity; both cis and trans are accepted, so a Pro cis bond is not flagged;
- CA chirality against the supplied sequence (case of a one-letter string, or the catalog chirality for a list/tuple of keys);
- simple heavy-atom clashes between residues whose residue numbers differ by more than one (enabled by default).

The default tolerances are `bond_tolerance=0.05` Å, `angle_tolerance=5.0`°, `omega_tolerance=30.0`° and `clash_cutoff=1.8` Å; the clash scan can be disabled with `check_clashes=False`.

Errors mark structurally invalid features (for example missing backbone/capping atoms, an empty chain, misplaced caps/OXT, sequence or chirality mismatches). Warnings mark deviations that may be intentional (bond-length/angle drift, a non-planar peptide bond, a clash). Problems are only reported by default; `strict=True` raises `PeptideValidationError` when the report contains an error.

The side-chain check for novel library residues verifies that the catalog-listed heavy side-chain atoms are present; it does not validate side-chain bond lengths or angles. This validation is a geometry and stereochemistry self-check only. It does **not** use a force field, evaluate energies or prove that a structure is stable or physically favorable.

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
