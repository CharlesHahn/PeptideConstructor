# wwPDB CCD test fixtures

These are real wwPDB Chemical Component Dictionary (CCD) CIF files, fetched for
offline tests of `PeptideConstructor.ccd_provider.CCDProvider`. They were
downloaded on 2026-12-21 (UTC) from the RCSB PDB ligand view URLs:

`https://files.rcsb.org/ligands/view/<ID>.cif`

| File | CCD ID / name | Source URL | SHA-256 |
| --- | --- | --- | --- |
| `SEP.cif` | `SEP` PHOSPHOSERINE | https://files.rcsb.org/ligands/view/SEP.cif | `8a64575a99938ed0960684067183d8b7a85daabb204fda3c13c24fa9353e86a9` |
| `TPO.cif` | `TPO` PHOSPHOTHREONINE | https://files.rcsb.org/ligands/view/TPO.cif | `d642585cb6396dd78eccb0240a3ed654a27b772881e719b8d3d298cd57d57b1b` |
| `HYP.cif` | `HYP` 4-HYDROXYPROLINE | https://files.rcsb.org/ligands/view/HYP.cif | `4150e8042bfe6d386eec2ca80ff0dfbeea3c67284d84b84c19c2aa90257d912d` |
| `MSE.cif` | `MSE` SELENOMETHIONINE | https://files.rcsb.org/ligands/view/MSE.cif | `2f8373207105fd6e18aa25ec22cfb229987da61cc79a3980e64d7ee31fb4d31c` |
| `MLY.cif` | `MLY` N-DIMETHYL-LYSINE | https://files.rcsb.org/ligands/view/MLY.cif | `5f6c3878bc50a166a1571237131c262e293eaac0027112d91a885f486e39afc2` |
| `CSO.cif` | `CSO` S-HYDROXYCYSTEINE | https://files.rcsb.org/ligands/view/CSO.cif | `03e8d7fc68c10d378f6306c3c843ef26a8f06104dcb6358fe8a1ab991cf5eb33` |
| `DAL.cif` | `DAL` D-ALANINE | https://files.rcsb.org/ligands/view/DAL.cif | `f29d3359f7a31a3a3a0298e04ae698f06a0002642a2c73075f6511801d75a824` |
| `GLY.cif` | `GLY` GLYCINE | https://files.rcsb.org/ligands/view/GLY.cif | `c49458946b0ebc057db6ad0a4e1557a1caaed4c80a203accd458efddccbf92ff` |

Note: wwPDB CCD, fetched for offline tests. The files are unmodified RCSB
downloads. `SEP`/`TPO`/`HYP`/`MSE`/`MLY`/`CSO` cover L peptide-like
modifications (phosphate, hydroxyl, selenomethionine, dimethyllysine,
sulfenic acid); `DAL` is a real D-peptide component for D chirality inference;
`GLY` is a real glycine-like component used to verify the clear achiral-CA
rejection path. Tests only read these files; they never write to this
directory.
