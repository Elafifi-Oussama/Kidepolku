# Neon pair table · CC BY 4.0

Oussama Elafifi (2026), [Scientific reproducibility package for nonadditive
three-body interactions in semiclassical liquid neon](https://doi.org/10.5281/zenodo.22110423),
version 2.0.0-reviewer. Copyright © 2026 the author.
The owner supplied the numerical data file
`Ne_Hellmann2021_FH2_T30.2600K.table` under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
Redistributed unchanged. Retain this attribution with redistributed copies.

SHA-256 `639dc514efc7b966239b6bc0a4b58b9a6831d95d11e40b646287c07b7acbabc5`.

The pair is based on [Hellmann et al. (2021)](https://doi.org/10.1063/5.0047999)
with the FH2 correction in [Elafifi (2026), Eq. 3](https://doi.org/10.1016/j.molliq.2026.129940).
This notice applies to this table alone. The deposit's GPL-2.0-only
software is separate and is not included here.

## Molecular name records

The two mapped, explicit-hydrogen SDF drawings are Kidepolku-authored test
inputs under Apache-2.0. The (S)-butan-2-ol record matches the project's
original ligand fixture. Ethanol was drawn with RDKit 2025.9.6 from neutral
CCO, adding all hydrogens, assigning maps in atom order from 1, and computing
2D coordinates. Neither file includes force-field parameters. The name
catalogue and the optional PubChem metadata lookup are independent.

## Protein–ligand example · PDB 3MXF

P. Filippakopoulos et al. and the Structural Genomics Consortium,
[Crystal structure of the first bromodomain of human BRD4 in complex
with the inhibitor JQ1](https://doi.org/10.2210/pdb3MXF/pdb).
[Original publication](https://doi.org/10.1038/nature09504).
[wwPDB data use policy, CC0 1.0](https://www.wwpdb.org/about/usage-policies).

The bundled file is a gzip copy of the unchanged
[legacy PDB download](https://files.rcsb.org/download/3MXF.pdb) retrieved
on 2026-12-24, revision 4 dated 2023-09-06. SHA-256 of the decompressed bytes
is `534dcb8ea9fa29956249b5133b22187c3867363b16a6b98dd8219c18c5d3250f`.
Kidepolku selects JQ1 A:1 and altloc A in the example. The contact lists,
atom distances and rendered views are computed locally.

`3MXF-donors.json` contains 228 calculated H records attached to retained
protein N/O atoms, with the original donor serials. Kidepolku prepared this
derivative of the same CC0 entry using PDBFixer 1.12.0 and OpenMM 8.6.1
at pH 7 with seed 42, after removing JQ1, solvent and other heterogens.
The JSON includes settings and hashes of the source and prepared structure.
These H positions are model predictions. See the [interaction
checks](../../../docs/INTERACTIONS.md) for the selection and limits.

## Docking control · JQ1

The JQ1 CACTVS isomeric SMILES, formal charge, InChIKey and heavy atom
names come from the [wwPDB Chemical Component Dictionary](https://files.rcsb.org/ligands/download/JQ1.cif)
under the [wwPDB CC0 data policy](https://www.wwpdb.org/about/usage-policies).
Retrieved on 2026-12-24. The source CIF SHA-256 is
`9652a88ed9dd1f78e4dbfd2fcd127e40a9643fc5b111d84d8e615adc399213e5`.
The name map follows a heavy-graph match of the CACTVS SMILES against
the CCD atom and bond tables. The [docking example](../../../docs/DOCKING.md)
uses this graph independently of the coordinates in 3MXF.

### AM1-BCC reference for the JQ1 control

Kidepolku calculated the 57 charges in `JQ1-bcc.json` on 2026-12-24
from the independent seed-42 conformer of that CCD graph. The file
records the input, output and provider hashes, raw values, uniform
rounding correction and command (AmberTools 26.0, SQM 19). It includes
no AmberTools program or parameter files. The [complex dynamics
guide](../../../docs/COMPLEX_MD.md) explains the exact-input restriction.

### BRD4–JQ1 measurements

`studio/complex-example.json.gz` contains measurements and run records from
Kidepolku's OpenMM CPU control, calculated on 2026-12-24. They derive from
the [3MXF structure](https://doi.org/10.2210/pdb3MXF/pdb) and the JQ1
graph and charge preparation described above. The records include the
parent and continuation hashes. The [protocol](../../../docs/COMPLEX_MD.md)
identifies the specific pose, model, sampling windows and limits.

`studio/interaction-example.json.gz` is a derived view of the same
BRD4–JQ1 startup. It includes a subset of the continuous DCD coordinates,
events and the source SHA-256 digests. The [interaction rules](../../../docs/COMPLEX_MD.md#interaction-map)
use the placed +1 JQ1 graph and system PDB identifiers. The source
structure and graph have the same attribution as above.

`studio/water-startup.json.gz` and `studio/water-example.json.gz` contain
Kidepolku measurements and display coordinates for that startup and a
separate OpenMM conditioning run, respectively. Both derive from
[3MXF](https://doi.org/10.2210/pdb3MXF/pdb) and the +1 JQ1 CCD graph
above under the [wwPDB CC0 data policy](https://www.wwpdb.org/about/usage-policies).
The TIP3P waters were added in simulation preparation. They are not
crystallographic waters. See the [water analysis](../../../docs/COMPLEX_MD.md#water-bridges)
for the sampling windows and trajectory digests.

`studio/interaction-replicas.json.gz` records a comparison of three
Kidepolku OpenMM trajectories from pose 1 of the same CC0-derived control.
It preserves the reviewed graph and settings, frame indices and input
digests for three separate solvent preparations. The [replica protocol](../../../docs/COMPLEX_MD.md#interaction-replicas)
specifies the seeds and distinguishes these samples from the longer
water-bridge recording.

`studio/ligand-stability.json.gz` contains Kidepolku measurements and
selected heavy-atom coordinates from three new OpenMM conditioning
trajectories of that same [3MXF](https://doi.org/10.2210/pdb3MXF/pdb)
and [JQ1](https://files.rcsb.org/ligands/download/JQ1.cif) control
([wwPDB CC0](https://www.wwpdb.org/about/usage-policies)). See the
[ligand motion protocol](../../../docs/COMPLEX_MD.md#ligand-stability)
for the reference frames and data checks. The pocket subset is for display.

`studio/pocket-dynamics.json.gz` contains [ten pocket measurements](../../../docs/POCKET_DYNAMICS.md)
and selected coordinates from three Kidepolku conditioning trajectories
of the same [3MXF](https://doi.org/10.2210/pdb3MXF/pdb) and
[JQ1](https://files.rcsb.org/ligands/download/JQ1.cif) control
([wwPDB CC0](https://www.wwpdb.org/about/usage-policies)). Each trajectory
retains its own hashes and uses the same fixed residue selection.

### Isolated BRD4 measurements

`studio/protein-water.json.gz` contains measurements calculated with
Kidepolku and OpenMM from [3MXF](https://doi.org/10.2210/pdb3MXF/pdb)
chain A. The prepared model excludes JQ1 and crystallographic waters.
Each block contains its own trajectory digest and structural analysis
linked to that exact DCD. The [OpenMM guide](../../../docs/OPENMM_TOOLS.md#protein-stability)
describes the regeneration, checks and limits. No native trajectory
or executable checkpoint is bundled.

## Synthetic peptide controls

Kidepolku generated `GAG.pdb` and `GKG.pdb` locally from the two
tripeptide sequences using RDKit 2025.09.6. See the [recipe and
recording](../../../docs/GROMACS_PEPTIDE.md#measured-startup-checks).
The structures and the derived observables in `studio/peptide-startup.json`
are project examples under Apache-2.0. No external PDB entry, force-field
files, solvent coordinates or GROMACS binaries are distributed with these
controls.

## Gaussian basis sets

The files in `basis/` hold the numbers of the
[Basis Set Exchange](https://www.basissetexchange.org), version 0.12 of its data, for
elements up to krypton. They were written by `developer/basis_sets.py`, which changes the
spacing and nothing else. Copyright © 2020 The Molecular Sciences Software Institute,
Virginia Tech, BSD-3-Clause. The first lines of each file name the original publications.
Please cite B. P. Pritchard et al., J. Chem. Inf. Model. 2019, 59, 4814,
[doi:10.1021/acs.jcim.9b00725](https://doi.org/10.1021/acs.jcim.9b00725).

The file says whether d functions are Cartesian (six) or spherical (five). For 6-311G**
the exchange marks Na to Ar as Cartesian and the other elements as spherical. Kidepolku
uses five functions for all of them. Scandium to zinc are left out of 6-31G* and 6-31G**,
because those sets mix Cartesian d with spherical f functions.
