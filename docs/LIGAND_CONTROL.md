# A neutral graph control

The [2D SDF](../tests/fixtures/ligand/butanol.sdf) is an original Kidepolku
fixture under Apache-2.0. It describes the public compound
[(S)-butan-2-ol](https://pubchem.ncbi.nlm.nih.gov/#query=BTANRVKWQNVYAZ-BYPYZUCNSA-N).
No database record, experimental coordinates or third-party parameters were copied.
The starting graph was written as `C[C@H](O)CC` with the neutral alcohol explicitly
chosen. RDKit 2025.9.6 added ten graph hydrogens for the fixture only. Atom order
was numbered 1 through 15 before 2D depiction and SDWriter export.

Install the optional `rdkit` extra. [RDKit](https://www.rdkit.org/docs/GettingStartedInPython.html)
is a separate BSD-licensed dependency. The reader retains explicit hydrogens and
does not assign a microstate. Stereo priorities are evaluated on a copy without
map numbers, then mapped back to the original sites. The wedge at carbon 2
specifies S (priorities OH, ethyl, methyl, H). The drawing has no physical scale.

## One conformer

[ETKDGv3](https://www.rdkit.org/docs/RDKit_Book.html#conformer-generation)
runs with one thread, the selected positive seed and chirality enforcement.
The native conformer SDF stores Å to four decimals. Re-read its coordinates,
remove stereo annotations and assign chirality again from 3D before accepting.
A 0.5 Å minimum intersite separation screens gross overlap only. Repeating seed
42 in the pinned environment produced identical bytes. Cross-platform bit
identity and conformational populations have not been tested.

## Partial charge protocol

For this fixed explicit graph use the pinned, open RDKit
[ComputeGasteigerCharges](https://www.rdkit.org/docs/source/rdkit.Chem.rdPartialCharges.html)
with 12 iterations and parameter failure enabled. This graph-only control uses
zero conformers. Do not select or average geometries. Keep the 15 atomic charges
in input order, including all H, and compare the unmodified sum with the formal
charge within 1e-10 e. The CSV and its digest preserve this choice. The alternate
ordering test uses the same backend. Formal neutrality and equivalent methyl
hydrogens check bookkeeping, without validating electrostatic accuracy or any
force field's recommended charge procedure.
