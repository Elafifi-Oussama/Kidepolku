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
