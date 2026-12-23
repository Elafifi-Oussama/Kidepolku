# Psi4, DFTB+ and Quantum ESPRESSO for isolated molecules

Use these profiles to evaluate one geometry and the force on each atom.
Choose a physical model as well as an executable. Switching from RHF
to SCC-DFTB or plane-wave PBE changes the energy reference.

## One structure, three explicit choices

Install the RDKit extra for MOL and SDF. In the source tree, work in
`examples/`. In the Studio download, work in `samples/`. Choose the second
record of `water.sdf`. The first hydrogen has x = 0.0972 nm in record 2
and 0.0968 nm in record 1. The accompanying MOL and PDB match record 1.
Alternatively select **Import file** in [Studio](STUDIO.md#local-coordinates-and-editing).
The sample below needs only the engine you choose to run.

```pycon
>>> from kidepolku import Molecule, Psi4, DFTBPlus, QuantumEspresso
>>> water = Molecule.from_file("water.sdf", record=2)
>>> rhf = water.quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> tight = water.quantum(method="SCC-DFTB", charge=0, multiplicity=1)
>>> plane = water.quantum(method="PBE", basis="PW-PAW-50RY", charge=0, multiplicity=1)
>>> print(tight.parameters)
>>> print(tight.translate(backend=DFTBPlus()))
>>> result = tight.run(backend=DFTBPlus())
>>> print(result.energy, result.forces)
```

Use `rhf.run(backend=Psi4())` or `plane.run(backend=QuantumEspresso())`
for the other requests. For record 2 we measured −10705.356077 kJ/mol
with DFTB+ and −196820.604869 kJ/mol with Psi4 RHF/STO-3G. These values
identify the sample runs. Do not rank the methods by absolute energy.
Input translation works without executing a job.
Check `kidepolku doctor`, then review the selected request. A detected
executable alone cannot establish compatibility. Keep the generated input,
native output, parameter hashes and original structure. The raw input file
receipt and edit history are available when importing through Studio.

## External dependencies

Install the chosen executable separately and put it on PATH before starting
Studio. No binaries, Slater–Koster files or pseudopotentials ship with
Kidepolku. For DFTB+ and Quantum ESPRESSO set the variable below or pass
`data_dir=` to the Python backend. The required subset of files is
checked against pinned SHA-256 values before execution and copied into
the run directory. Keep their attribution and licence terms when sharing.

### Psi4

Use the [Psi4 command line](https://psicode.org/psi4manual/1.3.2/psithoninput.html)
in its own working environment. Kidepolku invokes `psi4` with one thread.
The generated Psithon uses RHF, STO-3G or 6-31G, a core guess, conventional
PK integrals, bohr coordinates and C1 symmetry with no reorientation or
translation. The wavefunction supplies the energy and gradient. Check the
RHF log, basis, spin populations, atom order and positions. The gradient
changes sign to give force. Supported elements are H, C, N, O and F.

### DFTB+

Point `KIDEPOLKU_DFTB_SK` to the `skfiles` directory in
[mio-1-1 at 263e524](https://github.com/dftbparams/mio/tree/263e52419ce15222c864df9b3f6fbf58bfbdfa0f).
For water this requires H-H.skf, H-O.skf, O-H.skf and O-O.skf.
The profile covers neutral H/C/N/O singlets. Each ordered element pair is
pinned in `src/kidepolku/dftbplus.py` and listed in
`study.parameters["skf_sha256"]`. The `dftb+` job uses parser version 9,
non-periodic GenFormat coordinates in Å, self-consistent charges with
tolerance 1e-10, zero K filling and no dispersion. Check the echoed
geometry, electron count, SCC convergence and energies. Forces in
`results.tag` are already forces in hartree/bohr.

mio-1-1 © 2017 Marcus Elstner, Karlsruher Institut für Technologie,
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
The dataset README requires publications using these H/C/N/O parameters
to cite [Elstner et al., Phys. Rev. B 58, 7260 (1998)](https://doi.org/10.1103/PhysRevB.58.7260).
See also the [DFTB+ program paper](https://doi.org/10.1063/1.5143190).

### Quantum ESPRESSO

Point `KIDEPOLKU_QE_PSEUDO` to the UPF directory, for example
`/usr/share/espresso/pseudo` from Debian
[quantum-espresso-data 6.7-3](https://deb.debian.org/debian/pool/main/q/quantum-espresso/quantum-espresso-data_6.7-3_all.deb).
Use the required subset of H.pbe-kjpaw.UPF, C.pbe-n-kjpaw_psl.0.1.UPF,
N.pbe-kjpaw.UPF and O.pbe-kjpaw.UPF. The file headers credit the
pseudopotential authors. See `src/kidepolku/espresso.py` and
`study.parameters["pseudopotentials_sha256"]` for hashes.

The [pw.x input](https://www.quantum-espresso.org/Doc/INPUT_PW.html)
is for a small neutral H/C/N/O singlet. Centre all coordinates within
±4.5 bohr per axis before translation. The adapter adds 11 bohr per
axis inside a 22 bohr cubic cell. It uses Martyna–Tuckerman isolation,
Gamma only, PBE/PAW, fixed occupations, 50/400 Ry wavefunction/density
cutoffs and an SCF threshold of 1e-10 Ry. Energy in Ry and forces in
Ry/bohr are halved to convert the energy unit to hartree. This profile
does not cover periodic materials. Assess cell, cutoff and pseudopotential
convergence for the intended system. CP2K's PBE/GTH profile uses a
different representation.

## Numerical checks

Linux runs and source checks on 2026-12-23. One neutral water singlet
in bohr, ordered O (0, 0, 0), H (1.8, 0, 0), H (−0.4, 1.77, 0).
Displace only the first H along x. Compare its reported force against
`−[E(x+h)−E(x−h)] / (2h × 0.0529177210544)` for energies in kJ/mol
and h in bohr. All force columns use kJ/mol/nm.

| Engine and model | Energy (kJ/mol) | h | Force x | Central difference | Absolute difference |
|---|---:|---:|---:|---:|---:|
| Psi4 1.3.2 RHF/STO-3G | −196815.805088 | 0.0001 | 2319.331852 | 2319.332100 | 0.000248 |
| DFTB+ 1bab38f SCC-DFTB | −10704.685003 | 0.0001 | 822.371459 | 822.371597 | 0.000139 |
| Quantum ESPRESSO 6.7MaX PBE/PAW | −57773.427695 | 0.001 | 1099.762839 | 1099.835029 | 0.072189 |

The DFTB+ executable reported a development build. The larger displacement
for pw.x reflects energy output rounded to eight decimals in Ry.
These are sign and unit checks on one component at one geometry.
They do not establish accuracy on new compounds. The Studio example
from PubChem CID 962 uses a different geometry.

At identical nuclei, Psi4 and PySCF RHF differed by 2.04e-10 kJ/mol
(STO-3G) and 2.91e-10 kJ/mol (6-31G). Maximum absolute differences
over all force components were 0.000241 and 0.000054 kJ/mol/nm
respectively, rounded up. Run `python -m pytest -q -rs tests/test_molecular_providers.py`
to see which native checks your installation supports.
