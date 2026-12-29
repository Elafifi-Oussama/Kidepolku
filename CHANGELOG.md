# Changes

## 0.6.0.dev2

- `melt` for fluids: start hotter, cool down, then run the study. A cold and dense liquid then
  does not begin as a grid. LAMMPS only.
- `measure: green-kubo`: the self-diffusion coefficient of a fluid also from its velocities.
  `integral` sets where the integral ends, to repeat a paper that names this time.
  `green-kubo.csv` shows how the value grows with the integral. LAMMPS only.
- The diffusion coefficient of large fluids needs far less memory.
- `prepare --salt`: a salt too thin for one pair of ions is refused with the nearest value that
  works. Before, the study silently had no salt. The study now tells the real concentration.
- `prepare` shows proteins with an open question, such as 1BHL and 4JSV, and no longer stops with
  `KeyError: 'total'`.

## 0.6.0.dev1

Repeat the simulations of a paper, also from another program.

- Fluids with your own numbers (`substance: own`), neon at 30.26 K, the second-order
  Feynman-Hibbs correction (`quantum`), and the self-diffusion coefficient (`measure`).
- The basis set 6-311++G(d,p).
- [`kidepolku api`](docs/API.md): other programs send a study as JSON and get the results.

## 0.6.0.dev0

From a molecule in a database to a simulation, without copying anything. See
[the guide](docs/PREPARATION.md), also [in Arabic](docs/PREPARATION_AR.md).

### New

- **Simulate** stands beside every compound, protein and PDB entry in Studio. One page
  shows what was removed, added, predicted and chosen, lets you change it, asks for the
  surroundings and starts the run.
- `kidepolku prepare` does the same on the command line, for a file, `--pdb`, `--cid`,
  `--alphafold` or `--smiles`.
- Proteins run through `study: simulation` on LAMMPS, OpenMM and GROMACS, with ff14SB:
  several chains, disulfides, insertion codes, no limit on residues. Missing loops,
  metals, ligands and nucleic acids are named and refused or left out.
- Small molecules: salts, open stereo centres, the form at pH 7, hydrates.
- Study words: `model: Na+` and eight more ions, `molecule water: fill`, `padding`.
- `solute.csv` holds the RMSD and the radius of gyration of a protein or a large molecule.
  `start.pdb` holds the starting box with residue names.
- One search field reads names, formulas, SMILES, InChIKeys, PDB and UniProt numbers.
- A rough time for each engine before the run.
- `Study.check` says whether an engine is installed, and results say how long to run.


### Changed

- Studio has one header row: Home, Search, Simulate, Results. Everything else is under
  **More**. The form stands on the first page, and there is one list of results.
- The starting energy is verified up to 100 000 atoms, before 20 000.
- Every run is also checked for a shaken structure, for the masses in the written files, for
  the fixed distances, and for the potential energy of its last frame. A pressure that has
  not settled carries no ± any more.
- The check of Lennard-Jones energies knows how each engine counts the tail. For a protein
  in water it now allows 0.45 instead of 1440 kJ/mol.

### Fixed

- AM1-BCC charges of some zwitterions, such as beta-alanine and GABA, belonged to a molecule
  whose proton had moved. They are refused now.
- GROMACS rounds its energy sum in large boxes. The verification now uses more threads.
- GROMACS refused correct boxes with cutoffs near 0.6 nm, because the mesh of the
  verification was too coarse for them.
- An OpenMM run that was too large to verify was lost after it had finished.
- The header of Studio overlapped in windows of 1600 pixels.

## 0.5.0.dev2

### New

- A general check of native lines. Before each run Kidepolku calculates the starting
  structure with and without them, shows the change of energy and force, and warns if
  the forces do not follow from the energy. See
  [the guide](docs/TOOLS.md#the-general-check-of-native-lines).
- `kidepolku run mine.study --check` and **Test the native lines** in Studio do this
  alone, without a simulation.
- Results warn of files and graphs that are missing, empty or all zero.
- Native GROMACS lines can name the groups of the study, such as `water_O`.
- Studio accepts parameter files such as `Si.tersoff`, `Si.sw` and tables.

## 0.5.0.dev1

Every tool of every engine can be found and used from one place. See
[the guide](docs/TOOLS.md), also [in Arabic](docs/TOOLS_AR.md).

### New

- `kidepolku tools` lists and searches 2878 tools of 13 engines, in English and
  Arabic. The installed engines describe themselves.
- `tool msd: -sel water_O` in a study, or `kidepolku tool msd --on FOLDER`, runs
  any GROMACS analysis on the result of LAMMPS, OpenMM or GROMACS.
- `native LAMMPS`, `native GROMACS` and `native OpenMM` pass lines through to the
  engine. They are marked as not checked, and lines that could start a program or
  leave the run folder are refused.
- `kidepolku tool pw.x -- -i mine.in` starts any engine program and keeps a record.
- `install/more.sh` adds AmberTools, Psi4, NWChem, CP2K, Quantum ESPRESSO and
  DFTB+ on Linux.
- Studio opens on a first page with a form that builds a mixture. New **Tools**
  page. A running study shows its engine, stage and percentage. Results show the
  box in 3D and the graphs of the tools.

### Fixed

- The native files in Studio were shown in almost white text and could hardly be read.
- GROMACS topologies now name the element of each atom. Energies do not change, but
  tools such as `hbond` found no acceptors without it.
- The shipped ethanol example stopped after a normal Linux installation, because
  AmberTools was missing. The message now names the command that adds it.
- Studio refused every study with native lines. The command line accepted them.
- A PLUMED file that loads its own program code was refused only if its name contained
  `plumed`. It is now refused under any name.
- Both automatic test jobs on GitHub failed: on Linux for the same reason, on
  Windows because `tblite` has no package there.

## 0.4.0.dev0

The study text becomes the main way to use all engines. See the
[language guide](docs/KIDEPOLKU_LANGUAGE.md), also
[in Arabic](docs/KIDEPOLKU_LANGUAGE_AR.md), and its
[validation](docs/LANGUAGE_VALIDATION.md). Version 0.3.0rc1 is unchanged.

### New

- `study: simulation` for any mixture of molecules on LAMMPS, OpenMM and
  GROMACS. Molecules come from tables, SMILES, SDF files or named water models.
  Several stages, NVE, NVT and NPT, three thermostats and three barostats.
- The starting energy of every run is compared term by term with an independent
  program. A wrong translation cannot start.
- `energy`, `optimize`, `frequencies` and `infrared` accept RHF, UHF, PBE, BLYP,
  PBE0 and B3LYP with 13 shipped basis sets or your own, for elements up to
  krypton, any charge and any multiplicity, on PySCF, Psi4 and NWChem.
- `kidepolku translate` writes the native files and a ledger that maps each word
  to its native line. The OpenMM script runs without Kidepolku.
- `kidepolku words` explains every word in English or Arabic.
- **Language** page in Studio, and an Arabic interface with **العربية**.
- An engine that cannot express a study is left out of `engine: all` and listed.

### Changed

- `request.study` can be run again from its folder, because the named input files
  are copied beside it.

## 0.3.0rc1

First candidate that covers the whole path from one study file to compared
results. See the [acceptance criteria](docs/MVP_ACCEPTANCE.md) and the
[validation report](docs/MVP_VALIDATION.md).

### New

- `.study` files and `Study` in Python for fluids, molecules, spectra,
  solutions and proteins. `kidepolku new`, `run` and `job`.
- Fluids of argon, krypton, xenon and methane on LAMMPS, OpenMM and GROMACS
  with NVE, NVT and NPT. Radial distribution, trajectory and comparison.
- **Simple fluids** in Studio: review, run, stop, compare and reopen.
- `kidepolku doctor --test` checks an exact energy on each fluid engine.
- Installers for Linux and Windows. `python -m kidepolku`. `studio --open`.

### Fixed

- OpenMM fluids no longer use strong friction, which left a dilute gas 9% off.
- A run that blew up is refused. OpenMM had finished one at 1e32 K.
- One failing engine no longer loses the results of the others.
- xTB 6.8 and DFTB+ 26.1 output, the NWChem basis library, and xTB files
  written on Windows.
- GROMACS accepts a thread count set by a cluster job. `gmx_mpi` works for
  fluids.
- Closing the terminal stops Studio and its running fluid.

### Security

- A shared run folder could run Python code when a protein or complex run was
  continued. OpenMM files are now checked before they are read.
- Study files with network paths are refused. Windows no longer starts engine
  programs from the current folder. Silent connections to Studio are closed.

### Corrected statement

- Earlier text said that GROMACS ran 0.13 K above its target. That was a chance
  result of twelve seeds. 256 new seeds give 84.993 ± 0.015 K for 85 K.

### Compatibility

- Existing Python calls are unchanged. `Study.run()` returns a `StudyRun`. It
  behaves like the earlier tuple of results.
