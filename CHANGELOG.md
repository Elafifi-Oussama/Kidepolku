# Changes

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
