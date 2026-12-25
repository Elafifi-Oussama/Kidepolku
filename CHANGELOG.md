# Changes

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

### Fixed

- LAMMPS Langevin baths no longer heat molecules with rigid bonds.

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
