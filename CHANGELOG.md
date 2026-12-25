# Changes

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
