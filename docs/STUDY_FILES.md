# Study files · [العربية](STUDY_FILES_AR.md)

A study file is a short text file. The same words work on every connected
engine, in Python, and in files saved from Studio.

```bash
kidepolku new fluid argon.study
kidepolku run argon.study --check
kidepolku run argon.study
kidepolku run argon.study --engine GROMACS
kidepolku run argon.study --engine all
kidepolku run argon.study --set temperature="90 K"
```

```text
study: fluid
substance: argon
atoms: 216
density: 1.35 g/cm3
ensemble: NVT
temperature: 85 K
timestep: 2 fs
time: 40 ps
seed: 42
engine: LAMMPS
```

| study | Engines | Needs |
| --- | --- | --- |
| `fluid` | LAMMPS, OpenMM, GROMACS | substance, density, temperature, time |
| `energy` | PySCF, NWChem, Psi4, ORCA, xTB, TBLite, MOPAC, DFTB+, CP2K, Quantum ESPRESSO | molecule or geometry, method |
| `optimize`, `frequencies`, `infrared` | Those supporting the task | molecule or geometry, method |

- Every value carries its unit. A misspelled word stops the study.
- `--check` prints all defaults before any computer time is used.
- Results go to a new numbered folder with `request.study`, `results.json`
  and the original engine files. Nothing is replaced.
- `engine: all` runs each installed engine that accepts the request.
- `--set basis=` removes a word.

In Python, `Study(study="fluid", ...)` takes the same words. `study.run()`
returns one result per engine.

## Slurm

```bash
kidepolku job argon.study --account project_2001234 --setup "source $HOME/kp/bin/activate"
sbatch argon.sbatch
```

The script requests one core. Review the partition and limits first.
It has not been tested on Roihu.

## Agreement check

The fluid example ran for 100 ps with seeds 101–112 on each engine
(LAMMPS 7 Feb 2024, OpenMM 8.6, GROMACS 2023.3). Mean ± standard error over
the twelve runs.

| Engine | Temperature (K) | Pressure (MPa) | Potential energy (kJ/mol) |
| --- | --- | --- | --- |
| LAMMPS | 84.945 ± 0.037 | 10.06 ± 0.26 | −1070.98 ± 0.19 |
| OpenMM | 84.973 ± 0.045 | 10.12 ± 0.57 | −1070.79 ± 0.40 |
| GROMACS | 85.127 ± 0.036 | 10.13 ± 0.23 | −1070.95 ± 0.24 |

Pressure and energy agree within error. The GROMACS temperature is 0.13 K
above target, about 3.5 standard errors. The cause is not resolved.
A single 100 ps run can differ from another by several of its own errors.

## Limits

- `fluid` supports argon in a fixed box, NVE or NVT. No NPT or mixtures.
- For NVT, LAMMPS uses Nose–Hoover, OpenMM uses Langevin middle and GROMACS
  uses v-rescale. Averages can be compared. Trajectories cannot.
- The first 20% is discarded. The error is corrected for correlation, and is
  withheld when the window drifts. This cannot prove equilibration.
- GROMACS needs a thread-MPI build named `gmx`. External MPI builds such as
  `gmx_mpi` are not supported yet.
- Proteins, docking and water boxes still use their own Python calls.
