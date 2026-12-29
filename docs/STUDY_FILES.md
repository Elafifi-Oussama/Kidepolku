# Study files · [العربية](STUDY_FILES_AR.md)

This page covers simple fluids and the results of every run. For your own
molecules, mixtures, stages and electronic methods read
[the Kidepolku language](KIDEPOLKU_LANGUAGE.md).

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
time: 100 ps
seed: 42
engine: LAMMPS
```

More files are in [examples/studies](../examples/studies).

## Kinds of study

| study | Engines | Needs |
| --- | --- | --- |
| `fluid` | LAMMPS, OpenMM, GROMACS | substance, density, temperature, time |
| `energy` | PySCF, NWChem, Psi4, ORCA, xTB, TBLite, MOPAC, DFTB+, CP2K, Quantum ESPRESSO | molecule or geometry, method |
| `optimize`, `frequencies`, `infrared` | Those supporting the task | molecule or geometry, method |
| `solution` | OpenMM, GROMACS | compound (PubChem number) |
| `protein` | OpenMM | structure (PDB file), then `reviewed: yes` |

- Every value carries its unit. A misspelled word stops the study.
- `--check` prints all defaults before any computer time is used.
- `--set basis=` removes a word.
- A protein study first shows what was changed in the structure. It runs only
  after you set `reviewed: yes`.
- A prepared protein also runs on all three engines with `study: simulation`. See
  [a protein in water](KIDEPOLKU_LANGUAGE.md#a-protein-in-water).

## Words for a fluid

| Word | Default | Meaning |
| --- | --- | --- |
| `substance` | | argon, krypton, xenon, methane or neon. Or `own`, see below |
| `model` | the first one | argon has `Ishiyama-2004` and `Vrabec-2006` |
| `atoms` | 216 | any number that fits twice the cutoff |
| `density` | | sets the box. In NPT it is only the start |
| `ensemble` | NVT | `NVE`, `NVT` or `NPT` |
| `pressure` | | needed for NPT, for example `10 MPa` or `1 bar` |
| `coupling` | 100 fs | thermostat time |
| `equilibrate` | a fifth of `time` | the part left out of the averages |
| `cores` | 1 | threads for one engine |
| `quantum` | none | `Feynman-Hibbs 2` corrects the pair potential, on LAMMPS |
| `measure` | | `diffusion` also gives the self-diffusion coefficient |

All fluids use the truncated and shifted Lennard-Jones potential with a
cutoff of 2.5 σ. The source of the parameters is printed with the result.

To repeat a published fluid, give its own numbers:

```text
substance: own
sigma: 0.417587 nm
epsilon: 1.77921 kJ/mol
mass: 30.07 g/mol
cutoff: 1.5 nm
```

`neon` is different. It uses the first-principles pair table of Hellmann (2021) with
the second-order Feynman–Hibbs correction. The table holds for 30.26 K only.

The diffusion coefficient comes from the slope of the mean square displacement in five
blocks. It has no correction for the size of the box.

## Results

Each run gets a new numbered folder. Nothing is replaced.

| File | Content |
| --- | --- |
| `request.study` | every word, including defaults |
| `results.json` | values, errors, failures and the comparison of engines |
| `<engine>/series.csv` | temperature, pressure and energies every ten steps |
| `<engine>/trajectory.xyz` | about 100 frames, readable by OVITO, ASE and VMD |
| `<engine>/rdf.csv` | radial distribution function |
| `<engine>/provenance.json` | versions, commands and SHA-256 of all files |

The original engine files stay in the same folder. With `engine: all`, one
failed engine is reported and the others still finish. The command then
returns 1.

A value without ± drifted or has too few independent samples. Run longer.

In Python, `Study(study="fluid", ...)` takes the same words. `study.run()`
returns one result per engine, `run.comparison()` compares them.

## Slurm

```bash
kidepolku job argon.study --account project_2001234 --setup "export PATH=$HOME/kidepolku/bin:\$PATH"
sbatch argon.sbatch
```

The script asks for one node and the number of `cores` in the study. Review
the partition and limits first. It has not been tested on Roihu.

## How well the engines agree

Each engine was compared with an independent Monte Carlo program for the same
model, with 16 seeds in four states. All 36 comparisons agree. See the
[validation report](MVP_VALIDATION.md) for numbers, method and limits.

An earlier version of this page reported that GROMACS ran 0.13 K too hot.
That was wrong. It came from only twelve seeds with an underestimated error.
With 256 new seeds GROMACS gives 84.993 ± 0.015 K for a target of 85 K.

## Limits

- One substance at a time. No mixtures, charges or molecules with bonds.
- A start from a grid must melt or spread first. Dilute gases need the
  longest `equilibrate`.
- For NVT, LAMMPS and OpenMM use a Nose–Hoover chain and GROMACS uses
  v-rescale. Averages can be compared. Trajectories cannot.
- The quoted error comes from one run. In short runs it can be up to two
  times too small. For a publication use several seeds.
- One node with threads. No MPI launch, no GPU and no restart of a fluid.
- A `protein` study is a start of at most 2 ps for each stage. A `solution`
  study defaults to 5 ps and may be longer. Such short runs show that a system
  can start. They cannot show equilibrium or stability.
