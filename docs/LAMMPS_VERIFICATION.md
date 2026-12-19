# Milestone 2A verification

These are observed numerical checks on Linux x86-64 using Python 3.12.14, Kidepolku 0.2.0 and LAMMPS (22 Jul 2025 - Update 4). The engine ran locally with one MPI rank and one OpenMP thread. No scheduler was involved. Exact trajectories can vary with platform, build and parallelism.

## Reproduction

The following commands were run from the project root with the development environment activated and the isolated engine on PATH. Use new directory names if the original directories already contain data.

```bash
export OMP_NUM_THREADS=1
python examples/lennard_jones_lammps.py --dry-run --output kidepolku-lammps-dry
python examples/lennard_jones_lammps.py --vectors --output kidepolku-lammps-nvt
python examples/lennard_jones_lammps.py --ensemble NVE --steps 5000 --output kidepolku-lammps-nve
python -m pytest -q -s tests/test_lammps_run.py -k real_pair
```

The runner resolved `lmp` and invoked `lmp -in in.lammps -log log.lammps` from each execution directory with combined console output saved in `screen.txt`. The two-step NVT reference under `tests/fixtures/lammps/` is a separate two-site run with initial separation 4 angstroms. The log fixture retains the version, units, normalization, thermo table and completion line. The dump fixture is the actual custom dump. Run the same engine command in a fresh directory with copies of the two input fixtures to regenerate the data. Execution timings will vary.

## Two-particle check

Use ε = 0.996 kJ/mol, σ = 0.3405 nm and cutoff 2.5σ. Place atom 2 on the positive x axis relative to atom 1. Compare potential energy and the x force on atom 2 at step zero before the first integration step. Positive force is repulsive. For x = r/σ below the cutoff the independent reference is

- U = 4ε(x⁻¹² − x⁻⁶)
- F = 24ε(2x⁻¹² − x⁻⁶)/r

For the unshifted model both values are defined as zero at and above the cutoff. The interior limit of U at the cutoff is −0.0162516235715 kJ/mol. With shifting enabled subtract this limit from all interior energies. The force is unchanged inside. A separate finite-difference test checks the sign and magnitude away from the discontinuity.

| r/σ | Analytic U | Kidepolku U | LAMMPS U | Analytic F | Kidepolku F | LAMMPS F |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | −6.10e−16 | 70.20264317 | 70.20264317 | 70.20264317 |
| 2^(1/6) | −0.996 | −0.996 | −0.996 | 0 | ≈0 | −2.49e−13 |
| 2 | −0.06127734375 | −0.06127734375 | −0.06127734375 | −0.53131883 | −0.53131883 | −0.53131883 |
| 2.5 | 0 | 0 | 0 | 0 | 0 | 0 |

U is in kJ/mol and F in kJ/(mol nm). The eight real-engine comparisons cover both shift settings with an absolute tolerance of 1e−10 in these units. The four shifted energies measured by LAMMPS were 0.0162516235715, −0.979748376429, −0.0450257201785 and 0 kJ/mol, respectively.

## NVT benchmark

The 216 sites have a molar mass of 39.948 g/mol. They start on a 6 × 6 × 6 grid in a 2.2 nm cubic box. Both examples use shifted energy, no tail corrections, seed 42, 2 fs steps and velocities initialized at 85 K. Only NVT uses a 200 fs thermostat damping time. Thermo data are sampled every 10 steps and frames every 500 steps, including step zero. Energies refer to one mole of replicas of the whole simulation cell.

20,000 steps span 40 ps and produced 2,001 thermo rows and 41 frames with positions, velocities and forces. The analysis excluded steps through 4,000. The remaining 1,600 samples span 16 blocks of 100 samples each.

| Observable | Mean | Estimated block SE |
| --- | ---: | ---: |
| Temperature (K) | 84.80190017 | 0.25513686 |
| Pressure (Pa) | 7288068.96 | 1060872.38 |
| Potential energy (kJ/mol) | −1068.88508926 | 0.93718114 |
| Kinetic energy (kJ/mol) | 227.38929818 | 0.68412843 |
| Total energy (kJ/mol) | −841.49579108 | 1.17266356 |

Reblocking the same observations into 32 blocks of 1 ps, 16 of 2 ps and 8 of 4 ps gave pressure SEs of 1.287, 1.061 and 1.375 MPa. This variation is a reason to run longer and check independent replicas. The initial lattice, short observation window and chosen cutoff preclude any claim of a validated equilibrium pressure for liquid argon.

## NVE energy check

The separate 5,000-step run started from the same initial grid, without a thermostat. It covered 10 ps, 501 thermo rows and 11 frames. The energy comparison uses all sampled steps including initialization. The ordinary least-squares slope is descriptive and uses time in ps.

```text
E(0) = -806.508666118 kJ/mol, E(final) = -806.511124858 kJ/mol
Final minus initial = -0.00245873947586 kJ/mol, max sampled |E(t)-E(0)| = 0.0123428611881 kJ/mol
Signed change / |E(0)| = -3.0486213e-06
```

The fitted slope was −0.00051573 kJ/(mol ps). An endpoint difference and a slope answer different questions. Neither establishes long-term conservation. No observations between the sampled steps were used to bound excursions. Only four complete blocks remained for post-discard averages, so the example warned, retained raw output and withheld the standard error and linked study export.

To check block sensitivity and slope with the saved logs, run the following Python from the project root.

```python
from statistics import linear_regression

from kidepolku import parse_thermo
from kidepolku.lammps.analysis import summarize

rows = parse_thermo("kidepolku-lammps-nvt/log.lammps")
for size in (50, 100, 200):
    sample, results = summarize(
        rows, thermo_every=10, equilibration_fraction=0.2, block_size=size
    )
    print(sample.complete_blocks, results[1].uncertainty)

rows = parse_thermo("kidepolku-lammps-nve/log.lammps")
print(
    linear_regression(
        [r.step * 0.002 for r in rows], [r.total_energy.value for r in rows]
    ).slope
)
```
