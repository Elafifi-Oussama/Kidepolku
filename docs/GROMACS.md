# A periodic argon comparison in GROMACS

For a complete single peptide, see [native peptide preparation and short NVT](GROMACS_PEPTIDE.md).
For a neutral organic molecule in explicit TIP3P water, use the separate
[solution workflow](SOLUTION.md). It prepares a shared OpenFF system with
OpenMM and checks GROMACS forces and energies at two snapshots.

The reference case here is one neutral species with an energy-shifted 12–6
Lennard-Jones potential in a fixed periodic cell. NVE conserves the particle
count and volume and aims to conserve total energy. The temperature used to
initialise velocities is **not** maintained by a bath.

The local reference executable is GROMACS 2025.2 (Debian, mixed precision,
thread-MPI). The links below were checked on **2026-12-20 UTC** against the
2025.2 manual and the other engines' documentation. The optional executable
is installed separately. GROMACS is [LGPL 2.1 or later](https://manual.gromacs.org/2025.2/reference-manual/preface.html#gromacs-is-free-software).
Review those terms before distributing the engine or modifications to it.

Run `python examples/compare_engines.py` from the repository root with
`lmp`, `gmx` and the OpenMM extra installed. The [example](../examples/compare_engines.py)
uses the same 216 atoms, 2.2 nm cube, 85 K initial velocities, 1 fs step
and 100 steps across backends. For input inspection without an executable,
call `GROMACS().prepare(simulation, steps=100)` on its argon specification.

## Audit the native files

| Input | Check before running |
| --- | --- |
| [GRO](https://manual.gromacs.org/2025.2/reference-manual/file-formats.html#gro) | Atom order must match the topology. Positions and box lengths are in nm. Velocities are in nm/ps. The writer uses 15 characters per field with 10 coordinate decimals and 11 velocity decimals. Do not split adjacent negative fields on whitespace. |
| [TOP](https://manual.gromacs.org/2025.2/reference-manual/topologies/topology-file-formats.html#topology-file) | Each molecule contains one uncharged atom. Nonbonded function 1 selects LJ. [Combination rule 2](https://manual.gromacs.org/2025.2/reference-manual/functions/nonbonded-interactions.html#the-lennard-jones-interaction) takes σ in nm and ε in kJ/mol. Arithmetic σ and geometric ε mixing reduce to the original values for one species. |
| [MDP](https://manual.gromacs.org/2025.2/user-guide/mdp-options.html) | `dt` is in ps. Use periodic boundaries, `md-vv`, the specified cutoff and `gen-vel = no` with supplied velocities. Disable constraints, temperature and pressure coupling. `Potential-shift` subtracts the potential at the cutoff without changing interior forces. `DispCorr = no` omits energy and pressure tails. |

[`gmx grompp`](https://manual.gromacs.org/2025.2/onlinehelp/gmx-grompp.html)
preprocesses these inputs into a binary TPR. Inspect its diagnostics and the
resolved MDP. Never bypass warnings for this comparison. After editing a
copy of an input, regenerate the TPR and keep the new run separate. A stale
TPR would still contain the original settings.

[`gmx mdrun`](https://manual.gromacs.org/2025.2/onlinehelp/gmx-mdrun.html)
reads the TPR and writes the trajectory `run.trr` and energy file `run.edr`.
The local comparison requests a single CPU thread (`-nt 1 -nb cpu`).
An external MPI build may require different options. [`gmx energy`](https://manual.gromacs.org/2025.2/onlinehelp/gmx-energy.html)
exports the selected series to XVG. Check the term labels and time grid.
The [units](https://manual.gromacs.org/2025.2/reference-manual/definitions.html#md-units)
are ps, K, bar and kJ/mol of simulated cells with no division by atom count.
Here `nstenergy = nstcalcenergy = 1` saves every step. Other settings can
produce EDR statistics over more steps than the exported series. Use the
sampled series and recorded discard and blocking choices for uncertainty.

## Centre-of-mass motion and temperature

`NVE(initial_temperature=85*K, shared_velocities=True)` requests a shared
velocity set with zero total momentum. GROMACS uses `comm-mode = Linear`
with `nstcomm` one greater than the run length. This permits removal of
residual translation at initialisation and schedules no further removal
during the run. The adapter checks the native temperature against the
measured kinetic energy using 3N − 3 degrees of freedom. It retains that
temperature and converts pressure from bar to Pa. The original measurements
remain in `energy.xvg`.

## What should agree?

- Match positions, masses, box, **actual velocities**, cutoff and timestep.
  Equal seeds across different random number generators do not specify
  identical initial states. For a zero-momentum system without constraints,
  use [3N − 3 kinetic degrees of freedom](https://manual.gromacs.org/2025.2/reference-manual/algorithms/molecular-dynamics.html#kinetic-energy-and-temperature).
  Check the initial pair-energy sum, kinetic energy and
  [virial pressure](https://manual.gromacs.org/2025.2/reference-manual/algorithms/molecular-dynamics.html#pressure-and-virial)
  before comparing short-time evolution.
- [GROMACS velocity Verlet](https://manual.gromacs.org/2025.2/reference-manual/algorithms/molecular-dynamics.html#the-velocity-verlet-integrator)
  and [LAMMPS fix nve](https://docs.lammps.org/fix_nve.html) use full-step
  velocities. OpenMM's [stock Verlet](https://docs.openmm.org/latest/userguide/theory/04_integrators.html)
  uses leapfrog. A [custom velocity Verlet step](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.CustomIntegrator.html)
  avoids a half-step mismatch. Match [LAMMPS shift and tail settings](https://docs.lammps.org/pair_modify.html)
  to the GROMACS choice. The force can still jump at the cutoff.
- Neutral argon tests neither long-range electrostatics nor molecular
  constraints. The solvated protein's PME, rigid water, constrained hydrogen
  bonds, Langevin thermostat and Monte Carlo volume moves are outside this
  equivalence claim. Precision, summation order, neighbour lists and residual
  centre-of-mass motion can change the numerical trajectory. Check energy
  drift and statistical estimates over suitable sampling windows before
  interpreting longer runs.

### Frozen restart precision budget

Only the 216-site mixed-precision Ar control is checked. All steps 0–40 must occur
once in increasing order, including 20 at the seam. XVG times use the existing
six-decimal check (absolute tolerance 5.1e-7 ps).
Compare each instantaneous value, before averaging. Allow 0.001 kJ/mol in each
energy, 0.0001 K and 100 Pa. These absolute roundoff allowances are several
single-precision spacings at the observed scales, with extra room for the virial.
The independent TRR test allows 1e-6 nm, 1e-6 nm/ps and 0.001 kJ/mol/nm per
component and 1e-7 ps in time. No long-run or cross-platform identity is implied.

### Fresh initial states and saved states

A fresh GRO supplies full-step velocities. Start velocity Verlet with
`continuation = no` so nonzero starting forces do not introduce a half-step
shift. The checkpoint route still resumes via `mdrun -cpi run.cpt -append`
on the saved TPR. It never regenerates the initial state. The XVG time grid
requires at least 0.000001 ps per step in both preflight and preparation.

The 216-site symmetric grid alone did not expose a discrepancy. On the
0.361 nm periodic pair (100 K, 0.5 fs, seed 1709) GROMACS 2025.2 mixed
precision gave 99.891945 K at step zero with the old continuation setting
and 100.000000 K on a fresh start. The regression checks each initial TRR
velocity component against the GRO, separately from the restart test.

For the corresponding OpenMM monatomic NVE case, `run.read_trajectory()`
checks the PDB, writer map and DCD hashes in the run inventory. This method
does not interpret GROMACS TRR as DCD. See [the writer checks](OPENMM_HANDOFF.md).
