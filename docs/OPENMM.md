# A small protein in explicit water

This protocol tests whether a reviewed protein can be prepared, minimised
and advanced through NVT and NPT. Treat the short trajectory as an integration
test. It cannot establish equilibrium, folding stability or a correct
protonation state. All linked primary sources were checked on **2026-12-20 UTC**.

## Review the structure first

1. Preserve the downloaded bytes and their SHA-256. Check the biological
   assembly, chain, alternate positions, termini, waters and bound molecules.
   A missing-residue annotation can be absent even when the structure has gaps.
2. Follow the [PDBFixer Python API order](https://raw.githubusercontent.com/openmm/pdbfixer/master/Manual.html).
   `findMissingResidues()` compares against SEQRES. Without adequate sequence
   records, this cannot prove completeness. Review nonstandard residues and
   missing heavy atoms separately. Stop for unresolved sequence gaps before
   `addMissingAtoms()`, which can also build entire residues. Treat rebuilt
   atoms as modelled coordinates.
3. [Modeller.addHydrogens](https://docs.openmm.org/latest/userguide/application/03_model_building_editing.html#adding-hydrogens)
   uses common protonation states at the specified pH, considers disulfides
   and can choose a neutral histidine tautomer from local hydrogen bonding.
   This heuristic does not determine site-specific pKa values. Inspect the
   resulting variants before interpreting any electrostatic observable.

## Keep the protein, solvent and ions together

The supported [Amber14 pairing](https://docs.openmm.org/latest/userguide/application/02_running_sims.html#amber14)
uses two files from the installed OpenMM package.

| File | Role |
| --- | --- |
| [`amber14/protein.ff14SB.xml`](https://raw.githubusercontent.com/openmm/openmm/master/wrappers/python/openmm/app/data/amber14/protein.ff14SB.xml) | ff14SB protein terms from Maier et al. (2015) |
| [`amber14/tip3p.xml`](https://raw.githubusercontent.com/openmm/openmm/master/wrappers/python/openmm/app/data/amber14/tip3p.xml) | Three-site TIP3P water and water-specific ion parameters, including sodium and chloride |

The standalone `tip3p.xml` lacks the corresponding ion templates. Changing
water coordinates alone leaves the wrong interaction model. Verify the XML
files used locally because upstream files can change.
[Modeller.addSolvent](https://docs.openmm.org/latest/userguide/application/03_model_building_editing.html#adding-solvent)
can add counterions to neutralise the solute. Its bulk ionic-strength setting
excludes these counterions. Check the actual ion counts and net charge, since
a small box only accommodates integer numbers of ions.

## Read the dynamics correctly

- [PME](https://docs.openmm.org/latest/userguide/application/02_running_sims.html#nonbonded-interactions)
  treats periodic electrostatics with direct and reciprocal terms. Its direct
  cutoff does not truncate all electrostatics. [HBonds](https://docs.openmm.org/latest/userguide/application/02_running_sims.html#constraints)
  constrains lengths of bonds involving hydrogen. Water is rigid by default.
- [Local minimisation](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LocalEnergyMinimizer.html)
  uses L-BFGS. An iteration cap can stop the search before convergence.
  [LangevinMiddleIntegrator](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LangevinMiddleIntegrator.html)
  controls temperature and reports half-step velocities. Keep NVT samples
  separate from NPT measurements.
- The [isotropic Monte Carlo barostat](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.MonteCarloBarostat.html)
  attempts volume moves at a specified step interval. It needs a thermostat
  at the same target temperature. The target pressure is an input.
  [Instantaneous pressure](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html#montecarlobarostat)
  fluctuates strongly and its short average may be far from that target.
  Calculate density from the system mass and each sampled box volume.
- [OpenMM XML](https://docs.openmm.org/latest/userguide/theory/05_other_features.html#xmlserializer)
  can represent the system, integrator and state. Keep the originals and
  record any edited model as a separate experiment.

## Platforms and licensing

OpenMM lists [Reference, CPU, CUDA, HIP and OpenCL](https://docs.openmm.org/latest/userguide/library/01_introduction.html#platforms).
Hardware and installed plugins determine availability. The Reference platform
prioritises clarity over speed. Record the platform and thread count.
[Reproducibility varies by platform and algorithm](https://docs.openmm.org/latest/userguide/library/04_platform_specifics.html#determinism).
A fixed seed does not guarantee bitwise-identical trajectories.

The [OpenMM licence guide](https://docs.openmm.org/latest/userguide/library/01_introduction.html#license)
identifies the APIs, application layer, CPU and Reference implementations as
MIT, and CUDA, HIP and OpenCL implementations as LGPL. [PDBFixer](https://raw.githubusercontent.com/openmm/pdbfixer/master/LICENSE)
uses MIT terms. Preserve required notices when redistributing software.
Check the rights for input structures, parameter files and plugins separately.

## Reproduce the local check

Install with `python -m pip install '.[openmm]'`. Inspect the structure with
`python -c 'from kidepolku.bio import Protein; print(Protein.from_rcsb("1UBQ").inspect())'`.
Review its deposited coordinates and the assumptions below before running
`OPENMM_CPU_THREADS=1 python examples/protein_in_water.py` from the checkout.
The script uses the cached structure. To include a separate real 25 + 50 step
test in pytest, set `KIDEPOLKU_TEST_1UBQ=1` with that cache available.

For other eligible PDB chains, follow [the prepared protein workflow](OPENMM_TOOLS.md).
The original `ProteinSimulation` control accepts only 1UBQ chain A with full sequence coverage, no
alternate positions and no heterogens other than waters. The protocol keeps
the low-occupancy A73–76 sites in one conformation, removes deposited waters,
tests for missing residues and fills missing heavy atoms if necessary. PDBFixer
and Modeller record changes including selected protonation variants at pH 7.
A cubic TIP3P box uses 1 nm padding, neutralisation and 0.15 mol/L added NaCl.
The caller explicitly acknowledges these choices with `reviewed=True`.

The example caps minimisation at 100 iterations, uses a 1 nm direct cutoff,
2 fs steps and Langevin middle dynamics at 300 K with 1/ps friction. After
100 fixed-volume steps it enables volume trials at 1 bar every 25 steps for
350 NPT steps. Each fifth NPT step saves a DCD frame (Å) and a CSV row.
The DCD uses absolute steps. The CSV counts from the NPT transition.
Temperature uses twice the kinetic energy divided by R and the unconstrained
degrees of freedom after removing centre-of-mass motion. The pressure is the
barostat's instantaneous molecular virial estimate. A dalton per cubic
nanometre corresponds to 1/0.602214076 kg/m³ in the engine's unit convention.
Energy is kJ per mole of whole simulation boxes.

Estimates omit the first fifth of samples (rounded down), then use the
standard deviation of ten-sample block means divided by the square root
of the block count. Drop any incomplete final block when five or more
blocks are available. Shorter or invariant series have no resolved SE.
A block spans only 0.1 ps here. Correlated observations and early relaxation
can dominate these illustrative errors.

The run directory retains the input, solvated PDB, XML systems, integrator,
minimised state, state at the NVT transition, final state and provenance with
file hashes. Inspect or edit copies of the native files for an independent
OpenMM run. Changes invalidate the recorded hashes. Run preparation in an
isolated process if other threads use Python's global random generator.

### Reading the minimization report

The protein profile retains the 100-iteration cap per pass and 10 kJ/mol/nm tolerance.
The report next to the minimized state hash uses the RMS of **3N Cartesian components**,
including every particle. The [OpenMM reference implementation](https://github.com/openmm/openmm/blob/b399af4725573963b46d6c1083fdcf7a37615857/platforms/reference/src/SimTKReference/ReferenceMinimize.cpp)
scales the optimizer tolerance internally. Its Python API does not expose a native
return code. An unconstrained stop is classified by the measured residual and
the observed cap. The reporter records iteration counts for successive passes.
With constraints the objective includes penalty forces and a pass may restart.
The last reported objective RMS can be absent or differ from the physical force
RMS on the final coordinates. Neither constrained status certifies convergence.
