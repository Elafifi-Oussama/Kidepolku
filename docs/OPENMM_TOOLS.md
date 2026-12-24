# OpenMM tools in Kidepolku

Choose a system first. Each row has its own checked model and inputs.
OpenMM is an optional dependency. A capability in its native API does
not automatically imply a tested Kidepolku workflow.

| System | Entry point | Tested boundary |
| --- | --- | --- |
| [Argon](OPENMM_HANDOFF.md) | `Simulation.run(backend=OpenMM(), ...)` | Shifted Lennard-Jones NVE, matched initial velocities, fixed box and mapped trajectory |
| [Classical small molecules](NAMED_STUDIES.md) | `Substance(...).single_point(...)` | Energy and forces at the supplied geometry under the selected model |
| [A solute in water](SOLUTION.md) | `compound.dissolve(...)` followed by `solution.simulate(...)` | One solute, optional salt, NVT or isotropic NPT with the documented charge providers |
| [Ubiquitin control](OPENMM.md) | `ProteinSimulation(...)` | Reviewed 1UBQ chain A with its fixed preparation choices |
| [Prepared protein](PROTEIN_PREPARATION.md) | `protein.in_water(...)` followed by `box.run(...)` | One isolated standard chain, explicit solvent, optional Cα restraints during warmup, short NPT diagnostics |
| [Docked complex](COMPLEX_MD.md) | `result.dynamics(pose=...)` | Specific BRD4–JQ1 model with its own charge review and continuation protocol |

## Run one prepared chain

Use Python 3.12 and the optional OpenMM and PDBFixer dependencies. From a
checkout, try the [interactive script](../examples/prepared_protein_in_water.py).

```bash
python -m pip install '.[openmm]'
python examples/prepared_protein_in_water.py
```

Read each review. Enter `yes` only to accept its choices. The script uses
[3MXF](https://doi.org/10.2210/pdb3MXF/pdb) chain A, alternate A, pH 7,
preparation seed 42, then 25 NVT and 50 NPT steps. It excludes JQ1 and
all other heterogens. The deposited crystal environment is lost. For
your own PDB, start with `ProteinPreparation.open("chain.pdb")` and
check the [input limits](PROTEIN_PREPARATION.md#checked-scope), missing
atoms, excluded species and termini. Avoid a chain that requires its
partner, ligand or metal for the question under study.

In Studio install `.[rdkit,openmm]` and start `kidepolku studio --offline`.
Choose **Proteins → Prepare a protein**. After preparation, select
**Simulate in water**, adjust settings, then **Review water box**.
Check the protein charge, water and ion counts, box dimensions and
protocol. Confirm before **Run OpenMM**. Changing an input clears the
approval. The local session retains up to four models and two pending
boxes. Each approval runs once. Keep the results directory.

In Python, after preparing `protein`, use the same object for packing,
inspection and approval. For the longer recorded example use

```python
from kidepolku import OpenMM, kJ_per_mol, nm

box = protein.in_water(
    seed=84,
    nvt_steps=500,
    npt_steps=500,
    ca_restraint=500 * kJ_per_mol / nm**2,
)
print(box.review)
```

After inspection, run in a new or empty directory.

```python
run = box.run(backend=OpenMM(directory="chain-water"), reviewed=True)
print(run.temperature, run.pressure, run.density)
print(run.measurements["metrics"]["ca_rmsd"]["values"][-1])
print(run.directory)
```

## What the controls mean

- The prepared PDB is the solute coordinate source. Read back the atom
  identities, order, bonds and Amber templates. Check their fingerprints
  before packing. Verify the cell, charge and solute positions before
  approval. Recheck the protocol, system XML, positions, PDB and OpenMM
  build at execution. Hashes detect changes relative to a trusted record.
- [OpenMM Modeller](https://docs.openmm.org/latest/api-python/generated/openmm.app.modeller.Modeller.html)
  packs TIP3P water with cubic padding 1–1.5 nm (default 1). The side
  must be 2.1–7 nm and the system at most 35,000 atoms. Padding uses
  the OpenMM bounding sphere convention. Neutralising counterions are
  additional to the 0–0.5 mol/L NaCl target (default 0.15). Inspect
  integer ion counts. A finite cell need not realise the target exactly.
- Amber ff14SB, rigid water, constrained bonds to hydrogen, PME with
  1 nm real-space cutoff and 0.0005 tolerance, centre-of-mass motion
  removal and the CPU platform are fixed. Minimisation uses up to 100
  iterations per pass. Check the recorded stopping status.
- [Langevin middle](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LangevinMiddleIntegrator.html)
  uses 1/ps friction, 275–325 K (default 300), a 1 or 2 fs step
  (default 2) and 1–1,000 NVT steps. An optional Cα restraint applies
  during minimisation and NVT. Its energy per site is `k d²/2` where
  `d` is the periodic distance to that site's prepared position. Omit
  it for free motion or give a positive strength up to 1,000 kJ/mol/nm².
  The final NVT restraint energy is recorded. The spring coefficient
  becomes zero in both the System and Context before NPT.
- Run 25–1,000 NPT steps in multiples of five. The isotropic
  [Monte Carlo barostat](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.MonteCarloBarostat.html)
  attempts volume moves every 25 steps at 0.1–10 bar (default 1).
  Dynamics seed `s` in 1–2,147,483,645 is used for packing and initial
  velocities. Langevin and barostat seeds are `s+1` and `s+2`. Exact
  numerical replay across devices or OpenMM builds is not guaranteed.

## Reading the evidence

Every fifth NPT step saves temperature, instantaneous pressure from
OpenMM's molecular virial estimator, potential, kinetic and total
energy, density, volume and Cα RMSD. Density uses total system mass
and the instantaneous cell. RMSD uses whole protein coordinates and
a uniform Kabsch fit to the minimised Cα positions. The reference
precedes warmup and stays outside the statistical sample.

**Export NPT CSV** and **Run JSON** include the absolute step and
time since the beginning of NVT. In the native run folder, `npt.csv`
counts steps from the start of NPT, `npt.dcd` holds periodically imaged
coordinates and `measurements.json` holds the eight traces and diagnostics.
Retain `protein.pdb`, `solvated.pdb`, `preparation.json`, `system.xml`,
the stage System and State XML files and `provenance.json` with hashes.
The full-precision initial positions are in `initial.xml`. PDB coordinates
are rounded. This DCD has no trusted generic import sidecar.

There is no automatic discard. The correlation screen withholds SEM below
100 samples, for unresolved variance or correlations, for fewer than 20
effective samples in the whole window or either half, and for a half-mean
difference above twice the combined corrected SEM. A difference from a
target larger than two available corrected SEMs adds a separate warning.
A reported SEM is conditional on stationarity. These short tests cannot
establish equilibrium, protein stability or binding strength.

## Local checks

With OpenMM on CPU, pH 7, preparation seed 42, seed 84, 300 K, 1 bar,
2 fs and 0.15 mol/L added salt, two short runs produced ten NPT frames
each. The BRD4 run used the spring above. Ubiquitin had no restraints.

| Chain | Protein atoms | Waters | Na⁺ / Cl⁻ | Total atoms | Mean T (K) | Mean pressure (bar) | Final Cα RMSD (nm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1UBQ A | 1,231 | 5,304 | 14 / 14 | 17,171 | 219.60 | −1,362.38 | 0.02913 |
| 3MXF A | 2,121 | 7,340 | 20 / 21 | 24,182 | 222.29 | −1,808.39 | 0.02698 |

The 25 + 50 step runs are far from their targets. SEM was withheld.
Reading the DCD independently with MDTraj gave maximum absolute RMSD
differences of 0.00000998 and 0.00001261 nm respectively (tolerance
0.0001 nm). Recomputing density from the system mass and DCD box gave
errors below 0.00012 kg/m³ (tolerance 0.001). Recomputing the BRD4
spring energy from periodic displacements gave 6.063683 kJ/mol and
agreed within 3 × 10⁻¹⁵ kJ/mol.

### Studio recording

The separate 3MXF recording starts afresh with 500 NVT + 500 NPT steps
on OpenMM 8.6.1 CPU, one thread. Sampling covers steps 505–1,000
(1.01–2.00 ps). The final NVT restraint energy was 110.81562 kJ/mol.
The NPT spring coefficient was zero. One or more minimisation passes
reached the iteration limit. The original calculation took 474 s on a
shared CPU. Regenerating this startup with checkpoint output took 282 s
and reproduced the saved measurements exactly. Both timings exclude
preparation and depend on machine load.

| NPT measurement | First 50 | Last 50 | Mean |
| --- | ---: | ---: | ---: |
| Temperature (K) | 285.43 | 290.76 | 288.09 |
| Pressure (bar) | −378.20 | −348.52 | −363.36 |
| Density (kg/m³) | 966.64 | 982.97 | 974.81 |
| Cα RMSD (nm) | 0.06125 | 0.06214 | 0.06170 |

The final Cα RMSD was 0.06127 nm. Independent MDTraj RMSD differed
by at most 0.00000720 nm and density by at most 0.000152 kg/m³.
Temperature, density, volume and all three energies triggered the
half-window drift screen. Even for pressure and RMSD, too few effective
samples remained. All eight SEMs were withheld. The 1 bar target is
a control setting, not a pressure observation.

[Regression tests](../tests/test_protein_water.py) cover a four-residue
fragment, an analytic periodic spring crossing, release, approval checks,
an analytic RMSD after a warmup gap and the recorded hashes.

## Continue a saved run

Prepared-chain startup and continuation runs write a native
[OpenMM Context checkpoint](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.Context.html#openmm.openmm.Context.createCheckpoint)
at the **end of each completed NPT block**. No intermediate recovery
point is written during a running block. If the process stops, start
again from the last completed folder. The earlier XML-only format, the
fixed `ProteinSimulation` control and downloaded measurements are
insufficient. There is no automatic conversion from a State XML or a
trajectory to a restart.

Use only **trusted, locally generated** folders. Checkpoint and XML
deserialisation invoke native software. A manifest hash detects changes
relative to that manifest and cannot authenticate who produced it.
Stay on the same hardware, OS, CPU platform and OpenMM build. Kidepolku
compares the recorded build, architecture, endianness and CPU settings.
These checks cannot establish exact hardware compatibility on their own.
The controller uses one thread and deterministic forces.

From the checkout run the [interactive continuation](../examples/resume_protein.py)
on the complete folder from `box.run`, replacing `chain-water` with your
actual path. Read the review and enter `yes` only after accepting it.

```bash
python examples/resume_protein.py chain-water --steps 500 --output chain-next
```

Or reopen the run even after restarting Python.

```python
from kidepolku import ProteinRun

prior = ProteinRun.open("chain-water")
print(prior.review_extension(steps=500))
```

Inspect the target temperature and pressure, time, checkpoint identity
and step range. Then use a new or empty folder outside the source.

```python
block = prior.extend_npt(steps=500, reviewed=True, directory="chain-next")
print(block.temperature, block.pressure)
joined = prior.npt_window(block)
print(joined["frames"], joined["metrics"]["ca_rmsd"]["warnings"])
```

- Extensions allow 25–5,000 steps in multiples of 25. End the previous
  NPT stage on a full 25-step pressure-control interval too. For example,
  30 startup NPT steps give valid measurements but cannot be continued
  here. Keep the five-step sampling stride. Budget for disk space before
  approval. A 5,000-step continuation of 24,182 atoms writes about
  290 MB of DCD coordinates alone.
- The system, integrator, topology, targets, step size, random seeds,
  unrestrained NPT settings and minimised RMSD reference are fixed.
  The parent record, checkpoint and final state are hashed in the child.
  The native checkpoint restores the internal state OpenMM saved.
  The code never regenerates velocities, applies a new seed, repeats
  minimisation or switches to a portable-state fallback. A load failure
  stops the extension.
- Before stepping, compare positions, velocities, box vectors, external
  parameters, time and step against the parent final XML. The child
  stores the restored state as `resume.xml`, alongside its own `final.xml`,
  `restart.chk`, NPT system, integrator, reference and output files.
  Its minimisation report describes the original startup. Its
  `nvt_steps` is zero. `preparation` retains the initial box and protocol.
- The first saved sample is five steps after the parent endpoint. The
  native `npt.csv` restarts its local NPT counter for each block. DCD
  headers, `run.thermo`, JSON and Studio exports use the continuous clock.
  `npt_window` checks direct ancestry, timing, shared inputs and hashes
  before recomputing the eight diagnostics across the selected series.
  `discard` counts observations from its beginning, default zero. Never
  count consecutive blocks as independent replicas.

### Split-run control

A four-residue test from 3MXF residues 42–45 used pH 7, preparation
seed 42, dynamics seed 84, zero added salt, 500 kJ/mol/nm² Cα warmup
springs, 2 fs, five NVT steps and 50 NPT steps. A second calculation
stopped at 25 NPT steps and continued for another 25 in a fresh Python
process on the same OpenMM 8.6.1 CPU installation.

At step 30 the maximum differences in positions, velocities and cell
vectors were all zero. All eight traces agreed exactly through this
point. After 25 further steps, the largest Cartesian component differences
were 1.16 × 10⁻⁷ nm in positions and 6.88 × 10⁻⁶ nm/ps in velocities.
The final cells agreed exactly. Across the ten samples, the largest
differences were 1.10 × 10⁻⁵ K, 0.321 bar, 0.00226 kJ/mol or less for
each energy and 1.24 × 10⁻¹⁰ nm or less for Cα RMSD. Density and volume
agreed exactly. These are observations on this control. A checkpoint
does not guarantee identical future trajectories. The
[short regression](../tests/test_protein_water.py) checks this fixture,
state identity, chained resumes and rejection of changed files,
unsupported runtimes and nonconsecutive windows.

### Recorded 3MXF continuation

For the isolated BRD4 chain above (127 residues, 24,182 solvated atoms,
no JQ1), we reopened the new startup folder and added 500 NPT steps,
then reopened that block and added 1,000 more. Both used the original
300 K and 1 bar targets and 2 fs timestep. The two extensions took
195 s and 481 s on the shared CPU. The 5 ps clock includes 1 ps of
restrained NVT warmup. The table shows only unrestrained NPT samples.
Temperature, pressure and density are means. The last column compares
the last frame of each segment to the same minimised Cα reference.

| Segment | Time (ps) | Samples | T (K) | P (bar) | Density (kg/m³) | Final Cα RMSD (nm) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Startup | 1.01–2.00 | 100 | 288.09 | −363.36 | 974.81 | 0.06127 |
| Block 1 | 2.01–3.00 | 100 | 295.37 | −336.28 | 991.06 | 0.05396 |
| Block 2 | 3.01–5.00 | 200 | 297.45 | −243.55 | 1000.52 | 0.06411 |
| All NPT samples | 1.01–5.00 | 400 | 294.59 | −296.68 | 991.73 | 0.06411 |

At steps 1,000 and 1,500, each restored XML matched the previous final
XML byte for byte. Positions, velocities and box vectors agreed exactly.
The three DCD headers gave first steps 505, 1,005 and 1,505 with stride
five. MDTraj read all 400 frames. Its largest absolute Cα RMSD difference
was 0.000007714 nm (acceptance limit 0.0001 nm).

Calling `startup.npt_window(block1, block2)` retained every observation.
The combined half means for pressure were −349.82 and −243.55 bar.
The drift screen flagged temperature, pressure, density, volume, kinetic
and total energy. Potential energy and Cα RMSD had too few effective
samples. All eight corrected standard errors were withheld. The run
demonstrates restart continuity. Extending the clock to 5 ps cannot
establish equilibrium, structural stability or convergence to 1 bar.
