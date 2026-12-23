# A confirmed small molecule in water

Use this route to test a periodic setup and inspect initial dynamics.
It places one neutral molecule in water at a prescribed molarity and
target mass density. It cannot determine whether that concentration
is soluble, whether a solution has equilibrated or what its density
would be at a specified pressure.

## Try caffeine

Use Python 3.12 and the pinned [OpenFF environment](CANDIDATE_VERIFICATION.md).
The first command below installs the optional profile from a checkout.
The second sends the name to PubChem on a cache miss. Confirm
[CID 2519](https://pubchem.ncbi.nlm.nih.gov/compound/2519), protonation,
stereochemistry and charge before the third command.

```bash
python -m pip install '.[openff]'
python examples/solute_in_water.py caffeine
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519
```

The last command uses only the cached record and local CPU. Use a fresh
`--output` folder for each run. The default example requests 5 ps.
To include the optional [xTB executable](XTB.md) in the workflow, run

```bash
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519 --optimize --duration-ps 20
```

## In Python

```python
from kidepolku import Ligand, OpenMM, K, fs, g_per_cm3, mol_per_liter, ps

compound = Ligand.from_pubchem("caffeine")
print(compound.cid, compound.formula, compound.charge, compound.smiles)

solution = compound.dissolve(
    confirm_cid=2519,
    solvent="water",
    charges="Gasteiger",
    concentration=0.1 * mol_per_liter,
    density=1 * g_per_cm3,
    seed=42,
)
run = solution.simulate(
    temperature=300 * K,
    duration=5 * ps,
    sample_every=50 * fs,
    backend=OpenMM(),
)
print(run.water_count, run.atom_count, run.concentration, run.density)
print(run.directory, run.minimization.status)
print(run.diagnose("temperature"))
```

`solution.run(...)` accepts the same arguments. Select `OpenMM()`
explicitly. Other engines fail before packing. For the optimised path,
add `geometry=relaxed` to the same `dissolve` call after running

```python
from kidepolku import XTB

study = compound.quantum(
    confirm_cid=2519, charge=0, multiplicity=1, seed=42, method="GFN2-xTB"
)
relaxed = study.optimize(backend=XTB())
```

Keep the optimiser directory. The request checks the PubChem record digest,
final study fingerprint, convergence record and exported XYZ hash. It uses
the full-precision in-memory geometry. Charges and energies from the isolated
quantum calculation are not reused in the classical simulation.

## Model and boundaries

- The [PubChem preparation checks](XTB.md) apply. The model accepts one
  carbon-containing graph of up to 64 sites with H, C, N, O and F, no
  formal charges on any atom and explicit hydrogens after RDKit preparation.
  The endpoints are checked for connectivity and specified stereochemistry.
  Other molecules can fail embedding, size, charge or parameter checks.
  The examples below bound the evidence.
- The [Open Force Field Initiative](https://github.com/openforcefield/openff-forcefields)
  distributes Sage under CC BY 4.0. The file
  `openff_unconstrained-2.2.1.offxml` is checked against SHA-256
  `124f46daf213453d33d773497c35b34f29e752a42b658223355072663ba05a47`.
  It supplies the solute valence and Lennard-Jones terms and the rigid
  TIP3P parameters. RDKit calculates Gasteiger charges for all explicit
  solute sites in 12 iterations. The sum must agree with zero within
  1e-10 e without renormalisation. This explicit override **changes the
  Sage charge model**. It is an exploratory combination without a
  quantitative accuracy claim. There is no fallback to another method.
- For concentration c in mol/L, the cubic volume in nm³ is
  `V = 1 / (0.602214076 c)` using the exact Avogadro constant.
  For target solution density ρ in g/cm³, choose
  `round((1000 ρ / c − M_solute) / M_water)` waters using the assigned
  molar masses in g/mol. The realised mass density can differ by up to
  half a water mass divided by the volume. It is fixed during NVT.
  The small-box profile covers 0.05–0.2 mol/L and 0.95–1.05 g/cm³.
  The starting solute diameter plus the 0.9 nm cutoff must fit the cell.
  Periodic finite-size effects remain.
- [OpenMM Modeller](https://docs.openmm.org/latest/userguide/application/03_model_building_editing.html)
  packs exactly that many waters using the solute's Sage radii and
  the TIP3P template. Oxygen centres are scaled about the box centre
  to match the requested volume. Each water translates as a whole.
  The solute retains its internal coordinates before relaxation.
  No ions, salt, mixtures or pressure control are included.
- OpenFF Interchange builds one periodic System. The code checks site
  charges, TIP3P constraints and dispersion, cubic box, PME electrostatics,
  0.9 nm real-space cutoff, Lennard-Jones switching from 0.8 to 0.9 nm
  and dispersion correction. A local minimiser relaxes contacts before
  velocities are assigned. It requests 50 kJ/mol/nm with a 500-iteration
  cap per pass. It must lower the potential energy and the last observed
  pass must stop below the cap. Earlier passes can reach the cap. The
  stored `constrained_cap_observed` or `constrained_unverified` status
  does not certify a stationary point. Raw forces include directions
  restricted by the constraints.
- NVT uses LangevinMiddle at 273–330 K, friction 1/ps and a positive
  timestep up to 1 fs. The solute is flexible. RDKit uses the requested
  seed, the integrator uses seed + 1 and velocities seed + 2. Initial
  centre-of-mass motion is removed. Temperature is `2 KE / (R f)` with
  `f = 3 N_atoms − 3 N_water − 3`. Both duration and sample interval
  must correspond to exact step counts, with an integer number of intervals.
  The API defaults to 10 fs between frames. The example uses 50 fs.
  No samples are discarded. Do not assume identical trajectories across
  CPU platforms or use a short run as production data.

## Read the evidence

Open `solute.csv` for pre-centring coordinates in nm and charges in e.
`system.xml` and `integrator.xml` contain the native input. `packed.xml`,
`initial.xml` and `final.xml` preserve the constrained starting placement,
post-relaxation step zero and last step. `samples.csv` contains time in ps,
temperature in K and total cell potential and kinetic energies in kJ/mol
of simulation cells. These energies are not solute free energies.
`provenance.json` records settings, checks, versions, record identity
and artifact hashes. Keep it with the outputs.

Install the `mdanalysis` extra to open the labelled PDB and DCD. The writer
records absolute image flags, stride, step zero and order. The reader
checks the three file hashes before returning data. Loading all frames
stores all sites in memory. Choose a recording interval appropriate for
disk space and the need to resolve boundary crossings.

```python
trace = run.read_trajectory().unwrap()
solute = trace.select(residue_name="LIG")
print(len(solute.indices), trace.frames[-1].time)
```

Use `run.diagnose("temperature")` or `run.diagnose("potential_energy")`
on at least 100 samples. Shorter runs keep the observations and reject the
uncertainty calculation. A drift or effective-sample warning can withhold
the reported SEM. Any discard is a researcher decision in sample units.

## Local checks

The [offline regression tests](../tests/test_solution.py) exercise a
synthetic caffeine response, charge order, constraints, a second energy
evaluation on OpenMM Reference, time stamps, unwrapped endpoint positions
and file tampering. The example runs used cached PubChem records, seed 42,
0.1 mol/L and a target of 1 g/cm³. All four short CPU runs used 100 steps
of 1 fs and a 300 K target.

| Compound | CID | Solute atoms | Waters | Total atoms | Actual density (g/cm³) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Caffeine | 2519 | 24 | 544 | 1656 | 0.999453 |
| Acetone | 180 | 10 | 552 | 1666 | 1.000254 |
| Ethanol | 702 | 9 | 553 | 1668 | 1.000854 |
| Methanol | 887 | 6 | 553 | 1665 | 0.999452 |

For each short run the initial and final potential energies were evaluated
again using the serialized system and positions on OpenMM Reference.
The largest absolute CPU/Reference difference over the eight comparisons
was 0.01379 kJ/mol of simulation cells. This checks platform agreement
for the same potential, without validating the physical model.

For the 20 ps caffeine run with GFN2-xTB preparation, the cubic side
was 2.551230506 nm. The four relaxation passes took 219, 500, 105 and
5 iterations. The second pass reached the cap. The potential energy fell
from 6377.696 to −25744.323 kJ/mol during packing relaxation. NVT then
ran for 20,000 steps. The 401 temperature samples at 50 fs intervals
included the initial transient. The full mean was 292.58 K, with
285.45 K and 299.68 K for the two diagnostic windows. The estimated
statistical inefficiency was 39.70, or about 10.1 effective samples.
Kidepolku withheld the SEM. These are observations from one local run,
not expected values for every CPU or evidence of equilibrium.
