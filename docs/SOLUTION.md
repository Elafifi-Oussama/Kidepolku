# A confirmed small molecule in water

Use this route to test a periodic setup and inspect initial dynamics.
Place one reviewed solute in water, optionally add sodium and chloride,
and set an initial molarity and mass density. The default is fixed-volume
NVT. Supplying a pressure target explicitly requests isotropic NPT.
A short simulation cannot establish solubility, equilibrium density or
convergence. Start by [comparing chemical identities](COMPOUND_SEARCH.md).

## Reuse a water preparation

Use a fixed molecular form in a small periodic cell. The starting graph
must pass [ligand preparation](STUDIO.md#molecular-preparation). A quick
example for an environment with the OpenFF profile and OpenMM follows.

```python
from kidepolku import (
    K,
    LigandPreparation,
    OpenMM,
    WaterProtocol,
    fs,
    g_per_cm3,
    mol_per_liter,
    ps,
)

settings = WaterProtocol(
    name="Acetic acid and acetate",
    reference_ph=7.4,
    concentration=0.1 * mol_per_liter,
    density=1 * g_per_cm3,
    charges="Gasteiger",
    nacl_pairs=1,
    force_field="2.3.0",
    box_shape="orthorhombic",
)
saved = settings.to_json()
protocol = WaterProtocol.from_json(saved)
ligand = LigandPreparation.from_smiles("CC(=O)O", seed=42)
print(ligand.forms)
study = protocol.prepare(ligand, form="carboxylate", counterion="Na+")
print(study.box_lengths, study.parameters)
run = study.simulate(
    temperature=300 * K, duration=0.1 * ps, sample_every=50 * fs, backend=OpenMM()
)
print(run.water_count, run.minimization.status)
```

- A single supported acid/carboxylate or primary amine/ammonium site
  permits an explicit choice. Other accepted graphs retain the supplied
  form. No pKa, species populations or constant-pH dynamics are inferred.
  Compare the neutral acid with `form="carboxylic acid", counterion=None`.
  Only one unit formal charge can be balanced, by Na⁺ or Cl⁻ as appropriate.
  Use Gasteiger for charged solutes. For a neutral solute AM1-BCC is
  also available. Optional `pre_optimize="MMFF94"` relaxes the solute
  in vacuum before solvent packing. Box minimization is a separate step.
- The portable `kidepolku.water-preparation.v1` JSON covers preparation only.
  Its SHA-256 detects changes to settings, without authenticating the author.
  The reviewed run records the parent, form, counterion, seed and dynamics.
  A PubChem source identifies the parent only. Reusing the protocol never
  transfers a particular solute or its protonation.
- Cubic cells allow NVT and isotropic NPT. Orthorhombic cells here use NVT
  and a fixed 1:1:1.2 ratio. For volume V below, x = y = (V/1.2)^(1/3)
  and z = 1.2 x. Read `box_lengths` for the three initial lengths in nm.
  The legacy `side` is the equal-volume cube edge. Use each actual axis
  for minimum images and the shortest for radial cutoffs. With one solute
  the initial added NaCl concentration equals the number of salt pairs
  (0–5) times the solute molarity. Counterions count separately.
- Select [Sage 2.2.1](https://doi.org/10.5281/zenodo.13754116) (default)
  or [2.3.0](https://doi.org/10.5281/zenodo.18228115). The latter uses
  `openff_unconstrained-2.3.0.offxml` with SHA-256
  `65b926cf38ae4bc2f6f9cac907c3cadba154cc84988dd10ab2c3895aaf2dd995`.
  Both use the explicit solute charge override, including in place of
  the default NAGL model in 2.3.0. Check the installed file before running.

### Startup checks

At 0.1 mol/L, 1 g/cm³ and one salt pair, the example gives a
2.4008 × 2.4008 × 2.8810 nm initial box. On OpenMM 8.6.1 and
GROMACS 2025.2 the acetate case had 547 waters, 2 Na⁺, 1 Cl⁻ and
1,651 atoms. The neutral acid under the same settings had 549 waters,
1 Na⁺, 1 Cl⁻ and 1,657 atoms. These were 100-step startup checks.
A constrained minimization pass reached its cap. Final temperatures
across those four runs were 161–181 K with a 300 K target. Equilibration
and minimization convergence remain unconfirmed.

A separate same-coordinate check covered acetate and ethanol in the
rectangular cell and ammonium (from methylamine) and acetic acid in
the cube. Both engines ran 0.1 ps per case. Re-evaluating the first
and last GROMACS frames in OpenMM gave a maximum absolute whole-box
potential energy difference of 0.3233 kJ/mol and a maximum force
component RMS difference of 0.00158 kJ/mol/nm. This tests translation
of the prepared systems. The different solute forms have different
atom counts and their box energies cannot establish a preferred form.

## Try caffeine

Use Python 3.12 and the pinned [OpenFF environment](CANDIDATE_VERIFICATION.md).
The first command below installs the optional profile from a checkout.
The second displays a PubChem search page, contacting PubChem on a cache miss. Confirm
[CID 2519](https://pubchem.ncbi.nlm.nih.gov/compound/2519), protonation,
stereochemistry and charge before the third command.

```bash
python -m pip install '.[openff]'
python examples/solute_in_water.py caffeine
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519
```

The last command uses only the cached page and local CPU. For a legacy
single-record cache use `--single-record` on both invocations. Use a fresh
`--output` folder for each run. The default example requests 5 ps.
To include the optional [xTB executable](XTB.md) in the workflow, run

```bash
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519 --optimize --duration-ps 20
```

### Choose the charge model and the dynamics engine

The CLI defaults to Gasteiger and OpenMM. The choices are independent.
For AM1-BCC, activate a local [AmberTools](https://ambermd.org/AmberTools.php)
installation with both `antechamber` and `sqm` on PATH. The tested tools
came from conda-forge AmberTools 26.0 (Linux CPU, no MPI). For GROMACS,
install a separate local `gmx` and the MDAnalysis extra. Both routes use
OpenMM for preparation. From the checkout with the cached CID above, run

```bash
python -m pip install '.[openff,mdanalysis]'
kidepolku doctor
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519 --charges AM1-BCC --engine OpenMM --output omm-bcc
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519 --charges AM1-BCC --engine GROMACS --output gmx-bcc
```

Discovery checks command availability. The first calculation checks actual
file formats, convergence and engine output. No external binaries ship
with Kidepolku.

## In Python

```python
from kidepolku import Ligand, OpenMM, K, fs, g_per_cm3, mol_per_liter, ps

hits = Ligand.search("caffeine")
print(hits)
compound = hits.choose(cid=2519)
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

The default starting solute uses seeded ETKDGv3 coordinates. Optionally add
`pre_optimize="MMFF94"` to `dissolve` to relax the solute in vacuum before
packing. Use either this option or a supplied `geometry`. The packed system
undergoes its own minimization in both cases. Check `run.minimization.status`.
The value `constrained_cap_observed` means a constrained pass reached the
iteration limit and convergence is unconfirmed.

`solution.run(...)` accepts the same arguments. Set `charges="AM1-BCC"`
in `dissolve` to request AmberTools. Import `GROMACS` from `kidepolku`
and pass `backend=GROMACS()` for native GROMACS dynamics. Other engines
fail before packing. For the optimised path, add `geometry=relaxed` to
the same `dissolve` call after running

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

## Sodium chloride and pressure control

```bash
kidepolku search caffeine --html caffeine.html
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519 --nacl-pairs 1 --pressure-bar 1 --charges AM1-BCC --duration-ps 0.5 --engine GROMACS --water-structure
```

The same command accepts `--engine OpenMM`. In Python, set `nacl_pairs=1`
in `dissolve` and `pressure=1 * bar` in `simulate`. Choose 0–5 whole NaCl
pairs. One pair with a single solute at 0.1 mol/L gives 0.1 mol/L added
salt initially. A separate counterion contributes to the total ion count.
No fractional ions or inferred physiological salt concentration are used.

For a reviewed organic ion of charge +1 or −1 on a single atom, explicitly
provide `counterion="Cl-"` or `counterion="Na+"`, respectively, and use
`charges="Gasteiger"`. Example for an acetate anion with a sodium counterion
and no additional salt, after checking the complete-name result:

```bash
kidepolku search acetate --exact --details
python examples/solute_in_water.py acetate --exact --offline --confirm-cid 175 --counterion Na+ --charges Gasteiger --duration-ps 0.1
```

AM1-BCC here supports **neutral solutes only**. Counterion mismatches,
multiple formal charges, zwitterions and disconnected salt records are
refused. Choose the intended protonation state. The API does not infer pH.

The pinned Sage file supplies the ion charges (+1 and −1 e) and ion LJ
parameters (n28 for sodium, n33 for chloride). The adapter checks these
values in the final system. Subtract the ion masses before rounding the
water count. Pack one extra water for every ion and replace whole waters
at seeded oxygen positions. Initial periodic minimum separations are
0.45 nm from solute sites and 0.55 nm from other ions. These are placement
rules before relaxation. They impose no restraints during dynamics.

### Isotropic NPT

- OpenMM uses a Monte Carlo barostat every 25 steps. Its random seed is
  the requested seed. Instantaneous pressure comes from
  `MonteCarloBarostat.computeCurrentPressure` (molecular virial).
- GROMACS uses C-rescale every 10 steps, coupling time 5 ps, and the
  [water compressibility at 300 K and 1 atm](https://manual.gromacs.org/2025.2/user-guide/mdp-options.html#mdp-compressibility)
  of 4.5 × 10⁻⁵ bar⁻¹ as a coupling parameter. This approximates the
  solution response. It is not a measured compressibility. The native
  pressure, volume and density come from the EDR. Each reported density
  is checked against the total mass and volume. The TRR box must match
  and is used in each endpoint energy and force check.
- These are distinct barostats and pressure estimators. Do not equate
  instantaneous pressures across engines. Use positive pressure and at
  least 25 steps. A run with no sampled volume change fails. Allow many
  more steps for physical studies. Only NPT adds `cell.csv` with time
  in ps, pressure in bar, volume in nm³, density in g/cm³ and solute
  concentration in mol/L. Use `run.pressure`, `run.volume`,
  `run.densities` and `run.concentrations` for the series. The scalars
  `run.side`, `run.density` and `run.concentration` describe step zero.
  The mapped DCD stores each instantaneous cell. Fixed-box unwrapping
  refuses changing cells. The NPT series support `run.diagnose(...)`
  with the same sample and drift limits as temperature.

### Measure the water structure

Both engines support the following with the MDAnalysis extra installed.

```python
from kidepolku import nm

water = run.water_structure(
    edges=[i * 0.01 * nm for i in range(51)],
    max_distance=0.35 * nm,
    min_angle_degrees=150,
)
print(water.rdf.coordination[34], water.hydrogen_bonds[-1])
```

The reader verifies the native file hashes, ordered TIP3P block, times
and periodic cell volumes. O–O RDF bins are lower-inclusive and upper-exclusive.
Count each unique pair once. Divide each bin by the shell volume times
N(N−1)/2 times the sum of inverse frame volumes. Cumulative coordination
is twice the cumulative pair count divided by water count and frame count.
For hydrogen bonds count directed triples on different waters where
O–O is strictly below the cutoff and O–H···O is strictly above the angle
at H. Use nearest periodic images. These are explicit geometric criteria.
The counts include the initial transient and exclude the solute and ions.
No solute hydrogen-bond assignment, lifetime or uncertainty is inferred.

For diffusion, use the existing independent-path `diffusion` analysis
on multiple fixed-volume mapped OpenMM runs after reviewing drift,
sampling and fit windows. The short examples and unlabelled GROMACS image
history do not support a diffusion claim.

## How AM1-BCC is transferred

The input SDF contains the explicit, ordered solute sites and one selected
geometry in Å. Antechamber runs SQM AM1 and bond charge corrections for a
neutral singlet with equivalent sites averaged by atomic paths (`-eq 1`).
GAFF atom labels are intermediate. Only partial charges are transferred
to the original Sage graph. The SQM geometry used for charges does not
replace the requested starting coordinates.

Inspect `ambertools/solute.sdf`, `sqm.out`, `charged.mol2` and
`charges.csv` in the same subdirectory. A failed command, warning,
unconverged AM1 geometry, non-neutral reported total, changed site order,
bond mismatch or invalid charge stops the run. Coordinates in the MOL2
are matched to the input within 0.000551 Å for SDF and AC rounding.
The stored charge ledger includes the command, SQM version, input and
output hashes, available provider hashes and applied correction.
The main record links it by SHA-256.

SQM prints each Mulliken charge to three decimal places. For N atoms,
the sum must be within N × 0.0005 e of zero. The six-decimal MOL2 total
must match that sum within N × 0.0000005 e. Larger residuals fail.
Within those bounds add `−sum(raw) / N` to every site, following the
[OpenFF Toolkit charge normalisation convention](https://github.com/openforcefield/openff-toolkit/blob/0.19.1/openff/toolkit/topology/molecule.py).
For caffeine, the printed SQM sum was −0.001 e, the MOL2 sum was
−0.000998 e and the offset was +0.00004158333 e per site. The remaining
sum was below 2 × 10⁻¹⁶ e. Geometry and charge method can affect the model.
This check concerns transfer and round-off, not experimental accuracy.

## Model and boundaries

- The [PubChem preparation checks](XTB.md) apply. The model accepts one
  carbon-containing graph of up to 64 sites with H, C, N, O and F, at most
  one unit formal charge and explicit hydrogens after RDKit preparation.
  The endpoints are checked for connectivity and specified stereochemistry.
  Other molecules can fail embedding, size, charge or parameter checks.
  The examples below bound the evidence.
- The [Open Force Field Initiative](https://github.com/openforcefield/openff-forcefields)
  distributes Sage under CC BY 4.0. The file
  `openff_unconstrained-2.2.1.offxml` is checked against SHA-256
  `124f46daf213453d33d773497c35b34f29e752a42b658223355072663ba05a47`.
  It supplies the solute valence and Lennard-Jones terms and the rigid
  TIP3P parameters. Both options supply explicit solute charges. With
  Gasteiger, RDKit uses 12 iterations and the sum must agree with the solute charge
  within 1e-10 e without renormalisation. This override changes the Sage
  charge model. AM1-BCC uses the separate procedure above. No failed
  method is replaced automatically.
- For concentration c in mol/L, the initial volume in nm³ is
  `V = 1 / (0.602214076 c)` using the exact Avogadro constant.
  For target solution density ρ in g/cm³, choose
  `round((1000 ρ / c − M_solute − M_ions) / M_water)` waters using the assigned
  molar masses in g/mol. The realised mass density can differ by up to
  half a water mass divided by the volume. It is fixed during NVT.
  The small-box profile covers 0.05–0.2 mol/L and 0.95–1.05 g/cm³.
  The starting solute diameter plus the 0.9 nm cutoff must fit the shortest axis.
  Periodic finite-size effects remain.
- [OpenMM Modeller](https://docs.openmm.org/latest/userguide/application/03_model_building_editing.html)
  packs the requested waters and ion placeholders using the solute's Sage radii and
  the TIP3P template. Oxygen centres are scaled about the box centre
  to match the requested volume. Each water translates as a whole.
  The solute retains its internal coordinates before relaxation.
  Only sodium and chloride are supported as additional species.
- OpenFF Interchange builds one periodic System. The code checks site
  charges, TIP3P constraints and dispersion, orthogonal box, PME electrostatics,
  0.9 nm real-space cutoff, Lennard-Jones switching from 0.8 to 0.9 nm
  and dispersion correction. A local minimiser relaxes contacts before
  velocities are assigned. It requests 50 kJ/mol/nm with a 500-iteration
  cap per pass. It must lower the potential energy and the last observed
  pass must stop below the cap. Earlier passes can reach the cap. The
  stored `constrained_cap_observed` or `constrained_unverified` status
  does not certify a stationary point. Raw forces include directions
  restricted by the constraints.
- NVT uses a target of 273–330 K and a positive timestep up to 1 fs.
  OpenMM uses LangevinMiddle with friction 1/ps. GROMACS uses velocity
  Verlet and stochastic velocity rescaling with a 1 ps coupling time
  for the whole system. The solute is flexible. RDKit uses the requested
  seed, the integrator uses seed + 1 and velocities seed + 2. Initial
  centre-of-mass motion is removed. Temperature is `2 KE / (R f)` with
  `f = 3 N_atoms − 3 N_water − 3`. Both duration and sample interval
  must correspond to exact step counts, with an integer number of intervals.
  The API defaults to 10 fs between frames. The example uses 50 fs.
  No samples are discarded. Do not assume identical trajectories across
  CPU platforms or use a short run as production data.

## GROMACS translation checks

Both engines receive the same relaxed structure and input velocity draw.
Interchange writes the topology. Check the ordered names, charges,
masses and water multiplicity, and restore the Sage 1–4 electrostatic
scale of 0.8333333333 after six-place export. GROMACS uses SETTLE for
water. The GRO stores nm and nm/ps. Request a fresh start with
`continuation = no` and `gen-vel = no`. Treating the input as a restart
can advance the velocities by half a step. Reject any step-zero TRR
velocity component differing from the supplied value by more than
0.0001 nm/ps, allowing for mixed precision and constraint projection.
This is a check on the supplied draw. LangevinMiddle and velocity Verlet
use different velocity conventions during integration.

The PME grid comes from the live OpenMM context, with
order 5 and `ewald-rtol = erfc(alpha × 0.9 nm)`. For the example the grid
is 35³ and the tolerance is 3.67089736 × 10⁻⁵. See the [GROMACS MDP
options](https://manual.gromacs.org/2025.2/user-guide/mdp-options.html).
The thermostat and integrator differ, so the same seed does not imply
the same subsequent path.

Inspect `system.top`, `system.gro`, `run.mdp`, the processed `mdout.mdp`,
`run.tpr`, `run.trr` and `energy.xvg`. Check the TRR clock, cell, site
count and finite positions at every sample, and the initial coordinates
modulo periodic translations within 0.000002 nm. At step zero and the
last step, **evaluate OpenMM on the GROMACS positions**. Reject if the
absolute potential-energy difference exceeds 0.002 × N_atoms kJ/mol of
cells or the Cartesian force difference exceeds 0.1 kJ/mol/nm RMS or
1 kJ/mol/nm on any component. These are translation screens for this
profile. They are not error bars. No fitted energy offset is removed.
Only the two snapshots are checked for energy and force agreement.

## Read the evidence

Open `solute.csv` for pre-centring coordinates in nm and charges in e.
Both routes write `system.xml`, `packed.xml` and `initial.xml` for the
common system, constrained placement and relaxed starting state. OpenMM
writes `integrator.xml` and `final.xml`. GROMACS retains the OpenMM
`preparation-integrator.xml` separately from its native run files.
`samples.csv` contains time in ps,
temperature in K and total cell potential and kinetic energies in kJ/mol
of simulation cells. These energies are not solute free energies.
`provenance.json` records settings, checks, versions, record identity
and artifact hashes. Keep it with the outputs.

Use `run.trajectory` for the native file path. For GROMACS, read `run.trr`
with `run.tpr`. Absolute image counters are absent, so `read_trajectory()`
refuses that route. No unwrapping is inferred.

For OpenMM, install the `mdanalysis` extra to open the labelled PDB and DCD.
The writer records absolute image flags, stride, step zero and order. The reader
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

## Local salt and pressure checks

The comparison used caffeine CID 2519, AM1-BCC, 541 rigid waters, one
NaCl pair (1,649 sites), seed 42, 0.1 mol/L initial solute, 1 g/cm³
target initial density, 300 K and 1 bar targets. The relaxation passes
took 200, 500, 21 and 5 iterations. The second reached its cap. Two
500-step CPU runs used 1 fs timesteps and 50 fs sampling.

| Engine | Last density (g/cm³) | Last instantaneous pressure (bar) | Mean O neighbours below 0.35 nm | Last water H-bond count |
| --- | ---: | ---: | ---: | ---: |
| OpenMM | 0.998225 | 738.21 | 5.199 | 791 |
| GROMACS | 0.998051 | −1661.78 | 5.206 | 808 |

The pressures fluctuate strongly. The 11 samples per run are too few
for a reliable mean or SEM. Additional 200-step runs used 10 fs sampling.
Across all 64 frames, independent MDTraj minimum-image distances and
angles agreed exactly on the number of O–O pairs below 0.35 nm and the
number of directed triples above 150°. The largest relative discrepancy
between MDTraj cell volumes and recorded volumes was below 2 × 10⁻⁷.

Separate 100-step NVT checks on each engine used one extra NaCl pair
and Gasteiger charges for methylammonium CID 644041 (one Na⁺, two Cl⁻,
548 waters) and acetate CID 175 (two Na⁺, one Cl⁻, 547 waters). These
are execution and neutrality checks only.

## Local AM1-BCC checks without salt

The [provider tests](../tests/test_solution_providers.py) include a synthetic
methanol record. The local runs below used the four cached PubChem records,
OpenMM 8.6.1 CPU, GROMACS 2025.2 mixed precision,
MDAnalysis 2.11.0 and Interchange 0.5.5.post1. For each compound at
0.1 mol/L, 1 g/cm³ target and 300 K, both engines started with identical
SHA-256 hashes for `system.xml`, `initial.xml` and `solute.csv`. These
runs used seed 42, RDKit geometry, 1 fs steps and 50 fs sampling.
The table reports the larger of the two same-position differences.

| Compound | Steps per engine | Max absolute ΔU (kJ/mol of cells) | Max force RMS (kJ/mol/nm) |
| --- | ---: | ---: | ---: |
| Caffeine | 5000 | 0.364867 | 0.001493 |
| Acetone | 100 | 0.303413 | 0.001472 |
| Ethanol | 100 | 0.292606 | 0.001463 |
| Methanol | 100 | 0.303608 | 0.001485 |

The largest individual force-component difference was 0.009064 kJ/mol/nm
(rounded up). The largest step-zero velocity component difference was
0.0000103 nm/ps. OpenFF Toolkit 0.19.1's AmberTools wrapper on the same SDF
geometries agreed with the applied values in `solute.csv` within 5.6 × 10⁻¹⁷ e
across all 49 solute sites.
This checks two transfer paths using the same underlying charge program.

The caffeine relaxation used 199, 500, 105 and 5 iterations. The second
pass reached the cap. Over 5 ps including step zero, 101 samples gave
descriptive temperature means of 273.19 K (OpenMM) and 252.38 K (GROMACS).
Both diagnostics flagged drift and withheld the SEM. The last samples
were 299.43 K and 273.58 K. The initial temperatures were 296.23366 K
and 296.23364 K, respectively. These runs test execution and translation.
They do not establish thermal equilibrium or convergence.

The same CLI also completed two 100-step GROMACS checks on caffeine
with `--optimize` (GFN2-xTB), once with AM1-BCC and once with Gasteiger.
Each produced three samples, too few for an uncertainty estimate.

## Earlier OpenMM Gasteiger checks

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
