# Analyze molecular dynamics in Studio

Open **Analyze** and choose an **Observable**. The recorded argon example
works without LAMMPS. Click the plot or move the slider with the arrow keys
to read a frame or site. **Export CSV** saves the plotted data with units.
**Analysis JSON** also saves settings, IDs, warnings, diagnostics and SHA-256
hashes of the inputs. The hash keys refer to file roles, independent of local
filenames. Save both exports before changing the settings.

## Try a local run

Use a fresh Python environment in the source checkout. The drawing extra
installs NumPy for alignment. Add the `mdanalysis` extra for DCD. Only the
simulation command needs a separate LAMMPS executable named `lmp`. Use a new
or empty directory for each run.

```bash
python -m pip install ".[rdkit,mdanalysis]"
python examples/lennard_jones_lammps.py --steps 2000 --images --dump-every 10 --output argon
kidepolku studio --offline
```

Open the private local link. Choose **Analyze → LAMMPS · custom dump**.
Select `argon/trajectory.dump`, enter **2** for the timestep in fs and
confirm `units real` and stable atom IDs. The sampling interval is 20 fs.
For RMSD use `all`, reference frame 0 and **Kabsch on selected sites**.
Confirm the starting configuration and images, then click **Analyze files**.
Try **Pair distance and contacts** with IDs `1,2` and cutoff 0.4 nm.
For thermal data switch to **LAMMPS · thermo log**, open `argon/log.lammps`
and select a quantity.

## Supported inputs

Use trusted files only. Studio reads the files in a temporary directory on
the machine running Studio, then deletes the copies. Keep your original
files. The portable preview displays recorded data only. Each request accepts
up to 4 MiB combined, 2–2,000 regularly spaced samples, at most 4,000 atoms
and at most 50,000 atom positions. These are short local checks.

- **Custom dump** requires a fixed orthorhombic periodic box, a single
  constant timestep and columns `id x y z` in Å. Optional fields in order
  are `ix iy iz`, `vx vy vz` and `fx fy fz`. Studio uses only positions
  and images. Each frame must contain IDs 1 through N exactly once. Stable
  identity is a researcher declaration. The dump supplies no chemical labels
  or unit style. Time in ps is step × declared timestep in fs / 1,000.
  Use an uninterrupted clock. A reset or change of step size cannot be
  inferred from the dump. In Python, request
  `LAMMPS(image_flags=True, dump_every=10)` to save the image counters.
- **Thermo log** accepts one completed, regularly sampled table with
  `Step Temp Press PotEng KinEng TotEng`, explicit `units real`, a single
  `timestep` and `thermo_modify norm no`. Use at most 10,000 lines. Studio
  reports K, MPa (1 atm = 0.101325 MPa) and extensive cell energies in
  kJ/mol (1 kcal/mol = 4.184 kJ/mol). It uses the same step clock.
- **PDB + DCD + atom map** requires a labelled PDB and the original trusted
  `.dcd.atoms.json` from the writer. Studio calls `Trajectory.open` with
  MDAnalysis 2.11.0. Use a standard little-endian coordinate DCD without
  fixed atoms. The map binds file hashes, atom order, step origin, stride
  and timestep. Paths longer than two frames require image flags in the
  map. For a two-frame path without flags, confirm continuity before
  computing displacements. A DCD alone cannot establish identity.

## What the plots measure

Enter `all`, comma-separated IDs or inclusive ranges such as `1,3-6`.
Use LAMMPS IDs or original PDB serials. Reference frames start at zero.

- **RMSD** is the square root of the mean squared displacement of the
  selected sites from the reference. Explicitly choose a direct comparison
  or an equal-weight Kabsch fit on those sites. Fitting removes overall
  translation and proper rotation. It requires at least three non-collinear
  sites and a uniquely defined rotation.
- **RMSF** first fits each frame to the reference using the chosen fit IDs.
  Each site's value is the root mean squared distance from its own temporal
  mean position over all N frames, with denominator N. The atom plot is a
  descriptive profile. It has no time-series SEM.
- For both displacement calculations check that the starting selection is
  whole, including the fit group. Studio applies absolute image counters
  before fitting. It rejects ambiguous motion of half a box length or more
  along any axis between saved frames. Save frames more frequently if needed.
  LAMMPS dumps without counters cannot support these two calculations here.
- **Pair distance** uses the nearest periodic image in the original
  orthorhombic cell before fitting. It works with older position-only dumps.
  Contact occupancy is the fraction of frames strictly below the cutoff.
  It does not measure a bond lifetime. All three distance outputs use nm.

By default, time-series means include every saved sample. Studio uses `diagnose()`
without automatic discard. It compares half means with twice the combined
correlation-corrected standard error. Drift, unresolved correlations,
constant values, fewer than 100 samples or fewer than 20 effective samples
in the full window or either half can prevent an uncertainty estimate.
**Withheld** means no reliable SEM is reported. The diagnostic cannot prove
physical equilibration. Diffusion can increase RMSD even in a stationary fluid.

## Compare engine reports

Choose one local file in **Molecular dynamics**. Studio reads the supplied
bytes without launching a simulation. It checks the entire file before
applying **Leading samples to discard**. Retain at least two samples.
The displayed time and step numbers retain their original origins. The
CSV contains the retained rows. The JSON also includes the source SHA-256,
input count and discarded count. A count of zero keeps everything.

- **OpenMM state CSV** accepts numeric comma-separated
  [StateDataReporter](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html)
  output beginning with Step and Time (ps). Request a subset of temperature
  (K), potential, kinetic and total energies (kJ/mole), box volume (nm³)
  and density (g/mL, equal to g/cm³). Select only a recorded quantity.
  Use regular increasing steps and times. Exclude progress, speed and
  timing columns. Studio checks the energy sum if all three are present.
  This reporter does not supply pressure. The complex NPT tool measures
  it separately. The reporter uses its own degrees of freedom for temperature.
- **GROMACS energy** accepts the unconstrained Kidepolku cell's
  `energy.xvg` from `gmx energy -dp -xvg xmgrace`. Keep the axis labels and
  legends in the order Potential, Kinetic En., Total Energy, Temperature,
  Pressure. Supply the original atom count and timestep in fs. Include
  every step starting at zero. The reader checks the ps clock, energy
  sum and kinetic temperature using 3N − 3 degrees of freedom for linear
  center-of-mass removal. Pressure is converted from bar to MPa. Other
  strides, constraints and arbitrary energy selections are unsupported.
- **LAMMPS log** uses the units real contract above. Check the first and
  last times before comparing providers. A matching clock alone cannot
  establish that force fields, degrees of freedom or ensembles match.

A local check used the 216-site NVE argon cell in
[compare_engines.py](../examples/compare_engines.py), 1 fs, 100 steps,
seed 42. A native OpenMM reporter sampled steps 1–100 from the same
saved initial state, system and integrator. Dropping just step zero
from the other two logs gave the same 0.001–0.100 ps window.

| Provider | Retained rows | Mean total energy (kJ/mol) | Mean pressure (MPa) |
| --- | ---: | ---: | ---: |
| LAMMPS | 100 | −806.50843191 | 35.870377 |
| GROMACS | 100 | −806.50843628 | 35.870152 |
| OpenMM | 100 | −806.50843193 | Unavailable |

The maximum absolute per-step total energy differences from LAMMPS
were 0.000532 kJ/mol for GROMACS and 1.50 × 10⁻⁸ kJ/mol for OpenMM,
rounded up. The OpenMM potential energy column agreed exactly with
the direct OpenMM readings in this check. These brief, correlated
measurements have no supported equilibrium SEM.

## Recorded example and independent checks

LAMMPS 22 Jul 2025 Update 4 ran the included Lennard-Jones example with 216
argon sites in a 2.2 nm cube, NVT target 85 K and seed 42. The 2,000 steps
at 2 fs give 201 samples from 0 to 4 ps. The example uses all sites for
fitting and measurement against frame 0. The JSON field `script_sha256`
identifies `in.lammps`. Differences across builds and hardware are possible.

| Quantity | Recorded value |
| --- | ---: |
| Final fitted RMSD | 0.261081 nm |
| Mean fitted RMSD | 0.178554 nm |
| Largest RMSF | 0.174717 nm at ID 216 |
| Mean distance of IDs 1 and 2 | 0.593820 nm |
| Distance below 0.4 nm | 42 of 201 frames (20.90%) |
| Mean temperature | 84.111914 K |
| Mean pressure | 11.493755 MPa |

A separate calculation read the raw dump columns, added image counters
times the box length, centered each frame and fitted with SciPy
`Rotation.align_vectors`. NumPy computed the coordinate variances and
minimum-image distances. Maximum absolute differences from Studio were
2.23e-16 nm or less for RMSD and distance and 3.47e-16 nm or less for RMSF.

The RMSD half means are 0.125938 and 0.230648 nm. The change triggers a
warning and only about 3.4 effective samples remain in the full window.
None of the recorded series supports a final SEM. The command-line example
uses a different window for its own thermal summary. It drops steps through
400 by default, giving 83.997429 K and 4.670458 MPa. Compare means only
over identical windows. This short run tests the workflow, including startup.

## Radial distribution and mean square displacement

These two plots in **Argon · recorded example** use the same 216-site,
201-frame trace as the RMSD example above. Both accept custom LAMMPS dumps
or labelled, mapped DCDs. Absolute file times and lag times serve different
purposes. A lag of 50 frames at 0.02 ps between frames means 1 ps apart,
regardless of the time of the first frame.

**RDF** uses unordered distinct pairs in one selection of a single element.
Confirm the element grouping yourself for a dump. Each frame uses its own
orthorhombic minimum image. No image counters are needed for this operation.
Bonded pairs are included. Enter an outer radius no larger than half the
shortest box edge and choose 2–500 equal shells. Studio limits work to ten
million pair evaluations. For N selected sites and shell volume ΔV, the
ideal count is the sum of N(N−1)ΔV/(2V) over frame volumes V. Dimensionless
g(r) divides the observed count by this ideal count. A shell includes its
lower edge and excludes its upper edge. Coordination is twice the cumulative
count divided by N and the number of frames. No uncertainty is inferred.

Use 50 shells to 1 nm. The largest g(r) is 2.975050 in [0.36, 0.38) nm
with 44,878 pair observations. An independent NumPy histogram matched all
1,798,329 observations across the shells. A LAMMPS replay of the same
coordinates using `compute rdf` agreed to 1.51e-14 in g(r) and 4.27e-14 in
coordination. For a replay in a separate folder next to `argon`, use this
analysis-only script with LAMMPS 22 Jul 2025 Update 4. The last 50 rows
contain the cumulative frame average. The radius column is in Å.

```text
units real
atom_style atomic
boundary p p p
read_data ../argon/system.data
pair_style zero 10.1
pair_coeff * *
compute shells all rdf 50 cutoff 10.0
fix histogram all ave/time 10 1 10 c_shells[*] file rdf.dat mode vector ave running format " %.17g"
rerun ../argon/trajectory.dump dump x y z
```

**MSD** requires trustworthy image counters for every site and frame, even
for two-frame DCDs. For lag k, average the squared 3D displacement across
all selected sites and all F−k starting frames, where F is the frame count.
Use a fixed periodic cell, uniform sampling and an integer maximum lag
between 1 and F−1. No alignment or drift removal is applied. Long lags have
few origins. Overlapping origins cannot supply an independent-sample SEM.
At lag 50 the example gives 0.01601837 nm² from 151 origins. Direct NumPy
differences over the 51 lags from zero to 50 agreed to 1.74e-18 nm².

## Self-diffusion from independent paths

**Self-diffusion** displays a separate recorded example. To regenerate it
with a local `lmp` executable, run this from a checkout.

```bash
python examples/argon_diffusion.py --output argon-replicas
kidepolku studio --offline
```

1. In **Analyze → LAMMPS · diffusion replicas**, select the five `.dump`
   files in `argon-replicas/samples` together. Keep the originals in the
   numbered folders. The example records hashes before and after cropping
   in `samples.json`. Studio applies no further discard.
2. Enter **2** fs, confirm the real unit style and stable IDs, keep `all`
   sites and enter the seed shown in each filename. File order can vary.
   Studio uses role names such as `path-1.dump` and SHA-256 in its exports.
3. Enter **5** and **20** for the inclusive lag indices. Each saved interval
   is 0.4 ps. This preselected 2–8 ps range avoids the earliest inertial
   motion and keeps at least 60 time origins. Check the center-of-mass
   displacement, explain your choice and confirm independence before
   **Analyze files**. The lab-frame drift is retained. The recorded paths
   started with zero net momentum. Their maximum center-of-mass displacement
   from the first retained frame was below 3e-14 nm.
4. Inspect the shaded range and dashed line on the mean MSD plot. Open
   **Estimates by seed**, then export **Estimates CSV**, **Export CSV**
   (MSD and fitted values) and **Analysis JSON** for the full evidence.

This input accepts 2–32 dumps with image flags, up to 4 MiB and 50,000
positions **combined**. The same selection, atom count, box and timestamps
must match. Repeated seeds, duplicate files and identical selected paths
are refused. A dump cannot prove independence, elemental identity, force
field, ensemble, temperature or timestep. Confirm these from the original
records. Analyze equivalent sites only. This estimates site self-diffusion
in 3D. A molecule's center of mass requires a separate analysis.

The fit requires at least three positive lag indices through floor(F/4).
The log–log slope of the mean MSD must be in [0.8, 1.2]. This is a screen,
not proof of a diffusive regime. Studio fits each path with an intercept
in linear coordinates. D is the slope divided by six. Each path gets equal
weight, with SEM across paths and a two-sided 95% Student interval using
one fewer degree of freedom than paths. A failed screen or unresolved
between-path variation prevents reporting the coefficient.

The recorded runs used 125 LJ sites in a 1.833333 nm cube, NVT at 85 K,
seeds 101–105 and the same shifted interaction as the 216-site example.
Of 35,800 steps per path, the export retains steps 20,000 through 35,800
every 200 steps, giving 80 frames spanning 31.6 ps after 40 ps of warmup.

| Seed | D (nm²/ps) |
| --- | ---: |
| 101 | 0.00219783 |
| 102 | 0.00199690 |
| 103 | 0.00195632 |
| 104 | 0.00198553 |
| 105 | 0.00204028 |

The log–log slope was 0.94835. The mean was 0.00203537 nm²/ps, SEM
0.00004280 nm²/ps, 95% interval [0.00191655, 0.00215419] nm²/ps.
Independent NumPy displacements, SciPy linear fits and Student quantiles
agreed within 9e-19 nm²/ps for the path estimates, mean, SEM and interval
limits. The interval represents variation across these five paths only.
It excludes model bias, thermostat effects, fit-window dependence and
finite-size errors. This short demonstration cannot establish a converged
bulk transport coefficient or a comparison to experimental argon.

## Inspect a protein

Choose **Analyze → Data source → Ubiquitin · OpenMM example**. All four
observables use one recorded trajectory. You can explore it without OpenMM.
To write a new one, use the following commands in a checkout with Python 3.12
and an unused output directory. The first run downloads PDB entry
[1UBQ](https://doi.org/10.2210/pdb1UBQ/pdb). Add `--offline` to the example
command if the record is already cached.

```bash
python -m pip install ".[rdkit,openmm,mdanalysis]"
python examples/ubiquitin_analysis.py --output ubiquitin
kidepolku studio --offline
```

Open **Analyze → PDB + DCD + atom map** and select `protein.pdb`,
`protein.dcd` and `protein.dcd.atoms.json` from the output directory.
Confirm the source and choose an observable. Keep `run.json` for hashes,
preparation, engine, seeds and minimization status. The existing NPT protein
example has a different output contract. An arbitrary DCD is insufficient.

### How to read each result

- **3D trajectory viewer** plays actual saved frames in sequence. No fit
  or interpolation is applied. Drag or use arrow keys to rotate. Use **Back**,
  **Next** or the slider to inspect times in ps. Select two or three sites
  for a Cartesian distance or angle in the displayed coordinates. Such
  distances can cross a periodic boundary. **Saved** shows points only.
  **Continuous** uses absolute image flags, a fixed orthorhombic cell and
  corrected displacements strictly below half a side between frames. Verify
  that the starting molecule is whole. For mapped DCD use `CA` in continuous
  mode for a guide trace connecting consecutive residue numbers within each
  chain. Those links indicate sequence order. For `all` or a serial list,
  continuous mode shows only writer-declared bonds within that selection.
  LAMMPS dumps support points and IDs only.
- **Cα contact map** selects carbon atoms named CA, at most one per chain
  and residue number. Check this convention against the topology. A contact
  requires minimum-image distance strictly below the chosen cutoff in an
  orthorhombic cell. Both axes run in file order. Each cell reports the
  fraction of saved frames with contact. Neighbors are included, the diagonal
  is excluded and CSV lists each unordered pair once. Use 2–200 sites with
  at most 250,000 pair-frame checks.
- **Radius of gyration** measures the square root of the mass-weighted
  mean squared distance from the instantaneous center of mass. Select
  `all`, `CA` or PDB serials. Studio unwraps when image flags exist. Confirm
  that the selection is whole in each frame. Displacement continuity alone
  cannot establish this. Corrected SEM is withheld if unresolved.
- **Hydrogen bond · assigned triple** takes three PDB serials in donor,
  hydrogen, acceptor order. The hydrogen must have exactly one declared
  bond to the assigned donor. Check chemistry and protonation yourself.
  Studio measures the nearest-image donor–acceptor distance and the
  D–H–A angle at H in each orthorhombic cell. Both inequalities are strict.
  A point outside either threshold is orange. Occupancy counts saved frames,
  without a lifetime estimate or independent-sample uncertainty.

For the last two tools the trusted writer map must also include an
`analysis` object with `pdb_sha256` for the exact PDB bytes, `masses_g_mol`
(one finite positive mass per atom in DCD order) and `bonds` (unique pairs
of distinct PDB serials). The writer obtains these from the OpenMM system
and topology. Hashes detect changed inputs. They cannot validate the writer's
chemical assignments. Older maps still work for observables that do not need
those fields.

### Use the same data in Python

Check serials against the printed identities before reusing this assignment.

```python
from kidepolku import Trajectory, nm

trace = Trajectory.open("ubiquitin/protein.pdb", "ubiquitin/protein.dcd")
continuous = trace.unwrap()
protein = continuous.select(indices=range(len(continuous.atoms)))
size = continuous.gyration(protein, whole=True)
ca = trace.select(atom_name="CA", element="C")
pairs = trace.contacts(ca, ca, 0.8 * nm, exclude_same_residue=True)
bond = trace.hbonds(
    donor=417,
    hydrogen=418,
    acceptor=358,
    max_distance=0.35 * nm,
    min_angle_degrees=150,
)
print(size.values[0], sum(n > 0 for n in pairs.counts), bond.occupancy)
```

### What was checked

The recording used OpenMM 8.6.1 on CPU, [the reviewed 1UBQ preparation](OPENMM.md),
Amber ff14SB, TIP3P, PME and a fixed box with solvent and ions. The model
retains low-occupancy sites in residues 73–76. Of 17,171 simulated atoms,
only chain A (1,231 atoms) was exported. NVT Langevin middle integration
targeted 300 K with 1/ps friction, velocity seed 42 and integrator seed 43.
The run saved step 0 and every 20 steps through step 600 at 2 fs per step.
The constrained minimization reached the iteration cap. The 31 frames
include startup and span only 1.2 ps. This checks analysis and export.
It cannot establish convergence, equilibrium or protein stability.

| Recorded result | Cross-check on the same files |
| --- | --- |
| 76 Cα sites, 75 guide links | MDTraj coordinates plus writer images differed by at most 2.87 × 10⁻⁷ nm |
| Mean whole-protein radius 1.190596 nm, no corrected SEM | NumPy mass moments on MDTraj coordinates with the same masses differed by at most 2.52 × 10⁻⁸ nm per frame |
| 351 pairs below 0.8 nm at least once, 303 throughout | All 2,850 pair counts agreed with periodic MDTraj distances |
| Lys27 N–H to Ile23 O, D–A < 0.35 nm and D–H–A > 150°, 28/31 frames | MDTraj agreed on every event. Maximum differences were below 2.48 × 10⁻⁷ nm and 0.000139° |

These comparisons test the same coordinates and writer evidence. A new
simulation can produce different frames and counts.

## Protein tools

The five additional views use the same recorded 1UBQ trajectory as above.
In the source checkout install the optional readers and run the [previous
example](#inspect-a-protein) or open the trusted files from that run.

```bash
python -m pip install ".[rdkit,mdanalysis,mdtraj]"
kidepolku studio --offline
```

In **Analyze → PDB + DCD + atom map**, supply one intact chain of 3–200
consecutively numbered standard amino acids. Keep only the protein. Each
residue must have unique atom names and N, CA, C and O. The writer must
supply explicit connectivity, including peptide bonds, and matching PDB,
DCD and atom evidence. Only H, C, N, O and S are accepted. Verify missing
atoms, protonation and stereochemistry yourself. The checks reject separate
components, coincident sites and bonds outside 0.04–0.25 nm. This broad
length check catches broken imaging without validating a force field.
Use unfitted frames, the same image rules as above and confirm the chain is
whole. The 4 MiB and 50,000-position Studio limits still apply.

```python
from kidepolku import Trajectory, nm

trace = Trajectory.open("ubiquitin/protein.pdb", "ubiquitin/protein.dcd")
protein = trace.protein(whole=True)
area = protein.sasa(probe=0.14 * nm, points=960)
states = protein.secondary_structure()
angles = protein.ramachandran()
bonds = protein.backbone_hbonds(max_distance=0.35 * nm, min_angle_degrees=150)
print(area.totals[0], states[0])
print(angles.labels[0], angles.phi[0][0], angles.psi[0][0], len(bonds))
```

The Python results are in frame order. Studio saves times in ps and source
hashes in **Analysis JSON**. CSV uses one-based residue order in the chain,
with the label mapping in JSON. Atom IDs are PDB serials. The explorer JSON
uses zero-based indices for links and residue membership.

| View | Definition and limit |
| --- | --- |
| 3D protein explorer | The ribbon is a smooth illustration of the backbone colored by per-frame DSSP. Ball-and-stick and space-filling views use the same sites. Display coordinates and their CSV are rounded to 0.0001 nm. The other tools use the input trajectory directly. Playback speed is arbitrary. |
| SASA | [Shrake–Rupley](https://mdtraj.readthedocs.io/en/latest/api/generated/mdtraj.shrake_rupley.html), MDTraj 1.11.2 element radii, all supplied atoms including H, one isolated protein without periodic copies or explicit solvent. Studio defaults to a 0.14 nm probe and samples 960 sphere points per site. The 1,920-point run checks discretization. The maximum absolute total-area change is a numerical sensitivity, not a sampling error bar. |
| DSSP | [MDTraj simplified DSSP](https://mdtraj.readthedocs.io/en/latest/api/generated/mdtraj.compute_dssp.html) reduces H/G/I to helix, E/B to extended, and other assigned states to C. Fractions use all residue-frame assignments. Pick a cell for that site's count. The algorithm uses its own backbone hydrogen-bond model. |
| Ramachandran | Signed φ = C(previous)–N–CA–C and ψ = N–CA–C–N(next), in degrees. Each point has both angles, so the first and last residues are absent. Collinear torsions are rejected. No empirical allowed regions or structure grades are assigned. |
| Backbone scan | Enumerates explicit backbone N–H donors and backbone O acceptors, excluding OXT, same residue and immediate neighbors. Each attached hydrogen is a separate candidate. N-centered minimum images, N–O strictly below 0.35 nm and N–H–O strictly above 150° by default. Reports triples observed at least once, sorted by occupancy. No side-chain, solvent, protonation or lifetime inference. |

### Recorded checks

- The mean accessible area was 49.15352 nm² at 960 points and 49.13919 nm²
  at 1,920. The largest frame difference was 0.17374 nm² (rounded up).
  For frame 0, independent NumPy sampling with 4,096 rotated sphere points
  and the same radii gave 48.75889 nm², versus 48.73095 and 48.75559 nm².
- Frame 0 had 18 H, 26 E and 32 C assignments. Across all frames,
  [MDAnalysis 2.11.0 DSSP](https://docs.mdanalysis.org/stable/documentation_pages/analysis/dssp.html)
  using the same whole N, CA, C and O coordinates in Å with proline donors
  masked agreed on 2,307/2,356 assignments (97.92%). The two implementations
  differ on 49 assignments. The interface displays MDTraj's calls consistently.
- Comparing 2,294 φ/ψ pairs with MDAnalysis dihedrals on the same frames,
  the maximum circular differences were below 0.000012° and 0.000014°,
  respectively. The first pair was Gln2 at −84.52931° and 137.84473°.
- Independent vectorized minimum-image distances and angles confirmed all
  901 positive triple-frame events in 46 distinct triples. The previously
  selected Lys27–Ile23 triple matched the same 28 frames. None of the
  detected triples persisted across all 31 frames.

These are checks of numerical implementation on a short startup trajectory.
The model, sampling limits and minimization warning above still apply.

## Protein and ligand in one PDB

Open **Analyze → Data source → BRD4 + JQ1 · 3MXF example**. This is a
static X-ray structure at 0.16 nm resolution. The bundled
[3MXF coordinates and attribution](../src/kidepolku/data/ATTRIBUTION.md#proteinligand-example--pdb-3mxf)
are also available in Python without optional packages or network access.

```python
from kidepolku import ProteinComplex, nm

model = ProteinComplex.example()
pocket = model.binding_pocket(within=0.40 * nm)
print(len(pocket.residues), len(pocket.contacts))
for pair in pocket.contacts[:3]:
    print(pair.protein.residue, pair.protein.name, pair.ligand.name, pair.distance)
print(pocket.provenance)
```

For another file, inspect `ProteinComplex.options(path.read_bytes())` with
a local `pathlib.Path`. It returns candidate residue keys and the shared
alternate labels. For this file use
`ProteinComplex.open(path, ligand="A:1", altloc="A")`. Omit `altloc` on
unlabelled structures. Installed Studio lists the same choices under
**Protein + ligand · PDB**. Solvents and additives can appear in the list.
Check the chemical name and residue key before choosing. A shared label
is an explicit selection convention, not evidence that separate
disordered sites are correlated. The example uses A at residues 51, 72,
103 and 127 and includes partial occupancies without weighting.

- **Pocket** shows the selected ligand and residues with at least one
  heavy-atom pair at or below the cutoff. The blue sticks are visual
  guides within one residue (above 0.09 nm through 0.175 nm or 0.195 nm
  for sulfur). Ligand sticks use only intra-residue CONECT records,
  ignoring multiplicity. Missing links remain missing. Sticks do not
  enter the distance calculation.
- **Surface** focuses on the ligand with the protein's translucent
  solvent-excluded surface. **Protein** fits the complex in the frame.
  These 3Dmol.js meshes are visual approximations. They exclude the ligand
  when drawing the protein. Do not read electrostatic potentials, measured
  areas or cavity volumes from their colors or outlines.
- **Contact map** lists the closest distance for each residue and ligand
  atom in nm. A dot means no pair in range. Select a cell or residue to
  highlight the pair and use **Inspect atom pair** for other pairs.
  The list and CSV contain distances even without WebGL. CSV lists
  every pair in the current filter. JSON includes all selected heavy coordinates,
  site identities, occupancies, ligand links, settings and the input SHA-256.

### Inspect interactions

Use **N/O pairs** or **C–C pairs** to narrow the contact map. The original
3MXF PDB has no H coordinates. Changing **Hydrogen source** to **Modelled
H · pH 7** enables a separate screen with the saved isolated protein model.
Select **H-bond candidates** and **Focus pair**. Examine both hydrogens
and export **Geometry CSV** to retain failed angles alongside passing ones.
**Analysis JSON** records the filter, H source and tested triples.
See [interaction analysis](INTERACTIONS.md) for the criteria, Python API,
checks and limitations on local PDB files.

### Limits and checks

Use a single legacy PDB model (up to 4 MiB), one protein chain of standard
amino acids with N, CA, C and O in each residue, and one carbon-containing
HETATM residue. Use unique positive serials and explicit elements. Protein
and ligand limits are 4,000 and 2–100 heavy sites respectively. The
supported heavy elements are C, N, O, S, P, F, Cl, Br, I, B and Se.
Unresolved alternate labels, zero-occupancy selected atoms and coincident
selected sites are refused. No symmetry mates or assembly expansion,
periodic images, water bridges, extra ligands, missing atom repair or
automatic hydrogen placement. A single chain can miss contacts from other subunits.

Distances use the deposited Cartesian coordinates at 0.0001 nm precision.
For each protein–ligand pair compute the Euclidean distance and include
equality at the cutoff. Sort by distance then protein and ligand serial.
Python accepts a positive cutoff through 1 nm. Studio computes up to 0.60 nm
and filters those pairs from 0.20 to 0.60 nm in 0.01 nm steps. A report
with over 50,000 pairs is refused. Repeated decimal places help compare
calculations on the same input and do not imply experimental accuracy.

| Cutoff (nm) | Residues | Atom pairs in 3MXF, altloc A |
| ---: | ---: | ---: |
| 0.30 | 0 | 0 |
| 0.35 | 2 | 3 |
| 0.40 | 10 | 47 |
| 0.45 | 14 | 126 |
| 0.60 | 19 | 508 |

The selected protein has 1,059 heavy sites and JQ1 has 31. The closest
pair is Asn140 ND2 (#854) to JQ1 NAP (#1091), 0.314852378108 nm.
[Regression checks](../tests/test_binding_pocket.py) include an exact
3–4–5 Å boundary, an empty neighbourhood, a second copy of the ligand and
both alternate selections. MDAnalysis 2.11.0 read the same PDB independently.
At 0.35, 0.40, 0.45 and 0.60 nm the pair IDs agreed for both labels. The
maximum absolute distance difference was below 0.000000224 nm.

The ligand defines the region examined. This cannot find unoccupied
pockets, predict poses or establish bond types, affinity or drug efficacy.
