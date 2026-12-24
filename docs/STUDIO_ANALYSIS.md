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

Time-series means include every saved sample. Studio uses `diagnose()`
without automatic discard. It compares half means with twice the combined
correlation-corrected standard error. Drift, unresolved correlations,
constant values, fewer than 100 samples or fewer than 20 effective samples
in the full window or either half can prevent an uncertainty estimate.
**Withheld** means no reliable SEM is reported. The diagnostic cannot prove
physical equilibration. Diffusion can increase RMSD even in a stationary fluid.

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
