# Independent neon pressure study · Stage 4e

**Status.** The local observations below are scaled validation runs. No
full-size 100 ps replica has completed. The author’s ten initial liquid
configurations are unavailable. We generated new disordered starts.
The evidence supports a pressure measurement workflow and an instantaneous
Ne₃ effect. Equilibrium agreement with the article is unresolved.

## Run one measurement

See the [English](LANGUAGE_GUIDE.md) and [Arabic](LANGUAGE_GUIDE_AR.md)
examples. With local LAMMPS and Kidepolku installed, start with P10.

```bash
python examples/neon_pressure.py --pilot P10 --output pilot
```

Choose a fresh output directory for each study. Use P05, P15.654 or P25
for the other densities. With the verified original [plugin](NEON_M3.md),
the following commands check the 2,400-atom P10 matched starts and the
last saved M1 pilot frame, respectively. Neither is a production estimate.

```bash
export KIDEPOLKU_NEON_PLUGIN=/absolute/path/to/plugin
python examples/neon_pressure.py --check-models --output paired
python examples/neon_snapshot.py pilot/P10-M1-r1 p10-static
```

The Python entry point for one full independent M3 replica is shown
below. Calling the function launches 200,000 steps. Review the cost first.

```python
from kidepolku import LAMMPS, NeonLiquid, g_per_cm3, ps


def measure_m3(plugin_dir):
    liquid = NeonLiquid(
        density=1.20894944082 * g_per_cm3, atoms=4000, seed=941038, three_body=True
    )
    return liquid.measure_pressure(
        backend=LAMMPS(neon_plugin=plugin_dir),
        equilibration=50 * ps,
        window=50 * ps,
        block_samples=100,
    )
```

Use `three_body=False` for M1. Inspect a full-size input without launching
LAMMPS by passing a `NeonLiquid` instance to the following function.

```python
def inspect_inputs(liquid):
    backend = LAMMPS(
        thermo_every=100,
        dump_every=200000,
        velocities=True,
        monitor_minimum=True,
        equilibration_fraction=0.5,
    )
    return backend.prepare(liquid.simulation(), 200000).directory
```

M3 requires a side greater than 40 Å, M1 greater than 30 Å. The helper
is scoped to the near-article density range 1.18–1.28 g/cm³.

## Protocol and provenance

The [article](https://doi.org/10.1016/j.molliq.2026.129940), Tables 5 and 8,
[reviewer package](https://doi.org/10.5281/zenodo.22110423) and
[audit](NEON_BENCHMARK_AUDIT.md#physical-contract) supply the model and
state definitions. See [NOTICE](../NOTICE) for O. Elafifi’s CC BY 4.0
data attribution and external plugin terms. We did not refit either
potential. The [M1 discontinuity](NEON_M1.md#source-defect-and-limits)
and warning about three table forces remain.

- Natural neutral neon, 20.1797 g/mol. For a requested mass density ρ in
  g/cm³, use a periodic cube with volume in Å³ equal to
  `N × 20.1797 × 1.66053906660 / ρ`. Check the realized density from
  atom count and trajectory cell bounds. Density is fixed, pressure is
  measured. No barostat is used.
- We sample initial coordinates uniformly in the cube with a seeded Python
  RNG. A periodic cell list finds close pairs. Each site moves outward by
  0.55 times the distance deficit relative to 2.96 Å. Stop when a sweep
  sees no separation below 2.95 Å or reject after 160 sweeps. These are
  packing choices, not physical coefficients or an equilibrium test.
  The original protocol rescaled five previously prepared liquids per
  model. New starts may have excess short-range order, transient heating
  or cooling, different pressure drift and a different phase history.
- The independent array uses `930001 + 10000 i + 1000 m + 37 r` for
  both the Python packing seed and the LAMMPS Gaussian velocity seed.
  State indices for P05, P10, P15.654 and P25 are 0, 1, 3 and 2.
  Model indices are 0 for M1 and 1 for M3. Replicas run from 1 to 5.
  The original velocity formula starts at 730001. Our offset is a design
  choice for distinct draws. The local M1 pilots use r = 1. The matched
  dynamics diagnostic deliberately shares seed 941038 between models.
  Pilot results are excluded from the full-size estimator.
- Use one continuous Nosé–Hoover NVT run at 30.26 K, 100 fs damping,
  0.5 fs timestep and initial linear momentum removal. The pressure
  window follows the discarded portion without resetting velocities or
  the thermostat. There is no subsequent NVE or transport analysis.
- `system.data`, the verified table and `in.lammps` remain visible.
  `minimum.dat` records the closest distance used by the 1.21 Å halt
  at every step including zero. The measurement requires a complete
  finite distance stream and zero dangerous neighbor builds.
  `stress.dat` and `log.lammps` record every 100 steps (50 fs).
  [Stage 4d checks](NEON_STRESS.md) cover the individual tensor sectors
  and scalar pressure. `trajectory.dump` retains endpoint positions and
  velocities. `provenance.json` includes the input geometry, seed,
  settings and hashes. `pressure.json` links the same hashes with the
  protocol, time window, measured density, temperature and minimum distance.

## Pressure estimator

Use `result.pressure` for the mean of (Pxx + Pyy + Pzz)/3 in MPa,
including **both** window endpoints. Convert LAMMPS atm by 0.101325.
The ordinary `result.run.pressure` follows the pre-existing thermo
estimator, which excludes its left endpoint. It can therefore differ.

For one trace, `result.standard_error` is the sample standard deviation
of non-overlapping block means divided by the square root of the block
count. For equal blocks we omit the left endpoint and any incomplete tail
from the SE only. Fewer than five varying blocks or 50 usable observations
gives a warning and no SE. We did not verify independence. Short blocks
can underestimate long-time fluctuations, and transient drift can bias
the means. For the article comparison use the **across-replica** SEM
of five independent trajectory means, never an average of block errors.

## Scaled validation results

LAMMPS 22 Jul 2025 Update 4 ran locally with one rank and one thread
per process. Each M1 pilot used 1,100 atoms and 7,000 integration steps
(3.5 ps), discarding 1 ps and measuring the final 2.5 ps. There were
71 tensor samples, 51 in the inclusive window and five blocks of ten
for the SE. The [raw pilot series](NEON_PRESSURE_PILOT.csv) includes
the discarded portion. Loop times are elapsed seconds reported by
LAMMPS and include local CPU contention.

| State | Density g/cm³ | Side Å | Window mean K | Run minimum Å | Loop s |
|---|---:|---:|---:|---:|---:|
| P05 | 1.18072682895 | 31.487319 | 30.2432 | 2.49579 | 219.189 |
| P10 | 1.20894944082 | 31.240366 | 30.1254 | 2.50309 | 199.665 |
| P15.654 | 1.235686235784 | 31.013403 | 30.2423 | 2.52349 | 269.084 |
| P25 | 1.27228230127 | 30.713148 | 30.3318 | 2.48971 | 278.934 |

The mean temperature is a thermostat diagnostic. It does not show
structural equilibration. For example, P05's first and last 0.5 ps
pressure blocks were +3.889 and −2.514 MPa. P25 fell from +19.744 to
+14.311 MPa between its first and last blocks. Shortening a trajectory
changes relaxation and sampling error. Decreasing the cell size also
changes finite-size effects. The sign of the resulting bias is unknown.

### Pilot versus published values

All pressures in MPa. Δ is pilot minus published mean. The pilot ± is
a provisional block SE. The article ± is the published replica SEM.
A dash means no eligible dynamical estimate.

| State | Reference | M1 pilot | M1 article | Δ M1 | M3 pilot mean | M3 article | Δ M3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| P05 | 5.000000 | -0.136 ± 1.242 | -0.617 ± 0.063 | +0.481 | — | 5.819 ± 0.086 | — |
| P10 | 10.000000 | 5.505 ± 0.914 | 3.702 ± 0.028 | +1.803 | — | 10.900 ± 0.055 | — |
| P15.654 | 15.653985 | 11.276 ± 0.876 | 8.694 ± 0.011 | +2.582 | — | 16.586 ± 0.096 | — |
| P25 | 25.000000 | 18.394 ± 1.321 | 17.003 ± 0.043 | +1.391 | — | 25.875 ± 0.041 | — |

Against the four reference pressures (using 15.6539853312 MPa for the
anchor), the scaled M1 RMSE is **5.22956 MPa**. It is the square root
of the mean squared deviations of the four unrounded pilot means.
The published M1 and M3 RMSEs are 6.775 and 0.882 MPa. The independent
full-size RMSEs and the scaled M3 RMSE remain unavailable.

### P10 paired dynamics and four static checks

At P10 we also integrated 2,400 sites for 100 steps per model in a
40.518712 Å cube. The two initial dumps match in coordinates and
velocities for every atom. Each model used the same target temperature,
seed and timestep. LAMMPS reported zero dangerous builds.

| Time fs | M1 K | M3 K | M1 MPa | M3 MPa | M3 − M1 MPa | Direct Ne₃ MPa |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 30.2600 | 30.2600 | 28.500229 | 38.655400 | +10.155171 | +10.155171 |
| 50 | 26.9505 | 26.9381 | 38.681667 | 48.802268 | +10.120602 | +10.213077 |

Minimum separations were 2.673934 Å (M1) and 2.673866 Å (M3).
The corresponding LAMMPS loop times were 6.14339 s and 957.475 s.
M3 pressure was higher at both observations. Once the trajectories
separate, the difference includes a change in kinetic and pair pressure.
Both temperatures fell during this transient. Two samples per model
cannot give an equilibrium mean or block SE. The run issued a short-data
warning as expected.

The separate static check uses each pilot's final M1 configuration and
velocities. Its original side is too short for the 20 Å M3 radius.
Tile it 2 × 2 × 2 with LAMMPS `replicate`, then use `run 0` on 8,800
periodic sites. The repeated images carry no new independent information.
All six kinetic-plus-pair tensor entries together recover the original M1
tensor to within 10⁻⁸ MPa after removing the direct Ne₃ contribution.
The sum of velocity products per volume is unchanged. The reported kinetic
temperature can change slightly because of the finite-count degrees of
freedom correction. No repeated cell is integrated.

| State | M1 endpoint MPa | Static M3 MPa | Direct Ne₃ MPa |
|---|---:|---:|---:|
| P05 | -3.418260 | 5.105016 | +8.523277 |
| P10 | 3.362522 | 12.644957 | +9.282436 |
| P15.654 | 10.847528 | 20.900150 | +10.052622 |
| P25 | 15.933192 | 27.033405 | +11.100213 |

The direct contribution is positive on these frames. M3 relaxation also
changes kinetic and pair terms. A single-frame difference cannot establish
the equilibrium contrast or provide a replica uncertainty.

## Article Check

Apply the owner's grades to comparable evidence. Grade 1 means agreement
within combined uncertainty. Grade 2 means partial agreement, identifying
the matching and differing results. Grade 3 means the published inputs
are insufficient for an exact rerun. Grade 4 requires an evidenced conflict
between sources or a comparable rerun and the article. The scaled checks
above are excluded from grading.

| State | Exact author-file rerun | Independent full-size verdict |
|---|---|---|
| P05 | 3 | Pending |
| P10 | 3 | Pending |
| P15.654 | 3 | Pending |
| P25 | 3 | Pending |

Grade 3 applies only to reconstructing the original starts. The missing
inputs at each density are the five M1 `final.data` and five M3
`equilibrated.data` base liquids listed by `metadata/base_liquids.sha256`.
This does not prevent independent preparation. The independent campaign
has no verdict yet. Neither a mismatch nor agreement can be inferred from
these pilots. No published uncertainty was used to select parameters.

## Runtime and remaining work on Roihu

Before launching the pilots we timed 4,000-site FCC test inputs near P10
for cost estimation only. We observed 3.44789 s for 50 M1 steps and
33.8559 s for three M3 steps, excluding setup. The benchmark was not
a disordered liquid. A first-order serial projection for 20 runs per model
at 200,000 steps each is about **12,616 core-hours** (526 days on one core).
A single M3 replica projects to about 627 core-hours. Ideal division by 96
would give 6.53 hours for that replica, before communication and load
imbalance. This is neither a measured scaling result nor a CSC billing
estimate. No full-size production job was launched.

## Roihu benchmark

**Preparation only. No CSC result or submission.** Follow the
[Arabic transfer, module, submission and return instructions](NEON_ROIHU_AR.md).
Run the [benchmark job](../examples/neon_roihu.sbatch) from the checkout.
It uses the [fixed P10 driver](../examples/neon_roihu.py) directly from source,
one node, one thread per MPI rank and one job per requested rank count.
Use 1 as the baseline and choose from 8, 32 and 64. Use the same CPU
node type, modules and binary for the comparison. Record any differences.
The [CSC partitions](https://docs.csc.fi/supercomputing/running/batch-job-partitions/)
allow a short compatibility check on `test`. Use `small` for timing.

1. With the environment in the Arabic guide, first run only the one-step
   check, for example on 8 ranks using `--partition=test --time=00:15:00`
   and `--probe-only` after the script name. Do not submit subsequent jobs
   unless this passes. The external [original plugin](NEON_M3.md) needs
   compatible MPI and LAMMPS libraries. The site module is unverified.
2. Every timing job repeats the M3 check on **its own ranks**. Verify the
   plugin and parameter hashes, load both required styles, check energy and
   tensor closure, the MPI grid product, loop rank count, atom and step
   counts, finite timing, complete minimum distances and zero dangerous
   builds. The step-zero Ne₃ pressure must match the one-rank reference
   below within 0.000001 MPa. This is a fixed-start regression tolerance,
   not an uncertainty. MPI task failures stop the step. The probe launcher
   times out after 600 s with 30 s grace. A failed check exits nonzero
   before either timing. Inspect the Slurm log and `results/FAILED.txt`
   if present. A killed job may leave only partial files.
3. Only a passing probe enables M1 followed by M3 for 2,000 steps each.
   Each case regenerates the same 4,000-atom P10 start (1.20894944082 g/cm³,
   seed 941038). Use the 30.26 K NVT settings above, 0.5 fs timestep,
   100-step tensor stride, endpoint dumps and the 1.21 Å guard at every
   step. The probe samples every step. These 1 ps timings cannot estimate
   equilibrium pressure. A short-series warning is expected.
4. Save the job log and unique result directory. Each case retains the
   LAMMPS input, data, logs, stress, trajectory, minimum distances,
   provenance and `timing.json`. A successful pair writes `complete`.
   Use `--summarize` with the completed result directories, including
   the one-rank baseline. It checks the input, data and log hashes and
   compares the initial energy and pressure across jobs. A failure or
   inconsistent start needs investigation before interpreting speedup.
   This checks one configuration, not parallel force correctness at all
   separations. Only compare like-for-like builds.

### Cost and decision rule

For model m and rank count r use the LAMMPS loop seconds L and elapsed
seconds W from case setup through parsing, excluding the separate probe.
Model speedup is L(1)/L(r). A 200,000-step replica has 100 timing blocks.
Count startup once and include a 25% contingency for density, load and I/O.

- Padded hours per replica H = 1.25 × (W + 99 L) / 3600.
- Campaign core-hours C = 20 × r × (H for M1 + H for M3).
- **HOLD** unless the probe and timed cases pass, M3 speeds up relative
  to one rank, C ≤ **20,000 core-hours** and each H < 24 hours. The cap
  is a proposed planning budget for all 40 runs together, excluding the
  benchmarks. It is not a CSC allocation or billing-unit conversion.
- **REVIEW** means a parallel count passes this numerical screen.
  Check the real allocation, memory charges, wall limits and consistency
  of timings before deciding. Choose the lowest core-hour feasible count.
  Repeat borderline timings. If none qualifies, stop. The benchmark
  cannot submit or chain the campaign.

At the earlier local FCC rates, perfect parallel scaling would preserve
12,616 core-hours before contingency. At 80% efficiency and equal per-core
performance on Roihu, the padded estimate is about 19,712 core-hours.
At 50% it is about 31,540. The first case at 64 ranks gives roughly
15.3 hours for an M3 replica, ignoring setup. Faster wall time alone
does not ensure affordable core-hours. Replace these assumptions with
measured Roihu timings.

### Local P10 checks

For the disordered P10 start, LAMMPS 22 Jul 2025 Update 4 ran the
single-rank M3 probe. Initial total pressure was 37.770799802 MPa,
with direct Ne₃ pressure 10.0900553092 MPa (the trace of the two Ne₃
sectors divided by three). The minimum separation was 2.951626 Å.
The measured one-step loop took 12.3057 s, 28.981 s including setup.
The SHA-256 of the two-row probe stress stream is
`5f943ece672ec81c1a69afb23b80a9b763723819e73010e37249e6a6f1e74247`.
A second local run used stand-ins for the module command and launcher
with the real serial engine. No multi-rank claim follows from either.
The local M1 timing completed 2,000 steps in 205.106 s of loop time
(209.402 s elapsed), with minimum separation 2.508401 Å. There is no
2,000-step M3 baseline or measured MPI speedup yet.

### Full campaign after separate review

All 40 full trajectories remain. The [Slurm array](../examples/neon_pressure.sbatch)
defaults to 96 ranks with at most two jobs in flight. Override that
untested default with a reviewed rank count from the benchmark.
It assumes a Roihu CPU environment with GCC 15.2.0, Open MPI 5.0.10,
an MPI-compatible LAMMPS with PLUGIN, and the original external plugin
on shared storage. See [CSC job scripts](https://docs.csc.fi/supercomputing/running/creating-job-scripts-roihu/)
and [LAMMPS at CSC](https://docs.csc.fi/apps/lammps/). Use a Python 3.11+
environment with this checkout installed. Supply absolute paths. The
site's default engine may have a different ABI. A local single-rank
success does not validate distributed execution.

From the checkout on Roihu, set the following values for your allocation.
Choose a new shared scratch directory. Test a short MPI job with the
compatible binary and verify the site time limit before launching the array.

```bash
export KIDEPOLKU_PYTHON=/absolute/path/to/venv/bin/python
export KIDEPOLKU_LMP=/absolute/path/to/compatible/lmp
export KIDEPOLKU_NEON_PLUGIN=/absolute/path/to/plugin
export KIDEPOLKU_OUTPUT=/absolute/path/to/new/scratch/neon
sbatch --account="$CSC_PROJECT" --ntasks="${REVIEWED_RANKS:?Review timings first}" examples/neon_pressure.sbatch
```

Set `CSC_PROJECT` to the billing account before submission. The 24-hour
request is provisional. Monitor performance and adjust resources before
committing the full budget. Tasks 0–9, 10–19, 20–29 and 30–39 correspond
to P05, P10, P15.654 and P25. The first five in each group are M1.

After all tasks finish, run

```bash
"$KIDEPOLKU_PYTHON" examples/neon_pressure.py --summarize --output "$KIDEPOLKU_OUTPUT"
```

The summary requires all 40 measurements, checks their contracts and
selected hashes, rereads pressure traces, computes the final 50 ps means
(steps 100000–200000 inclusive, 1001 rows), the five-replica SEM, differences,
combined SE by quadrature and the two four-state RMSEs. For each state the
CLI reports an Article Check **candidate**. A model matches when
`abs(mean − published) ≤ sqrt(SEM² + published_SEM²)` using the rounded
article values above. This one-SE screen is not a significance test.
Both matching gives candidate 1, just one gives candidate 2 with the
matching model named, and neither gives candidate 4. Use the printed
deltas and uncertainties as numerical evidence. Check temperature,
pressure stationarity, phase and replica independence before assigning
a verdict. Missing runs stop the summary. A failed task needs review
and a fresh replica directory.

## Raw stress identities

SHA-256 of the directly measured streams. The static files contain one row.

| State | M1 pilot | Static M3 |
|---|---|---|
| P05 | `8e334e433ffc9852b0500bb7fd87ef2af3694f632a6303710edf009b3deb04aa` | `28de967f6b3cba6a40879dbc3dc5482e17e4a96740da818f10382192d184563f` |
| P10 | `3b3dd70ba5f12ce7313c8dd3e862ff2e6000e472ba2ef0e2e598a6c3e76731d9` | `dbcc7fe10276942ce885f5456942dbf6590461ab6a60fa1ac64110712b230871` |
| P15.654 | `1449076be7f272c2a50808766218d3298384cd19452fb1f32f85185367e65378` | `82c2b997663d81d4adc72b5ba4ee938d37c6b8464e6c46274fe7ba9c30bfe828` |
| P25 | `45efb0224ad2c3613a1295c057491ef13887508f4468bb9e9fbcc309addd3bcf` | `4d8b827c0b0a7de8f673835cdd8c88d6814cbc3507b4c07035cfed115d797123` |

For the paired 2,400-site P10 dynamics, the stress SHA-256 values were

- M1 `2d7256e4950603979c8a6f3d689520801d086828b10edb13e007b1452a6a659c`
- M3 `b54959eb41065821dacfdd066b9e472a8ea7c557913967d2d3ae1c66c315905c`
