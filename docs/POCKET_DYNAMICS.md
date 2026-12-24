# Pocket dynamics in OpenMM

Use **Protein–ligand → Pocket dynamics** to examine early motion around
a ligand. The recorded BRD4–JQ1 example works offline. The ten tools
share a selection, protein fit, unit convention and replica checks.
They describe geometry. They do not measure free energy, residence time,
a biological effect or the volume accessible to a ligand.

## Use saved simulations

The [three-start control](COMPLEX_MD.md#three-start-brd4jq1-control)
describes the local OpenMM inputs, required extras and directories.
Keep the original SDF, topology, trajectories, image counters, native
systems and manifests. Reading an existing trajectory starts no simulation.

```python
from kidepolku import ComplexRun, compare_pocket_dynamics

seeds = (42, 142, 242)
starts = [ComplexRun.open(f"start{s}") for s in seeds]
runs = [ComplexRun.open(f"eq{s}") for s in seeds]
single = runs[0].pocket_dynamics()
print(single["view"]["residues"])
print(single["tools"]["ca_rmsf"])
print(single["stages"][-1]["metrics"]["ca_rmsf"][0])

report = compare_pocket_dynamics(*runs, startups=starts)
for stage in report["comparisons"]:
    for row in stage["metrics"]["ca_rmsf"]:
        print(stage["ensemble"], row["sites"], row["mean"], row["sem"], "nm")
```

For the initial startups alone use `compare_pocket_dynamics(*starts)`.
For conditioning supply the matching parents in run order. Single runs
have no between-run uncertainty. The local readers expect verified
Kidepolku complex runs. A later NPT extension has no step-zero frame.

### Selection and reference

1. Reopen the record, check its files and reconstruct continuous
   coordinates with the writer's image counters and box lengths.
   Check heavy-atom distances, total contacts and ligand pose RMSD
   against the saved OpenMM samples. Do not select a new periodic
   copy of the partner in each frame.
2. Select the six closest protein residues at step zero of the lowest
   startup seed by minimum heavy-atom distance to the ligand. Break
   distance ties by residue label. Keep exactly these identities in
   every frame and every replica. A single run uses its own initial
   selection. Check the recorded selection before comparing reports.
   Changing the lowest seed or the starting structure can change it.
   The six residues are a local sample of the environment.
3. Fit each frame to that run's own step zero using all protein Cα
   sites, equal weights and a proper Kabsch rotation. Keep the same
   reference through NVT and NPT. For a startup it follows minimization.
   For conditioning it corresponds to the end of the matched startup.
   Use unrounded coordinates for every measurement. Only the displayed
   coordinates are rounded to 0.00001 nm.
4. Calculate each phase separately, retaining the initial sample where
   present. Phase means and fluctuations include every saved frame.
   The common protein fit can induce apparent correlated motion.

## Read the measurements

| Tool and Python key | Timeline | Phase summary |
| --- | --- | --- |
| Cα RMSF · `ca_rmsf` | Distance to the Cα phase mean position | Root mean square (RMS) of these distances in nm |
| Side-chain RMSF · `sidechain_rmsf` | RMS distance of the heavy side-chain atoms from their individual phase means | RMS over atoms and frames in nm, including local backbone motion |
| Backbone RMSD · `backbone_rmsd` | RMS displacement of N, CA, C and O from step zero without another fit | Mean frame RMSD in nm |
| Side-chain χ1 shift · `chi1_shift` | Absolute shortest angular difference from step zero, 0–180° | Mean absolute shift in degrees. Details retain signed torsions |
| Minimum ligand distance · `ligand_distance` | Nearest heavy-atom distance per residue with the winning serials | Mean of frame minima in nm |
| Ligand contact retention · `contact_retention` | Fraction of this run's step-zero atom pairs still or again within 0.40 nm | Mean of these fractions, displayed as a percentage |
| Longest ligand contact run · `contact_streak` | Consecutive saved frames with any heavy-atom contact within 0.40 nm | Maximum streak in frames with episode indices, sample spans in ps and boundary flags |
| Cα pair distance fluctuations · `pair_distance_sd` | Distance of the two Cα sites | Population standard deviation in nm. Details include mean and initial distance |
| Cα dynamic cross-correlation · `correlation` | Phase statistic only | Sum of simultaneous displacement dot products about each phase mean, divided by the product of the two norms over all frames, in [−1, 1] |
| Pocket Cα radius of gyration · `radius_of_gyration` | RMS distance of the selected Cα sites from their instantaneous geometric centre | Mean radius in nm, with equal weights |

Both contact tests include the cutoff. The atom pair may change during
a streak. Streaks reset between phases. The retention denominator is
fixed within each run and can differ between runs. Consult the exported
reference pairs. A missing reference contact set, stationary site in a
correlation, absent side chain or ambiguous torsion yields an unavailable
measurement with an explanation. χ1 uses N–CA–CB–CG, with CG1 for Ile/Val,
OG for Ser, OG1 for Thr and SG for Cys. A degenerate frame prevents a
phase mean for that torsion. A correlation has no per-frame value.

### Comparisons

Apply the [replica checks](COMPLEX_MD.md#which-runs-can-be-compared)
before analysis. Compare corresponding sites at matching phase clocks.
Give each run's summary equal weight. The between-run SEM uses the
sample standard deviation divided by the square root of the number
of runs. The 95% Student interval uses one fewer degree of freedom
than runs and can extend beyond physical bounds. Equal values leave
the interval unresolved. If any run lacks a value for a row the
combined estimate for that row is unavailable. Individual results
remain visible. Three short runs give fragile estimates.

## Numerical check

We reused the saved startup for seed 42, prepared fresh startups for
142 and 242 and recorded three new conditioning runs using OpenMM 8.6.1
CPU. Each system had 20,775 sites. The protein fit used 127 Cα sites and
the ligand had 31 heavy atoms. The target was 300 K with 1 fs steps.
There were 21 frames per 200-step startup. Conditioning used 250 NVT
and 1,000 NPT steps at 1 bar in NPT, saving every 25 fs. Each run has
11 NVT and 40 NPT samples. Each preparation had a minimization pass at
its iteration cap. This control is too short to establish equilibration.

The bundled conditioning comparison uses A:ASN99, A:PRO41, A:LEU51,
A:TRP40, A:PHE42 and A:VAL46. These are prepared system labels. Its
protocol SHA-256 is
`ecde66a20785bb9e82fc2b1d8f38e52524a9a83265aed88ea0bfcd64ce9aced0`.

| Example NPT row | Across-run mean ± SEM |
| --- | ---: |
| A:ASN99 Cα RMSF | 0.02780 ± 0.00519 nm |
| A:ASN99 side-chain RMSF | 0.03318 ± 0.00249 nm |
| A:ASN99 backbone RMSD | 0.05392 ± 0.00669 nm |
| A:ASN99 χ1 shift | 9.59 ± 0.80° |
| A:ASN99 minimum ligand distance | 0.27464 ± 0.00052 nm |
| A:ASN99 contact retention | 96.88% ± 1.80 percentage points |
| A:ASN99 longest contact run | 40 of 40 frames in each run, both boundaries reached |
| A:ASN99 and A:LEU51 Cα distance fluctuation | 0.02120 ± 0.00199 nm |
| A:ASN99 and A:LEU51 correlation | −0.437 ± 0.040 |
| Selected Cα radius of gyration | 0.72196 ± 0.00327 nm |

Reversing input order kept the selection and aggregate results.
An independent MDAnalysis 2.11.0 read used the same saved image counters
and box lengths, SciPy vector alignment, NumPy statistics and MDAnalysis
dihedrals. Across 63 startup and 153 conditioning frames, 657 per-run
summaries agreed within 1.14 × 10⁻⁷ nm for lengths, 0.000173° for angular
shifts, 0.00000687 for correlations and 1.12 × 10⁻¹⁶ for fractions.
Longest streaks matched exactly. An independent check of 854 aggregate
values agreed within 1.60 × 10⁻¹⁴ in the corresponding units.

## Maintaining the tools in parallel

Each [project agent](../.codex/agents) owns one measurement module
and its focused test. These are on-demand [Codex agent profiles](https://learn.chatgpt.com/docs/agent-configuration/subagents).
Use them in batches within the available session capacity. For example,
ask Codex to use `ca_flexibility` and `sidechain_motion` to audit the two
RMSF definitions with separate controls. A lead reviews the shared
`Window` and `Row` contract, handles UI integration and runs the full
suite. The scientific calculations themselves run locally in Python
without calling an AI agent.
