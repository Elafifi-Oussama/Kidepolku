# Stage 4b · A two-atom check of neon M1

Use the [English](LANGUAGE_GUIDE.md) or [Arabic](LANGUAGE_GUIDE_AR.md)
`neon_pair()` example. The pair methods work offline without an engine.
Local dynamics require LAMMPS with table, pair/local, reduce and halt
support. OpenMM and GROMACS reject M1 before launch. The only supported
ensemble here is NVT at 30.26 K. See [Stage 4c](NEON_M3.md) for the
optional Ne₃ overlay. See [Stage 4d](NEON_STRESS.md) for tensor sampling.
This test cannot establish the article's liquid pressure or viscosity.

## Identity and reuse

The owner supplied the original data from Oussama Elafifi's
[Zenodo 2.0.0-reviewer](https://doi.org/10.5281/zenodo.22110423).
The included [attribution](../src/kidepolku/data/ATTRIBUTION.md) covers the
unchanged numerical table under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The package contains no code from that deposit. The owner identified
the archive. We checked the extracted bytes against the independent
[Stage 4a audit](NEON_BENCHMARK_AUDIT.md) and campaign manifests.

- `Ne_Hellmann2021_FH2_T30.2600K.table`, 4,351,509 bytes
- SHA-256 `639dc514efc7b966239b6bc0a4b58b9a6831d95d11e40b646287c07b7acbabc5`
- The source is [Hellmann et al. (2021)](https://doi.org/10.1063/5.0047999)
  with the ℏ² correction already applied at fixed temperature per
  [Elafifi (2026), Eq. 3](https://doi.org/10.1016/j.molliq.2026.129940).
  The file header gives 20.1797 u per site (20.1797 g/mol) and 30.26 K.
  No fitting, second correction or LJ substitution is applied. The audit
  provides no isolated-pair energies or forces to use as an independent
  analytic reference. These checks verify the supplied numerical model.

## File and evaluation contract

The two comment lines precede section `HELLMANN2021_FH2`, the header
`N 60000 R 0.900000000000 15.000000000000`, a blank line and 60,000
rows. Load verifies the byte count, digest, header, indices and radial grid.

| Column | Meaning |
|---|---|
| 1 | Integer index i from 1 through 60,000 |
| 2 | Radius in Å, displayed to finite precision |
| 3 | Pair energy U in kcal/mol |
| 4 | Radial force F = −dU/dr in kcal/(mol Å), positive for repulsion |

The R header defines rᵢ = 0.9 + (i−1)h Å with h = 14.1/59,999 ≈
0.000235003916731946 Å. Printed coordinates agree within 5.1 × 10⁻¹² Å.
Use 4.184 kJ per thermochemical kcal and 0.1 nm per Å, giving factors
4.184 and 41.84 for energy and force in kJ/mol and kJ/(mol nm).
The header specifies switching over 13.5–15 Å. Both columns reach zero at
15 Å. The generating switch polynomial and any earlier additive offset
cannot be identified from the header. No extra shift, switch or tail is added.

**Core.** The immutable table is loaded only when constructing the model.
On each smooth interval, cubic Hermite interpolation in r uses U and endpoint
slopes −F. The derivative of that same polynomial supplies force. The
methods reject distances outside [0.9, 15] Å and the gap described below.
Other temperatures require separate verified data.

**LAMMPS.** The original table is written verbatim next to `in.lammps`,
`system.data` and `provenance.json`. Inspect the prepared directory or run
`lmp -in in.lammps -log log.lammps` in a fresh plan directory. The campaign
uses `units real` and `pair_style table linear 60000`. Because the source
grid is R, [LAMMPS](https://docs.lammps.org/pair_table.html) first resamples
energy and force by cubic splines onto 60,000 points uniform in r².
There is no FPRIME field, so endpoint force slopes use adjacent samples.
During dynamics it linearly interpolates U and F/r separately in r²
and multiplies the latter by the separation vector. At and beyond 15 Å
the pair contributes zero. The radial force need not exactly differentiate
the piecewise linear energy. At 3.2 Å the negative slope of that interpolated
energy with respect to r gives −1.602864 versus force −1.604875 kJ/(mol nm).
This engine interpolation discrepancy is distinct from the core derivative test.

## Source defect and limits

LAMMPS 22 Jul 2025 Update 4 reports **3 of 60,000** force entries inconsistent
with −dE/dr in `screen.txt`. A separate adjacent-secant check flags rows
1277, 10847 and 56239. The latter two are near force extrema. The first
is a real inconsistency across the 1.2 Å branch boundary.

| Row | r (Å) | U (kcal/mol) | F (kcal/(mol Å)) |
|---|---:|---:|---:|
| 1277 | 1.199864997750 | 379.47674049 | 1757.459026 |
| 1278 | 1.200100001667 | 376.58916807 | 1714.624073 |

The negative energy secant across these rows is **12,287.3374** in the
same force units. Interpolating through that jump would introduce a spurious
force. The core retains both bounding nodes and refuses that open interval.
LAMMPS receives the unmodified file. For dynamics Kidepolku conservatively
requires distances ≥1.21 Å to stay clear of the join and nearby spline
artifacts. This is a local safety limit, independent of the source header.
Preflight checks periodic separations and requires each box side >30 Å.
A per-step minimum-distance check aborts the run if the guard is crossed.
It detects an offending step after integration and cannot prevent a force
evaluation on that step. A failed trajectory must be discarded.

## Numerical checks

Run `python -m pytest -q -s tests/test_neon.py tests/test_neon_lammps.py`.
Local results below use the original table and LAMMPS 22 Jul 2025 Update 4.

- An independent five-point energy derivative at every node, centered
  internally and one-sided near the ends of each branch, has maximum
  absolute force error 9.997 × 10⁻⁷ kcal/(mol Å) or less. This deliberately
  never crosses the jump. A separate test checks the jump itself.
- Centered differences of core energies with half-step 10⁻⁶ Å at 12
  distances pass relative tolerance 3 × 10⁻⁹ or absolute tolerance
  10⁻⁸ kJ/(mol nm). The source endpoints and switch region are tested.
- At seven sampled distances from 2.5 through 4 Å the largest absolute
  core versus LAMMPS differences are 2.53 × 10⁻⁶ kJ/mol and
  1.44 × 10⁻⁴ kJ/(mol nm) or less. At the steep 1.21 Å guard they reach
  0.00218 and 0.12605, respectively. These are sample checks.
  At 15 and 15.1 Å LAMMPS reports zero energy and force.
- The guide uses the campaign timestep (0.5 fs), temperature and thermostat
  damping (100 fs). Two neutral sites, a 4 nm cube, 3.2 Å separation,
  seed 42, sampling every step and ten steps are local test choices.
  At step zero the right-hand atom feels attractive force along −x.

| Evaluation at 3.2 Å | U (kJ/mol) | F (kJ/(mol nm)) |
|---|---:|---:|
| Core | −0.325259714 | −1.604879545 |
| Local LAMMPS | −0.325259656 | −1.604874550 |

The initial temperature was 30.26 K and the last was 30.22154 K.
The short-run warning is expected. There are too few samples for a
standard error. Neither an equilibrium claim nor a production comparison
is supported.
