# Engine verification log

## Stage 0 · 2026-12-20 UTC

The clean starting revision was `bac85f6b58a4abbd6a0548244e8997d14dc8fc6f`.
No source, examples or tests were changed in this checkpoint.

- CPython 3.12.14 and local LAMMPS 22 Jul 2025 Update 4 ran all 267 tests.
- Ruff lint and formatting, strict mypy and the isolated wheel and source build passed.
- A fresh virtual environment installed the wheel offline without dependencies.
  The water check, dry and real 20,000-step argon examples and both language
  guides passed there. The native argon inputs matched. Public records came
  from the verified 3A cache with network downloads disabled.
- A scan of 3A changes found one synthetic accession flagged as a potential
  secret. Manual review found no credentials or private paths.

See the [3A verification procedure](MILESTONE_3A_VERIFICATION.md) for reproduction.

## Stage 1 · 1UBQ on the CPU · 2026-12-20 UTC

Follow the [review and installation steps](OPENMM.md). With
`OPENMM_CPU_THREADS=1`, run `python examples/protein_in_water.py`.
The original RCSB revision 6 PDB had SHA-256
`d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161`.
PDBFixer 1.12.0 found no sequence gaps or missing heavy atoms.
The preparation removed 58 waters and added 629 H atoms (HID at His68),
5,304 TIP3P waters and 14 each of sodium and chloride. The system had
17,171 atoms. OpenMM 8.6.1 ran 100 NVT steps and 350 NPT steps on CPU.

| Observable | Mean | Descriptive block SE |
| --- | ---: | ---: |
| Temperature (K) | 267.68 | 2.82 |
| Instantaneous pressure (bar) | −863.98 | 37.95 |
| Mass density (kg/m³) | 967.685 | 1.838 |
| Potential energy (kJ/mol of boxes) | −237716.16 | 276.72 |

These are measurements from the first example run (about 317 s wall time
on a shared two-CPU allocation). Re-reading the CSV reproduced the means
and SEs. Verified all file hashes, the DCD header (70 frames from step
105 at stride 5), and barostat intervals 0 and 25 in the two XML systems.
Eight distinct sampled volumes appeared, from 182.64 nm³ initially to
178.03 nm³ finally. The temperature and pressure are far from the
300 K and 1 bar targets. This is a transient. Only 50 of 70 samples
enter five complete blocks after initial removal. These errors measure
variation between short, correlated blocks and cannot quantify an equilibrium
property. No convergence or agreement with experiment is claimed.

The full suite with `KIDEPOLKU_TEST_1UBQ=1` passed 305 tests, including
an independent 25 + 50 step run checking neutrality, time stamps, hashes
and unresolved uncertainties. With the base wheel, no optional engines and
no opt-in, 292 passed and 13 skipped. Both guides use identical Python blocks.
The shared guide protocol ran with the neutrality check and reproduced the example CSV exactly in this environment.

## Stage 2 · matched classical NVE · 2026-12-20 UTC

Run `python examples/compare_engines.py` with the [local engines](GROMACS.md).
Each started from the same 216 argon positions and zero-momentum velocity
draw at 85 K (seed 42). The velocity-Verlet integrations lasted 100 steps
of 1 fs in a 2.2 nm cube. The block estimates below use steps 21–100,
eight blocks of ten. Correlation makes these descriptive errors unreliable
for equilibrium inference. Runs share an initial condition, so their errors
are not independent. Compare the time series directly.

| Engine | T (K) | Pressure (bar) | Potential (kJ/mol of boxes) | Final minus initial total energy (kJ/mol of boxes) |
| --- | ---: | ---: | ---: | ---: |
| LAMMPS 22 Jul 2025 Update 4 | 70.13549 ± 3.48422 | 413.8845 ± 66.9471 | −994.57083 ± 9.34286 | +0.0018030 |
| OpenMM 8.6.1 Reference | 70.13557 ± 3.48422 | 413.8846 ± 66.9471 | −994.57083 ± 9.34286 | +0.0018030 |
| GROMACS 2025.2 mixed | 70.13564 ± 3.48422 | 413.8820 ± 66.9471 | −994.57098 ± 9.34286 | +0.0018921 |

Over all 101 samples the largest absolute differences relative to LAMMPS
were 0.000187 K, 354 Pa and 0.000717 kJ/mol in potential energy (bounds
rounded up). GROMACS used a native 3N−3 kinetic temperature after requesting
linear COM control with an interval longer than the run. The initial attempt
without COM handling failed preprocessing with a roundoff warning. No warning
override was used. The result supports this short, matched classical calculation
only. No equivalence is inferred for thermostats, barostats or other models.

The suite passed 327 tests across two invocations. The cached 1UBQ execution
passed separately with `KIDEPOLKU_TEST_1UBQ=1`. The remaining 326 included
the real three-engine comparison and the mocked GROMACS CLI. The base wheel
without engines passed 310 tests with 17 optional skips. Ruff lint and
formatting, strict mypy, source and wheel builds, clean installation, the
water check, dry and real argon runs, guide examples and staged-file scan
passed. The final GROMACS input prints the cutoff as 0.85125 nm. The
resulting CSV matched the original successful comparison byte for byte.
