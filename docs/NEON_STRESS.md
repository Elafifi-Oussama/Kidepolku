# Stage 4d · Validating neon stress tensors

With a [neon M1](NEON_M1.md) or [M3](NEON_M3.md) simulation at 30.26 K,
request a new study with `study = simulation.sample_stress(every=5)`.
Pass a positive integer number of integration steps. With a 0.5 fs step
this records one instantaneous sample every 2.5 fs, starting at step zero.
The last sample is the last multiple of five within the run. The ordinary
thermo and trajectory schedules stay independent.

Use the complete [English](LANGUAGE_GUIDE.md#works-today--neon-stress-in-lammps)
or [Arabic](LANGUAGE_GUIDE_AR.md) example. Call `neon_stress()` for M1
and `neon_stress(three_body=True, plugin_dir="plugin")` for M3.
OpenMM and GROMACS reject the request before launch. The original Ne₃
binary and parameter digests remain mandatory for M3 execution. Both
models retain the M1 initial distance check and per-step halt below 1.21 Å.

## Meaning of a sample

`run.stress` is a tuple of `StressSample` records. Without a request it is
empty. Each sample has an integer `step`, elapsed `time` in fs, temperature
in K, cell potential energy in kJ/mol and instantaneous scalar `pressure`
in MPa. This scalar is distinct from the ordinary block estimate
`run.pressure`. The tensor convention is the article's pressure convention.
Compression is positive. For tensile-positive Cauchy stress use σ = −P.

Each `PressureTensor` holds **xx, yy, zz, xy, xz, yz** in MPa. The
`.matrix` property mirrors the off-diagonal entries into a symmetric
3 × 3 matrix. LAMMPS supplies six independent components. It does not
separately measure yx, zx or zy. The `.pressure` property is `.trace / 3`.

| Sample field | LAMMPS global pressure source | Meaning |
|---|---|---|
| `total` | Default `thermo_press`, equivalent to `pressure thermo_temp` | Kinetic and all virials |
| `kinetic` | `pressure thermo_temp ke` | Mass-weighted velocity products |
| `pair` | M1 uses `pressure NULL pair`. M3 uses `pressure NULL pair/hybrid table` | FH2 two-body table virial |
| `damped_atm` | `pressure NULL pair/hybrid neon3b/damped-atm` | Classical damped ATM virial |
| `short_range` | `pressure NULL pair/hybrid neon3b/short` | Classical short-range virial |
| `three_body` | Sum of the preceding two tensors | Direct Ne₃ contribution |

M1 returns `None` for all three Ne₃ fields. For M3 a bare `pair` selection
would include all overlay styles and double-count the trimer if its two
sectors were added again. The classical terms have no FH correction.

## Evidence and file contract

- O. Elafifi, [Zenodo 2.0.0-reviewer](https://doi.org/10.5281/zenodo.22110423),
  [article](https://doi.org/10.1016/j.molliq.2026.129940) and
  [audit](NEON_BENCHMARK_AUDIT.md#measurement-contract). See the
  [plugin inventory](NEON_PLUGIN_INVENTORY.csv) and [licence boundaries](../NOTICE).
  In the owner's ZIP, `plugin/src/pair_neon3b_damped_atm.cpp` lines
  47, 314, 458 and 463 and `plugin/src/pair_neon3b_short.cpp` lines
  28, 150, 245 and 250 show both styles using the standard LAMMPS
  three-atom virial tally and conditional force-position path. Both mark
  centroid stress unavailable. Component separation comes from the two
  pair substyles. The plugin's `tests/in.neon3b_pressure_decomposition`
  lines 18–26 distinguish pressure and energy computes.
- LAMMPS 22 Jul 2025 Update 4,
  [compute_pressure.cpp](https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/compute_pressure.cpp#L210-L215)
  selects the substyle virial and disables the hybrid force-position
  shortcut. [Scalar and tensor paths](https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/compute_pressure.cpp#L235-L308)
  divide by volume and convert to pressure units. See also
  [compute pressure](https://docs.lammps.org/compute_pressure.html).
- [compute stress/atom](https://docs.lammps.org/compute_stress_atom.html)
  returns six **negative pressure × volume** entries per atom, in atm Å³
  here. The `ke` selector gives kinetic terms, `pair` collects the entire
  pair-style virial, and the default includes both for these systems.
  [compute_stress_atom.cpp](https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/compute_stress_atom.cpp#L176-L184)
  reads one combined per-atom array. There is no `pair/hybrid` selector
  there. [Pair::ev_tally3](https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/pair.cpp#L1326-L1375)
  credits each participant with one third of the triplet virial. The test
  reduces all atoms and checks `P = −sum(stress/atom)/V`. Kidepolku
  returns global tensors and makes no per-atom sector assignment.
- The companion's [M1 NVT input](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/blob/173f938ca92be2edb97f73b678f98c8c43cd51fe/campaigns/P05_P10_P25/inputs/in.nvt.m1#L22-L33)
  and [M3 NVT input](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/blob/173f938ca92be2edb97f73b678f98c8c43cd51fe/campaigns/P05_P10_P25/inputs/in.nvt.m3#L24-L40)
  record every 100 steps (50 fs). The [NVE stress stream](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/blob/173f938ca92be2edb97f73b678f98c8c43cd51fe/campaigns/P05_P10_P25/inputs/in.nve.m3#L22-L40)
  uses five steps (2.5 fs). This small NVT test borrows only that cadence.

Inspect `LAMMPS().prepare(study, steps=20).directory` without executing
a binary. In a completed run, `run.directory` contains the generated
`in.lammps`, `stress.dat`, trajectory, log and `provenance.json`.
The latter records the channel mapping, cadence, units, sign, sample
count and file hashes. The LAMMPS [ave/time](https://docs.lammps.org/fix_ave_time.html)
fix uses one observation per output. The file follows the NVT layout
with two header lines and 22 fields for M1 or 34 for M3. The first four
are step, temperature, PE and scalar pressure. There follow six entries
per tensor in the table order above, omitting the derived sum.

The reader checks the header, row width, finite values and exact step grid.
It requires every total component to equal the sum of its sectors, trace/3
to agree with scalar pressure, and scalar pressure to match thermo at shared
steps, all within an absolute **10⁻⁸ atm**. Conversion uses 1 atm = 0.101325 MPa.

## Local verification

From the checkout, with a compatible local `lmp`, run

```bash
export KIDEPOLKU_NEON_PLUGIN=/absolute/path/to/plugin
OMP_NUM_THREADS=1 python -m pytest -qs tests/test_neon_stress.py
```

The test used one rank of LAMMPS 22 Jul 2025 Update 4. We rotated the
Stage 4c triangle to exercise all shear entries and translated it away from
periodic faces. Coordinates in Å were (20,20,20), (23,20,20) and
(20.875,20+0.8h,20+0.6h) with h = 3.3888604279314896 Å. Local choices
were a 5 nm cube, seed 42 and 20 steps. The bath was 30.26 K with
100 fs damping. Samples at 0, 2.5, 5, 7.5 and 10 fs used the same
verified table and natural neon mass as Stage 4b.

| Initial hydrostatic quantity | MPa |
|---|---:|
| Noninteracting control, total = kinetic | 0.00668455763402555 |
| M1 total | 0.00596459202436506 |
| M3 total | 0.006064608795195005 |
| M3 minus M1 | +0.000100016770829946 |
| Damped ATM | +0.000056671783250804 |
| Short range | +0.000043344987579137 |

The control used (5,5,5), (25,5,5) and (5,25,5) Å. All separations stayed
outside the 15 Å M1 cutoff. The pair tensor was zero and all six kinetic
entries matched the total. Removing center-of-mass motion leaves six
thermal degrees of freedom, giving 2 kT/V for these three atoms.
M1 and M3 had identical initial positions and velocities. The initial
scalar difference minus the two measured Ne₃ pressures was 4.19 × 10⁻¹⁸ MPa.
After integration the trajectories differ, so a pressure difference
can also include changes in kinetic and pair terms.

Independent numerical checks in [the tests](../tests/test_neon_stress.py)
use the [real-unit constants](https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/update.cpp#L170-L176).
For this single-image geometry we reconstructed all nine entries from
`sum(m v_i v_j + r_i F_j)/V`, using velocities, positions and forces
from the dump. This verifies symmetry beyond the mirrored API entries.
The separate atomic reduction used steps 0, 5 and 10.

| Maximum absolute discrepancy | MPa |
|---|---:|
| Velocity and force reconstruction | 1.29 × 10⁻¹⁶ |
| Transposed configurational entries | 1.21 × 10⁻¹⁶ |
| Trace/3 versus scalar | 1.74 × 10⁻¹⁸ |
| Component sum | 6.94 × 10⁻¹⁸ |
| Negative atomic sum divided by volume | 1.97 × 10⁻¹⁷ |

Uniformly scaling the box and coordinates by 1 ± 10⁻⁵ gave a centered
check of −ΔE/ΔV at step zero. Absolute differences from the corresponding
virial pressures were 8.08 × 10⁻¹⁴ MPa for damped ATM and 1.23 × 10⁻¹¹ MPa
for short range. We used the engine's separate energies, without
reconstructing the external kernel. These discrepancies measure numerical
consistency and do not estimate statistical uncertainty.

## Before reproducing pressure

No dense liquid, cross-boundary virial, parallel decomposition, long-time
equilibration, Green–Kubo analysis or viscosity was validated here.
The M1 table warning still applies. The next step is to obtain and verify
the ten initial liquids against `metadata/base_liquids.sha256` (five M1
`final.data` and five M3 `equilibrated.data`), then validate cell remapping
and replica seeds against the [audited protocol](NEON_BENCHMARK_AUDIT.md#engine-preparation-and-sampling).
The future pressure comparison requires the four specified densities,
independent replicas, NVT sampling every 100 steps and trace/3 averaged
over steps 100000–200000 inclusive (1001 samples per replica). Neither
the generic thermo block mean nor the present five samples implement
that estimator.
