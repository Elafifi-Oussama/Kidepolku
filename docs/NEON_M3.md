# Stage 4c · Neon M3 in local LAMMPS

M3 adds the classical nonadditive Ne₃ interaction to the [M1 pair](NEON_M1.md).
Only the pair has a Feynman–Hibbs correction through ℏ². The fixed table
is valid at 30.26 K. The three-atom check below tests the implementation.
It cannot establish liquid pressure, viscosity or equilibration.

## What to install

Use the original `plugin/` directory from O. Elafifi's
[Zenodo 2.0.0-reviewer](https://doi.org/10.5281/zenodo.22110423).
The owner supplied `neon3b-plugin.zip` (630526 bytes, SHA-256
`04e238c71e49ca99bfa82a8a4c14ee2e8b932ecbc47ee874fa1063f10c8022fc`).
The [inventory](NEON_PLUGIN_INVENTORY.csv) records 117 files totaling
1113303 bytes, with byte counts, SHA-256 and separate audit and GitHub
comparisons. Against the GitHub v1 manifest, 68 match, 13 have the
[approved header difference](NEON_BENCHMARK_AUDIT.md) and 36 have no
baseline. Missing baseline means the inventory supplies an identity only.
The two files required at runtime both match the audited campaign hashes.

| Relative to `plugin/` | Bytes | SHA-256 |
|---|---:|---|
| `binary/neon3bplugin.so` | 436312 | `3666fb984740936774aa2c349c1b1a1b265f00ff22f04afbe8f7817da6ddc6a5` |
| `parameters/Ne.atm.params` | 136 | `d8af3f5723330e5a2714d2e1f0d4db8cb44941985236e22209c2058842c4b103` |

Numerical reference data and documentation are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The verification below converts units and compares the reference geometry
and forces. Package code remains GPL-2.0-only. Kidepolku ships neither
the plugin nor its code or coefficient arrays. The five absent Fortran
dependencies prevent an independent rebuild.

The binary is an x86-64 Linux ELF shared object. Its dependencies include
`liblammps.so.0`, `libmpi.so.40`, `libgfortran.so.5`, `libquadmath.so.0`,
`libstdc++.so.6`, `libgcc_s.so.1`, `libm.so.6`, `libmvec.so.1` and `libc.so.6`.
The original campaign used LAMMPS 22 Jul 2025 Update 3 and Open MPI.
Local LAMMPS 22 Jul 2025 Update 4 with PLUGIN loaded all four styles
and ran on one rank and one thread. This local build reports MPICH
and the host also provides the plugin's Open MPI library. This check
gives no assurance about MPI interoperability, parallel runs or other ABIs.

## Running and inspecting the overlay

Use `neon_trimer("plugin")` from the [English](LANGUAGE_GUIDE.md) or
[Arabic](LANGUAGE_GUIDE_AR.md) guide. Give a trusted plugin directory
without spaces or LAMMPS metacharacters. Select M3 with
`NeonHellmann2021.feynman_hibbs(temperature=30.26*K, three_body=True)`.
The methods `pair_energy` and `pair_force` always evaluate just M1.
OpenMM and GROMACS reject M3 before launch.

`LAMMPS().prepare(study, 10)` writes a portable plan without loading
native code. Inspect `in.lammps`, `system.data`, the unchanged M1 table
and `provenance.json`. Use `study.check(engine)` for file checks and
`study.run(10, engine)` for execution. The adapter verifies both file
digests before launch, removes `LAMMPS_PLUGIN_PATH` from the subprocess
environment, passes the directory as `-var ne3_root` and explicitly loads
the library. It checks both required styles before integration. A missing
library, wrong digest or failed load cannot silently select M1. Check
`screen.txt` for runtime errors. The plan records expected hashes and the
completed run records verification, engine version and output hashes.

The model follows [article Eq. 4](https://doi.org/10.1016/j.molliq.2026.129940),
the [Ne₃ surface](https://doi.org/10.1063/5.0324867) and the
[full formula and coefficient source](NEON_BENCHMARK_AUDIT.md#m3--m1-plus-a-classical-nonadditive-ne₃-surface).
The overlay uses `units real` and `hybrid/overlay` with the following
settings from `campaigns/P05_P10_P25/inputs/in.nvt.m3`.

| Style | Contribution and switches in Å |
|---|---|
| `table linear 60000` | M1, switched from 13.5 to 15 |
| `neon3b/damped-atm 19 20 9 10` | Axilrod–Teller–Muto, each edge 19–20 and geometric mean 9–10 |
| `neon3b/short 19 20` | 30-term short-range expansion, perimeter 19–20 |

For each unordered triple apply the decreasing quintic
`1−10t³+15t⁴−6t⁵` with t the fractional distance through each window,
clamped to [0,1]. For each edge r the ATM damping is
`D₃(x)=1−exp(−x)(1+x+x²/2+x³/6)` with `x=b r`.
Schema 1 of `Ne.atm.params` fixes ν = 12248 K Å⁹ and b = 2.3718558448493 Å⁻¹.
The registered `neon3b/reference` and `neon3b/residual` are excluded from
the overlay. The engine converts kelvin using 0.0019872067 kcal/(mol K)
as in the package triplet test. The parser converts the three extensive
energies to kJ/mol using 4.184 kJ/kcal and checks their sum against PE.

Use at least three neutral Ne sites of mass 20.1797 g/mol in NVT.
Each periodic side must exceed twice the 20 Å edge cutoff. The M1
preflight and per-step halt below 1.21 Å remain active. LAMMPS still
warns about three force entries in the M1 table. See the [gap analysis](NEON_M1.md).

## Reproducible three-atom checks

With `lmp` on PATH, from the project root run

```bash
export KIDEPOLKU_NEON_PLUGIN=/absolute/path/to/plugin
OMP_NUM_THREADS=1 python -m pytest -qs tests/test_neon_m3.py
```

The geometry from `plugin/tests/in.neon3b_triplet` has sides 3, 3.5 and
4 Å. The reference from `validate_triplet.py` is 0.27277297467340933 K,
or 0.0005420562828499293 kcal/mol. A preliminary static run of the two
Ne₃ styles alone gave 0.000542056282846195 kcal/mol.

For the matched M1 and M3 runs we chose a 5 nm cube, 0.5 fs step,
100 fs thermostat time, seed 42, ten steps and output every step.
These are local test settings. Both started at 30.26 K.

| Potential energy (kJ/mol of cells) | Step 0 | Step 10 |
|---|---:|---:|
| M1 | −0.656458779043 | −0.659563614144 |
| M3 | −0.654190815556 | −0.657306253228 |

Only step zero compares identical coordinates. Its difference
+0.002267963487 kJ/mol splits into +0.001538793260 damped ATM and
+0.000729170228 short range. The full overlay gave a Ne₃ energy of
0.000542056282844385 kcal/mol. The trajectories then diverge.
There are too few samples for a block standard error.

- Across all six permutations the maximum component error of the initial
  M3 minus M1 force against `plugin/tests/forces.dump` was
  2.60 × 10⁻¹⁴ kcal/(mol Å) rounded up. The out-of-plane components vanish.
- Centered differences of the two Ne₃ energies summed at ±0.0001 Å
  for each of six in-plane coordinates agreed with the reference forces
  within 1.05 × 10⁻¹⁰ kcal/(mol Å). This checks the gradient numerically.
  It cannot independently establish the full short-range surface.
- Isosceles probes checked the analytic damped ATM energy including
  geometric mean 9.5 Å and equal edges 19.5 Å with base 2 Å. At
  geometric mean 10 Å or edge 20 Å both Ne₃ energy and extra forces
  vanished in the tested geometries. Short-range energy was nonzero
  at perimeter 19.5 Å and zero at 20 Å and beyond.

[Stage 4d](NEON_STRESS.md) checks pressure tensors on small systems.
Green–Kubo analysis remains planned.
