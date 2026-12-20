# Liquid neon at 30.26 K · Stage 4a audit

**Stage 4c update.** The owner supplied the original reviewer plugin.
The binary and ATM parameter hashes match the campaign. The owner
approved 13 source differences against GitHub v1. In each case removing
the extra 237-byte GPL notice from the GitHub copy leaves identical
bytes. For example, the reviewer copy of `neon3b_short_analytic.cpp`
has SHA-256 `f61d1f4d5d70ddec13e2d460a85b1667cada2511e02c184db9f188994a4e9cfc`.
See [all 117 file digests and comparisons](NEON_PLUGIN_INVENTORY.csv).
The five Fortran dependencies listed in the historical checklist are
absent from both releases. The owner selected the [external binary
route](NEON_M3.md) for a three-atom check. No reconstruction or build
was attempted. This leaves the liquid benchmark unverified.

**Stage 4b update.** The owner subsequently supplied the M1 table.
Its hash matches the audit. See [the two-site verification and limits](NEON_M1.md).
The checklist and capability map below record the earlier Stage 4a baseline.

**Status on 2026-12-20 — reference audit only.** Kidepolku cannot run this
benchmark. No neon dynamics, fitting or extension builds were performed.
The baseline is `092092639673caef6371dfff8ab5f34bbef9eccd`. The two most
important distinctions are which interaction was tabulated and which P10
ensemble supplied the published viscosity.

## Evidence and version selection

**Authoritative package — [Zenodo 10.5281/zenodo.22110423](https://doi.org/10.5281/zenodo.22110423),
version `2.0.0-reviewer`, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
for data and documentation.** It supersedes
[10.5281/zenodo.21557315](https://doi.org/10.5281/zenodo.21557315)
(v1.0.0). Use the older deposit only for historical comparisons. Embedded
software retains GPL-2.0-only terms and third-party notices still apply.

The [current DataCite record](https://api.datacite.org/dois/10.5281/zenodo.22110423)
describes restart and thermal checks, C6 all-state analysis, C7D final
transport, C8 pressure and C9 controls. Automated Zenodo access returned
HTTP 403 on this network. Neither archive was inspected. The
[manual download checklist](#manual-download-checklist) uses filenames
from the companion repository, so their presence and paths in the current
deposit remain unconfirmed.

Evidence reviewed on 2026-12-20 includes the article, metadata and source
snapshot below. Paths refer to the external repository unless stated otherwise.

- [Elafifi, J. Mol. Liq. 460 (2026) 129940](https://doi.org/10.1016/j.molliq.2026.129940),
  supplied ten-page article, §§2–3, equations 1–9 and Tables 2–10.
  The PDF was needed to distinguish the final transport analysis from
  the submission. It was available and need not be supplied again.
- [GitHub snapshot](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/tree/173f938ca92be2edb97f73b678f98c8c43cd51fe)
  at `173f938ca92be2edb97f73b678f98c8c43cd51fe`, cloned separately under
  `work/neon-audit/reference` outside Kidepolku and inspected read-only.
  [Release v1.0.0](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/releases/tag/v1.0.0)
  points to `9bc21339c6149d3333f4a2fb24c886f42154690a`. All 229 regular
  files in the release tarball match that tree byte for byte. Main adds
  only two plotting scripts. The release describes an earlier manuscript.
- [Historical v1.0.0 metadata](https://api.datacite.org/dois/10.5281/zenodo.21557315)
  excludes complete stress streams, raw trajectories, restarts, binaries
  and scheduler logs. These exclusions describe v1.0.0 only.

### Rights and integrity

The companion's code is **GPL-2.0-only** (`LICENSE`, `NOTICE`, README,
`THIRD_PARTY_NOTICES.md`). Keep it external pending a licensing decision.
No source, coefficient arrays, binaries, datasets or publisher files have
been imported. The deposits identify CC BY 4.0 for data/documentation.
The newer record explicitly preserves GPL-2.0-only for software and
third-party rights. Attribute numerical data to the exact version and
authors, check redistribution rights separately for each parameter set,
table, external reference program and article supplement. A file digest
does not confer permission to distribute it.

SHA-256 identifiers are listed below. Both campaigns pin the same runtime
objects in `metadata/runtime_expected.sha256`. The source of a claimed
digest matters when the object itself is unavailable.

| Object | SHA-256 | Evidence |
|---|---|---|
| Article PDF | `2d96146892e8676b70f4b73af94fff42ff03dcab5642254202a1d6dfe89822a7` | Computed locally |
| RELEASE_SHA256.txt | `09977110d9024a7eef350104642a6d171619d01c5be2efd2d6fcac1e8ee7c211` | GitHub asset verified |
| neon-jml-code-v1.0.0.tar.gz | `4217c588ce23038323f1f40dcad190ed3b7386e8bc47b041c92d8ef388e9060a` | Release list verified |
| neon-jml-data-v1.0.0.zip | `b3155a71fbaadba1b61cb0642b9c37ca6ac00fad8a4e527c1c1b623bebf3eb3e` | Release list only |
| [MANIFEST.sha256](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/blob/173f938ca92be2edb97f73b678f98c8c43cd51fe/MANIFEST.sha256) | `8d3d7858c72a96619bde4daa91233ae9cbaff1f2ae7298302fe2feddedcc2042` | All 228 entries verified |
| Ne_Hellmann2021_FH2_T30.2600K.table | `639dc514efc7b966239b6bc0a4b58b9a6831d95d11e40b646287c07b7acbabc5` | Verified in Stage 4b |
| neon3bplugin.so | `3666fb984740936774aa2c349c1b1a1b265f00ff22f04afbe8f7817da6ddc6a5` | Verified in Stage 4c |
| plugin/parameters/Ne.atm.params | `d8af3f5723330e5a2714d2e1f0d4db8cb44941985236e22209c2058842c4b103` | Verified |
| plugin/src/neon3b_short_analytic.cpp | `7edc87f75f0124764d6a004e60ebe518b7d8871d088d5f4fafa948107a5a0b9e` | Verified |
| Both metadata/base_liquids.sha256 lists | `2e5fa10d8f6bfe05c35d7cb3b6aa8d994a36758f14e1b62adc2547765bb692e4` | Lists verified, base files external |
| Published correlation implementation | `89dad0a2e84d33aa3d0fe42fe73746bbbae2e803014fce8728d9abec2b057cdf` | Third-party notice only |

The root manifest records the remaining release digests including both
`replica_results.tsv` files. All 92 relative entries in eight nested
manifests also passed (some duplicated tables). Eight historical manifests
point to absolute paths for runtime, base-liquid, equivalence or plotting
artifacts. Their contents were hashed, their external targets were not
verified. The extra four-point and three-point `*_fixed.py` files outside
the release manifest hash respectively to
`e14e18cbd88dc3e69d91214ce6c2114b850dc68b93b888272c9538d20ab33eff`
and `fa98fa0946145ba98e5e7b0a4e953c8e1bc9056037fe996c53424a23720559b1`.

## Physical contract

### State points

Sources are `campaigns/{P05_P10_P25,P15.654}/state_points.tsv`,
`nist_returned_rows_snapshot.tsv`, `reference_source.txt`,
`bin/run_stage.sh` and article §2.2. The same-protocol P15.654 is
`ANCHOR`. Exclude the earlier anchor with different preparation.
The [NIST WebBook](https://webbook.nist.gov/cgi/fluid.cgi?ID=C7440019)
SRD 69 isotherm supplies reference pressures and densities. These are
database outputs. Pressure labels do not imply a barostat.

Each fixed periodic cube contains 4,000 natural Ne atoms of mass
20.1797 u at nominal 30.26 K. The target side below is derived in Å from
`L³ = 4000 × 20.1797 × 1.66053906660 / ρ` with ρ in g/cm³, using the
campaign conversion. Exact original bounds require the base files.

| State | Seed index | Reference MPa | ρ (g/cm³) | L (Å) | Reference η (µPa·s) |
|---|---:|---:|---:|---:|---:|
| P05 | 0 | 5 | 1.18072682895 | 48.420000277 | 105.7150594 |
| P10 | 1 | 10 | 1.20894944082 | 48.040245547 | 113.1686414 |
| P15.654 | 3 | 15.6539853312 | 1.235686235784 | 47.691230546 | 120.5303037 |
| P25 | 2 | 25 | 1.27228230127 | 47.229509602 | 131.0890418 |

Viscosity context uses [Sotiriadou et al. (2026)](https://doi.org/10.1007/s10765-026-03745-3)
as evaluated in `example_data/reference_2026/neon_viscosity_reference_2026_results.tsv`.
The historical campaign holds different legacy viscosities and uses 10%
of those for robustness screens. The article's illustrative ±6% band
has no pointwise confidence interpretation and must stay separate from SEM.

### M1 · A specific first-principles pair with FH2

The paper cites [Hellmann et al. (2021)](https://doi.org/10.1063/5.0047999).
The functional form below follows the authors' restatement in
[Hellmann and Garberoglio, preprint v1, Eqs. 6–9, 17](https://arxiv.org/pdf/2601.21721v1)
([published article](https://doi.org/10.1063/5.0324867)). The original
2021 numerical coefficient set was unavailable in the inspected sources.
Define the damping function `D_m(x) = 1 − exp(−x) Σ(k=0…m) x^k/k!`.
With lengths in Å and energies expressed as energy divided by kB in K,
the modified Tang–Toennies pair for r ≥ 1.2 Å is

```text
V(r) = A exp(a₁r + a₂r² + a₋₁/r + a₋₂/r²)
       − Σ(m=6,8,…,16) f_m(r) C_m D_m(br) / r^m
f_m  = g_m/(g_m + r) for m = 6,8 and 1 for m ≥ 10
g_m  = d_m,1 + d_m,2 exp[Σ(k=1…5) d_m,k+2 (ln(r/Å))^k]
```

Below 1.2 Å the short-distance branch is `A_sr exp(−a_sr r)/r`, matched
in value and first derivative. The fit requires A, four a coefficients,
pair b, six dispersion coefficients, both sets of seven retardation
coefficients and both short-branch constants. Do not substitute the trimer
damping b, guess a fit variant, or derive an LJ ε and σ from a minimum.

Article Eq. 3 adds `ℏ²/(24 kB T) Σ_i ∇²_i V₂ / m_i` to the pair sum.
For one radial pair this gives

```text
W(r) = V(r) + ℏ² [V″(r) + 2V′(r)/r] / (24 μ kB T)
μ = 10.08985 u per pair, T = 30.26 K, F_r = −dW/dr
```

The nominal temperature remains fixed through NVE. The order is ℏ²,
the same expansion order as [Kidepolku FH2](FEYNMAN_HIBBS.md). Applying
that operator to a 12–6 LJ curve produces a different energy, force and
virial. The article uses effective classical dynamics.

For both models the frozen input uses LAMMPS `real`, `table linear 60000`,
the file and digest above and section `HELLMANN2021_FH2`. Distances are
Å, energies kcal/mol and radial forces kcal/(mol Å). No explicit pair
cutoff follows the key. The table must supply its radial extent. The 60,000
internal interpolation points do not establish the file grid, node count,
inner bound, cutoff, shift or smoothing. The 20 Å trimer cutoff cannot
supply any of these missing pair details.

### M3 · M1 plus a classical nonadditive Ne₃ surface

Article Eq. 4, the [Ne₃ source](https://doi.org/10.1063/5.0324867),
`plugin/parameters/Ne.atm.params` (schema 1, Ne) and the two
`plugin/src/pair_neon3b_*.cpp` production styles define the overlay.
Sum the following sectors over unordered triples once. Keep the M1 table
unchanged. There is no FH correction to the trimer.

For sides a,b,c in Å, opposite angles θ₁,θ₂,θ₃, geometric mean
`G=(abc)^(1/3)` and perimeter `S=a+b+c`, define a switch q(x;l,h) equal
to one below l, zero above h, and `1−10t³+15t⁴−6t⁵` between them,
with `t=(x−l)/(h−l)`. In kelvin the contributions are

- **Damped Axilrod–Teller–Muto.** Multiply
  `ν(1+3 cos θ₁ cos θ₂ cos θ₃)/G⁹` by `q(G;9,10)` and, for each
  side r, by `D₃(b_ATM r) q(r;19,20)`.
  The frozen ν is 12248.0 K Å⁹ and b_ATM is 2.3718558448493 Å⁻¹.
- **Short range.** Multiply the sum of 30 terms by `q(S;19,20)`.
  Each term is `(A+B G²+C G⁴+D G⁶) exp(−α S)` times the sum over
  distinct permutations of (l,m,n) of the product of three Legendre
  polynomials with those degrees at the three angle cosines. The
  [exact 30 parameter rows](https://github.com/Elafifi-Oussama/liquid-neon-ne3-green-kubo/blob/173f938ca92be2edb97f73b678f98c8c43cd51fe/plugin/src/neon3b_short_analytic.cpp#L31-L60)
  are pinned by digest above. Column order is (l,m,n,A,B,C,D,α), with
  dimensionless degrees, K, K/Å², K/Å⁴, K/Å⁶ and Å⁻¹. Keep this table
  at its source pending rights review. The perimeter bound permits a
  10 Å neighbor cutoff for this sector.

Differentiate all switches and damping factors. The extension multiplies
by the LAMMPS Boltzmann constant in real units. The extended static cutoff
experiment in `validation/cutoff_audit` is a sensitivity check only.
No static tail correction was applied to the production means.

### Engine, preparation and sampling

Sources are the two `model_contract.txt` files, `bin/run_stage.sh`,
`inputs/in.{nvt,nve}.{m1,m3}`, `plugin/src/version.h` and article §§2.3–2.4.

1. The campaign specifies GCC 15.2.0, Open MPI 5.0.10, LAMMPS 22 Jul
   2025 Update 3, 96 MPI ranks and one OpenMP thread per rank. M3 needs
   a compatible dynamic plugin via `LAMMPS_PLUGIN_PATH` with
   `hybrid/overlay` combining the table, `neon3b/damped-atm 19 20 9 10`
   with the external parameter file, and `neon3b/short 19 20`. Both
   models use atomic IDs, periodic boundaries, Newton pair on, bin
   neighbors with 2 Å skin, delay 0, every step, distance check on,
   one 5000 and page 500000. Verify zero dangerous builds.
2. Five independent liquids per model, replicas r = 1…5. M1 starts
   from the five `final.data` files of the earlier 5 ns pair campaign.
   M3 uses five `equilibrated.data` files of the self-consistent run.
   Rescale each cubic cell and remap positions by
   `(ρ_initial/ρ_target)^(1/3)`. Require half side >20 Å. The contract
   reports an old/new plugin equivalence check and a provenance gap
   for M3 replica 01 bridged by file identity. The old runs were not
   independently checked here.
3. Draw Gaussian velocities with linear momentum removed and no rotation
   removal. Seed = `730001 + 10000 × state_index + 1000 × model_index + 37 × r`,
   where M1 = 0 and M3 = 1. Equal replica indices across models are
   independent. NVT at 30.26 K with Nosé–Hoover damping 100 fs lasts
   200,000 steps of 0.5 fs (100 ps). Record every 100 steps. Remove
   center-of-mass motion and save the endpoint.
4. Original NVE reads that endpoint, resets the step to zero and removes
   linear drift without redrawing velocities. Run 160,000 steps (80 ps),
   thermo every 1,000 steps, stresses every 5 steps (2.5 fs). The NVE
   wrapper's seed placeholder does not initialize new velocities.
5. **Final P10 transport only.** Reuse the ten NVT endpoints, preserve
   velocity directions after center-of-mass removal and calibrate the
   common velocity scale for each trajectory with excluded 20/40 ps
   pilots. Join two 40 ps segments via binary restart using identical
   build and 4×4×6 decomposition. Check temperature, density, total
   energy, all six tensor entries and all components at the splice.
   Count the shared time once and test excluding cross-splice pairs.
   Keep the original NVT pressure. Neither the old P10 production nor
   `validation/P10_completion`'s common-initial-temperature control
   (`matched_*`, Δη −2.13) supplies the final matched NVE result.

## Measurement contract

Use article §§2.5–2.7 and the campaign `bin/analyze.py` files. The latter
document the original ensembles. The final restart and temperature analysis
requires the revised records.

- **Pressure.** Each tensor is ordered xx, yy, zz, xy, xz, yz. Reconstruct
  total P from kinetic K, pair 2 and, in M3, damped ATM and short sectors.
  Average the trace divided by three over the final 50 ps of NVT
  (steps ≥100,000 through 200,000 inclusive, nominally 1,001 samples).
  Convert atm to MPa by 0.101325. The direct pressure is the trace/3 of
  the two added sectors. The indirect part is the change in K+2 between
  independent ensembles. Both sum to the pressure contrast.
- **Stream.** NVT rows have step, T, PE, scalar P, total tensor and sector
  tensors (22 or 34 fields). NVE stress rows have step plus total and
  sector tensors (19 or 31 fields). Require 32,001 NVE samples including
  both endpoints. Check finite values, constant volume, channel sums and
  the step grid before correlation.
- **Shear.** Form five modes within each trajectory, namely
  `Pxy, Pxz, Pyz, (Pxx−Pyy)/2, (Pxx+Pyy−2Pzz)/(2√3)`.
  Use zero equilibrium mean. Estimate each lag ℓ by the sum of products
  over all valid origins divided by N−ℓ, with zero-padded FFT for linear
  correlations. Integrate each autocorrelation from zero by trapezoids,
  average the five curves and multiply by `V/(kB × mean T_NVE)`.
  Use that trajectory's mean thermo temperature, volume in m³
  (Å³ × 10⁻³⁰), pressures in Pa (atm × 101325), time in seconds and
  kB = 1.380649 × 10⁻²³ J/K. Multiply Pa·s by 10⁶ for µPa·s.
  Trapezoid-average the running integral over 2–4 ps (lag indices
  800…1600 inclusive, divide by the window duration). This finite-time
  estimate does not establish a converged plateau.
- **Signed ledger.** Symmetrize forward and reverse cross correlations.
  The sum of all 16 ordered integrals in the M3 four-sector matrix equals
  total η. Subtract the K+2 submatrix sum to get the explicit contribution
  E, including cross terms with either trimer sector. The remaining
  contrast is the M3 K+2 block minus total M1. The article averages
  `100 E_r / η_M3,r` over replicas (Eq. 9). A ratio of means is a separate
  diagnostic. Neither describes a separately measurable viscosity.
- **Statistics.** Five physical trajectories per model supply five
  observations. SEM is sample SD/√5. Use Student 95% intervals with
  four degrees of freedom for one model or its fractions. For M3−M1 use
  independent Welch intervals with SE `√(a+b)` and degrees of freedom
  `4(a+b)²/(a²+b²)`, where a and b are the two squared SEMs. Modes, time
  origins and staggered windows never increase the sample size. An interval
  crossing zero leaves the sign unresolved. For thermal equivalence the
  entire mean-temperature contrast interval must lie inside ±0.1513 K.
  Also check target temperature, halves, late windows, 20/40/80 ps
  durations, three modes, demeaning and leave-one-out sensitivity.

## Reference results and independent checks

These are article or companion values, with ± denoting replica SEM.
Brackets on model differences are Welch 95% intervals. No new simulation
results enter the tables.

### Pressure at all four states

Article Tables 5 and 8, MPa. Direct and indirect entries are separately
rounded. P10 retains the original NVT statistics.

| State | M1 | M3 | M3−M1 [95% CI] | Direct 3B | Indirect K+2 |
|---|---:|---:|---:|---:|---:|
| P05 | −0.617 ± 0.063 | 5.819 ± 0.086 | +6.436 [6.187, 6.686] | +8.464 | −2.027 |
| P10 | 3.702 ± 0.028 | 10.900 ± 0.055 | +7.198 [7.047, 7.349] | +9.216 | −2.018 |
| P15.654 | 8.694 ± 0.011 | 16.586 ± 0.096 | +7.892 [7.626, 8.158] | +9.982 | −2.089 |
| P25 | 17.003 ± 0.043 | 25.875 ± 0.041 | +8.872 [8.734, 9.009] | +11.117 | −2.245 |

Using full-precision state means from the 40 original replica rows and
the exact reference pressures, `sqrt(Σ_states (mean P − P_ref)² / 4)`
gives **6.77510233 → 0.88249648 MPa**, a reduction of **86.9744%**.
This confirms the published 6.775 → 0.882 MPa (87.0%). Rounding the state
means before computing the error can change the last digit.

### Finite-time viscosity and stress ledger

Article Tables 6, 8–10 and §3.4. Units are µPa·s except the last column.
P25 is a companion-only sampling diagnostic here.

| State and ensemble | M1 | M3 | M3−M1 [95% CI] | Explicit E | Mean fraction |
|---|---:|---:|---:|---:|---:|
| P05, descriptive | 98.78 ± 6.13 | 109.13 ± 3.49 | +10.35 [−6.67, +27.38] | 1.788 ± 0.050 | 1.641% |
| P10, final mean-T matched | 123.27 ± 7.04 | 98.54 ± 2.78 | −24.74 [−43.94, −5.53] | 1.758 ± 0.088 | 1.785 ± 0.081% |
| P15.654, descriptive | 138.78 ± 7.36 | 136.84 ± 13.42 | −1.94 [−39.10, +35.23] | 2.343 ± 0.222 | 1.719% |
| P25, excluded | 162.80 ± 5.93 | 145.80 ± 12.81 | −17.00 [−52.09, +18.08] | 2.672 ± 0.268 | Excluded |

- Only final P10 meets the inter-model thermal criterion. Its NVE
  temperatures are 30.264 ± 0.019 and 30.283 ± 0.017 K, difference
  +0.0196 [−0.0393, +0.0786] K. Its fraction has Student interval
  [1.559, 2.011]%. The ratio of means is 1.784% [1.637, 1.931] from
  3,125 paired empirical resamples. E has interval [1.51, 2.00] µPa·s.
  The indirect change is −26.50 [−45.70, −7.29] µPa·s. The positive
  explicit part partially offsets the negative net change.
- P05 and P15.654 temperature contrasts have intervals [−0.301, +0.497]
  and [−0.493, +0.600] K. No pointwise fraction SEM for those states was
  established from the inspected aggregate matrices. P25 shows a large
  M1 second-half shift (+69.80 µPa·s) and an M3 late shift (+30.10 µPa·s,
  8–10 ps). Keep its pressure and exclude its transport from claims.
- The GitHub `docs/EXPECTED_RESULTS.md` P10 row is historical. It gives
  125.31 ± 9.14 and 119.79 ± 9.60, difference −5.52 [−36.09, +25.05]
  µPa·s, with ΔT +0.400 [+0.096, +0.703] K. The old M3 E was
  2.121 ± 0.146 µPa·s. The original matrix ratios of means for P05,
  P10, P15.654 and P25 are 1.639%, 1.771%, 1.712% and 1.832%.
  This explains the release's 1.64–1.83% range. The article reports
  1.64–1.79% over three retained states using Eq. 9.

**What was recalculated.** From both `analysis/*/final/replica_results.tsv`
files, recompute means, SEMs and Welch bounds for pressure and original
viscosity. All eight contrasts agree with `summary.tsv` within 10⁻¹⁰ in
their reported units. Integrating each archived tensor-five mean running
curve over 2–4 ps recovers the eight original means within 10⁻⁹ µPa·s.
Summing each 4×4 mean matrix recovers M3 within 10⁻⁸ µPa·s. The final
P10 replacement comes directly from the PDF. These checks do not verify
raw stress correlations, per-replica fractions or the new restart.

## Manual download checklist at Stage 4a

Open [Zenodo 2.0.0-reviewer](https://doi.org/10.5281/zenodo.22110423)
manually. If the files are bundled, search the extracted archive by
filename and preserve relative paths. Include any accompanying checksums,
licence notices and the archive name. If a file is absent, report that
gap and check the original campaign storage.

### Stage 4b · M1 pair verification

**The only missing file required to start the table check is
`Ne_Hellmann2021_FH2_T30.2600K.table`.** Send the original file unchanged.
The campaign path ends in `potentials/T30p26K/Ne_Hellmann2021_FH2_T30.2600K.table`.
The expected section is `HELLMANN2021_FH2`. Verify its SHA-256 against
`metadata/runtime_expected.sha256` in the companion campaigns and the
digest above. If the digest differs, preserve both identities and resolve
the version before using the table.

Independent regeneration additionally requires the 2021 coefficients,
selected variant and tabulation source or full grid, boundary, derivative,
unit and rounding conventions. Include these if available. Their filenames
are unknown. The article PDF is already available. No Ne₃ library, liquid
configurations or stress streams are needed for the isolated M1 pair check.

### M3 source build · Superseded by the external route

The companion's `plugin/CMakeLists.txt` requires five Fortran sources
missing from both releases. Stage 4c does not require these files.

- `neon3b_lite/src/dual3_mod.f90`
- `neon3b_lite/src/pes3b_dual_core.f90`
- `neon3b_lite/src/pes3b_ad_wrapper.f90`
- `src/pes3b_reference_library.f90`
- `neon3b_lite/range_separation/src/neon3b_components.f90`

For a matching plugin source set, include the following if the reviewer
package contains revisions. The GitHub copies are already available.

- `plugin/CMakeLists.txt` and `plugin/parameters/Ne.atm.params`
- Under `plugin/src/`, include `neon3bplugin.cpp`, `neon3b_c_api.f90`,
  `lammpsplugin.h`, `neigh_request.h` and `version.h`.
- In that same directory, include both the `.cpp` and `.h` files for
  `neon3b_short_analytic`, `pair_neon3b_reference`, `pair_neon3b_residual`,
  `pair_neon3b_short` and `pair_neon3b_damped_atm`.

Exact binary replay would also need the pinned `neon3bplugin.so` and
compatible runtime details. A source build needs CMake ≥3.20, C++17,
Fortran, LAMMPS headers and CMake configuration, its own hash and
independent equivalence checks. Review the parameter notices and
supplementary §S1 before reuse.

### Later preparation and inference

Exact initialization requires the ten base liquids identified by the two
`metadata/base_liquids.sha256` lists. Exact final P10 continuation
needs the ten NVT endpoints, per-trajectory scales or calibrated
starts, pilot records, build identity, binary restarts and the splice
tolerances/logs. Obtain the revised deposit and supplementary §S3
to check which are available. For independent analysis from samples,
request the relevant `eq_observables.dat`, `stress_components.dat`,
temperature/energy logs, volumes, per-replica matrices and manifests
for the original runs and revised P10, including both halves. Check
C6/C7D/C8/C9 selection and thermal gates before interpreting transport.
No coordinate movie is needed to integrate existing stress streams.
The publisher's correlation program is only needed to independently
regenerate the contextual reference values.

## Kidepolku capability map and minimum implementation order

These are future acceptance criteria. No API in this section is available
for the article workflow. Keep the physics fixed even if outputs disagree.

| Step | Existing support in Kidepolku | Missing work and acceptance test |
|---|---|---|
| **4b · M1 pair contract** | Typed mass, distance, energy and force. `feynman_hibbs.py` and `lammps/fh_table.py` provide LJ-specific FH2 and a 32,769-point RSQ table for matching NVT. | First verify the external table hash, section, units, range and conventions. Reject a changed byte, wrong temperature or LJ substitution. Compare isolated-pair energies and radial forces at nodes and intermediate radii against the source and LAMMPS linear interpolation, including both boundaries. Require independent derivative checks before claiming analytic regeneration. Stop if the table is missing. |
| **State preparation and M1 pressure** | `System.from_atoms`, `Box.cubic`, seeds, typed time, LAMMPS NVT and scalar thermo. | Read original liquid cells and velocities, reproduce four densities, half-box check and 40 independent seeds. Specify 100 fs damping explicitly. Test the final-half trace, conversion and M1 means on frozen inputs. A grid cannot replace the original liquids. |
| **M3 forces and pressure** | LAMMPS process execution and artifact hashing. No Ne₃ kernel or overlay. | Verify an external licensed plugin, ABI, both styles and parameters before launch. Compare reference trimers, all four-atom permutations, finite differences across switches, momentum, periodic virials and MPI decompositions. Check all six channel sums, direct plus indirect shifts and four-state RMSE from frozen data. Fail closed if either sector is missing. |
| **NVE continuation and tensor records** | Classical LJ NVE and position, velocity and force dumps. Current FH2 rejects NVE. Scalar pressure cannot recover shear. | Carry the fixed pair table and NVT endpoint through NVE, reproduce the two-segment P10 contract, reject wrong or repeated time points and test all channels at the splice. Require the exact row shapes above. Original analyzer limits are <10⁻⁸ atm for stress reconstruction, <10⁻⁸ kcal/mol for PE closure, <10⁻⁶ relative endpoint and fitted energy changes and <10⁻⁵ relative energy span. |
| **Green–Kubo and statistical reporting** | Typed quantities, `Result`, `Experiment`, file hashes and within-run block errors. | Let researchers request “shear viscosity by Green–Kubo, five modes, 2–4 ps” and receive units, window, per-replica evidence and uncertainty. Compare FFT with direct lag sums on synthetic traces. Test atm², volume and time factors, trapezoids, matrix closure, mean of fractions and Welch intervals on frozen data. Reject mixing P10 branches or presenting P25 as quantitative. |

Only LAMMPS is specified by the source. Neither the OpenMM nor GROMACS
classical LJ comparisons validate this interaction. No current backend
implements the complete article contract. Agreement on archived aggregates
checks analysis arithmetic alone. Independent simulations would require
predeclared statistical criteria and separate authorization.
