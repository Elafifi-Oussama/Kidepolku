# Feynman–Hibbs correction for a 12–6 pair

Kidepolku accepts **`order=2` only**. This retains the quadratic term in a
displacement expansion, proportional to ℏ². Use `LennardJones` for the
classical model. Compare equations before comparing labels across papers.

## Which order?

The primary sources below use different numbering. Equation numbers refer to
the linked author manuscripts. All external links in this section and the
parameter notes were checked on **2026-12-20 UTC**.

| Retained terms | [Rodríguez-Cantano et al. (2016)](https://doi.org/10.1021/acs.jpca.6b01926) | [Aasen et al. (2019)](https://doi.org/10.1063/1.5111364) | Kidepolku |
| --- | --- | --- | --- |
| Classical pair only | Bare, p = 0 | Mie-FH0 | `LennardJones` |
| Through ℏ² | FH2, p = 1 | Mie-FH1 | `FeynmanHibbsLennardJones` with `order=2` |
| Through ℏ⁴ | FH4, p = 2 | Mie-FH2 | Unsupported |

For inverse temperature $\beta=1/(k_B T)$ and the two-particle reduced mass
$\mu=m_1m_2/(m_1+m_2)$, define $D=\beta\hbar^2/(24\mu)$, a squared length.
The formal Gaussian average of a potential over a relative displacement is

$$
V_G(\mathbf r)=(4\pi D)^{-3/2}\int_{\mathbb R^3}
V(|\mathbf r+\mathbf u|)\exp[-|\mathbf u|^2/(4D)]\,d^3u .
$$

Each Cartesian displacement has variance $2D$. Odd moments vanish. Locally
expanding the potential gives the terms $D^n(\nabla^2)^n V/n!$. The first
correction has $n=1$, hence two spatial derivatives. See
[Rodríguez-Cantano et al., Eqs. (6)–(9)](https://arxiv.org/pdf/1602.07898#page=6)
and [Aasen et al., Eqs. (1)–(8)](https://spiral.imperial.ac.uk/server/api/core/bitstreams/f248ccab-a47f-4b65-8d18-f12e3dec4ead/content#page=2).

The unregularised Lennard-Jones core makes the literal integral divergent.
Near $s=|\mathbf r+\mathbf u|=0$ the Gaussian has positive weight at any
finite separation and $D>0$, while the repulsive radial integrand scales
as $s^2 s^{-12}=s^{-10}$. Kidepolku evaluates a **local truncation** at
positive separation. It never integrates through that singularity or
assumes that adding more terms will converge.

## Radial energy and force

For a smooth central pair in three dimensions the retained potential is

$$
W(r)=V(r)+D\left[V''(r)+\frac{2}{r}V'(r)\right].
$$

Write $x=(\sigma/r)^6$. Applying $\nabla^2 r^{-n}=n(n-1)r^{-n-2}$ to
$V=4\epsilon(x^2-x)$ gives

$$
W(r)=4\epsilon\left[x^2-x+\frac{D}{r^2}(132x^2-30x)\right],
$$

$$
F_r(r)=-W'(r)=\frac{4\epsilon}{r}
\left[12x^2-6x+\frac{D}{r^2}(1848x^2-240x)\right].
$$

Positive radial force means repulsion. Apply the correction to the smooth
pair before truncation. For an energy shift, subtract $W(r_c)$ below
the cutoff. This leaves interior forces unchanged. The energy and force
are zero at and beyond the cutoff. The one-sided force can jump there.
The corrected minimum solves $F_r=0$ inside the cutoff and generally moves
away from the classical $2^{1/6}\sigma$.

## Argon parameters and interpretation

- The [argon preset](PRESETS.md) takes $\sigma=3.405$ Å and
  $\epsilon/k_B=119.8$ K from [Ishiyama, Yano and Fujikawa (2004), Eq. (10)
  and following text](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/5842/PF16-8.pdf).
  The project uses 0.3405 nm and 0.996 kJ/mol after rounding, with a shifted
  cutoff at $2.5\sigma$. That cutoff and the application of the correction
  are project choices. The source paper used a 15 Å cutoff.
- The example uses the [NIST tabulated argon atomic weight](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Ar)
  for a molar mass of 39.948 g/mol. Two identical atoms give a reduced
  molar mass of 19.974 g/mol. Multiply its numerical value by
  $10^{-3}/N_A$ to obtain $\mu$ in kg per pair coordinate. Use
  $\hbar=h/(2\pi)$ and the [BIPM SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants).
  Multiply $D$ in m² by $10^{18}$ for lengths in nm.
- At fixed positive separation, $D$ vanishes as temperature or mass increases.
  At low temperature, low mass or small separation the correction can
  dominate. The truncation omits exchange and higher powers of ℏ.
  Applying it to empirical parameters can double count quantum effects.
  This example tests an implementation without fitting a new argon model.
- Keep the potential temperature fixed during a run. Engine energies describe
  the mechanical model at that temperature. A thermodynamic internal-energy
  estimator for an explicitly temperature-dependent interaction also needs
  the term $\beta\,\partial W/\partial\beta$ per pair, as in
  [Aasen et al., Eq. (61)](https://spiral.imperial.ac.uk/handle/10044/1/72226).
  Classical trajectories under these forces do not establish quantum dynamics.

## Use and inspect the model

Follow the [English](LANGUAGE_GUIDE.md) or [Arabic](LANGUAGE_GUIDE_AR.md)
example. For manual parameters and a single change, the following code
works offline without LAMMPS.

```python
from kidepolku import FeynmanHibbsLennardJones, K, g_per_mol, kJ_per_mol, nm

model = FeynmanHibbsLennardJones(
    epsilon=0.996 * kJ_per_mol,
    sigma=0.3405 * nm,
    cutoff=2.5 * 0.3405 * nm,
    temperature=85 * K,
    reduced_mass=19.974 * g_per_mol,
    order=2,
    shift=True,
)
argon = FeynmanHibbsLennardJones.for_substance("argon", temperature=85 * K, order=2)
assert model == argon
variant = argon.with_parameters(cutoff=0.9 * nm)
print(variant.parameters, variant.source, variant.limits, variant.overrides)
```

The manual object cites the method and labels the inputs as user-specified.
The preset also records the original parameters, their sources and net
overrides in `provenance.json`. Its initial temperature is supplied by the
researcher. Changing σ alone leaves the absolute cutoff unchanged.

### Guardrails and engine boundary

- Require positive temperature and reduced mass. Reject a repulsive
  correction ratio $132D/\sigma^2$ above 0.10 at σ. At 85 K for this
  argon model the ratio is 0.01355. The 10% screen is a conservative
  project choice. Passing it provides no proof of convergence.
- Refuse evaluations below $0.65\sigma$ and cutoffs at or below σ.
  The LAMMPS grid additionally caps the cutoff at $4\sigma$ to limit
  interpolation spacing, and requires less than half the shortest side.
  These bounds define the implementation domain. The quoted interpolation
  errors apply only to the tested cases.
- Only local **LAMMPS NVT** is supported. Use one neutral species,
  with each molar mass twice the reduced molar mass. The NVT target must
  equal the fixed temperature used to construct the table. Instantaneous
  kinetic temperature does not update the interaction. NVE, NPT, OpenMM
  and GROMACS execution are rejected for this potential. Local and Slurm
  plans cannot execute it.
- `LAMMPS().prepare(study, steps=20_000)` writes `system.data`, `in.lammps`,
  `fh2.table` and `provenance.json` without starting the executable. The
  table hash is included in both plan and execution records. Edits change
  the experiment and invalidate that hash. Preserve the original.
- Following [LAMMPS pair_style table](https://docs.lammps.org/pair_table.html)
  and [units real](https://docs.lammps.org/units.html) (accessed 2026-12-20),
  the file and linear interpolation grid both use 32,769 points uniform in
  squared distance. Convert nm to Å by multiplying by 10, kJ/mol to kcal/mol
  by dividing by 4.184 and kJ/(mol nm) to kcal/(mol Å) by dividing by 41.84.
  Use the interior limit at the last node, including its nonzero radial
  force. LAMMPS excludes pairs at and beyond the cutoff. The analytic
  evaluator treats a relative difference of at most 1e-15 as equality
  there to handle floating-point roundoff. No extrapolation into the core
  is permitted. Independent interpolation of energy and force can introduce
  small inconsistencies in their derivative relation.

### Verification

At 85 K the coefficient is $1.1904871962\times10^{-5}$ nm². The minimum
of the shifted pair occurs at 0.3827841762444096 nm. Its energy is
−0.97398074137 kJ/mol. The shift does not move the minimum.

[Core tests](../tests/test_feynman_hibbs.py) use 85-digit decimal arithmetic,
a Cartesian six-neighbour Laplacian and a separate central difference for
the force. They compare 40, 85 and 200 K at 0.93, 1, 1.12, 1.36 and 2.3 σ.
The largest observed absolute errors were 5.78 × 10⁻¹⁵ kJ/mol and
3.42 × 10⁻¹³ kJ/(mol nm), rounded up. Increasing either mass or temperature
by a factor of ten reduces the correction by ten. At a factor of 10¹⁰
the tested values agree with classical LJ within 10⁻⁹ in these units.

[Real pair tests](../tests/test_fh_lammps.py) read the step-zero energy
and the second atom's axial force from LAMMPS 22 Jul 2025 Update 4.
Selected results at 85 K follow. Energies are in kJ/mol and forces in
kJ/(mol nm). The small residual at the minimum comes from interpolation.

| Distance (nm) | Analytic energy | LAMMPS energy | Analytic force | LAMMPS force |
| ---: | ---: | ---: | ---: | ---: |
| 0.3405 | 0.057985833 | 0.057986222 | 72.13451698 | 72.13453801 |
| 0.3827841762444096 | −0.973980741 | −0.973980698 | ≈0 | 0.00000275 |
| 0.4200 | −0.793166708 | −0.793166708 | −6.93151583 | −6.93151549 |
| 0.85125 | 0 | 0 | 0 | 0 |

## Paired argon runs

Run `OMP_NUM_THREADS=1 python examples/feynman_hibbs_argon.py` with
`lmp` on PATH. The [example](../examples/feynman_hibbs_argon.py)
uses the same 216 atoms on a 6 × 6 × 6 grid in a 2.2 nm cube for both
potentials. NVT targets 85 K with 200 fs damping. Each member of a pair
starts with the same seed, sites and velocity prescription. Each run lasts
20,000 steps of 2 fs. The first 4,000 steps are excluded. The retained
1,600 samples at stride 10 make 16 blocks of 100 for within-run estimates.

For the comparison use one mean per seed per model. The uncertainty is
the sample standard deviation of six means divided by √6. For the last
column subtract within each pair first, then apply the same estimator to
the six differences. Energies refer to moles of whole simulation boxes.

| Observable | Classical LJ | FH2 | FH2 minus LJ |
| --- | ---: | ---: | ---: |
| Temperature (K) | 85.090 ± 0.185 | 84.923 ± 0.115 | −0.168 ± 0.205 |
| Pressure (bar) | 89.51 ± 5.50 | 119.82 ± 5.70 | +30.31 ± 9.97 |
| Potential energy (kJ/mol) | −1068.09 ± 0.56 | −1063.90 ± 0.43 | +4.19 ± 0.83 |
| Mechanical total energy (kJ/mol) | −839.92 ± 0.84 | −836.18 ± 0.60 | +3.74 ± 1.10 |

For seeds 42, 137, 281, 503, 761 and 997 the pressure changes in bar
were +61.34, +18.20, +56.42, +0.98, +32.69 and +12.21. The twelve
runs took about 31 seconds in this environment. Independent seeds do
not remove shared preparation bias. Six pairs and 32 ps of retained
data per run do not establish equilibration, block independence or
experimental accuracy. The comparison includes interpolation error
because the classical model uses native `lj/cut`.
