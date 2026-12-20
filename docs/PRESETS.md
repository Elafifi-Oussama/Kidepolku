# Inspecting a potential before a run

The classical LJ catalogue has one entry, `argon-lj-12-6` in database version `1`. It reproduces the [argon example](../examples/lennard_jones_lammps.py) offline. Use the resulting object as the `potential` in a `Simulation`. Keep the atom mass, charge, initial positions, box and run protocol explicit.

```python
from kidepolku import LennardJones, nm

argon = LennardJones.for_substance("argon")
print(argon.parameters)
print(argon.source)
print(argon.preset)

longer = argon.with_parameters(cutoff=0.9 * nm)
print(longer.overrides)
assert longer.source == argon.source
assert longer == LennardJones.for_substance("argon", cutoff=0.9 * nm)
```

A change creates a new, checked object. Inspecting or editing the returned parameter dictionary leaves the original unchanged. Changing only `sigma` keeps the absolute cutoff fixed. To preserve the ratio instead, set both in one call, e.g. `argon.with_parameters(sigma=0.36 * nm, cutoff=2.5 * 0.36 * nm)`. Check the cutoff against half the shortest box length before using periodic boundaries.

## Why these numbers?

All external sources below were consulted on 2026-12-19.

| Quantity | Value in Kidepolku | Basis |
| --- | --- | --- |
| σ | 0.3405 nm | 3.405 Å in Eq. (10) and the text immediately following it in [Ishiyama, Yano and Fujikawa, Physics of Fluids 16, 2899–2906 (2004)](https://doi.org/10.1063/1.1763936), [author archive](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/5842/PF16-8.pdf), p. 2900 |
| ε | 0.996 kJ/mol | The same paper uses ε/k_B = 119.8 K. Multiply by [the molar gas constant R](https://physics.nist.gov/cgi-bin/cuu/Value?r) and divide by 1000 to obtain approximately 0.99607262 kJ/mol. The benchmark rounds to three significant figures. |
| Cutoff | 2.5σ, about 0.85125 nm | Project choice for the [existing 216-site benchmark](LAMMPS_VERIFICATION.md). The paper uses 15 Å (p. 2901). |
| Shift | `True`, no tail correction | Project choice for a continuous pair energy at the cutoff. The force can still jump. |

For a separation *r* below the cutoff *c*, the [LAMMPS 12–6 form](https://docs.lammps.org/pair_lj.html) is
`U(r) = 4ε [(σ/r)^12 − (σ/r)^6]`. The preset subtracts `U(c)` from this expression below *c*. Pair energy and force are zero at and beyond *c*. [Energy shifting](https://docs.lammps.org/pair_modify.html) leaves interior forces unchanged. The manual constructor keeps its original `shift=False` default.

This is a neutral, single-species benchmark. Inspect phase behavior, sampling and cutoff sensitivity before interpreting a pressure. The cited study changes its interaction model at low temperatures and uses a different geometry and protocol. A reference for the two parameters does not validate our simulation or your changes. Other noble-gas fits, for example [Della Valle and Venuti, Table I](https://arxiv.org/pdf/cond-mat/9805048), target low-temperature solid densities. This catalogue does not assume their transfer to fluid benchmarks.

## Audit a replacement

In `provenance.json`, `inputs.potential` contains the effective values. Its optional `preset` entry contains the original name, substance, database version, formula, source, limitations, defaults and effective overrides. Quantities use the units in the keys, including `cutoff_nm` and `epsilon_kJ_per_mol`. The override list records net differences from the reference. Restoring a value removes that difference. The citation always applies to the starting parameters. A manual potential has `source is None` and no preset in provenance, even if its numbers match exactly.

Each model family can own a separate catalogue of immutable `Preset` records with typed defaults. Changed reference values or scientific attribution require a new database version and tests. Water models, force fields and protocol presets are future work.


## Temperature-dependent argon

[The FH2 model](FEYNMAN_HIBBS.md) uses the cited argon parameters above.
The temperature is a required input. The first chosen temperature becomes
the baseline for tracking changes made by `with_parameters`. Changing
the temperature changes the pair interaction. Keep the NVT target in sync.
