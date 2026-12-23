# A fixed molecule in CP2K

Use this optional backend for a neutral, closed-shell PBE single point in
vacuum. It returns energy in kJ/mol and ordered Cartesian forces in
kJ/mol/nm. The shared input can come from the [visual chooser](COMPOUND_SEARCH.md),
a named structure or an explicit molecule. The following preview runs
without an engine or network access.

```python
from kidepolku import CP2K, Substance

study = Substance("water").quantum(
    method="PBE", basis="DZVP-MOLOPT-GTH", charge=0, multiplicity=1
)
engine = CP2K()
print(study.parameters)
print(study.translate(backend=engine))
```

For execution, install CP2K separately. The tested Linux executable
reported version 2025.1. Put `cp2k` on PATH and set `CP2K_DATA_DIR`
to its matching data folder containing `BASIS_MOLOPT` and
`GTH_POTENTIALS`. You may instead supply `CP2K(executable=..., data_dir=...)`.
`kidepolku doctor` only checks executable presence. It does not validate
data files, build options or versions. A run uses one local process with
one OpenMP thread unless the environment specifies otherwise.

```python
result = study.run(backend=engine)
print(result.energy, result.forces[0])
print(result.export_csv(result.directory / "result.csv"))
```

Keep the directory. It contains the native input, output, hashes of
both local libraries, the electronic result and provenance. Local CP2K
logs may include machine and account details. Review before sharing.

## Which model is being run?

- Quickstep GPW with PBE and DZVP-MOLOPT-GTH. Explicit GTH-PBE potentials
  use 1, 4, 5, 6 and 7 valence electrons for H, C, N, O and F respectively.
  The chosen pseudopotentials replace the heavier atoms' core electrons.
  Report the model together with the energy. Absolute energies from
  all-electron RHF or PBE0, GFN2-xTB and this PBE model have different
  references.
- The cube uses nonperiodic boundaries and the wavelet Poisson solver.
  Input positions are in bohr. For the greatest absolute Cartesian
  component `a`, the side is `max(24, 2 * ceil(10 + a))` bohr. Translation
  by half a side per axis preserves orientation and gives the nuclei
  at least 10 bohr of padding. Supply coordinates within ±10 bohr per
  axis about the origin. No periodic cells, charged systems, open shells,
  geometry optimisation, dynamics or force-field assignment in this route.
- The grid cutoff is 400 Ry with a relative cutoff of 50 Ry. The SCF
  threshold is 1e-8 with up to 100 steps. The reader checks convergence,
  model, geometry, atom order, units and force rows. CP2K outputs **forces**.
  The adapter negates them once to store gradients in atomic units.
  The common converter returns the physical force. An unrecognised layout
  or failed calculation stops the run. There is no method substitution.

## Numerical check

For O at (0, 0, 0) and H at (±1.43, 1.10, 0) bohr, the total energy
was −17.220609123675221 hartree. Moving only the positive-x hydrogen
by −0.001 and +0.001 bohr gave −17.220595500613939 and
−17.220622350144808 hartree on the same grid. The negative centred
difference was 0.013424765434 hartree/bohr, compared with CP2K's
0.0134246185. The absolute difference was 1.47 × 10⁻⁷ hartree/bohr.
The total force residual was 1.58 × 10⁻⁴ hartree/bohr. Test grid,
basis, padding and electronic convergence for your own observable.
This one derivative check cannot establish general chemical accuracy.

References: [CP2K 2025.1 manual](https://manual.cp2k.org/cp2k-2025_1-branch/),
[Quickstep](https://doi.org/10.1016/j.cpc.2004.12.014) and
[MOLOPT basis sets](https://doi.org/10.1063/1.2770708).
