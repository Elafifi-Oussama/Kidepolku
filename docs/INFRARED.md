# Inspect the vibrations and infrared spectrum of a molecule

For an isolated water molecule, the first question is often which atoms move
together. The next is how strongly each vibration couples to an electric field.
Studio connects each calculated line to the displacement of every atom.

## Run the water example

From a source checkout with Python 3.11 or 3.12, run

```bash
python -m pip install ".[vibrations,pyscf]"
python examples/water_ir.py
```

The example explicitly selects the engine, method, charge and spin.

```pycon
>>> from kidepolku import PySCF, Substance
>>> water = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> for choice in water.engines_for("infrared"):
...     print(choice.engine, choice.workload, choice.reason)
>>> optimized = water.optimize(backend=PySCF())
>>> spectrum = optimized.infrared_spectrum()
>>> print(spectrum.wavenumbers, spectrum.intensities)
>>> print(spectrum.plot())
```

If you have already called `modes = optimized.frequencies()`, use
`spectrum = modes.infrared_spectrum()` instead. It uses the saved dipoles
without launching another electronic calculation. The results directory
`frequencies/infrared/` contains `infrared.csv`, `infrared.svg` and
`provenance.json`. Use `spectrum.export_csv("water.csv")` or
`spectrum.plot("water.svg")` to write new copies. Existing files are protected.

## Choose a calculation

* `water.engines_for(task)` preserves the study's method, basis, charge and
  spin. Here only PySCF and Psi4 have an RHF/STO-3G IR profile.
* `water.molecule.engines_for(task)` compares model choices for a neutral
  singlet. Select `point`, `optimize`, `frequencies` or `infrared`.
  [Studio](STUDIO.md) offers the same comparison under **Compare engines**.
* Read `available`, `reason`, `experimental` and `workload` before choosing.
  The check uses local discovery, input translation and applicable external
  data requirements. A detected installation can still fail at runtime.
  The comparison starts no calculation, ranks detected options first and
  never switches the requested model on its own.

The workload estimate counts evaluations. Each energy/force point costs
one evaluation. Optimization depends on convergence and line searches.
Frequencies and IR both add exactly 6N gradient evaluations after optimization
for N atoms. For water this means 18 extra evaluations, with 7 Gaussian
basis functions for RHF/STO-3G or 13 for RHF/6-31G. These counts do not
predict elapsed time, cost in money or accuracy.

## Model and units

The [harmonic profile](VIBRATIONS.md) accepts isolated neutral singlets with
2–12 atoms drawn from H, C, N, O and F, subject to provider limits.
The IR routes tested on water are

| Provider | Method | Total dipole in e·bohr |
|---|---|---|
| [PySCF](https://pyscf.org/_modules/pyscf/scf/hf.html) | RHF, STO-3G or 6-31G | `dip_moment(unit="AU")` |
| [Psi4](https://psicode.org/psi4manual/master/api/psi4.core.MintsHelper.html) | RHF, STO-3G or 6-31G | Nuclear dipole plus the contraction of the AO dipole matrices with twice the alpha density in C1 |
| [tblite](https://tblite.readthedocs.io/en/latest/api/python.html) | GFN2-xTB | Result property `dipole` |
| [DFTB+](NATIVE_SINGLE_POINTS.md) | SCC-DFTB, external mio-1-1, H/C/N/O only | Atomic-unit dipole row in `detailed.out` |

For each Cartesian coordinate, take the central difference of the total
dipole at the same ±0.001 bohr displacements as the gradients. This gives
a 3 × 3N Jacobian J in elementary charges. The Hessian calculation removes
rigid motion and back-transforms its eigenvectors into Cartesian directions
L in the original atom order. For each mode, the sum of mass times squared
displacement is one, with masses in g/mol. `modes.vectors` has shape
(modes, atoms, 3) in (g/mol)⁻¹ᐟ². The sign of an eigenvector is arbitrary.
Within a degenerate subspace individual directions may rotate.

For each mode k the double-harmonic integrated intensity in km/mol is

```text
I_k = [N_A² e² / (12 ε₀ c²)] ||J L_k||²
```

Using SI constants gives a multiplier of approximately 974.88011.
The g/kg and m/km conversions cancel. The implementation uses the exact
SI values for the Avogadro constant, elementary charge and speed of light,
and the [2022 vacuum permittivity](https://physics.nist.gov/cgi-bin/cuu/Value?ep0).
For a neutral molecule every translation must leave the total dipole
unchanged. Reject a maximum absolute component of the derivative summed
over atoms above 0.0001 e. In the water check GFN1-xTB through tblite
gave about 0.000291 e, so that profile remains limited to energies,
optimization and vibrations. Native xTB retains its separate optimization route.

IR also rejects zero or imaginary modes, missing or nonfinite dipoles,
and changes to the frequency receipt, ordered vectors or hashed displaced
electronic outputs. Inspect all warnings, especially for soft modes. The
IR receipt stores J, the largest translation residual, the factor and the
frequency receipt hash. Retain the full calculation directory.

## Numerical checks

For `Substance("water")` with PySCF 2.15.1 and RHF/STO-3G, compare with
[Psi4 1.3.2 native harmonic analysis](https://github.com/psi4/psi4/blob/v1.3.2/psi4/driver/qcdb/vib.py)
on the same optimized coordinates. Only the three vibrational modes
enter this comparison.

| Mode | Kidepolku cm⁻¹ | Native Psi4 cm⁻¹ | Kidepolku km/mol | Native Psi4 km/mol |
|---|---:|---:|---:|---:|
| 1 | 2170.04572 | 2170.0476 | 7.237633 | 7.237623 |
| 2 | 4140.00620 | 4140.0056 | 44.287167 | 44.287179 |
| 3 | 4391.06949 | 4391.0687 | 29.973263 | 29.972209 |

The largest difference in intensity was 0.001055 km/mol rounded up.
The regression tolerance is 0.005 km/mol. A separate two-site check with
opposite unit effective charges and unit masses gives twice the multiplier.
Changing the mode sign or rotating the stretch preserves that intensity.
Run `python -m pytest -q tests/test_infrared.py tests/test_vibrations.py`.

To repeat the independent check, save the following as `freq.dat` and run
`psi4 -i freq.dat -o freq.out -n 1`.

```text
memory 512 MB
molecule mol {
0 1
O 0.000000000000001 -0.000000000000000 -0.061483121478904
H -0.000000000000001 -1.432562819775026 1.140010796647299
H 0.000000000000000 1.432562819775018 1.140010796647301
units bohr
symmetry c1
no_com
no_reorient
}
set {
 basis sto-3g
 reference rhf
 scf_type pk
 guess core
 e_convergence 10
 d_convergence 9
 maxiter 100
 fail_on_maxiter true
}
e, wfn = frequency('scf', return_wfn=True)
print(list(wfn.frequency_analysis))
print(wfn.frequency_analysis.get("IR_intensity"))
```

The model matters. Switching the PySCF calculation to RHF/6-31G and
reoptimizing gave intensities of 123.0555, 2.9552 and 54.3071 km/mol in
increasing wavenumber order. Studio's PubChem water starts at a different
geometry and may differ slightly after optimization. These are isolated,
unscaled harmonic sticks. The calculation omits anharmonicity, temperature
effects, solvent, line broadening and experimental instrument response.
Agreement between programs checks the implementation at this geometry.
It cannot establish agreement with a measured spectrum.
