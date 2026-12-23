# Optimize an isolated molecule and check its harmonic modes

Use a neutral closed-shell singlet with 2–12 atoms. The workflow retains
the input, optimizes a copy, checks the final energy and forces, then
calculates unscaled harmonic wavenumbers at the verified geometry. The
frequency step explicitly reuses the same electronic model and provider.

## Try water

From a checkout, install one calculator plus the numerical tools. Add
`rdkit` for Studio or for 3D MOL/SDF input.

```bash
python -m pip install ".[vibrations,pyscf]"
python examples/water_frequencies.py --engine pyscf
```

```pycon
>>> from kidepolku import PySCF, Substance
>>> study = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> optimized = study.optimize(backend=PySCF(), max_steps=200)
>>> print(optimized.energy_change, optimized.directory / "optimized.xyz")
>>> modes = optimized.frequencies()
>>> print(modes.wavenumbers, modes.imaginary_modes, modes.warnings)
>>> print(modes.directory / "frequencies.csv")
```

The same operations work with a suitable `Molecule.quantum(...)` request
or a confirmed PubChem structure. Inspect the proposed geometry, charge,
multiplicity, connectivity and stereochemistry. In [Studio](STUDIO.md)
choose **Geometry optimization** or **Optimize + frequencies**. A complete
harmonic calculation needs six more gradient evaluations per atom.

Select any mode to inspect its mass-normalized Cartesian direction in
`modes.vectors`. Studio uses these vectors for **Play mode** and the
displacement slider. Zero and imaginary modes allow manual inspection
only. A saved set of modes with validated dipoles supports
`spectrum = modes.infrared_spectrum()` on [these IR profiles](INFRARED.md).
This reuses the displaced evaluations and checks their receipts.
The atom cap bounds local cost. Runtime and storage vary by engine.

| Example option | Python backend | Method and basis | Required installation |
|---|---|---|---|
| `pyscf` | `PySCF()` | RHF, STO-3G or 6-31G | `pyscf` extra |
| `psi4` | `Psi4()` | RHF, STO-3G or 6-31G | External `psi4` CLI |
| `tblite` | `TBLite()` | GFN1-xTB or GFN2-xTB, omit basis | `tblite` extra |
| `dftbplus` | `DFTBPlus()` | SCC-DFTB, omit basis | `dftb+` and pinned mio-1-1 |

All four require the `vibrations` extra. The example uses STO-3G or
GFN2-xTB where there is a choice. The molecular profiles cover H, C, N,
O and F except for SCC-DFTB, which excludes F. See [DFTB+ files and
required citations](NATIVE_SINGLE_POINTS.md). Keep the licences with any
copies of external parameters in gradient directories.

## Numerical contract

1. Optimize Cartesian positions in bohr with [SciPy BFGS](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-bfgs.html)
   and the chosen engine's gradients. Require optimizer success, then
   repeat the endpoint single point. Require a gradient Euclidean norm
   at most 1e-6 hartree/bohr, absolute energy agreement within 1e-8 hartree
   and no energy increase beyond that tolerance. An initially stationary
   point may take zero iterations. A stationary point can be a saddle.
2. Check the optimization and final calculation receipts. Displace
   each Cartesian coordinate by ±0.001 bohr at fixed electronic settings.
   Build each Cartesian Hessian column from the difference of the
   gradients divided by 0.002 bohr. Keep the raw matrix in
   `frequencies/hessian.json`. Reject nonfinite entries or a maximum
   absolute antisymmetry or translation residual above 1e-4 hartree/bohr².
   The translation residual sums each gradient axis over all atoms for
   each displacement. These are numerical screens, not physical accuracy bounds.
3. Symmetrize the Hessian and divide each entry by the square root
   of the two atomic masses' product. Use explicit `Atom.mass` values
   in g/mol where supplied. Otherwise use principal isotope masses from
   [PySCF 2.15.1, COMMON_ISOTOPE_MASSES](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/data/elements.py)
   rounded to six decimals. H 1.007825, C 12.000000, N 14.003074,
   O 15.994915 and F 18.998403 g/mol. Check the convention when
   comparing with a spectrum using average atomic weights.
4. Subtract the centre of mass. Construct the mass-weighted translations
   and rotations and diagonalize in their orthogonal complement. The ratio
   of smallest to largest rotational singular value must be at most 1e-8
   for a linear molecule (3N−5 modes) or at least 1e-4 for a nonlinear
   one (3N−6 modes). Intermediate ratios are rejected as ambiguous.
5. For eigenvalue λ in hartree/bohr² per g/mol, multiply its magnitude
   by the molar hartree in kJ/mol times 1e6 divided by the squared bohr
   length in metres. Take the square root and divide by 2π times
   29979245800 cm/s. A negative eigenvalue is represented by a negative
   wavenumber in cm⁻¹ in Python and CSV and marked imaginary in Studio.
   Check all imaginary modes. Magnitudes below 30 cm⁻¹ also trigger
   a numerical sensitivity warning. All modes remain in the output.

Keep the optimization directory. It contains the initial gradient, BFGS
trials, independent final gradient, `optimized.xyz` in Å and provenance.
Each displaced calculation has its own files and SHA-256 inventory.
The frequency receipt links them to the optimization, provider, masses,
displacement and residuals. Use an empty target directory for each run.
Forces in the API use kJ/mol/nm. Studio's harmonic CSV lists modes and
the result JSON also includes final forces and provenance.

## Verification and limits

Linux checks on 2026-12-23 used the idealized `Substance("water")`
geometry. The water example from PubChem in Studio starts from a
different embedding and may take a different number of steps.

| Backend and model | BFGS steps | ΔE (kJ/mol) | Harmonic wavenumbers (cm⁻¹) |
|---|---:|---:|---|
| PySCF RHF/STO-3G | 7 | −7.451332 | 2170.046, 4140.006, 4391.069 |
| Psi4 RHF/STO-3G | 7 | −7.451332 | 2170.046, 4140.006, 4391.070 |
| PySCF RHF/6-31G | 7 | −3.703735 | 1737.007, 3988.500, 4145.432 |
| tblite GFN1-xTB | 6 | −0.367485 | 1438.249, 3675.473, 3787.082 |
| tblite GFN2-xTB | 5 | −0.472368 | 1539.657, 3643.174, 3651.335 |
| DFTB+ SCC-DFTB | 8 | −0.931845 | 1525.096, 3712.386, 3983.795 |

For PySCF RHF, the maximum absolute difference from an analytic PySCF
Hessian and [harmonic analysis](https://pyscf.org/_modules/pyscf/hessian/thermo.html)
at matching optimized coordinates and isotope masses was 0.00192 cm⁻¹
for STO-3G and 0.00224 cm⁻¹ or less for 6-31G. The largest difference
between Psi4 and PySCF finite-difference results for STO-3G was below
0.00005 cm⁻¹. A separate two-atom harmonic spring checks SI conversion,
mass dependence, one linear vibrational mode and negative curvature.
Run `python -m pytest -q -rs tests/test_vibrations.py` for local checks.

The [native xTB optimization](XTB.md) remains separate. For water,
finite differences of its GFN2-xTB gradients at its tight endpoint gave
a maximum Hessian asymmetry of 0.01060 hartree/bohr² with the step above.
The native route therefore rejects this frequency workflow. Choose
tblite explicitly for the tested GFN profiles. No automatic fallback.

Agreement checks numerical implementation at specific geometries.
Changing model or basis can move the modes substantially. Inspect soft
modes, electronic convergence, geometry and alternative conformers.
This profile does not establish a global minimum, predict experimental
peak intensities, include solvent or account for anharmonicity.
