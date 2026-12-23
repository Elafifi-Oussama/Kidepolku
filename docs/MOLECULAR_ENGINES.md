# Choosing a molecular single point

For RHF with Psi4, SCC-DFTB with DFTB+ or molecular PBE/PAW with
Quantum ESPRESSO see [external inputs and force checks](NATIVE_SINGLE_POINTS.md).

Use a fixed geometry to ask for the electronic energy and its derivatives,
or for a PM7 heat of formation and its derivatives. All three profiles
below accept an isolated closed-shell singlet with H, C, N, O and F.
Studio assumes charge zero. An even electron count alone cannot establish
the ground-state multiplicity. Confirm the chemistry before running.

| Provider | Purpose | Local evidence |
| --- | --- | --- |
| [tblite](https://tblite.readthedocs.io/en/latest/api/python.html) | GFN1-xTB or GFN2-xTB without an external basis or an xTB executable | Python binding 0.8.0, Linux, energy and gradient checked |
| [OpenMOPAC](https://openmopac.net/Manual/pm7.html) | Neutral PM7 heat of formation and forces | MOPAC 23.1.2 on Linux, output and derivative checked |
| [ORCA](https://www.faccts.de/docs/orca/6.1/manual/) | Experimental RHF with STO-3G or 6-31G | Input and synthetic parser tests only. A licensed installation was unavailable |

These are optional providers. No external binaries are bundled. All three
profiles are single points. Use the existing [xTB](XTB.md) route for
GFN2-xTB optimization. For [RHF or PBE0](QUANTUM.md) with a locally
tested engine use PySCF or NWChem. For isolated PBE see [CP2K](CP2K.md).

## Same input, explicit method

From a checkout, run the following in a virtual environment with a
compatible tblite wheel. For small tests one OpenMP thread is sufficient.

```bash
python -m pip install ".[rdkit,tblite]"
kidepolku doctor
kidepolku studio --offline
```

The Python equivalent for the saved caffeine example is

```pycon
>>> from kidepolku import MOPAC, TBLite
>>> from kidepolku.studio import example
>>> compound = example(cid=2519)
>>> study = compound.quantum(
...     confirm_cid=2519, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
... )
>>> print(study.translate(backend=TBLite()))
>>> point = study.run(backend=TBLite())
>>> print(point.energy_kind, point.energy, len(point.forces))
>>> pm7 = compound.quantum(confirm_cid=2519, seed=42, method="PM7", charge=0, multiplicity=1)
>>> heat = pm7.run(backend=MOPAC())
>>> print(heat.energy_kind, heat.energy)
```

The last calculation needs OpenMOPAC on PATH. The Python API also accepts
`MOPAC(executable="/path/to/mopac")`. On our seed-42 caffeine geometry
(24 atoms), tblite GFN2-xTB gave −110594.133846 kJ/mol total energy.
PM7 gave −76.687226 kJ/mol heat of formation. These quantities use
different reference states. Their difference is physically meaningless.
Both calculations used a single starting conformer with no relaxation,
solvent or thermal sampling.

### What gets translated

* tblite receives atomic numbers in the input order, Cartesian coordinates
  in bohr, charge, zero unpaired electrons, accuracy 0.1 and electronic
  temperature 300 K converted to hartree using the Boltzmann constant.
  Inspect `tblite.json`. The library returns hartree and hartree/bohr.
* MOPAC uses [1SCF](https://openmopac.net/Manual/one_scf.html),
  [GRADIENTS](https://openmopac.net/Manual/gradients.html) and
  [AUX(PRECISION=9)](https://openmopac.net/Manual/auxiliary.html)
  with XYZ, PRECISE and charge zero. All Cartesian derivative flags are
  enabled. Inspect `point.mop`, `point.out` and `point.aux`. The reader checks
  SCF success, method, valence count, symbols and both coordinate arrays.
  For PM7, `point.energy_kind` and the CSV observable are
  `heat_of_formation`. Multiply kcal/mol by 4.184 for kJ/mol. Multiply
  kcal/mol/Å by −41.84 for force in kJ/mol/nm. The internal conversion to
  atomic units does not turn the heat of formation into a total energy.
* ORCA requires explicit opt-in. Set `KIDEPOLKU_ORCA` to an absolute path
  to a licensed ORCA 6 executable or supply `ORCA(executable=...)`.
  Studio never searches PATH for a program named orca. The profile uses
  one process, TightSCF, EnGrad and [bohr input](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/coordinates.html)
  with no symmetry request. It checks the termination log and expects a
  native `point.engrad` containing count, energy in hartree, gradient in
  hartree/bohr and atomic numbers with coordinates in bohr. It rejects
  a missing atom block or mismatched order, coordinates or energy.
  File compatibility and numerical agreement still need a native check
  against an identical RHF geometry and basis using PySCF or NWChem.
  Do not treat executable detection or a successful translation as validation.

## Numerical checks

For a reproducible finite-difference test use this single XYZ frame in Å.
The origin, orientation and decimal values matter for the guard below.

```text
3
Water test in angstrom
O 0 0 0
H 0.968 0 0
H -0.212 0.948 0
```

The central difference uses the negative change in the reported scalar
over a displacement of ±0.000001 nm in the first H atom's x coordinate.
Forces are in kJ/mol/nm. The regression tolerance is 0.05 kJ/mol/nm.

| Profile | Scalar (kJ/mol) | Native force | Central difference | Absolute difference |
| --- | ---: | ---: | ---: | ---: |
| tblite GFN1-xTB | −15144.472990 | −354.497501 | −354.496586 | 0.000915 |
| tblite GFN2-xTB | −13311.207757 | −286.094808 | −286.094452 | 0.000355 |
| MOPAC PM7 heat of formation | −241.171720 | −241.616264 | −241.626466 | 0.010202 |

**Orientation check.** With this exact axis-aligned input the local
xTB 6.7.1 executable produced a first-H y force of −666.90699 kJ/mol/nm.
The central difference was about −288.537 and tblite gave −288.53776.
The xTB gradient had net torque 0.01395 hartree. For isolated xTB gradient
evaluations Kidepolku now rejects a torque norm above 0.0001 hartree
about the first nucleus. This numerical guard detects gross violations of
rotational invariance. It cannot certify every force. A rejection keeps the
native files, returns no successful result and never changes the
coordinates or switches providers. The cause in the executable is unresolved.

In a **separate** test with the first H at (0.968, 0.001, 0) Å, GFN2-xTB
from tblite and xTB agreed to 0.00000670 kJ/mol in energy and
0.001096 kJ/mol/nm in the largest force component difference.
See `tests/test_extra_quantum.py`. These checks concern implementation
and consistency on small examples. They do not measure predictive accuracy.
