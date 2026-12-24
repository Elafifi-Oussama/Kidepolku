# From a public compound name to a relaxed geometry

Use an English name to inspect an identity, generate one reproducible
3D starting geometry and run the local [xTB program](https://xtb-docs.readthedocs.io/).
The model is [GFN2-xTB, Bannwarth, Ehlert and Grimme (2019)](https://doi.org/10.1021/acs.jctc.8b01176).
The executable and its parameters are external. Kidepolku neither vendors
the program nor changes its licence. The implementation uses native xTB
optimisation and gradients. PySCF and NWChem can evaluate the resulting
geometry separately.

For a neutral PubChem compound, pass `geometry=result` to
[`compound.dissolve(...)`](SOLUTION.md) to start classical dynamics in
explicit water. This transfers the verified geometry only. The charge
model and potential change when switching from xTB to classical dynamics.

## Optional preparation and implicit solvent

Try a saved example with RDKit and the native xTB executable installed.
Omit `pre_optimize` to keep the seeded ETKDGv3 geometry. If requested,
MMFF94 relaxes the solute in vacuum before either calculation.

```python
from kidepolku import XTB
from kidepolku.studio import example

gas = example(cid=702).quantum(
    confirm_cid=702,
    charge=0,
    multiplicity=1,
    seed=42,
    method="GFN2-xTB",
    pre_optimize="MMFF94",
)
wet = gas.in_solvent("water")
print(gas.run(backend=XTB()).energy)
print(wet.run(backend=XTB()).energy)
```

`in_solvent` returns a new study with identical coordinates. Use
`wet.optimize(backend=XTB())` to relax them in the continuum instead.
This route accepts neutral GFN2-xTB singlets and one of `water`, `methanol`,
`ethanol`, `acetone`, `acetonitrile`, `dmso`, `thf`, `dioxane`, `chcl3`,
`hexane`, `benzene` or `toluene`. The [xTB solvation model](https://xtb-docs.readthedocs.io/en/latest/gbsa.html)
represents a continuous medium. It adds no solvent atoms. The reported
`alpb_total_energy` is the model total at the chosen geometry. These
single points alone cannot determine solubility or a solvation free energy.

Kidepolku passes `--alpb <name> --input solvation.inp` and sets the
`$gbsa` grid to 5,810 points per atom. The default 230-point grid left
excessive residual torque in some local tests. The torque threshold stays
at 0.0001 hartree. Native output must confirm ALPB, the solvent, internal
GFN2-xTB parameters, grid, 298.15 K solvent temperature and the
`gsolv [1 M gas/solution]` reference. This check also applies to the
optimizer and its endpoint evaluations. Other engines and spectra reject
this option. No automatic gas-phase fallback occurs.

With xTB 6.7.1 on Linux the ethanol example gave −29913.240 kJ/mol in
vacuum and −29930.601 kJ/mol in implicit water. With no MMFF94 step the
corresponding energies were −29886.369 and −29905.722 kJ/mol. For acetone
(CID 180, seed 42, no pre-optimization) the first atom's x force agreed
with central energy differences within 0.006 kJ/mol/nm across all 12
solvents at step sizes 0.00001 and 0.000002 nm. This checks one force
component for internal consistency. It cannot establish experimental accuracy.

## Try it locally

Install xTB with its matching data files following the
[installation guide](https://xtb-docs.readthedocs.io/en/latest/setup.html).
The tested system ran xTB 6.7.1 on Linux x86-64 on one CPU thread. Make
`xtb` available on PATH or pass `XTB(executable="/path/to/xtb")` in Python.
Use the same Python environment for installation and execution. From the
project checkout, run

```bash
python -m pip install '.[rdkit]'
xtb --version
kidepolku doctor
python examples/pubchem_xtb.py acetone
```

The last command sends the compound name to the public PubChem PUG REST
service on a cache miss. Inspect the printed CID, formula, charge, SMILES
and compound page. Check stereochemistry and protonation. Only after
confirming [CID 180](https://pubchem.ncbi.nlm.nih.gov/compound/180) as
neutral acetone, reuse the record without a network request.

```bash
python examples/pubchem_xtb.py acetone --offline --confirm-cid 180 --charge 0 --seed 42
```

Use `--dry-run` with that command to inspect coordinates and arguments
without running xTB. Use a new `--output` folder for each run. An integer
CID also works as the first argument. Cache keys are specific to the
query. A name and a CID have separate URLs. The default cache is under
`$XDG_CACHE_HOME/kidepolku/bio` or `~/.cache/kidepolku/bio`.

## The Python workflow

```python
from kidepolku import Ligand, XTB

compound = Ligand.from_pubchem("acetone")
print(compound.cid, compound.formula, compound.charge, compound.smiles)
```

After reviewing the public record, supply your expected identity and state.

```python
study = compound.quantum(
    confirm_cid=180, charge=0, multiplicity=1, seed=42, method="GFN2-xTB"
)
print(study.parameters)
engine = XTB()
print(study.translate(backend=engine))
print(engine.command(study, max_steps=200))
result = study.optimize(backend=engine, max_steps=200)
print(result.iterations, result.initial.energy, result.energy, result.energy_change)
print(result.directory / "optimized.xyz")
result.export_csv(result.directory / "results.csv")
```

Use `study.run(backend=XTB())` for one energy and ordered forces at the
input positions. Optimisation returns a new molecule and retains the
original. To perform a [second calculation](QUANTUM.md) on the relaxed
nuclei, install the chosen provider and reuse the result. The request keeps
the charge, multiplicity, PubChem preparation and final study fingerprint.

```python
from kidepolku import NWChem, PySCF

followup = result.quantum(method="RHF", basis="6-31G")
for backend in (PySCF(), NWChem()):
    print(followup.run(backend=backend).energy)
```

Compare engines at the same model and geometry. Different Hamiltonians
have different energy zeros. An xTB to RHF energy difference is **not**
a relaxation energy.

## Without a database

With the core and local xTB, the following route needs neither a network
connection nor RDKit.

```python
from kidepolku import Substance, XTB

water = Substance("water").quantum(method="GFN2-xTB", charge=0, multiplicity=1)
relaxed = water.optimize(backend=XTB())
print(relaxed.energy_change)
```

You can also call `Molecule.from_file("my.xyz", unit=angstrom).quantum(...)`
with one explicit frame and the same method arguments. Import `Molecule`
and `angstrom` from Kidepolku. For confidential structures use a local
file. The five fixed [templates](../src/kidepolku/_geometries.py) and
the two named alcohols are available. The alcohols require RDKit and an
explicit seed.

## Checks and boundaries

- [PubChem PUG REST](https://doi.org/10.1093/nar/gky294) provides the identity
  and SMILES. The cached JSON has its own SHA-256, retrieval time, source
  URL and citation. The database terms continue to apply. RDKit 2025.9.6
  generates one conformer locally with ETKDGv3, explicit hydrogens, one
  thread and the supplied seed. The coordinates are not experimental or
  downloaded 3D coordinates. Conformer counts do not select a structure.
- The PubChem route rejects a different CID or charge, changed records,
  missing SMILES, disconnected fragments, isotopes, radicals, atom maps,
  unsupported elements and unresolved stereochemistry. Formula and formal
  charge must agree with the graph. Supported stereo covers specified
  tetrahedral centres and double bonds. Ordered elements, stereo inferred
  from coordinates and distance-based connectivity (RDKit covalent radii
  with factor 1.3) are checked before running and again on the final
  geometry. This conservative screen may reject unusual structures. It
  cannot establish chemical stability, bond orders from distances, a
  solution protonation state or global minimum.
- The current electronic profile uses H, C, N, O and F, an explicit integer
  charge number and a singlet. GFN2-xTB uses its own parametrisation, with
  zero unpaired electrons, 300 K electronic smearing, accuracy 0.1 and
  restart disabled. The electronic temperature does not set a simulation
  bath. The valence electron count excludes two core electrons per heavy
  atom here. Optimised ions must retain the charge and spin in the native
  `$eht` record. Hydroxide and ammonium were checked as explicit ions.
  XYZ does not encode this state. Use `result.quantum(...)` to retain it
  or specify it explicitly if importing an XYZ again.
  Do not pass an external basis. Solvent is off by default. This provider
  has no frequency calculation, molecular dynamics or statistical error estimate.
- Native `coord` files use bohr. Kidepolku checks the log, JSON and
  gradient, including method, state, energy, nuclear order and coordinates.
  [Conversion constants](QUANTUM.md) give kJ/mol and negative derivatives
  in kJ/mol/nm. `optimized.xyz` uses Å. CSV contains one molecular energy
  and one vector per atom, in input order.
- `initial/`, `optimization/` and `final/` retain separate inputs, command
  records, raw files and inventories. The executable hash and the parent
  study hash help trace each run. The root inventory links their hashes.
  Native logs can contain local paths. Preserve the complete folder locally.
  User exports made afterwards are separate from the run inventory.
- Optimisation uses xTB's tight threshold. In a one-cycle water control
  the process exited with status zero and wrote an output structure even
  though the geometry failed to converge. Kidepolku requires the explicit
  convergence report and an iteration count within the requested budget.
  A fresh gradient at the returned geometry must have norm at most
  0.0008 hartree/bohr, agree with the final energy within 0.000001 hartree
  and avoid any energy increase above 0.0000001 hartree from the initial
  evaluation. An unsuccessful run has no accepted root result. A converged
  geometry can still be a saddle point. Review molecular identity and
  consider multiple conformers and vibrational analysis separately.

## Local observations

All four records below were fetched by name from PubChem and reused offline
with seed 42, charge 0, multiplicity 1 and xTB 6.7.1. Energies are in kJ/mol
and the change is final minus initial.

| Name | CID | Atoms | Iterations | Initial | Final | Change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Acetone | 180 | 10 | 36 | −35521.30994 | −35533.96771 | −12.65777 |
| Methanol | 887 | 6 | 10 | −21587.80666 | −21597.67089 | −9.86423 |
| Ethanol | 702 | 9 | 17 | −29886.36904 | −29915.82611 | −29.45707 |
| Caffeine | 2519 | 24 | 56 | −110594.13376 | −110676.60682 | −82.47306 |

For the fixed water template the energy decreased by 0.47235 kJ/mol in
five iterations. Across all 39 components of the initial water and acetone
forces, the maximum difference from a central energy derivative at
±0.000001 nm was 0.00426 kJ/mol/nm. At RHF/6-31G on the optimised acetone
and methanol structures, PySCF and NWChem differed by at most
0.00000091 kJ/mol in energy and 0.02347 kJ/mol/nm in a force component.
These are numerical checks on the stated geometries.
