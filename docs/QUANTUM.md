# A fixed molecule with PySCF or NWChem

For an isolated PBE calculation with GTH pseudopotentials, see
[the separate CP2K model](CP2K.md).

For a semiempirical calculation, native geometry optimisation or a
confirmed PubChem input, see the [GFN2-xTB workflow](XTB.md).

This page covers gas-phase, closed-shell single points. Both engines
evaluate the same nuclei at the supplied positions. Ask for RHF (restricted
Hartree–Fock) or PBE0 (restricted Kohn–Sham hybrid DFT). Choose either
STO-3G or 6-31G. Both are small teaching bases. Check basis convergence
separately before drawing physical conclusions.

## First calculation

From a checkout, install the project in an isolated Python environment.

```bash
python -m pip install .
kidepolku doctor
python examples/quantum_water.py --dry-run --engine both
```

Translation works without a quantum provider. For local PySCF execution,
run `python -m pip install '.[pyscf]'`. For NWChem install the executable
and matching basis library separately and put `nwchem` on PATH. If needed,
set `NWCHEM_BASIS_LIBRARY` to the installation's libraries directory with
a trailing slash. The example runs one process. For small jobs set
`OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` before starting Python.
Use `--engine pyscf`, `--engine nwchem` or `--engine both`.

```python
from kidepolku import NWChem, PySCF, Substance

study = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
print(study.parameters)
print(study.translate(backend=NWChem()))
result = study.run(backend=PySCF())
print(result.energy, result.forces[0])
print(result.export_csv(result.directory / "results.csv"))
```

To change engines, replace `PySCF()` with `NWChem()`. To specify local paths,
use `NWChem(executable="/path/to/nwchem", directory="water-nw")` or
`PySCF(directory="water-py")`. Choose an empty output folder per run.
`kidepolku doctor` and `engines()` look for modules or executable names.
Run the command in the same environment as your study. Detection cannot
verify a working library or a successful calculation.

## Geometry and state

`Substance.names()` lists names across all calculation types. The five
[original example geometries](../src/kidepolku/_geometries.py) use Å.
They are idealised test inputs, with no assertion of experimental or
optimised coordinates. For example, oxygen is at the origin and H atoms
at (0, ±0.757, 0.587) Å in the water example. This differs from the
classical `Molecule.water()` template with partial charges.

| Name | Preparation for quantum calculations |
| --- | --- |
| hydrogen, water, ammonia, methane, carbon dioxide | Fixed nuclei, omit seed |
| ethanol, (S)-butan-2-ol | Add `seed=42` and install `.[rdkit]` for the same mapped ETKDGv3 geometry as the [classical study](NAMED_STUDIES.md). No Gasteiger charges or OpenFF model enter the electronic Hamiltonian. |
| argon | Classical dynamics only in the name catalogue |

For another molecule, supply one XYZ frame in input order. For example,
save the following as `my.xyz`.

```text
2
Hydrogen in angstrom
H 0 0 0
H 0 0 0.74
```

```python
from kidepolku import Molecule, PySCF, angstrom

molecule = Molecule.from_file("my.xyz", unit=angstrom)
job = molecule.quantum(method="PBE0", basis="6-31G", charge=0, multiplicity=1)
print(job.run(backend=PySCF()).energy)
```

Provide all nuclei explicitly, including hydrogen. Use `unit=nm` for XYZ
values in nanometres. Only H, C, N, O and F are accepted. The charge
number is an integer in elementary charges. The named examples require
zero. An explicit geometry can specify a charged singlet. Both bases lack
diffuse functions, which can be essential for anions. Site charges
are rejected. Multiplicity is 2S + 1 and must equal one. Kidepolku checks
electron parity and basis capacity, and rejects nuclei closer than 0.01 nm.
These checks cannot establish the ground state, a stable wavefunction,
chemical identity, a sensible protonation state or basis adequacy.
A single point keeps the nuclei fixed. For small RHF molecules see
[geometry optimization and harmonic modes](VIBRATIONS.md). The single
point excludes solvent, dynamics and thermal uncertainty. Classical potential energies and electronic total
energies have different reference zeros.

## What is translated

- The common request includes the input hash when available, ordered
  coordinates, charge, multiplicity, method and basis. The SHA-256 of
  this request is independent of the selected engine. Native inputs and
  output hashes are recorded separately in `provenance.json`.
- Both receive coordinates in bohr to avoid mixing their internal length
  conversions. [CODATA 2022](https://physics.nist.gov/cuu/Constants/)
  gives 0.0529177210544 nm/bohr and 4.3597447222060e-18 J/hartree.
  Multiply energies by the latter and by 6.02214076e23 / 1000 to obtain
  kJ/mol. Forces are **negative** derivatives, with the additional division
  by nm/bohr. Energy includes nuclear repulsion. The conversion retains
  molar units even for one molecule.
- [PySCF](https://pyscf.org/user/scf.html) reads the arguments in
  `pyscf.json`. The molecular spin parameter is zero. PBE0 uses RKS,
  grid level 5 and grid response in the gradient. Unconverged solutions
  stop before differentiation. See `pyscf.log`.
- [NWChem](https://nwchemgit.github.io/Getting-Started.html) takes
  `input.nw` with recentering, automatic symmetry and internal coordinate
  generation disabled. PBE0 requests an xfine grid. The reader checks
  exit status, completion, method, charge, electron count, basis, geometry,
  gradient row identity and order. The native output in `nwchem.log` prints
  six decimals for gradients. Half a last digit corresponds to about
  0.025 kJ/mol/nm. Keep all native files locally. A log can contain
  system paths or host information.
- `electronic.json` retains energy and gradients in atomic units.
  `result.export_csv(path)` writes one whole-molecule energy and x, y, z
  forces per atom, in order, with units. It refuses to overwrite a file.
  A user export after the run is separate from the native file inventory.

## Local comparison

Linux CPU, PySCF 2.15.1 and NWChem 7.2.3. We ran each combination of
two methods and two bases for the five fixed examples. The two seeded
alcohol geometries were also checked at RHF/STO-3G with seed 42. The
22 matched pairs gave these largest absolute differences.

| Comparison | Maximum |
| --- | ---: |
| Total energy | 0.000171 kJ/mol |
| Cartesian force component | 0.02857 kJ/mol/nm |

For water RHF/STO-3G, PySCF gave −74.963063129825 and NWChem
−74.963063130185 hartree. For PBE0/6-31G the corresponding energies
were −76.301025045178 and −76.301025020170 hartree. In a separate
central difference check at ±0.000001 nm, the oxygen z and first
hydrogen y forces for both methods with STO-3G agreed with the negative
energy derivative within 0.0184 kJ/mol/nm across both providers.
Numerical quadrature, printed precision and SCF convergence affect
agreement. These are translation checks on the listed inputs.
