# From an English name to a local calculation

For a name from PubChem and an optimised geometry, use the [xTB guide](XTB.md).
For a neutral PubChem solute and explicit TIP3P water, see the
[OpenMM solution workflow](SOLUTION.md). This page covers the offline catalogue. For PySCF or NWChem, see
[quantum studies with names or your own XYZ file](QUANTUM.md).

The classical name catalogue is deliberately small. It runs offline from the installed
package. The same study accepts `OpenMM()`, `GROMACS()` or `LAMMPS()` as
the explicit local backend. There is no automatic engine substitution.

| English input | Supported operation on all three engines | Output |
| --- | --- | --- |
| `ethanol` | Neutral C₂H₆O, 9 sites, one isolated geometry | Potential energy and 9 force vectors |
| `(S)-butan-2-ol` or `(S)-2-butanol` | Neutral C₄H₁₀O, 15 sites, one isolated geometry | Potential energy and 15 force vectors |
| `argon` | Periodic shifted Lennard-Jones NVE with shared initial velocities | Five thermodynamic series, raw files and diagnostics |

## One molecule

From a checkout, use a fresh Python 3.12 environment. Install
`python -m pip install '.[openff,mdanalysis]'`. For Linux CPU environments
that require a CPU-only PyTorch build, install the CPU package first, as in
the [candidate environment](CANDIDATE_VERIFICATION.md). The optional OpenFF
profile uses OpenMM to construct and inspect the common parameterised system
for **all** three engines. Only the chosen engine evaluates the energy and
forces. For GROMACS install a local `gmx` and the MDAnalysis extra for TRR
forces. For LAMMPS install a local `lmp` with full molecular atom styles,
harmonic bonds and angles, `lj/cut/coul/cut` and Fourier dihedrals.

```python
from kidepolku import GROMACS, LAMMPS, OpenMM, Substance

study = Substance("ethanol").single_point(seed=42)
print(study.parameters)
for engine in (OpenMM(), LAMMPS(), GROMACS()):
    point = study.run(backend=engine)
    print(type(engine).__name__, point.energy, point.directory)
    for atom_id, force in zip(point.atom_maps, point.forces, strict=True):
        print(atom_id, force)
```

With only one engine installed, call `study.run(backend=OpenMM())` or select
the installed native backend. To retain a specific folder, pass for example
`GROMACS(directory="ethanol-gmx")`. Use a new or empty destination.
[Run the example](../examples/named_molecules.py) with
`python examples/named_molecules.py` when all three engines are available.

### What the name means

The package includes two original, hash-pinned [2D drawings](../src/kidepolku/data/ATTRIBUTION.md).
Each has explicit hydrogens, zero formal charge and an atom map. Confirm the
identity, stereochemistry and protocol in `study.parameters`. Neither the
unspecified alcohol nor its R isomer selects the S drawing. The separate
`Ligand.from_pubchem("(S)-butan-2-ol")` metadata query now preserves the
stereo prefix in its URL. It never directly authorizes a simulation. This
change was checked with the offline URL and cache path, without requiring a
live PubChem response.

[Geometry and charge protocol](LIGAND_CONTROL.md) uses RDKit 2025.9.6,
ETKDGv3 with one explicit seed and twelve Gasteiger iterations. The model
uses unconstrained OpenFF Sage 2.2.1 with the Gasteiger charge override.
This is a numerical test protocol. It does not validate that charge model
for a specific research question. No solvent, protonation search, energy
minimisation, quantum calculation, binding estimate or liquid alcohol
trajectory is included. Each result describes one geometry. There is no
sampling uncertainty on that single evaluation.

The run contains `source.sdf`, `geometry/conformer.sdf`, `charges/charges.csv`,
`parameters/ledger.json` and native files under `engine/`. Each component has
an inventory. The root `provenance.json` records the component inventory
hashes, engine version, canonical identity, parameters, energy in kJ/mol
and forces in kJ/mol/nm. Keep all folders together.

### Translation checks

OpenMM Reference uses an isolated system without cutoffs. The two native
decks use a fixed 4 nm cubic cell. A single translation puts the minimum
coordinate on each axis at 0.01 nm to limit single-precision roundoff.
Pair distances are unchanged. All site pairs must be strictly inside the
1.1 nm cutoff with a 1e-5 nm margin. The nearest periodic copy is then
farther than 2.9 nm. No switching, energy shifts or tail corrections apply.
Both decks evaluate step zero only. The reader checks the step and site
coordinates before accepting the native forces.

The translator checks harmonic bonds and angles, each periodic torsion
component, Lorentz-Berthelot mixing, excluded 1–2 and 1–3 neighbours and
the explicit 1–4 scales (0.5 LJ and 0.8333333333 Coulomb). Unexpected force
classes and inconsistent pair exceptions stop the translation. GROMACS uses
nm and kJ/mol. LAMMPS real uses Å and kcal/mol. Convert a harmonic bond
constant by dividing by 2 × 100 × 4.184 and an angular constant by 2 ×
4.184 because the native harmonic coefficient includes the half. Express
equilibrium angles and Fourier phases in degrees. Convert native force
components back with the factor 41.84.

Local controls used OpenMM 8.6.1 Reference, LAMMPS 22 Jul 2025 Update 4 and
GROMACS 2025.2 mixed precision. Energies at seed 42 in kJ/mol were

| Name | OpenMM | LAMMPS | GROMACS |
| --- | ---: | ---: | ---: |
| ethanol | 47.90096173 | 47.90096168 | 47.90096283 |
| (S)-butan-2-ol | 71.54309909 | 71.54309913 | 71.54307556 |

Across seeds 42, 73 and 314159 for both molecules, maximum absolute energy
differences from Reference were 6.13e-8 kJ/mol (LAMMPS) and 2.36e-5 kJ/mol
(GROMACS). Maximum component differences were 5.17e-7 and 8.85e-3
kJ/mol/nm respectively. The 216 Reference components agreed with central
energy differences at ±1e-6 nm within 1.20e-6 kJ/mol/nm. These results test
gradients and translation of a shared Hamiltonian. They cannot validate the
underlying force field against experiment.

## Dynamics and analysis

The argon profile uses the existing [LJ preset](../src/kidepolku/lj.py)
and the comparison example's neutral 39.948 g/mol sites. No OpenFF package
is needed for argon. Set the same sampling on each engine when comparing.

```python
from kidepolku import Box, GROMACS, K, LAMMPS, OpenMM, Substance, fs, nm

study = Substance("argon").dynamics(
    grid=(6, 6, 6),
    box=Box.cubic(2.2 * nm),
    initial_temperature=85 * K,
    timestep=1 * fs,
    seed=42,
)
lmp = LAMMPS(thermo_every=1, dump_every=1, block_size=10)
for engine in (OpenMM(), lmp, GROMACS()):
    run = study.run(steps=100, backend=engine)
    print(run.thermo[0].temperature, run.thermo[-1].pressure)
    review = run.diagnose("temperature")
    print(review.mean, review.uncertainty, review.warnings)
```

Each of the three runs has 101 samples. The short argon transient gives
about 2.88 effective temperature samples. The reported uncertainty is
withheld. The `diagnose` call uses the actual saved steps, including step
zero, with no silent discard. Pass `discard=` in **samples** explicitly.
It accepts temperature, pressure, potential_energy, kinetic_energy or
total_energy. Too few observations, constant data and non-uniform sample
spacing can raise errors. Existing block estimates, such as
`run.temperature`, have a separate averaging window and unverified block
independence. Do not treat them as evidence of equilibration.

For [mapped OpenMM LJ recordings](OPENMM_HANDOFF.md), use
`run.read_trajectory().unwrap()` with the MDAnalysis extra. The native
LAMMPS dump and GROMACS TRR have different trajectory formats. Only the
thermodynamic series share the above analysis route across all three.

### Request physical time

With the argon study above, `study.run(duration=0.1 * ps, backend=OpenMM())`
requests exactly 100 steps at 1 fs. Import `ps` from Kidepolku. Use either
`steps` or `duration` for Simulation, including dry runs. Inspect the count
first with `study.steps_for(0.1 * ps)`. A 2 fs timestep gives 50,000 steps
for 100 ps. Fractional steps are rejected without rounding. The same count
goes to all three engines. Engine-specific sampling settings still apply.
