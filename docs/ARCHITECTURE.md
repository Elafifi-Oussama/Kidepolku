# Architecture

## The path through a study

A notebook and a checked script use the same Python objects. One simulation describes one setup. An experiment adds research intent and evidence. A plan records one requested execution of that setup. Changing a seed or box creates a new specification.

```text
XYZ or explicit sites --> Molecule + Box --> System --> Simulation.check() --> Report
                                                          |
                                     Simulation.run(steps, backend)
                                                          |
                                    Backend.render() --> DryRun --> JSON / optional sbatch
                                                          |
Question + Hypothesis + same Simulation --> Experiment + results + evidence
                                              |           |
                                        Markdown draft    +--> linked JSON
```

## Boundaries

| Module under `src/kidepolku/` | Responsibility |
| --- | --- |
| `__init__.py`, `py.typed` | Public imports, installed version and type information for clients |
| `units.py` | Immutable scalar quantities and multiplicative units. No molecular assumptions |
| `molecule.py` | Atoms, zero-based bonds, templates, translations, strict XYZ input and its digest |
| `system.py` | Orthorhombic cells, counts, number density, charge, grid placement and periodic neighbor screen |
| `report.py` | Rule codes, severities, fixes and scalar validation |
| `ensembles.py` | NVE, NVT, NPT, declarative thermostat and barostat requirements |
| `simulation.py` | Setup checks, potential contract and gating of plans |
| `observables.py` | Validation of externally supplied single-frame values and vector shapes |
| `backends.py` | Local and Slurm planning adapters, checked plan and script writing |
| `academic.py`, `experiment.py` | Evidence identity, uncertainty and DOI checks, research aggregation and Markdown |
| `provenance.py` | Explicit allowlist for schema version 1, UTC timestamps, software fingerprints and research links |
| `cli.py` | Loading trusted Python scripts and translating results into process exit codes |

## Invariants and complexity

A malformed molecular structure cannot serve as a valid geometry. Atom shape and units, bonds, cell dimensions and finite numbers are checked at construction. Bad scientific combinations are collected by `check()` so a researcher can correct several issues together. A warning permits a dry run. A setup error prevents rendering. An academic error permits review of a labeled draft and blocks linked research export. The researcher can still inspect an independent setup plan.

The overlap search wraps each site and bins it into sparse cells. Along each axis the number of cells is at least one and otherwise the floor of length divided by cutoff. The search compares only previous sites in the same or adjacent periodic cells, using the minimum-image distance. It stops at the first violating pair. At bounded density work is approximately linear in atom count, with linear storage. A crowded cell can cause quadratic work. Distinct bonded sites are included. A site is never compared with its own image. Very small boxes and triclinic cells need additional checks in future versions.

## Adapter contracts

`Backend.render(simulation, steps) -> str | None` is a planning interface. The standard path is `Simulation.run()`, which validates positive steps and checks the setup before calling the adapter. `Local` returns no script. `Slurm` renders fixed shell text, validated resource fields and normalized numeric comments. The library never invokes a subprocess for either adapter. Third-party Python is trusted code.

`Potential.energy(system)` returns a quantity compatible with J for the entire supplied cell. `Potential.forces(system)` returns one three-component tuple per site with units compatible with J/m. The setup checker never calls either method. Python annotations describe the shape of the interface. Runtime dimension checks belong at the adapter boundary. An adapter with actual data can use

```python
from kidepolku import check_observables

report = check_observables(
    system, energy=energy, forces=forces, velocities=velocities, pressure=pressure
)
if not report.ok:
    raise ValueError(str(report))
```

Each supplied vector field must have shape `(atom_count, 3)` and the system's site order. Pressure must be compatible with Pa and velocities with m/s. Any omitted field is outside the check. This gate establishes dimensions and shape only. An adapter must convert molar and per-cell conventions explicitly and test force signs and numerical correctness against references.

Separate the engine that computes science from the scheduler that allocates resources. A future adapter should translate the specification, list unsupported features, record versions and unit conventions, then parse only actual outputs. ASE can bridge structure conversion, LAMMPS and GROMACS can use file adapters and OpenMM can use its Python API. Start with one tested combination. Future execution must have an explicit opt-in separate from today's dry run.

## Reproducibility boundary

The JSON record includes actual normalized coordinates, declared charges or null, bonds, raw XYZ SHA-256 if available, control settings, cutoff, time step, seed, steps, selected platform fields and the built-in backend settings. It contains the installed version and SHA-256 over sorted package Python file names and bytes at export time. Plan creation and export are separate UTC timestamps. The scientific record is portable across directory layouts.

Linked export requires the same simulation object and a valid experiment. Result IDs correspond to the draft order. Values and absolute uncertainties share the recorded unit. The six powers are ordered m, kg, s, K, mol, e with a separate decimal scale exponent. Claim IDs refer to result IDs. The digest covers the UTF-8 draft with LF newlines. Keep the Markdown and JSON together and re-export after edits. An unkeyed digest can detect accidental mismatch only.

The record omits paths, free-form prose, shell variables, hostnames, raw file comments, arbitrary plugin state and credentials. It does contain research geometry and quantities. Handle both artifacts according to study confidentiality rules. External potential details, user driver revisions and full environments require future explicit manifests. There is no claim of bitwise reproducibility.

## Staging

- **A, current** — regular Python, scalar units, runtime checks, research records and planning.
- **B** — infer common dimension and shape mistakes in clearly supported code, preserve runtime checks for dynamic inputs.
- **C** — profile realistic workflows. Compile isolated hot operations only when a measured bottleneck warrants the maintenance cost.
- **D** — opt-in execution, scheduler state tracking and evidence from real engine outputs. First test one local adapter against a reference before expanding the execution matrix.

An early local adapter experiment can validate the design before major investment in B or C.
