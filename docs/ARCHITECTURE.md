# Architecture

## The path through a study

A notebook and a checked script use the same Python objects. One simulation describes one setup. An experiment adds research intent and evidence. A plan records one requested execution of that setup. Changing a seed or box creates a new specification.

```text
XYZ or explicit sites --> Molecule + Box --> System --> Simulation.check() --> Report
                                                          |
                                     Simulation.run(steps, backend)
                                                          |
                  Local / Slurm --> Backend.render() --> DryRun --> JSON / optional sbatch
                  LAMMPS --> prepare --> execute --> parse --> block averages --> LAMMPSRun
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
| `lj.py` | Single-species model parameters and analytic pair energy and radial force |
| `lammps/real.py` | Explicit conversion boundary for LAMMPS real units |
| `lammps/inputs.py` | Validation and deterministic rendering of system.data and in.lammps |
| `lammps/runner.py` | File isolation, local subprocess, output verification and run record |
| `lammps/parse.py` | Thermo rows and fixed-cell custom dump frames ordered by atom ID |
| `lammps/analysis.py` | Equilibration exclusion, block means, standard errors and sample counts |
| `observables.py` | Validation of externally supplied single-frame values and vector shapes |
| `backends.py` | Local and Slurm planning adapters, checked plan and script writing |
| `academic.py`, `experiment.py` | Evidence identity, uncertainty and DOI checks, research aggregation and Markdown |
| `provenance.py` | Explicit allowlist for planning and execution schemas, UTC timestamps, software fingerprints and research links |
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

### Local LAMMPS execution

The overload of `Simulation.run` accepts a distinct `LAMMPS` object for real execution. The planner protocol stays unchanged. `LAMMPS.prepare` validates the setup and writes both files and a preparation record without executable lookup. A caller can also call `render_inputs` to inspect strings without filesystem writes. Output directories must be new or empty.

Execution prepares a fresh plan, resolves the requested trusted binary, passes a fixed argument list with no shell and keeps stdout and stderr together. A successful process exit is followed by checks of the log, requested step schedule, cell, site count and requested dump fields. The readers reject truncated frames, duplicate IDs, missing columns, nonfinite quantities and inconsistent total energies. They support one run and the generated format. Failures preserve the directory. The initial plan record stays in place if execution or verification fails.

`LennardJones` describes molar pair parameters and a two-particle reference calculation. The external engine owns neighbor lists and integration. This descriptor is a separate alternative to the existing whole-cell `Potential` protocol. Use `kidepolku.lammps.real.per_cell` to convert a molar energy or force into SI per realization before calling `check_observables`. The conversion explicitly divides by Avogadro's constant.

The completed run contains thermo rows, frames, sampling information and five existing `Result` objects. For linked evidence construct `Experiment(..., simulation=simulation, run=run)`, register selected objects such as `run.pressure`, then use `experiment.export_provenance(path, run)`. This requires both the same simulation and the same run. The two forms of export separate raw measured results from evidence ready for review. A short trajectory can still be inspected even when missing uncertainty blocks linked export.

## Reproducibility boundary

Schema 1 remains the planning record for Local and Slurm. LAMMPS schema 2 records the model, masses, explicit unit style, sampling settings, actual damping, file hashes and preparation time. Only verified output changes the mode to `local-execution` and adds the LAMMPS version, completion time, estimates, warnings and raw output digests. The package digest includes adapter submodules. Later exports retain the recorded file hashes. Recompute file digests to check for edits.

The JSON record includes actual normalized coordinates, declared charges or null, bonds, raw XYZ SHA-256 if available, control settings, cutoff, time step, seed, steps, selected platform fields and the built-in backend settings. It contains the installed version and SHA-256 over sorted package Python file names and bytes at export time. Plan creation and export are separate UTC timestamps. The scientific record is portable across directory layouts.

Linked export requires the same simulation object and a valid experiment. Result IDs correspond to the draft order. Values and absolute uncertainties share the recorded unit. The six powers are ordered m, kg, s, K, mol, e with a separate decimal scale exponent. Claim IDs refer to result IDs. The digest covers the UTF-8 draft with LF newlines. Keep the Markdown and JSON together and re-export after edits. An unkeyed digest can detect accidental mismatch only.

The record omits paths, free-form prose, shell variables, hostnames, raw file comments, arbitrary plugin state and credentials. It does contain research geometry and quantities. Handle both artifacts according to study confidentiality rules. External potential details, user driver revisions and full environments require future explicit manifests. There is no claim of bitwise reproducibility.

## Staging

- **A, current** — regular Python, scalar units, runtime checks, research records, planning and a single local execution path.
- **B** — infer common dimension and shape mistakes in clearly supported code, preserve runtime checks for dynamic inputs.
- **C** — profile realistic workflows. Compile isolated hot operations only when a measured bottleneck warrants the maintenance cost.
- **D** — validate scheduler state tracking and other engines separately. The verified local LAMMPS path provides a reference for later comparisons.

### Explicit-solvent boundary

The verified [1UBQ protocol](OPENMM.md) separates a deposited `Protein` from
a prepared system. `ProteinSimulation.check()` can reject a model pair,
sequence gap, unsupported controls or missing acknowledgement using only the
standard library. `_prepare_protein.py` imports the optional tools at execution
and preserves the unmodified PDB before adding atoms and solvent. OpenMM's
system XML defines the resolved interactions. The MC barostat stays disabled
during minimisation and NVT. The NPT stage preserves the state across context
reinitialisation. The DCD must stay paired with the solvated topology.

`_engine.py` records raw-file hashes and typed estimates in the working
directory. The protein workflow returns ordinary academic `Result` objects.
Its native run record is independent of the LAMMPS-specific experiment
exporter. In particular, an explicit-solvent protein cannot be supplied to
the single-species LJ adapter.

### Matched monatomic NVE

`_portable.py` draws a single Gaussian velocity set, removes translation,
then rescales to the requested initial temperature using 3N−3 degrees of
freedom. This optional protocol writes the velocities directly into the
LAMMPS data file in Å/fs, the GROMACS GRO in nm/ps and the OpenMM state.
The original LAMMPS velocity command remains the default for other studies.
Use `simulation.check(backend)` when testing a change of engine.

The native LAMMPS log and the two other adapters' `thermo.csv` series
use the same `Thermo` and block analysis after conversion. All five
estimates are academic `Result` objects. For a matched comparison choose
the LAMMPS reporting intervals and block size shown in the example. Output
trajectories keep their native formats. Confirm units, cell and sampling
before further analysis.

## The study language

| Module | Responsibility |
| --- | --- |
| `_blocks.py` | Lines, blocks and tables with units. No science |
| `study.py` | The kinds of study, their words, results and comparison |
| `_build.py` | Words to one engine-neutral `Setup`: molecules, box, interactions, stages, start |
| `_setup.py` | `Setup`, `Species`, `Site`, `Stage` and rules that hold for every engine |
| `_reference.py` | Independent energies by term. Shares no code with a translator |
| `_translate.py` | One function for each classical engine: files, commands, ledger and `limits` |
| `_openmm_script.py` | The standalone OpenMM program that is copied into each run |
| `_md.py` | Verification, running, reading native results, shared files |
| `_electrons.py` | The same steps for one molecule on PySCF, Psi4 and NWChem |
| `data/words.json` | Meaning of every word in English and Arabic |
| `studio/_language.py`, `language.js`, `arabic.js` | The language page and the Arabic interface |

### Add a classical engine

1. In `_translate.py` write `myengine(setup) -> Translation`. Return the files, the
   commands and an `Entry` for every word that changes a file.
2. Add its thermostats and barostats to `THERMOSTATS` and `BAROSTATS`, its default first.
   Add everything it cannot do to `limits`. Never choose something similar.
3. In `_md.py` add how to compute the starting energy by term, how to run, and how to
   read the series and the frames.
4. Add the name to `ENGINES` and to `FLUID` in `study.py`, and a parameter to the tests in
   `test_simulation_language.py`. They compare the energy of water, a hand-written
   molecule, a shifted potential, a tail correction and an OpenFF molecule with the
   reference, and check that a changed native file is caught.

A quantum engine follows the same pattern in `_electrons.py`. It must report the nuclear
repulsion, the number of basis functions and orbitals, both electron counts, the energy
and the gradient.

### Add a word

Add it to `SETUP_WORDS` with a default if one is safe, read it in `_build.py`, store it in
`Setup`, write it in every translator or refuse it in `limits`, explain it in
`data/words.json` in both languages, and run `python developer/language_reference.py`.
