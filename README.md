# Kidepolku

Kidepolku checks molecular simulation inputs in Python and records a research plan before you request compute time. **Milestone 1 is dry-run only.** Neither built-in backend integrates equations of motion, submits jobs or returns a trajectory.

The design target is **90% familiar Python and 10% scientific checks and research structure**. Use regular scripts, notebooks and dataclasses. Put units on scalars, inspect a system, then link each scientific claim to the result that supports it. The 90/10 ratio is a design goal to test with researchers.

## Try it in a source checkout

Use Python 3.11 or newer. From the project root on Linux or macOS run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
kidepolku --version
kidepolku check examples/water_check.py
python examples/water_check.py
```

The last command runs the complete example. It prints checks, a draft and a batch template and replaces three files under `water-output/` in the current directory.

| File | What to inspect |
| --- | --- |
| `draft.md` | Methods, a nominal number density, the claim linked to R1 and a reference |
| `provenance.json` | Coordinates, charges, XYZ digest, settings, seed, versions, timestamps, evidence links and draft digest |
| `water.sbatch` | A four-node, two-hour template with the literal placeholder `project_XXXXXXX` and a print-only body |

**Only check trusted Python files.** The CLI executes top-level code using `runpy`, then calls `experiment.check()` if the variable exists, otherwise `simulation.check()`. Protect file writes with `if __name__ == "__main__":`. The CLI exits with 0 for OK or warnings, 1 for failed checks and 2 for usage or loading errors. Arbitrary Python can have side effects.

## The water example

Try this in a notebook or a Python prompt in the project root after installation.

```python
from kidepolku import Box, K, Molecule, NVT, Simulation, Slurm, System, e, fs, nm

water = Molecule.from_file("examples/water.xyz")
water = water.with_charges([-0.8476 * e, 0.4238 * e, 0.4238 * e])  # O, H, H
system = System(molecules=[water] * 1000, box=Box.cubic(3.1 * nm))
system = system.on_grid((10, 10, 10))
simulation = Simulation(
    system=system,
    ensemble=NVT(temperature=300 * K),
    timestep=1 * fs,
    seed=42,
)
print(system.inspect())
print(simulation.check())
plan = simulation.run(steps=100_000, backend=Slurm(nodes=4, time="02:00:00"))
print(plan.script)
```

Expect 1,000 molecules, 3,000 atoms, volume 29.791 nm³, net charge 0 e and a **number density** of about 33.567 molecules/nm³. This is simply 1,000 divided by 3.1³. The box is an input. It cannot tell us the equilibrium pressure or whether the water is liquid.

- A plain XYZ file supplies positions in angstroms by default. Override with `unit=nm` only if the file uses nanometres. Without charges the total is unknown. The bundled XYZ uses O, H, H order with explicit SPC/E-like charges in the example. `Molecule.water()` also supplies two bonds.
- Repeating `[water] * 1000` preserves identical coordinates. `on_grid` translates the first atom of each molecule to a distinct grid point. This ordered, identically oriented lattice is a geometry fixture. Real systems need appropriate packing, force fields, constraints, relaxation and equilibration.
- `simulation.run(steps=100)` selects `Local()`. Both backends return a `DryRun`. Use `plan.export_provenance("setup.json")` for setup alone. No CSC credentials or allocation details are needed. Do not submit the template.

## Catch mistakes

```python
from dataclasses import replace
from kidepolku import angstrom, ps, UnitError

print((1 * ps).to(fs))  # 1000 fs
print((10 * angstrom).to(nm))  # 1 nm
try:
    print(3 * nm + 2 * fs)
except UnitError as error:
    print(error)
print(replace(simulation, timestep=10 * fs, seed=None).check())
```

The last check warns about the step size and missing seed. Set `Simulation(..., min_distance=0.04 * nm)` to change the overlap screen. A report contains findings with a code, severity, message and suggested fix. Inspect `report.status` for the worst severity. `report.ok` means there are no blocking errors. Review warnings before proceeding.

## Connect a result to a claim

```python
from kidepolku import Experiment, Result

experiment = Experiment(
    question="What density does this box impose?",
    hypothesis="The nominal density is between 33 and 34 molecules per cubic nm.",
    simulation=simulation,
)
rho = system.inspect().density
density = Result("Input N/V", rho, 0 * rho.unit, "Exact conditional on fixed N and V.")
experiment.add_result(density)
experiment.add_claim(f"The specified number density is {rho}.", evidence=[density])
print(experiment.check())
print(experiment.to_paper_draft())
experiment.export_provenance("study.json", plan)
```

Zero here expresses a calculation conditional on specified inputs. For measured or sampled data provide a defensible absolute uncertainty in compatible units and describe the estimator. Missing uncertainty blocks research export. A draft can still be inspected for problems. A DOI check screens syntax only. A link to a result cannot establish that the claim follows logically.

## Development

```bash
python -m pip install -e '.[dev]'
python -m pytest -q
ruff format --check .
ruff check .
mypy
python -m build
bash -n water-output/water.sbatch
```

The standard library is sufficient at runtime. The source distribution includes tests, docs and examples. A wheel installs the library and CLI.

## Scope and next steps

The current checks cover scalar dimensions, three-coordinate sites, one XYZ frame, orthorhombic periodic geometry, simple ensemble controls and research records. `check_observables` checks supplied single-frame forces, velocities, total energy and pressure. It does not evaluate them. There is no static unit inference, trajectory analysis, automated uncertainty estimation, cluster submission or verified Puhti configuration. Unit labels supplied incorrectly by the user can still yield plausible values.

1. Validate usability and false alarms with 15 researchers.
2. Compare one optional engine adapter against a small reference system and introduce tested observable and uncertainty handling.
3. Extend checks to static analysis, benchmark before native optimization and validate scheduler execution separately.

Read the [audit](docs/AUDIT.md), [architecture](docs/ARCHITECTURE.md), [decisions](docs/DECISIONS.md) and [validation protocol](docs/VALIDATION.md).
