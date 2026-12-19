# Kidepolku 0.2.0 | Researcher quick-start

Kidepolku is an early Python library for checking simulation inputs, running a small local Lennard-Jones study with LAMMPS and tracing a draft claim to a numerical result. You can try it without a cluster account, credentials or research data. All examples use supplied teaching inputs. The water example only checks a specification. Only the explicit LAMMPS path below integrates motion.

Use a fresh copy of the source tree on Linux or macOS with Python 3.11 or newer. Start in the directory containing `pyproject.toml`, `examples/` and `src/`. Keep any real work and login details out of the session. If a facilitator is timing your first attempt, wait for their start signal.

## 1. Prepare Python

For a fresh installation, run these lines in a Bash terminal. The core has no third-party runtime dependencies. The build tool may need a package index.

```bash
python3 --version
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
kidepolku --version
```

With a prepared environment, activate the supplied environment and run only the version check. Expect `kidepolku 0.2.0`.

### Choose one engine route

- **Without LAMMPS** continue to the water check and the argon dry run. These work without an engine.
- **Existing LAMMPS** use a trusted installation with `lj/cut`, `fix nve`, `fix nvt` and custom dumps. Check `lmp -h`. If it is on PATH, omit `--executable .engine/bin/lmp` below.
- **Fresh LAMMPS** on Linux x86-64, the following separate environment was tested for this pilot. Leave the Python environment above active. These optional wheels are platform-specific.

```bash
python -m venv .engine
.engine/bin/python -m pip install lammps==2025.7.22.4.0 mpich==5.0.2
.engine/bin/lmp -h
```

The measured engine printed `22 Jul 2025 - Update 4`. For another platform use an appropriate local LAMMPS package or the prepared environment. Tell the facilitator when your tools are ready.

## 2. Check water

```bash
kidepolku check examples/water_check.py
python examples/water_check.py
```

The first command checks the experiment. Only use `check` with trusted scripts because Python executes their top-level statements. The second prints the inspection and replaces the example files in `water-output/`.

Look for `atoms=3000`, `molecules=1000`, `volume=29.791 nm^3`, `total_charge=0 e` and the final dry-run message. The number density is 1,000 divided by 3.1³, about 33.567 molecules/nm³. It follows from the chosen box. No water dynamics ran. Do not submit the printed batch template.

## 3. Define and inspect the argon setup

Open `examples/lennard_jones_lammps.py`. Find `argon_simulation`. Check the definition against the following target. You can reproduce these lines in an interpreter using the active environment.

```python
from kidepolku import Atom, Box, System, e, g_per_mol, nm

argon = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
system = System.from_atoms([argon] * 216, box=Box.cubic(2.2 * nm)).on_grid((6, 6, 6))
print(system.inspect())
```

The grid places one site per cell. Repeating an atom without placing the copies creates coincident sites. The example uses 85 K, 2 fs, seed 42, ε = 0.996 kJ/mol, σ = 0.3405 nm and an energy-shifted cutoff at 2.5σ.

**Prepare only** if LAMMPS is unavailable or you want to inspect the input first.

```bash
python examples/lennard_jones_lammps.py --dry-run --output argon-plan
```

Open `argon-plan/system.data`, `in.lammps` and `provenance.json`. The mode is `dry-run`. There are no measured averages or trajectory. For reading practice only, use the separate [recorded reference study](LAMMPS_VERIFICATION.md).

**Execute locally** with the optional engine.

```bash
python examples/lennard_jones_lammps.py --executable .engine/bin/lmp --vectors --output argon-run
```

For each run use a new or empty output directory. With no `--output` the example chooses a fresh one. There is no submission command.

### Read the evidence

| In `argon-run/` | What to locate |
| --- | --- |
| `log.lammps` | Temperature and pressure by step, with pressure in atm in the raw log |
| `trajectory.dump` | 41 frames with positions, velocities and forces when using the command above |
| `provenance.json` | `mode` should be `local-execution`. Find `seed`, `engine_version`, `observables`, `sampling` and `files_sha256` |
| `draft.md` and `study.json` | Follow the pressure statement C2 to R2 and check its units and uncertainty. Linked export requires valid evidence |

One run here produced 2,001 thermo rows, **84.80 ± 0.26 K** and **7.29 ± 1.06 MPa**. The report uses Pa, so divide by a million for MPa. Values can differ across builds. Show the data from your own run, including any warnings. The ± values estimate the standard error of the mean from 16 blocks after discarding steps through 4,000. They exclude model error. A short run may say `Standard error unavailable`.

## If something fails

| Symptom | Action |
| --- | --- |
| Python older than 3.11 or missing venv | Select a supported Python with its venv component, or open the prepared environment |
| No `pyproject.toml` or missing examples | Change to the extracted source root. The wheel alone omits the examples |
| Package download or certificate error | Use your approved package mirror or prepared environment. Keep TLS checks enabled |
| `kidepolku` not found | Reactivate the project environment and install with that interpreter's `python -m pip install .` |
| `lmp` missing, no compatible wheel or missing MPI library | Check the exact executable with `-h`. Use a matching installation or switch to dry run and label it accordingly |
| Directory already contains files | Keep prior data and choose another name or omit `--output` |
| No `study.json` | Inspect warnings and `draft.md`. A short run may lack enough blocks. Never fill in a zero uncertainty |
| Engine failure | Keep the local files and inspect `screen.txt` and `log.lammps`. Do not send an unredacted terminal log |

**An [OK] check does not prove equilibrium, stability or model validity.** This adapter handles one neutral monatomic species in a fixed orthorhombic cell using NVE or NVT. No NPT, bonded water dynamics, electrostatics or scheduler execution. A passing example demonstrates a workflow. Establishing physical results requires model checks, time-series inspection and independent runs.

## Timing reference for facilitators

One wall-clock measurement per command in a fresh source copy on Linux x86-64, Python 3.12.14, one OpenMP thread, pip cache disabled. Times include process startup and any downloads. They exclude reading, typing, resolving problems and human decisions. They are machine observations, not participant times or guarantees.

| Command in the sequence above | Seconds |
| --- | ---: |
| `python3 --version` | 0.012 |
| `python3 -m venv .venv` | 4.748 |
| `source .venv/bin/activate` in Bash | 0.006 |
| `python -m pip install .` | 5.045 |
| `kidepolku --version` | 0.301 |
| `python -m venv .engine` | 4.665 |
| Pinned LAMMPS and MPICH installation | 10.119 |
| `.engine/bin/lmp -h` | 0.293 |
| Water CLI check | 0.617 |
| Water example | 1.091 |
| Argon dry run to `argon-plan` | 0.457 |
| Argon 20,000-step run with vectors to `argon-run` | 4.998 |
