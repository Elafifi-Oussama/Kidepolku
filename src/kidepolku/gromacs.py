"""Generate and run a GROMACS velocity-Verlet deck for the shared neutral LJ cell."""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, overload

from ._engine import Dynamics, fresh, native_error, record
from ._portable import R, State, finish, initial_state
from .ensembles import NPT, NVE, NVT
from .lammps.parse import Thermo
from .report import Finding
from .units import K, Pa, Quantity, bar, kg, kJ_per_mol, m, nm, ps

if TYPE_CHECKING:
    from ._continuation import NVECheckpoint
    from ._distance import DistanceReading
    from ._gmx_peptide import PeptidePlan
    from .simulation import Simulation

_TERMS = ("Potential", "Kinetic En.", "Total Energy", "Temperature", "Pressure")
_SELECTION = "\n".join(name.replace(" ", "-") for name in _TERMS) + "\n0\n"
_COMMANDS = (
    ("grompp", "-f", "run.mdp", "-p", "system.top", "-c", "system.gro", "-o", "run.tpr"),
    ("mdrun", "-deffnm", "run", "-nt", "1", "-nb", "cpu"),
    ("energy", "-f", "run.edr", "-o", "energy.xvg", "-dp", "-xvg", "xmgrace"),
)


def _coordinates(state: State) -> str:
    n = len(state.positions)
    if n > 99999:
        raise ValueError("This GRO writer supports at most 99999 unique atom numbers.")
    lines = ["Kidepolku NVE, nm and nm/ps", str(n)]
    for i, (pos, vel) in enumerate(zip(state.positions, state.velocities, strict=True), 1):
        # GRO fixes each field at n+5 characters for n position decimals.
        fields = [f"{x:15.10f}" for x in pos] + [f"{v:15.11f}" for v in vel]
        if any(len(part) != 15 for part in fields):
            raise ValueError("Position or velocity exceeds the supported GRO field width.")
        lines.append(f"{i:5d}{'LJ':<5}{'X':>5}{i:5d}" + "".join(fields))
    lines.append(" ".join(map(str, state.box)))
    return "\n".join(lines) + "\n"


def clock_error(dt_ps: float) -> Finding | None:
    """Check time resolution before writing any deck or running grompp."""
    if dt_ps < 1e-6:
        return Finding(
            "gromacs.clock",
            "error",
            "XVG timestamps require a timestep of at least 0.000001 ps.",
            "Choose a resolvable timestep for this GROMACS profile.",
        )
    return None


def _inputs(
    state: State, output: Path | str | None, controls: dict[str, str] | None = None
) -> Path:
    if problem := clock_error(state.dt):
        raise ValueError(str(problem))
    gro = _coordinates(state)
    top = f"""[ defaults ]
; nbfunc comb-rule gen-pairs
1 2 no
[ atomtypes ]
; type mass (u) charge (e) ptype sigma (nm) epsilon (kJ/mol)
X {state.mass} 0 A {state.sigma} {state.epsilon}
[ moleculetype ]
LJ 0
[ atoms ]
1 X 1 LJ X 1 0 {state.mass}
[ system ]
Neutral Lennard-Jones fluid
[ molecules ]
LJ {len(state.positions)}
"""
    # The GRO contains full-step velocities. Native restarts read the original
    # TPR and checkpoint via -cpi, without regenerating an MDP.
    mdp = f"""integrator = md-vv
nsteps = {state.steps}
dt = {state.dt}
tcoupl = no
pcoupl = no
constraints = none
comm-mode = Linear
nstcomm = {state.steps + 1}
gen-vel = no
gen-seed = {state.metadata["seed"]}
ld-seed = {state.metadata["seed"]}
continuation = no
pbc = xyz
cutoff-scheme = Verlet
nstlist = 1
verlet-buffer-tolerance = -1
rlist = {state.cutoff:.15g}
coulombtype = Cut-off
rcoulomb = {state.cutoff:.15g}
vdwtype = Cut-off
vdw-modifier = Potential-shift
rvdw = {state.cutoff:.15g}
DispCorr = no
nstxout = 1
nstvout = 1
nstfout = 1
nstenergy = 1
nstcalcenergy = 1
nstlog = 1
"""
    if controls:
        gro = gro.replace("Kidepolku NVE", "Kidepolku Ar")
        mdp = mdp.replace(
            "tcoupl = no\npcoupl = no",
            "\n".join(f"{key} = {value}" for key, value in controls.items()),
        )
    directory = fresh(output, "gromacs")
    for name, text in (("system.gro", gro), ("system.top", top), ("run.mdp", mdp)):
        (directory / name).write_text(text, encoding="ascii")
    return directory


def _read_xvg(
    path: Path, steps: int, dt: float, count: int, *, constraints: int = 0
) -> list[Thermo]:
    text = path.read_text(encoding="utf-8")
    legends = re.findall(r'(?m)^@\s+s(\d+)\s+legend\s+"([^"]+)"', text)
    if legends != [(str(i), name) for i, name in enumerate(_TERMS)]:
        raise ValueError("Unexpected GROMACS energy column names or order.")
    for axis, label in (("x", "Time (ps)"), ("y", "(kJ/mol), (K), (bar)")):
        if not re.search(rf'(?m)^@\s+{axis}axis\s+label\s+"{re.escape(label)}"', text):
            raise ValueError("Unexpected GROMACS time or energy units.")
    rows: list[Thermo] = []
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith(("#", "@")):
            continue
        step = len(rows)
        try:
            time, pe, ke, total, temp, pressure = map(float, line.split())
        except ValueError as exc:
            raise ValueError(f"Malformed energy.xvg row for step {step}.") from exc
        # Even with -dp the time column is printed to six decimal places in ps.
        if not math.isclose(time, step * dt, rel_tol=0, abs_tol=5.1e-7):
            raise ValueError(f"Unexpected GROMACS time at step {step}.")
        if not math.isclose(pe + ke, total, rel_tol=1e-6, abs_tol=1e-6 * abs(ke) + 1e-9):
            raise ValueError(f"Inconsistent GROMACS energy at step {step}.")
        # Linear COM removal and each independent constraint remove modes.
        native = 2 * ke / ((3 * count - 3 - constraints) * R)
        if ke < 0 or not math.isclose(temp, native, rel_tol=2e-6, abs_tol=1e-8):
            raise ValueError(f"Unexpected GROMACS kinetic temperature at step {step}.")
        rows.append(
            Thermo(
                step,
                temp * K,
                (pressure * bar).to(Pa),
                pe * kJ_per_mol,
                ke * kJ_per_mol,
                total * kJ_per_mol,
            )
        )
    if len(rows) != steps + 1:
        raise ValueError("Expected GROMACS energy samples from step zero through nsteps.")
    return rows


@dataclass(frozen=True)
class IsotropicCRescale:
    """One GROMACS stochastic cell rescaling interval and inverse pressure."""

    compressibility: Quantity
    every: int

    def __post_init__(self) -> None:
        if type(self.every) is not int or self.every < 1:
            raise ValueError("Couple every positive integer number of steps.")
        if (
            not isinstance(self.compressibility, Quantity)
            or self.compressibility.to(bar**-1).value <= 0
        ):
            raise ValueError("Require positive compressibility in inverse pressure units.")

    def controls(self, ensemble: NPT) -> dict[str, str]:
        """Translate explicit barostat parameters into native bar, ps and inverse bar."""
        if ensemble.barostat is None or ensemble.barostat.coupling_time is None:
            raise ValueError("Specify a barostat coupling time.")
        if ensemble.pressure is None or ensemble.pressure.to(bar).value <= 0:
            raise ValueError("This profile requires a positive target pressure.")
        return {
            "pcoupl": "C-rescale",
            "pcoupltype": "isotropic",
            "nstpcouple": str(self.every),
            "compressibility": str(self.compressibility.to(bar**-1).value),
            "tau-p": str(ensemble.barostat.coupling_time.to(ps).value),
            "ref-p": str(ensemble.pressure.to(bar).value),
        }


@dataclass(frozen=True)
class GROMACS:
    """Optional local GROMACS CLI with native files retained on failure."""

    executable: str = "gmx"
    directory: Path | str | None = None

    def peptide_in_water(
        self,
        pdb: bytes,
        *,
        padding: Quantity,
        nacl_pairs: int,
        temperature: Quantity,
        steps: int,
        seed: int,
    ) -> PeptidePlan:
        """Review one complete heavy-atom peptide before native preparation."""
        from ._gmx_peptide import review

        return review(self, pdb, padding, nacl_pairs, temperature, steps, seed)

    def restrain_distance(
        self, *, separation: Quantity, target: Quantity, spring: Quantity
    ) -> DistanceReading:
        """Measure one isolated harmonic pull between two Ar sites along positive x."""
        from ._distance import measure

        return measure(self, separation, target, spring)

    def energy_forces(self, simulation: Simulation) -> PairForces:
        """Evaluate the shared two-site LJ control at step zero only."""
        from importlib import import_module
        from importlib.metadata import version

        state = replace(initial_state(simulation, 1), steps=0)
        if len(state.positions) != 2:
            raise ValueError("This step-zero control requires two sites.")
        try:
            reader = import_module("MDAnalysis.coordinates.TRR")
        except ImportError as exc:
            raise RuntimeError("Install kidepolku[mdanalysis] to read TRR forces.") from exc
        directory = _inputs(state, self.directory)
        _call(self, directory, _COMMANDS)
        with reader.TRRReader(str(directory / "run.trr"), convert_units=False) as trr:
            if (
                len(trr) != 1
                or trr[0].data["step"] != 0
                or trr[0].time != 0
                or not trr[0].has_forces
            ):
                raise ValueError("Require one TRR frame with forces at step zero.")
            frame = trr[0]
            forces = _ordered_forces(
                directory / "system.gro",
                state,
                frame.positions.tolist(),
                frame.forces.tolist(),
            )
        energy = _read_xvg(directory / "energy.xvg", 0, state.dt, 2)[0].potential_energy
        record(
            directory,
            dict(
                state.metadata,
                steps=state.steps,
                engine="GROMACS",
                commands=_COMMANDS,
                energy_stdin=_SELECTION,
                reader="MDAnalysis " + version("MDAnalysis"),
                atom_ids=[1, 2],
                positions_nm=state.positions,
                mapping="GRO numbers and initial TRR positions in nm",
                forces_kJ_mol_nm=[[x.value for x in f] for f in forces],
                cell_energy_kJ_mol=energy.value,
            ),
            (),
        )
        return PairForces(directory, (1, 2), energy, forces)

    def pause_nve(self, simulation: Simulation, steps: int, *, after: int) -> NVECheckpoint:
        """Save the frozen 40-step Ar control halfway through for native continuation."""
        from ._continuation import pause

        return pause(self, simulation, steps, after)

    def prepare(self, simulation: Simulation, steps: int) -> Path:
        """Write inspectable coordinates, topology and controls without invoking gmx."""
        return _inputs(initial_state(simulation, steps), self.directory)

    def execute(self, simulation: Simulation, steps: int) -> Dynamics:
        """Preprocess, run one CPU thread and extract the energy series."""
        state = initial_state(simulation, steps)
        directory = _inputs(state, self.directory)
        _call(self, directory, _COMMANDS)
        return _collect(state, directory)

    @overload
    def run_v_rescale(
        self, simulation: Simulation, steps: int, *, group: str, pressure: IsotropicCRescale
    ) -> CellRun: ...
    @overload
    def run_v_rescale(
        self, simulation: Simulation, steps: int, *, group: str, pressure: None = None
    ) -> Dynamics: ...

    def run_v_rescale(
        self,
        simulation: Simulation,
        steps: int,
        *,
        group: str,
        pressure: IsotropicCRescale | None = None,
    ) -> Dynamics:
        """Run Ar with verified controls. Isotropic pressure runs retain every cell sample."""
        state, directory = _bath(self, simulation, steps, group, pressure)
        _call(self, directory, _COMMANDS[1:])
        if pressure is None:
            return _collect(state, directory)
        _call(
            self, directory, (_CELL_COMMAND,), selection=_CELL_TERMS, log_name="cell-energy"
        )
        cells = _read_cells(directory / "cell.xvg", state)
        state.metadata.update(
            cell_stdin=_CELL_TERMS,
            cell_units=["ps", "nm^3", "kg/m^3"],
            cell_command=_CELL_COMMAND,
            density_check="mass/volume, N_A = 6.02214076e23 per mol, relative tolerance 2e-6",
        )
        run = _collect(state, directory)
        return CellRun(
            directory,
            run.trajectory,
            *run.results,
            thermo=run.thermo,
            timestep=run.timestep,
            cells=cells,
        )

    def prepare_v_rescale(
        self,
        simulation: Simulation,
        steps: int,
        *,
        group: str,
        pressure: IsotropicCRescale | None = None,
    ) -> Path:
        """Preprocess one Ar bath deck and verify native bath controls without integrating."""
        state, directory = _bath(self, simulation, steps, group, pressure)
        record(directory, state.metadata, ())
        return directory


def _call(
    engine: GROMACS,
    directory: Path,
    commands: tuple[tuple[str, ...], ...],
    *,
    selection: str = _SELECTION,
    log_name: str | None = None,
) -> None:
    binary = shutil.which(engine.executable)
    if binary is None:
        raise FileNotFoundError(
            f"Install GROMACS or set executable to a local gmx path. Inputs in {directory}."
        )
    for command in commands:
        log = directory / f"{log_name or command[0]}.txt"
        with log.open("x", encoding="utf-8") as out:
            completed = subprocess.run(
                [str(Path(binary).absolute()), *command],
                input=selection if command[0] == "energy" else "",
                text=True,
                cwd=directory,
                stdout=out,
                stderr=subprocess.STDOUT,
                check=False,
                # -nt 1 conflicts with an inherited OpenMP thread count above one.
                env=dict(os.environ, OMP_NUM_THREADS="1"),
            )
        if completed.returncode:
            raise RuntimeError(
                f"GROMACS {command[0]} failed. Inspect {log}.{native_error(log)}"
            )


def _processed_options(path: Path, expected: dict[str, str]) -> None:
    """Check GROMACS's echoed MDP entries."""
    actual: dict[str, str] = {}
    for line in path.read_text().splitlines():
        key, sep, value = line.partition(";")[0].partition("=")
        key = key.strip().lower().replace("_", "-")
        if sep and key in expected:
            if key in actual:
                raise ValueError(f"Duplicated processed option {key}")
            actual[key] = value.strip()
    for key, value in expected.items():
        found = actual.get(key, "")
        if found.casefold() == value.casefold():
            continue
        try:
            if float(found) == float(value):
                continue
        except ValueError:
            pass
        raise ValueError(f"Processed {key} differs: expected {value}, got {found!r}")


def _processed(directory: Path, expected: dict[str, str], dof: int) -> None:
    """Check GROMACS's echoed MDP and its independent group DOF calculation."""
    _processed_options(directory / "mdout.mdp", expected)
    log = (directory / "grompp.txt").read_text()
    groups = re.findall(r"degrees of freedom in T-Coupling group (\S+) is (\S+)", log)
    if len(groups) != 1 or groups[0][0] != "System" or float(groups[0][1]) != dof:
        raise ValueError("Unexpected thermostat degrees of freedom.")


def _bath(
    engine: GROMACS,
    simulation: Simulation,
    steps: int,
    group: str,
    pressure: IsotropicCRescale | None = None,
) -> tuple[State, Path]:
    from .provenance import _inputs as describe

    ensemble = simulation.ensemble
    if (
        group != "System"
        or not isinstance(ensemble, (NVT, NPT))
        or any(a.symbol != "Ar" for a in simulation.system.atoms())
    ):
        raise ValueError("Require one System group and NVT or NPT argon.")
    report = simulation.check()
    if not report.ok:
        raise ValueError(str(report))
    assert ensemble.temperature is not None and ensemble.thermostat is not None
    tau = ensemble.thermostat.coupling_time
    if tau is None:
        raise ValueError("Specify a thermostat coupling time.")
    # Reuse the shared zero-momentum velocity draw, not its NVE propagation.
    state = initial_state(
        replace(
            simulation,
            ensemble=NVE(initial_temperature=ensemble.temperature, shared_velocities=True),
        ),
        steps,
    )
    controls = {
        "tcoupl": "v-rescale",
        "tc-grps": group,
        "tau-t": str(tau.to(ps).value),
        "ref-t": str(ensemble.temperature.to(K).value),
        "nsttcouple": "1",
        "pcoupl": "no",
    }
    if isinstance(ensemble, NPT):
        if type(pressure) is not IsotropicCRescale:
            raise ValueError("Specify IsotropicCRescale for this NPT proposal.")
        controls.update(pressure.controls(ensemble))
    elif pressure is not None:
        raise ValueError("Pressure control requires NPT.")
    expected = dict(
        controls,
        **{
            "integrator": "md-vv",
            "ld-seed": str(simulation.seed),
            "dt": str(state.dt),
            "nsteps": str(steps),
            "constraints": "none",
            "gen-vel": "no",
            "comm-mode": "Linear",
            "nstcomm": str(steps + 1),
        },
    )
    directory = _inputs(state, engine.directory, controls)
    _call(engine, directory, _COMMANDS[:1])
    _processed(directory, expected, 3 * len(state.positions) - 3)
    state.metadata.update(
        inputs=describe(simulation),
        check=str(report),
        mode="preprocessed",
        engine="GROMACS",
        initial_draw="Gaussian at bath target, zero COM, 3N-3",
        verified_mdp=expected,
        commands=_COMMANDS[:1],
    )
    return state, directory


def _collect(state: State, directory: Path) -> Dynamics:
    log_text = (directory / "run.log").read_text(encoding="utf-8")
    info = re.search(r"(?m)^GROMACS version:\s*(\S+)", log_text)
    precision = re.search(r"(?m)^Precision:\s*(\S+)", log_text)
    if not info or not precision:
        raise ValueError("Missing GROMACS version or precision in run.log.")
    trajectory = directory / "run.trr"
    rows = _read_xvg(directory / "energy.xvg", state.steps, state.dt, len(state.positions))
    return finish(
        state,
        directory,
        trajectory,
        rows,
        dict(
            engine="GROMACS",
            mode="local-execution",
            version=info[1],
            precision=precision[1],
            commands=state.metadata.get("continuation_commands", _COMMANDS),
            energy_stdin=_SELECTION,
            integrator="md-vv",
            trajectory_unit="nm",
            linear_com_interval=state.steps + 1,
            temperature_method="native T on 3N-3 degrees of freedom",
        ),
    )


_CELL_COMMAND = ("energy", "-f", "run.edr", "-o", "cell.xvg", "-dp", "-xvg", "xmgrace")
_CELL_TERMS = "Volume\nDensity\n0\n"


@dataclass(frozen=True)
class CellSample:
    """One native cell observation at the energy timestamp."""

    time: Quantity
    volume: Quantity
    density: Quantity


@dataclass(frozen=True)
class CellRun(Dynamics):
    """Short isotropic execution with explicit cell observations."""

    cells: tuple[CellSample, ...] = field(kw_only=True)


def _read_cells(path: Path, state: State) -> tuple[CellSample, ...]:
    return _cell_series(
        path, len(state.positions) * state.mass, state.dt, state.steps, math.prod(state.box)
    )


def _cell_series(
    path: Path, total_mass: float, interval_ps: float, intervals: int, initial_volume: float
) -> tuple[CellSample, ...]:
    """Check GROMACS volume and density given cell mass in g/mol and volume in nm³."""
    text = path.read_text()
    if re.findall(r'(?m)^@\s+s(\d+)\s+legend\s+"([^"]+)"', text) != [
        ("0", "Volume"),
        ("1", "Density"),
    ] or re.findall(r'(?m)^@\s+([xy])axis\s+label\s+"([^"]+)"', text) != [
        ("x", "Time (ps)"),
        ("y", "(nm^3), (kg/m^3)"),
    ]:
        raise ValueError("Unexpected cell columns or units.")
    samples: list[CellSample] = []
    mass_kg = total_mass * 1e-3 / 6.02214076e23
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith(("#", "@")):
            continue
        time, v, rho = map(float, line.split())
        if not math.isclose(time, len(samples) * interval_ps, abs_tol=5.1e-7, rel_tol=0):
            raise ValueError("Unexpected cell timestamp.")
        if not all(math.isfinite(x) and x > 0 for x in (v, rho)) or not math.isclose(
            mass_kg / (v * 1e-27), rho, rel_tol=2e-6
        ):
            raise ValueError("Nonphysical volume or inconsistent density.")
        samples.append(CellSample(time * ps, v * nm**3, rho * (kg / m**3)))
    if len(samples) != intervals + 1 or not math.isclose(
        samples[0].volume.value, initial_volume, rel_tol=2e-6
    ):
        raise ValueError("Missing or inconsistent initial cell or sample count.")
    if all(s.volume == samples[0].volume for s in samples):
        raise ValueError("No volume change observed. Check coupling and run length.")
    return tuple(samples)


@dataclass(frozen=True)
class PairForces:
    """Whole-cell potential energy and ordered force vectors from a native TRR."""

    directory: Path
    atom_ids: tuple[int, int]
    energy: Quantity
    forces: tuple[tuple[Quantity, Quantity, Quantity], ...]


def _ordered_forces(
    path: Path, state: State, positions: list[list[float]], forces: list[list[float]]
) -> tuple[tuple[Quantity, Quantity, Quantity], ...]:
    lines = path.read_text().splitlines()
    if len(lines) != 5 or int(lines[1]) != 2 or len(positions) != 2 or len(forces) != 2:
        raise ValueError("Expected two atoms in GRO and TRR.")
    unit = kJ_per_mol / nm
    out = []
    for i, (expected, coords, row) in enumerate(
        zip(state.positions, positions, forces, strict=True), 1
    ):
        site = lines[i + 1]
        if int(site[15:20]) != i or site[10:15].strip() != "X":
            raise ValueError("Unexpected GRO atom identity.")
        native = tuple(float(site[j : j + 15]) for j in (20, 35, 50))
        if (
            len(coords) != 3
            or math.dist(native, expected) > 1e-9
            or math.dist(coords, expected) > 1e-6
            or not all(math.isfinite(x) for x in coords)
            or math.dist(coords, state.positions[2 - i]) <= 1e-6
        ):
            raise ValueError("Unverified TRR atom order.")
        x, y, z = row
        out.append((x * unit, y * unit, z * unit))
    return tuple(out)
