"""Generate and run a GROMACS velocity-Verlet deck for the shared neutral LJ cell."""

from __future__ import annotations

import math
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ._engine import Dynamics, fresh
from ._portable import R, State, finish, initial_state
from .lammps.parse import Thermo
from .units import K, Pa, bar, kJ_per_mol

if TYPE_CHECKING:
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


def _inputs(state: State, output: Path | str | None) -> Path:
    if state.dt < 1e-6:
        raise ValueError("XVG timestamps require a timestep of at least 0.000001 ps.")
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
continuation = yes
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
    directory = fresh(output, "gromacs")
    for name, text in (("system.gro", gro), ("system.top", top), ("run.mdp", mdp)):
        (directory / name).write_text(text, encoding="ascii")
    return directory


def _read_xvg(path: Path, steps: int, dt: float, count: int) -> list[Thermo]:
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
        # The input already has zero COM momentum. Linear removal runs at
        # initialisation only, which requests native 3N-3 temperature reporting.
        native = 2 * ke / ((3 * count - 3) * R)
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
class GROMACS:
    """Optional local GROMACS CLI with native files retained on failure."""

    executable: str = "gmx"
    directory: Path | str | None = None

    def prepare(self, simulation: Simulation, steps: int) -> Path:
        """Write inspectable coordinates, topology and controls without invoking gmx."""
        return _inputs(initial_state(simulation, steps), self.directory)

    def execute(self, simulation: Simulation, steps: int) -> Dynamics:
        """Preprocess, run one CPU thread and extract the energy series."""
        state = initial_state(simulation, steps)
        directory = _inputs(state, self.directory)
        binary = shutil.which(self.executable)
        if binary is None:
            raise FileNotFoundError(
                f"Install GROMACS or set executable to a local gmx path. Inputs in {directory}."
            )
        for command in _COMMANDS:
            log = directory / f"{command[0]}.txt"
            with log.open("x", encoding="utf-8") as out:
                completed = subprocess.run(
                    [str(Path(binary).absolute()), *command],
                    input=_SELECTION if command[0] == "energy" else "",
                    text=True,
                    cwd=directory,
                    stdout=out,
                    stderr=subprocess.STDOUT,
                    check=False,
                )
            if completed.returncode:
                raise RuntimeError(f"GROMACS {command[0]} failed. Inspect {log}.")
        log_text = (directory / "run.log").read_text(encoding="utf-8")
        info = re.search(r"(?m)^GROMACS version:\s*(\S+)", log_text)
        precision = re.search(r"(?m)^Precision:\s*(\S+)", log_text)
        if not info or not precision:
            raise ValueError("Missing GROMACS version or precision in run.log.")
        trajectory = directory / "run.trr"
        rows = _read_xvg(directory / "energy.xvg", steps, state.dt, len(state.positions))
        return finish(
            state,
            directory,
            trajectory,
            rows,
            dict(
                engine="GROMACS",
                version=info[1],
                precision=precision[1],
                commands=_COMMANDS,
                energy_stdin=_SELECTION,
                integrator="md-vv",
                trajectory_unit="nm",
                linear_com_interval=steps + 1,
                temperature_method="native T on 3N-3 degrees of freedom",
            ),
        )
