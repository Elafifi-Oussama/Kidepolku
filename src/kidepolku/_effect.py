"""Measure what native lines do to the starting structure, whatever these lines mean.

Kidepolku cannot know the physics behind a line in another language. It can calculate the
starting structure with and without the lines. The change of the energy shows a wrong unit
at once, and forces that do not follow from the energy show a broken model. This finds
common mistakes. It is not a comparison with an independent result.
"""

from __future__ import annotations

import json
import re
import shutil
import sys
from collections.abc import Iterable
from dataclasses import asdict, dataclass, replace
from importlib import import_module
from pathlib import Path
from threading import Event
from typing import Any, Literal

from ._engine import native_text
from ._fluid import _run, find, trr_frames
from ._native import Native, lammps_parts, openmm_module
from ._setup import Setup, Stage
from ._translate import _KCAL, _gromacs_index, _mdp, _named_atoms, label, translate

FOLDER = "native-check"
Verdict = Literal["nothing", "agree", "no energy", "disagree", "unclear"]
# The farthest atom moves by this much in nm. A second, smaller step confirms a disagreement.
_STEPS = (4e-3, 8e-4)
_SHAKEN = 5e-3  # nm, the first random displacement of each coordinate
# Forces and energy may differ by this part. It covers pairs that cross a plain cutoff.
_PART = 0.03
# The forces of a mesh or a table follow from its energy to about this part.
_SMOOTH = 5e-4
# Smallest part of a total energy that each engine resolves.
_DIGITS = {"LAMMPS": 1e-9, "OpenMM": 2e-7, "GROMACS": 1e-6}
# A bond that breaks at 0.3 nm needs less. In kJ/mol/nm.
_STRONG = 5e4
_UNITS = {
    "LAMMPS": "kcal/mol, Å, fs and atm",
    "OpenMM": "kJ/mol, nm and ps",
    "GROMACS": "kJ/mol, nm, ps and bar",
}


@dataclass(frozen=True)
class Effect:
    """The starting structure with and without the native lines of one stage."""

    engine: str
    stage: str  # empty for the lines of the whole study
    before: float  # potential energy in kJ/mol without the lines
    after: float
    force: float  # largest change of the force on an atom in kJ/mol/nm
    changed: int  # atoms whose force changed
    atoms: int
    expected: float  # change of the energy along a small displacement, from the forces
    found: float  # the same change from the energies
    strong: bool
    verdict: Verdict

    @property
    def ok(self) -> bool:
        """Report that nothing here looks like a mistake."""
        return self.verdict != "disagree" and not self.strong

    def __str__(self) -> str:
        """State the numbers first and what they mean after them."""
        where = f" of stage {self.stage}" if self.stage else ""
        head = f"general check of the native lines{where}: "
        if self.verdict == "nothing":
            return head + (
                "they change neither the energy nor the forces of the starting structure"
            )
        rows = [
            f"starting energy {self.before:.8g} without them and {self.after:.8g} kJ/mol "
            f"with them. The force changes on {self.changed} of {self.atoms} atoms, by "
            f"{self.force:.3g} kJ/mol/nm at most"
        ]
        if self.strong:
            rows.append(
                "WARNING: this is very strong. Check the units. "
                f"{self.engine} reads {_UNITS[self.engine]} here"
            )
        pair = f"{self.found:.3g} instead of {self.expected:.3g} kJ/mol"
        if self.verdict == "agree":
            rows.append("The forces follow from the energy")
        elif self.verdict == "unclear":
            rows.append("The effect is too small to compare the forces with the energy")
        elif self.verdict == "no energy":
            rows.append(
                "They add forces but no energy. This is right for friction, random forces "
                "and a constant push, and wrong for anything else"
            )
            if self.engine == "LAMMPS":
                rows.append(
                    "If a fix has an energy, 'fix_modify NAME energy yes' adds it to the "
                    "potential energy"
                )
        elif self.verdict == "disagree":
            rows.append(
                "WARNING: the forces do not follow from the energy. A small displacement "
                f"changes it by {pair}. Common reasons are a wrong table, one wrong unit, or "
                "a potential that is cut where it is not zero. Find the reason before you "
                "use these results"
            )
        return head + ". ".join(rows)


def measure(
    setup: Setup,
    engine: str,
    folder: Path,
    files: Iterable[Path] = (),
    stop: Event | None = None,
) -> list[Effect]:
    """Calculate the starting structure with and without native lines, once for each set."""
    np = import_module("numpy")
    home = folder / FOLDER
    home.mkdir()
    for path in files:
        shutil.copyfile(path, home / path.name)
    points = _Points(np, setup, engine, home, stop)
    found = [_effect(np, points, *part) for part in _parts(setup, engine)]
    rows = [dict(asdict(e), ok=e.ok, says=str(e)) for e in found]
    (home / "effect.json").write_text(
        json.dumps(rows, indent=1, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return found


def _parts(setup: Setup, engine: str) -> list[tuple[str, Stage]]:
    """Name each different set of lines and one stage in which it acts."""
    own = {n.stage for n in setup.lines_for(engine) if n.stage}
    shared = [s for s in setup.stages if s.name not in own]
    found = [(s.name, s) for s in setup.stages if s.name in own]
    if setup.lines_for(engine, "") and (shared or not found):
        found.insert(0, ("", shared[0]))
    return found


class _Points:
    """Energies and forces of displaced copies of the starting structure."""

    def __init__(
        self, np: Any, setup: Setup, engine: str, home: Path, stop: Event | None
    ) -> None:
        self.np, self.setup, self.engine = np, setup, engine
        self.home, self.stop = home, stop
        self.made = 0

    def __call__(self, stage: Stage, shift: Any, native: bool) -> tuple[float, Any]:
        """Return the potential energy in kJ/mol and the forces in kJ/mol/nm."""
        self.made += 1
        name = f"{self.made:02d}-{'with' if native else 'without'}"
        setup = replace(self.setup, positions=self.setup.positions + shift)
        way = {"LAMMPS": _lammps, "OpenMM": _openmm, "GROMACS": _gromacs}[self.engine]
        energy, forces = way(setup, stage, native, self.home, name, self.stop)
        table = self.np.array(forces, dtype=float)
        if table.shape != (setup.atoms, 3) or not self.np.isfinite([energy]).all():
            raise ValueError(f"{self.engine} returned no complete forces for {name}.")
        return energy, table


def _effect(np: Any, points: _Points, name: str, stage: Stage) -> Effect:
    rest = np.zeros_like(points.setup.positions)
    before, base = points(stage, rest, False)
    after, acted = points(stage, rest, True)
    change = acted - base
    size = np.sqrt((change**2).sum(1))
    usual = float(np.sqrt((base**2).sum(1)).max())
    least = max(1e-4, 1e-5 * usual if points.engine != "LAMMPS" else 1e-9 * usual)
    largest = float(size.max())
    noise = _DIGITS[points.engine] * max(abs(before), abs(after)) + 1e-6
    strong = largest > _STRONG and largest > 2 * usual
    count = int((size > least).sum())
    common = (points.engine, name, before, after, largest, count, len(size))
    if largest <= least and abs(after - before) <= noise:
        return Effect(*common, 0.0, 0.0, False, "nothing")
    replaced = points.engine == "LAMMPS" and any(
        lammps_parts(n)[0] for n in _lines(points.setup, "LAMMPS", stage)
    )
    # In a perfect crystal every force is zero by symmetry, so the atoms first leave it.
    rng = np.random.default_rng(20261226)
    here = _SHAKEN * rng.uniform(-1, 1, change.shape)
    (u0, f0), (u1, f1) = points(stage, here, False), points(stage, here, True)
    pull = f1 - f0
    top = float(np.sqrt((pull**2).sum(1)).max())
    # Along the added force the energy changes most. The random part also finds an atom
    # that should feel a force and does not.
    along = (pull / top if top > least else 0 * pull) + 0.2 * rng.normal(size=pull.shape)
    along /= np.sqrt((along**2).sum(1)).max()
    verdict: Verdict = "unclear"
    expected = found = 0.0
    for step in _STEPS:
        there = here + step * along
        (u2, f2), (u3, f3) = points(stage, there, False), points(stage, there, True)
        now = (u3 - u2) - (u1 - u0)
        # The mean force of both ends times the way.
        wanted = -step / 2 * float(((pull + f3 - f2) * along).sum())
        rough = 0.0
        if replaced:
            # New interactions are judged no harder than the checked ones that they replace.
            work = np.sqrt((f1**2).sum(1) * (along**2).sum(1)).sum()
            usual_gap = (u2 - u0) + step / 2 * float(((f0 + f2) * along).sum())
            rough = max(_SMOOTH * step * float(work), 2 * abs(usual_gap))
        seen = _verdict(now, wanted, noise, rough)
        if seen == "no energy" and replaced:
            seen = "disagree"  # A potential always has an energy.
        if verdict == "unclear" or seen != "unclear":
            expected, found, verdict = wanted, now, seen
        if verdict != "disagree":
            break
    return Effect(*common, expected, found, strong, verdict)


def _verdict(found: float, expected: float, noise: float, rough: float) -> Verdict:
    """Compare the change of the energy with the work of the forces."""
    room = _PART * max(abs(expected), abs(found)) + 2 * noise + rough
    if max(abs(expected), abs(found)) < 20 * noise + 3 * rough:
        return "unclear"
    if abs(found - expected) <= room:
        return "agree"
    return "no energy" if abs(found) <= room else "disagree"


# One energy and its forces on each engine


def _lines(setup: Setup, engine: str, stage: Stage) -> list[Native]:
    return setup.lines_for(engine, "") + setup.lines_for(engine, stage.name)


def _lammps(
    setup: Setup, stage: Stage, native: bool, home: Path, name: str, stop: Event | None
) -> tuple[float, Any]:
    np = import_module("numpy")
    files = translate(setup, "LAMMPS").files
    (home / f"{name}.data").write_text(files["system.data"], encoding="utf-8")
    head = files["in.verify"].partition("thermo_modify")[0].splitlines()
    # SHAKE adds its own forces, which do not belong to any energy.
    deck = [x for x in head if not x.startswith("fix fixed ")]
    deck[deck.index("read_data system.data")] = f"read_data {name}.data"
    if native:
        parts = [lammps_parts(n) for n in _lines(setup, "LAMMPS", stage)]
        deck += [line for model, _ in parts for line in model]
        deck += [line for _, acts in parts for line in acts]
    deck += [
        "thermo_modify norm no",
        "run 0",
        'print "KIDEPOLKU $(pe:%.16g)"',
        f"write_dump all custom {name}.forces id fx fy fz modify sort id format float %.16g",
    ]
    (home / f"{name}.in").write_text("\n".join(deck) + "\n", encoding="utf-8")
    args = [*find("LAMMPS"), "-in", f"{name}.in", "-log", f"{name}.log"]
    _run("LAMMPS", args, home, f"{name}.txt", stop)
    energy = re.search(r"(?m)^KIDEPOLKU (\S+)$", native_text(home / f"{name}.log"))
    if not energy:
        raise ValueError(f"LAMMPS reported no energy. Inspect {name}.log.")
    forces = np.loadtxt(home / f"{name}.forces", skiprows=9, ndmin=2)[:, 1:]
    return float(energy[1]) * _KCAL, forces * 10 * _KCAL


def _openmm(
    setup: Setup, stage: Stage, native: bool, home: Path, name: str, stop: Event | None
) -> tuple[float, Any]:
    files = translate(setup, "OpenMM").files
    for item in ("model.json", "run.py"):
        (home / item).write_text(files[item], encoding="utf-8")
    (home / "native.py").write_text(
        openmm_module(setup.lines_for("OpenMM"), _named_atoms(setup)), encoding="utf-8"
    )
    # The script reads the start under this name. A copy stays for each point.
    for item in ("start.json", f"{name}.start.json"):
        (home / item).write_text(files["start.json"], encoding="utf-8")
    args = [sys.executable, "run.py", "forces", f"{name}.json"]
    args += [stage.name] if native else []
    _run("OpenMM", args, home, f"{name}.txt", stop)
    data = json.loads((home / f"{name}.json").read_text(encoding="utf-8"))
    return data["energy"], data["forces"]


def _gromacs(
    setup: Setup, stage: Stage, native: bool, home: Path, name: str, stop: Event | None
) -> tuple[float, Any]:
    from ._md import _gromacs_terms

    (binary,) = find("GROMACS")
    files = translate(setup if native else replace(setup, native=()), "GROMACS").files
    own = f"{label(setup.stages.index(stage) + 1, stage)}.mdp"
    options = _options(files[own]) | {
        k: v
        for k, v in _options(files["verify.mdp"]).items()
        if k in ("ewald-rtol", "fourierspacing", "pme-order")
    }
    # Kept coordinates must not be moved onto the fixed distances before the energy.
    options |= {"continuation": "yes", "gen-vel": "no", "nsteps": "0", "nstfout": "1"}
    options |= {"nstenergy": "1", "nstcalcenergy": "1"}
    (home / f"{name}.mdp").write_text(_mdp(options), encoding="utf-8")
    (home / f"{name}.gro").write_text(files["system.gro"], encoding="utf-8")
    (home / "system.top").write_text(files["system.top"], encoding="utf-8")
    (home / "index.ndx").write_text(_gromacs_index(setup), encoding="utf-8")
    grompp = [
        binary,
        "grompp",
        "-f",
        f"{name}.mdp",
        "-p",
        "system.top",
        "-c",
        f"{name}.gro",
    ]
    grompp += [
        "-n",
        "index.ndx",
        "-o",
        f"{name}.tpr",
        "-po",
        f"{name}.out.mdp",
        "-maxwarn",
        "20",
    ]
    _run("GROMACS", grompp, home, f"{name}.grompp.txt", stop)
    mdrun = [binary, "mdrun", "-s", f"{name}.tpr", "-deffnm", f"{name}.run", "-nb", "cpu"]
    mdrun += ["-ntomp", str(setup.cores)]
    if not Path(binary).name.startswith("gmx_mpi"):
        mdrun += ["-ntmpi", "1"]
    _run("GROMACS", mdrun, home, f"{name}.mdrun.txt", stop)
    energy = _gromacs_terms(home, binary, f"{name}.run", ["Potential"], stop)[0][1]
    _, _, forces = next(trr_frames(home / f"{name}.run.trr", sides=True, forces=True))
    return float(energy), forces


def _options(text: str) -> dict[str, str]:
    rows = (line.partition("=") for line in text.splitlines() if "=" in line)
    return {k.strip(): v.strip() for k, _, v in rows}


# Results that native lines and tools write


def written(setup: Setup, engine: str, folder: Path, known: set[str]) -> list[str]:
    """Warn of a file that native lines ask for and that is missing, empty or all zero."""
    found = []
    words: list[str] = []
    for line in (x.split() for n in setup.lines_for(engine) for x in n.lines):
        if engine == "LAMMPS":
            words += line[5:6] if line[0] == "dump" else []
            words += [b for a, b in zip(line, line[1:], strict=False) if a == "file"]
    for word in dict.fromkeys(w.strip("\"'") for w in words):
        if "*" in word or "$" in word or word in known:
            continue
        if not (folder / word).is_file():
            found.append(f"{word} was asked for but never written")
        elif why := hollow(native_text(folder / word)):
            found.append(f"{word} {why}")
    return found


def hollow(text: str) -> str:
    """Say why a table holds no result, or return an empty text."""
    rows = []
    for line in text.splitlines():
        if line.strip() and line.lstrip()[0] not in "#@&":
            cells = [
                c for c in line.split() if re.fullmatch(r"[-+]?[\d.]+([eE][-+]?\d+)?", c)
            ]
            rows.append([float(c) for c in cells])
    # The first column is the time, the distance or a number of the row.
    values = [v for row in rows for v in row[1:]]
    if not values:
        return "holds no numbers"
    return "holds nothing but zeros" if not any(values) else ""
