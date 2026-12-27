"""Verify a translation, run it on one engine and bring the results into one format."""

from __future__ import annotations

import csv
import json
import math
import re
import sys
import tempfile
from collections.abc import Iterator
from dataclasses import asdict, dataclass
from importlib import import_module
from pathlib import Path
from threading import Event
from typing import Any

from ._audit import check_distances, check_masses, last_energy, shaken
from ._effect import Effect, measure, written
from ._engine import record
from ._fluid import Stopped, _run, find, trr_frames
from ._reference import MAX_ATOMS as MAX_ATOMS
from ._reference import energies, tail
from ._setup import COULOMB, R, Setup, Site, Species, Stage, type_key
from ._solute import rotation, solute, start_pdb
from ._translate import _ATM, _KCAL, Translation, label, methods, translate

COLUMNS = (
    "temperature_K",
    "pressure_MPa",
    "potential_kJ_mol",
    "kinetic_kJ_mol",
    "volume_nm3",
)
# A larger trajectory.xyz keeps the solute only, in bytes. The engine keeps all atoms.
LARGEST_TRAJECTORY = 200_000_000
# Messages that GROMACS always gives for these inputs. Any other warning stops the run.
_EXPECTED = (
    r"should not be used without",
    r"You are using a plain Coulomb cut-off",
    r"With Verlet lists the optimal nstlist is >= 10",
    r"verlet-buffer-tolerance = -1",
    r"The Berendsen barostat",
    r"nstcomm < nstcalcenergy",
    r"You are using geometric combination rules",
    r"With Nose-Hoover T-coupling",
)


@dataclass(frozen=True)
class Check:
    """One energy term of the starting structure on the engine and in the reference.

    expected is the part of the difference that is known, because the engine counts pairs
    in the tail correction in its own way. It is zero for every other term.
    """

    term: str
    engine: float
    reference: float
    tolerance: float
    expected: float = 0.0

    @property
    def ok(self) -> bool:
        """Report agreement within the stated tolerance."""
        return abs(self.engine - self.reference - self.expected) <= self.tolerance


@dataclass(frozen=True)
class Table:
    """Samples of one stage, with one list for each of COLUMNS."""

    stage: str
    step: list[int]
    columns: dict[str, list[float]]


@dataclass(frozen=True)
class SimulationRun:
    """Checked output of one engine in the shared format."""

    engine: str
    version: str
    directory: Path
    setup: Setup
    tables: tuple[Table, ...]
    checks: tuple[Check, ...]
    methods: str
    effects: tuple[Effect, ...] = ()
    warnings: tuple[str, ...] = ()
    # The potential energy of the last frame, if the box is not too large.
    end: Check | None = None


# How many pairs n atoms of one type make: n (n + this) / 2.
_COUNT = {"LAMMPS": 0, "OpenMM": 1, "GROMACS": -1}


def _tail_shift(setup: Setup, engine: str) -> float:
    """Return how far the tail correction of an engine lies from the reference in kJ/mol.

    All three take the mean over pairs of types and multiply it by half the square of the
    number of atoms. LAMMPS counts n^2 / 2 pairs of equal atoms, like the reference. OpenMM
    counts n (n + 1) / 2. GROMACS counts n (n - 1) / 2, leaves out the pairs that bonds
    exclude, and corrects the attraction but not the repulsion.
    """
    f = setup.interactions
    if not f.tail or engine == "LAMMPS":
        return 0.0
    rc, extra, atoms = f.cutoff, _COUNT[engine], setup.atoms
    repulsion = engine != "GROMACS"

    def beyond(a: Site, b: Site) -> float:
        sigma, epsilon = f.pair(a, b)
        return epsilon * (repulsion * sigma**12 / (9 * rc**9) - sigma**6 / (3 * rc**3))

    counts: dict[tuple[object, ...], int] = {}
    for kind, n in setup.contents:
        for s in kind.sites:
            counts[type_key(s)] = counts.get(type_key(s), 0) + n
    kinds = setup.types()
    total, pairs = 0.0, atoms * (atoms + extra) / 2
    for i, a in enumerate(kinds):
        n = counts[type_key(a)]
        total += n * (n + extra) / 2 * beyond(a, a)
        total += sum(n * counts[type_key(b)] * beyond(a, b) for b in kinds[i + 1 :])
    if engine == "GROMACS":
        for kind, n in setup.contents:
            for i, j in kind.separations():
                total -= n * beyond(kind.sites[i], kind.sites[j])
                pairs -= n
    # GROMACS corrects nothing if every pair is excluded, as in a single water molecule.
    mean = total / pairs if pairs > 0 else 0.0
    return 8 * math.pi * atoms**2 / math.prod(setup.box) * mean - tail(setup)


# The part of the large numbers behind a Coulomb energy that each engine may miss.
_SHARE = {"GROMACS": 1e-6, "LAMMPS": 6e-7, "OpenMM": 1.5e-7}


def _large(setup: Setup) -> float:
    """Add up the self energy and the energies of excluded pairs, in kJ/mol."""
    np = import_module("numpy")
    large = 0.0
    for kind, n in setup.contents:
        for s in kind.sites:
            large += n * COULOMB / math.sqrt(math.pi) * 5 * s.charge**2
        shape = np.array(kind.shape)
        for i, j in kind.separations():
            pair = abs(kind.sites[i].charge * kind.sites[j].charge)
            if pair:
                large += n * COULOMB * pair / float(np.linalg.norm(shape[i] - shape[j]))
    return large


def tolerances(setup: Setup, engine: str = "GROMACS") -> dict[str, float]:
    """State how far an engine may differ from the reference, term by term, in kJ/mol.

    Bonded terms and Lennard-Jones pairs allow single precision. The Coulomb energy is a
    small rest of large numbers: the self energy and the energies of excluded pairs,
    250 000 kJ/mol for 216 waters and 51 million for 97 035 atoms. GROMACS sums in single
    precision. It left up to 7e-7 of them in small boxes over many starts, and 3.0e-7 to
    3.9e-7 for proteins in 16 018 to 97 035 atoms with the threads of _verify. One thread
    left 6.4e-6. In 80 boxes of water with cutoffs from 0.6 to 1.2 nm GROMACS left up to
    6.5e-7, LAMMPS 2.9e-7 and OpenMM 5.7e-8. The last two are held to about twice that.
    """
    mesh = 5e-5 * setup.atoms if setup.interactions.pme else 0.0
    return {"coulomb": _SHARE[engine] * _large(setup) + mesh}


def compare(
    setup: Setup,
    found: dict[str, float],
    exact: dict[str, float],
    engine: str | None = None,
) -> list[Check]:
    """Set each term beside the reference with its tolerance.

    Name the engine to subtract the known difference of its tail correction. Without a name
    the largest one of the three engines is added to the tolerance.
    """
    allowed = tolerances(setup, engine or "GROMACS")
    shift = 0.0
    if engine:
        shift = _tail_shift(setup, engine)
    else:
        allowed["lennard-jones"] = max(abs(_tail_shift(setup, e)) for e in _COUNT)
    rows = []
    for term, value in exact.items():
        # LAMMPS and OpenMM add Coulomb energies in double precision.
        single = term != "coulomb" or engine in (None, "GROMACS")
        rough = (2e-5 if single else 2e-6) * abs(value) + 1e-3
        known = shift if term == "lennard-jones" else 0.0
        rows.append(Check(term, found[term], value, rough + allowed.get(term, 0.0), known))
    return rows


# Reading native results


def _lammps_check(folder: Path) -> dict[str, float]:
    text = (folder / "verify.log").read_text(encoding="utf-8", errors="replace")
    match = re.search(r"(?m)^KIDEPOLKU (.+)$", text)
    if not match:
        raise ValueError("LAMMPS did not report the starting energy. Inspect verify.log.")
    bond, angle, torsion, lj, short, long, _ = (float(v) * _KCAL for v in match[1].split())
    return {
        "bonds": bond,
        "angles": angle,
        "torsions": torsion,
        "lennard-jones": lj,
        "coulomb": short + long,
    }


def _lammps_table(folder: Path, name: str) -> Table:
    table = Table(name, [], {c: [] for c in COLUMNS})
    scale = (1.0, _ATM, _KCAL, _KCAL, 1e-3)
    with (folder / f"{name}.log").open(encoding="utf-8", errors="replace") as lines:
        header = ["Step", "Temp", "Press", "PotEng", "KinEng", "Volume"]
        if not any(line.split() == header for line in lines):
            raise ValueError(f"LAMMPS wrote no samples for {name}. Inspect {name}.log.")
        for line in lines:
            if line.startswith("Loop time"):
                return table
            cells = line.split()
            if not cells or not re.fullmatch(r"\d+", cells[0]):
                continue
            _add(
                table,
                int(cells[0]),
                [float(v) * f for v, f in zip(cells[1:], scale, strict=True)],
            )
    raise ValueError(f"LAMMPS did not finish {name}. Inspect {name}.log.")


def _lammps_frames(np: Any, folder: Path, name: str) -> Iterator[tuple[int, Any, Any]]:
    with (folder / f"{name}.dump").open(encoding="utf-8") as lines:
        for head in lines:
            if head.strip() != "ITEM: TIMESTEP":
                raise ValueError("Unexpected line in the LAMMPS trajectory.")
            step = int(next(lines))
            next(lines)
            count = int(next(lines))
            next(lines)
            low, high = np.array(
                [[float(v) for v in next(lines).split()] for _ in range(3)]
            ).T
            next(lines)
            rows = np.array(
                [[float(v) for v in next(lines).split()[1:]] for _ in range(count)]
            )
            yield step, (high - low) / 10, (rows - low) / 10


def _gromacs_terms(
    folder: Path, binary: str, name: str, terms: list[str], stop: Any
) -> Any:
    args = [binary, "energy", "-f", f"{name}.edr", "-o", f"{name}.xvg", "-dp"]
    args += ["-xvg", "xmgrace"]
    _run("GROMACS", args, folder, f"{name}.energy.txt", stop, "\n".join(terms) + "\n0\n")
    legends: list[str] = []
    rows = []
    with (folder / f"{name}.xvg").open(encoding="utf-8") as lines:
        for line in lines:
            if match := re.match(r'@\s+s\d+\s+legend\s+"([^"]+)"', line):
                legends.append(match[1])
            elif line[0] not in "@#":
                rows.append([float(v) for v in line.split()])
    plain = [t.replace("-", " ") for t in terms]
    if [x.replace("-", " ") for x in legends] != plain:
        raise ValueError(f"GROMACS reported {legends} instead of {terms}.")
    return rows


def _gromacs_check(setup: Setup, folder: Path, binary: str, stop: Any) -> dict[str, float]:
    f = setup.interactions
    kinds = [kind for kind, _ in setup.contents]
    close = any(d == 3 for kind in kinds for d in kind.separations().values())
    parts = {
        "bonds": ["Bond"] if any(b[3] for k in kinds for b in k.bonds) else [],
        "angles": ["Angle"] if any(a[4] for k in kinds for a in k.angles) else [],
        "torsions": (["Proper-Dih."] if any(k.torsions for k in kinds) else [])
        + (["Per.-Imp.-Dih."] if any(k.impropers for k in kinds) else []),
        "lennard-jones": ["LJ-(SR)"]
        + (["Disper.-corr."] if f.tail else [])
        + (["LJ-14"] if close and (f.lj14 or f.q14) else []),
        "coulomb": ["Coulomb-(SR)"]
        + (["Coul.-recip."] if f.pme else [])
        + (["Coulomb-14"] if close and (f.lj14 or f.q14) else []),
    }
    order = (
        "Bond Angle Proper-Dih. Per.-Imp.-Dih. LJ-14 Coulomb-14 LJ-(SR) Disper.-corr. "
        "Coulomb-(SR) Coul.-recip."
    ).split()
    terms = [t for t in order if any(t in names for names in parts.values())]
    row = _gromacs_terms(folder, binary, "verify", terms, stop)[0]
    values = dict(zip(terms, row[1:], strict=True))
    return {k: math.fsum(values[t] for t in names) for k, names in parts.items()}


def _gromacs_table(
    setup: Setup, stage: Stage, folder: Path, binary: str, name: str, stop: Any
) -> Table:
    terms = ["Potential", "Kinetic-En.", "Temperature", "Pressure"]
    terms += ["Volume"] if stage.ensemble == "NPT" else []
    table = Table(name, [], {c: [] for c in COLUMNS})
    fixed = _gro_volume(folder / f"{name}.gro")
    for row in _gromacs_terms(folder, binary, name, terms, stop):
        time, u, k, t, p, *v = row
        step = round(time / setup.timestep)
        _add(table, step, [t, p / 10, u, k, v[0] if v else fixed])
    return table


def _gro_volume(path: Path) -> float:
    last = path.read_text(encoding="utf-8").splitlines()[-1].split()
    return math.prod(float(v) for v in last[:3])


def _openmm_table(folder: Path, name: str) -> Table:
    table = Table(name, [], {c: [] for c in COLUMNS})
    with (folder / f"{name}.csv").open(newline="", encoding="ascii") as stream:
        rows = csv.reader(stream)
        next(rows)
        for step, t, p, u, k, v in rows:
            _add(table, int(step), [float(t), float(p) / 10, float(u), float(k), float(v)])
    return table


def _openmm_frames(np: Any, folder: Path, name: str) -> Iterator[tuple[int, Any, Any]]:
    with (folder / f"{name}.xyz").open(encoding="ascii") as lines:
        for head in lines:
            info = next(lines)
            step = int(re.search(r"step=(\d+)", info)[1])  # type: ignore[index]
            box = np.array(json.loads(info.partition("box_nm=")[2]))
            rows = [next(lines).split()[1:] for _ in range(int(head))]
            yield step, box, np.array(rows, dtype=float) / 10


def _add(table: Table, step: int, values: list[float]) -> None:
    if not all(map(math.isfinite, values)):
        raise ValueError(
            f"The engine reported a nonfinite value in {table.stage}, step {step}."
        )
    table.step.append(step)
    for name, value in zip(COLUMNS, values, strict=True):
        table.columns[name].append(value)


def _grompp_warnings(path: Path) -> list[str]:
    """List every warning that is not known to be harmless for these inputs."""
    text = path.read_text(encoding="utf-8", errors="replace")
    found = []
    for match in re.finditer(r"(?ms)^WARNING \d+ [^\n]*\n(.*?)\n\n", text + "\n\n"):
        message = " ".join(match[1].split())
        if not any(re.search(p, message) for p in _EXPECTED):
            found.append(f"GROMACS warns: {message[:400]}")
    return found


# Running


def _verify(
    setup: Setup, engine: str, folder: Path, stop: Event | None
) -> dict[str, float]:
    if engine == "LAMMPS":
        args = [*find("LAMMPS"), "-in", "in.verify", "-log", "verify.log"]
        _run("LAMMPS", args, folder, "verify.txt", stop)
        return _lammps_check(folder)
    if engine == "GROMACS":
        (binary,) = find("GROMACS")
        # Mixed precision adds the energy in one float for each thread. In a large box the
        # rounding alone reached 37 of 205 000 kJ/mol. More threads add shorter sums.
        threads = max(setup.cores, min(64, setup.atoms // 500))
        extra = ["-nsteps", "0", "-ntomp", str(threads), "-pin", "off"]
        _gromacs_step(setup, binary, folder, "verify", "system.gro", stop, extra)
        return _gromacs_check(setup, folder, binary, stop)
    _run("OpenMM", [sys.executable, "run.py", "verify"], folder, "verify.txt", stop)
    data = json.loads((folder / "verify.json").read_text(encoding="utf-8"))
    return {k: float(v) for k, v in data.items() if k != "version"}


def _gromacs_step(
    setup: Setup,
    binary: str,
    folder: Path,
    name: str,
    start: str,
    stop: Event | None,
    extra: list[str] | None = None,
    state: str = "",
) -> None:
    grompp = ["grompp", "-f", f"{name}.mdp", "-p", "system.top", "-c", start]
    grompp += ["-t", state] if state else []
    grompp += ["-n", "index.ndx"] if (folder / "index.ndx").is_file() else []
    grompp += ["-o", f"{name}.tpr", "-po", f"{name}.out.mdp", "-maxwarn", "20"]
    _run("GROMACS", [binary, *grompp], folder, f"{name}.grompp.txt", stop)
    # Lines that the researcher wrote may cause a warning on purpose. It is shown at the end.
    unknown = _grompp_warnings(folder / f"{name}.grompp.txt")
    if unknown and not setup.lines_for("GROMACS"):
        raise ValueError(unknown[0])
    mdrun = ["mdrun", "-deffnm", name, "-nb", "cpu"]
    if "-ntomp" not in (extra or []):
        mdrun += ["-ntomp", str(setup.cores)]
    if not Path(binary).name.startswith("gmx_mpi"):
        mdrun += ["-ntmpi", "1"]
    _run("GROMACS", [binary, *mdrun, *(extra or [])], folder, f"{name}.mdrun.txt", stop)


def _execute(
    setup: Setup, engine: str, folder: Path, stop: Event | None
) -> tuple[str, list[Table], Any]:
    np = import_module("numpy")
    names = [label(i, s) for i, s in enumerate(setup.stages, 1)]
    if engine == "LAMMPS":
        args = [*find("LAMMPS"), "-in", "in.lammps", "-log", "log.lammps"]
        if setup.cores > 1:
            args += ["-sf", "omp", "-pk", "omp", str(setup.cores)]
        _run("LAMMPS", args, folder, "screen.txt", stop)
        with (folder / "log.lammps").open(encoding="utf-8", errors="replace") as log:
            version = next(log, "").strip()
        tables = [_lammps_table(folder, n) for n in names]
        return version, tables, [_lammps_frames(np, folder, n) for n in names]
    if engine == "GROMACS":
        (binary,) = find("GROMACS")
        start, state = "system.gro", ""
        if setup.minimize:
            _gromacs_step(setup, binary, folder, "minimize", start, stop)
            start = "minimize.gro"
        tables = []
        for name, stage in zip(names, setup.stages, strict=True):
            _gromacs_step(setup, binary, folder, name, start, stop, state=state)
            tables.append(_gromacs_table(setup, stage, folder, binary, name, stop))
            start, state = f"{name}.gro", f"{name}.cpt"
        log_text = (folder / f"{names[-1]}.log").read_text(
            encoding="utf-8", errors="replace"
        )
        found = re.search(r"(?m)^GROMACS version:\s*(\S+)", log_text)
        precision = re.search(r"(?m)^Precision:\s*(\S+)", log_text)
        if not found or not precision or "Finished mdrun" not in log_text:
            raise ValueError("The GROMACS run did not finish. Inspect the stage log.")
        version = f"{found[1]} ({precision[1]} precision)"
        frames = [_gromacs_frames(np, folder, n) for n in names]
        return version, tables, frames
    _run("OpenMM", [sys.executable, "run.py"], folder, "screen.txt", stop)
    # A box that is too large for the reference has no verify.json.
    said = (folder / "screen.txt").read_text(encoding="utf-8", errors="replace")
    named = re.search(r"(?m)^OpenMM (\S+)", said)
    if not named:
        raise ValueError("The OpenMM run did not finish. Inspect screen.txt.")
    version = named[1]
    tables = [_openmm_table(folder, n) for n in names]
    return version, tables, [_openmm_frames(np, folder, n) for n in names]


def _gromacs_frames(np: Any, folder: Path, name: str) -> Iterator[tuple[int, Any, Any]]:
    for step, box, rows in trr_frames(folder / f"{name}.trr", sides=True):
        yield step, np.array(box), np.array(rows)


def _review(setup: Setup, tables: list[Table]) -> list[str]:
    """Refuse a run that is incomplete, unstable or physically inconsistent.

    Return what native lines may explain, but may also have caused by mistake.
    """
    doubts = []
    factor = 2 / (setup.degrees * R)
    for stage, table in zip(setup.stages, tables, strict=True):
        expected = list(range(0, stage.steps + 1, setup.stride))
        if table.step != expected:
            raise ValueError(f"{table.stage}: the engine did not report every sample.")
        c = table.columns
        for step, t, k in zip(
            table.step, c["temperature_K"], c["kinetic_kJ_mol"], strict=True
        ):
            if abs(factor * k - t) > 2e-4 * max(1.0, t):
                raise ValueError(
                    f"{table.stage}: temperature and kinetic energy disagree at step {step}. "
                    "The engine counts other degrees of freedom."
                )
            if t > 100 * stage.temperature:
                raise ValueError(
                    f"{table.stage} became unstable at step {step}. Use a smaller timestep, "
                    "minimize first or start with a larger box."
                )
        if stage.ensemble == "NVE":
            total = [
                u + k
                for u, k in zip(c["potential_kJ_mol"], c["kinetic_kJ_mol"], strict=True)
            ]
            change = max(abs(e - total[0]) for e in total)
            if change > 0.05 * setup.degrees * R * stage.temperature / 2:
                text = f"{table.stage}: the total energy changed by {change:.3g} kJ/mol"
                if not setup.native:
                    hint = (
                        ""
                        if setup.interactions.shift
                        else (
                            " If that changes nothing, the plain cutoff is the reason. Use vdw: shift."
                        )
                    )
                    raise ValueError(f"{text}. Use a smaller timestep.{hint}")
                doubts.append(
                    f"{text}. Repeat it with half the timestep. If the change stays the same, a "
                    "native line does work or a potential is cut where it is not zero"
                )
        smallest = min(c["volume_nm3"]) / math.prod(setup.box)
        if min(setup.box) * smallest ** (1 / 3) <= 2 * setup.interactions.cutoff:
            raise ValueError(f"{table.stage}: the box shrank below twice the cutoff.")
    return doubts


def _whole(np: Any, setup: Setup, box: Any, x: Any, joins: Any = None) -> Any:
    """Join molecules that the box cut and put their centres inside the box."""
    x = x.copy()
    first = 0
    joins = joins or [_joins(kind) for kind, _ in setup.contents]
    for (kind, n), (chains, links) in zip(setup.contents, joins, strict=True):
        size = len(kind.sites)
        mol = x[first : first + n * size].reshape(n, size, 3)
        for a, b in links:
            d = mol[:, b] - mol[:, a]
            mol[:, b] = mol[:, a] + d - box * np.rint(d / box)
        if len(chains) > 1:
            _gather(np, np.array(kind.shape), chains, box, mol)
        centre = mol.mean(axis=1, keepdims=True)
        mol -= box * np.floor(centre / box)
        first += n * size
    return x


def _joins(kind: Species) -> tuple[list[list[int]], list[tuple[int, int]]]:
    """List the chains of a molecule and its bonds, each from a placed atom to a new one."""
    chains = [list(group) for group in kind.groups()]
    links = []
    placed = {chain[0] for chain in chains}
    while len(placed) < len(kind.sites):
        for i, j, *_ in kind.bonds:
            if (i in placed) != (j in placed):
                a, b = (i, j) if i in placed else (j, i)
                links.append((a, b))
                placed.add(b)
    return chains, links


def _gather(np: Any, shape: Any, chains: list[list[int]], box: Any, mol: Any) -> None:
    """Move whole chains to the image that is nearest to their arrangement in the start.

    The largest chain is laid over its start. The others belong near the places that they
    then have there, also after the molecule has turned.
    """
    largest = max(chains, key=len)
    middle, start = mol[:, largest].mean(1, keepdims=True), shape[largest].mean(0)
    turned = rotation(np, shape[largest] - start, mol[:, largest] - middle)
    for chain in chains:
        if chain is not largest:
            wanted = middle + (shape[chain].mean(0) - start)[None] @ turned
            away = mol[:, chain].mean(1, keepdims=True) - wanted
            mol[:, chain] -= box * np.rint(away / box)


def _histogram(
    np: Any, setup: Setup, pair: tuple[str, str], bins: int = 150
) -> tuple[Any, Any]:
    """Prepare the two atom selections of a radial distribution.

    A name that occurs several times in a molecule, such as protein.CA, selects all.
    """
    chosen = []
    owners = np.repeat(
        np.arange(len(setup.molecules)), [len(k.sites) for k, _ in setup.molecules]
    )
    for item in pair:
        name, _, site = item.partition(".")
        rows, first = [], 0
        for kind, n in setup.contents:
            if kind.name == name:
                places = [i for i, s in enumerate(kind.sites) if s.name == site]
                rows = [first + m * len(kind.sites) + i for m in range(n) for i in places]
            first += n * len(kind.sites)
        if not rows:
            raise ValueError(
                f"rdf: no atom {item!r}. Write molecule.atom, such as water.O."
            )
        chosen.append(np.array(rows))
    if len(set(owners[np.concatenate(chosen)].tolist())) < 2:
        raise ValueError(
            f"rdf: {' and '.join(pair)} are in only one molecule. The distribution counts "
            "pairs of different molecules."
        )
    return chosen, owners


def run(
    setup: Setup,
    engine: str,
    folder: Path,
    *,
    exact: dict[str, float] | None = None,
    rdf: tuple[str, str] | None = None,
    discard: int = 0,
    stop: Event | None = None,
) -> SimulationRun:
    """Translate, verify the starting energy, run every stage and write shared files."""
    np = import_module("numpy")
    if rdf:
        _histogram(np, setup, rdf)  # A wrong name must not wait for the end of the run.
    given = [p for p in folder.iterdir() if p.is_file()]  # read by native lines
    translation = translate(setup, engine)
    write(translation, folder)
    checks = []
    if exact is not None:
        checks = compare(setup, _verify(setup, engine, folder, stop), exact, engine)
        (folder / "verification.json").write_text(
            json.dumps([dict(asdict(c), ok=c.ok) for c in checks], indent=1) + "\n",
            encoding="utf-8",
        )
        _agree(checks, engine, "the starting structure")
        check_masses(setup, engine, folder)
        moved, second = _shaken(setup)
        with tempfile.TemporaryDirectory(prefix="kidepolku-") as home:
            write(translate(moved, engine), Path(home))
            found = _verify(moved, engine, Path(home), stop)
        _agree(compare(moved, found, second, engine), engine, "a shaken structure")
    followed = solute(setup)
    if followed:
        with (folder / "start.pdb").open("x", encoding="ascii", newline="\n") as out:
            out.write(start_pdb(setup))
    effects, doubts = _native_effects(setup, engine, folder, given, stop)
    known = {p.name for p in folder.iterdir()}
    version, tables, trajectories = _execute(setup, engine, folder, stop)
    doubts += _review(setup, tables) + written(setup, engine, folder, known)
    if engine == "GROMACS":
        notes = [x for p in folder.glob("*.grompp.txt") for x in _grompp_warnings(p)]
        doubts += dict.fromkeys(notes)
    _write_series(setup, tables, folder)
    notes, (step, box, x) = _write_frames(
        np, setup, tables, trajectories, folder, rdf, discard
    )
    doubts += notes
    check_distances(np, setup, engine, x)
    end = None
    if exact is not None and not setup.native:
        end = _last_frame(setup, engine, tables[-1], step, box, x)
        (folder / "verification-end.json").write_text(
            json.dumps(dict(asdict(end), ok=end.ok, step=step), indent=1) + "\n",
            encoding="utf-8",
        )
        if not end.ok:
            doubts.append(
                f"the last frame has {end.engine:.7g} kJ/mol on {engine}, but the independent "
                f"energy is {end.reference + end.expected:.7g}. The stages may follow another "
                "model than the study. Do not use these results before you know why"
            )
    used = []
    for stage in setup.stages:
        named = [m for m in methods(stage, engine) if m]
        used.append(f"{stage.name}: {', '.join(named) or 'velocity Verlet'}")
    record(
        folder,
        dict(
            engine=engine,
            version=version,
            commands=[list(c) for c in translation.commands],
            methods=used,
            degrees_of_freedom=setup.degrees,
            fixed_distances=setup.fixed,
            molecules=[
                dict(name=k.name, count=n, atoms=len(k.sites), source=k.source)
                for k, n in setup.contents
            ],
            solute=dict(
                molecule=followed.kind.name,
                copies=followed.copies,
                rmsd=f"{len(followed.atoms)} {followed.label}, equal weights, to the start",
                gyration="all atoms, weighted by mass",
            )
            if followed
            else None,
            verified=bool(checks),
            native_lines=[dict(asdict(e), ok=e.ok) for e in effects],
            warnings=doubts,
        ),
        (),
    )
    return SimulationRun(
        engine,
        version,
        folder,
        setup,
        tuple(tables),
        tuple(checks),
        "; ".join(used),
        tuple(effects),
        tuple(doubts),
        end,
    )


def _agree(checks: list[Check], engine: str, what: str) -> None:
    """Stop before the run if one term differs."""
    if bad := [c for c in checks if not c.ok]:
        c = bad[0]
        raise ValueError(
            f"{engine} gives {c.engine:.6g} kJ/mol for {c.term} of {what}, but the "
            f"independent reference gives {c.reference:.6g}. The translation is wrong or the "
            "engine is broken. Nothing was simulated."
        )


_KEPT: list[tuple[Setup, Setup, dict[str, float]]] = []


def _shaken(setup: Setup) -> tuple[Setup, dict[str, float]]:
    """Return the shaken structure and its energy. The next engine of a study reuses it."""
    for given, moved, second in _KEPT:
        if given is setup:
            return moved, second
    moved = shaken(setup)
    _KEPT[:] = [(setup, moved, energies(moved))]
    return moved, _KEPT[0][2]


def _last_frame(
    setup: Setup, engine: str, table: Table, step: int, box: Any, x: Any
) -> Check:
    """Compare the potential energy of the last frame with the independent one.

    This covers what only the input of the stages can do wrong. The mesh of a run is coarser
    than that of the verification, and its error grows with the number of atoms. In 90 short
    runs of water it reached 6.3e-3 kJ/mol for each atom with LAMMPS, 1.3e-3 with OpenMM and
    7.2e-3 with GROMACS at accuracy 1e-4, and a tenth of that or less at 1e-5. 1.5e-2 is
    allowed. GROMACS sums on few threads and left up to 6.4e-6 of the large numbers behind
    the Coulomb energy.
    """
    end, energy = last_energy(setup, box, x)
    f = setup.interactions
    allowed = 1 + 2e-6 * abs(energy)
    if f.pme:
        allowed += 1.5e-2 * setup.atoms * f.accuracy / 1e-4
    if engine == "GROMACS":
        allowed += 1e-5 * _large(setup) + 2e-5 * abs(energy)
    found = table.columns["potential_kJ_mol"][table.step.index(step)]
    check = Check("potential", found, energy, allowed, _tail_shift(end, engine))
    if abs(found - energy - check.expected) > 10 * allowed:
        raise ValueError(
            f"{engine}: the last frame has {found:.7g} kJ/mol, but the independent energy of "
            f"the same positions is {energy + check.expected:.7g}. The stages followed "
            "another model than the study. Do not use this run."
        )
    return check


def _native_effects(
    setup: Setup, engine: str, folder: Path, given: list[Path], stop: Event | None
) -> tuple[list[Effect], list[str]]:
    """Measure the native lines. A check that fails must not stop a run that may work."""
    if not setup.lines_for(engine):
        return [], []
    try:
        return measure(setup, engine, folder, given, stop), []
    except Stopped:
        raise
    except (ValueError, RuntimeError, OSError) as exc:
        return [], [f"the general check of the native lines was not possible. {exc}"]


def reference(setup: Setup) -> dict[str, float] | None:
    """Return the independent energy, or None where the box is too large for it."""
    return energies(setup) if setup.atoms <= MAX_ATOMS else None


def write(translation: Translation, folder: Path) -> None:
    """Write the native files and the ledger without replacing anything."""
    for name, text in translation.files.items():
        with (folder / name).open("x", encoding="utf-8", newline="\n") as out:
            out.write(text)
    rows = dict(
        engine=translation.engine,
        commands=[" ".join(c) for c in translation.commands],
        ledger=[asdict(e) for e in translation.ledger],
    )
    (folder / "translation.json").write_text(
        json.dumps(rows, indent=1, ensure_ascii=False) + "\n", encoding="utf-8"
    )


def _write_series(setup: Setup, tables: list[Table], folder: Path) -> None:
    with (folder / "series.csv").open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("stage", "step", "time_ps", *COLUMNS, "density_g_cm3"))
        for stage, table in zip(setup.stages, tables, strict=True):
            for i, step in enumerate(table.step):
                values = [table.columns[c][i] for c in COLUMNS]
                time = round(step * setup.timestep, 9)
                writer.writerow(
                    (stage.name, step, time, *values, setup.density(values[-1]))
                )


def _write_frames(
    np: Any,
    setup: Setup,
    tables: list[Table],
    trajectories: list[Any],
    folder: Path,
    pair: tuple[str, str] | None,
    discard: int,
) -> tuple[list[str], tuple[int, Any, Any]]:
    """Write the trajectory, the shape of the solute and the radial distribution.

    Return notes and the last frame with whole molecules.
    """
    symbols = [s.element for s in setup.sites]
    kept, notes = slice(None), []
    followed = solute(setup)
    frames = sum(s.steps // setup.frame_stride + 1 for s in setup.stages)
    size = frames * sum(28 + len(s) for s in symbols)
    if followed and size > LARGEST_TRAJECTORY:
        last_atom = followed.first + followed.copies * len(followed.kind.sites)
        kept = slice(followed.first, last_atom)
        symbols = symbols[kept]
        notes.append(
            f"{frames} structures of {setup.atoms} atoms would take {size / 1e6:.0f} MB as "
            f"text. solute.xyz holds {followed.kind.name} only and there is no "
            "trajectory.xyz. The files of the engine hold every atom. Fewer frames keep all"
        )
    name = "solute.xyz" if notes else "trajectory.xyz"
    joins = [_joins(kind) for kind, _ in setup.contents]
    shape = ["stage,step,time_ps,rmsd_nm,gyration_nm"]
    bins, counts, used = 150, None, 0
    if pair:
        (a, b), owners = _histogram(np, setup, pair)
        counts = np.zeros(bins)
        reach = 0.95 * min(setup.box) / 2
    last = len(tables) - 1
    with (folder / name).open("x", encoding="ascii") as out:
        for number, (stage, saved) in enumerate(
            zip(setup.stages, trajectories, strict=True)
        ):
            for step, box, raw in saved:
                x = _whole(np, setup, box, raw, joins)
                sides, time = 10 * box, f"{step * setup.timestep:.6g}"
                out.write(
                    f'{len(symbols)}\nLattice="{sides[0]:.6f} 0 0 0 {sides[1]:.6f} 0 0 0 '
                    f'{sides[2]:.6f}" Properties=species:S:1:pos:R:3 pbc="T T T" '
                    f"stage={stage.name} step={step} time_ps={time}\n"
                )
                out.writelines(
                    f"{s} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n"
                    for s, p in zip(symbols, 10 * x[kept], strict=True)
                )
                if followed:
                    rmsd, radius = followed.measure(np, x)
                    shape.append(f"{stage.name},{step},{time},{rmsd:.6f},{radius:.6f}")
                if counts is not None and number == last and step >= discard:
                    counts += _pair_counts(np, x, box, a, b, owners, reach, bins)
                    used += 1
    if followed:
        with (folder / "solute.csv").open("x", encoding="ascii", newline="\n") as out:
            out.write("\n".join(shape) + "\n")
    if counts is not None and used:
        edges = np.linspace(0, reach, bins + 1)
        shells = 4 / 3 * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
        g = counts / shells / used
        rows = zip((edges[1:] + edges[:-1]) / 2, g, strict=True)
        (folder / "rdf.csv").write_text(
            "r_nm,g\n" + "".join(f"{r:.6g},{v:.6g}\n" for r, v in rows), encoding="ascii"
        )
    return notes, (step, box, x)


def _pair_counts(
    np: Any, x: Any, box: Any, a: Any, b: Any, owners: Any, reach: float, bins: int
) -> Any:
    """Count pairs of different molecules, divided by those of an ideal gas."""
    found = np.zeros(bins)
    pairs = 0
    for begin in range(0, len(a), 500):
        part = a[begin : begin + 500]
        d = x[part][:, None] - x[b][None]
        d -= box * np.rint(d / box)
        r = np.sqrt((d * d).sum(-1))
        other = owners[part][:, None] != owners[b][None]
        pairs += int(other.sum())
        found += np.histogram(r[other], bins=bins, range=(0, reach))[0]
    return found * float(box.prod()) / pairs
