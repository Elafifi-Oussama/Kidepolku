"""One small vocabulary for the connected engines, in a text file or in Python."""

from __future__ import annotations

import json
import math
import re
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from difflib import get_close_matches
from pathlib import Path

from ._engine import Dynamics
from .engine_choice import BACKENDS, MODELS
from .ensembles import NVE, NVT, Thermostat
from .gromacs import GROMACS
from .lammps.runner import LAMMPS, LAMMPSRun
from .lj import LennardJones
from .molecule import Atom, Molecule
from .openmm_backend import OpenMM
from .quantum import QuantumStudy
from .report import Report
from .simulation import Simulation
from .system import Box, System
from .units import K, MPa, Quantity, Unit, e, fs, g, g_per_cm3, g_per_mol, mol, nm, ps

FLUID = ("LAMMPS", "OpenMM", "GROMACS")
_ELECTRONIC = {
    "energy": "point",
    "optimize": "optimize",
    "frequencies": "frequencies",
    "infrared": "infrared",
}
_COMMON = ("study", "engine", "seed")
_FLUID_KEYS = (
    *_COMMON,
    "substance",
    "atoms",
    "density",
    "ensemble",
    "temperature",
    "coupling",
    "timestep",
    "time",
)
_QUANTUM_KEYS = (*_COMMON, "molecule", "method", "basis", "charge", "solvent")
_FLUID_DEFAULTS = {
    "atoms": "216",
    "ensemble": "NVT",
    "timestep": "2 fs",
    "seed": "42",
}
_UNITS: dict[str, Unit] = {
    "K": K,
    "fs": fs,
    "ps": ps,
    "ns": Unit("ns", ps.dimensions, -9),
    "g/cm3": g_per_cm3,
    "g/cm^3": g_per_cm3,
    "kg/m3": Unit("kg/m^3", g_per_cm3.dimensions, 0),
}
# Every engine is reduced to the same clock before means and errors are compared.
STRIDE = 10
_OBSERVABLES = ("temperature", "pressure", "potential_energy")

TEMPLATES = {
    "fluid": """\
# Liquid argon. Change the engine and keep everything else.
study: fluid
substance: argon
atoms: 216
density: 1.35 g/cm3
ensemble: NVT
temperature: 85 K
timestep: 2 fs
time: 40 ps
seed: 42
engine: LAMMPS
""",
    "energy": """\
# Energy and forces of one molecule. Replace the name with a file such as mine.xyz.
study: energy
molecule: water
method: RHF
basis: 6-31G
engine: PySCF
""",
    "infrared": """\
# Optimize, then calculate harmonic wavenumbers and infrared intensities.
study: infrared
molecule: water
method: RHF
basis: 6-31G
engine: PySCF
""",
}


class StudyError(ValueError):
    """A study that cannot be understood, with the word to change."""


def _pick(value: str, choices: tuple[str, ...], key: str) -> str:
    """Match a word without regard to case, and suggest the closest one."""
    found = {c.casefold(): c for c in choices}
    if value.casefold() in found:
        return found[value.casefold()]
    near = get_close_matches(value.casefold(), found, 1, 0.5)
    hint = f" Did you mean {found[near[0]]}?" if near else ""
    raise StudyError(f"{key}: {value!r} is unknown.{hint} Choose {', '.join(choices)}.")


def _quantity(text: str, unit: Unit, key: str) -> Quantity:
    match = re.fullmatch(r"([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?)\s*([A-Za-z]\S*)", text)
    if not match:
        raise StudyError(f"{key}: write a number and its unit, for example 1 {unit}.")
    if match[2] not in _UNITS:
        raise StudyError(f"{key}: unknown unit {match[2]!r}. Use {unit}.")
    try:
        value = float(match[1]) * _UNITS[match[2]]
        value.to(unit)
    except ValueError as exc:
        raise StudyError(f"{key}: {exc}") from exc
    if value.value <= 0:
        raise StudyError(f"{key}: use a positive value.")
    return value


def _whole(text: str, key: str) -> int:
    if not re.fullmatch(r"[-+]?[0-9]+", text):
        raise StudyError(f"{key}: use a whole number.")
    return int(text)


@dataclass(frozen=True)
class StudyResult:
    """Named values from one engine, with its original files kept in directory."""

    engine: str
    directory: Path
    values: tuple[tuple[str, Quantity, Quantity | None], ...]
    notes: tuple[str, ...] = ()

    def __getitem__(self, name: str) -> Quantity:
        """Return one value by its printed name."""
        for label, value, _ in self.values:
            if label == name:
                return value
        raise KeyError(name)

    def __str__(self) -> str:
        """Show value ± uncertainty, or say that none could be resolved."""
        lines = [f"{self.engine} · {self.directory}"]
        for name, value, error in self.values:
            tail = f" ± {error.to(value.unit).value:.2g}" if error is not None else ""
            lines.append(f"  {name:<18} {value.value:.8g}{tail} {value.unit}")
        return "\n".join([*lines, *(f"  note: {n}" for n in self.notes)])


class Study:
    """The same words as a .study file. Values are text, so units are always visible.

    Study(study="fluid", substance="argon", density="1.35 g/cm3",
          temperature="85 K", time="40 ps", engine="LAMMPS")
    """

    def __init__(self, *, geometry: Molecule | None = None, **words: object) -> None:
        given = {k: str(v).strip() for k, v in words.items()}
        if "study" not in given:
            raise StudyError(
                f"study: missing. Choose {', '.join(('fluid', *_ELECTRONIC))}."
            )
        self.kind = _pick(given["study"], ("fluid", *_ELECTRONIC), "study")
        allowed = _FLUID_KEYS if self.kind == "fluid" else _QUANTUM_KEYS
        for key in given:
            if key not in allowed:
                near = get_close_matches(key, allowed, 1)
                hint = f" Did you mean {near[0]}?" if near else ""
                raise StudyError(
                    f"{key}: not used by a {self.kind} study.{hint} Use {', '.join(allowed)}."
                )
            if not given[key]:
                raise StudyError(f"{key}: missing value.")
        self.geometry = geometry
        self.words: dict[str, str] = given | {"study": self.kind}
        if self.kind == "fluid":
            self._fluid_words()
        else:
            self._quantum_words()

    def _fluid_words(self) -> None:
        if self.geometry is not None:
            raise StudyError("geometry: a fluid takes a substance, never a molecule.")
        w = self.words = _FLUID_DEFAULTS | self.words
        for key in ("substance", "density", "temperature", "time"):
            if key not in w:
                raise StudyError(f"{key}: missing from this fluid study.")
        w["substance"] = _pick(w["substance"], ("argon",), "substance")
        w["ensemble"] = _pick(w["ensemble"], ("NVT", "NVE"), "ensemble")
        w["engine"] = _pick(w.get("engine", "all"), (*FLUID, "all"), "engine")
        if w["ensemble"] == "NVE" and "coupling" in w:
            raise StudyError("coupling: NVE has no thermostat. Remove it or choose NVT.")
        if w["ensemble"] == "NVT":
            w.setdefault("coupling", "100 fs")
        self.simulation()

    def _quantum_words(self) -> None:
        w = self.words
        if "seed" in w:
            raise StudyError("seed: a fixed molecular geometry takes no seed.")
        if self.geometry is None and "molecule" not in w:
            raise StudyError("molecule: missing. Give a name, a file or a geometry block.")
        if self.geometry is not None and "molecule" in w:
            raise StudyError("molecule: give a name or a geometry block, never both.")
        w["engine"] = _pick(w.get("engine", "all"), (*BACKENDS, "all"), "engine")
        methods = tuple(dict.fromkeys(m for x in MODELS.values() for m in x))
        if "method" not in w:
            raise StudyError(f"method: missing. Choose {', '.join(methods)}.")
        w["method"] = _pick(w["method"], methods, "method")
        w.setdefault("charge", "0")
        _whole(w["charge"], "charge")

    @classmethod
    def read(cls, path: str | Path, **changes: object) -> Study:
        """Read a small text file. Changes replace single words, such as engine."""
        path = Path(path)
        return cls.parse(path.read_text(encoding="utf-8-sig"), path.parent, **changes)

    @classmethod
    def parse(cls, text: str, folder: Path | None = None, **changes: object) -> Study:
        """Read 'word: value' lines, comments and one optional geometry block in nm."""
        words: dict[str, object] = {}
        atoms: list[Atom] | None = None
        for number, raw in enumerate(text.splitlines(), 1):
            line = raw.partition("#")[0].rstrip()
            if not line:
                continue
            if atoms is not None and line[0].isspace():
                try:
                    symbol, *xyz = line.split()
                    x, y, z = (float(v) * nm for v in xyz)
                    atoms.append(Atom(symbol, (x, y, z)))
                except ValueError as exc:
                    raise StudyError(
                        f"Line {number}: write an element and x y z in nm."
                    ) from exc
                continue
            key, colon, value = line.partition(":")
            key, value = key.strip().casefold(), value.strip()
            if not colon:
                raise StudyError(f"Line {number}: write 'word: value'.")
            if key in words or (key == "geometry" and atoms is not None):
                raise StudyError(f"Line {number}: {key} appears twice.")
            if key == "geometry":
                if value != "nm":
                    raise StudyError(
                        f"Line {number}: write 'geometry: nm', then the atoms."
                    )
                atoms = []
                continue
            words[key] = value
        if atoms == []:
            raise StudyError("geometry: list one atom per indented line.")
        for word, change in changes.items():
            # An empty change removes a word, for example basis when the method has its own.
            if str(change).strip():
                words[word] = change
            else:
                words.pop(word, None)
        name = words.get("molecule")
        if folder and isinstance(name, str) and Path(name).suffix:
            words["molecule"] = str(folder / name)
        return cls(geometry=Molecule(atoms) if atoms else None, **words)

    def text(self) -> str:
        """Write every resolved word, so defaults are visible and can be shared."""
        lines = [f"{k}: {v}" for k, v in self.words.items()]
        if self.geometry is not None:
            lines.append("geometry: nm")
            for a in self.geometry.atoms:
                xyz = " ".join(f"{v:.17g}" for v in a.coordinates_nm())
                lines.append(f"  {a.symbol} {xyz}")
        return "\n".join(lines) + "\n"

    def save(self, path: str | Path) -> Path:
        """Save a .study file without replacing an existing one."""
        path = Path(path)
        with path.open("x", encoding="utf-8", newline="\n") as out:
            out.write(self.text())
        return path

    def simulation(self) -> Simulation:
        """Expose the checked classical setup behind a fluid study."""
        w = self.words
        count = _whole(w["atoms"], "atoms")
        side = round(count ** (1 / 3)) if count > 0 else 0
        if side < 2 or side**3 != count:
            near = max(2, side)
            raise StudyError(
                f"atoms: use a cube such as {near**3} or {(near + 1) ** 3} for the starting grid."
            )
        density = _quantity(w["density"], g_per_cm3, "density").to(g_per_cm3)
        temperature = _quantity(w["temperature"], K, "temperature")
        timestep = _quantity(w["timestep"], fs, "timestep")
        _quantity(w["time"], ps, "time")
        mass = 39.948 * g_per_mol
        # Avogadro's exact constant gives the cell volume from mass and density.
        volume = count * mass.to(g / mol).value / 6.02214076e23 / density.value * 1e21
        box = Box.cubic(volume ** (1 / 3) * nm)
        atom = Atom("Ar", mass=mass, charge=0 * e)
        ensemble: NVE | NVT
        if w["ensemble"] == "NVE":
            ensemble = NVE(initial_temperature=temperature, shared_velocities=True)
        else:
            coupling = _quantity(w["coupling"], fs, "coupling")
            ensemble = NVT(temperature, Thermostat(coupling))
        return Simulation(
            system=System.from_atoms([atom] * count, box).on_grid((side, side, side)),
            ensemble=ensemble,
            timestep=timestep,
            seed=_whole(w["seed"], "seed"),
            potential=LennardJones.for_substance("argon"),
        )

    def quantum(self) -> QuantumStudy:
        """Expose the electronic request behind a molecular study."""
        w = self.words
        molecule = self.geometry
        if molecule is None:
            name = w["molecule"]
            if Path(name).suffix:
                molecule = Molecule.from_file(name)
            else:
                from ._geometries import TEMPLATES as named
                from ._geometries import template

                molecule = template(_pick(name, tuple(named), "molecule"))
        if "basis" in w and w["method"] not in ("RHF", "PBE0", "PBE"):
            raise StudyError(
                f"basis: {w['method']} has its own basis. Remove the line or use --set basis="
            )
        study = molecule.quantum(
            method=w["method"],
            basis=w.get("basis"),
            charge=_whole(w["charge"], "charge"),
            multiplicity=1,
        )
        return study.in_solvent(w["solvent"]) if "solvent" in w else study

    def _engines(self) -> tuple[str, ...]:
        if self.words["engine"] != "all":
            return (self.words["engine"],)
        if self.kind == "fluid":
            from ._discovery import engines

            found = {x.name for x in engines() if x.detected}
            names = tuple(n for n in FLUID if n in found)
        else:
            rows = self.quantum().engines_for(_ELECTRONIC[self.kind])
            names = tuple(r.engine for r in rows if r.available and not r.experimental)
        if not names:
            raise StudyError(
                "engine: no installed engine can run this study. Run kidepolku doctor."
            )
        return names

    def check(self) -> Report:
        """Review the setup without running an engine."""
        if self.kind != "fluid":
            report = Report()
            study = self.quantum()
            for name in self._engines():
                study.translate(backend=BACKENDS[name]())
                report.passed(
                    "engine", f"{name} accepts {study.method} {study.basis or ''}".strip()
                )
            return report
        simulation = self.simulation()
        report = simulation.check()
        steps = simulation.steps_for(_quantity(self.words["time"], ps, "time"))
        if steps % STRIDE:
            report.error(
                "time.stride",
                f"{steps} steps is not a multiple of {STRIDE}.",
                f"Choose a time in whole multiples of {STRIDE} timesteps.",
            )
        for name in self._engines():
            backend = LAMMPS() if name == "LAMMPS" else None
            if backend:
                known = {f.code for f in report.findings}
                extra = simulation.check(backend).findings
                report.findings.extend(f for f in extra if f.code not in known)
        return report

    def run(self, *, output: str | Path | None = None) -> tuple[StudyResult, ...]:
        """Run on the chosen engine, or on each installed one for engine: all."""
        report = self.check()
        if not report.ok:
            raise StudyError(f"Fix the study before running.\n{report}")
        names = self._engines()
        root = Path(output) if output is not None else Path(f"{self.kind}-runs")
        root.mkdir(parents=True, exist_ok=True)
        number = 1
        while (root / f"{number:03d}").exists():
            number += 1
        root = root / f"{number:03d}"
        root.mkdir()
        self.save(root / "request.study")
        results = tuple(self._one(name, root / name) for name in names)
        data = [
            dict(
                engine=r.engine,
                files=r.directory.name,
                notes=r.notes,
                values=[
                    dict(
                        name=n,
                        value=v.value,
                        unit=str(v.unit),
                        uncertainty=u.to(v.unit).value if u is not None else None,
                    )
                    for n, v, u in r.values
                ],
            )
            for r in results
        ]
        (root / "results.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        return results

    def _one(self, name: str, directory: Path) -> StudyResult:
        if self.kind == "fluid":
            return self._fluid(name, directory)
        study = self.quantum()
        backend = BACKENDS[name](directory=directory)
        if self.kind == "energy":
            point = study.run(backend=backend)
            label = point.energy_kind.replace("_", " ")
            force = max(math.hypot(*(x.value for x in f)) for f in point.forces)
            unit = point.forces[0][0].unit
            return StudyResult(
                name,
                directory,
                ((label, point.energy, None), ("largest force", force * unit, None)),
            )
        optimized = study.optimize(backend=backend)
        values: list[tuple[str, Quantity, Quantity | None]] = [
            ("total energy", optimized.energy, None),
            ("energy change", optimized.energy_change, None),
        ]
        notes: tuple[str, ...] = ()
        if self.kind != "optimize":
            modes = optimized.frequencies()
            notes = tuple(modes.warnings)
            values += [(f"mode {i}", w, None) for i, w in enumerate(modes.wavenumbers, 1)]
            if self.kind == "infrared":
                spectrum = modes.infrared_spectrum()
                values += [
                    (f"intensity {i}", x, None)
                    for i, x in enumerate(spectrum.intensities, 1)
                ]
        return StudyResult(name, directory, tuple(values), notes)

    def _fluid(self, name: str, directory: Path) -> StudyResult:
        """Translate one NVE or NVT request to each engine's verified integrator."""
        simulation = self.simulation()
        steps = simulation.steps_for(_quantity(self.words["time"], ps, "time"))
        nvt = isinstance(simulation.ensemble, NVT)
        run: Dynamics | LAMMPSRun
        with warnings.catch_warnings():
            # Block errors use engine-specific strides. One common estimate follows below.
            warnings.simplefilter("ignore", RuntimeWarning)
            if name == "LAMMPS":
                run = simulation.run(
                    steps, LAMMPS(directory=directory, thermo_every=STRIDE)
                )
            elif name == "OpenMM":
                run = simulation.run(
                    steps,
                    OpenMM.langevin_middle(every=STRIDE, directory=directory)
                    if nvt
                    else OpenMM(directory=directory),
                )
            elif nvt:
                run = GROMACS(directory=directory).run_v_rescale(
                    simulation, steps, group="System"
                )
            else:
                run = simulation.run(steps, GROMACS(directory=directory))
        thermostat = {
            "LAMMPS": "Nose-Hoover",
            "OpenMM": "Langevin middle",
            "GROMACS": "v-rescale",
        }[name]
        notes = [f"thermostat {thermostat}" if nvt else "NVE, no thermostat"]
        if nvt and name == "OpenMM":
            notes.append("pressure combines half-step velocities with full-step positions")
        rows = [r for r in run.thermo if r.step % STRIDE == 0]
        kept = [r for r in rows if r.step >= steps // 5]
        values: list[tuple[str, Quantity, Quantity | None]] = []
        from .diagnostics import diagnose

        flagged: list[str] = []
        for key in _OBSERVABLES:
            series = [getattr(r, key) for r in kept]
            if key == "pressure":
                series = [x.to(MPa) for x in series]
            error = None
            mean = math.fsum(x.value for x in series) / len(series) * series[0].unit
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    review = diagnose(series, interval=STRIDE * simulation.timestep)
                error = review.uncertainty
            except ValueError:
                pass
            if error is None:
                flagged.append(key.replace("_", " "))
            values.append((key.replace("_", " "), mean, error))
        notes.append(f"first 20% discarded, {len(kept)} samples kept")
        if flagged:
            notes.append(f"no reliable uncertainty for {', '.join(flagged)}. Run longer")
        return StudyResult(name, directory, tuple(values), tuple(notes))


def job_script(
    study: str, *, account: str, partition: str, time: str, setup: tuple[str, ...] = ()
) -> str:
    """Write a one-core Slurm job that runs a study. Submission stays with the user."""
    for label, value, pattern in (
        ("account", account, r"[A-Za-z0-9_-]+"),
        ("partition", partition, r"[A-Za-z0-9_-]+"),
        ("time", time, r"[0-9]{2}:[0-5][0-9]:[0-5][0-9]"),
        ("study file", study, r"[A-Za-z0-9_][A-Za-z0-9_.-]*"),
    ):
        if not re.fullmatch(pattern, value):
            raise StudyError(f"{label}: {value!r} cannot be used in a job script.")
    if any("\n" in line for line in setup):
        raise StudyError("setup: give one command per --setup.")
    return "\n".join(
        [
            "#!/bin/bash",
            "#SBATCH --job-name=kidepolku",
            f"#SBATCH --account={account}",
            f"#SBATCH --partition={partition}",
            f"#SBATCH --time={time}",
            "#SBATCH --nodes=1",
            "#SBATCH --ntasks=1",
            "#SBATCH --cpus-per-task=1",
            "#SBATCH --mem-per-cpu=2000M",
            "#SBATCH --output=kidepolku-%j.out",
            "",
            "set -euo pipefail",
            "export OMP_NUM_THREADS=1",
            *setup,
            f"srun kidepolku run {study}",
            "",
        ]
    )


def from_quantum(study: QuantumStudy, task: str, engine: str) -> Study:
    """Carry a reviewed Studio calculation to Linux with its exact coordinates."""
    if any(a.mass is not None for a in study.molecule.atoms):
        raise StudyError("geometry: study files cannot hold explicit isotope masses.")
    words: Mapping[str, object] = {
        "study": {v: k for k, v in _ELECTRONIC.items()}[task],
        "method": study.method,
        **({"basis": study.basis} if study.basis else {}),
        "charge": study.charge,
        **({"solvent": study.solvent} if study.solvent else {}),
        "engine": engine,
    }
    return Study(geometry=study.molecule, **words)
