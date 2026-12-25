"""One small vocabulary for the connected engines, in a text file or in Python."""

from __future__ import annotations

import json
import math
import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from difflib import get_close_matches
from itertools import product
from pathlib import Path
from threading import Event
from typing import TYPE_CHECKING

from . import _fluid
from .diagnostics import diagnose
from .engine_choice import BACKENDS, MODELS
from .ensembles import NPT, NVE, NVT, Barostat, Thermostat
from .fluids import SUBSTANCES, FluidModel
from .fluids import models as fluid_models
from .gromacs import GROMACS
from .molecule import Atom, Molecule
from .openmm_backend import OpenMM
from .quantum import QuantumStudy
from .report import Report
from .simulation import Simulation
from .system import Box, System
from .units import (
    K,
    MPa,
    Quantity,
    Unit,
    bar,
    e,
    fs,
    g_per_cm3,
    g_per_mol,
    kJ_per_mol,
    mol_per_liter,
    nm,
    ps,
)

if TYPE_CHECKING:
    from .protein_water import ProteinWaterPlan
    from .solution import Solution

FLUID = ("LAMMPS", "OpenMM", "GROMACS")
_ELECTRONIC = {
    "energy": "point",
    "optimize": "optimize",
    "frequencies": "frequencies",
    "infrared": "infrared",
}
KINDS = ("fluid", *_ELECTRONIC, "solution", "protein")
_COMMON = ("study", "engine", "seed")
_QUANTUM_KEYS = (*_COMMON, "molecule", "method", "basis", "charge", "solvent")
_KEYS: dict[str, tuple[str, ...]] = {
    "fluid": (
        *_COMMON,
        "substance",
        "model",
        "atoms",
        "density",
        "ensemble",
        "temperature",
        "pressure",
        "coupling",
        "timestep",
        "time",
        "equilibrate",
        "cores",
    ),
    **dict.fromkeys(_ELECTRONIC, _QUANTUM_KEYS),
    "solution": (
        *_COMMON,
        "compound",
        "concentration",
        "salt",
        "charges",
        "temperature",
        "pressure",
        "time",
    ),
    "protein": (
        *_COMMON,
        "structure",
        "altloc",
        "rebuild",
        "ph",
        "salt",
        "padding",
        "temperature",
        "pressure",
        "warmup",
        "time",
        "reviewed",
    ),
}
_DEFAULTS: dict[str, dict[str, str]] = {
    "fluid": {"atoms": "216", "ensemble": "NVT", "timestep": "2 fs", "seed": "42"},
    "solution": {
        "concentration": "0.1 mol/L",
        "salt": "0",
        "charges": "Gasteiger",
        "temperature": "300 K",
        "time": "5 ps",
        "seed": "42",
    },
    "protein": {
        "rebuild": "no",
        "ph": "7",
        "salt": "0.15 mol/L",
        "padding": "1 nm",
        "temperature": "300 K",
        "pressure": "1 bar",
        "warmup": "0.2 ps",
        "time": "0.5 ps",
        "seed": "42",
        "reviewed": "no",
    },
}
_UNITS: dict[str, Unit] = {
    "K": K,
    "fs": fs,
    "ps": ps,
    "ns": Unit("ns", ps.dimensions, -9),
    "nm": nm,
    "bar": bar,
    "MPa": MPa,
    "mol/L": mol_per_liter,
    "g/cm3": g_per_cm3,
    "g/cm^3": g_per_cm3,
    "kg/m3": Unit("kg/m^3", g_per_cm3.dimensions, 0),
}
# Every engine is reduced to the same clock before means and errors are compared.
STRIDE = 10
FRAMES = 100
_OBSERVABLES = ("temperature", "pressure", "potential energy per mole")
_PLANCK, _BOLTZMANN, _AVOGADRO = 6.62607015e-34, 1.380649e-23, 6.02214076e23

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
time: 100 ps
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
    "solution": """\
# One small molecule in explicit water. Find the number with: kidepolku search caffeine
study: solution
compound: 2519
concentration: 0.1 mol/L
temperature: 300 K
time: 5 ps
engine: OpenMM
""",
    "protein": """\
# A short start of one protein chain in water. Read the review first with --check,
# then set reviewed to yes.
study: protein
structure: protein.pdb
temperature: 300 K
pressure: 1 bar
warmup: 0.2 ps
time: 0.5 ps
engine: OpenMM
reviewed: no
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


def _quantity(text: str, unit: Unit, key: str, *, zero: bool = False) -> Quantity:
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
    if value.value < 0 or (value.value == 0 and not zero):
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
    values: tuple[_Value, ...]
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
            text = f"{value.value:.8g}"
            if error is not None and (size := error.to(value.unit).value) > 0:
                # Show two digits of the error and round the value to the same place.
                places = max(0, 1 - math.floor(math.log10(size)))
                text = f"{value.value:.{places}f} ± {size:.{places}f}"
            lines.append(f"  {name:<26} {text} {value.unit}")
        return "\n".join([*lines, *(f"  note: {n}" for n in self.notes)])


class Study:
    """The same words as a .study file. Values are text, so units are always visible.

    Study(study="fluid", substance="argon", density="1.35 g/cm3",
          temperature="85 K", time="100 ps", engine="LAMMPS")
    """

    def __init__(self, *, geometry: Molecule | None = None, **words: object) -> None:
        given = {k: str(v).strip() for k, v in words.items()}
        if "study" not in given:
            raise StudyError(f"study: missing. Choose {', '.join(KINDS)}.")
        self.kind = _pick(given["study"], KINDS, "study")
        allowed = _KEYS[self.kind]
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
        if geometry is not None and self.kind not in _ELECTRONIC:
            raise StudyError(f"geometry: not used by a {self.kind} study.")
        self.words: dict[str, str] = (
            _DEFAULTS.get(self.kind, {}) | given | {"study": self.kind}
        )
        {
            "fluid": self._fluid_words,
            "solution": self._solution_words,
            "protein": self._protein_words,
        }.get(self.kind, self._quantum_words)()

    def _need(self, *keys: str) -> None:
        for key in keys:
            if key not in self.words:
                raise StudyError(f"{key}: missing from this {self.kind} study.")

    def _fluid_words(self) -> None:
        w = self.words
        self._need("substance", "density", "temperature", "time")
        w["substance"] = _pick(w["substance"], SUBSTANCES, "substance")
        choices = tuple(m.model for m in fluid_models(w["substance"]))
        w["model"] = _pick(w.get("model", choices[0]), choices, "model")
        w["ensemble"] = _pick(w["ensemble"], ("NVE", "NVT", "NPT"), "ensemble")
        w["engine"] = _pick(w.get("engine", "all"), (*FLUID, "all"), "engine")
        if w["ensemble"] == "NVE" and "coupling" in w:
            raise StudyError("coupling: NVE has no thermostat. Remove it or choose NVT.")
        if w["ensemble"] != "NVE":
            w.setdefault("coupling", "100 fs")
        if w["ensemble"] == "NPT":
            self._need("pressure")
        elif "pressure" in w:
            raise StudyError(
                "pressure: only NPT controls pressure. Remove it or choose NPT."
            )
        w.setdefault("cores", "1")
        self.request()

    def _solution_words(self) -> None:
        w = self.words
        self._need("compound")
        if not re.fullmatch(r"[1-9][0-9]{0,9}", w["compound"]):
            raise StudyError(
                "compound: use the PubChem number, so the identity is never guessed. "
                f"Find it with: kidepolku search {w['compound'][:40]}"
            )
        w["charges"] = _pick(w["charges"], ("Gasteiger", "AM1-BCC"), "charges")
        w["engine"] = _pick(w.get("engine", "all"), ("OpenMM", "GROMACS", "all"), "engine")
        _quantity(w["concentration"], mol_per_liter, "concentration")
        _quantity(w["temperature"], K, "temperature")
        if "pressure" in w:
            _quantity(w["pressure"], bar, "pressure")
        if _quantity(w["time"], ps, "time").to(fs).value % 50:
            raise StudyError("time: use whole multiples of 50 fs.")
        if not 0 <= _whole(w["salt"], "salt") <= 5:
            raise StudyError("salt: use 0 to 5 added NaCl pairs.")
        _whole(w["seed"], "seed")

    def _protein_words(self) -> None:
        w = self.words
        self._need("structure")
        w["engine"] = _pick(w.get("engine", "OpenMM"), ("OpenMM",), "engine")
        for key in ("rebuild", "reviewed"):
            w[key] = _pick(w[key], ("yes", "no"), key)
        for key, unit in (
            ("salt", mol_per_liter),
            ("padding", nm),
            ("temperature", K),
            ("pressure", bar),
            ("warmup", ps),
            ("time", ps),
        ):
            _quantity(w[key], unit, key, zero=key == "salt")
        if not re.fullmatch(r"[0-9]+(\.[0-9]+)?", w["ph"]):
            raise StudyError("ph: use a number such as 7.")
        _whole(w["seed"], "seed")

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
        for key in ("molecule", "structure"):
            name = words.get(key)
            if isinstance(name, str) and re.match(r"[\\/]{2}", name):
                # Windows would send the reader's login to the server named in the path.
                raise StudyError(
                    f"{key}: copy the file here first. Network paths are not read."
                )
            if folder and isinstance(name, str) and Path(name).suffix:
                words[key] = str(folder / name)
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

    def _model(self) -> FluidModel:
        (model,) = (
            m
            for m in fluid_models(self.words["substance"])
            if m.model == self.words["model"]
        )
        return model

    def request(self) -> _fluid.Fluid:
        """Convert a fluid study to the numbers every engine receives."""
        w = self.words
        count = _whole(w["atoms"], "atoms")
        if not 2 <= count <= _fluid.MAX_ATOMS:
            raise StudyError(f"atoms: use 2 to {_fluid.MAX_ATOMS}.")
        model = self._model()
        density = _quantity(w["density"], g_per_cm3, "density").to(g_per_cm3).value
        # Avogadro's exact constant gives the cell volume in nm^3.
        side = (count * model.mass / _AVOGADRO / density * 1e21) ** (1 / 3)
        dt = _quantity(w["timestep"], fs, "timestep").to(ps).value
        steps = _steps(w["time"], dt, "time")
        if steps % STRIDE:
            raise StudyError(f"time: use a whole multiple of {STRIDE} timesteps.")
        potential = model.potential()
        pressure = None
        if w["ensemble"] == "NPT":
            pressure = _quantity(w["pressure"], MPa, "pressure").to(MPa).value
        self._discard(steps, dt)
        try:
            return _fluid.Fluid(
                symbol=model.symbol,
                mass=model.mass,
                epsilon=potential.epsilon.to(kJ_per_mol).value,
                sigma=potential.sigma.to(nm).value,
                cutoff=potential.cutoff.to(nm).value,
                positions=_grid(count, side),
                side=side,
                ensemble=w["ensemble"],  # type: ignore[arg-type]
                temperature=_quantity(w["temperature"], K, "temperature").to(K).value,
                pressure=pressure,
                timestep=dt,
                steps=steps,
                seed=_whole(w["seed"], "seed"),
                stride=STRIDE,
                frame_stride=max(1, steps // STRIDE // FRAMES) * STRIDE,
                thermostat_time=_quantity(w["coupling"], fs, "coupling").to(ps).value
                if "coupling" in w
                else 0.1,
                cores=_whole(w["cores"], "cores"),
            )
        except ValueError as exc:
            raise StudyError(str(exc)) from exc

    def _discard(self, steps: int, dt: float) -> int:
        """Return the first step that enters the averages, a fifth of the run by default."""
        if "equilibrate" not in self.words:
            return steps // 5
        first = _steps(self.words["equilibrate"], dt, "equilibrate")
        if first >= steps:
            raise StudyError("equilibrate: must be shorter than time.")
        return first

    def simulation(self) -> Simulation:
        """Expose a fluid study as the typed setup used elsewhere in Kidepolku."""
        fluid = self.request()
        model = self._model()
        t = fluid.temperature * K
        bath = Thermostat(fluid.thermostat_time * ps)
        ensemble: NVE | NVT | NPT = NVT(t, bath)
        if fluid.ensemble == "NVE":
            ensemble = NVE(initial_temperature=t, shared_velocities=True)
        elif fluid.pressure is not None:
            ensemble = NPT(
                t, fluid.pressure * MPa, bath, Barostat(fluid.barostat_time * ps)
            )
        atoms = [
            Atom(model.symbol, (x * nm, y * nm, z * nm), 0 * e, model.mass * g_per_mol)
            for x, y, z in fluid.positions
        ]
        return Simulation(
            system=System.from_atoms(atoms, Box.cubic(fluid.side * nm)),
            ensemble=ensemble,
            timestep=_quantity(self.words["timestep"], fs, "timestep"),
            seed=fluid.seed,
            potential=model.potential(),
        )

    def solution(self) -> Solution:
        """Expose the reviewed solute and water model. Uses the local PubChem cache first."""
        from .bio import Ligand

        w = self.words
        cid = int(w["compound"])
        return Ligand.from_pubchem(cid).dissolve(
            confirm_cid=cid,
            solvent="water",
            concentration=_quantity(w["concentration"], mol_per_liter, "concentration"),
            density=1 * g_per_cm3,
            charges=w["charges"],
            seed=_whole(w["seed"], "seed"),
            nacl_pairs=_whole(w["salt"], "salt"),
        )

    def protein(self) -> ProteinWaterPlan:
        """Prepare the chain and pack the water box without running dynamics."""
        from .preparation import ProteinPreparation

        w = self.words
        seed = _whole(w["seed"], "seed")
        plan = ProteinPreparation.open(w["structure"], altloc=w.get("altloc"))
        rebuild = w["rebuild"] == "yes"
        if plan.missing_atoms and not rebuild:
            raise StudyError(
                f"rebuild: {len(plan.missing_atoms)} heavy atoms are missing, starting with "
                f"{plan.missing_atoms[0]}. Set rebuild: yes to model them."
            )
        chain = plan.prepare(
            pH=float(w["ph"]), seed=seed, reviewed=True, rebuild_missing=rebuild
        )
        dt = 0.002
        return chain.in_water(
            seed=seed,
            nvt_steps=_steps(w["warmup"], dt, "warmup"),
            npt_steps=_steps(w["time"], dt, "time"),
            temperature=_quantity(w["temperature"], K, "temperature"),
            pressure=_quantity(w["pressure"], bar, "pressure"),
            timestep=2 * fs,
            padding=_quantity(w["padding"], nm, "padding"),
            salt=_quantity(w["salt"], mol_per_liter, "salt", zero=True),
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

    def engines(self) -> tuple[str, ...]:
        """Name the engines this study will use, expanding all to the installed ones."""
        if self.words["engine"] != "all":
            return (self.words["engine"],)
        if self.kind in _ELECTRONIC:
            rows = self.quantum().engines_for(_ELECTRONIC[self.kind])
            names = tuple(r.engine for r in rows if r.available and not r.experimental)
        else:
            from ._discovery import engines

            found = {x.name for x in engines() if x.detected}
            choices = FLUID if self.kind == "fluid" else ("OpenMM", "GROMACS")
            names = tuple(n for n in choices if n in found)
        if not names:
            raise StudyError(
                "engine: no installed engine can run this study. Run kidepolku doctor."
            )
        return names

    def check(self) -> Report:
        """Review the setup without running an engine."""
        report = Report()
        if self.kind == "fluid":
            fluid = self.request()
            report = self.simulation().check()
            wave = _PLANCK / math.sqrt(
                2 * math.pi * fluid.mass / 1000 / _AVOGADRO * _BOLTZMANN * fluid.temperature
            )
            spacing = fluid.side / len(fluid.positions) ** (1 / 3)
            if wave * 1e9 > 0.15 * spacing:
                report.warn(
                    "fluid.quantum",
                    f"The thermal wavelength is {wave * 1e9 / spacing:.0%} of the atomic "
                    "spacing.",
                    "Expect quantum effects that classical dynamics leaves out.",
                )
            if fluid.pressure is not None and 2.2 * fluid.cutoff > fluid.side:
                report.error(
                    "fluid.box",
                    "The box is too close to twice the cutoff for a changing volume.",
                    "Use more atoms.",
                )
            report.passed(
                "model",
                f"{self.words['substance']} {self._model().model}. {self._model().source}",
            )
        elif self.kind == "solution":
            info = self.solution().parameters
            report.passed(
                "solution",
                f"PubChem {self.words['compound']}, {info['solute_atoms']} atoms, "
                f"{info['side_nm']:.4g} nm box, {info['charge_override']} charges.",
            )
        elif self.kind == "protein":
            for key, value in self.protein().review.items():
                if isinstance(value, (str, int, float)) and "sha256" not in key:
                    report.passed(f"protein.{key}", str(value))
            if self.words["reviewed"] != "yes":
                report.error(
                    "protein.review",
                    "The prepared system has not been approved.",
                    "Read the lines above, then set reviewed: yes.",
                )
        else:
            study = self.quantum()
            for name in self.engines():
                study.translate(backend=BACKENDS[name]())
                model = f"{study.method} {study.basis or ''}".strip()
                report.passed("engine", f"{name} accepts {model}.")
        return report

    def run(
        self, *, output: str | Path | None = None, stop: Event | None = None
    ) -> StudyRun:
        """Run on the chosen engine, or on each installed one for engine: all.

        With several engines, one failure is recorded and the others still finish.
        Setting stop from another thread ends a fluid study early.
        """
        report = self.check()
        if not report.ok:
            raise StudyError(f"Fix the study before running.\n{report}")
        names = self.engines()
        parent = Path(output) if output is not None else Path(f"{self.kind}-runs")
        root = _numbered(parent)
        self.save(root / "request.study")
        actions: dict[str, Callable[[str, Path], StudyResult]] = {
            "fluid": lambda name, folder: self._fluid(name, folder, stop),
            "solution": self._solution,
            "protein": self._protein,
        }
        action = actions.get(self.kind, self._electronic)
        results, failures = [], []
        for name in names:
            try:
                results.append(action(name, root / name))
            except _fluid.Stopped:
                raise
            except Exception as exc:
                # Engines raise their own classes. None may lose the finished results.
                if len(names) == 1:
                    if isinstance(exc, (ValueError, RuntimeError, OSError)):
                        raise
                    raise RuntimeError(f"{name} stopped. {exc}") from exc
                failures.append((name, f"{type(exc).__name__}: {exc}"))
        run = StudyRun(root, tuple(results), tuple(failures))
        (root / "results.json").write_text(
            json.dumps(run.record(), indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        return run

    def _electronic(self, name: str, directory: Path) -> StudyResult:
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
        values: list[_Value] = [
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

    def _fluid(self, name: str, directory: Path, stop: Event | None = None) -> StudyResult:
        """Run one engine and reduce its samples with the estimator shared by all."""
        fluid = self.request()
        directory.mkdir()
        run = _fluid.ENGINES[name](fluid, directory, stop)
        s, n = run.series, len(fluid.positions)
        first = self._discard(fluid.steps, fluid.timestep)
        start = -(-first // STRIDE)
        columns: list[tuple[str, Sequence[float], Unit]] = [
            ("temperature", s.temperature, K),
            ("pressure", s.pressure, MPa),
            (_OBSERVABLES[2], [u / n for u in s.potential], kJ_per_mol),
        ]
        if fluid.ensemble == "NPT":
            columns.append(("density", [fluid.density(v) for v in s.volume], g_per_cm3))
        values, unresolved = [], []
        for label, column, unit in columns:
            kept = [x * unit for x in column[start:]]
            mean, error = _mean(kept, STRIDE * fluid.timestep * ps)
            values.append((label, mean, error))
            if error is None:
                unresolved.append(label)
        notes = [
            f"{run.integrator}. {run.version}",
            f"first {first * fluid.timestep:g} ps discarded, {len(kept)} samples kept",
        ]
        try:
            pairs = _fluid.radial(directory / "trajectory.xyz", first)
        except ImportError:
            notes.append("g(r) needs numpy")
        else:
            (directory / "rdf.csv").write_text(
                "r_nm,g\n" + "".join(f"{r:.6g},{g:.6g}\n" for r, g in pairs),
                encoding="ascii",
            )
        if unresolved:
            notes.append(f"no reliable error for {', '.join(unresolved)}. Run longer")
        return StudyResult(name, directory, tuple(values), tuple(notes))

    def _solution(self, name: str, directory: Path) -> StudyResult:
        w = self.words
        run = self.solution().simulate(
            temperature=_quantity(w["temperature"], K, "temperature"),
            duration=_quantity(w["time"], ps, "time"),
            pressure=_quantity(w["pressure"], bar, "pressure") if "pressure" in w else None,
            sample_every=50 * fs,
            backend=(OpenMM if name == "OpenMM" else GROMACS)(directory=directory),
        )
        start = len(run.times) // 5
        columns = [
            ("temperature", run.temperature),
            ("potential energy", run.potential_energy),
        ]
        if run.pressure:
            columns += [("pressure", run.pressure), ("density", run.densities)]
        values = [(k, *_mean(list(v[start:]), 50 * fs)) for k, v in columns]
        return StudyResult(
            name,
            directory,
            tuple(values),
            (
                f"{run.water_count} waters, {run.atom_count} atoms",
                "the first fifth is discarded. A short run cannot show equilibrium",
            ),
        )

    def _protein(self, name: str, directory: Path) -> StudyResult:
        run = self.protein().run(backend=OpenMM(directory=directory), reviewed=True)
        values = tuple(
            (r.name.lower(), r.value, r.uncertainty)
            for r in (run.temperature, run.pressure, run.density)
        )
        return StudyResult(
            name,
            directory,
            values,
            ("short start only, no claim of equilibrium or stability",),
        )


_Value = tuple[str, Quantity, Quantity | None]


@dataclass(frozen=True)
class StudyRun(Sequence[StudyResult]):
    """Results by engine, with failures kept beside them and a simple comparison."""

    directory: Path
    results: tuple[StudyResult, ...]
    failures: tuple[tuple[str, str], ...] = ()

    def __len__(self) -> int:
        """Count the engines that finished."""
        return len(self.results)

    def __getitem__(self, index: int) -> StudyResult:  # type: ignore[override]
        """Return one engine's result in the order it ran."""
        return self.results[index]

    def comparison(self) -> tuple[tuple[str, str, str, float], ...]:
        """Return observable, engine pair and difference in combined standard errors."""
        rows = []
        for i, a in enumerate(self.results):
            for b in self.results[i + 1 :]:
                other = {name: (value, error) for name, value, error in b.values}
                for name, value, error in a.values:
                    if error is None or name not in other or other[name][1] is None:
                        continue
                    second, second_error = other[name]
                    assert second_error is not None
                    unit = value.unit
                    spread = math.hypot(error.to(unit).value, second_error.to(unit).value)
                    delta = value.value - second.to(unit).value
                    rows.append((name, a.engine, b.engine, delta / spread))
        return tuple(rows)

    def record(self) -> dict[str, object]:
        """Describe every number for results.json."""
        return dict(
            results=[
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
                for r in self.results
            ],
            failures=[dict(engine=e, message=m) for e, m in self.failures],
            comparison=[
                dict(name=n, engines=[a, b], combined_errors=z)
                for n, a, b, z in self.comparison()
            ],
        )

    def __str__(self) -> str:
        """Print each engine, any failure and the largest disagreement."""
        lines = [str(r) for r in self.results]
        lines += [f"{name} · FAILED\n  {message}" for name, message in self.failures]
        if rows := self.comparison():
            name, a, b, z = max(rows, key=lambda r: abs(r[3]))
            lines.append(
                f"Largest difference between engines: {name}, {a} and {b}, "
                f"{abs(z):.1f} combined standard errors."
            )
            if abs(z) > 4:
                lines.append("This is more than chance allows. Do not pool these results.")
        return "\n".join(lines)


def _steps(text: str, dt: float, key: str) -> int:
    """Convert a time to whole steps of dt in ps."""
    exact = _quantity(text, ps, key).to(ps).value / dt
    steps = round(exact)
    if steps < 1 or not math.isclose(exact, steps, rel_tol=1e-9):
        raise StudyError(f"{key}: use a whole number of timesteps.")
    return steps


def _grid(count: int, side: float) -> tuple[tuple[float, float, float], ...]:
    """Fill a simple cubic grid evenly. It is unstable, so a liquid melts quickly."""
    cells = math.ceil(round(count ** (1 / 3), 9))
    total = cells**3
    # Spread vacancies through the grid when the count is not a cube.
    chosen = {i * total // count for i in range(count)}
    a = side / cells
    return tuple(
        ((x + 0.5) * a, (y + 0.5) * a, (z + 0.5) * a)
        for i, (x, y, z) in enumerate(product(range(cells), repeat=3))
        if i in chosen
    )


def _mean(
    values: Sequence[Quantity], interval: Quantity
) -> tuple[Quantity, Quantity | None]:
    """Average a series. Withhold the error on drift or too few independent samples."""
    import warnings

    mean = math.fsum(x.value for x in values) / len(values) * values[0].unit
    try:
        with warnings.catch_warnings():
            # The reason for a withheld error reaches the reader through the result.
            warnings.simplefilter("ignore", RuntimeWarning)
            return mean, diagnose(values, interval=interval).uncertainty
    except ValueError:
        return mean, None


def _numbered(parent: Path) -> Path:
    """Create the next free folder, even if two jobs start together."""
    parent.mkdir(parents=True, exist_ok=True)
    number = 1
    while True:
        try:
            (parent / f"{number:03d}").mkdir()
            return parent / f"{number:03d}"
        except FileExistsError:
            number += 1


def job_script(
    study: str,
    *,
    account: str,
    partition: str,
    time: str,
    setup: tuple[str, ...] = (),
    cores: int = 1,
) -> str:
    """Write a one-node Slurm job that runs a study. Submission stays with the user."""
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
            f"#SBATCH --cpus-per-task={cores}",
            "#SBATCH --mem-per-cpu=2000M",
            "#SBATCH --output=kidepolku-%j.out",
            "",
            "set -euo pipefail",
            *setup,
            f"srun --cpus-per-task={cores} kidepolku run {study}",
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
