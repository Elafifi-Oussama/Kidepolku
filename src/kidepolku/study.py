"""One small vocabulary for the connected engines, in a text file or in Python."""

from __future__ import annotations

import json
import math
import re
import shutil
import tempfile
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from difflib import get_close_matches
from itertools import product
from pathlib import Path
from threading import Event
from typing import TYPE_CHECKING, Any

from . import _electrons, _fluid, _md, _tools, neon
from ._blocks import Block, blocks, local_file, number_lines
from ._blocks import StudyError as StudyError
from ._blocks import pick as _pick
from ._blocks import quantity as _quantity
from ._blocks import whole as _whole
from ._blocks import whole_steps as _steps
from ._build import SETUP_DEFAULTS, SETUP_WORDS, WATER_DENSITY, build, fills, waters
from ._effect import Effect, measure
from ._md import reference
from ._native import files as native_files
from ._setup import Setup, Species
from ._translate import Entry, Translation, limits, translate
from .diagnostics import _MIN_EFFECTIVE, _MIN_SAMPLES, diagnose
from .engine_choice import BACKENDS, MODELS
from .ensembles import NPT, NVE, NVT, Barostat, Thermostat
from .feynman_hibbs import FeynmanHibbsLennardJones
from .fluids import SUBSTANCES, FluidModel
from .fluids import models as fluid_models
from .gromacs import GROMACS
from .lammps import fh_table
from .lj import LennardJones
from .molecule import Atom, Molecule
from .neon import NeonHellmann2021
from .openmm_backend import OpenMM
from .quantum import BOHR_NM, HARTREE_KJ_MOL, QuantumStudy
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
    inverse_cm,
    kJ_per_mol,
    km_per_mol,
    m2_per_s,
    mol_per_liter,
    nm,
    one,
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
SAME_ENERGY = 0.05  # kJ/mol, above the grid noise between engines for one state
KINDS = ("simulation", "fluid", *_ELECTRONIC, "solution", "protein")
_COMMON = ("study", "engine", "seed")
_QUANTUM_KEYS = (
    *_COMMON,
    "molecule",
    "smiles",
    "method",
    "basis",
    "charge",
    "multiplicity",
    "functions",
    "grid",
    "cores",
    "solvent",
)
_KEYS: dict[str, tuple[str, ...]] = {
    "simulation": (*_COMMON, *SETUP_WORDS),
    "fluid": (
        *_COMMON,
        "substance",
        "model",
        "sigma",
        "epsilon",
        "mass",
        "cutoff",
        "quantum",
        "atoms",
        "density",
        "ensemble",
        "temperature",
        "pressure",
        "coupling",
        "timestep",
        "melt",
        "time",
        "equilibrate",
        "measure",
        "integral",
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
    "simulation": SETUP_DEFAULTS,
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
# Every engine is reduced to the same clock before means and errors are compared.
_REPEATED = ("molecule", "stage", "native", "tool")
STRIDE = 10
GREEN_KUBO = "green-kubo"
FRAMES = 100
MOVIE = 500  # frames that follow the atoms for a diffusion coefficient
NEON, OWN, FH2 = "neon", "own", "Feynman-Hibbs 2"
_OWN = ("sigma", "epsilon", "mass", "cutoff")
_OBSERVABLES = ("temperature", "pressure", "potential energy per mole")
_PLANCK, _BOLTZMANN, _AVOGADRO = 6.62607015e-34, 1.380649e-23, 6.02214076e23

TEMPLATES = {
    "simulation": """\
# Your own molecules on LAMMPS, OpenMM or GROMACS. Every number has its unit.
study: simulation

molecule water: 300
  model: SPC/E

molecule methanol: 10
  smiles: CO
  forcefield: openff-2.2.1
  charges: Gasteiger

density: 0.95 g/cm3
cutoff: 0.8 nm
temperature: 300 K

stage warm: 5 ps
  ensemble: NVT
stage run: 20 ps
  ensemble: NPT
  pressure: 1 bar

rdf: water.O water.O
engine: all
""",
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


def words() -> dict[str, dict[str, Any]]:
    """Return every word with an example and its meaning in English and Arabic."""
    file = Path(__file__).with_name("data") / "words.json"
    found: dict[str, dict[str, Any]] = json.loads(file.read_text(encoding="utf-8"))
    return found


@dataclass(frozen=True)
class StudyResult:
    """Named values from one engine, with its original files kept in directory."""

    engine: str
    directory: Path
    values: tuple[_Value, ...]
    notes: tuple[str, ...] = ()
    tools: tuple[_tools.ToolRun, ...] = ()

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
            unit = "" if value.unit == one else f" {value.unit}"
            lines.append(f"  {name:<26} {text}{unit}")
        return "\n".join([*lines, *(f"  note: {n}" for n in self.notes)])


class Study:
    """The same words as a .study file. Values are text, so units are always visible.

    Study(study="fluid", substance="argon", density="1.35 g/cm3",
          temperature="85 K", time="100 ps", engine="LAMMPS")
    """

    def __init__(
        self,
        *,
        geometry: Molecule | None = None,
        blocks: tuple[Block, ...] = (),
        folder: Path | None = None,
        **words: object,
    ) -> None:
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
        self.blocks = blocks
        self.folder = folder
        self._setup: Setup | None = None
        self._electrons: _electrons.Electrons | None = None
        self._shape: Molecule | None = geometry
        self.tools: tuple[_tools.Request, ...] = ()
        self.title = ""
        if blocks and self.kind != "simulation":
            raise StudyError(
                f"Line {blocks[0].line}: a {self.kind} study has no {blocks[0].word} block. "
                "Write study: simulation."
            )
        if geometry is not None and self.kind not in _ELECTRONIC:
            raise StudyError(f"geometry: not used by a {self.kind} study.")
        self.words: dict[str, str] = (
            _DEFAULTS.get(self.kind, {}) | given | {"study": self.kind}
        )
        {
            "simulation": self._simulation_words,
            "fluid": self._fluid_words,
            "solution": self._solution_words,
            "protein": self._protein_words,
        }.get(self.kind, self._quantum_words)()

    def _need(self, *keys: str) -> None:
        for key in keys:
            if key not in self.words:
                raise StudyError(f"{key}: missing from this {self.kind} study.")

    def _simulation_words(self) -> None:
        w = self.words
        w["engine"] = _pick(w.get("engine", "all"), (*FLUID, "all"), "engine")
        # Molecules on a grid touch in places. Given coordinates are not changed.
        w.setdefault("minimize", "0" if "coordinates" in w else "1000")
        if "rdf" in w and len(w["rdf"].split()) != 2:
            raise StudyError("rdf: write two atoms, for example 'rdf: water.O water.O'.")
        self.setup()
        self.tools = tuple(_tools.read(b) for b in self.blocks if b.word == "tool")

    def setup(self) -> Setup:
        """Return the engine-neutral model of a simulation study."""
        if self.kind != "simulation":
            raise StudyError(f"setup: not used by a {self.kind} study.")
        if self._setup is None:
            self._setup = build(self.words, self.blocks, self.folder)
        return self._setup

    def _fluid_words(self) -> None:
        w = self.words
        self._need("substance", "density", "temperature", "time")
        w["substance"] = _pick(w["substance"], (*SUBSTANCES, NEON, OWN), "substance")
        if w["substance"] == OWN:
            self._need("sigma", "epsilon", "mass")
            choices: tuple[str, ...] = ("Lennard-Jones",)
        else:
            if given := [x for x in _OWN if x in w]:
                raise StudyError(
                    f"{given[0]}: {w['substance']} has published numbers. To use your own "
                    f"write 'substance: {OWN}'."
                )
            choices = tuple(m.model for m in fluid_models(w["substance"]))
            choices = choices or ("Hellmann-2021",)
        w["model"] = _pick(w.get("model", choices[0]), choices, "model")
        if "quantum" in w:
            w["quantum"] = _pick(w["quantum"], (FH2, "none"), "quantum")
        if w["substance"] == NEON and w.setdefault("quantum", FH2) != FH2:
            raise StudyError(
                f"quantum: this neon table contains {FH2}. It has no other form."
            )
        if "measure" in w:
            w["measure"] = _pick(w["measure"], ("diffusion", GREEN_KUBO), "measure")
            if w["ensemble"] == "NPT":
                raise StudyError("measure: diffusion needs a fixed box. Choose NVT or NVE.")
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
        if w["engine"] in ("OpenMM", "GROMACS") and self._quantum:
            raise StudyError(
                f"quantum: {FH2} is a tabulated potential here and runs on LAMMPS only."
            )
        if w.get("measure") == GREEN_KUBO and w["engine"] in ("OpenMM", "GROMACS"):
            raise StudyError(
                f"measure: {GREEN_KUBO} needs velocities, LAMMPS only for now."
            )
        if "integral" in w and w.get("measure") != GREEN_KUBO:
            raise StudyError(f"integral: belongs to 'measure: {GREEN_KUBO}'.")
        if "melt" in w:
            if w["ensemble"] == "NVE":
                raise StudyError(
                    "melt: NVE has no thermostat to cool down with. Choose NVT."
                )
            self._need("equilibrate")
            if w["engine"] in ("OpenMM", "GROMACS"):
                raise StudyError("melt: this step runs on LAMMPS only.")
        self.request()

    @property
    def _quantum(self) -> bool:
        """Whether a fluid study corrects its potential for quantum effects."""
        return self.kind == "fluid" and self.words.get("quantum", "none") != "none"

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
        sources = [self.geometry is not None, "molecule" in w, "smiles" in w]
        if not any(sources):
            raise StudyError(
                "molecule: missing. Give a name, a file, a smiles line or a geometry block."
            )
        if sum(sources) > 1:
            raise StudyError("molecule: give the geometry once, not in two ways.")
        w["engine"] = _pick(w.get("engine", "all"), (*BACKENDS, "all"), "engine")
        fixed = (m for x in MODELS.values() for m in x)
        methods = tuple(dict.fromkeys((*fixed, *_electrons.METHODS)))
        if "method" not in w:
            raise StudyError(f"method: missing. Choose {', '.join(methods)}.")
        w["method"] = _pick(w["method"], methods, "method")
        if "smiles" in w:
            molecule, charge = _electrons.from_smiles(w["smiles"])
            if _whole(w.setdefault("charge", str(charge)), "charge") != charge:
                raise StudyError(f"charge: the smiles line says {charge}.")
            self._shape = molecule
        else:
            w.setdefault("charge", "0")
        _whole(w["charge"], "charge")
        self.electrons()

    def _molecule(self) -> Molecule:
        """Return the nuclei from the block, the smiles line, the file or the name."""
        if self._shape is None:
            name = self.words["molecule"]
            if Path(name).suffix:
                self._shape = Molecule.from_file(name)
            else:
                from ._geometries import TEMPLATES as named
                from ._geometries import template

                self._shape = template(_pick(name, tuple(named), "molecule"))
        return self._shape

    def electrons(self) -> _electrons.Electrons | None:
        """Return the general request, or None when an older fixed profile covers it."""
        if self.kind not in _ELECTRONIC:
            return None
        if self._electrons is None:
            symbols: tuple[str, ...] = ()
            wide = _electrons.needed(self.words, ())
            if not wide:
                try:
                    symbols = tuple(a.symbol for a in self._molecule().atoms)
                except (OSError, ValueError):
                    return None  # The file is reported by name when it is used.
                wide = _electrons.needed(self.words, symbols)
            if wide:
                self._electrons = _electrons.build(
                    self.words, self._molecule(), self.folder
                )
        return self._electrons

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
        parts: list[Block] = []
        for block in blocks(number_lines(text)):
            repeated = block.word in _REPEATED and bool(block.label)
            key = block.word if repeated else block.title.casefold()
            if not repeated and (key in words or (key == "geometry" and atoms is not None)):
                raise StudyError(f"Line {block.line}: {key} appears twice.")
            if key == "geometry":
                atoms = _geometry(block)
            elif repeated:
                parts.append(block)
            elif block.word in ("native", "tool"):
                raise StudyError(
                    f"Line {block.line}: write 'native LAMMPS:' or 'tool msd:' with a name."
                )
            elif block.body:
                raise StudyError(f"Line {block.body[0][0]}: {key} takes no indented lines.")
            else:
                words[key] = block.value
        for word, change in changes.items():
            # An empty change removes a word, for example basis when the method has its own.
            if str(change).strip():
                words[word] = change
            else:
                words.pop(word, None)
        for key in ("molecule", "structure"):
            name = words.get(key)
            if isinstance(name, str):
                path = local_file(name, folder, key)
                if folder and path.suffix:
                    words[key] = str(path)
        study = cls(
            geometry=Molecule(atoms) if atoms else None,
            blocks=tuple(parts),
            folder=folder,
            **words,
        )
        # A comment in the first line names the study. Lists of results show it. The comment
        # of a template says nothing about the study that was made from it.
        first = text.lstrip("\ufeff").splitlines()[:1]
        known = {template.splitlines()[0] for template in TEMPLATES.values()}
        if first and first[0].startswith("# ") and first[0].rstrip() not in known:
            study.title = " ".join(first[0][2:].split())
        return study

    def text(self) -> str:
        """Write every resolved word, so defaults are visible and can be shared."""
        lines = [f"{k}: {v}" for k, v in self.words.items()]
        lines += [f"\n{block.text()}" for block in self.blocks]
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
        w = self.words
        if w["substance"] == NEON:
            mass = NeonHellmann2021.mass.to(g_per_mol).value
            cut = NeonHellmann2021.cutoff.to(nm).value
            source = NeonHellmann2021(30.26 * K).source
            return FluidModel(NEON, w["model"], "Ne", mass, 0.0, 0.0, source, cut)
        if w["substance"] == OWN:
            depth = _quantity(w["epsilon"], kJ_per_mol, "epsilon").to(kJ_per_mol).value
            return FluidModel(
                OWN,
                w["model"],
                "X",
                _quantity(w["mass"], g_per_mol, "mass").to(g_per_mol).value,
                _quantity(w["sigma"], nm, "sigma").to(nm).value,
                depth / (_BOLTZMANN * _AVOGADRO / 1000),
                "The numbers written in this study.",
                _quantity(w["cutoff"], nm, "cutoff").to(nm).value
                if "cutoff" in w
                else None,
            )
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
        neon = w["substance"] == NEON
        zero = 0 * kJ_per_mol, 0 * nm, (model.cutoff or 0) * nm
        lj = None if neon else model.potential()
        epsilon, sigma, cutoff = (lj.epsilon, lj.sigma, lj.cutoff) if lj else zero
        kelvin = _quantity(w["temperature"], K, "temperature").to(K).value
        try:
            table = self._table(model, kelvin * K) if self._quantum else None
        except ValueError as exc:
            raise StudyError(f"quantum: {exc}") from exc
        frames = FRAMES
        if "measure" in w:
            # Between two frames even a free atom of six times the thermal speed must stay
            # well below half a side. Only then is the nearest image its true path.
            speed = math.sqrt(_BOLTZMANN * _AVOGADRO / 1000 * kelvin / model.mass)
            frames = max(MOVIE, math.ceil(steps * dt * speed / (0.45 / 6 * side)))
        if "integral" in w:
            # Ten frames up to the end of the integral show how it grows.
            end = _quantity(w["integral"], ps, "integral").to(ps).value
            frames = max(frames, math.ceil(10 * steps * dt / end))
            if end > (steps - self._discard(steps, dt)) * dt / 10:
                raise StudyError("integral: use at most a tenth of the measured time.")
            if frames > steps // STRIDE:
                raise StudyError(
                    "integral: is too short to be seen. Use at least 100 steps."
                )
        pressure = None
        if w["ensemble"] == "NPT":
            pressure = _quantity(w["pressure"], MPa, "pressure").to(MPa).value
        first = self._discard(steps, dt)
        melt = None
        if "melt" in w:
            hot = _quantity(w["melt"], K, "melt").to(K).value
            if hot <= kelvin:
                raise StudyError("melt: use a temperature above the one of the study.")
            melt = hot, first
        try:
            return _fluid.Fluid(
                symbol=model.symbol,
                mass=model.mass,
                epsilon=epsilon.to(kJ_per_mol).value,
                sigma=sigma.to(nm).value,
                cutoff=cutoff.to(nm).value,
                positions=_grid(count, side),
                side=side,
                ensemble=w["ensemble"],  # type: ignore[arg-type]
                temperature=kelvin,
                pressure=pressure,
                timestep=dt,
                steps=steps,
                seed=_whole(w["seed"], "seed"),
                stride=STRIDE,
                frame_stride=max(1, steps // STRIDE // frames) * STRIDE,
                thermostat_time=_quantity(w["coupling"], fs, "coupling").to(ps).value
                if "coupling" in w
                else 0.1,
                cores=_whole(w["cores"], "cores"),
                table=table,
                melt=melt,
                speeds=w.get("measure") == GREEN_KUBO,
            )
        except ValueError as exc:
            raise StudyError(str(exc)) from exc

    @staticmethod
    def _table(model: FluidModel, temperature: Quantity) -> _fluid.Table:
        """Write the second-order Feynman-Hibbs pair potential for LAMMPS."""
        if model.substance == NEON:
            pair = NeonHellmann2021(temperature)
            return _fluid.Table(
                neon.FILENAME,
                neon.SECTION,
                neon.POINTS,
                pair.table,
                "ab initio neon pair of Hellmann 2021 with the second-order Feynman-Hibbs "
                "correction, switched off from 13.5 to 15 angstrom, no tail correction",
            )
        lj = model.potential()
        half = model.mass / 2 * g_per_mol
        fh = FeynmanHibbsLennardJones(lj.epsilon, lj.sigma, lj.cutoff, temperature, half)
        return _fluid.Table(
            fh_table.FILENAME,
            "FH2",
            fh_table.POINTS,
            fh_table.render(fh),
            "12-6 Lennard-Jones with the second-order Feynman-Hibbs correction, truncated "
            "and energy-shifted, no tail correction",
        )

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
        potential: LennardJones | FeynmanHibbsLennardJones | NeonHellmann2021
        if model.substance == NEON:
            potential = NeonHellmann2021(t)
        else:
            lj = potential = model.potential()
            if fluid.table:
                half = model.mass / 2 * g_per_mol
                potential = FeynmanHibbsLennardJones(
                    lj.epsilon, lj.sigma, lj.cutoff, t, half
                )
        return Simulation(
            system=System.from_atoms(atoms, Box.cubic(fluid.side * nm)),
            ensemble=ensemble,
            timestep=_quantity(self.words["timestep"], fs, "timestep"),
            seed=fluid.seed,
            potential=potential,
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
        """Expose the request behind a molecular study with a fixed profile."""
        if self.kind not in _ELECTRONIC:
            raise StudyError(f"quantum: not used by a {self.kind} study.")
        if self.electrons() is not None:
            raise StudyError("quantum: this method and basis use electrons() instead.")
        w = self.words
        molecule = self._molecule()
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
        if self.electrons() is not None:
            from ._discovery import engines

            found = {x.name for x in engines() if x.detected}
            names = tuple(
                n for n in _electrons.ENGINES if n in found and n not in self.left_out()
            )
        elif self.kind in _ELECTRONIC:
            rows = self.quantum().engines_for(_ELECTRONIC[self.kind])
            names = tuple(r.engine for r in rows if r.available and not r.experimental)
        else:
            from ._discovery import engines

            found = {x.name for x in engines() if x.detected}
            wide = self.kind in ("fluid", "simulation")
            choices = FLUID if wide else ("OpenMM", "GROMACS")
            names = tuple(n for n in choices if n in found and n not in self.left_out())
        if not names:
            raise StudyError(
                "engine: no installed engine can run this study. Run kidepolku doctor."
            )
        return names

    def left_out(self) -> dict[str, str]:
        """Name the engines that engine: all skips, each with the word it cannot express."""
        if self.words["engine"] != "all":
            return {}
        if self.kind == "simulation":
            found = {name: limits(self.setup(), name) for name in FLUID}
        elif request := self.electrons():
            found = {
                name: _electrons.limits(request, name, self.kind)
                for name in _electrons.ENGINES
            }
        elif self._quantum:
            why = f"quantum: {FH2} is a tabulated potential here, written for LAMMPS."
            found = {name: [why] for name in ("OpenMM", "GROMACS")}
        elif "melt" in self.words or self.words.get("measure") == GREEN_KUBO:
            word = "melt" if "melt" in self.words else "measure"
            why = f"{word}: {self.words[word]} is written for LAMMPS."
            found = {name: [why] for name in ("OpenMM", "GROMACS")}
        else:
            return {}
        return {name: " ".join(problems) for name, problems in found.items() if problems}

    def check(self) -> Report:
        """Review the setup without running an engine."""
        report = Report()
        if self.kind == "simulation":
            _check_simulation(self, report)
        elif self.kind == "fluid":
            fluid = self.request()
            report = self.simulation().check()
            wave = _PLANCK / math.sqrt(
                2 * math.pi * fluid.mass / 1000 / _AVOGADRO * _BOLTZMANN * fluid.temperature
            )
            spacing = fluid.side / len(fluid.positions) ** (1 / 3)
            if wave * 1e9 > 0.15 * spacing and fluid.table:
                report.passed(
                    "fluid.quantum",
                    f"The thermal wavelength is {wave * 1e9 / spacing:.0%} of the atomic "
                    f"spacing. The study corrects the potential with {FH2}.",
                )
            elif wave * 1e9 > 0.15 * spacing:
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
            report.passed("interaction", fluid.model[0].upper() + fluid.model[1:] + ".")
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
        elif request := self.electrons():
            _check_electrons(self, request, report)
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
        with (root / "request.study").open("x", encoding="utf-8", newline="\n") as out:
            out.write((f"# {self.title}\n" if self.title else "") + self.text())
        for name in self._inputs():
            shutil.copyfile((self.folder or Path()) / name, root / name)
        exact = reference(self.setup()) if self.kind == "simulation" else None
        actions: dict[str, Callable[[str, Path], StudyResult]] = {
            "simulation": lambda name, folder: self._simulate(name, folder, exact, stop),
            "fluid": lambda name, folder: self._fluid(name, folder, stop),
            "solution": self._solution,
            "protein": self._protein,
        }
        if request := self.electrons():
            actions[self.kind] = lambda name, folder: self._general(
                request, name, folder, stop
            )
        action = actions.get(self.kind, self._electronic)
        results: list[StudyResult] = []
        failures: list[tuple[str, str]] = []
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
        skipped = tuple(self.left_out().items())
        run = StudyRun(root, tuple(results), tuple(failures), skipped)
        (root / "results.json").write_text(
            json.dumps(run.record(), indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        return run

    def _inputs(self) -> list[str]:
        """List the files beside the study, so the saved request can be run again."""
        words = [self.words.get(k, "") for k in ("coordinates", "basis", "molecule")]
        for block in self.blocks:
            if block.word == "molecule":
                words += [b.value for b in block.children() if b.word == "file"]
        folder = self.folder or Path()
        plain = [w for w in dict.fromkeys(words) if w and Path(w).name == w]
        found = [w for w in plain if Path(w).suffix and (folder / w).is_file()]
        return list(dict.fromkeys(found + self._native_files()))

    def _native_files(self) -> list[str]:
        """List the files that native lines read, such as the parameters of a potential."""
        if self.kind != "simulation":
            return []
        folder = self.folder or Path()
        names = [w for n in self.setup().native for w in native_files(n)]
        found = [w for w in dict.fromkeys(names) if (folder / w).is_file()]
        plumed = any("plumed" in x for n in self.setup().native for x in n.lines)
        for name in found:
            text = (folder / name).read_text(encoding="utf-8", errors="replace")
            if plumed and re.search(r"(?m)^\s*(\S+:\s*)?LOAD\b", text):
                raise StudyError(f"native: {name} loads its own program code. Remove LOAD.")
        return found

    def effects(self, *, stop: Event | None = None) -> dict[str, tuple[Effect, ...]]:
        """Calculate the starting structure with and without the native lines.

        This takes a few seconds and simulates nothing. Every run does the same first.
        """
        if self.kind != "simulation" or not self.setup().native:
            return {}
        setup = self.setup()
        files = [(self.folder or Path()) / name for name in self._native_files()]
        found = {}
        for name in self.engines():
            if setup.lines_for(name):
                with tempfile.TemporaryDirectory(prefix="kidepolku-") as home:
                    found[name] = tuple(measure(setup, name, Path(home), files, stop))
        return found

    def translate(self, engine: str | None = None) -> Translation:
        """Return native input files, commands and a ledger without running anything."""
        name = engine or self.words["engine"]
        if name == "all":
            raise StudyError("engine: name one engine to translate for.")
        name = _pick(
            name, FLUID if self.kind in ("simulation", "fluid") else (*BACKENDS,), "engine"
        )
        if request := self.electrons():
            if problems := _electrons.limits(request, name, self.kind):
                raise StudyError(" ".join(problems))
            return _electrons.translate(request, name)
        if self.kind == "simulation":
            try:
                return translate(self.setup(), name)
            except StudyError:
                raise
            except ValueError as exc:
                raise StudyError(str(exc)) from exc
        if self.kind == "fluid":
            return _translate_fluid(self, name)
        if self.kind in _ELECTRONIC:
            return _translate_quantum(self, name)
        raise StudyError(
            f"translate: a {self.kind} study is prepared step by step. Its native files are "
            "kept in the run folder."
        )

    def _simulate(
        self,
        name: str,
        directory: Path,
        exact: dict[str, float] | None,
        stop: Event | None,
    ) -> StudyResult:
        """Verify, run and reduce one engine with the estimator shared by all."""
        setup = self.setup()
        directory.mkdir()
        for item in self._native_files():
            shutil.copyfile((self.folder or Path()) / item, directory / item)
        last = setup.stages[-1]
        first = last.steps // 5
        if "equilibrate" in self.words:
            first = _steps(self.words["equilibrate"], setup.timestep, "equilibrate")
            if first >= last.steps:
                raise StudyError("equilibrate: must be shorter than the last stage.")
        pair = self.words.get("rdf", "").split()
        run = _md.run(
            setup,
            name,
            directory,
            exact=exact,
            rdf=(pair[0], pair[1]) if pair else None,
            discard=first,
            stop=stop,
        )
        start = -(-first // setup.stride)
        c = run.tables[-1].columns
        count = sum(n for _, n in setup.contents)
        columns: list[tuple[str, list[float], Unit]] = [
            ("temperature", c["temperature_K"], K),
            ("pressure", c["pressure_MPa"], MPa),
            (_OBSERVABLES[2], [u / count for u in c["potential_kJ_mol"]], kJ_per_mol),
        ]
        if last.ensemble == "NPT":
            density = [setup.density(v) for v in c["volume_nm3"]]
            columns.append(("density", density, g_per_cm3))
        interval = setup.stride * setup.timestep * ps
        values, unresolved, unsettled = [], {}, ""
        for title, column, unit in columns:
            kept = [x * unit for x in column[start:]]
            mean, error = _mean(kept, interval)
            if last.ensemble == "NPT" and title == "pressure" and error is not None:
                away = abs(mean.value - (last.pressure or 0.0))
                if away > 4 * error.value:
                    # The barostat sets this mean. A small error far from it is misleading.
                    unsettled = f"{mean.value:.3g} MPa instead of {last.pressure:.3g} MPa"
                    error = None
            if unsettled and title == "density":
                error = None
            values.append((title, mean, error))
            if error is None and not unsettled:
                unresolved[title] = kept
        notes = [f"{run.methods}. {run.version}"]
        if unsettled:
            notes.append(
                f"WARNING: the box has not settled. Its mean pressure is {unsettled}, so "
                "pressure and density carry no error. Run longer"
            )
        if shape := _solute_end(directory):
            notes.append(shape)
        if run.checks:
            # The engine counts pairs of the tail in its own way. That part is known.
            def gap(x: _md.Check) -> float:
                return abs(x.engine - x.reference - x.expected)

            worst = max(run.checks, key=gap)
            notes.append(
                "starting energy verified term by term, largest difference "
                f"{gap(worst):.2g} kJ/mol ({worst.term})"
                + (
                    f". Last frame: {gap(run.end):.2g} kJ/mol from the independent energy, "
                    f"{run.end.tolerance:.2g} allowed"
                    if run.end
                    else ""
                )
            )
        else:
            notes.append("NOT verified, the box is too large for the reference energy")
        notes.append(
            f"stage {last.name}: first {first * setup.timestep:g} ps discarded, "
            f"{len(kept)} samples kept"
        )
        if unresolved:
            advice = _advice(list(unresolved.values()), interval, 1 - first / last.steps)
            notes.append(f"no reliable error for {', '.join(unresolved)}. {advice}")
        if extra := [line for n in setup.lines_for(name) for line in n.lines]:
            notes.append(
                f"{len(extra)} native lines went to {name} unchanged. They were NOT compared "
                "with an independent result"
            )
            notes += [str(effect) for effect in run.effects]
        notes += [f"WARNING: {text}" for text in run.warnings]
        done: list[_tools.ToolRun] = []
        for request in self.tools:
            # A tool that fails must not lose the finished simulation.
            try:
                made = _tools.analyze(request, setup, name, directory, stop)
            except (ValueError, RuntimeError, OSError) as exc:
                if isinstance(exc, _fluid.Stopped):
                    raise
                notes.append(f"tool {request.name} FAILED. {exc}")
                continue
            done.append(made)
            told = "; ".join(made.lines[-3:]) or ", ".join(made.files)
            notes.append(f"tool {request.name}, by GROMACS, not checked: {told}")
        return StudyResult(name, directory, tuple(values), tuple(notes), tuple(done))

    def _general(
        self,
        request: _electrons.Electrons,
        name: str,
        directory: Path,
        stop: Event | None,
    ) -> StudyResult:
        """Run one task of the general electronic structure route."""
        values: list[_Value] = []

        def add(title: str, value: float, unit: Unit) -> None:
            values.append((title, value * unit, None))

        def summary(point: _electrons.Point) -> None:
            add("total energy", point.energy * HARTREE_KJ_MOL, kJ_per_mol)
            force = max(math.hypot(*row) for row in point.gradient)
            add("largest force", force * HARTREE_KJ_MOL / BOHR_NM, kJ_per_mol / nm)
            if point.dipole:
                add("dipole", math.hypot(*point.dipole) * BOHR_NM, e * nm)
            if not request.paired:
                add("S squared", point.spin_square, one)

        if self.kind == "energy":
            point = _electrons.point(request, name, directory, stop, alone=True)
            summary(point)
            notes = []
            if point.removed:
                notes.append(
                    f"{point.removed} of {request.functions} basis functions were nearly "
                    "dependent and left out. Another engine may leave out another number"
                )
        else:
            directory.mkdir()
            wide = self.kind != "optimize"
            relaxed = _electrons.relax(
                request, name, directory / "optimize", stop, fine=wide
            )
            point = relaxed.end
            summary(point)
            change = point.energy - relaxed.start.energy
            add("energy change", change * HARTREE_KJ_MOL, kJ_per_mol)
            notes = [
                f"{relaxed.evaluations} geometries, the last is in optimize/optimized.xyz"
            ]
            if wide:
                infrared = self.kind == "infrared"
                modes = _electrons.modes(
                    relaxed, directory / "modes", stop, infrared=infrared
                )
                for i, wave in enumerate(modes.wavenumbers, 1):
                    add(f"mode {i}", wave, inverse_cm)
                for i, height in enumerate(modes.intensities, 1):
                    add(f"intensity {i}", height, km_per_mol)
                notes += modes.notes
        notes = [
            f"{name} {point.version}, {request.method} {request.basis}, "
            f"{request.functions} functions, {point.energy:.8f} hartree",
            "nuclear repulsion, functions and electrons agree with the study",
            *notes,
        ]
        return StudyResult(name, directory, tuple(values), tuple(notes))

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
        if "measure" in self.words:
            slope, spread, (low, high) = _fluid.diffusion(
                directory / "trajectory.xyz", first
            )
            scale = (1 * nm**2 / ps).to(m2_per_s)
            values.append(("diffusion", slope * scale, spread * scale))
            notes.append(
                f"diffusion from the slope of the mean square displacement between {low:.3g} "
                f"and {high:.3g} ps in five blocks, no correction for the size of the box"
            )
        if fluid.speeds:
            end = self.words.get("integral")
            made = _fluid.green_kubo(
                directory / "trajectory.xyz",
                directory / "velocity.dump",
                first,
                end=_quantity(end, ps, "integral").to(ps).value if end else None,
            )
            values.append(("diffusion green-kubo", made.value * scale, made.error * scale))
            (directory / "green-kubo.csv").write_text(
                "time_ps,velocity_correlation_nm2_per_ps2,integral_m2_per_s\n"
                + "".join(
                    f"{t:.6g},{c:.6g},{(d * scale).value:.6g}\n" for t, c, d in made.curve
                ),
                encoding="ascii",
            )
            low, high = made.window
            where = f"at {low:.3g} ps" if end else f"between {low:.3g} and {high:.3g} ps"
            notes.append(
                f"diffusion green-kubo from the velocities, the integral ends {where}. "
                "green-kubo.csv shows how the value grows with the integral"
            )
            if abs(made.value - slope) > 3 * math.hypot(made.error, spread):
                notes.append(
                    "the two diffusion coefficients differ by more than three errors. The "
                    "integral may end too early, or the run is too short"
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
    left_out: tuple[tuple[str, str], ...] = ()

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
                    tools=[
                        dict(
                            name=t.name,
                            folder=f"tools/{t.directory.name}",
                            files=t.files,
                            reported=t.lines,
                        )
                        for t in r.tools
                    ],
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
            left_out=[dict(engine=e, reason=m) for e, m in self.left_out],
            comparison=[
                dict(name=n, engines=[a, b], combined_errors=z)
                for n, a, b, z in self.comparison()
            ],
        )

    def __str__(self) -> str:
        """Print each engine, any failure and the largest disagreement."""
        lines = [str(r) for r in self.results]
        lines += [f"{name} · FAILED\n  {message}" for name, message in self.failures]
        lines += [f"{name} · LEFT OUT\n  {why}" for name, why in self.left_out]
        energies = [
            (r["total energy"].to(kJ_per_mol).value, r.engine)
            for r in self.results
            if any(n == "total energy" and u is None for n, _, u in r.values)
        ]
        if len(energies) > 1:
            (low, a), (high, b) = min(energies), max(energies)
            lines.append(
                f"Total energies differ by at most {high - low:.2g} kJ/mol, {a} and {b}."
            )
            if high - low > SAME_ENERGY:
                lines.append(
                    "This is more than numerical noise. The engines found different "
                    "electronic states or geometries. Do not mix these results."
                )
        if rows := self.comparison():
            name, a, b, z = max(rows, key=lambda r: abs(r[3]))
            lines.append(
                f"Largest difference between engines: {name}, {a} and {b}, "
                f"{abs(z):.1f} combined standard errors."
            )
            if abs(z) > 4:
                lines.append("This is more than chance allows. Do not pool these results.")
        return "\n".join(lines)


def _geometry(block: Block) -> list[Atom]:
    """Read one atom per indented line, in nm."""
    if block.value != "nm":
        raise StudyError(f"Line {block.line}: write 'geometry: nm', then the atoms.")
    atoms = []
    for number, line in block.body:
        try:
            symbol, *xyz = line.split()
            x, y, z = (float(v) * nm for v in xyz)
            atoms.append(Atom(symbol, (x, y, z)))
        except ValueError as exc:
            raise StudyError(f"Line {number}: write an element and x y z in nm.") from exc
    return atoms


def _check_simulation(study: Study, report: Report) -> None:
    """Describe the resolved model and what each engine can do with it."""
    setup = study.setup()
    for kind, n in setup.contents:
        fixed = len(kind.constraints())
        report.passed(
            "molecule",
            f"{n} × {kind.name}, {len(kind.sites)} {'atom' if len(kind.sites) == 1 else 'atoms'}, "
            f"{kind.mass:.6g} g/mol, "
            f"{round(kind.charge)} e, {fixed} fixed distances. {kind.source}.",
        )
        for code, doubt, advice in kind.notes:
            report.warn(code, doubt, advice)
        if chains := dict.fromkeys(
            s.residue.split(":")[0] for s in kind.sites if s.residue
        ):
            report.passed("protein", _describe(kind, tuple(chains)))
    for block in study.blocks:
        if fills(block):
            ((water, n),) = ((k, n) for k, n in setup.contents if k.name == block.label)
            volume = n * water.mass / _AVOGADRO / WATER_DENSITY * 1e21
            report.passed(
                "fill",
                f"{n} × {water.name} fill the {volume:.4g} nm3 that the other molecules leave "
                f"free, at {WATER_DENSITY} g/cm3. An NPT stage finds the density of the model.",
            )
    sides = " × ".join(f"{x:.4g}" for x in setup.box)
    density = setup.density(math.prod(setup.box))
    report.passed(
        "box", f"{setup.atoms} atoms in {sides} nm, {density:.4g} g/cm3 at the start."
    )
    fastest = 1000 * setup.timestep
    loose = [
        kind.name
        for kind, _ in setup.contents
        for i, j, _, k in kind.bonds
        if k is not None and "H" in (kind.sites[i].element, kind.sites[j].element)
    ]
    if loose and fastest > 1.01:
        report.error(
            "timestep",
            f"{fastest:g} fs is too long for the vibrating hydrogen bonds in {loose[0]}.",
            "Use 1 fs or less, or write 'fixed' for these bonds.",
        )
    if setup.interactions.accuracy > 1e-4 and setup.interactions.pme:
        report.warn(
            "accuracy", "The Coulomb mesh is coarse.", "Use accuracy: 1e-5 for production."
        )
    if any("Gasteiger" in kind.source for kind, _ in setup.contents):
        report.warn(
            "charges",
            "OpenFF was fitted with AM1-BCC charges, not with Gasteiger charges.",
            "Use charges: AM1-BCC for results that you compare with experiment.",
        )
    _check_protein(study, setup, report)
    if setup.native:
        lines = sum(len(n.lines) for n in setup.native)
        report.warn(
            "native",
            f"{lines} native lines go to the engine unchanged. They are not compared with an "
            "independent result.",
            "Before the run, a general check measures how they change the starting energy and "
            "the forces. Read it before you use the results.",
        )
    if study.tools:
        try:
            _fluid.find("GROMACS")
        except FileNotFoundError as exc:
            report.error(
                "tool", f"These tools belong to GROMACS. {exc}", "Remove the tools."
            )
        else:
            titles = ", ".join(t.name for t in study.tools)
            report.passed("tool", f"GROMACS will run {titles} on each result.")
    names = study.words["engine"]
    refused = {e: limits(setup, e) for e in (FLUID if names == "all" else (names,))}
    _report_engines(report, refused)
    if setup.atoms > _md.MAX_ATOMS:
        report.warn(
            "verification",
            f"More than {_md.MAX_ATOMS} atoms. The starting energy is not verified.",
            "Verify the same molecules in a smaller box first.",
        )


def _describe(kind: Species, chains: tuple[str, ...]) -> str:
    """Count what a reader of a protein file looks for."""
    residues = len({s.residue for s in kind.sites})
    bridges = sum(
        kind.sites[i].element == kind.sites[j].element == "S" for i, j, *_ in kind.bonds
    )
    names = ", ".join(c for c in chains if c.strip())
    return (
        f"{kind.name}: {len(chains)} {'chain' if len(chains) == 1 else 'chains'}"
        f"{f' ({names})' if names else ''}, {residues} residues, "
        f"{bridges or 'no'} disulfide {'bond' if bridges < 2 else 'bonds'}, "
        f"charge "
        f"{f'{round(kind.charge):+d}' if round(kind.charge) else '0'} e."
    )


def _check_protein(study: Study, setup: Setup, report: Report) -> None:
    """Say what a protein force field expects and what a short run cannot show."""
    if not any(s.residue for kind, _ in setup.contents for s in kind.sites):
        return
    given = waters(study.blocks)
    if given and given != ("TIP3P",):
        report.warn(
            "protein.water",
            f"ff14SB was developed with TIP3P water. This study uses {' and '.join(given)}.",
            "Use model: TIP3P, or find out how much your result depends on the water.",
        )
    last = setup.stages[-1].steps * setup.timestep
    if last < 1000:
        report.warn(
            "protein.time",
            f"The averages come from {last:g} ps. This shows that the setup works. It is no "
            "result about the protein.",
            "Plan for many nanoseconds and several seeds.",
        )


def _check_electrons(study: Study, request: _electrons.Electrons, report: Report) -> None:
    """Describe the resolved request and what each engine can do with it."""
    names: dict[str, int] = {}
    for symbol in request.symbols:
        names[symbol] = names.get(symbol, 0) + 1
    formula = " ".join(f"{s}{n if n > 1 else ''}" for s, n in names.items())
    report.passed(
        "molecule",
        f"{formula}, charge {request.charge:+d}, multiplicity {request.multiplicity}, "
        f"{request.alpha} and {request.beta} electrons of each spin.",
    )
    report.passed("method", f"{request.method}: {_electrons.METHODS[request.method][3]}.")
    kind = "spherical" if request.spherical else "cartesian"
    report.passed(
        "basis", f"{request.basis}, {request.functions} {kind} functions, written in full."
    )
    if request.functions > 400:
        report.warn(
            "basis",
            f"{request.functions} functions are slow with exact integrals.",
            "Start with a smaller basis or use more cores.",
        )
    if not request.paired:
        report.warn(
            "state",
            "Separate orbitals can converge to an excited state.",
            "Compare S squared and the energy between engines.",
        )
    if "smiles" in study.words and study.kind == "energy":
        report.warn(
            "geometry",
            "The shape comes from the MMFF94 force field.",
            "Use study: optimize for a geometry of this method.",
        )
    word = study.words["engine"]
    if word != "all" and word not in _electrons.ENGINES:
        report.error(
            "engine",
            f"{word} cannot run this method and basis.",
            f"Use {', '.join(_electrons.ENGINES)}, or a fixed profile of {word}.",
        )
        return
    _report_engines(
        report,
        {
            name: _electrons.limits(request, name, study.kind)
            for name in (_electrons.ENGINES if word == "all" else (word,))
        },
    )


def _report_engines(report: Report, refused: dict[str, list[str]]) -> None:
    from ._discovery import engines

    present = {x.name for x in engines() if x.detected}
    for name, problems in refused.items():
        for problem in problems:
            if len(refused) == 1 or all(refused.values()):
                report.error("engine", problem, "Change the study or the engine.")
            else:
                report.warn("engine", f"{name} is left out. {problem}", "Others will run.")
        if not problems:
            report.passed(
                "engine",
                f"{name} can express every word of this study. It is installed."
                if name in present
                else f"{name} could run this study but is not installed.",
            )


def _translate_fluid(study: Study, name: str) -> Translation:
    """Show the native files of a simple fluid."""
    fluid = study.request()
    if name == "OpenMM":
        raise StudyError(
            "translate: a fluid study drives OpenMM directly. Write the same atoms as "
            "'study: simulation' for a script, or translate for LAMMPS or GROMACS."
        )
    if name == "LAMMPS":
        files = _fluid.lammps_files(fluid)
        commands: tuple[tuple[str, ...], ...] = (("lmp", "-in", "in.lammps"),)
    else:
        files = _fluid.gromacs_files(fluid)
        commands = (
            ("gmx", "grompp", "-f", "run.mdp", "-p", "system.top", "-c", "system.gro")
            + ("-o", "run.tpr"),
            ("gmx", "mdrun", "-deffnm", "run"),
        )
    target = "in.lammps" if name == "LAMMPS" else "run.mdp"
    ledger = tuple(
        Entry(word, study.words[word], target, _native_line(files[target], pattern))
        for word, pattern in _FLUID_LINES[name].items()
        if word in study.words
    )
    return Translation(name, files, commands, ledger)


_FLUID_LINES = {
    "LAMMPS": {
        "model": "pair_coeff",
        "sigma": "pair_coeff",
        "epsilon": "pair_coeff",
        "cutoff": "pair_style",
        "quantum": "pair_style",
        "ensemble": "fix integrate",
        "temperature": "fix integrate",
        "pressure": "fix integrate",
        "coupling": "fix integrate",
        "timestep": "timestep",
        "melt": "# Melt",
        "time": "run",
    },
    "GROMACS": {
        "ensemble": "tcoupl",
        "pressure": "ref-p",
        "temperature": "ref-t",
        "timestep": "dt",
        "time": "nsteps",
    },
}


def _native_line(text: str, start: str) -> str:
    """Return the last line with this word. Lines of a melting step come before it."""
    return next((x for x in reversed(text.splitlines()) if x.startswith(f"{start} ")), "")


def _translate_quantum(study: Study, name: str) -> Translation:
    """Show the native input of a molecular calculation."""
    request = study.quantum()
    backend = BACKENDS[name]()
    text = request.translate(backend=backend)
    file = getattr(backend, "input_name", "input")
    ledger = tuple(
        Entry(word, study.words[word], file, "see file")
        for word in ("method", "basis", "charge", "solvent")
        if word in study.words
    )
    return Translation(name, {file: text}, ((name.lower(), file),), ledger)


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


def _advice(series: Sequence[Sequence[Quantity]], interval: Quantity, kept: float) -> str:
    """Say how long the last stage must be for a reliable error, if the data can tell.

    A mean needs 20 independent samples in each half. kept is the part of the stage that
    enters the averages. The correlation comes from the short run itself, so the time is
    rounded up and stays an estimate.
    """
    import warnings

    needed = 0.0
    for values in series:
        if len(values) < _MIN_SAMPLES:
            needed = max(needed, _MIN_SAMPLES)
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                found = diagnose(values, interval=interval)
        except ValueError:
            return "The values do not change, so they cannot tell how long to run"
        halves = (found.first_half, found.second_half)
        if found.drift or any(w.truncated for w in (found.window, *halves)):
            return (
                "The values drift or change too slowly, so they cannot tell how long to run"
            )
        needed = max(needed, 2 * _MIN_EFFECTIVE * max(w.g for w in (found.window, *halves)))
    time = needed * interval.to(ps).value / kept
    digits = 1 - math.floor(math.log10(time))
    time = math.ceil(round(time * 10**digits, 6)) / 10**digits
    if needed == _MIN_SAMPLES:
        return f"Run at least {time:g} ps, which keeps {_MIN_SAMPLES} samples"
    return f"Run about {time:g} ps"


def _solute_end(folder: Path) -> str:
    """Say how far a protein or a large molecule has moved at the end."""
    path = folder / "solute.csv"
    if not path.is_file():
        return ""
    row = path.read_text(encoding="ascii").splitlines()[-1].split(",")
    return (
        f"at {row[2]} ps of the last stage the RMSD from the start is {float(row[3]):.3f} nm "
        f"and the radius of gyration {float(row[4]):.3f} nm. See solute.csv"
    )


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
    words: dict[str, Any] = {
        "study": {v: k for k, v in _ELECTRONIC.items()}[task],
        "method": study.method,
        **({"basis": study.basis} if study.basis else {}),
        "charge": study.charge,
        **({"solvent": study.solvent} if study.solvent else {}),
        "engine": engine,
    }
    return Study(geometry=study.molecule, **words)
