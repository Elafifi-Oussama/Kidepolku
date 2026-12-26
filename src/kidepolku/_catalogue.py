"""List every tool of every engine, asked from the installed engines themselves.

An engine that is not installed is shown from the list shipped in data/tools.json, which
was made in the same way. Nothing here starts a simulation.
"""

from __future__ import annotations

import inspect
import json
import re
import shutil
import subprocess
import tempfile
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from functools import cache
from importlib import import_module, resources
from pathlib import Path
from typing import Any

from ._fluid import find

ENGINES = (
    "GROMACS",
    "LAMMPS",
    "OpenMM",
    "PySCF",
    "Psi4",
    "NWChem",
    "CP2K",
    "QuantumEspresso",
    "XTB",
    "DFTBPlus",
    "MOPAC",
    "ORCA",
    "TBLite",
)
Row = tuple[str, str, str]  # kind, name, summary

# What Kidepolku writes itself, and the study words that lead there. Except for those in
# WRITTEN, these are compared with an independent calculation or with another engine.
CHECKED: dict[tuple[str, str], dict[str, str]] = {
    ("GROMACS", "command"): {
        "grompp": "every GROMACS study",
        "mdrun": "every GROMACS study",
        "energy": "every GROMACS study",
        "pdb2gmx": "Studio, peptide in water",
        "editconf": "Studio, peptide in water",
        "solvate": "Studio, peptide in water",
        "genion": "Studio, peptide in water",
    },
    ("GROMACS", "mdp option"): {
        "integrator": "thermostat",
        "tcoupl": "thermostat",
        "pcoupl": "barostat",
        "ref-t": "temperature",
        "ref-p": "pressure",
        "tau-t": "coupling",
        "tau-p": "pcoupling",
        "dt": "timestep",
        "nsteps": "stage, time",
        "nstxout": "frames",
        "nstenergy": "sample",
        "rvdw": "cutoff",
        "rcoulomb": "cutoff",
        "vdw-modifier": "vdw",
        "DispCorr": "tail",
        "coulombtype": "coulomb",
        "ewald-rtol": "accuracy",
        "fourierspacing": "accuracy",
    },
    ("LAMMPS", "pair_style"): {
        "lj/cut": "cutoff, vdw",
        "lj/cut/coul/long": "cutoff, vdw, coulomb",
        "table": "study: fluid",
    },
    ("LAMMPS", "bond_style"): {"harmonic": "bonds"},
    ("LAMMPS", "angle_style"): {"harmonic": "angles"},
    ("LAMMPS", "dihedral_style"): {"charmm": "dihedrals", "fourier": "dihedrals"},
    ("LAMMPS", "kspace_style"): {"pppm": "coulomb, accuracy"},
    ("LAMMPS", "min_style"): {"fire": "minimize"},
    ("LAMMPS", "dump"): {"custom": "frames"},
    ("LAMMPS", "fix"): {
        "nve": "ensemble: NVE",
        "nvt": "ensemble: NVT",
        "npt": "ensemble: NPT",
        "nph": "ensemble: NPT",
        "langevin": "thermostat: langevin",
        "temp/csvr": "thermostat: v-rescale",
        "shake": "bonds: fixed",
    },
    ("LAMMPS", "command"): {
        "run": "stage, time",
        "minimize": "minimize",
        "read_data": "molecule",
        "velocity": "temperature, seed",
    },
    ("OpenMM", "force"): {
        "NonbondedForce": "cutoff, coulomb",
        "CustomNonbondedForce": "vdw, mixing",
        "HarmonicBondForce": "bonds",
        "HarmonicAngleForce": "angles",
        "PeriodicTorsionForce": "dihedrals",
        "MonteCarloBarostat": "barostat: monte-carlo",
    },
    ("OpenMM", "integrator"): {
        "NoseHooverIntegrator": "thermostat: nose-hoover",
        "LangevinMiddleIntegrator": "thermostat: langevin",
        "CustomIntegrator": "ensemble: NVE",
    },
    ("PySCF", "module"): {
        "scf": "method: RHF, UHF",
        "dft": "method: PBE, BLYP, PBE0, B3LYP",
        "grad": "study: energy, optimize",
        "gto": "basis",
    },
    ("Psi4", "method"): {
        **dict.fromkeys(("scf", "hf"), "method: RHF, UHF"),
        **{x: f"method: {x.upper()}" for x in ("pbe", "blyp", "pbe0", "b3lyp")},
    },
    ("NWChem", "theory"): {
        "scf": "method: RHF, UHF",
        "dft": "method: PBE, BLYP, PBE0, B3LYP",
    },
    ("NWChem", "operation"): {"gradient": "study: energy, optimize"},
    ("CP2K", "run type"): {"ENERGY_FORCE": "study: energy, PBE, one molecule"},
    ("QuantumEspresso", "program"): {"pw.x": "study: energy, PBE, one molecule"},
    ("XTB", "option"): {
        "--grad": "study: energy",
        "--opt": "study: optimize",
        "--gfn": "method",
        "--alpb": "Studio, solvent",
    },
    ("DFTBPlus", "program"): {"dftb+": "study: energy"},
    ("MOPAC", "program"): {"mopac": "study: energy, PM7"},
    ("ORCA", "program"): {"orca": "study: energy, not tested with a real ORCA"},
    ("TBLite", "library"): {"tblite": "study: energy, GFN1-xTB and GFN2-xTB"},
}
# Written by Kidepolku, but never compared with an independent result. For most of them the
# force was compared with the derivative of the engine's own energy, which finds a wrong sign
# or unit and nothing else.
WRITTEN = frozenset(
    {
        ("GROMACS", "command", "pdb2gmx"),
        ("GROMACS", "command", "editconf"),
        ("GROMACS", "command", "solvate"),
        ("GROMACS", "command", "genion"),
        ("CP2K", "run type", "ENERGY_FORCE"),
        ("QuantumEspresso", "program", "pw.x"),
        ("XTB", "option", "--opt"),
        ("XTB", "option", "--alpb"),
        ("DFTBPlus", "program", "dftb+"),
        ("MOPAC", "program", "mopac"),
        ("ORCA", "program", "orca"),
    }
)
# How a researcher reaches a tool that has no word of its own.
_ROUTES = {
    ("GROMACS", "command"): "program",
    ("GROMACS", "mdp option"): "native",
    ("LAMMPS", ""): "native",
    ("OpenMM", ""): "native",
    ("PySCF", ""): "script",
    ("QuantumEspresso", ""): "program",
    ("XTB", ""): "program",
}
_MANUALS = {
    "GROMACS": "https://manual.gromacs.org/current/onlinehelp/gmx-{name}.html",
    "LAMMPS": "https://docs.lammps.org/Commands_{page}.html",
    "OpenMM": "https://docs.openmm.org/latest/api-python/index.html",
    "PySCF": "https://pyscf.org/user.html",
    "Psi4": "https://psicode.org/psi4manual/master/index.html",
    "NWChem": "https://nwchemgit.github.io/TASK.html",
    "CP2K": "https://manual.cp2k.org/",
    "QuantumEspresso": "https://www.quantum-espresso.org/documentation/",
    "XTB": "https://xtb-docs.readthedocs.io/",
    "DFTBPlus": "https://dftbplus.org/documentation.html",
    "MOPAC": "https://openmopac.net/Manual/index.html",
    "ORCA": "https://www.faccts.de/docs/orca/6.1/manual/",
    "TBLite": "https://tblite.readthedocs.io/",
}
_LAMMPS_PAGES = {
    "pair_style": "pair",
    "bond_style": "bond",
    "angle_style": "bond",
    "dihedral_style": "bond",
    "improper_style": "bond",
    "kspace_style": "kspace",
    "fix": "fix",
    "compute": "compute",
    "dump": "dump",
}
# NWChem cannot list its own tasks. These come from its TASK page.
_THEORIES = {
    "scf": "Hartree-Fock",
    "dft": "Density functional theory for molecules",
    "sodft": "Density functional theory with spin-orbit coupling",
    "mp2": "MP2, semi-direct algorithm",
    "direct_mp2": "MP2, full-direct algorithm",
    "rimp2": "MP2 with the RI approximation",
    "ccsd": "Coupled cluster, single and double excitations",
    "ccsd(t)": "Coupled cluster with perturbative triples",
    "ccsd+t(ccsd)": "Coupled cluster with the fourth-order triples contribution",
    "mcscf": "Multiconfiguration SCF",
    "selci": "Selected configuration interaction",
    "md": "Classical molecular dynamics",
    "pspw": "Plane-wave DFT for molecules, liquids and insulating solids",
    "band": "Plane-wave DFT for solids with k-points",
    "tce": "Tensor contraction engine for coupled-cluster methods",
    "tddft": "Excited states with CIS, TDHF or TDDFT",
}
_OPERATIONS = {
    "energy": "Energy at one geometry",
    "gradient": "Energy and its derivative for each atom",
    "optimize": "Geometry with the lowest energy",
    "saddle": "Transition state",
    "hessian": "Second derivatives",
    "frequencies": "Harmonic vibrations",
    "vscf": "Anharmonic vibrations",
    "property": "Molecular properties such as NMR shielding and charges",
    "dynamics": "Molecular dynamics on the electronic energy",
    "thermodynamics": "Multiple configuration thermodynamic integration",
}


@dataclass(frozen=True)
class Tool:
    """One tool of one engine and the way to use it from Kidepolku."""

    engine: str
    kind: str
    name: str
    summary: str
    route: str  # word, written, program, native, script or input
    words: str = ""

    @property
    def manual(self) -> str:
        """Return the page of the engine's own manual."""
        page = _LAMMPS_PAGES.get(self.kind, "all")
        link = _MANUALS[self.engine]
        if self.engine == "GROMACS" and self.kind != "command":
            return "https://manual.gromacs.org/current/user-guide/mdp-options.html"
        return link.format(name=self.name, page=page)


@dataclass(frozen=True)
class Shelf:
    """The tools of one engine and where the list came from."""

    engine: str
    installed: bool
    version: str
    tools: tuple[Tool, ...]


# Asking each engine


def _ask(args: list[str], folder: Path | None = None, stdin: str = "") -> str:
    """Return what an engine prints about itself."""
    done = subprocess.run(
        args,
        cwd=folder,
        input=stdin,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=120,
    )
    return done.stdout + done.stderr


def _need(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        raise FileNotFoundError(name)
    return path


def _clean(text: str) -> str:
    """Keep the first sentence on one line."""
    line = " ".join(text.split())
    short = re.split(r"(?<=[a-z0-9)])\.\s", line, maxsplit=1)[0].rstrip(".")
    return short if len(short) <= 160 else short[:157].rstrip() + "..."


def _gromacs() -> tuple[str, list[Row]]:
    (gmx,) = find("GROMACS")
    rows: list[Row] = []
    for line in _ask([gmx, "-quiet", "help", "commands"]).splitlines():
        if match := re.fullmatch(r" {4}([a-z][\w-]*)\s+(\S.*)", line):
            rows.append(("command", match[1], match[2]))
        elif rows and re.match(r" {20,}\S", line):
            rows[-1] = (*rows[-1][:2], f"{rows[-1][2]} {line.strip()}")
    rows = [(k, n, _clean(s)) for k, n, s in rows]
    pull = "pull = yes\npull-ngroups = 1\npull-ncoords = 1\npull-group1-name = System\n"
    seen: dict[str, Row] = {}
    # The options of a method are printed only when the method is switched on.
    for extra in (
        "",
        pull,
        pull + "awh = yes\nawh1-ndim = 1\nawh1-dim1-coord-index = 1\n",
        "rotation = yes\n",
        "simulated-tempering = yes\n",
        "swapcoords = X\n",
    ):
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            _smallest(folder, extra)
            args = "-quiet grompp -f a.mdp -c a.gro -p a.top -o a.tpr -po out.mdp"
            _ask([gmx, *args.split(), "-maxwarn", "9"], folder)
            if (folder / "out.mdp").is_file():
                text = (folder / "out.mdp").read_text(encoding="utf-8")
                for row in _options(text):
                    seen.setdefault(row[1], row)
    rows += seen.values()
    version = re.search(r"GROMACS version:\s*(\S+)", _ask([gmx, "--version"]))
    return version[1] if version else "", rows


def _smallest(folder: Path, extra: str) -> None:
    """Write two argon atoms, enough for grompp to print the options that it knows."""
    (folder / "a.mdp").write_text(f"integrator = md\nnsteps = 0\n{extra}", encoding="ascii")
    (folder / "a.gro").write_text(
        "Ar\n2\n"
        "    1Ar     Ar    1   1.000   1.000   1.000\n"
        "    2Ar     Ar    2   1.400   1.000   1.000\n3 3 3\n",
        encoding="ascii",
    )
    (folder / "a.top").write_text(
        "[ defaults ]\n1 2\n[ atomtypes ]\nAr 39.948 0 A 0.34 1\n[ moleculetype ]\nAr 1\n"
        "[ atoms ]\n1 Ar 1 Ar Ar 1 0\n[ system ]\nAr\n[ molecules ]\nAr 2\n",
        encoding="ascii",
    )


def _options(text: str) -> list[Row]:
    """Read option names from the file that grompp writes, with the comment above them."""
    rows: list[Row] = []
    comment = ""
    for line in text.splitlines():
        if line.startswith(";"):
            words = line.strip("; ").rstrip(":= ")
            if words:
                comment = words.capitalize() if words.isupper() else words
        elif match := re.match(r"([A-Za-z][\w-]*)\s*=", line):
            rows.append(("mdp option", match[1], _clean(comment)))
    return rows


def _lammps() -> tuple[str, list[Row]]:
    text = _ask([*find("LAMMPS"), "-h"])
    version = re.search(r"Simulator - (.+)", text)
    kinds = {
        "Atom": "atom_style",
        "Integrate": "run_style",
        "Minimize": "min_style",
        "Pair": "pair_style",
        "Bond": "bond_style",
        "Angle": "angle_style",
        "Dihedral": "dihedral_style",
        "Improper": "improper_style",
        "KSpace": "kspace_style",
        "Fix": "fix",
        "Compute": "compute",
        "Region": "region",
        "Dump": "dump",
        "Command": "command",
    }
    rows: list[Row] = []
    kind = ""
    for line in text.splitlines():
        if match := re.match(r"\* (\w+) styles", line):
            kind = kinds.get(match[1], "")
        elif kind:
            for name in line.split():
                # The accelerated copies of a style are chosen with a flag, not by name.
                if not re.search(r"/(omp|kk|kk/device|kk/host|gpu|intel|opt)$", name):
                    rows.append((kind, name, ""))
    # LAMMPS lists the commands that are classes. These are built into its input reader.
    core = "fix compute dump variable group region thermo thermo_style restart timestep"
    rows += [("command", name, "") for name in core.split()]
    return version[1].strip() if version else "", list(dict.fromkeys(rows))


def _python_classes(module: Any, base: Any | None) -> Iterable[tuple[str, str]]:
    for name, item in sorted(vars(module).items()):
        if name.startswith("_") or not inspect.isclass(item) or item is base:
            continue
        if base is None or issubclass(item, base):
            yield name, _clean(inspect.getdoc(item) or "")


def _openmm() -> tuple[str, list[Row]]:
    mm = import_module("openmm")
    app = import_module("openmm.app")
    rows: list[Row] = [("force", *r) for r in _python_classes(mm, mm.Force)]
    rows += [("integrator", *r) for r in _python_classes(mm, mm.Integrator)]
    rows += [
        ("application", *r)
        for r in _python_classes(app, None)
        if not r[0].endswith("Warning")
    ]
    return str(mm.version.full_version), rows


def _pyscf() -> tuple[str, list[Row]]:
    root = import_module("pyscf")
    rows: list[Row] = []
    for path in sorted(Path(str(root.__file__)).parent.iterdir()):
        source = path / "__init__.py"
        if not source.is_file() or path.name.startswith("_") or path.name == "lib":
            continue
        text = source.read_text(encoding="utf-8", errors="replace")
        found = re.search(r"(?ms)^(?:r|u)?(?:'''|\"\"\")(.*?)(?:'''|\"\"\")", text)
        lines = [x for x in (found[1] if found else "").splitlines() if x.strip(" =-")]
        rows.append(("module", path.name, _clean(lines[0]) if lines else ""))
    return str(root.__version__), rows


def _psi4() -> tuple[str, list[Row]]:
    psi4 = _need("psi4")
    with tempfile.TemporaryDirectory() as work:
        folder = Path(work)
        (folder / "ask.dat").write_text(
            "import json\nfrom psi4.driver.driver import procedures as p\n"
            "with open('names.json', 'w') as out:\n"
            "    json.dump({k: sorted(v) for k, v in p.items()}, out)\n",
            encoding="ascii",
        )
        _ask([psi4, "ask.dat", "ask.out"], folder)
        found = json.loads((folder / "names.json").read_text(encoding="utf-8"))
    rows: list[Row] = []
    for name in found["energy"]:
        # Leave out the thousands of combinations with a dispersion correction or an order.
        if re.search(r"-(d|nl|a-)|^(ci|zapt|mp)\d{2,}$|^ci\d$", name):
            continue
        able = [k for k in ("gradient", "hessian") if name in found.get(k, ())]
        rows.append(("method", name, "energy" + "".join(f", {k}" for k in able)))
    return _ask([psi4, "--version"]).strip().splitlines()[-1], rows


def _nwchem() -> tuple[str, list[Row]]:
    _need("nwchem")
    return "", _nwchem_rows()


def _nwchem_rows() -> list[Row]:
    return [("theory", k, v) for k, v in _THEORIES.items()] + [
        ("operation", k, v) for k, v in _OPERATIONS.items()
    ]


def _cp2k() -> tuple[str, list[Row]]:
    from xml.etree import ElementTree

    cp2k = _need("cp2k")
    with tempfile.TemporaryDirectory() as work:
        _ask([cp2k, "--xml"], Path(work))
        root = ElementTree.parse(Path(work) / "cp2k_input.xml").getroot()
    rows: list[Row] = []

    def choices(section: Any, wanted: str, kind: str) -> None:
        for word in section.findall("KEYWORD"):
            if wanted not in [n.text for n in word.findall("NAME")]:
                continue
            for item in word.iter("ITEM"):
                about = _clean(item.findtext("DESCRIPTION") or "")
                if not about.startswith("Alias"):
                    rows.append((kind, item.findtext("NAME") or "", about))

    def walk(section: Any, path: tuple[str, ...]) -> None:
        name = section.findtext("NAME") or ""
        here = (*path, name)
        if here == ("GLOBAL",):
            choices(section, "RUN_TYPE", "run type")
        if here == ("FORCE_EVAL",):
            choices(section, "METHOD", "force method")
        if here == ("FORCE_EVAL", "DFT", "QS"):
            choices(section, "METHOD", "electronic method")
        if here == ("FORCE_EVAL", "DFT", "XC", "XC_FUNCTIONAL"):
            for part in section.findall("SECTION"):
                about = _clean(part.findtext("DESCRIPTION") or "")
                rows.append(("functional", part.findtext("NAME") or "", about))
        if here in (("MOTION",), ("FORCE_EVAL", "PROPERTIES")):
            for part in section.findall("SECTION"):
                about = _clean(part.findtext("DESCRIPTION") or "")
                rows.append((f"{name.lower()} section", part.findtext("NAME") or "", about))
        if len(here) < 4:
            for part in section.findall("SECTION"):
                walk(part, here)

    for section in root.findall("SECTION"):
        walk(section, ())
    return (root.findtext("CP2K_VERSION") or "").strip(), rows


def _espresso() -> tuple[str, list[Row]]:
    pw = Path(_need("pw.x")).resolve()
    return "", [("program", p.name, "") for p in sorted(pw.parent.glob("*.x"))]


def _xtb() -> tuple[str, list[Row]]:
    text = _ask([_need("xtb"), "--help"])
    rows: list[Row] = []
    for line in text.splitlines():
        match = re.match(
            r" {2,6}(?:-\w, )?(--[a-z][\w-]*)(?:, --[\w-]+)?((?: \S+)*)\s{2,}(\S.*)", line
        )
        if match:
            rows.append(("option", match[1], match[3]))
        elif found := re.match(r" {2,6}(?:-\w, )?(--[a-z][\w-]*)", line):
            rows.append(("option", found[1], ""))
        elif rows and re.match(r" {12,}\S", line):
            rows[-1] = (*rows[-1][:2], f"{rows[-1][2]} {line.strip()}")
    version = re.search(r"xtb version (\S+)", text + _ask([_need("xtb"), "--version"]))
    rows = [(k, n, _clean(s)) for k, n, s in rows]
    return version[1] if version else "", list({r[1]: r for r in rows}.values())


def _one(program: str, about: str) -> Callable[[], tuple[str, list[Row]]]:
    def ask() -> tuple[str, list[Row]]:
        _need(program)
        return "", [("program", program, about)]

    return ask


_ORCA: Row = ("program", "orca", "Quantum chemistry with its own input files")


def _orca() -> tuple[str, list[Row]]:
    from .orca import ORCA

    ORCA().require()
    return "", [_ORCA]


def _tblite() -> tuple[str, list[Row]]:
    import_module("tblite.interface")
    return "", [("library", "tblite", "GFN1-xTB and GFN2-xTB as a Python library")]


_ASK: dict[str, Callable[[], tuple[str, list[Row]]]] = {
    "GROMACS": _gromacs,
    "LAMMPS": _lammps,
    "OpenMM": _openmm,
    "PySCF": _pyscf,
    "Psi4": _psi4,
    "NWChem": _nwchem,
    "CP2K": _cp2k,
    "QuantumEspresso": _espresso,
    "XTB": _xtb,
    "DFTBPlus": _one("dftb+", "Density functional tight binding with its own input files"),
    "MOPAC": _one("mopac", "Semiempirical methods such as PM7 with their own input files"),
    "ORCA": _orca,
    "TBLite": _tblite,
}


# The combined list


@cache
def _shipped() -> dict[str, Any]:
    path = resources.files("kidepolku").joinpath("data", "tools.json")
    try:
        data: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}
    return data["engines"]  # type: ignore[no-any-return]


@cache
def topics() -> tuple[dict[str, Any], ...]:
    """Return the common questions of a researcher with the tools that answer them."""
    path = resources.files("kidepolku").joinpath("data", "topics.json")
    return tuple(json.loads(path.read_text(encoding="utf-8")))


@cache
def _about() -> dict[str, dict[str, str]]:
    """Return short descriptions for engines that print names only."""
    path = resources.files("kidepolku").joinpath("data", "about_tools.json")
    data: dict[str, dict[str, str]] = json.loads(path.read_text(encoding="utf-8"))
    return data


def _tool(engine: str, row: Iterable[str]) -> Tool:
    kind, name, summary = row
    summary = summary or _about().get(f"{engine} {kind}", {}).get(name, "")
    words = CHECKED.get((engine, kind), {}).get(name, "")
    route = _ROUTES.get((engine, kind)) or _ROUTES.get((engine, ""), "input")
    if engine == "OpenMM" and kind == "application":
        route = "script"
    if (engine, kind, name) in WRITTEN:
        route = "written"
    elif words and (engine, kind, name) != ("GROMACS", "command", "energy"):
        route = "word"
    return Tool(engine, kind, name, summary, route, words)


@cache
def shelf(engine: str) -> Shelf:
    """Ask one engine for its tools, or use the shipped list when it is not installed."""
    if engine not in _ASK:
        raise ValueError(f"{engine}: unknown engine. Choose {', '.join(ENGINES)}.")
    installed = True
    try:
        version, rows = _ASK[engine]()
        if not rows:
            raise ValueError("The engine listed nothing.")
    except (OSError, ImportError, ValueError, KeyError, subprocess.SubprocessError):
        saved = _shipped().get(engine, dict(version="", tools=[]))
        version, rows = saved["version"], [tuple(r) for r in saved["tools"]]
        installed = _present(engine)
    return Shelf(engine, installed, version, tuple(_tool(engine, r) for r in rows))


def _present(engine: str) -> bool:
    """Tell an engine that is missing from one that did not answer."""
    from ._discovery import engines

    return any(x.name == engine and x.detected for x in engines())


def tools(engine: str | None = None) -> tuple[Tool, ...]:
    """List the tools of one engine or of all engines."""
    names = ENGINES if engine is None else (engine,)
    return tuple(t for name in names for t in shelf(name).tools)


def search(text: str, engine: str | None = None) -> tuple[Tool, ...]:
    """Find tools by name, by summary or by a common question in English or Arabic."""
    wanted = " ".join(text.casefold().split())
    rows = tools(engine)
    if not wanted:
        return rows
    listed = {
        tuple(x)
        for topic in topics()
        if wanted in topic["en"].casefold()
        or wanted in topic["ar"]
        or any(word.startswith(wanted) for word in topic["also"].casefold().split())
        or (" " in wanted and wanted in topic["also"].casefold())
        for x in topic["tools"]
    }
    scored = []
    for order, t in enumerate(rows):
        name = t.name.casefold()
        if (t.engine, t.kind, t.name) in listed:
            rank = 0 if wanted != name else -1
        elif wanted == name:
            rank = -1
        elif name.startswith(wanted):
            rank = 1
        elif wanted in name:
            rank = 2
        elif wanted in t.summary.casefold() or wanted in t.kind.casefold():
            rank = 3
        else:
            continue
        scored.append((rank, order, t))
    return tuple(t for _, _, t in sorted(scored, key=lambda x: x[:2]))


def snapshot() -> dict[str, Any]:
    """Collect every installed engine for data/tools.json. Used by developers."""
    found = {}
    for engine in ENGINES:
        if engine == "ORCA":
            version, rows = "", [_ORCA]
        else:
            version, rows = _ASK[engine]()
        found[engine] = dict(version=version, tools=[list(r) for r in rows])
    return dict(
        note="Names and one-line summaries printed by the engines themselves. "
        "Made with developer/tools/snapshot.py.",
        engines=found,
    )
