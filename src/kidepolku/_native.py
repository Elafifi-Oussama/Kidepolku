"""Pass lines in an engine's own language through to that engine, inside safe limits.

Kidepolku cannot know what such a line does to the physics. It measures the effect on the
starting structure and says that nothing was compared. It does refuse lines that would run other programs, reach other folders or
silently contradict a word of the study. A study file may come from someone else.
"""

from __future__ import annotations

import ast
import re
from collections.abc import Mapping
from dataclasses import dataclass
from difflib import get_close_matches
from typing import Any

from ._blocks import Block, StudyError, pick

ENGINES = ("LAMMPS", "OpenMM", "GROMACS")
_MODEL = (
    "pair_style pair_coeff pair_modify kspace_style kspace_modify special_bonds bond_style "
    "bond_coeff angle_style angle_coeff dihedral_style dihedral_coeff improper_style "
    "improper_coeff neighbor neigh_modify"
).split()
_ACTIONS = (
    "fix fix_modify unfix compute compute_modify uncompute variable group region dump "
    "dump_modify undump comm_modify set velocity displace_atoms"
).split()
# These identifiers belong to the lines that Kidepolku writes.
_TAKEN = {"fix": ("fixed", "move", "bath"), "dump": ("frames",)}
_PACKED = (".gz", ".bz2", ".zst", ".xz", ".lzma", ".lz4")


@dataclass(frozen=True)
class Native:
    """Lines for one engine, for one stage or for the whole study."""

    engine: str
    stage: str  # empty for the whole study
    lines: tuple[str, ...]

    def text(self) -> str:
        """Join the lines as the engine receives them."""
        return "\n".join(self.lines)


def read(block: Block, stage: str = "") -> Native:
    """Read a block such as 'native LAMMPS:' and refuse what must not be passed on."""
    if block.value:
        raise StudyError(
            f"Line {block.line}: write the native lines below, indented, one on each line."
        )
    engine = pick(block.label, ENGINES, f"Line {block.line}: native")
    if not block.body:
        raise StudyError(f"Line {block.line}: native {engine} has no lines below it.")
    margin = min(len(t) - len(t.lstrip()) for _, t in block.body)
    rows = [(n, t[margin:].rstrip()) for n, t in block.body]
    if engine == "OpenMM":
        _python(rows)
        return Native(engine, stage, tuple(t for _, t in rows))
    check = _lammps if engine == "LAMMPS" else _gromacs
    if stage and engine == "LAMMPS":
        for number, text in rows:
            if text.split()[0] in _MODEL:
                raise StudyError(
                    f"Line {number}: {text.split()[0]} changes the interactions of every "
                    "stage. Move it to a native block of the whole study."
                )
    return Native(engine, stage, tuple(check(n, t.strip()) for n, t in rows))


def files(native: Native) -> list[str]:
    """List words that may name an input file beside the study, such as Si.tersoff."""
    words = [w.strip("\"'") for line in native.lines for w in line.split()]
    return [w for w in words if re.fullmatch(r"[A-Za-z0-9][\w+-]*(\.[\w+-]+)+", w)]


def _inside(number: int, words: list[str]) -> None:
    """Refuse a path that leaves the run folder."""
    for word in words:
        plain = word.strip("\"'")
        if re.match(r"[/~\\]\w|[A-Za-z]:[\\/]", plain) or ".." in re.split(r"[\\/]", plain):
            raise StudyError(
                f"Line {number}: {plain[:60]!r} leaves the run folder. Put the file beside "
                "the study and write its name alone."
            )


# LAMMPS


def _lammps(number: int, line: str) -> str:
    words = line.split()
    command = words[0]
    if command not in _MODEL + _ACTIONS:
        raise StudyError(
            f"Line {number}: {command!r} is not passed on. Kidepolku writes the units, the "
            "atoms, the timestep and the runs, and other programs are not started. Use "
            f"{', '.join(_ACTIONS[:8])}, pair_style and similar lines."
        )
    if any("python" in w for w in words[:5]) or words[-1:] == ["&"]:
        raise StudyError(f"Line {number}: Python code and joined lines are not passed on.")
    if {"mliappy", "unified"} & set(words):
        raise StudyError(f"Line {number}: this model file can hold code and is not loaded.")
    if any(w.strip("\"'").endswith(_PACKED) for w in words) or "movie" in words[:4]:
        raise StudyError(
            f"Line {number}: compressed files and movies start other programs."
        )
    _inside(number, words)
    kind = {"unfix": "fix", "fix_modify": "fix", "undump": "dump", "dump_modify": "dump"}
    owner = kind.get(command, command)
    if len(words) > 1 and words[1] in _TAKEN.get(owner, ()):
        raise StudyError(
            f"Line {number}: Kidepolku uses the name {words[1]!r}. Choose another one."
        )
    return line


def lammps_parts(native: Native) -> tuple[list[str], list[str]]:
    """Split the lines into the interactions and everything that acts during the run."""
    model = [x for x in native.lines if x.split()[0] in _MODEL]
    return model, [x for x in native.lines if x.split()[0] not in _MODEL]


# GROMACS


def _key(name: str) -> str:
    return name.strip().replace("_", "-").casefold()


def _gromacs(number: int, line: str) -> str:
    name, equals, value = line.partition("=")
    if not equals or not value.strip():
        raise StudyError(f"Line {number}: write a GROMACS option as 'name = value'.")
    from ._catalogue import tools

    known = {_key(t.name) for t in tools("GROMACS") if t.kind == "mdp option"}
    key = _key(name)
    # Numbered options such as pull-group2-name exist for any number.
    if key not in known and re.sub(r"\d+", "1", key) not in known:
        near = get_close_matches(key, known, 1)
        hint = f" Did you mean {near[0]}?" if near else ""
        raise StudyError(f"Line {number}: GROMACS has no option {name.strip()!r}.{hint}")
    _inside(number, value.replace("-I", " ").split())
    return f"{name.strip()} = {value.strip()}"


def gromacs_options(native: list[Native], own: Mapping[str, Any]) -> dict[str, str]:
    """Return the extra options, and refuse one that a word of the study already sets."""
    from ._catalogue import CHECKED

    taken = {_key(k): k for k in own}
    words = {_key(k): v for k, v in CHECKED[("GROMACS", "mdp option")].items()}
    found: dict[str, str] = {}
    for line in (x for n in native for x in n.lines):
        name, _, value = (part.strip() for part in line.partition("="))
        if _key(name) in taken:
            word = words.get(_key(name))
            raise StudyError(
                f"native GROMACS: {name} is already set by Kidepolku. "
                + (f"Change the word {word} instead." if word else "It cannot be changed.")
            )
        found[name] = value
    return found


# OpenMM

_NODES = (
    ast.Module,
    ast.Expr,
    ast.Assign,
    ast.For,
    ast.If,
    ast.Call,
    ast.keyword,
    ast.Name,
    ast.Attribute,
    ast.Constant,
    ast.Load,
    ast.Store,
    ast.List,
    ast.Tuple,
    ast.Subscript,
    ast.Slice,
    ast.BinOp,
    ast.UnaryOp,
    ast.Compare,
    ast.operator,
    ast.unaryop,
    ast.cmpop,
)
_NAMES = ("mm", "system", "atoms", "range", "len", "abs", "min", "max", "sum", "zip")


def _python(rows: list[tuple[int, str]]) -> None:
    """Accept only lines that create OpenMM forces. Nothing else of Python is allowed."""
    first = rows[0][0]
    text = "\n".join(t for _, t in rows)
    try:
        tree = ast.parse(text)
    except SyntaxError as exc:
        where = rows[(exc.lineno or 1) - 1][0]
        raise StudyError(f"Line {where}: not complete Python. {exc.msg}.") from None

    def stop(node: ast.AST, why: str) -> StudyError:
        row = getattr(node, "lineno", 1)
        return StudyError(f"Line {rows[row - 1][0] if row else first}: {why}")

    made = {
        n.id
        for n in ast.walk(tree)
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
    }
    if clash := made & set(_NAMES):
        raise StudyError(f"Line {first}: {min(clash)} is a name that Kidepolku provides.")
    for node in ast.walk(tree):
        if not isinstance(node, _NODES):
            raise stop(node, f"{type(node).__name__} is not allowed. Only create forces.")
        if isinstance(node, ast.Name) and node.id not in made and node.id not in _NAMES:
            raise stop(node, f"{node.id!r} is unknown here. Use mm, system and atoms.")
        if isinstance(node, ast.Attribute):
            _attribute(node, stop)
    # A copy of the module under another name would escape the check of its members.
    owned = {id(n.value) for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and node.id == "mm" and id(node) not in owned:
            raise stop(
                node, "write mm only before a force, such as mm.CustomExternalForce."
            )


def _attribute(node: ast.Attribute, stop: Any) -> None:
    name = node.attr
    if name.startswith("_") or name in ("format", "format_map"):
        raise stop(node, f"{name!r} is not allowed.")
    if isinstance(node.value, ast.Name) and node.value.id == "mm":
        from ._catalogue import tools

        forces = {t.name for t in tools("OpenMM") if t.kind == "force"} - {"PythonForce"}
        if name not in forces and not re.fullmatch(r"(Discrete|Continuous)\w+", name):
            near = get_close_matches(name, forces, 1)
            hint = f" Did you mean {near[0]}?" if near else ""
            raise stop(node, f"mm.{name} is not a force that can be added here.{hint}")
    if isinstance(node.value, ast.Name) and node.value.id == "system":
        allowed = ("addForce", "getNumParticles", "getParticleMass", "getNumForces")
        if name not in allowed:
            raise stop(node, f"system.{name} is not allowed. Use system.addForce.")


def openmm_module(native: list[Native], atoms: Mapping[str, list[int]]) -> str:
    """Write native.py with one function for each stage, or for all of them."""
    rows = [
        '"""Lines of the study that go to OpenMM unchanged. Nothing here was compared."""',
        "",
        "ATOMS = {",
        *(f"    {k!r}: {v}," for k, v in atoms.items()),
        "}",
        "",
        "",
        "def add(mm, system, stage, atoms=ATOMS):",
        '    """Add the forces of one stage."""',
    ]
    for part in native:
        indent = "    "
        if part.stage:
            rows.append(f"    if stage == {part.stage!r}:")
            indent = "        "
        rows += [indent + line for line in part.lines]
    return "\n".join(rows) + "\n"
