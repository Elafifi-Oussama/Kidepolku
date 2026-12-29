"""Read 'word: value' lines with indented blocks and tables that carry their units."""

from __future__ import annotations

import math
import re
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from difflib import get_close_matches
from pathlib import Path

from .units import (
    K,
    MPa,
    Quantity,
    Unit,
    angstrom,
    bar,
    fs,
    g_per_cm3,
    g_per_mol,
    kJ_per_mol,
    mol_per_liter,
    nm,
    ps,
)


class StudyError(ValueError):
    """A study that cannot be understood, with the word to change."""


@dataclass(frozen=True)
class Block:
    """One line such as 'molecule water: 500' and the lines indented below it."""

    line: int
    word: str
    label: str
    value: str
    body: tuple[tuple[int, str], ...] = field(default=(), repr=False)

    @property
    def title(self) -> str:
        """Name the block as the researcher wrote it."""
        return f"{self.word} {self.label}".strip()

    def children(self) -> tuple[Block, ...]:
        """Read the indented lines as blocks of their own."""
        return tuple(blocks(self.body))

    def text(self) -> str:
        """Write the block again with a two-space indent for each level."""
        lines = [f"{self.title}: {self.value}".rstrip()]
        if self.body:
            margin = min(len(t) - len(t.lstrip()) for _, t in self.body)
            lines += ["  " + t[margin:] for _, t in self.body]
        return "\n".join(lines)


def number_lines(text: str) -> list[tuple[int, str]]:
    """Drop comments and empty lines and keep the original line numbers."""
    rows = []
    for number, raw in enumerate(text.splitlines(), 1):
        # A '#' inside a SMILES string is a triple bond. A comment starts after a space.
        line = re.sub(r"(^|\s)#.*$", "", raw).rstrip().expandtabs(4)
        if line.strip():
            rows.append((number, line))
    return rows


def blocks(rows: Sequence[tuple[int, str]]) -> Iterator[Block]:
    """Group rows of equal indent with everything indented further below them."""
    if not rows:
        return
    margin = len(rows[0][1]) - len(rows[0][1].lstrip())
    index = 0
    while index < len(rows):
        number, line = rows[index]
        if len(line) - len(line.lstrip()) != margin:
            raise StudyError(f"Line {number}: align this line with the one it belongs to.")
        head, colon, value = line.strip().partition(":")
        if not colon:
            raise StudyError(f"Line {number}: write 'word: value'.")
        index += 1
        start = index
        while index < len(rows):
            other = rows[index][1]
            if len(other) - len(other.lstrip()) <= margin:
                break
            index += 1
        word, _, label = " ".join(head.split()).partition(" ")
        yield Block(number, word.casefold(), label, value.strip(), tuple(rows[start:index]))


# Factors to nm, kJ/mol, degrees, e and g/mol. Harmonic terms are always k/2 (x - x0)^2.
_KCAL = 4.184
_BOHR = 0.0529177210544
UNITS: dict[str, dict[str, float]] = {
    "length": {"nm": 1.0, "A": 0.1, "Å": 0.1, "pm": 1e-3, "bohr": _BOHR},
    "energy": {"kJ/mol": 1.0, "kcal/mol": _KCAL, "K": 0.00831446261815324},
    "angle": {"deg": 1.0, "rad": 180 / math.pi},
    "charge": {"e": 1.0},
    "mass": {"g/mol": 1.0, "u": 1.0},
    "bond k": {
        "kJ/mol/nm2": 1.0,
        "kcal/mol/A2": 100 * _KCAL,
        "kcal/mol/Å2": 100 * _KCAL,
        "K/A2": 0.831446261815324,
    },
    "angle k": {
        "kJ/mol/rad2": 1.0,
        "kcal/mol/rad2": _KCAL,
        "K/rad2": 0.00831446261815324,
    },
    "count": {"": 1.0},
    "text": {"": 1.0},
}


def table(block: Block, columns: dict[str, str], leading: int = 0) -> list[dict[str, str]]:
    """Read a table whose heading names each column and its unit, in any order.

    The heading 'atoms: name element charge[e]' gives rows with these keys and values in
    the internal unit. 'leading' atom names come first in tables of bonds and angles.
    """
    names, factors = [], []
    for item in block.value.split():
        match = re.fullmatch(r"([a-z0-9]+)(?:\[([^\]]+)\])?", item)
        if not match or match[1] not in columns:
            raise StudyError(
                f"Line {block.line}: {item!r} is not a column of {block.word}. "
                f"Use {', '.join(columns)}."
            )
        kind = columns[match[1]]
        unit = match[2] or ""
        if unit not in UNITS[kind]:
            allowed = " or ".join(f"{match[1]}[{u}]" for u in UNITS[kind] if u)
            hint = f"Write {allowed}" if allowed else "This column takes no unit"
            raise StudyError(f"Line {block.line}: {item!r}. {hint}.")
        names.append(match[1])
        factors.append(None if kind in ("text", "count") else UNITS[kind][unit])
    if len(set(names)) != len(names):
        raise StudyError(f"Line {block.line}: a column appears twice.")
    rows = []
    for number, line in block.body:
        cells = line.split()
        if len(cells) != leading + len(names):
            raise StudyError(
                f"Line {number}: expected {leading + len(names)} entries, found {len(cells)}."
            )
        row = {"line": str(number)}
        row |= {f"a{i}": cells[i] for i in range(leading)}
        for name, factor, cell in zip(names, factors, cells[leading:], strict=True):
            if factor is None or cell == "fixed":
                row[name] = cell
                continue
            try:
                value = float(cell) * factor
            except ValueError:
                raise StudyError(f"Line {number}: {cell!r} is not a number.") from None
            if not math.isfinite(value):
                raise StudyError(f"Line {number}: {cell!r} is not a finite number.")
            row[name] = repr(value)
        rows.append(row)
    if not rows:
        raise StudyError(f"Line {block.line}: {block.word} has no rows.")
    return rows


WORD_UNITS: dict[str, Unit] = {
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
    "angstrom": angstrom,
    "kJ/mol": kJ_per_mol,
    "g/mol": g_per_mol,
}


def pick(value: str, choices: tuple[str, ...], key: str) -> str:
    """Match a word without regard to case, and suggest the closest one."""
    found = {c.casefold(): c for c in choices}
    if value.casefold() in found:
        return found[value.casefold()]
    near = get_close_matches(value.casefold(), found, 1, 0.5)
    hint = f" Did you mean {found[near[0]]}?" if near else ""
    raise StudyError(f"{key}: {value!r} is unknown.{hint} Choose {', '.join(choices)}.")


def quantity(text: str, unit: Unit, key: str, *, zero: bool = False) -> Quantity:
    match = re.fullmatch(r"([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?)\s*([A-Za-z]\S*)", text)
    if not match:
        raise StudyError(f"{key}: write a number and its unit, for example 1 {unit}.")
    if match[2] not in WORD_UNITS:
        raise StudyError(f"{key}: unknown unit {match[2]!r}. Use {unit}.")
    try:
        value = float(match[1]) * WORD_UNITS[match[2]]
        value.to(unit)
    except ValueError as exc:
        raise StudyError(f"{key}: {exc}") from exc
    if value.value < 0 or (value.value == 0 and not zero):
        raise StudyError(f"{key}: use a positive value.")
    return value


def whole(text: str, key: str) -> int:
    if not re.fullmatch(r"[-+]?[0-9]+", text):
        raise StudyError(f"{key}: use a whole number.")
    return int(text)


def whole_steps(text: str, dt: float, key: str) -> int:
    """Convert a time to whole steps of dt in ps."""
    exact = quantity(text, ps, key).to(ps).value / dt
    steps = round(exact)
    if steps < 1 or not math.isclose(exact, steps, rel_tol=1e-9):
        raise StudyError(f"{key}: use a whole number of timesteps.")
    return steps


def local_file(name: str, folder: Path | None, word: str) -> Path:
    """Resolve a file named in a study, relative to the folder of the study."""
    if re.match(r"[\\/]{2}", name):
        # Windows would send the reader's login to the server named in the path.
        raise StudyError(f"{word}: copy the file here first. Network paths are not read.")
    return (folder or Path()) / name
