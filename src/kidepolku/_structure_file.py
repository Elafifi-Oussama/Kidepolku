"""Read the atoms and the header of one PDB file. Nothing is chosen or repaired here."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from ._prepare import PreparationError

WATER = frozenset("HOH DOD WAT H2O SOL TIP TIP3 TIP4 TP3 SPC".split())
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
_IDENTITY = ((1.0, 0.0, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0))


@dataclass(frozen=True, slots=True)
class Atom:
    """One ATOM or HETATM row. Positions are in angstrom, as written in the file."""

    name: str
    label: str
    residue: str
    element: str
    xyz: tuple[float, float, float]
    occupancy: float | None
    b: float


@dataclass(slots=True)
class Residue:
    """All rows with one chain, number and insertion code, alternates included."""

    chain: str
    number: int
    code: str
    hetero: bool
    part: int
    atoms: list[Atom] = field(default_factory=list)

    @property
    def tag(self) -> str:
        """Return the chain, the number and the insertion code, such as A:12A."""
        return f"{self.chain}:{self.number}{self.code}"

    @property
    def names(self) -> tuple[str, ...]:
        """Return the residue names. More than one means that alternates differ in type."""
        return tuple(dict.fromkeys(a.residue for a in self.atoms))


@dataclass(frozen=True)
class Missing:
    """One residue of REMARK 465, which was in the sample but not seen."""

    name: str
    number: int
    code: str


@dataclass(frozen=True)
class Unit:
    """The first biological unit. copies counts the positions of each chain that this file
    does not hold as they are."""

    chains: tuple[str, ...]
    copies: dict[str, int]


@dataclass(frozen=True)
class Header:
    """What the records before the coordinates say. An absent record leaves its part empty."""

    title: str
    method: str
    predicted: bool
    molecules: dict[str, str]
    sequences: dict[str, list[str]]
    missing: dict[str, list[Missing]]
    unit: Unit | None
    bridges: tuple[tuple[str, str], ...]
    # Disulfides to a symmetric copy, which this file does not hold.
    outer: tuple[tuple[str, str], ...]
    modified: dict[str, str]


@dataclass(frozen=True)
class Structure:
    """One model of the file. lettered lists chains that had no letter of their own."""

    header: Header
    models: tuple[int, ...]
    model: int | None
    residues: tuple[Residue, ...]
    lettered: tuple[str, ...]


def read(data: bytes, model: int | None = None) -> Structure:
    """Read one model, the first one unless another number is given."""
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        text = data.decode("latin-1")
    lines = text.splitlines()
    if any(x.startswith(("data_", "loop_", "_atom_site")) for x in lines[:200]):
        raise PreparationError(
            "This is an mmCIF file, which cannot be read yet. Download the entry in PDB "
            "format, or search for its identifier."
        )
    starts = [i for i, x in enumerate(lines) if x.startswith("MODEL ")]
    numbers = tuple(_model(lines[i], n) for n, i in enumerate(starts, 1))
    if len(set(numbers)) != len(numbers):
        numbers = tuple(range(1, len(starts) + 1))
    begin, end = 0, len(lines)
    if starts:
        if model is not None and model not in numbers:
            raise PreparationError(f"model: this file has no model {model}.")
        place = 0 if model is None else numbers.index(model)
        model, begin = numbers[place], starts[place]
        end = starts[place + 1] if place + 1 < len(starts) else len(lines)
    else:
        model = None
    residues, lettered = _residues(lines, begin, end)
    if not residues:
        raise PreparationError("This file has no atoms in PDB format.")
    return Structure(_header(lines), numbers, model, residues, lettered)


def _model(line: str, default: int) -> int:
    digits = line[6:].split()
    return int(digits[0]) if digits and digits[0].isdigit() else default


def _residues(
    lines: list[str], begin: int, end: int
) -> tuple[tuple[Residue, ...], tuple[str, ...]]:
    """Group the rows of one model. A TER record starts a new part of the file."""
    groups: dict[tuple[int, str, str], list[Residue]] = {}
    found: list[Residue] = []
    part = 0
    for index in range(begin, end):
        line = lines[index]
        tag = line[:6]
        if tag.startswith("TER"):
            part += 1
        elif tag.startswith("ENDMDL"):
            break
        elif tag.strip() == "END":
            _nothing_follows(lines, index + 1, end)
            break
        if tag not in ("ATOM  ", "HETATM"):
            continue
        try:
            atom = _atom(line)
            number = int(line[22:26])
        except ValueError as exc:
            raise PreparationError(
                f"Line {index + 1} is no valid PDB atom row: {exc}. The columns are fixed: "
                "31-54 hold the position and 23-26 a residue number up to 9999."
            ) from exc
        key = (part, line[21], line[22:27])
        same = groups.setdefault(key, [])
        # Alternates may differ in type. Any other new name is another residue, as in
        # old files that number their waters from 1 again.
        fitting = [r for r in same if atom.residue in r.names]
        if not fitting and same and atom.label and atom.residue not in WATER:
            fitting = same[-1:]
        if not fitting:
            made = Residue(line[21], number, line[26].strip(), tag == "HETATM", part)
            same.append(made)
            found.append(made)
            fitting = [made]
        fitting[0].atoms.append(atom)
    _no_copies(found)
    return tuple(found), _letters(found)


def _nothing_follows(lines: list[str], begin: int, end: int) -> None:
    """Refuse atoms behind END. Two files joined into one would lose the second."""
    rows = sum(x.startswith(("ATOM  ", "HETATM")) for x in lines[begin:end])
    if rows:
        raise PreparationError(
            f"{rows} atoms follow the END line in line {begin}. This file holds several "
            "structures, and the reader would lose the second. Save each one in a file of its "
            "own, or remove the END line if they belong together and have their own letters."
        )


def _no_copies(residues: list[Residue]) -> None:
    """Refuse an atom that is there twice. One of the two would be lost."""
    twice = []
    for r in residues:
        names = [a.name for a in r.atoms if not a.label]
        if len(set(names)) != len(names) and r.names[0] not in WATER:
            twice.append(r)
    if twice:
        r = twice[0]
        raise PreparationError(
            f"{r.names[0]} {r.tag} has the same atom twice, and so have {len(twice) - 1} other "
            "residues. Two copies of a molecule probably share the chain letter "
            f"{r.chain.strip() or '(none)'}. Give the second copy another letter in column 22."
        )


def _letters(residues: list[Residue]) -> tuple[str, ...]:
    """Give every part without a chain letter its own one. Such files come from simulations."""
    used = {r.chain for r in residues}
    parts = dict.fromkeys(r.part for r in residues if r.chain == " " and _peptide(r))
    free = [x for x in LETTERS if x not in used]
    if len(parts) > len(free):
        raise PreparationError("Name the chains of this file. There are too many of them.")
    names = dict(zip(parts, free, strict=False))
    for r in residues:
        if r.chain == " ":
            r.chain = names.get(r.part, "_")
    return tuple(names.values())


def _peptide(residue: Residue) -> bool:
    # A lone CA in a HETATM row is a calcium ion.
    return any(a.name == "CA" for a in residue.atoms) and not (
        residue.hetero and len(residue.atoms) == 1
    )


def _atom(line: str) -> Atom:
    # wwPDB format 3.3, columns 13-78. Some programs leave out everything after column 54.
    name, residue = line[12:16].strip(), line[17:21].strip()
    if not name or not residue:
        raise ValueError("a name is missing")
    x, y, z = (float(line[i : i + 8]) for i in (30, 38, 46))
    if not all(map(math.isfinite, (x, y, z))):
        raise ValueError("a coordinate is not finite")
    share, b = line[54:60].strip(), line[60:66].strip()
    element = line[76:78].strip().upper()
    if not element.isalpha():
        element = _guess(line[12:16], residue)
    return Atom(
        name.upper(),
        line[16].strip(),
        residue.upper(),
        element,
        (x, y, z),
        float(share) if share else None,
        float(b) if b else 0.0,
    )


def _guess(columns: str, residue: str) -> str:
    """Read the element from the name. Two letters start in the first of its columns."""
    name = columns.strip().upper()
    if name == residue.upper() and len(name) <= 2:
        return name  # A single ion, such as ZN or CL.
    return next((c for c in name if c.isalpha()), "X")


def _header(lines: list[str]) -> Header:
    title = _joined(lines, "TITLE ")
    method = _joined(lines, "EXPDTA")
    sequences: dict[str, list[str]] = {}
    missing: dict[str, list[Missing]] = {}
    inner: list[tuple[str, str]] = []
    outer: list[tuple[str, str]] = []
    modified = {}
    for line in lines:
        tag = line[:6]
        if tag == "SEQRES" and len(line) > 19:
            sequences.setdefault(line[11], []).extend(line[19:70].split())
        elif tag == "MODRES":
            modified[_tag(line[16], line[18:23])] = line[24:27].strip().upper()
        elif tag == "SSBOND":
            pair = _tag(line[15], line[17:22]), _tag(line[29], line[31:36])
            same = line[59:65].strip() == line[66:72].strip()
            (inner if same else outer).append(pair)
        elif line.startswith("REMARK 465"):
            row = re.fullmatch(
                r"\s+(?:\d+\s+)?([A-Z0-9]{1,3})\s+(\S)\s*(-?\d+)([A-Za-z]?)\s*", line[10:]
            )
            if row:
                item = Missing(row[1], int(row[3]), row[4])
                missing.setdefault(row[2], []).append(item)
    return Header(
        title=title,
        method=method,
        predicted=_predicted(title, method),
        molecules=_molecules(_joined(lines, "COMPND")),
        sequences=sequences,
        missing=missing,
        unit=_unit(lines),
        bridges=tuple(inner),
        outer=tuple(outer),
        modified=modified,
    )


def _joined(lines: list[str], tag: str) -> str:
    return " ".join(" ".join(x[10:80] for x in lines if x[:6] == tag).split())


def _tag(chain: str, number: str) -> str:
    return f"{chain}:{number.strip()}"


def _predicted(title: str, method: str) -> bool:
    """Recognise a model that was computed from a sequence, whoever wrote the file."""
    if "THEORETICAL" in method.upper() or "PREDICT" in method.upper():
        return True
    said = r"\b(ALPHAFOLD|ESMFOLD|ROSETTAFOLD|COLABFOLD|OPENFOLD)\b.*\bPREDICTION\b"
    return not method and re.search(said, title.upper()) is not None


def _molecules(text: str) -> dict[str, str]:
    """Read the name of every chain from COMPND."""
    names: dict[str, str] = {}
    name = ""
    for part in text.split(";"):
        key, _, value = part.partition(":")
        if key.strip() == "MOLECULE":
            name = " ".join(value.split())
        elif key.strip() == "CHAIN":
            names |= {c.strip(): name for c in value.split(",") if c.strip()}
    return names


def _unit(lines: list[str]) -> Unit | None:
    """Read the first biological unit of REMARK 350 with the positions that it needs."""
    places: dict[str, list[tuple[tuple[float, ...], ...]]] = {}
    group: list[str] = []
    rows: list[tuple[float, ...]] = []
    units, listing = 0, False
    for line in lines:
        if not line.startswith("REMARK 350"):
            continue
        said = line[10:].strip()
        if said.startswith("BIOMOLECULE:"):
            units += 1
            if units > 1:
                break
        elif said.startswith("BIOMT"):
            listing = False
            rows.append(tuple(float(v) for v in said.split()[2:6]))
            if len(rows) == 3:
                for chain in group:
                    places.setdefault(chain, []).append(tuple(rows))
                rows = []
        elif "CHAINS:" in said or listing:
            if said.startswith("APPLY"):
                group = []
            listed = said.rpartition("CHAINS:")[2].split(",")
            group = group + [c.strip() for c in listed if c.strip()]
            listing = True
    if not places:
        return None
    copies = {c: len(found) for c, found in places.items() if found != [_IDENTITY]}
    return Unit(tuple(places), copies)
