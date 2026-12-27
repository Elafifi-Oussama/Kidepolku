"""Collect the residues of every protein chain with one place for each heavy atom."""

from __future__ import annotations

import io
import math
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from importlib import import_module

from ._amber import CAPS, PEPTIDE, STANDARD
from ._side_chains import shape
from ._structure_file import WATER, Atom, Residue, Structure

# Names of other programs for the forms of an amino acid: usual name and form.
_FORMS = {
    "HID": ("HIS", "HID"), "HSD": ("HIS", "HID"), "HIE": ("HIS", "HIE"),
    "HSE": ("HIS", "HIE"), "HIP": ("HIS", "HIP"), "HSP": ("HIS", "HIP"),
    "ASH": ("ASP", "ASH"), "GLH": ("GLU", "GLH"), "LYN": ("LYS", "LYN"),
    "CYM": ("CYS", "CYX"), "CYX": ("CYS", None), "NMA": ("NME", None), "NHE": ("NH2", None),
}  # fmt: skip
NUCLEIC = frozenset(
    "DA DC DG DT DU DI A C G U I ADE CYT GUA THY URA DA5 DA3 DC5 DC3 DG5 DG3 DT5 DT3".split()
)
BACKBONE = ("N", "CA", "C", "O")


@dataclass
class Part:
    """One residue of the protein with a single place for every heavy atom."""

    chain: str
    number: int
    code: str
    name: str
    atoms: dict[str, Atom]
    hydrogens: frozenset[str]
    given: str | None = None  # The form that the file asks for by a name such as HIE.
    source: str = ""  # The name in the file.
    label: str = ""  # The conformer that was taken.
    added: dict[str, tuple[float, float, float]] = field(default_factory=dict)

    @property
    def tag(self) -> str:
        return f"{self.chain}:{self.number}{self.code}"

    @property
    def title(self) -> str:
        return f"{self.name} {self.tag}"

    @property
    def places(self) -> dict[str, tuple[float, float, float]]:
        """Return all heavy atoms in angstrom, those of the file first."""
        return {n: a.xyz for n, a in self.atoms.items()} | self.added


def is_amino(residue: Residue) -> bool:
    if residue.names[0] in WATER or residue.names[0] in NUCLEIC:
        return False
    names = {a.name for a in residue.atoms}
    return usual_name(residue.names[0])[0] in STANDARD | CAPS or {"N", "CA", "C"} <= names


def usual_name(name: str) -> tuple[str, str | None]:
    """Return the usual name of an amino acid and the form that the name stands for."""
    if name in _FORMS:
        return _FORMS[name]
    if len(name) == 4 and name[0] in "NC":  # Amber names the ends NMET and CGLY.
        return usual_name(name[1:])
    return name, None


def protein_chains(file: Structure, label: str) -> dict[str, list[Part]]:
    """Collect the residues of every protein chain. Ligands made of amino acids stay out."""
    groups: dict[str, list[tuple[Part, bool]]] = {}
    for r in file.residues:
        if is_amino(r):
            core = not r.hetero or r.tag in file.header.modified
            groups.setdefault(r.chain, []).append((_part(r, label), core))
    found = {}
    for chain, rows in groups.items():
        pieces: list[list[tuple[Part, bool]]] = []
        for row in rows:
            if pieces and bonded(pieces[-1][-1][0], row[0]):
                pieces[-1].append(row)
            else:
                pieces.append([row])
        # A free amino acid or a peptide written as a ligand has HETATM rows only.
        kept = [p for piece in pieces if any(core for _, core in piece) for p, _ in piece]
        if len(kept) > 1:
            found[chain] = kept
    _rename(found)
    return found


def _rename(protein: Mapping[str, list[Part]]) -> None:
    """Give atoms their usual names, such as CD1 for the CD of isoleucine in CHARMM."""
    odd = [
        p
        for part in protein.values()
        for p in part
        if p.name in STANDARD | CAPS and set(p.atoms) - set(shape(p.name).places) - {"OXT"}
    ]
    app = import_module("openmm.app")
    for p in odd:
        text = "".join(atom_row(1, p, n, a.xyz, 0.0) for n, a in p.atoms.items())
        found = [a.name for a in app.PDBFile(io.StringIO(text)).topology.atoms()]
        if len(found) == len(p.atoms):
            p.atoms = dict(zip(found, p.atoms.values(), strict=True))


def _part(residue: Residue, label: str) -> Part:
    """Take one conformer. Atoms without that label come from the most occupied one."""
    order = _ranking(residue)
    if label in order:
        order = [label, *(x for x in order if x != label)]
    chosen = order[0] if order else ""
    name = next(
        (a.residue for a in residue.atoms if a.label == chosen), residue.atoms[0].residue
    )
    atoms: dict[str, Atom] = {}
    hydrogens = set()
    for want in ["", *order]:
        for a in residue.atoms:
            if a.label != want or a.residue != name:
                continue
            if a.element in ("H", "D"):
                hydrogens.add(a.name)
            else:
                atoms.setdefault(a.name, a)
    usual, form = usual_name(name)
    heavy = {
        n: atoms[n] for n in dict.fromkeys(a.name for a in residue.atoms) if n in atoms
    }
    return Part(
        residue.chain, residue.number, residue.code, usual, heavy, frozenset(hydrogens),
        form, name, chosen,
    )  # fmt: skip


def _ranking(residue: Residue) -> list[str]:
    """Order the labels by total occupancy. Types of residue compare by their mean."""
    share: dict[str, list[float]] = {}
    for a in residue.atoms:
        if a.label and a.element not in ("H", "D"):
            share.setdefault(a.label, []).append(
                1.0 if a.occupancy is None else a.occupancy
            )
    mixed = len(residue.names) > 1
    total = {x: math.fsum(v) / (len(v) if mixed else 1) for x, v in share.items()}
    return sorted(total, key=lambda x: (-round(total[x], 6), x))


def bonded(first: Part, second: Part) -> bool:
    """Report a peptide bond by distance alone. Numbers may jump and may repeat."""
    if "C" not in first.atoms or "N" not in second.atoms or first.name in ("NME", "NH2"):
        return False
    return math.dist(first.atoms["C"].xyz, second.atoms["N"].xyz) < 10 * PEPTIDE


def near_pairs(
    first: Sequence[tuple[float, float, float]],
    second: Sequence[tuple[float, float, float]],
    reach: float,
) -> Iterator[tuple[int, int, float]]:
    """Yield pairs of points that are closer than reach, with their distance."""
    cells: dict[tuple[int, ...], list[int]] = {}
    for j, q in enumerate(second):
        cells.setdefault(tuple(math.floor(v / reach) for v in q), []).append(j)
    steps = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    for i, p in enumerate(first):
        x, y, z = (math.floor(v / reach) for v in p)
        for a, b, c in steps:
            for j in cells.get((x + a, y + b, z + c), ()):
                distance = math.dist(p, second[j])
                if distance < reach:
                    yield i, j, distance


def count_of(number: int, word: str) -> str:
    return f"{number} {word}" if number == 1 else f"{number} {word}s"


def name_all(parts: Iterable[Part]) -> str:
    return ", ".join(p.title for p in parts)


def range_of(parts: Iterable[Part], chain: Sequence[Part]) -> str:
    """Write neighbours in the chain as one range, such as A:73-76."""
    place = {id(p): i for i, p in enumerate(chain)}
    runs: list[list[Part]] = []
    for p in parts:
        if runs and place[id(p)] == place[id(runs[-1][-1])] + 1:
            runs[-1].append(p)
        else:
            runs.append([p])
    return ", ".join(
        r[0].tag if len(r) == 1 else f"{r[0].tag}-{r[-1].number}{r[-1].code}" for r in runs
    )


def chains_text(parts: Iterable[str]) -> str:
    names = list(parts)
    return f"chain {names[0]}" if len(names) == 1 else f"chains {', '.join(names)}"


def atom_row(
    serial: int, p: Part, name: str, xyz: tuple[float, float, float], b: float
) -> str:
    shown = name if len(name) == 4 else f" {name}"
    x, y, z = xyz
    return (
        f"ATOM  {serial:5} {shown:<4} {p.name:>3} {p.chain}{p.number:4}{p.code or ' '}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{min(b, 999.99):6.2f}          {name[0]:>2}\n"
    )
