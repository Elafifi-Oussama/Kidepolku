"""Prepare a deposited protein for ff14SB, with every decision visible.

Chains, conformers, protons and missing side chain atoms are decided here. What cannot be
decided from the file alone is named as a problem and never guessed. Original heavy atoms
keep their places.
"""

from __future__ import annotations

import io
import math
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from importlib import import_module
from importlib.metadata import version
from typing import Any

from ._amber import CAPS, FORCE_FIELD, PEPTIDE, STANDARD, parameters
from ._pack import extent
from ._prepare import PreparationError, Prepared, record
from ._prepare_protein import seeded_preparation
from ._side_chains import build, handed, missing, second_oxygen, shape
from ._structure_file import WATER, Atom, Header, Missing, Residue, Structure, read

LIMIT = 12 * 1024**2
MAX_ATOMS = 99_999  # Five columns hold the atom number.
BACKBONE = ("N", "CA", "C", "O")
# Sulfur atoms of two cysteines closer than this are bonded. Without a bond they stay
# beyond 0.33 nm.
SULFUR = 0.25
# OpenMM bonds two sulfur atoms up to this distance when it reads a file.
_READ_SULFUR = 0.3
SETTINGS = (
    "model", "chains", "altloc", "ph", "rebuild_missing", "replace_modified", "disulfides",
)  # fmt: skip
# Names of other programs for the forms of an amino acid: usual name and form.
_FORMS = {
    "HID": ("HIS", "HID"), "HSD": ("HIS", "HID"), "HIE": ("HIS", "HIE"),
    "HSE": ("HIS", "HIE"), "HIP": ("HIS", "HIP"), "HSP": ("HIS", "HIP"),
    "ASH": ("ASP", "ASH"), "GLH": ("GLU", "GLH"), "LYN": ("LYS", "LYN"),
    "CYM": ("CYS", "CYX"), "CYX": ("CYS", None), "NMA": ("NME", None), "NHE": ("NH2", None),
}  # fmt: skip
_NUCLEIC = frozenset(
    "DA DC DG DT DU DI A C G U I ADE CYT GUA THY URA DA5 DA3 DC5 DC3 DG5 DG3 DT5 DT3".split()
)
_METALS = frozenset(
    "LI NA K RB CS MG CA SR BA MN FE CO NI CU ZN CD HG AL GA PB PT PD AG AU MO W V CR".split()
)
_USUAL = {"ASP": "ASP", "GLU": "GLU", "LYS": "LYS", "CYS": "CYS"}
_LONG = {
    "ASH": "neutral aspartic acid", "GLH": "neutral glutamic acid", "LYN": "neutral lysine",
    "CYM": "negative cysteine", "HID": "proton on ND1", "HIE": "proton on NE2",
    "HIP": "protons on both nitrogens, charge +1",
}  # fmt: skip


@dataclass
class _Part:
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


class _Review:
    """Collect the options, changes and problems of one preparation."""

    def __init__(self, asked: Mapping[str, Any]) -> None:
        unknown = [k for k in asked if k not in SETTINGS]
        if unknown:
            raise PreparationError(
                f"{unknown[0]}: a protein has no such setting. Use {', '.join(SETTINGS)}."
            )
        self.asked = {k: v for k, v in asked.items() if v is not None}
        self.options: list[dict[str, Any]] = []
        self.choices: dict[str, Any] = {}
        self.changes: list[dict[str, Any]] = []
        self.problems: list[dict[str, str]] = []

    def option(
        self,
        setting: str,
        kind: str,
        label: str,
        help: str,
        values: list[Any],
        default: Any,
    ) -> Any:
        """Offer a setting and return its value after checking what was asked for."""
        value = default
        if setting in self.asked:
            value = _checked(setting, kind, values, self.asked[setting])
        self.choices[setting] = value
        self.options.append(
            dict(
                setting=setting,
                type=kind,
                label=label,
                help=help,
                values=values,
                value=value,
            )
        )
        return value

    def change(
        self, what: str, subject: str, reason: str, setting: str | None = None, by: str = ""
    ) -> None:
        by = by or ("researcher" if setting in self.asked else "program")
        self.changes.append(
            dict(what=what, subject=subject, reason=reason, by=by, setting=setting)
        )

    def error(self, message: str, fix: str) -> None:
        self.problems.append(dict(severity="error", message=message, fix=fix))

    def warn(self, message: str, fix: str) -> None:
        self.problems.append(dict(severity="warning", message=message, fix=fix))

    @property
    def failed(self) -> bool:
        return any(p["severity"] == "error" for p in self.problems)


def _checked(setting: str, kind: str, values: list[Any], asked: Any) -> Any:
    if kind == "yes":
        if type(asked) is not bool:
            raise PreparationError(f"{setting}: write true or false.")
        return asked
    if kind == "number":
        low, high = values[:2]
        if (
            isinstance(asked, bool)
            or not isinstance(asked, (int, float))
            or not low <= asked <= high
        ):
            raise PreparationError(f"{setting}: give a number from {low} to {high}.")
        return asked
    known = [v[0] for v in values]
    listed = ", ".join(map(str, known[:20]))
    if kind == "one":
        for value in known:
            if str(value) == str(asked):
                return value
        raise PreparationError(f"{setting}: choose one of {listed}.")
    if not isinstance(asked, (list, tuple)) or any(a not in known for a in asked):
        raise PreparationError(f"{setting}: give a list from {listed or 'nothing'}.")
    return [v for v in known if v in asked]


def review(
    data: bytes,
    suffix: str,
    name: str,
    source: dict[str, Any],
    choices: dict[str, Any],
) -> Prepared:
    """Prepare one PDB file. Problems come back in the record instead of as an exception."""
    if len(data) > LIMIT:
        raise PreparationError(f"Files up to {LIMIT // 1024**2} MiB can be prepared.")
    try:
        import_module("openmm.app")
        import_module("pdbfixer")
    except ImportError as exc:
        raise PreparationError(
            "Proteins are prepared with OpenMM and PDBFixer. Install them with: "
            "python -m pip install 'kidepolku[openmm]'"
        ) from exc
    notes = _Review(choices)
    file = _model(data, notes)
    protein = _protein(file, "highest")
    if not protein:
        raise PreparationError(_nothing(file))
    kept = _chains(file, protein, notes)
    parts = {c: protein[c] for c in kept}
    label = _conformers(file, protein, parts, notes)
    if label != "highest":
        protein = _protein(file, label)
        parts = {c: protein[c] for c in kept if c in protein}
    _list_conformers(file, parts, label, notes)
    ph = notes.option(
        "ph",
        "number",
        "pH",
        "Sets which acids and bases carry a proton, from the usual pKa of each amino acid. "
        "No pKa is calculated for this structure, and no side chain is flipped.",
        [0, 14, 0.1],
        7.0,
    )
    rebuild = notes.option(
        "rebuild_missing",
        "yes",
        "Build missing side chain atoms",
        "Adds the side chain atoms that were not seen in the experiment. Loops are not built.",
        [],
        True,
    )
    _modified(file, parts, protein, notes)
    _list_removed(file, protein, parts, notes)
    _check_chains(file, protein, parts, notes)
    bridges = _disulfides(file.header, protein, parts, notes)
    _complete(parts, rebuild, notes)
    _check_places(parts, bridges, notes)
    predicted = file.header.predicted or source["origin"] == "predicted"
    if predicted:
        source = source | {"origin": "predicted"}
        _confidence(parts, notes)
    files = {f"{name}.original{suffix}": data}
    molecules: list[dict[str, Any]] = []
    deposited = sum(len(r.atoms) for r in file.residues)
    heavy = sum(len(p.atoms) for part in parts.values() for p in part)
    atoms = dict(deposited=deposited, kept=heavy)
    size = _size(parts)
    if not notes.failed:
        made = _finish(parts, bridges, ph, predicted, name, notes)
        if made is not None:
            pdb, molecule, counts, size = made
            files[f"{name}.prepared.pdb"] = pdb
            molecules = [molecule]
            atoms |= counts
    _list_ends(file, parts, notes)
    title = file.header.title or f"{name}, {_chains_text(parts)}"
    return Prepared(
        record(
            name=name,
            kind="protein",
            title=title,
            source=source,
            atoms=atoms,
            changes=notes.changes,
            options=notes.options,
            choices=notes.choices,
            problems=notes.problems,
            molecules=molecules,
            extent_nm=size,
            files=files,
            tools=_tools(),
        ),
        files,
    )


def _tools() -> dict[str, str]:
    found = {t: version(t) for t in ("openmm", "pdbfixer")}
    return found | {"force field": FORCE_FIELD}


def _size(parts: Mapping[str, list[_Part]]) -> float:
    points = [
        (x / 10, y / 10, z / 10)
        for part in parts.values()
        for p in part
        for x, y, z in p.places.values()
    ]
    return extent(points)


# Choosing a model, chains and conformers.


def _model(data: bytes, notes: _Review) -> Structure:
    asked = notes.asked.get("model")
    file = read(data)
    if len(file.models) < 2:
        return file
    count = len(file.models)
    model = notes.option(
        "model",
        "one",
        "Model",
        "The file holds several models of the same molecule. One of them is simulated.",
        [[m, f"model {m}"] for m in file.models],
        file.models[0],
    )
    notes.change(
        "chosen",
        f"model {model} of {count}",
        "One model is one starting structure. The others are left out.",
        "model",
    )
    if "NMR" not in file.header.method.upper():
        notes.warn(
            f"This file has {count} models, but does not say that it comes from NMR. In a "
            "file of a biological assembly each model is another copy of the molecule.",
            "Look at the models first. For an assembly take the entry itself.",
        )
    return file if asked is None or model == file.model else read(data, model)


def _nothing(file: Structure) -> str:
    names = Counter(r.names[0] for r in file.residues if r.names[0] not in WATER)
    if any(n in _NUCLEIC for n in names):
        return (
            "This file has no protein chain, only nucleic acids. They cannot be prepared "
            "yet. Choose an entry with a protein."
        )
    shown = ", ".join(n for n, _ in names.most_common(5)) or "water only"
    return f"This file has no protein chain. It holds {shown}. Choose an entry with one."


def _amino(residue: Residue) -> bool:
    if residue.names[0] in WATER or residue.names[0] in _NUCLEIC:
        return False
    names = {a.name for a in residue.atoms}
    return _usual(residue.names[0])[0] in STANDARD | CAPS or {"N", "CA", "C"} <= names


def _usual(name: str) -> tuple[str, str | None]:
    """Return the usual name of an amino acid and the form that the name stands for."""
    if name in _FORMS:
        return _FORMS[name]
    if len(name) == 4 and name[0] in "NC":  # Amber names the ends NMET and CGLY.
        return _usual(name[1:])
    return name, None


def _protein(file: Structure, label: str) -> dict[str, list[_Part]]:
    """Collect the residues of every protein chain. Ligands made of amino acids stay out."""
    groups: dict[str, list[tuple[_Part, bool]]] = {}
    for r in file.residues:
        if _amino(r):
            core = not r.hetero or r.tag in file.header.modified
            groups.setdefault(r.chain, []).append((_part(r, label), core))
    found = {}
    for chain, rows in groups.items():
        pieces: list[list[tuple[_Part, bool]]] = []
        for row in rows:
            if pieces and _bonded(pieces[-1][-1][0], row[0]):
                pieces[-1].append(row)
            else:
                pieces.append([row])
        # A free amino acid or a peptide written as a ligand has HETATM rows only.
        kept = [p for piece in pieces if any(core for _, core in piece) for p, _ in piece]
        if len(kept) > 1:
            found[chain] = kept
    _rename(found)
    return found


def _rename(protein: Mapping[str, list[_Part]]) -> None:
    """Give atoms their usual names, such as CD1 for the CD of isoleucine in CHARMM."""
    odd = [
        p
        for part in protein.values()
        for p in part
        if p.name in STANDARD | CAPS and set(p.atoms) - set(shape(p.name).places) - {"OXT"}
    ]
    app = import_module("openmm.app")
    for p in odd:
        text = "".join(_row(1, p, n, a.xyz, 0.0) for n, a in p.atoms.items())
        found = [a.name for a in app.PDBFile(io.StringIO(text)).topology.atoms()]
        if len(found) == len(p.atoms):
            p.atoms = dict(zip(found, p.atoms.values(), strict=True))


def _part(residue: Residue, label: str) -> _Part:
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
    usual, form = _usual(name)
    heavy = {
        n: atoms[n] for n in dict.fromkeys(a.name for a in residue.atoms) if n in atoms
    }
    return _Part(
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


def _bonded(first: _Part, second: _Part) -> bool:
    """Report a peptide bond by distance alone. Numbers may jump and may repeat."""
    if "C" not in first.atoms or "N" not in second.atoms or first.name in ("NME", "NH2"):
        return False
    return math.dist(first.atoms["C"].xyz, second.atoms["N"].xyz) < 10 * PEPTIDE


def _chains(
    file: Structure, protein: Mapping[str, list[_Part]], notes: _Review
) -> list[str]:
    """Offer the protein chains. The first biological unit is the default if it is here."""
    unit = file.header.unit
    default = list(protein)
    copies: dict[str, int] = {}
    if unit is not None:
        copies = {c: n for c, n in unit.copies.items() if c in protein}
        if not copies:
            default = [c for c in protein if c in unit.chains] or default
    names = file.header.molecules
    values = []
    for c, part in protein.items():
        called = f"{names[c]}, " if names.get(c) else ""
        values.append([c, f"{c}: {called}{len(part)} residues"])
    kept: list[str] = notes.option(
        "chains",
        "many",
        "Protein chains",
        "The default is the biological unit that the authors describe, if this file has it.",
        values,
        default,
    )
    if not kept:
        raise PreparationError("chains: keep at least one chain.")
    if file.lettered:
        notes.change(
            "assigned",
            f"chain letters {', '.join(file.lettered)}",
            "The file names no chains. Each part that ends with a TER line got a letter.",
        )
    for c in kept:
        if copies.get(c, 0) > 1:
            text = f"has {copies[c]} copies of chain {c}, but this file has one"
        elif c in copies:
            text = f"has chain {c} at a symmetric place"
        else:
            continue
        notes.warn(
            f"The biological unit of this entry {text}. The symmetric copies are missing.",
            "Results that depend on contacts between the copies need the whole assembly. "
            "Files with symmetric copies cannot be prepared yet.",
        )
    return kept


def _split(file: Structure, parts: Mapping[str, list[_Part]]) -> list[Residue]:
    kept = {p.tag for part in parts.values() for p in part}
    return [
        r
        for r in file.residues
        if r.tag in kept and _amino(r) and any(a.label for a in r.atoms)
    ]


def _conformers(
    file: Structure,
    protein: Mapping[str, list[_Part]],
    parts: Mapping[str, list[_Part]],
    notes: _Review,
) -> str:
    """Offer the alternate positions if the kept chains have any."""
    if not _split(file, parts):
        return "highest"
    # Labels of other chains stay valid, so a choice survives a change of the chains.
    labels = sorted({a.label for r in _split(file, protein) for a in r.atoms if a.label})
    found: str = notes.option(
        "altloc",
        "one",
        "Alternate positions",
        "Some atoms were seen at several places. Every residue takes one of them.",
        [["highest", "The most occupied one of each residue"]]
        + [[x, f"Conformer {x} where it exists"] for x in labels],
        "highest",
    )
    return found


def _list_conformers(
    file: Structure, parts: Mapping[str, list[_Part]], label: str, notes: _Review
) -> None:
    split = {r.tag: r for r in _split(file, parts)}
    chosen: dict[str, list[_Part]] = {}
    dropped = 0
    for part in parts.values():
        for p in part:
            if p.tag in split:
                chosen.setdefault(p.label, []).append(p)
                heavy = [a for a in split[p.tag].atoms if a.element not in ("H", "D")]
                dropped += len(heavy) - len(p.atoms)
    why = (
        "It has the highest occupancy in these residues"
        if label == "highest"
        else f"You asked for {label}. Residues without it take their most occupied one"
    )
    for x, found in sorted(chosen.items()):
        notes.change(
            "chosen",
            f"conformer {x} of {_count(len(found), 'residue')}",
            f"{why}: {_listed(found)}.",
            "altloc",
        )
    if dropped:
        notes.change(
            "removed",
            f"{_count(dropped, 'atom')} of other conformers",
            "An atom can only be at one place when the simulation starts.",
            "altloc",
        )


# What the file has beside the kept protein.


def _list_removed(
    file: Structure,
    protein: Mapping[str, list[_Part]],
    parts: Mapping[str, list[_Part]],
    notes: _Review,
) -> None:
    kept = {p.tag for part in parts.values() for p in part}
    chained = {p.tag for part in protein.values() for p in part}
    water = 0
    ions: list[Residue] = []
    ligands: list[Residue] = []
    bases: dict[str, list[str]] = {}
    for r in file.residues:
        heavy = [a for a in r.atoms if a.element not in ("H", "D")]
        if r.names[0] in WATER:
            water += 1
        elif _amino(r) and r.tag in chained:
            continue
        elif r.names[0] in _NUCLEIC or any(a.name in ("C1'", "C1*") for a in heavy[:20]):
            bases.setdefault(r.chain, []).append(r.names[0])
        else:
            (ions if len({a.name for a in heavy}) == 1 else ligands).append(r)
    for c, part in protein.items():
        if c not in parts:
            notes.change(
                "removed",
                f"chain {c} with {_count(len(part), 'residue')}",
                file.header.molecules.get(c, "") or "It is not among the kept chains.",
                "chains",
            )
    if water:
        notes.change(
            "removed",
            _count(water, "water"),
            "New water is added around the protein. Waters inside it start empty.",
        )
    for word, found in (("ion", ions), ("ligand", ligands)):
        if found:
            notes.change(
                "removed",
                f"{_count(len(found), word)}: {_tally(found)}",
                f"Only the protein is simulated yet. Removed: {_names(found)}.",
            )
    for c, names in bases.items():
        notes.change(
            "removed",
            f"chain {c} with {_count(len(names), 'nucleotide')}",
            f"Nucleic acids cannot be simulated yet. Removed: {' '.join(names)}.",
        )
    hydrogens = Counter(
        n for part in parts.values() for p in part for n in sorted(p.hydrogens)
    )
    if hydrogens:
        listed = ", ".join(f"{n} {k}" for n, k in hydrogens.most_common())
        notes.change(
            "removed",
            _count(hydrogens.total(), "deposited hydrogen"),
            f"All hydrogens are placed again for the chosen pH. Removed: {listed}.",
        )
    _list_holds([*ions, *ligands], parts, notes)
    _list_occupancies([p for part in parts.values() for p in part if p.tag in kept], notes)


def _tally(residues: Iterable[Residue]) -> str:
    found = Counter(r.names[0] for r in residues)
    return ", ".join(f"{k} {n}" if k > 1 else n for n, k in found.items())


def _names(residues: Iterable[Residue]) -> str:
    return ", ".join(f"{r.names[0]} {r.tag}" for r in residues)


def _list_holds(
    removed: Sequence[Residue], parts: Mapping[str, list[_Part]], notes: _Review
) -> None:
    """Warn about ions held by the protein and groups bonded to it."""
    outer = [(r, a) for r in removed for a in r.atoms if a.element not in ("H", "D")]
    inner = [(p, n, a) for part in parts.values() for p in part for n, a in p.atoms.items()]
    held: dict[int, tuple[Residue, dict[str, None], bool]] = {}
    for i, j, distance in _near([a.xyz for _, a in outer], [a.xyz for *_, a in inner], 3.0):
        r, a = outer[i]
        p, _, b = inner[j]
        metal = a.element in _METALS
        reach = 3.0 if metal else 2.2 if a.element == b.element == "S" else 2.0
        if distance < reach:
            held.setdefault(id(r), (r, {}, metal))[1][p.title] = None
    for r, places, metal in held.values():
        named = f"{r.names[0]} {r.tag}"
        listed = ", ".join(places)
        if metal:
            notes.warn(
                f"The ion {named} was removed, but {listed} held it.",
                "Do not trust results near this site. Its shape and its protons depend on "
                "the ion. Proteins with metal ions cannot be prepared yet.",
            )
        else:
            notes.warn(
                f"{named} was bonded to {listed} and was removed.",
                "The amino acid is simulated in its plain form. Do not trust results near "
                "this place if the group matters there.",
            )


def _list_occupancies(parts: Sequence[_Part], notes: _Review) -> None:
    """Report atoms that were seen in a part of the crystal, or not at all."""
    single = [(p, n, a) for p in parts for n, a in p.atoms.items() if not a.label]
    shares = [a.occupancy for *_, a in single]
    if single and not any(shares):
        notes.warn(
            "The file gives no occupancies, so nobody can tell which atoms were not seen.",
            "This is usual for files from modelling programs.",
        )
        return
    some = [x for x in single if x[2].occupancy and x[2].occupancy < 1]
    none = [x for x in single if x[2].occupancy == 0]
    for found, word in ((some, "partial"), (none, "zero")):
        if found:
            listed: dict[str, list[str]] = {}
            for p, n, a in found:
                listed.setdefault(p.title, []).append(f"{n} {a.occupancy:g}")
            notes.change(
                "kept",
                f"{_count(len(found), 'atom')} with {word} occupancy",
                "Each is simulated as fully present. "
                + "; ".join(f"{k}: {', '.join(v)}" for k, v in listed.items()),
            )
    if none:
        titles = dict.fromkeys(p.title for p, *_ in none)
        notes.warn(
            f"{_count(len(none), 'atom')} have zero occupancy: the authors placed them "
            f"without seeing them. They belong to {', '.join(titles)}.",
            "Their start is a guess. Side chains find their place in the simulation, a "
            "backbone may not.",
        )


# Modified residues, gaps and bonds.


def _standard(p: _Part, header: Header) -> str | None:
    """Return the amino acid that can replace a modified residue without mirroring it."""
    known = import_module("pdbfixer.pdbfixer").substitutions
    name = header.modified.get(p.tag) or known.get(p.source)
    if name not in STANDARD or not set(BACKBONE) <= set(p.atoms):
        return None
    np = import_module("numpy")
    if name != "GLY" and handed(np, name, {n: np.array(v) for n, v in p.places.items()}):
        return None
    return str(name)


def _modified(
    file: Structure,
    parts: Mapping[str, list[_Part]],
    protein: Mapping[str, list[_Part]],
    notes: _Review,
) -> None:
    odd = [p for part in parts.values() for p in part if p.name not in STANDARD | CAPS]
    fitting = {p.tag: name for p in odd if (name := _standard(p, file.header))}
    replace = bool(fitting) and notes.option(
        "replace_modified",
        "yes",
        "Replace modified residues",
        "ff14SB describes the usual amino acids only. A modified residue can be replaced by "
        "the one that it was made from.",
        [],
        False,
    )
    groups: dict[tuple[str, str], list[_Part]] = {}
    for p in odd:
        groups.setdefault((p.name, fitting.get(p.tag, "")), []).append(p)
    for (old, new), found in groups.items():
        listed = _listed(found)
        if not new:
            notes.error(
                f"{listed}: ff14SB has no parameters for this residue, and no usual amino "
                "acid can take its place.",
                "Choose chains without it, or another entry of this protein.",
            )
        elif not replace:
            notes.error(
                f"{listed}: ff14SB has no parameters for modified residues.",
                f"Turn on 'Replace modified residues' to simulate {new} instead of {old}. "
                "If the modification matters for your question, use another force field.",
            )
        else:
            lost: Counter[str] = Counter()
            for p in found:
                gone = [n for n in p.atoms if n not in shape(new).places and n != "OXT"]
                lost.update(gone)
                p.name = new
                p.atoms = {n: a for n, a in p.atoms.items() if n not in gone}
            away = ", ".join(lost) or "nothing"
            notes.change(
                "chosen",
                f"{len(found)} {old} become {new}",
                f"{', '.join(p.tag for p in found)}. Removed from each: {away}. What {new} "
                "needs instead is built like missing side chain atoms.",
                "replace_modified",
            )


def _trim(header: Header, chain: str, part: list[_Part], notes: _Review) -> None:
    """Drop one residue at an end whose backbone was not seen completely."""
    for end in (0, -1):
        p = part[end]
        lack = [n for n in BACKBONE if n not in p.atoms]
        if p.name in CAPS or not lack or len(part) < 4 or set(p.atoms) == {"CA"}:
            continue
        del part[end]
        header.missing.setdefault(chain, []).append(Missing(p.source, p.number, p.code))
        notes.change(
            "removed",
            f"{p.title} at the end of chain {chain}",
            f"Its backbone was not seen completely. It lacks {', '.join(lack)}.",
        )


def _check_chains(
    file: Structure,
    protein: Mapping[str, list[_Part]],
    parts: Mapping[str, list[_Part]],
    notes: _Review,
) -> None:
    """Name every gap. A chain without faults is offered instead, if there is one."""
    for c, part in parts.items():
        _trim(file.header, c, part, notes)
    faults = {c: _faults(file.header, c, part) for c, part in protein.items()}
    whole = [
        c
        for c, found in faults.items()
        if not found and all(p.name in STANDARD | CAPS for p in protein[c])
    ]
    fix = (
        f"Keep only {_chains_text(whole)}, which is complete."
        if len(whole) == 1
        else f"Keep only {_chains_text(whole)}, which are complete."
        if whole
        else "Loops and backbones cannot be built yet. Take another entry of this protein, "
        "or its predicted model from the AlphaFold DB."
    )
    for c in parts:
        for text in faults[c]:
            notes.error(text, fix)


def _faults(header: Header, chain: str, part: Sequence[_Part]) -> list[str]:
    if all(set(p.atoms) == {"CA"} for p in part):
        return [f"Chain {chain} holds C-alpha atoms only."]
    found = []
    twice = [t for t, n in Counter(p.tag for p in part).items() if n > 1]
    if twice:
        found.append(
            f"Chain {chain} has {_count(len(twice), 'residue number')} twice, such as "
            f"{twice[0]}. Two molecules seem to share this letter."
        )
    lacking = {
        p.tag: [n for n in BACKBONE if n not in p.atoms] for p in part if p.name not in CAPS
    }
    broken = [f"{p.title} lacks {', '.join(v)}" for p in part if (v := lacking.get(p.tag))]
    if broken:
        found.append(f"The backbone of chain {chain} is broken: {'; '.join(broken)}.")
    for a, b in zip(part, part[1:], strict=False):
        if _bonded(a, b) or "C" not in a.atoms or "N" not in b.atoms:
            continue
        distance = math.dist(a.atoms["C"].xyz, b.atoms["N"].xyz) / 10
        ends = (a.number, a.code), (b.number, b.code)
        gone = [
            m
            for m in header.missing.get(chain, ())
            if ends[0] < (m.number, m.code) < ends[1]
        ]
        if gone:
            why = f"{_count(len(gone), 'residue')} not seen: " + " ".join(
                m.name for m in gone
            )
        elif b.number - a.number > 1:
            why = f"the numbers leave room for {_count(b.number - a.number - 1, 'residue')}"
        else:
            why = "the file does not say what is missing"
        found.append(
            f"Chain {chain} has a gap between {a.title} and {b.title}, {why}. "
            f"C and N are {distance:.2f} nm apart."
        )
    return found


def _disulfides(
    header: Header,
    protein: Mapping[str, list[_Part]],
    parts: Mapping[str, list[_Part]],
    notes: _Review,
) -> list[tuple[str, str]]:
    """Offer every bond between two cysteines, from SSBOND and from the distance."""
    sulfur = {
        p.tag: p.atoms["SG"].xyz
        for part in protein.values()
        for p in part
        if p.name == "CYS" and "SG" in p.atoms
    }
    kept = {p.tag for part in parts.values() for p in part}
    tags = list(sulfur)
    points = list(sulfur.values())
    listed = {frozenset(b) for b in header.bridges}
    found: dict[frozenset[str], float] = {
        frozenset((tags[i], tags[j])): d / 10
        for i, j, d in _near(points, points, 10 * SULFUR)
        if i < j
    }
    for pair in header.bridges:
        if pair[0] in sulfur and pair[1] in sulfur and set(pair) & kept:
            distance = math.dist(sulfur[pair[0]], sulfur[pair[1]]) / 10
            if distance < _READ_SULFUR:
                found.setdefault(frozenset(pair), distance)
            else:
                notes.warn(
                    f"The file lists a disulfide {pair[0]}-{pair[1]}, but the sulfur atoms "
                    f"are {distance:.2f} nm apart. No bond is made.",
                    "Look at these residues. Another conformer may have the bond.",
                )
    offered: dict[str, tuple[str, str]] = {}
    lengths: dict[str, float] = {}
    used: set[str] = set()
    for pair_set, distance in sorted(found.items(), key=lambda x: (x[1], sorted(x[0]))):
        first, second = sorted(pair_set, key=tags.index)
        if pair_set & used or not pair_set & kept:
            continue
        used |= pair_set
        if pair_set <= kept:
            offered[f"{first}-{second}"] = (first, second)
            lengths[f"{first}-{second}"] = distance
        else:
            here, there = (first, second) if first in kept else (second, first)
            notes.warn(
                f"CYS {here} is bonded to CYS {there}, whose chain is not kept. It gets a "
                "hydrogen instead.",
                "Keep both chains to keep this disulfide.",
            )
    for pair in header.outer:
        for tag in set(pair) & kept:
            notes.warn(
                f"CYS {tag} is bonded to a symmetric copy that this file does not hold. It "
                "gets a hydrogen instead.",
                "Results near this residue differ from the real assembly.",
            )
    if not offered:
        return []
    order = sorted(offered, key=lambda x: tags.index(offered[x][0]))
    asked = notes.asked.get("disulfides")
    if isinstance(asked, (list, tuple)):
        # Bonds of chains that are no longer kept may still come from the page.
        gone = set(protein) - set(parts)
        notes.asked["disulfides"] = [
            x for x in asked if not {t.partition(":")[0] for t in str(x).split("-")} & gone
        ]
    bonds: list[str] = notes.option(
        "disulfides",
        "many",
        "Disulfide bonds",
        "Found from the records of the file and from sulfur atoms within 0.25 nm.",
        [
            [x, f"CYS {offered[x][0]} - CYS {offered[x][1]}, {lengths[x]:.3f} nm"]
            for x in order
        ],
        order,
    )
    for x in order:
        first, second = offered[x]
        said = frozenset(offered[x]) in listed
        by = "" if "disulfides" in notes.asked else "source" if said else "program"
        if x in bonds:
            notes.change(
                "kept",
                f"disulfide CYS {first} - CYS {second}",
                f"The sulfur atoms are {lengths[x]:.3f} nm apart"
                + (" and SSBOND lists the bond." if said else ". SSBOND does not list it."),
                "disulfides",
                by,
            )
        else:
            notes.change(
                "removed",
                f"disulfide CYS {first} - CYS {second}",
                "Both cysteines get a hydrogen on their sulfur.",
                "disulfides",
            )
            notes.warn(
                f"CYS {first} and CYS {second} are not bonded, but their sulfur atoms are "
                f"{lengths[x]:.3f} nm apart.",
                "Without the bond they repel each other strongly. Minimize the energy first "
                "and let the protein relax before you measure anything.",
            )
    return [offered[x] for x in bonds]


def _complete(parts: Mapping[str, list[_Part]], rebuild: bool, notes: _Review) -> None:
    """Build missing side chain atoms and the second oxygen at the end of each chain."""
    np = import_module("numpy")
    lacking: list[tuple[_Part, list[str]]] = []
    for part in parts.values():
        for p in part:
            if p.name not in STANDARD | CAPS or (
                p.name not in CAPS and not set(BACKBONE) <= set(p.atoms)
            ):
                continue  # Already named as a problem.
            odd = set(p.atoms) - set(shape(p.name).places)
            odd -= {"OXT"} if p is part[-1] else set()
            if odd:
                notes.error(
                    f"{p.title} has atoms that this amino acid does not have: "
                    f"{', '.join(sorted(odd))}.",
                    "Correct the names in the file, or remove these atoms.",
                )
            gone = missing(p.name, list(p.atoms))
            if gone and p.name in CAPS:
                notes.error(
                    f"{p.title} lacks {', '.join(gone)}.", "Complete this cap in the file."
                )
            elif gone:
                lacking.append((p, gone))
    count = sum(len(gone) for _, gone in lacking)
    listed = "; ".join(f"{p.title}: {', '.join(gone)}" for p, gone in lacking)
    if lacking and not rebuild:
        notes.error(
            f"{_count(count, 'side chain atom')} missing: {listed}.",
            "Turn on 'Build missing side chain atoms'. ff14SB needs every atom.",
        )
    elif lacking:
        notes.change(
            "added",
            f"{_count(count, 'side chain atom')} in {_count(len(lacking), 'residue')}",
            f"Not in the file: {listed}. They are placed without overlaps and relaxed. "
            "Their real place is unknown.",
            "rebuild_missing",
        )
    if notes.failed:
        return
    every = {
        id(p): np.array(list(p.places.values())) / 10
        for part in parts.values()
        for p in part
    }
    for p, _ in lacking:
        own = {n: np.array(x) / 10 for n, x in p.places.items()}
        others = np.concatenate([x for k, x in every.items() if k != id(p)])
        for n, x in build(np, p.name, own, others).items():
            p.added[n] = _place(10 * x)
        every[id(p)] = np.array(list(p.places.values())) / 10
    for part in parts.values():
        last = part[-1]
        if last.name not in CAPS and "OXT" not in last.atoms:
            own = {n: np.array(x) for n, x in last.places.items()}
            last.added["OXT"] = _place(second_oxygen(np, own))
            notes.change(
                "added",
                f"the second oxygen OXT of {last.title}",
                f"Chain {last.chain} ends here as a carboxylate.",
            )


def _place(point: Any) -> tuple[float, float, float]:
    x, y, z = (float(v) for v in point)
    return x, y, z


def _check_places(
    parts: Mapping[str, list[_Part]], bridges: Sequence[tuple[str, str]], notes: _Review
) -> None:
    """Find atoms at the same place, bonds that ff14SB lacks and strong overlaps."""
    rows = [
        (p, i, n, a.xyz, a.element)
        for i, p in enumerate(p for part in parts.values() for p in part)
        for n, a in p.atoms.items()
    ]
    points = [r[3] for r in rows]
    same: dict[str, None] = {}
    links: list[str] = []
    close: list[str] = []
    joined = {frozenset(b) for b in bridges}
    for i, j, distance in _near(points, points, 2.0):
        if i >= j:
            continue
        (p, m, a, _, x), (q, n, b, _, y) = rows[i], rows[j]
        if distance < 0.5:
            same[f"{a} of {p.title} and {b} of {q.title}"] = None
        elif p is q or (n == m + 1 and (a, b) == ("C", "N")) or {x, y} == {"S"}:
            continue
        elif (
            distance > 1.0 and "C" in (x, y) and distance < (1.95 if "S" in (x, y) else 1.7)
        ):
            links.append(f"{a} of {p.title} and {b} of {q.title}")
        elif frozenset((p.tag, q.tag)) not in joined:
            close.append(f"{a} of {p.title} and {b} of {q.title}")
    if same:
        notes.error(
            f"Atoms at the same place: {_first(list(same))}.",
            "Correct the file, or choose another conformer or model.",
        )
    if links:
        notes.error(
            f"These atoms are as close as a bond: {_first(links)}. ff14SB joins amino acids "
            "only by peptide bonds along a chain and by disulfides.",
            "Choose chains without this link, or another conformer if it is no real bond.",
        )
    if close:
        notes.warn(
            f"Atoms of different residues overlap, nearer than 0.2 nm: {_first(close)}.",
            "Minimize the energy before the first stage and look at these residues.",
        )
    np = import_module("numpy")
    mirrored = [
        p.title
        for part in parts.values()
        for p in part
        if p.name in STANDARD
        and handed(np, p.name, {n: np.array(x) for n, x in p.places.items()})
    ]
    if mirrored:
        notes.warn(
            f"These residues have the mirrored form of natural amino acids: "
            f"{', '.join(mirrored)}.",
            "Check whether the entry has D-amino acids. An error of the model stays in the "
            "simulation.",
        )


def _first(found: Sequence[str]) -> str:
    rest = f" and {len(found) - 6} more" if len(found) > 6 else ""
    return "; ".join(found[:6]) + rest


def _near(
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


# Ends, protons and the finished file.


def _confidence(parts: Mapping[str, list[_Part]], notes: _Review) -> None:
    """Point out the uncertain regions of a predicted model, which keeps pLDDT as B-factor."""
    notes.change(
        "kept",
        "the shape of a predicted model",
        "It was computed from the sequence and never measured.",
        by="source",
    )
    score = {
        id(p): next((a.b for n, a in p.atoms.items() if n in ("CA", "C")), 0.0)
        for part in parts.values()
        for p in part
    }
    scale = 100 if max(score.values()) <= 1 else 1
    if not 0 < max(score.values()) * scale <= 100:
        return
    low = {c: [p for p in part if score[id(p)] * scale < 70] for c, part in parts.items()}
    if any(low.values()):
        listed = ", ".join(_ranges(found, parts[c]) for c, found in low.items() if found)
        notes.warn(
            f"This is a predicted model. Its confidence pLDDT is below 70 in "
            f"{_count(sum(map(len, low.values())), 'residue')}: {listed}.",
            "Such regions are often flexible or wrong. Do not interpret their shape.",
        )


def _outside(
    header: Header, chain: str, part: Sequence[_Part]
) -> tuple[list[str], list[str]] | None:
    """Return the residues of the real chain before and after this one, or None."""
    first, last = (part[0].number, part[0].code), (part[-1].number, part[-1].code)
    gone = header.missing.get(chain, [])
    before = [m.name for m in gone if (m.number, m.code) < first]
    after = [m.name for m in gone if (m.number, m.code) > last]
    if before or after:
        return before, after
    whole = header.sequences.get(chain)
    if not whole:
        return None if not gone else ([], [])
    seen = [_usual(p.source)[0] for p in part]
    whole = [_usual(n)[0] for n in whole]
    size = len(seen)
    fits = [i for i in range(len(whole) - size + 1) if whole[i : i + size] == seen]
    if len(fits) != 1:
        return None
    return whole[: fits[0]], whole[fits[0] + size :]


def _list_ends(file: Structure, parts: Mapping[str, list[_Part]], notes: _Review) -> None:
    for c, part in parts.items():
        first, last = part[0], part[-1]
        start = (
            f"{first.title} caps the start"
            if first.name in CAPS
            else f"{first.title} starts with NH3+"
            if first.name != "PRO"
            else f"{first.title} starts with NH2+"
        )
        end = (
            f"{last.title} caps the end"
            if last.name in CAPS
            else f"{last.title} ends with COO-"
        )
        outside = _outside(file.header, c, part)
        if outside is None:
            why = "The file does not say whether the real chain continues."
        elif not any(outside):
            why = "The entry has no residues before or after."
        else:
            why = "The real chain continues."
        notes.change("assigned", f"chain {c}: {start}, {end}", why)
        if outside is None or not any(outside):
            continue
        told = []
        for names, where, p in zip(
            outside, ("before", "after"), (first, last), strict=True
        ):
            if names:
                more = "" if len(names) <= 12 else f" and {len(names) - 12} more"
                told.append(
                    f"{_count(len(names), 'residue')} {where} {p.title} "
                    f"({' '.join(names[:12])}{more})"
                )
        notes.warn(
            f"The real chain {c} has {' and '.join(told)}. They are not in the model.",
            "The new end is charged, which the real chain is not at this place. Do not "
            "interpret results next to it.",
        )


def _form(p: _Part, ph: float, bridged: bool) -> str | None:
    """Choose the form by the usual pKa, with the limits that OpenMM uses."""
    if bridged:
        return "CYX"
    if p.given is not None:
        return p.given
    acid = ph <= 4.4
    rules = {
        "ASP": "ASH" if acid else "ASP",
        "GLU": "GLH" if acid else "GLU",
        "LYS": "LYN" if ph > 10.0 else "LYS",
        "CYS": "CYX" if ph > 8.5 else "CYS",
        "HIS": "HIP" if ph <= 6.5 else None,
    }
    return rules.get(p.name)


def _finish(
    parts: Mapping[str, list[_Part]],
    bridges: Sequence[tuple[str, str]],
    ph: float,
    predicted: bool,
    name: str,
    notes: _Review,
) -> tuple[bytes, dict[str, Any], dict[str, int], float] | None:
    """Add hydrogens, relax what was built, write the file and read it back with ff14SB."""
    app = import_module("openmm.app")
    mm = import_module("openmm")
    every = [p for part in parts.values() for p in part]
    joined = {t for b in bridges for t in b}
    ends = {id(part[i]) for part in parts.values() for i in (0, -1)}
    forms: list[str | None] = []
    stuck = []
    for p in every:
        form = _form(p, ph, p.tag in joined)
        # ff14SB has these forms inside a chain only.
        if id(p) in ends and p.name in _USUAL and p.tag not in joined and form != p.name:
            form = _USUAL[p.name]
            stuck.append(p)
        forms.append(form)
    topology, positions = _topology(parts, joined, bridges)
    model = app.Modeller(topology, positions)
    field = app.ForceField(FORCE_FIELD)
    platform = mm.Platform.getPlatformByName("Reference")
    with seeded_preparation(1):
        try:
            model.addHydrogens(field, pH=ph, variants=forms, platform=platform)
        except ValueError as exc:
            notes.error(
                f"No hydrogens could be added: {exc}",
                "Look at the named residue in the original file.",
            )
            return None
    places = _relaxed(model, field, platform, every)
    pdb = _text(model.topology, places, parts, bridges, predicted, name)
    if pdb is None:
        notes.error(
            f"The prepared protein has {model.topology.getNumAtoms()} atoms. A PDB file "
            f"holds at most {MAX_ATOMS}.",
            "Keep fewer chains.",
        )
        return None
    try:
        found = parameters(pdb)
    except ValueError as exc:
        notes.error(str(exc), "Look at the named residue in the original file.")
        return None
    sulfur = {
        frozenset(found.residues[i].rpartition(":")[0] for i in b)
        for b in found.bonds
        if all(found.names[i] == "SG" for i in b)
    }
    if sulfur != {frozenset(b) for b in bridges}:
        notes.error(
            "The sulfur atoms of cysteines are so close that other bonds than the chosen "
            "ones would be made.",
            "Choose the disulfides again, or another conformer.",
        )
        return None
    total = [a for r in model.topology.residues() for a in r.atoms()]
    hydrogens = sum(a.element.symbol == "H" for a in total)
    notes.change(
        "added",
        _count(hydrogens, "hydrogen"),
        "Placed by OpenMM for the chosen pH and relaxed with ff14SB, while the other atoms "
        "stayed in place.",
        "ph",
    )
    _list_forms(model.topology, every, ph, stuck, joined, notes)
    unit = mm.unit
    (charges,) = (f for f in found.system.getForces() if isinstance(f, mm.NonbondedForce))
    size = found.system.getNumParticles()
    charge = math.fsum(
        charges.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(size)
    )
    if abs(charge - round(charge)) > 1e-4:
        raise PreparationError(f"ff14SB gave a total charge of {charge:.4f} e.")
    mass = math.fsum(
        found.system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(size)
    )
    molecule = dict(
        name="protein",
        count=1,
        lines=[f"file: {name}.prepared.pdb", "forcefield: ff14SB"],
        charge=round(charge),
        atoms=size,
        mass=round(mass, 3),
    )
    counts = dict(added=sum(len(p.added) for p in every), hydrogens=hydrogens, total=size)
    return pdb, molecule, counts, extent(found.shape)


def _topology(
    parts: Mapping[str, list[_Part]],
    joined: set[str],
    bridges: Sequence[tuple[str, str]],
) -> tuple[Any, Any]:
    """Build the heavy atoms with peptide bonds and the chosen disulfides, and no other."""
    app = import_module("openmm.app")
    unit = import_module("openmm").unit
    topology = app.Topology()
    points = []
    sulfur = {}
    for c, part in parts.items():
        chain = topology.addChain(c)
        for p in part:
            residue = topology.addResidue(p.name, chain, str(p.number), p.code)
            for n, (x, y, z) in p.places.items():
                atom = topology.addAtom(n, app.Element.getBySymbol(n[0]), residue)
                points.append((x / 10, y / 10, z / 10))
                if n == "SG" and p.tag in joined:
                    sulfur[p.tag] = atom
    topology.createStandardBonds()
    for first, second in bridges:
        topology.addBond(sulfur[first], sulfur[second])
    vector = import_module("openmm").Vec3
    return topology, [vector(*x) for x in points] * unit.nanometer


def _relaxed(model: Any, field: Any, platform: Any, every: Sequence[_Part]) -> list[Any]:
    """Relax the built atoms and all hydrogens. Atoms of the file have no mass and stay."""
    app = import_module("openmm.app")
    mm = import_module("openmm")
    nm = mm.unit.nanometer
    if not any(set(p.added) - {"OXT"} for p in every):
        return list(model.positions.value_in_unit(nm))
    system = field.createSystem(model.topology, nonbondedMethod=app.CutoffNonPeriodic)
    for residue, p in zip(model.topology.residues(), every, strict=True):
        for atom in residue.atoms():
            if atom.name in p.atoms:
                system.setParticleMass(atom.index, 0)
    context = mm.Context(system, mm.VerletIntegrator(0.001), platform)
    context.setPositions(model.positions)
    mm.LocalEnergyMinimizer.minimize(context, 10, 500)
    state = context.getState(positions=True)
    return list(state.getPositions().value_in_unit(nm))


def _row(
    serial: int, p: _Part, name: str, xyz: tuple[float, float, float], b: float
) -> str:
    shown = name if len(name) == 4 else f" {name}"
    x, y, z = xyz
    return (
        f"ATOM  {serial:5} {shown:<4} {p.name:>3} {p.chain}{p.number:4}{p.code or ' '}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{min(b, 999.99):6.2f}          {name[0]:>2}\n"
    )


def _text(
    topology: Any,
    places: Sequence[Any],
    parts: Mapping[str, list[_Part]],
    bridges: Sequence[tuple[str, str]],
    predicted: bool,
    name: str,
) -> bytes | None:
    """Write the prepared file. Atoms of the original keep the digits of the original."""
    if topology.getNumAtoms() + len(parts) > MAX_ATOMS:
        return None
    out = [f"REMARK   1 Prepared by Kidepolku. See {name}.preparation.json\n"]
    if predicted:
        out.append("EXPDTA    THEORETICAL MODEL\n")
    serial = 0
    sulfur = {}
    residues = topology.residues()
    for part in parts.values():
        for p in part:
            for atom in next(residues).atoms():
                serial += 1
                old = p.atoms.get(atom.name)
                x, y, z = (10 * v for v in places[atom.index])
                xyz = (x, y, z) if old is None else old.xyz
                out.append(_row(serial, p, atom.name, xyz, 0.0 if old is None else old.b))
                if atom.name == "SG":
                    sulfur[p.tag] = serial
        serial += 1
        last = part[-1]
        out.append(
            f"TER   {serial:5}      {last.name:>3} {last.chain}{last.number:4}{last.code}\n"
        )
    for first, second in bridges:
        a, b = sulfur[first], sulfur[second]
        out += [f"CONECT{a:5}{b:5}\n", f"CONECT{b:5}{a:5}\n"]
    return ("".join(out) + "END\n").encode("ascii")


def _list_forms(
    topology: Any,
    every: Sequence[_Part],
    ph: float,
    stuck: Sequence[_Part],
    joined: set[str],
    notes: _Review,
) -> None:
    """List each histidine and every residue in an unusual form, as they were written."""
    groups: dict[tuple[str, bool], list[_Part]] = {}
    changed = []
    acids: list[tuple[_Part, tuple[float, float, float]]] = []
    tails = {id(p) for p in every if "OXT" in p.places}
    for residue, p in zip(topology.residues(), every, strict=True):
        names = {a.name for a in residue.atoms()}
        charged = {"ASP": ["OD1", "OD2"], "GLU": ["OE1", "OE2"]}.get(p.name, [])
        charged = [] if {"HD2", "HE2"} & names else charged
        charged += ["O", "OXT"] if id(p) in tails else []
        acids += [(p, p.places[n]) for n in charged]
        if p.name == "HIS":
            form = (
                "HI"
                + {(1, 0): "D", (0, 1): "E", (1, 1): "P"}["HD1" in names, "HE2" in names]
            )
            seen = {"HD1", "HE2"} & p.hydrogens
            if seen and seen != {"HD1", "HE2"} & names:
                was = "HIP" if len(seen) == 2 else "HID" if "HD1" in seen else "HIE"
                changed.append(f"{p.title} ({was})")
        else:
            unusual = {
                "ASP": ("ASH", "HD2" in names),
                "GLU": ("GLH", "HE2" in names),
                "LYS": ("LYN", "HZ3" not in names),
                "CYS": ("CYM", "HG" not in names and p.tag not in joined),
            }
            form, true = unusual.get(p.name, ("", False))
            acid = {"ASP": {"HD1", "HD2"}, "GLU": {"HE1", "HE2"}}.get(p.name, set())
            if acid & p.hydrogens and not true:
                changed.append(f"{p.title} ({form})")
            if not true:
                continue
        groups.setdefault((form, p.given is not None), []).append(p)
    for (form, given), found in sorted(groups.items()):
        if given:
            why = "The residue name in the file asks for this form."
        elif form in ("HID", "HIE"):
            why = (
                f"Neutral at pH {ph:g}. The proton goes to the nitrogen that finds a hydrogen "
                "bond, and to ND1 if neither does."
            )
        else:
            why = f"This is the usual form at pH {ph:g}."
        notes.change(
            "assigned",
            f"{_listed(found)}: {_LONG[form]}",
            f"{form}. {why}",
            None if given else "ph",
            "source" if given else "",
        )
    if changed:
        notes.warn(
            f"The hydrogens of the file gave another form to {', '.join(changed)}.",
            "Compare with the paper of this structure. To use the form of the file, write "
            "it as the residue name in a copy of the file.",
        )
    near = _near([x for _, x in acids], [x for _, x in acids], 3.2)
    pairs = dict.fromkeys(
        f"{acids[i][0].title} and {acids[j][0].title}"
        for i, j, _ in near
        if i < j and acids[i][0] is not acids[j][0]
    )
    if pairs:
        notes.warn(
            f"Two negative acids touch each other, with oxygen atoms within 0.32 nm: "
            f"{'; '.join(pairs)}. Such a pair often shares a proton, which no rule can see.",
            "Look for measured pKa values. To add a proton, name one residue ASH (for ASP) "
            "or GLH (for GLU) in a copy of the file.",
        )
    if stuck:
        notes.warn(
            f"{_listed(stuck)} should have another form at pH {ph:g}, but ff14SB has only the "
            "usual one at the end of a chain.",
            "Choose a pH nearer to 7, or accept the usual form.",
        )
    if not 6 <= ph <= 8:
        limits = [
            "The forms at this pH come from the usual pKa of each amino acid. Inside a "
            "protein the real pKa can differ by several units."
        ]
        if ph > 9:
            limits.append(
                "ff14SB has no negative tyrosine, no neutral arginine and no neutral start of "
                "a chain, so they keep their usual form."
            )
        if ph < 3.5:
            limits.append("ff14SB has no neutral end of a chain, so it stays negative.")
        notes.warn(
            f"pH {ph:g} is outside 6 to 8. {' '.join(limits)}",
            "Compare with measured or calculated pKa values of this protein.",
        )


# Text helpers.


def _count(number: int, word: str) -> str:
    return f"{number} {word}" if number == 1 else f"{number} {word}s"


def _listed(parts: Iterable[_Part]) -> str:
    return ", ".join(p.title for p in parts)


def _ranges(parts: Iterable[_Part], chain: Sequence[_Part]) -> str:
    """Write neighbours in the chain as one range, such as A:73-76."""
    place = {id(p): i for i, p in enumerate(chain)}
    runs: list[list[_Part]] = []
    for p in parts:
        if runs and place[id(p)] == place[id(runs[-1][-1])] + 1:
            runs[-1].append(p)
        else:
            runs.append([p])
    return ", ".join(
        r[0].tag if len(r) == 1 else f"{r[0].tag}-{r[-1].number}{r[-1].code}" for r in runs
    )


def _chains_text(parts: Iterable[str]) -> str:
    names = list(parts)
    return f"chain {names[0]}" if len(names) == 1 else f"chains {', '.join(names)}"
