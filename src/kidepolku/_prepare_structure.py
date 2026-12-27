"""Prepare a deposited protein for ff14SB, with every decision visible.

Chains, conformers, protons and missing side chain atoms are decided here. What cannot be
decided from the file alone is named as a problem and never guessed. Original heavy atoms
keep their places.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from importlib import import_module
from importlib.metadata import version
from typing import Any

from ._amber import FORCE_FIELD
from ._pack import extent
from ._prepare import PreparationError, Prepared, record
from ._structure_checks import (
    check_chains,
    check_confidence,
    check_places,
    find_disulfides,
    list_ends,
    list_removed,
    replace_modified,
)
from ._structure_file import WATER, Residue, Structure, read
from ._structure_finish import build_missing, finish
from ._structure_notes import Notes
from ._structure_parts import (
    NUCLEIC,
    Part,
    chains_text,
    count_of,
    is_amino,
    name_all,
    protein_chains,
)

LIMIT = 12 * 1024**2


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
    notes = Notes(choices)
    file = _model(data, notes)
    protein = protein_chains(file, "highest")
    if not protein:
        raise PreparationError(_nothing(file))
    kept = _chains(file, protein, notes)
    parts = {c: protein[c] for c in kept}
    label = _conformers(file, protein, parts, notes)
    if label != "highest":
        protein = protein_chains(file, label)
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
    replace_modified(file, parts, protein, notes)
    list_removed(file, protein, parts, notes)
    trimmed = check_chains(file, protein, parts, notes)
    bridges = find_disulfides(file.header, protein, parts, trimmed, notes)
    build_missing(parts, rebuild, notes)
    check_places(parts, bridges, notes)
    predicted = file.header.predicted or source["origin"] == "predicted"
    if predicted:
        source = source | {"origin": "predicted"}
        folded = "FOLD" in f"{file.header.title} {source['database']}".upper()
        check_confidence(parts, folded, notes)
    files = {f"{name}.original{suffix}": data}
    molecules: list[dict[str, Any]] = []
    deposited = sum(len(r.atoms) for r in file.residues)
    heavy = sum(len(p.atoms) for part in parts.values() for p in part)
    atoms = dict(deposited=deposited, kept=heavy)
    size = _size(parts)
    if not notes.failed:
        made = finish(parts, bridges, ph, predicted, name, notes)
        if made is not None:
            pdb, molecule, counts, size = made
            files[f"{name}.prepared.pdb"] = pdb
            molecules = [molecule]
            atoms |= counts
    list_ends(file, parts, notes)
    title = file.header.title or f"{name}, {chains_text(parts)}"
    if predicted and "predict" not in title.casefold():
        title = f"Predicted model: {title}"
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


def _size(parts: Mapping[str, list[Part]]) -> float:
    points = [
        (x / 10, y / 10, z / 10)
        for part in parts.values()
        for p in part
        for x, y, z in p.places.values()
    ]
    return extent(points)


def _model(data: bytes, notes: Notes) -> Structure:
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
    if any(n in NUCLEIC for n in names):
        return (
            "This file has no protein chain, only nucleic acids. They cannot be prepared "
            "yet. Choose an entry with a protein."
        )
    shown = ", ".join(n for n, _ in names.most_common(5)) or "water only"
    return f"This file has no protein chain. It holds {shown}. Choose an entry with one."


def _chains(file: Structure, protein: Mapping[str, list[Part]], notes: Notes) -> list[str]:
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


def _split(file: Structure, parts: Mapping[str, list[Part]]) -> list[Residue]:
    kept = {p.tag for part in parts.values() for p in part}
    return [
        r
        for r in file.residues
        if r.tag in kept and is_amino(r) and any(a.label for a in r.atoms)
    ]


def _conformers(
    file: Structure,
    protein: Mapping[str, list[Part]],
    parts: Mapping[str, list[Part]],
    notes: Notes,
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
    file: Structure, parts: Mapping[str, list[Part]], label: str, notes: Notes
) -> None:
    split = {r.tag: r for r in _split(file, parts)}
    chosen: dict[str, list[Part]] = {}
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
            f"conformer {x} of {count_of(len(found), 'residue')}",
            f"{why}: {name_all(found)}.",
            "altloc",
        )
    if dropped:
        notes.change(
            "removed",
            f"{count_of(dropped, 'atom')} of other conformers",
            "An atom can only be at one place when the simulation starts.",
            "altloc",
        )
