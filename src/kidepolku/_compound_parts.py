"""Split a record into its components and settle their stereo and protons."""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from importlib import import_module
from itertools import product
from typing import Any

from ._compound_read import IONS, Desk, short_name
from ._isomers import MOST, Isomer, isomers, settle, unwritten
from ._protonation import adjust, undecided

_ACIDS = {"F": "fluoride", "Cl": "chloride", "Br": "bromide", "I": "iodide"}
WATER = "crystal-water"
LARGE = 150  # heavy atoms
_COUNT = "(?:hemi|mono|di|tri|tetra|penta|hexa|hepta|octa|nona|deca|sesqui)?"
_COUNTERPARTS = re.compile(
    f"{_COUNT}(?:(?:lithium|sodium|potassium|rubidium|ca?esium)|(?:hydro)?"
    "(?:fluoride|chloride|bromide|iodide)|hydrate)|ammonium|anhydrous|salt",
    re.IGNORECASE,
)


@dataclass
class Part:
    """One kind of component and how often the record holds it."""

    name: str
    role: str  # molecule, ion, acid (HCl and its relatives) or water
    count: int
    mol: Any = field(repr=False)
    symbol: str = ""

    @property
    def title(self) -> str:
        """Write count, name and formula once each."""
        text = self.formula
        known = (
            "" if text.rstrip("+-0123456789") == self.name.rstrip("0123456789") else text
        )
        return f"{self.count} × {self.name}" + (f" ({known})" if known else "")

    @property
    def formula(self) -> str:
        """Return the formula with its charge."""
        found = import_module("rdkit.Chem.rdMolDescriptors").CalcMolFormula(self.mol)
        return str(found)


def split(mol: Any, title: str, name: str) -> list[Part]:
    """Group equal components, in the order of the record, and name them."""
    chem = import_module("rdkit.Chem")
    found: dict[str, Part] = {}
    for piece in chem.GetMolFrags(mol, asMols=True):
        bare = chem.RemoveHs(piece)
        key = chem.MolToSmiles(bare)
        if key in found:
            found[key].count += 1
            continue
        atom = bare.GetAtomWithIdx(0)
        symbol, charge, protons = (
            atom.GetSymbol(),
            atom.GetFormalCharge(),
            atom.GetTotalNumHs(),
        )
        single = bare.GetNumAtoms() == 1
        role, label = "molecule", ""
        if single and (symbol, charge) in IONS and not protons:
            role, label = "ion", IONS[symbol, charge]
        elif single and symbol in _ACIDS and (charge, protons) == (0, 1):
            role, label = "acid", _ACIDS[symbol]
        elif single and (symbol, charge, protons) == ("O", 0, 2):
            role, label = "water", WATER
        elif single and (symbol, charge, protons) == ("N", 1, 4):
            label = "ammonium"
        found[key] = Part(label, role, 1, piece, symbol)
    parts = list(found.values())
    organic = [p for p in parts if p.role == "molecule" and not p.name]
    if organic:
        main = max(organic, key=lambda p: p.mol.GetNumHeavyAtoms())
        for part in organic:
            part.name = _formula_name(part)
        words = (title if short_name(title) != "molecule" else name).split()
        if len(parts) > 1:
            words = [w for w in words if not _COUNTERPARTS.fullmatch(w)]
        if len(organic) > 1:
            words = words[:1]  # As in caffeine citrate, the larger part comes first.
        label = short_name(" ".join(words))
        if label != "molecule" and label not in {*IONS.values(), "water", "protein"}:
            main.name = label
    used: set[str] = set()
    for part in parts:
        plain, number = part.name, 2
        while part.name in used:
            part.name, number = f"{plain[:17]}-{number}", number + 1
        used.add(part.name)
    return parts


def _formula_name(part: Part) -> str:
    text = re.sub(r"[+-].*$", "", part.formula)
    return text[:20] if text[:1].isalpha() else "molecule"


def choose(desk: Desk, parts: list[Part]) -> list[Part]:
    """Let the researcher leave out components, and reduce equal multiples."""
    if len(parts) == 1:
        if parts[0].role == "water":
            desk.error(
                "This record is water.",
                "Write 'molecule water: 500' with 'model: TIP3P' in a study with a box.",
            )
        return parts
    values = [[p.name, p.title] for p in parts]
    chosen = desk.option(
        "components",
        "many",
        "Components",
        "The record holds several separate parts. Water of a crystal is left out, because "
        "the box is filled with water anyway.",
        values,
        [p.name for p in parts if p.role != "water"],
    )
    by = desk.by("components")
    for part in parts:
        if part.name in chosen:
            continue
        what = (
            f"{part.count} water" if part.role == "water" else f"{part.count} {part.name}"
        )
        reason = (
            "water of the crystal. In solution it is part of the water around the molecule"
            if part.role == "water"
            else "not chosen"
        )
        desk.change("removed", what, reason, by, "components")
    kept = [p for p in parts if p.name in chosen]
    if not kept:
        desk.error("No component is chosen.", "Choose at least one of the components.")
        return []
    shared = math.gcd(*(p.count for p in kept))
    if shared > 1:
        ratio = " : ".join(str(p.count) for p in kept)
        for part in kept:
            part.count //= shared
        desk.change(
            "chosen",
            "the smallest whole ratio, " + " : ".join(str(p.count) for p in kept),
            f"the record lists {ratio} equal parts. One unit is enough in a box of water",
            "program",
        )
    for part in kept:
        source = "researcher" if by == "researcher" else "source"
        desk.change(
            "kept", part.title, "a separate part of the record", source, "components"
        )
    return kept


def enough(desk: Desk, parts: Sequence[Part]) -> None:
    """The box of a study is built around one larger molecule."""
    heavy = [p for p in parts if p.role == "molecule"]
    if not heavy and parts and not desk.blocked:
        desk.error(
            "Only ions are left. The box of a study is built around a molecule.",
            "Write the ions in a study with a box of your size, for example box: 3 nm.",
        )
    if sum(p.count for p in heavy) > 1:
        names = ", ".join(f"{p.count} {p.name}" for p in heavy)
        desk.error(
            f"The record holds several molecules: {names}. The box is built around one.",
            "Choose one of them in components. Its charge is balanced with sodium or chloride. "
            "For a mixture or an ionic liquid write every molecule with its count and a density "
            "in the language editor.",
        )


def stereo(desk: Desk, parts: Sequence[Part]) -> None:
    """Ask for every isomer that the record leaves open, and list what it defines."""
    chem = import_module("rdkit.Chem")
    names = import_module("rdkit.Chem.rdCIPLabeler")
    for part in parts:
        shown = chem.MolFromSmiles(chem.MolToSmiles(chem.RemoveHs(part.mol)))
        names.AssignCIPLabels(shown)
        sites = [*shown.GetAtoms(), *shown.GetBonds()]
        codes = [x.GetProp("_CIPCode") for x in sites if x.HasProp("_CIPCode")]
        if codes:
            desk.change(
                "kept",
                f"given stereo of {part.name}: {','.join(codes)}",
                "the record defines it",
                "source",
            )
        # Coordinates from a file decide this already.
        if not part.mol.GetNumConformers() and unwritten(part.mol):
            desk.warn(
                f"{part.name} has a stereo axis that SMILES cannot describe.",
                "The starting shape decides which form is simulated. Give an SDF file with "
                "coordinates to choose it.",
            )
    opened = [(p, rows) for p in parts if (rows := isomers(p.mol))]
    if any(len(rows) > MOST for _, rows in opened):
        name = next(p.name for p, rows in opened if len(rows) > MOST)
        desk.error(
            f"{name} leaves more than {MOST} stereoisomers open. That is too many to review.",
            "Search for the exact isomer by its full name, for example D-glucose, or write "
            "its SMILES with the marks @ and / at every centre.",
        )
        return
    combined = list(product(*(rows for _, rows in opened)))
    if len(combined) > MOST:
        desk.error(
            f"The components leave {len(combined)} combinations of stereoisomers open.",
            "Choose fewer components first.",
        )
        return
    if not combined[0]:
        return
    if len(combined) == 1:
        for (part, _), row in zip(opened, combined[0], strict=True):
            part.mol = row.mol
            desk.change(
                "assigned",
                f"stereo of {part.name}: {row.label}",
                "its small bridged ring allows this form only",
                "program",
            )
        return
    _pick_isomer(desk, opened, combined)


def _pick_isomer(
    desk: Desk,
    opened: list[tuple[Part, list[Isomer]]],
    combined: list[tuple[Isomer, ...]],
) -> None:
    chem = import_module("rdkit.Chem")
    values = [["", "not chosen yet"]]
    found = {}
    labels: dict[str, list[str]] = {}
    for rows in combined:
        key = ".".join(row.smiles for row in rows)
        label = " + ".join(row.label or "one form" for row in rows)
        values.append([key, f"{label}: {key}"])
        found[key] = rows
        labels.setdefault(label, []).append(key)
    wanted = desk.given.get("stereo", "")
    key = ""
    if isinstance(wanted, str) and wanted:
        if wanted in found:
            key = wanted
        elif len(labels.get(wanted, ())) == 1:
            key = labels[wanted][0]
        else:
            mol = chem.MolFromSmiles(wanted) if len(wanted) < 5000 else None
            text = chem.MolToSmiles(mol) if mol is not None else ""
            key = text if text in found else ""
    desk.options.append(
        dict(
            setting="stereo",
            type="one",
            label="Stereoisomer",
            help="The record does not say which isomer it is. R and S follow the atoms of the "
            "SMILES. Two mirror images give the same energies, densities and speeds in water. "
            "Other isomers are different compounds.",
            values=values,
            value=key,
        )
    )
    names = " and ".join(part.name for part, _ in opened)
    if key:
        for (part, _), row in zip(opened, found[key], strict=True):
            part.mol = row.mol
            desk.change(
                "chosen",
                f"stereoisomer {row.label} of {part.name}",
                "the record leaves it open",
                "researcher",
                "stereo",
            )
    elif wanted:
        desk.error(
            f"stereo: {wanted!r} is no isomer of {names}.",
            "Choose one of the isomers in the list again.",
        )
    else:
        desk.error(
            f"The record does not define the stereoisomer of {names}. {len(combined)} are "
            "possible.",
            "Choose one in stereo. Nothing is chosen for you, because isomers can be "
            "different compounds.",
        )


def _numbered(mol: Any, solid: bool) -> dict[int, str]:
    """Return the atom names of the study for the marks that adjust() left on the atoms."""
    chem = import_module("rdkit.Chem")
    order = [a.GetIdx() for a in mol.GetAtoms()]
    if not solid:
        mol = chem.RemoveHs(mol)
        chem.MolToSmiles(mol)
        order = list(mol.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
    counts: dict[str, int] = {}
    names = {}
    for i in order:
        atom = mol.GetAtomWithIdx(i)
        symbol = atom.GetSymbol()
        counts[symbol] = counts.get(symbol, 0) + 1
        if atom.HasProp("_given"):
            names[atom.GetIntProp("_given")] = f"{symbol}{counts[symbol]}"
    return names


def protons(desk: Desk, parts: list[Part], solid: bool) -> list[Part]:
    """Offer the usual form at pH 7 and name every group that differs from it."""
    chem = import_module("rdkit.Chem")
    acids = [p for p in parts if p.role == "acid"]
    value = desk.option(
        "protonation",
        "one",
        "Protonation",
        "The rules use textbook pKa values of common groups: carboxylic, sulfonic and "
        "phosphoric acids, tetrazoles, acyl sulfonamides, aliphatic amines, guanidines and "
        "amidines. They are no pKa calculation for this molecule.",
        [["as given", "As given"], ["pH 7", "pH 7 (simple rules)"]],
        "pH 7" if acids else "as given",
    )
    neutral = value == "pH 7"
    halide = "hydrogen " + _ACIDS[acids[0].symbol] if acids else ""
    if neutral:
        reason = (
            f"the record writes the salt as a base beside a neutral molecule of {halide}. "
            "In the salt and in water the proton belongs to the base"
            if acids and desk.by("protonation") == "program"
            else "the usual form in neutral water"
        )
        desk.change(
            "chosen", "pH 7 (simple rules)", reason, desk.by("protonation"), "protonation"
        )
    unusual: dict[str, str] = {}
    for part in parts:
        if part.role != "molecule":
            continue
        full = chem.AddHs(part.mol, addCoords=solid)
        moved, steps = adjust(full)
        for atom in full.GetAtoms():
            atom.SetIntProp("_given", atom.GetIdx())
        names = _numbered(moved if neutral else full, solid)
        for step in steps:
            if not neutral:
                unusual[step.group] = step.pka
                continue
            verb = "removed from" if step.charge < 0 else "added to"
            desk.change(
                "assigned",
                f"proton {verb} {names[step.atom]} of {part.name} ({step.group})",
                f"typical pKa {step.pka}",
                "program",
                "protonation",
            )
        part.mol, notes = settle(moved if neutral else full)
        # A hydrocarbon has no proton to discuss.
        if (not steps or not neutral) and part.mol.HasSubstructMatch(
            chem.MolFromSmarts("[!#1;!#6;!F;!Cl;!Br;!I]")
        ):
            charge = chem.GetFormalCharge(part.mol)
            desk.change(
                "kept",
                f"the given protonation of {part.name}, charge {charge:+d} e"
                if charge
                else f"the given protonation of {part.name}, no net charge",
                "the rules find nothing to change at pH 7" if not steps else "as given",
                "source" if desk.by("protonation") == "program" else "researcher",
                "protonation",
            )
        for note in notes:
            desk.change(
                "assigned", f"side of {note.subject} in {part.name}", note.reason, "program"
            )
        for group, pka in undecided(part.mol):
            desk.warn(
                f"{part.name} has a group whose charge at pH 7 is not certain: {group}, pKa "
                f"{pka}.",
                "Look up the pKa. To use the other form, write its SMILES.",
            )
        if hint := _tautomer(part.mol):
            desk.warn(
                f"{part.name}: another tautomer looks more likely, {hint}. RDKit scores "
                "tautomers by simple rules.",
                "Check which form exists in water. Prepare that SMILES if it is the other one.",
            )
    if unusual:
        groups = ", ".join(f"{g} (pKa {pka})" for g, pka in unusual.items())
        desk.warn(
            f"At pH 7 these groups usually have another charge: {groups}.",
            "Set protonation to pH 7, or keep the given form if you study it on purpose.",
        )
    if acids and not neutral:
        desk.error(
            f"The record has a neutral molecule of {halide}. It does not exist in water and "
            "OpenFF has no parameters for it.",
            "Set protonation to pH 7. The proton then goes to the base.",
        )
    return _halides(desk, parts) if neutral else parts


def _halides(desk: Desk, parts: list[Part]) -> list[Part]:
    """Turn HCl and its relatives into the ion that they are in water."""
    kept: list[Part] = []
    for part in parts:
        if part.role == "acid":
            desk.change(
                "assigned",
                f"{part.count} {part.name} from hydrogen {part.name}",
                "a strong acid gives its proton away in water"
                if part.symbol != "F"
                else "typical pKa 3.2",
                "program",
                "protonation",
            )
            same = next((p for p in kept if p.role == "ion" and p.name == part.name), None)
            if same:
                same.count += part.count
                continue
            part.role = "ion"
        kept.append(part)
    return kept


def _tautomer(mol: Any) -> str:
    """Return a tautomer that RDKit scores clearly higher, or nothing."""
    chem = import_module("rdkit.Chem")
    tools = import_module("rdkit.Chem.MolStandardize.rdMolStandardize")
    plain = chem.RemoveHs(mol)
    chem.RemoveStereochemistry(plain)
    # Rings such as ascorbic acid are enols in reality, whatever the score says.
    ring_enol = "[OX2H1,OX1-]-[#6;R]=[#6;R]"
    if plain.GetNumHeavyAtoms() > LARGE or plain.HasSubstructMatch(
        chem.MolFromSmarts(ring_enol)
    ):
        return ""
    search = tools.TautomerEnumerator()
    search.SetMaxTautomers(100)
    search.SetMaxTransforms(200)
    best = search.Canonicalize(plain)
    # One point is the difference between equal forms of a guanidine.
    if search.ScoreTautomer(best) - search.ScoreTautomer(plain) < 2:
        return ""
    return str(chem.MolToSmiles(best))
