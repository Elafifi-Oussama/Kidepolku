"""Prepare one compound, salt or hydrate from SMILES or an SDF file, with every decision visible."""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
import unicodedata
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from difflib import get_close_matches
from functools import lru_cache
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec
from itertools import product
from pathlib import Path
from typing import Any

from ._blocks import StudyError, blocks, number_lines
from ._isomers import MOST, Isomer, isomers, settle, unwritten
from ._pack import extent
from ._prepare import PreparationError, Prepared, record
from ._protonation import adjust, undecided
from ._setup import Species
from .bio._graph import chemistry

Data = dict[str, Any]
# Monoatomic ions that the study language knows, with the name of their molecule block.
IONS = {
    ("Li", 1): "lithium",
    ("Na", 1): "sodium",
    ("K", 1): "potassium",
    ("Rb", 1): "rubidium",
    ("Cs", 1): "cesium",
    ("F", -1): "fluoride",
    ("Cl", -1): "chloride",
    ("Br", -1): "bromide",
    ("I", -1): "iodide",
}
_ACIDS = {"F": "fluoride", "Cl": "chloride", "Br": "bromide", "I": "iodide"}
_COVERED = frozenset("H C N O F P S Cl Br I".split())
_NONMETALS = _COVERED | frozenset("He B Ne Si Ar As Se Kr Te Xe At Rn Ge".split())
# Metals that form simple salts. All others may hold a complex together.
_SALTS = frozenset("Mg Ca Sr Ba".split())
WATER = "crystal-water"
_SETTINGS = (
    "components",
    "stereo",
    "protonation",
    "natural_masses",
    "forcefield",
    "charges",
)
_FIELD = "openff-2.2.1"
_SEED = 42
# AM1-BCC of this many atoms takes seconds. Larger molecules are calculated by the study.
_QUICK = 25
_LARGE = 150  # heavy atoms
_COUNT = "(?:hemi|mono|di|tri|tetra|penta|hexa|hepta|octa|nona|deca|sesqui)?"
_COUNTERPARTS = re.compile(
    f"{_COUNT}(?:(?:lithium|sodium|potassium|rubidium|ca?esium)|(?:hydro)?"
    "(?:fluoride|chloride|bromide|iodide)|hydrate)|ammonium|anhydrous|salt",
    re.IGNORECASE,
)


def short_name(title: str) -> str:
    """Make the name of a study block from a database title: 'Ibuprofen, (+-)-' is ibuprofen."""
    text = unicodedata.normalize("NFKD", title).encode("ascii", "ignore").decode()
    text = re.split(r"[,;] ", text + " ")[0].split(";")[0]
    text = re.sub(r"\([-+0-9RSEZracl,' /*]*\)-?", "", text)
    text = re.sub(r"[^A-Za-z0-9_]+", "-", text)
    text = re.sub(r"^[^A-Za-z]+", "", text).strip("-_")
    # A single capital letter in front, as in L-alanine or N-methyl, carries a meaning.
    parts = text.split("-")
    kept = 0
    while kept < len(parts) and re.fullmatch("DL|[A-Z]", parts[kept]):
        kept += 1
    parts[kept:] = [p.casefold() for p in parts[kept:]]
    text = "-".join(parts)
    if len(text) > 20:
        cut = text[:21].rfind("-")
        text = text[: cut if cut > 9 else 20].strip("-_")
    return text or "molecule"


def _package(name: str) -> bool:
    """Report an installed package without importing it."""
    try:
        return find_spec(name) is not None
    except (ImportError, ValueError):
        return False


@dataclass
class _Part:
    """One kind of component and how often the record holds it."""

    name: str
    role: str  # molecule, ion, acid (HCl and its relatives) or water
    count: int
    mol: Any = field(repr=False)
    symbol: str = ""

    @property
    def formula(self) -> str:
        """Return the formula with its charge."""
        found = import_module("rdkit.Chem.rdMolDescriptors").CalcMolFormula(self.mol)
        return str(found)


class _Desk:
    """Collect changes, options and problems while a compound is prepared."""

    def __init__(self, choices: Mapping[str, Any]) -> None:
        for key in choices:
            if key not in _SETTINGS:
                near = get_close_matches(key, _SETTINGS, 1)
                hint = f" Did you mean {near[0]}?" if near else ""
                raise PreparationError(
                    f"{key}: no choice of a compound.{hint} Use {', '.join(_SETTINGS)}."
                )
        self.given = choices
        self.changes: list[Data] = []
        self.options: list[Data] = []
        self.problems: list[Data] = []

    def by(self, setting: str) -> str:
        """Name who decided: the researcher only if this choice was passed in."""
        return "researcher" if setting in self.given else "program"

    def change(
        self, what: str, subject: str, reason: str, by: str, setting: str | None = None
    ) -> None:
        """Add one row that the researcher can read."""
        self.changes.append(
            dict(what=what, subject=subject, reason=reason, by=by, setting=setting)
        )

    def error(self, message: str, fix: str) -> None:
        """Block the study."""
        self.problems.append(dict(severity="error", message=message, fix=fix))

    def warn(self, message: str, fix: str) -> None:
        """Say what is risky and let the researcher decide."""
        self.problems.append(dict(severity="warning", message=message, fix=fix))

    def option(
        self,
        setting: str,
        kind: str,
        label: str,
        about: str,
        values: list[Any],
        default: Any,
    ) -> Any:
        """Offer a choice and return its present value."""
        value = self.given.get(setting, default)
        allowed = [v[0] for v in values]
        if kind == "yes":
            good = type(value) is bool
            text = "true or false"
        elif kind == "many":
            good = isinstance(value, list) and all(v in allowed for v in value)
            value = [v for v in allowed if v in value] if good else value
            text = ", ".join(allowed)
        else:
            good = isinstance(value, str) and value in allowed
            text = ", ".join(allowed)
        if not good:
            raise PreparationError(f"{setting}: {value!r} is not offered. Choose {text}.")
        self.options.append(
            dict(
                setting=setting,
                type=kind,
                label=label,
                help=about,
                values=values,
                value=value,
            )
        )
        return value

    @property
    def blocked(self) -> bool:
        """Report an error that a study cannot pass."""
        return any(p["severity"] == "error" for p in self.problems)


# Reading


def _read(data: bytes, suffix: str) -> tuple[Any, str, bool]:
    """Return the structure, its title and whether it brings its own coordinates."""
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise PreparationError("This is not a text file. Use SMILES or SDF.") from None
    if not text.strip():
        raise PreparationError("The file is empty. Use SMILES or SDF.")
    chem = import_module("rdkit.Chem")
    if suffix == ".smi":
        rows = [row.strip() for row in text.splitlines() if row.strip()]
        if len(rows) > 1:
            raise PreparationError(
                f"The file holds {len(rows)} molecules. Write each one to its own file. A "
                "salt is one line, with a dot between its parts."
            )
        word, _, title = (
            rows[0].partition(" ") if " " in rows[0] else rows[0].partition("\t")
        )
        if title.strip().startswith("|"):
            raise PreparationError(
                "The part between | signs is a SMILES extension for mixtures, polymers or "
                "unknown groups. It is not read. Write one exact structure."
            )
        params = chem.SmilesParserParams()
        params.parseName = params.allowCXSMILES = False
        mol = chem.MolFromSmiles(word, params)
        if mol is None:
            params.sanitize = False
            raise PreparationError(
                f"{word[:60]} is not a valid SMILES. "
                + _complaint(chem.MolFromSmiles(word, params))
            )
        return mol, title.strip(), False
    records = [r for r in re.split(r"(?m)^\$\$\$\$.*$", text) if r.strip()]
    if len(records) > 1:
        raise PreparationError(
            f"The file holds {len(records)} molecules. Save the one you need in its own file."
        )
    # Only the line ends may change here. The first line can be empty.
    block = "\n".join(records[0].splitlines()) + "\n"
    try:
        mol = chem.MolFromMolBlock(block, removeHs=False)
        rough = chem.MolFromMolBlock(block, removeHs=False, sanitize=False)
    except (RuntimeError, ValueError):
        mol = rough = None
    if mol is None:
        raise PreparationError(f"This is not a valid SDF record. {_complaint(rough)}")
    if any(str(g.GetProp("TYPE")) in ("SRU", "MON", "COP") for g in _groups(mol)):
        raise PreparationError(
            "This record describes a polymer by its repeat unit. Write a chain of a definite "
            "length with its end groups."
        )
    title = block.split("\n", 1)[0].strip()
    solid = False
    if mol.GetNumConformers():
        rows3 = mol.GetConformer().GetPositions()
        solid = mol.GetNumAtoms() == 1 or bool(abs(rows3[:, 2]).max() > 0.01)
    if solid:
        chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
        return mol, title, True
    # A drawing defines the formula and its stereo marks only.
    return chem.MolFromSmiles(chem.MolToSmiles(chem.RemoveHs(mol))), title, False


def _groups(mol: Any) -> list[Any]:
    found = import_module("rdkit.Chem").GetMolSubstanceGroups(mol)
    return [g for g in found if g.HasProp("TYPE")]


def _complaint(rough: Any) -> str:
    """Say in words why RDKit refused a structure."""
    if rough is None:
        return "Check the brackets, ring numbers and element symbols."
    found = import_module("rdkit.Chem").DetectChemistryProblems(rough)
    return f"{found[0].Message()}." if found else "Check the structure."


def _elements(mol: Any) -> set[str]:
    return {a.GetSymbol() for a in mol.GetAtoms()}


def _named(symbols: Iterable[str]) -> str:
    """Write element names, for example platinum (Pt)."""
    table = import_module("rdkit.Chem").GetPeriodicTable()
    return ", ".join(
        f"{table.GetElementName(table.GetAtomicNumber(s)).casefold()} ({s})"
        for s in sorted(symbols)
    )


# Structures that no choice can turn into a study


def _refusals(desk: _Desk, mol: Any) -> Any:
    """Explain what stops this structure. Return it without isotopes if that was chosen."""
    chem = import_module("rdkit.Chem")
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        desk.error(
            "The structure has open places (*), as in a polymer or a family of compounds.",
            "Write one exact molecule: for a polymer a chain of a definite length with its "
            "end groups.",
        )
        return mol
    metals = {
        a.GetSymbol()
        for a in mol.GetAtoms()
        if a.GetSymbol() not in _NONMETALS
        and (a.GetSymbol(), a.GetFormalCharge()) not in IONS
        or ((a.GetSymbol(), 1) in IONS and a.GetDegree())
    }
    if metals:
        _metal(desk, mol, metals)
        return mol
    lonely = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    if lonely:
        count = "1 unpaired electron" if lonely == 1 else f"{lonely} unpaired electrons"
        desk.error(
            f"The structure has {count}. OpenFF was made for molecules without them.",
            "Check whether a hydrogen atom is missing. For a real radical calculate the "
            f"electrons: study: energy with multiplicity: {lonely + 1}.",
        )
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        natural = desk.option(
            "natural_masses",
            "yes",
            "Use natural masses",
            "The force field is the same for all isotopes. Only the masses differ, and with "
            "them the speed of motion.",
            [],
            False,
        )
        labels = {
            f"{a.GetIsotope()}{a.GetSymbol()}" for a in mol.GetAtoms() if a.GetIsotope()
        }
        if natural:
            mol = chem.Mol(mol)
            for atom in mol.GetAtoms():
                atom.SetIsotope(0)
            # Deuterium became ordinary hydrogen, which needs no atom of its own in SMILES.
            if not mol.GetNumConformers():
                mol = chem.RemoveHs(mol)
            chem.AssignStereochemistry(mol, cleanIt=True, force=True)
            desk.change(
                "removed",
                f"isotope labels {', '.join(sorted(labels))}",
                "natural masses were chosen, so diffusion and vibrations are those of the "
                "ordinary compound",
                desk.by("natural_masses"),
                "natural_masses",
            )
        else:
            desk.error(
                f"The structure has isotope labels ({', '.join(sorted(labels))}). A study uses "
                "natural masses.",
                "Set natural_masses to yes to simulate the ordinary compound.",
            )
    return mol


def _metal(desk: _Desk, mol: Any, metals: set[str]) -> None:
    """Never take a record with a metal apart. Its pieces may be one complex."""
    chem = import_module("rdkit.Chem")
    alkali = {symbol for symbol, charge in IONS if charge > 0}
    pieces = chem.MolToSmiles(mol)
    if metals <= alkali:
        tools = import_module("rdkit.Chem.MolStandardize.rdMolStandardize")
        fixed = chem.MolToSmiles(tools.MetalDisconnector().Disconnect(mol))
        desk.error(
            f"{pieces} shows a bond to {_named(metals)}. In water this is a salt of ions.",
            f"Write the ions with their charges: {fixed}",
        )
        return
    fix = "Choose a compound without this metal."
    parts = chem.GetMolFrags(mol, asMols=True)
    organic = [p for p in parts if any(a.GetSymbol() == "C" for a in p.GetAtoms())]
    alone = all(a.GetDegree() == 0 for a in mol.GetAtoms() if a.GetSymbol() in metals)
    if metals <= _SALTS and alone and organic:
        main = chem.MolToSmiles(max(organic, key=lambda p: p.GetNumHeavyAtoms()))
        fix = (
            f"If {_named(metals)} only balances the charge, prepare the organic ion alone: "
            f"{main}. The study can balance it with sodium or chloride."
        )
    elif not metals <= _SALTS:
        fix += (
            " No route of Kidepolku has parameters for it at present. The program xtb "
            "(GFN2-xTB) covers metals up to radon and can be used by itself."
        )
    desk.error(
        f"The record contains {_named(metals)}: {pieces}. A metal can hold the pieces "
        "together as one complex, so nothing was taken apart. OpenFF has no parameters for "
        "this metal.",
        fix,
    )


# Components


def _parts(mol: Any, title: str, name: str) -> list[_Part]:
    """Group equal components, in the order of the record, and name them."""
    chem = import_module("rdkit.Chem")
    found: dict[str, _Part] = {}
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
        found[key] = _Part(label, role, 1, piece, symbol)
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


def _formula_name(part: _Part) -> str:
    text = re.sub(r"[+-].*$", "", part.formula)
    return text[:20] if text[:1].isalpha() else "molecule"


def _choose(desk: _Desk, parts: list[_Part]) -> list[_Part]:
    """Let the researcher leave out components, and reduce equal multiples."""
    if len(parts) == 1:
        if parts[0].role == "water":
            desk.error(
                "This record is water.",
                "Write 'molecule water: 500' with 'model: TIP3P' in a study with a box.",
            )
        return parts
    values = [[p.name, f"{p.count} × {p.name}, {p.formula}"] for p in parts]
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
        text = f"{part.count} {part.name}, {part.formula}"
        source = "researcher" if by == "researcher" else "source"
        desk.change("kept", text, "a separate part of the record", source, "components")
    return kept


def _enough(desk: _Desk, parts: Sequence[_Part]) -> None:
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
            "Choose one of them in components. Its charge is balanced with sodium or chloride.",
        )


# Stereo and protons


def _stereo(desk: _Desk, parts: Sequence[_Part]) -> None:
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
        if unwritten(part.mol):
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
    desk: _Desk,
    opened: list[tuple[_Part, list[Isomer]]],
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


def _protons(desk: _Desk, parts: list[_Part], solid: bool) -> list[_Part]:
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
        if not steps or not neutral:
            charge = chem.GetFormalCharge(part.mol)
            desk.change(
                "kept",
                f"the given protonation of {part.name}, charge {charge:+d} e"
                if charge
                else f"the given protonation of {part.name}, no net charge",
                "the rules find nothing to change at pH 7" if not steps else "as given",
                "source",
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


def _halides(desk: _Desk, parts: list[_Part]) -> list[_Part]:
    """Turn HCl and its relatives into the ion that they are in water."""
    kept: list[_Part] = []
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
    if plain.GetNumHeavyAtoms() > _LARGE or plain.HasSubstructMatch(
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


# Parameters


def _fields() -> list[str]:
    """List installed OpenFF versions that keep bonds to hydrogen fixed, the newest first."""
    if not (_package("openff") and _package("openmm")):
        return [_FIELD]
    try:
        smirnoff = import_module("openff.toolkit.typing.engines.smirnoff")
    except ImportError:
        return [_FIELD]
    names = {
        name.removesuffix(".offxml")
        for name in smirnoff.get_available_force_fields()
        if re.fullmatch(r"openff-[0-9]+\.[0-9]+\.[0-9]+\.offxml", name)
    }
    return sorted(
        names, key=lambda n: [int(x) for x in n[7:].split(".")], reverse=True
    ) or [_FIELD]


@lru_cache(maxsize=64)
def _species(lines: tuple[str, ...], sdf: bytes | None) -> Species:
    """Build the parameters with the same call as a study. AM1-BCC is slow, so remember them."""
    build = import_module("kidepolku._build")
    text = "molecule molecule: 1\n" + "".join(f"  {line}\n" for line in lines)
    (block,) = blocks(number_lines(text))
    with tempfile.TemporaryDirectory() as folder:
        if sdf is not None:
            (Path(folder) / "molecule.sdf").write_bytes(sdf)
        found: Species = build.species(block, Path(folder), _SEED)[0]
    return found


def _try(lines: Sequence[str], sdf: bytes | None) -> Species | str:
    """Return the species, or what the study would say."""
    if sdf is not None:
        lines = ["file: molecule.sdf", *lines[1:]]
    try:
        return _species(tuple(lines), sdf)
    except StudyError as exc:
        return str(exc)


def _sdf(mol: Any, title: str, shape: Any = None) -> bytes:
    """Write one record with explicit hydrogen atoms. Lengths of shape are nm."""
    chem = import_module("rdkit.Chem")
    mol = chem.Mol(mol)
    if shape is not None:
        conformer = chem.Conformer(mol.GetNumAtoms())
        conformer.Set3D(True)
        for i, point in enumerate(shape):
            conformer.SetAtomPosition(i, [10 * float(x) for x in point])
        mol.RemoveAllConformers()
        mol.AddConformer(conformer, assignId=True)
    mol.SetProp("_Name", title)
    return (str(chem.MolToMolBlock(mol)) + "$$$$\n").encode("ascii")


def _split_charge(mol: Any) -> bool:
    """Report a molecule with an ammonium-like proton and an anionic atom elsewhere."""
    chem = import_module("rdkit.Chem")
    return all(
        mol.HasSubstructMatch(chem.MolFromSmarts(smarts))
        for smarts in ("[#7+;!H0]", "[O-,S-,N-,n-;!$(*~[+])]")
    )


@lru_cache(maxsize=64)
def _proton_moves(sdf: bytes, charge: int) -> bool:
    """Repeat the geometry step of AM1-BCC and look for a proton that changed its place.

    AmberTools relaxes the molecule in vacuum, where a zwitterion is not stable. The charges
    of the changed molecule look normal, so only the geometry shows the mistake.
    """
    chem = import_module("rdkit.Chem")
    mol = chem.MolFromMolBlock(sdf.decode(), removeHs=False)
    command = ["antechamber", "-i", "m.sdf", "-fi", "sdf", "-o", "m.mol2", "-fo", "mol2"]
    command += ["-pf", "yes", "-dr", "n", "-c", "bcc", "-nc", str(charge)]
    command[0] = shutil.which("antechamber") or command[0]
    with tempfile.TemporaryDirectory() as folder:
        (Path(folder) / "m.sdf").write_bytes(sdf)
        subprocess.run(command, cwd=folder, capture_output=True, check=True, timeout=600)
        rows = (Path(folder) / "sqm.pdb").read_text(encoding="utf-8").splitlines()
    places = [
        tuple(float(row[i : i + 8]) for i in (30, 38, 46))
        for row in rows
        if row.startswith(("ATOM", "HETATM"))
    ]
    return any(
        math.dist(places[b.GetBeginAtomIdx()], places[b.GetEndAtomIdx()]) > 1.3
        for b in mol.GetBonds()
        if 1 in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum())
    )


def _explain(desk: _Desk, part: _Part, text: str, smiles: str, wanted: str) -> None:
    """Turn a message of OpenFF into the element or the group that has no parameters."""
    if missing := _elements(part.mol) - _COVERED:
        shells = import_module("kidepolku._electrons").basis_set("def2-SVP", None)[1]
        charge = import_module("rdkit.Chem").GetFormalCharge(part.mol)
        fix = (
            "Choose a compound without it. The program xtb (GFN2-xTB) covers it and can be "
            "used by itself."
        )
        if _elements(part.mol) <= shells.keys() and not charge:
            fix = (
                "Its geometry and energy can be calculated without a force field. In the "
                f"language editor write study: optimize / smiles: {smiles} / method: PBE0 / "
                "basis: def2-SVP / engine: PySCF."
            )
        desk.error(f"{wanted} has no parameters for {_named(missing)} in {part.name}.", fix)
        return
    terms = re.search(
        r"(Bond|Angle|ProperTorsion|vdW|Constraint)\w* was not able to find parameters.*?"
        r"names and elements (.*?),? *(?:\n|$)",
        text,
        re.DOTALL,
    )
    if terms:
        kind = {"ProperTorsion": "torsion", "vdW": "Lennard-Jones"}.get(
            terms[1], terms[1].casefold()
        )
        atoms = ", ".join(re.findall(r"([A-Z][a-z]?)\)", terms[2]))
        desk.error(
            f"{wanted} has no {kind} parameters for the atoms {atoms} in {part.name}.",
            "Try another version in forcefield, or choose a compound without this group.",
        )
    elif "constraint with no distance" in text:
        desk.error(
            f"{wanted} has no parameters for a bond to hydrogen in {part.name}.",
            "Try another version in forcefield, or choose another compound.",
        )
    elif "sqm" in text or "ntechamber" in text:
        desk.error(
            f"AmberTools found no AM1-BCC charges for {part.name}.",
            "Set charges to Gasteiger, or check the charge and the structure.",
        )
    elif "onformer" in text:
        desk.error(
            f"RDKit found no three-dimensional shape for {part.name}.",
            "Choose another stereoisomer, or give an SDF file with coordinates.",
        )
    else:
        plain = " ".join(
            re.sub(r"^molecule molecule: (OpenFF stopped\. )?", "", text).split()
        )
        desk.error(
            f"{part.name}: {plain[:300]}", "Check the structure, or choose another one."
        )


def _charges(desk: _Desk, molecules: list[tuple[_Part, str, Any]], field_name: str) -> str:
    """Offer the charge methods that can run here. The slow one is the better one."""
    values = [["Gasteiger", "Gasteiger, at once"]]
    about = (
        "OpenFF was fitted with AM1-BCC charges. They need AmberTools, which exists for "
        "Linux only. Gasteiger charges work everywhere and are good for a first try."
    )
    default, reason = "Gasteiger", "AmberTools was not found, which AM1-BCC charges need"
    ready = bool(shutil.which("antechamber") and shutil.which("sqm"))
    atoms = max(mol.GetNumAtoms() for _, _, mol in molecules)
    if ready:
        values.insert(0, ["AM1-BCC", "AM1-BCC, made for OpenFF"])
        default, reason = "AM1-BCC", "OpenFF was fitted with these charges"
        about += (
            " AM1-BCC takes seconds for 20 atoms and minutes for 40 or more: 145 s for 43 atoms "
            "and 257 s for 68 atoms were measured on a busy core."
        )
        moved, unsure = _zwitterions(molecules, field_name)
        if moved or unsure:
            default = "Gasteiger"
            reason = (
                "AM1-BCC relaxes a molecule in vacuum. There "
                + ("a proton moved" if moved else "a proton can move")
                + " from the ammonium to the acid group, and the charges would belong to "
                "another molecule"
            )
    value = str(desk.option("charges", "one", "Partial charges", about, values, default))
    if ready and value == "AM1-BCC":
        if moved:
            desk.error(
                f"AM1-BCC charges are wrong for {', '.join(moved)}. During its relaxation in "
                "vacuum a proton moved from the ammonium to the acid group.",
                "Set charges to Gasteiger.",
            )
        elif unsure:
            desk.warn(
                f"{', '.join(unsure)} carries both charges. AM1-BCC relaxes it in vacuum, where "
                "a proton can move from the ammonium to the acid group. This was not checked.",
                "Set charges to Gasteiger, or compare the charges of both groups with a small "
                "amino acid.",
            )
        if atoms > _QUICK:
            desk.warn(
                f"AM1-BCC charges for {atoms} atoms are calculated when the study is checked. "
                "That takes minutes on one core.",
                "Wait for it, or set charges to Gasteiger for a first try.",
            )
    subject = f"{value} partial charges"
    chosen = "charges" in desk.given
    desk.change(
        "chosen",
        subject,
        "your choice" if chosen else reason,
        desk.by("charges"),
        "charges",
    )
    return value


def _zwitterions(
    molecules: list[tuple[_Part, str, Any]], field_name: str
) -> tuple[list[str], list[str]]:
    """Return names of molecules whose AM1-BCC charges are wrong, and those not checked."""
    moved, unsure = [], []
    for part, smiles, mol in molecules:
        if not _split_charge(mol):
            continue
        if mol.GetNumAtoms() > _QUICK:
            unsure.append(part.name)
            continue
        if smiles:
            lines = [f"smiles: {smiles}", f"forcefield: {field_name}", "charges: Gasteiger"]
            found = _try(lines, None)
            if isinstance(found, str):
                continue  # The missing parameter is reported by the build.
            data = _sdf(mol, part.name, found.shape)
        else:
            data = _sdf(mol, part.name)
        charge = int(import_module("rdkit.Chem").GetFormalCharge(mol))
        try:
            if _proton_moves(data, charge):
                moved.append(part.name)
        except (OSError, subprocess.SubprocessError, ValueError):
            unsure.append(part.name)
    return moved, unsure


# The review


def review(
    data: bytes, suffix: str, name: str, source: dict[str, Any], choices: dict[str, Any]
) -> Prepared:
    """Prepare a compound. Everything that is unusual comes back as a change or a problem."""
    try:
        chem = chemistry()
    except RuntimeError as exc:
        raise PreparationError(
            "RDKit reads small molecules and is not installed in the version that Kidepolku "
            "needs. Run: python -m pip install 'kidepolku[rdkit]'"
        ) from exc
    desk = _Desk(choices)
    mol, title, solid = _read(data, suffix)
    title = title if re.search(r"[^\W\d_]", title) else name
    if solid:
        source = dict(source)
    else:
        source = dict(source, origin="calculated")
    deposited = mol.GetNumAtoms(onlyExplicit=False)
    files = {f"{name}.original{suffix}": data}
    mol = _refusals(desk, mol)
    if solid and not desk.blocked:
        full = chem.AddHs(mol, addCoords=True)
        if added := full.GetNumAtoms() - mol.GetNumAtoms():
            desk.change(
                "added",
                f"{added} hydrogen atoms",
                "the file has none for these places. Their positions follow from the bonds",
                "program",
            )
        mol = full
    rows: list[Data] = []
    width = 0.0
    if not desk.blocked:
        parts = _choose(desk, _parts(mol, title, name))
        if not desk.blocked:
            _enough(desk, parts)
            _stereo(desk, parts)
            parts = _protons(desk, parts, solid)
            rows, width = _rows(desk, parts, name, solid, files)
    if desk.blocked:
        rows = []
    else:
        shown = {o["setting"] for o in desk.options}
        for setting in choices.keys() - shown:
            desk.warn(
                f"{setting}: this compound leaves nothing to choose here. Your choice has no "
                "effect.",
                f"Remove {setting}.",
            )
    total = sum(row["atoms"] * row["count"] for row in rows)
    return Prepared(
        record(
            name=name,
            kind="molecule",
            title=title,
            source=source,
            atoms=dict(deposited=deposited, total=total or deposited),
            changes=desk.changes,
            options=desk.options,
            choices={o["setting"]: o["value"] for o in desk.options},
            problems=desk.problems,
            molecules=rows,
            extent_nm=width,
            files=files,
            tools=_tools(),
        ),
        files,
    )


def _rows(
    desk: _Desk, parts: list[_Part], name: str, solid: bool, files: dict[str, bytes]
) -> tuple[list[Data], float]:
    """Write the molecule blocks and prove that a study accepts them."""
    chem = import_module("rdkit.Chem")
    build = import_module("kidepolku._build")
    molecules: list[tuple[_Part, str, Any]] = []
    for part in parts:
        if part.role != "molecule":
            continue
        smiles = "" if solid else chem.MolToSmiles(chem.RemoveHs(part.mol))
        shown = part.mol if solid else chem.AddHs(chem.MolFromSmiles(smiles))
        molecules.append((part, smiles, shown))
    if desk.blocked or not molecules:
        return [], 0.0
    for part, _, _ in molecules:
        if (heavy := part.mol.GetNumHeavyAtoms()) > _LARGE:
            desk.warn(
                f"{part.name} has {heavy} heavy atoms. One shape made from its formula says "
                "little about such a flexible molecule, and its parameters take long.",
                "For a protein use its PDB or AlphaFold entry. Otherwise plan long runs from "
                "several starting shapes.",
            )
    field_name = _field(desk)
    charges = _charges(desk, molecules, field_name)
    rows: list[Data] = []
    width = 0.0
    for part in parts:
        if part.role != "molecule":
            symbol = part.symbol
            charge = next((q for s, q in IONS if s == symbol), 0)
            model = (
                "TIP3P" if part.role == "water" else symbol + ("+" if charge > 0 else "-")
            )
            mass = build.WEIGHTS[symbol] + (2 * build.WEIGHTS["H"] if not charge else 0)
            rows.append(
                dict(
                    name=part.name,
                    count=part.count,
                    lines=[f"model: {model}"],
                    charge=charge,
                    atoms=1 if charge else 3,
                    mass=mass,
                )
            )
            continue
        smiles, shown = next((s, m) for p, s, m in molecules if p is part)
        file = f"{name}.prepared.sdf" if len(molecules) == 1 else f"{name}.{part.name}.sdf"
        sdf = _sdf(shown, part.name) if solid else None
        first = f"file: {file}" if solid else f"smiles: {smiles}"
        lines = [first, f"forcefield: {field_name}", f"charges: {charges}"]
        # The force field terms do not depend on the charges, so a slow method can wait.
        quick = charges == "Gasteiger" or shown.GetNumAtoms() <= _QUICK
        found = _try(lines if quick else [*lines[:2], "charges: Gasteiger"], sdf)
        if isinstance(found, str):
            _explain(desk, part, found, smiles, field_name)
            continue
        charge = chem.GetFormalCharge(shown)
        if [s.element for s in found.sites] != [
            a.GetSymbol() for a in shown.GetAtoms()
        ] or (round(found.charge) != charge):
            desk.error(
                f"{part.name}: OpenFF reads another molecule than the one shown here.",
                "Please report this SMILES.",
            )
            continue
        files[file] = sdf if sdf is not None else _sdf(shown, part.name, found.shape)
        width = max(width, extent(found.shape))
        rows.append(
            dict(
                name=part.name,
                count=part.count,
                lines=lines,
                charge=charge,
                atoms=len(found.sites),
                mass=round(found.mass, 6),
            )
        )
    if rows and not solid:
        desk.change(
            "predicted",
            "the starting shape",
            "one conformer from RDKit (ETKDG). Minimization and the run change it",
            "program",
        )
    return rows, width


def _field(desk: _Desk) -> str:
    """Offer the installed OpenFF versions."""
    if not (_package("openff") and _package("openmm")):
        desk.error(
            "OpenFF assigns the parameters of molecules and is not installed.",
            "Run: python -m pip install 'kidepolku[openff]'",
        )
    names = _fields()
    value = str(
        desk.option(
            "forcefield",
            "one",
            "Force field",
            "OpenFF versions that are installed here. Use one version for all studies that "
            "you compare.",
            [[n, n] for n in names],
            _FIELD if _FIELD in names else names[0],
        )
    )
    desk.change(
        "chosen",
        f"force field {value}",
        "your choice" if "forcefield" in desk.given else "the tested version of Kidepolku",
        desk.by("forcefield"),
        "forcefield",
    )
    return value


def _tools() -> dict[str, str]:
    """Name the versions that decide the result."""
    found = {}
    for package in ("rdkit", "openff-toolkit", "openff-forcefields", "openmm"):
        try:
            found[package] = version(package)
        except PackageNotFoundError:
            continue
    return found


def drawing(found: Prepared) -> str:
    """Return an SDF record to show: the prepared shape, or a flat drawing of the input.

    A structure with open questions has no shape yet, so none is invented.
    """
    name = found.record["name"]
    for file, data in found.files.items():
        if file.endswith(".sdf") and not file.startswith(f"{name}.original"):
            return data.decode("ascii")
    chem = chemistry()
    file, data = next(iter(found.files.items()))
    mol, _, solid = _read(data, Path(file).suffix)
    if not solid:
        import_module("rdkit.Chem.rdDepictor").Compute2DCoords(mol)
    return str(chem.MolToMolBlock(mol)) + "$$$$\n"
