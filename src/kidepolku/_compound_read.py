"""Read a SMILES or SDF record and refuse what no choice can turn into a study."""

from __future__ import annotations

import math
import re
import unicodedata
from collections.abc import Iterable, Mapping
from difflib import get_close_matches
from importlib import import_module
from typing import Any

from ._prepare import PreparationError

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
# Elements with bonded parameters in OpenFF.
COVERED = frozenset("H C N O F P S Cl Br I".split())
_NONMETALS = COVERED | frozenset("He B Ne Si Ar As Se Kr Te Xe At Rn Ge".split())
# Metals that form simple salts. All others may hold a complex together.
_SALTS = frozenset("Mg Ca Sr Ba".split())
_SETTINGS = (
    "components",
    "stereo",
    "protonation",
    "natural_masses",
    "forcefield",
    "charges",
)


def short_name(title: str, limit: int = 20) -> str:
    """Make a name from a database title, so that 'Ibuprofen, (+-)-' becomes ibuprofen.

    A block of a study takes 20 characters and the files of a preparation take 40.
    """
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
    if len(text) > limit:
        cut = text[: limit + 1].rfind("-")
        text = text[: cut if cut >= limit // 2 else limit].strip("-_")
    return text or "molecule"


class Desk:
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


def read(data: bytes, suffix: str) -> tuple[Any, str, bool]:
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
    if mol.GetNumConformers():
        place = mol.GetConformer()
        points = place.GetPositions()
        # A flat molecule has no height either, but then the file says 3D itself.
        if place.Is3D() or abs(points[:, 2]).max() > 0.01:
            _angstrom(mol, points)
            chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
            return mol, title, True
    # A drawing defines the formula and its stereo marks only.
    return chem.MolFromSmiles(chem.MolToSmiles(chem.RemoveHs(mol))), title, False


def _angstrom(mol: Any, points: Any) -> None:
    """Refuse bonds that no molecule has, as in a file written in nm or bohr by mistake."""
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        length = math.dist(points[i], points[j])
        if not 0.6 < length < 3.0:
            raise PreparationError(
                f"The atoms {i + 1} and {j + 1} are bonded and {length:.3g} angstrom apart. "
                "Check the file. SDF files hold angstrom."
            )


def _groups(mol: Any) -> list[Any]:
    found = import_module("rdkit.Chem").GetMolSubstanceGroups(mol)
    return [g for g in found if g.HasProp("TYPE")]


def _complaint(rough: Any) -> str:
    """Say in words why RDKit refused a structure."""
    if rough is None:
        return "Check the brackets, ring numbers and element symbols."
    found = import_module("rdkit.Chem").DetectChemistryProblems(rough)
    return f"{found[0].Message()}." if found else "Check the structure."


def elements(mol: Any) -> set[str]:
    return {a.GetSymbol() for a in mol.GetAtoms()}


def named(symbols: Iterable[str]) -> str:
    """Write element names, for example platinum (Pt)."""
    table = import_module("rdkit.Chem").GetPeriodicTable()
    return ", ".join(
        f"{table.GetElementName(table.GetAtomicNumber(s)).casefold()} ({s})"
        for s in sorted(symbols)
    )


def refusals(desk: Desk, mol: Any) -> Any:
    """Explain what stops this structure. Return it without isotopes if that was chosen."""
    chem = import_module("rdkit.Chem")
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        desk.error(
            "The structure has open places (*), as in a polymer or a family of compounds.",
            "Write one exact molecule: for a polymer a chain of a definite length with its "
            "end groups.",
        )
        return mol
    if any(
        a.GetAtomicNum() == 1 and a.GetFormalCharge() == 1 and not a.GetDegree()
        for a in mol.GetAtoms()
    ):
        rest = [
            piece
            for piece in chem.GetMolFrags(mol, asMols=True)
            if any(a.GetAtomicNum() > 1 for a in piece.GetAtoms())
        ]
        tools = import_module("rdkit.Chem.MolStandardize.rdMolStandardize")
        neutral = ".".join(chem.MolToSmiles(tools.Uncharger().uncharge(p)) for p in rest)
        desk.error(
            "The record has a free proton (H+). In water it sits on an acid group, a base or "
            "a water molecule.",
            f"Write it at its place, for example {neutral}"
            if neutral
            else "Choose the acid itself.",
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


def _metal(desk: Desk, mol: Any, metals: set[str]) -> None:
    """Never take a record with a metal apart. Its pieces may be one complex."""
    chem = import_module("rdkit.Chem")
    alkali = {symbol for symbol, charge in IONS if charge > 0}
    pieces = chem.MolToSmiles(mol)
    if metals <= alkali and all(
        a.GetDegree() == 0 for a in mol.GetAtoms() if a.GetSymbol() in metals
    ):
        ions = ", ".join(f"[{symbol}+]" for symbol in sorted(metals))
        desk.error(
            f"{pieces} has neutral atoms of {named(metals)}. That is a metal, not a salt.",
            f"Write the ion if you mean a salt: {ions}",
        )
        return
    if metals <= alkali:
        tools = import_module("rdkit.Chem.MolStandardize.rdMolStandardize")
        fixed = chem.MolToSmiles(tools.MetalDisconnector().Disconnect(mol))
        desk.error(
            f"{pieces} shows a bond to {named(metals)}. In water this is a salt of ions.",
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
            f"If {named(metals)} only balances the charge, prepare the organic ion alone: "
            f"{main}. The study can balance it with sodium or chloride."
        )
    elif not metals <= _SALTS:
        fix += (
            " No route of Kidepolku has parameters for it at present. The program xtb "
            "(GFN2-xTB) covers metals up to radon and can be used by itself."
        )
    desk.error(
        f"The record contains {named(metals)}: {pieces}. A metal can hold the pieces "
        "together as one complex, so nothing was taken apart. OpenFF has no parameters for "
        "this metal.",
        fix,
    )
