"""Assign OpenFF parameters and charges with the call of a study, and explain a failure."""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
from collections.abc import Sequence
from functools import lru_cache
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path
from typing import Any

from ._blocks import blocks, number_lines
from ._build import species
from ._compound_parts import Part
from ._compound_read import COVERED, Desk, elements, named
from ._electrons import basis_set
from ._setup import Species

_FIELD = "openff-2.2.1"
_SEED = 42
# AM1-BCC of this many atoms takes seconds. Larger molecules are calculated by the study.
QUICK = 25


def _package(name: str) -> bool:
    """Report an installed package without importing it."""
    try:
        return find_spec(name) is not None
    except (ImportError, ValueError):
        return False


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


def amber_tools() -> bool:
    """Report the two programs that AM1-BCC needs."""
    return bool(shutil.which("antechamber") and shutil.which("sqm"))


@lru_cache(maxsize=64)
def _species(lines: tuple[str, ...], sdf: bytes | None) -> Species:
    """Build the parameters with the same call as a study. AM1-BCC is slow, so remember them."""
    text = "molecule molecule: 1\n" + "".join(f"  {line}\n" for line in lines)
    (block,) = blocks(number_lines(text))
    with tempfile.TemporaryDirectory() as folder:
        if sdf is not None:
            (Path(folder) / "molecule.sdf").write_bytes(sdf)
        found: Species = species(block, Path(folder), _SEED, ())[0]
    return found


def assign(lines: Sequence[str], sdf: bytes | None) -> Species | str:
    """Return the species, or what the study would say."""
    if sdf is not None:
        lines = ["file: molecule.sdf", *lines[1:]]
    try:
        return _species(tuple(lines), sdf)
    except ValueError as exc:
        return str(exc)


def sdf_record(mol: Any, title: str, shape: Any = None) -> bytes:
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


def explain(desk: Desk, part: Part, text: str, smiles: str, wanted: str) -> None:
    """Turn a message of OpenFF into the element or the group that has no parameters."""
    if missing := elements(part.mol) - COVERED:
        shells = basis_set("def2-SVP", None)[1]
        charge = import_module("rdkit.Chem").GetFormalCharge(part.mol)
        fix = (
            "Choose a compound without it. The program xtb (GFN2-xTB) covers it and can be "
            "used by itself."
        )
        if elements(part.mol) <= shells.keys() and not charge:
            fix = (
                "Its geometry and energy can be calculated without a force field. In the "
                f"language editor write study: optimize / smiles: {smiles} / method: PBE0 / "
                "basis: def2-SVP / engine: PySCF."
            )
        desk.error(f"{wanted} has no parameters for {named(missing)} in {part.name}.", fix)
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
    elif "NaN" in text:
        desk.error(
            f"Gasteiger has no charges for an atom type in {part.name}, for example phosphorus "
            "or sulfur with six bonds.",
            "Choose AM1-BCC in charges if it is offered, or another compound. For an ionic "
            "liquid acetate, triflate or TFSI work.",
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


def partial_charges(
    desk: Desk, molecules: list[tuple[Part, str, Any]], field_name: str
) -> str:
    """Offer the charge methods that can run here. The slow one is the better one."""
    values = [["Gasteiger", "Gasteiger, at once"]]
    about = (
        "OpenFF was fitted with AM1-BCC charges. They need AmberTools, which exists for "
        "Linux only. Gasteiger charges work everywhere and are good for a first try."
    )
    default, reason = "Gasteiger", "AmberTools was not found, which AM1-BCC charges need"
    ready = amber_tools()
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
        if atoms > QUICK:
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
    molecules: list[tuple[Part, str, Any]], field_name: str
) -> tuple[list[str], list[str]]:
    """Return names of molecules whose AM1-BCC charges are wrong, and those not checked."""
    moved, unsure = [], []
    for part, smiles, mol in molecules:
        if not _split_charge(mol):
            continue
        if mol.GetNumAtoms() > QUICK:
            unsure.append(part.name)
            continue
        if smiles:
            lines = [f"smiles: {smiles}", f"forcefield: {field_name}", "charges: Gasteiger"]
            found = assign(lines, None)
            if isinstance(found, str):
                continue  # The missing parameter is reported by the build.
            data = sdf_record(mol, part.name, found.shape)
        else:
            data = sdf_record(mol, part.name)
        charge = int(import_module("rdkit.Chem").GetFormalCharge(mol))
        try:
            if _proton_moves(data, charge):
                moved.append(part.name)
        except (OSError, subprocess.SubprocessError, ValueError):
            unsure.append(part.name)
    return moved, unsure


def field_of(desk: Desk) -> str:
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
