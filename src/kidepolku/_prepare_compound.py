"""Prepare one compound, salt or hydrate from SMILES or an SDF file, with every decision visible."""

from __future__ import annotations

import re
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

from ._build import WEIGHTS
from ._compound_fields import QUICK, assign, explain, field_of, partial_charges, sdf_record
from ._compound_parts import LARGE, Part, choose, protons, several, split, stereo
from ._compound_read import IONS, Data, Desk, read, refusals, short_name
from ._pack import extent
from ._prepare import PreparationError, Prepared, record
from .bio._graph import chemistry

__all__ = ["drawing", "review", "short_name"]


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
    desk = Desk(choices)
    mol, title, solid = read(data, suffix)
    title = title if re.search(r"[^\W\d_]", title) else name
    if solid:
        source = dict(source)
    else:
        source = dict(source, origin="calculated")
    deposited = mol.GetNumAtoms(onlyExplicit=False)
    files = {f"{name}.original{suffix}": data}
    mol = refusals(desk, mol)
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
        parts = choose(desk, split(mol, title, name))
        if not desk.blocked:
            several(desk, parts)
            stereo(desk, parts)
            parts = protons(desk, parts, solid)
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
    desk: Desk, parts: list[Part], name: str, solid: bool, files: dict[str, bytes]
) -> tuple[list[Data], float]:
    """Write the molecule blocks and prove that a study accepts them."""
    chem = import_module("rdkit.Chem")
    molecules: list[tuple[Part, str, Any]] = []
    for part in parts:
        if part.role != "molecule":
            continue
        smiles = "" if solid else chem.MolToSmiles(chem.RemoveHs(part.mol))
        shown = part.mol if solid else chem.AddHs(chem.MolFromSmiles(smiles))
        molecules.append((part, smiles, shown))
    if desk.blocked:
        return [], 0.0
    for part, _, _ in molecules:
        if (heavy := part.mol.GetNumHeavyAtoms()) > LARGE:
            desk.warn(
                f"{part.name} has {heavy} heavy atoms. One shape made from its formula says "
                "little about such a flexible molecule, and its parameters take long.",
                "For a protein use its PDB or AlphaFold entry. Otherwise plan long runs from "
                "several starting shapes.",
            )
    field_name = charges = ""
    if molecules:
        field_name = field_of(desk)
        charges = partial_charges(desk, molecules, field_name)
    rows: list[Data] = []
    width = 0.0
    for part in parts:
        if part.role != "molecule":
            symbol = part.symbol
            charge = next((q for s, q in IONS if s == symbol), 0)
            model = (
                "TIP3P" if part.role == "water" else symbol + ("+" if charge > 0 else "-")
            )
            mass = WEIGHTS[symbol] + (2 * WEIGHTS["H"] if not charge else 0)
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
        sdf = sdf_record(shown, part.name) if solid else None
        first = f"file: {file}" if solid else f"smiles: {smiles}"
        lines = [first, f"forcefield: {field_name}", f"charges: {charges}"]
        # The force field terms do not depend on the charges, so a slow method can wait.
        quick = charges == "Gasteiger" or shown.GetNumAtoms() <= QUICK
        found = assign(lines if quick else [*lines[:2], "charges: Gasteiger"], sdf)
        if isinstance(found, str):
            explain(desk, part, found, smiles, field_name)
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
        files[file] = sdf if sdf is not None else sdf_record(shown, part.name, found.shape)
        # Several molecules lie side by side, so the box needs the sum of their widths.
        width += part.count * extent(found.shape)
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
    if molecules and not solid:
        desk.change(
            "predicted",
            "the starting shape",
            "one conformer from RDKit (ETKDG). Minimization and the run change it",
            "program",
        )
    return rows, width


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
    mol, _, solid = read(data, Path(file).suffix)
    if not solid:
        import_module("rdkit.Chem.rdDepictor").Compute2DCoords(mol)
    return str(chem.MolToMolBlock(mol)) + "$$$$\n"
