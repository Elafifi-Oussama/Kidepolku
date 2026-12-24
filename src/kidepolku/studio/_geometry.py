"""Small local Cartesian structures. No database or filesystem access from filenames."""

from __future__ import annotations

import base64
import hashlib
import json
import math
from collections import Counter
from dataclasses import dataclass
from itertools import combinations
from typing import Any

from ..bio._graph import chemistry
from ..bio._structure_file import read_structure
from ..molecule import Atom, Bond, Molecule
from ..units import angstrom, nm

Data = dict[str, Any]
PREPARED = "Prepared conformer"
PREPARED_LIMIT = 96


def atom_limit(receipt: Data) -> int:
    return PREPARED_LIMIT if receipt.get("origin") == PREPARED else 64


def extended_study(receipt: Data, settings: Data) -> bool:
    return (
        receipt.get("origin") == PREPARED
        and settings.get("kind") in ("point", "optimize")
        and settings.get("engine") == "XTB"
    )


def geometry(molecule: Molecule) -> Data:
    """One-based IDs match the quantum force map. Distances are always in nm."""
    points = [a.coordinates_nm() for a in molecule.atoms]
    symbols = [a.symbol for a in molecule.atoms]
    bonds = [[b.i + 1, b.j + 1] for b in molecule.bonds]
    digest = hashlib.sha256(
        json.dumps([symbols, points, bonds], allow_nan=False).encode()
    ).hexdigest()
    return dict(points=points, symbols=symbols, bonds=bonds, sha256=digest)


@dataclass(frozen=True)
class LocalGeometry:
    """An immutable coordinate snapshot with a source and ordered edit history."""

    molecule: Molecule
    receipt: Data

    @property
    def title(self) -> str:
        if self.receipt["origin"] == PREPARED and not self.receipt["edits"]:
            return str(self.receipt["title"])
        if self.receipt["origin"] == "Water preparation":
            return str(self.receipt["title"])
        if self.receipt["origin"] == "Classroom water":
            return "Water · Classroom"
        return (
            "Edited geometry"
            if self.receipt["edits"]
            else f"Imported {self.receipt['origin']}"
        )

    def card(self, key: str) -> Data:
        counts = Counter(a.symbol for a in self.molecule.atoms)
        order = (
            ["C", "H", *sorted(counts.keys() - {"C", "H"})]
            if "C" in counts
            else sorted(counts)
        )
        formula = "".join(
            s + (str(counts[s]) if counts[s] > 1 else "") for s in order if counts[s]
        )
        extra: Data = {}
        if self.receipt["origin"] == PREPARED and not self.receipt["edits"]:
            from ._ligand import _drawing

            parent = self.receipt["parent"]
            extra = dict(
                prepared=True,
                parent_cid=parent["cid"],
                parent_title=parent["title"],
                smiles=self.receipt["smiles"],
                image=_drawing(self.receipt["smiles"]),
            )
        return dict(
            key=key,
            title=self.title,
            formula=formula,
            charge=0,
            cid=None,
            local=True,
            source_lines=bool(self.receipt.get("source_bonds")),
            record=self.receipt.get("record"),
            **extra,
        )

    def preview(self) -> Data:
        return dict(**geometry(self.molecule), source=self.title, receipt=self.receipt)

    def code(self) -> str:
        rows = [
            f"    Atom({atom.symbol!r}, ({x!r} * nm, {y!r} * nm, {z!r} * nm)),"
            for atom in self.molecule.atoms
            for x, y, z in [atom.coordinates_nm()]
        ]
        return "\n".join(
            [
                "from kidepolku import Atom, Molecule, nm",
                "molecule = Molecule([",
                *rows,
                "])",
            ]
        )


def _snapshot(mol: Molecule, receipt: Data) -> LocalGeometry:
    """Validate neutral singlet eligibility and infer display lines only."""
    atoms = mol.atoms
    limit = atom_limit(receipt)
    if not 2 <= len(atoms) <= limit:
        raise ValueError(f"Studio needs 2 to {limit} atoms including all hydrogens.")
    points = [a.coordinates_nm() for a in atoms]
    if any(not math.isfinite(x) or abs(x) > 10 for p in points for x in p):
        raise ValueError("Use finite coordinates within ±10 nm of the origin on each axis.")
    mol.quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
    if receipt.get("source_bonds"):
        lines = [Bond(i - 1, j - 1) for i, j in receipt["source_bonds"]]
        return LocalGeometry(Molecule(atoms, lines, mol.source_sha256), receipt)
    table = chemistry().GetPeriodicTable()
    radii = [table.GetRcovalent(a.symbol) / 10 for a in atoms]
    lines = [
        Bond(i, j)
        for i, j in combinations(range(len(atoms)), 2)
        if math.dist(points[i], points[j]) <= 1.3 * (radii[i] + radii[j])
    ]
    return LocalGeometry(Molecule(atoms, lines, mol.source_sha256), receipt)


def import_file(data: Data) -> LocalGeometry:
    """Parse file bytes using an explicit format, with legacy XYZ requests supported."""
    kind = data.get("format", "xyz")
    if kind == "xyz":
        return import_xyz({k: v for k, v in data.items() if k != "format"})
    if kind not in ("pdb", "sdf", "mol") or set(data) - {"content", "format", "record"}:
        raise ValueError(
            "Choose an XYZ, SDF, MOL or PDB file. Only XYZ has a unit selector."
        )
    content = data.get("content")
    if not isinstance(content, str) or len(content) > 22000:
        raise ValueError("Select a local file up to 16 KiB.")
    raw = base64.b64decode(content, validate=True)
    mol, receipt = read_structure(raw, kind, data.get("record"))
    return _snapshot(mol, receipt)


def import_xyz(data: Data) -> LocalGeometry:
    """Accept file contents only, keeping the SHA-256 of the original bytes."""
    if set(data) != {"content", "unit"} or data["unit"] not in ("nm", "angstrom"):
        raise ValueError("Provide one XYZ file and specify nm or angstrom.")
    if not isinstance(data["content"], str) or len(data["content"]) > 22000:
        raise ValueError("Choose an XYZ file up to 16 KiB.")
    raw = base64.b64decode(data["content"], validate=True)
    if len(raw) > 16384:
        raise ValueError("Choose an XYZ file up to 16 KiB.")
    mol = Molecule.from_xyz(raw, unit=nm if data["unit"] == "nm" else angstrom)
    return _snapshot(
        mol, dict(origin="XYZ", unit=data["unit"], file_sha256=mol.source_sha256, edits=[])
    )


def move_atom(view: Data, data: Data) -> LocalGeometry:
    """Replace one site from a verified preview. Preserve the source snapshot."""
    if data.get("geometry") != view["sha256"]:
        raise ValueError("Geometry changed. Reopen the editor.")
    index = data.get("atom")
    point = data.get("point_nm")
    if type(index) is not int or not 1 <= index <= len(view["points"]):
        raise ValueError("Select an existing atom by its one-based ID.")
    if (
        not isinstance(point, list)
        or len(point) != 3
        or any(type(x) not in (int, float) or not -10 <= x <= 10 for x in point)
    ):
        raise ValueError("Supply three finite coordinates in nm within ±10 nm.")
    receipt = view["receipt"]
    if "seed" in view:
        receipt = dict(
            origin="PubChem conformer", seed=view["seed"], parent=receipt, edits=[]
        )
        if view.get("pre_optimize"):
            receipt["pre_optimize"] = view["pre_optimize"]
    if len(receipt["edits"]) >= 32:
        raise ValueError("Export XYZ and start a new editing session after 32 changes.")
    change = dict(
        parent_sha256=view["sha256"],
        atom=index,
        before_nm=view["points"][index - 1],
        after_nm=point,
    )
    atoms = [
        Atom(symbol, tuple(v * nm for v in (point if i == index else pos)))
        for i, (symbol, pos) in enumerate(
            zip(view["symbols"], view["points"], strict=True), 1
        )
    ]
    return _snapshot(
        Molecule(atoms, source_sha256=receipt.get("file_sha256")),
        dict(receipt, edits=[*receipt["edits"], change]),
    )
