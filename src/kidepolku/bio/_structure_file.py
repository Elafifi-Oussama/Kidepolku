"""Checked transfer of small 3D molecular files to ordered Cartesian coordinates."""

from __future__ import annotations

import hashlib
import math
from itertools import combinations
from typing import Any

from ..molecule import Atom, Bond, Molecule
from ..units import angstrom
from ._graph import chemistry
from .altloc import PDBStructure

Data = dict[str, Any]


def _pdb(data: bytes, receipt: Data) -> Molecule:
    structure = PDBStructure.from_bytes(data)
    if structure.alternates:
        raise ValueError(
            "Resolve alternate locations explicitly with PDBStructure.choose_altloc before importing."
        )
    if len({s.residue for s in structure.sites}) != 1:
        raise ValueError(
            "Use one PDB residue. Whole proteins, multiple residues and assemblies are unsupported."
        )
    ids: dict[int, int] = {}
    atoms: list[Atom] = []
    labels = []
    for site in structure.sites:
        row = site._record.decode("ascii").rstrip("\r\n")
        serial = row[6:11].strip()
        if not serial.isdecimal() or int(serial) < 1 or int(serial) in ids:
            raise ValueError("Require unique positive PDB atom serials.")
        if site.occupancy != 1.0 or row[78:80].strip():
            raise ValueError("PDB sites need full occupancy and no charge labels.")
        symbol = row[76:78].strip()
        if len(row) < 78 or not symbol:
            raise ValueError(
                "PDB element required in columns 77 and 78. Atom names are ambiguous."
            )
        ids[int(serial)] = len(atoms)
        atoms.append(Atom(symbol, site.position))
        labels.append(dict(serial=int(serial), name=site.atom_name))
    links: set[tuple[int, int]] = set()
    for line in data.splitlines():
        if line[:6] != b"CONECT":
            continue
        chunks = [line[i : i + 5].strip() for i in range(6, len(line.rstrip()), 5)]
        if len(chunks) < 2 or any(not v.isdigit() or int(v) not in ids for v in chunks):
            raise ValueError("Invalid PDB CONECT reference.")
        a = ids[int(chunks[0])]
        for token in chunks[1:]:
            b = ids[int(token)]
            if a == b:
                raise ValueError("PDB CONECT cannot join an atom to itself.")
            links.add((min(a, b), max(a, b)))
    receipt.update(
        residue=structure.sites[0].residue,
        residue_name=structure.sites[0].residue_name,
        site_ids=labels,
    )
    return Molecule(atoms, [Bond(i, j) for i, j in sorted(links)], structure.source_sha256)


def _mol(data: bytes, kind: str, record: int | None, receipt: Data) -> Molecule:
    lines = data.decode("utf-8-sig").splitlines()
    ends = [i for i, line in enumerate(lines) if line.strip() == "$$$$"]
    if kind == "sdf":
        if not ends or any(x.strip() for x in lines[ends[-1] + 1 :]):
            raise ValueError("Each SDF record must end with $$$$.")
        if record is None and len(ends) == 1:
            record = 1
        if type(record) is not int or not 1 <= record <= len(ends):
            raise ValueError(f"Choose one SDF record from 1 to {len(ends)}.")
        start = 0 if record == 1 else ends[record - 2] + 1
        lines = lines[start : ends[record - 1]]
        receipt.update(record=record, records=len(ends))
    elif ends:
        raise ValueError("Use SDF for a file containing $$$$ separators.")
    stop = [i for i, line in enumerate(lines) if line.rstrip() == "M  END"]
    if len(stop) != 1 or len(lines) < 5 or not lines[3].rstrip().endswith("V2000"):
        raise ValueError("Expected one complete V2000 molecule with M  END.")
    if kind == "mol" and any(v.strip() for v in lines[stop[0] + 1 :]):
        raise ValueError("Unexpected content after the MOL block.")
    count = lines[3][:3].strip()
    if not count.isdecimal() or not 2 <= int(count) <= 64 or len(lines) < 4 + int(count):
        raise ValueError("Expected 2 to 64 atoms in the V2000 record.")
    if lines[1][20:22] != "3D":
        raise ValueError("Supply a 3D V2000 block. No 2D embedding is inferred.")
    # Check every field before RDKit can interpret a blank coordinate as zero.
    atoms: list[Atom] = []
    for line in lines[4 : 4 + int(count)]:
        xyz = [line[i : i + 10].strip() for i in (0, 10, 20)]
        if len(line) < 34 or not all(xyz):
            raise ValueError("Missing V2000 atom coordinates or element.")
        atoms.append(Atom(line[31:34].strip(), tuple(float(v) * angstrom for v in xyz)))
    chem = chemistry()
    block = "\n".join(lines[: stop[0] + 1]) + "\n"
    mol = chem.MolFromMolBlock(block, sanitize=True, removeHs=False, strictParsing=True)
    if mol is None or mol.GetNumAtoms() != len(atoms) or not mol.GetConformer().Is3D():
        raise ValueError("Invalid 3D V2000 molecule or valence.")
    if len(chem.GetMolFrags(mol)) != 1:
        raise ValueError("Choose one connected molecule without salts or fragments.")
    for i, atom in enumerate(mol.GetAtoms()):
        if (
            atom.HasQuery()
            or atom.GetSymbol() != atoms[i].symbol
            or atom.GetIsotope()
            or atom.GetFormalCharge()
            or atom.GetNumRadicalElectrons()
        ):
            raise ValueError(
                "Use neutral, unlabelled atoms without radicals or query features."
            )
        if atom.GetTotalNumHs() != 0:
            raise ValueError("Supply explicit hydrogen coordinates for every hydrogen.")
        if (
            math.dist(
                atoms[i].coordinates_nm(),
                [x / 10 for x in mol.GetConformer().GetAtomPosition(i)],
            )
            > 1e-10
        ):
            raise ValueError("V2000 atom order or coordinates changed during parsing.")
    if any(
        b.HasQuery() or b.GetBondTypeAsDouble() not in (1, 1.5, 2, 3)
        for b in mol.GetBonds()
    ):
        raise ValueError("Unsupported V2000 bond type.")
    bonds = [Bond(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    receipt.update(bond_orders=[b.GetBondTypeAsDouble() for b in mol.GetBonds()])
    return Molecule(atoms, bonds, receipt["file_sha256"])


def read_structure(
    data: bytes, kind: str, record: int | None = None
) -> tuple[Molecule, Data]:
    """Read a single small neutral structure. Never add, remove or reorder sites."""
    if kind not in ("pdb", "sdf", "mol") or (record is not None and kind != "sdf"):
        raise ValueError("Use PDB, MOL, or SDF with an optional SDF record number.")
    if len(data) > 16384 or b"\0" in data:
        raise ValueError("Provide a text file up to 16 KiB.")
    receipt: Data = dict(
        origin=kind.upper(),
        unit="angstrom",
        file_sha256=hashlib.sha256(data).hexdigest(),
        edits=[],
    )
    mol = _pdb(data, receipt) if kind == "pdb" else _mol(data, kind, record, receipt)
    if not 2 <= len(mol.atoms) <= 64 or any(
        a.symbol not in ("H", "C", "N", "O", "F") for a in mol.atoms
    ):
        raise ValueError("Use 2 to 64 atoms of H, C, N, O or F.")
    if any(
        math.dist(a.coordinates_nm(), b.coordinates_nm()) < 0.01
        for a, b in combinations(mol.atoms, 2)
    ):
        raise ValueError("Nuclei closer than 0.01 nm.")
    if mol.bonds:
        receipt["source_bonds"] = [[b.i + 1, b.j + 1] for b in mol.bonds]
    return mol, receipt
