"""Strict adapter for Meeko index maps and Vina multi-model PDBQT output."""

from __future__ import annotations

import math
from collections import Counter
from importlib import import_module
from typing import Any

Point = tuple[float, float, float]


def _xyz(line: str) -> Point:
    p = float(line[30:38]), float(line[38:46]), float(line[46:54])
    if not all(map(math.isfinite, p)) or not math.isfinite(float(line[70:76])):
        raise ValueError("Nonfinite PDBQT position or charge.")
    return p


def _atoms(text: str) -> dict[int, str]:
    atoms = {}
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            key = int(line[6:11])
            if key <= 0 or key in atoms or not line[77:].strip():
                raise ValueError("Invalid PDBQT atom identity.")
            _xyz(line)
            atoms[key] = line
    if not atoms:
        raise ValueError("No atoms in PDBQT.")
    return atoms


def _index(text: str) -> dict[int, int]:
    values = [
        int(i)
        for line in text.splitlines()
        if line.startswith("REMARK INDEX MAP ")
        for i in line.split()[3:]
    ]
    ids = dict(zip(values[::2], values[1::2], strict=True))
    if (
        not ids
        or min(ids) < 1
        or len(ids) * 2 != len(values)
        or len(set(ids.values())) != len(ids)
    ):
        raise ValueError("Invalid Meeko index map.")
    return ids


def _charge(atoms: dict[int, str], expected: int) -> None:
    net = math.fsum(float(row[70:76]) for row in atoms.values())
    if abs(net - expected) > 0.05:
        raise ValueError("PDBQT net charge changed. Review protonation and templates.")


def prepare(pdb: str, charge: int, mol: Any) -> tuple[str, str]:
    """Accept an exact rigid receptor and an unambiguous ligand conversion."""
    mk = import_module("meeko")
    prep = mk.MoleculePreparation(charge_model="gasteiger")
    polymer = mk.Polymer.from_pdb_string(
        pdb, mk.ResidueChemTemplates.create_from_defaults(), prep
    )
    receptor, flex = mk.PDBQTWriterLegacy.write_from_polymer(polymer)
    rec = _atoms(receptor)
    _charge(rec, charge)

    # Template hydrogen names can change. Check coordinates, residue and heavy names except equivalent terminal oxygens.
    def key(row: str, h: bool) -> tuple[str, str, str]:
        name = row[12:16].strip()
        return row[17:26], row[30:54], "" if h else ("O" if name == "OXT" else name)

    original = Counter(
        key(row, row[76:78].strip() == "H")
        for row in pdb.splitlines()
        if row.startswith("ATOM  ")
    )
    actual = Counter(key(row, row[77:].strip() == "HD") for row in rec.values())
    if flex or actual - original or any(name for _, _, name in original - actual):
        raise ValueError("Receptor sites changed during rigid PDBQT preparation.")
    setups = prep.prepare(mol)
    if len(setups) != 1:
        raise ValueError(
            "Expected one ligand topology. Macrocycle splitting is unsupported."
        )
    ligand, ok, error = mk.PDBQTWriterLegacy.write_string(setups[0], add_index_map=True)
    if not ok:
        raise ValueError(f"Meeko could not prepare the ligand: {error}")
    atoms = _atoms(ligand)
    _charge(atoms, sum(a.GetFormalCharge() for a in mol.GetAtoms()))
    mapping = _index(ligand)
    heavy = set(range(1, mol.GetNumHeavyAtoms() + 1))
    if (
        set(mapping.values()) != set(atoms)
        or not heavy <= mapping.keys()
        or max(mapping) > mol.GetNumAtoms()
    ):
        raise ValueError("Meeko omitted or duplicated ligand sites.")
    conf = mol.GetConformer()
    for i, serial in mapping.items():
        if math.dist(_xyz(atoms[serial]), conf.GetAtomPosition(i - 1)) > 0.001:
            raise ValueError("Meeko ligand coordinate map changed.")
    return receptor, ligand


def poses(
    raw: str, ligand: str, energies: list[list[float]], count: int
) -> list[tuple[float, list[Point]]]:
    """Return scores and heavy coordinates in SDF order, never PDBQT file order."""
    source = _atoms(ligand)
    indices = _index(ligand)
    models = raw.strip().split("ENDMDL")
    if (
        models[-1].strip()
        or not 1 <= len(energies) <= 5
        or len(models) != len(energies) + 1
    ):
        raise ValueError("Incomplete Vina models or score table.")
    results: list[tuple[float, list[Point]]] = []
    for rank, (model, row) in enumerate(zip(models[:-1], energies, strict=True), 1):
        lines = model.strip().splitlines()
        scores = [line.split() for line in lines if line.startswith("REMARK VINA RESULT:")]
        if (
            not lines
            or lines[0].split() != ["MODEL", str(rank)]
            or len(scores) != 1
            or len(scores[0]) != 6
        ):
            raise ValueError("Missing or duplicated Vina result.")
        score = float(scores[0][3])
        if (
            len(row) != 5
            or not all(map(math.isfinite, row))
            or score != row[0]
            or (results and score < results[-1][0])
        ):
            raise ValueError("Inconsistent Vina scores.")
        sites = _atoms(model)
        if (
            indices != _index(model)
            or sites.keys() != source.keys()
            or any(
                line[:30] != source[i][:30] or line[54:].strip() != source[i][54:].strip()
                for i, line in sites.items()
            )
        ):
            raise ValueError("Vina output identity or index map changed.")
        results.append((score, [_xyz(sites[indices[i]]) for i in range(1, count + 1)]))
    return results
