"""One reviewed explicit-hydrogen SDF identity, separate from database metadata."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ..units import Quantity, e

_VERSION = "2025.9.6"


def chemistry() -> Any:
    """Load the optional pinned graph reader only when requested."""
    try:
        chem = import_module("rdkit.Chem")
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[rdkit] to review this SDF.") from exc
    if version("rdkit") != _VERSION:
        raise RuntimeError(f"Use rdkit=={_VERSION} for the reviewed profile.")
    return chem


@dataclass(frozen=True)
class ReviewedLigand:
    """One explicit, sanitised and mapped graph in original SDF atom order."""

    smiles: str
    formula: str
    charge: Quantity
    elements: tuple[str, ...]
    atom_maps: tuple[int, ...]
    bonds: tuple[tuple[int, int, int], ...]
    stereo: tuple[tuple[int, str], ...]
    source_sha256: str
    _raw: bytes = field(repr=False)

    @property
    def provenance(self) -> dict[str, object]:
        """Report the explicit microstate and limits without inferring parameters."""
        return dict(
            rdkit=_VERSION,
            sdf_sha256=self.source_sha256,
            smiles=self.smiles,
            formula=self.formula,
            formal_charge_e=self.charge.value,
            elements=self.elements,
            maps=self.atom_maps,
            bonds=self.bonds,
            stereo=self.stereo,
            scope="Explicit neutral (S)-butan-2-ol graph only. No pH or parameter inference.",
        )


def parse(raw: bytes) -> Any:
    """Read exactly one delimited V2000 record, retaining hydrogens and map numbers."""
    chem = chemistry()
    block, delimiter, rest = raw.decode("ascii").replace("\r\n", "\n").partition("\n$$$$")
    if not delimiter or rest.strip() or "V2000" not in block or "M  END" not in block:
        raise ValueError("Supply exactly one complete V2000 SDF record.")
    mol = chem.MolFromMolBlock(
        block + "\n", sanitize=True, removeHs=False, strictParsing=True
    )
    if mol is None:
        raise ValueError("SDF parsing or sanitization failed.")
    return mol


def identity(mol: Any) -> tuple[str, tuple[tuple[int, str], ...]]:
    """Remove map labels from a copy before assigning chemical stereo priorities."""
    chem = chemistry()
    copy = chem.Mol(mol)
    labels = [a.GetAtomMapNum() for a in copy.GetAtoms()]
    for a in copy.GetAtoms():
        a.SetAtomMapNum(0)
    chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    centers = chem.FindMolChiralCenters(
        copy, includeUnassigned=True, useLegacyImplementation=False
    )
    if any(code == "?" for _, code in centers):
        raise ValueError("Unresolved stereochemistry. Specify the stereoisomer.")
    return chem.MolToSmiles(chem.RemoveHs(copy), isomericSmiles=True), tuple(
        (labels[i], str(code)) for i, code in centers
    )


def review(path: str | Path) -> ReviewedLigand:
    """Audit the original, mapped two-dimensional graph before any modeling."""
    raw = Path(path).read_bytes()
    mol = parse(raw)
    if mol.GetConformer().Is3D():
        raise ValueError("Supply an explicit wedged 2D SDF for this profile.")
    maps = tuple(int(a.GetAtomMapNum()) for a in mol.GetAtoms())
    if not maps or min(maps) < 1 or len(set(maps)) != len(maps):
        raise ValueError("Supply unique positive atom maps including H.")
    if any(
        a.GetFormalCharge()
        or a.GetIsotope()
        or a.GetNumRadicalElectrons()
        or a.GetTotalNumHs()
        for a in mol.GetAtoms()
    ):
        raise ValueError(
            "Require neutral sites, standard isotopes and all H as explicit mapped sites."
        )
    smiles, stereo = identity(mol)
    if smiles != "CC[C@H](C)O" or len(stereo) != 1 or stereo[0][1] != "S":
        raise ValueError("Only neutral (S)-butan-2-ol is reviewed.")
    formula = import_module("rdkit.Chem.rdMolDescriptors").CalcMolFormula(mol)
    elements = tuple(str(a.GetSymbol()) for a in mol.GetAtoms())
    bonds = tuple(
        (maps[b.GetBeginAtomIdx()], maps[b.GetEndAtomIdx()], int(b.GetBondTypeAsDouble()))
        for b in mol.GetBonds()
    )
    return ReviewedLigand(
        smiles,
        formula,
        0 * e,
        elements,
        maps,
        bonds,
        stereo,
        hashlib.sha256(raw).hexdigest(),
        raw,
    )
