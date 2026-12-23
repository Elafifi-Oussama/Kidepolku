"""Bounded explicit-hydrogen graphs, separate from database metadata."""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field
from importlib import import_module
from importlib.metadata import version
from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from ._assignment import Assignment

from .._engine import fresh, record
from ..units import Quantity, angstrom, e, nm

_VERSION = "2025.9.6"
ETHANOL_SHA256 = "d1bc4257d36694c0b3b7982e5f96e1b859796a07bd1b89fef3c6f0ab404dcd9c"


def chemistry() -> Any:
    """Load the optional pinned graph reader only when requested."""
    try:
        chem = import_module("rdkit.Chem")
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[rdkit] to review this SDF.") from exc
    if version("rdkit") != _VERSION:
        raise RuntimeError(f"Use rdkit=={_VERSION} for the reviewed profile.")
    return chem


def _gasteiger(mol: Any, maps: tuple[int, ...], formal_charge: float) -> list[float]:
    backend = import_module("rdkit.Chem.rdPartialCharges")
    backend.ComputeGasteigerCharges(mol, nIter=12, throwOnParamFailure=True)
    if tuple(a.GetAtomMapNum() for a in mol.GetAtoms()) != maps:
        raise ValueError("Changed charge site map.")
    values = []
    for atom in mol.GetAtoms():
        if not atom.HasProp("_GasteigerCharge"):
            raise ValueError("Missing Gasteiger charge.")
        value = float(atom.GetProp("_GasteigerCharge"))
        if not math.isfinite(value):
            raise ValueError("Nonfinite charge.")
        values.append(value)
    total = math.fsum(values)
    if abs(total - formal_charge) > 1e-10:
        raise ValueError("Partial charges disagree with formal charge. No renormalization.")
    return values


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

    def charges(
        self, *, method: str, directory: str | Path | None = None
    ) -> ChargeAssignment:
        """Assign explicit-site partial charges by a named graph-only protocol."""
        if method != "Gasteiger":
            raise ValueError("Only Gasteiger is reviewed. No substitution.")
        if _review(self._raw) != self:
            raise ValueError("Source graph differs from review.")
        mol = parse(self._raw)
        values = _gasteiger(mol, self.atom_maps, self.charge.to(e).value)
        total = math.fsum(values)
        folder = fresh(directory, "charges")
        rows = ["atom_map,element,charge_e"] + [
            f"{idx},{element},{q!r}"
            for idx, element, q in zip(self.atom_maps, self.elements, values, strict=True)
        ]
        raw = ("\n".join(rows) + "\n").encode()
        (folder / "charges.csv").write_bytes(raw)
        record(
            folder,
            dict(
                graph=self.provenance,
                method=method,
                iterations=12,
                throw_on_failure=True,
                conformers="none, graph only",
                sum_e=total,
                absolute_tolerance_e=1e-10,
                renormalized=False,
            ),
            (),
        )
        return ChargeAssignment(
            folder,
            self,
            method,
            tuple(x * e for x in values),
            total * e,
            hashlib.sha256(raw).hexdigest(),
        )

    def _embed(self, seed: int) -> tuple[bytes, tuple[Point, ...]]:
        """Embed once and validate stereo at the exact SDF precision used by both routes."""
        if type(seed) is not int or not 1 <= seed < 2**31:
            raise ValueError("Supply a positive 32-bit signed seed.")
        if _review(self._raw) != self:
            raise ValueError("Source graph differs from review.")
        mol = parse(self._raw)
        embed = import_module("rdkit.Chem.rdDistGeom")
        params = embed.ETKDGv3()
        params.randomSeed = seed
        params.numThreads = 1
        params.enforceChirality = True
        params.clearConfs = True
        if embed.EmbedMolecule(mol, params) < 0 or mol.GetNumConformers() != 1:
            raise ValueError(
                "ETKDGv3 embedding failed for the requested seed. No fallback."
            )
        chem = chemistry()
        raw = (chem.MolToMolBlock(mol) + "$$$$\n").encode("ascii")
        return raw, _check_geometry(self, raw)

    def conformer(self, *, seed: int, directory: str | Path | None = None) -> Conformer:
        """Save the mapped ETKDGv3 geometry with the embedding protocol."""
        raw, positions = self._embed(seed)
        folder = fresh(directory, "conformer")
        (folder / "conformer.sdf").write_bytes(raw)
        record(
            folder,
            dict(
                graph=self.provenance,
                method="ETKDGv3",
                seed=seed,
                threads=1,
                enforce_chirality=True,
                output_length="angstrom",
                reported_length="nm",
                count=1,
            ),
            (),
        )
        return Conformer(folder, self, positions, seed, hashlib.sha256(raw).hexdigest())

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
            scope="Explicit neutral graph only. No pH or parameter inference.",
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
    return _review(Path(path).read_bytes())


def _review(raw: bytes) -> ReviewedLigand:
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
    if hashlib.sha256(raw).hexdigest() == ETHANOL_SHA256:
        if smiles != "CCO" or stereo or maps != tuple(range(1, 10)):
            raise ValueError("Unexpected ethanol identity.")
    elif smiles != "CC[C@H](C)O" or len(stereo) != 1 or stereo[0][1] != "S":
        raise ValueError(
            "Supply the named ethanol record or a reviewed neutral (S)-butan-2-ol graph."
        )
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


Point = tuple[Quantity, Quantity, Quantity]


@dataclass(frozen=True)
class Conformer:
    """One reproducible starting geometry with coordinates in atom-map order."""

    directory: Path
    graph: ReviewedLigand
    positions: tuple[Point, ...]
    seed: int
    sdf_sha256: str


def _check_geometry(graph: ReviewedLigand, raw: bytes) -> tuple[Point, ...]:
    chem = chemistry()
    mol = parse(raw)
    conf = mol.GetConformer()
    if (
        not conf.Is3D()
        or tuple(a.GetAtomMapNum() for a in mol.GetAtoms()) != graph.atom_maps
        or tuple(a.GetSymbol() for a in mol.GetAtoms()) != graph.elements
    ):
        raise ValueError("Missing 3D geometry or altered site mapping.")
    chem.RemoveStereochemistry(mol)
    chem.AssignStereochemistryFrom3D(mol)
    if identity(mol) != (graph.smiles, graph.stereo):
        raise ValueError("Embedding changed the stereochemistry.")
    rows = conf.GetPositions().tolist()
    if any(math.dist(a, b) < 0.5 for a, b in combinations(rows, 2)):
        raise ValueError("Overlapping sites in embedded conformer.")
    return tuple(
        ((x * angstrom).to(nm), (y * angstrom).to(nm), (z * angstrom).to(nm))
        for x, y, z in rows
    )


@dataclass(frozen=True)
class ChargeAssignment:
    """One explicit unrenormalized partial charge per mapped site in SDF order."""

    directory: Path
    graph: ReviewedLigand
    method: str
    values: tuple[Quantity, ...]
    total: Quantity
    csv_sha256: str

    def parameterize(
        self, *, force_field: str, directory: str | Path | None = None
    ) -> Assignment:
        """Assign pinned Sage valence and LJ parameters with these explicit charges."""
        from ._assignment import parameterize

        return parameterize(self, force_field, directory)
