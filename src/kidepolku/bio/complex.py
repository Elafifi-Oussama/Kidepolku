"""Static, ligand-centred inspection of a single deposited PDB model."""

from __future__ import annotations

import gzip
import math
import re
from collections import defaultdict
from dataclasses import dataclass, field
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

from .._protein import _STANDARD
from ..molecule import magnitude
from ..units import Quantity, nm
from ._common import BioError
from .altloc import PDBSite, PDBStructure

if TYPE_CHECKING:
    from ..preparation import PreparedProtein
    from .interactions import InteractionReport

_BRD4 = "534dcb8ea9fa29956249b5133b22187c3867363b16a6b98dd8219c18c5d3250f"
_ELEMENTS = {"C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Se"}
_MAX_BYTES = 4 * 1024**2


def brd4_source() -> bytes:
    """Verify the original deposited 3MXF file before either type of inspection."""
    data = gzip.decompress(
        (Path(__file__).parent.parent / "data" / "3MXF.pdb.gz").read_bytes()
    )
    if sha256(data).hexdigest() != _BRD4:
        raise BioError("Bundled 3MXF example failed the source hash check.")
    return data


@dataclass(frozen=True)
class ComplexAtom:
    """A positive-occupancy site. Serial numbers refer to its source PDB."""

    serial: int
    residue: str
    residue_name: str
    name: str
    element: str
    position: tuple[Quantity, Quantity, Quantity]
    occupancy: float


@dataclass(frozen=True)
class LigandContact:
    """A spatial neighbour pair, without any assigned interaction type."""

    protein: ComplexAtom
    ligand: ComplexAtom
    distance: Quantity


@dataclass(frozen=True)
class BindingPocket:
    """All pairs within the inclusive distance threshold, shortest first."""

    contacts: tuple[LigandContact, ...]
    within: Quantity
    provenance: dict[str, object]

    @property
    def residues(self) -> tuple[str, ...]:
        """Return unique PDB residue keys ordered by closest ligand contact."""
        return tuple(dict.fromkeys(c.protein.residue for c in self.contacts))


def _element(a: PDBSite) -> str:
    return a._record[76:78].decode("ascii").strip().capitalize()


def _is_protein(a: PDBSite) -> bool:
    return a._record.startswith(b"ATOM  ")


def _candidate_sites(pdb: PDBStructure) -> dict[str, str]:
    names = {}
    seen: dict[str, set[str]] = defaultdict(set)
    carbon = set()
    for a in pdb.sites:
        if (
            _is_protein(a)
            or a.residue_name in _STANDARD
            or a.residue_name in {"HOH", "WAT", "DOD"}
        ):
            continue
        if _element(a) not in {"H", "D", ""}:
            seen[a.residue].add(a.atom_name)
            if _element(a) == "C":
                carbon.add(a.residue)
            names[a.residue] = a.residue_name
    return {
        key: name for key, name in names.items() if key in carbon and len(seen[key]) >= 2
    }


def _atom(site: PDBSite, *, hydrogen: bool = False) -> ComplexAtom:
    raw = site._record
    elem = _element(site)
    if elem not in ({"H"} if hydrogen else _ELEMENTS):
        raise BioError("Missing or unsupported PDB element in columns 77–78.")
    if not site.occupancy:
        raise BioError("A selected site has zero occupancy. Resolve the structure first.")
    if (
        not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9'_*]{0,3}", site.atom_name)
        or not re.fullmatch(r"[A-Za-z0-9]{1,3}", site.residue_name)
        or not re.fullmatch(r"[a-zA-Z0-9]?:-?[0-9]+(:[a-zA-Z0-9])?", site.residue)
    ):
        raise BioError("Use simple PDB atom, chain and residue identifiers.")
    if any(
        not re.fullmatch(rb"[+-]?\d+(?:\.\d{1,3})?", raw[i : i + 8].strip())
        for i in (30, 38, 46)
    ):
        raise BioError("Use PDB coordinates with up to three decimals in angstroms.")
    return ComplexAtom(
        int(raw[6:11]),
        site.residue,
        site.residue_name,
        site.atom_name,
        elem,
        site.position,
        site.occupancy,
    )


def _links(raw: bytes, ids: set[int]) -> tuple[tuple[int, int], ...]:
    edges = set()
    for row in raw.splitlines():
        if not row.startswith(b"CONECT"):
            continue
        try:
            src = int(row[6:11])
            if src in ids:
                for i in range(11, 31, 5):
                    if row[i : i + 5].strip():
                        dst = int(row[i : i + 5])
                        if dst != src:
                            edges.add((min(src, dst), max(src, dst)))
        except ValueError as exc:
            raise BioError("Invalid PDB CONECT serial.") from exc
    return tuple(sorted(edges))


def _grid(a: ComplexAtom) -> tuple[int, ...]:
    # The deposited grid is 0.001 Å. Take differences before rounding to a float.
    return tuple(round(c.value * 10000) for c in a.position)


@dataclass(frozen=True)
class ProteinComplex:
    """One protein and one explicitly chosen HETATM residue in the same model."""

    protein: tuple[ComplexAtom, ...]
    ligand: tuple[ComplexAtom, ...]
    ligand_links: tuple[tuple[int, int], ...]
    source_sha256: str
    alternates: tuple[tuple[str, str], ...]
    excluded_sites: int
    _hydrogens: tuple[PDBSite, ...] = field(default=(), repr=False)
    _connections: tuple[tuple[int, int], ...] = field(default=(), repr=False)

    @classmethod
    def example(cls) -> ProteinComplex:
        """Open the bundled BRD4–JQ1 example with the documented A conformers."""
        return cls.from_bytes(brd4_source(), ligand="A:1", altloc="A")

    @classmethod
    def open(
        cls, path: str | Path, *, ligand: str, altloc: str | None = None
    ) -> ProteinComplex:
        """Read a local PDB. Use a ligand key such as A:1, including insertion if present."""
        with Path(path).open("rb") as stream:
            return cls.from_bytes(stream.read(_MAX_BYTES + 1), ligand=ligand, altloc=altloc)

    @staticmethod
    def options(data: bytes) -> tuple[dict[str, str], tuple[str, ...]]:
        """List carbon-containing HETATM candidates and shared conformer labels."""
        if len(data) > _MAX_BYTES:
            raise BioError("Use one PDB up to 4 MiB.")
        pdb = PDBStructure.from_bytes(data)
        labels: dict[str, set[str]] = defaultdict(set)
        for a in pdb.alternates:
            labels[a.residue].add(a.altloc)
        if not labels:
            return _candidate_sites(pdb), ()
        common = set.intersection(*labels.values())
        if not common:
            raise BioError("No common altloc. Resolve the alternatives per residue first.")
        return _candidate_sites(pdb), tuple(sorted(common))

    @classmethod
    def from_bytes(
        cls, data: bytes, *, ligand: str, altloc: str | None = None
    ) -> ProteinComplex:
        """Inspect deposited heavy sites without creating symmetry copies or new atoms."""
        if len(data) > _MAX_BYTES:
            raise BioError("Use one PDB up to 4 MiB.")
        pdb = PDBStructure.from_bytes(data)
        if not isinstance(ligand, str) or ligand not in _candidate_sites(pdb):
            raise BioError(
                "Choose one carbon-containing HETATM residue with at least two heavy atoms."
            )
        sites = pdb.sites
        choices: tuple[tuple[str, str], ...] = ()
        if pdb.alternates:
            if not isinstance(altloc, str):
                raise BioError("Choose an explicit altloc label for this PDB.")
            sites = pdb.choose_altloc(altloc).sites
            choices = tuple(dict.fromkeys((a.residue, a.altloc) for a in sites if a.altloc))
        elif altloc is not None:
            raise BioError("No altloc labels present in this PDB.")
        serials = [a._record[6:11].strip() for a in pdb.sites]
        if not all(s.isdigit() and int(s) > 0 for s in serials) or len(
            set(map(int, serials))
        ) != len(serials):
            raise BioError("Require unique positive PDB atom serials.")
        protein = []
        bound = []
        hydrogens = []
        residues: dict[str, set[str]] = defaultdict(set)
        for site in sites:
            if not _is_protein(site) and site.residue != ligand:
                continue
            if _element(site) in {"H", "D"}:
                if _element(site) == "H":
                    hydrogens.append(site)
                continue
            atom = _atom(site)
            if _is_protein(site):
                if atom.residue_name not in _STANDARD or atom.residue == ligand:
                    raise BioError(
                        "Require standard protein ATOM residues distinct from the ligand."
                    )
                residues[atom.residue].add(atom.name)
                protein.append(atom)
            else:
                bound.append(atom)
        if (
            not protein
            or len(protein) > 4000
            or len({a.residue.split(":")[0] for a in protein}) != 1
        ):
            raise BioError("Use one protein chain with 1–4000 heavy ATOM sites.")
        if any(not {"N", "CA", "C", "O"} <= names for names in residues.values()):
            raise BioError(
                "Each protein residue needs N, CA, C and O. No repair is performed."
            )
        if not 2 <= len(bound) <= 100 or not any(a.element == "C" for a in bound):
            raise BioError("Choose a ligand with 2–100 heavy atoms including carbon.")
        if len({_grid(a) for a in protein + bound}) != len(protein) + len(bound):
            raise BioError(
                "Coincident selected heavy atoms. Check the original coordinates."
            )
        ids = {a.serial for a in bound}
        links = _links(data, {int(s) for s in serials})
        return cls(
            tuple(protein),
            tuple(bound),
            tuple((i, j) for i, j in links if i in ids and j in ids),
            pdb.source_sha256,
            choices,
            len(pdb.sites) - len(protein) - len(bound),
            tuple(hydrogens),
            links,
        )

    @property
    def has_recorded_hydrogens(self) -> bool:
        """The saved protein hydrogen model only matches the exact example."""
        return self.source_sha256 == _BRD4 and self == ProteinComplex.example()

    def interactions(
        self, *, within: Quantity, hydrogens: str | PreparedProtein = "pdb"
    ) -> InteractionReport:
        """Inspect N/O and carbon contacts and screen explicit D–H···A geometry."""
        from .interactions import inspect_contacts

        return inspect_contacts(self, within, hydrogens)

    def binding_pocket(self, *, within: Quantity) -> BindingPocket:
        """Find all deposited protein–ligand heavy-atom pairs at or below a radius."""
        radius = magnitude(within, nm, "Pocket radius")
        if not 0 < radius <= 1:
            raise BioError("Use a pocket radius above zero and at most 1 nm.")
        pairs: list[LigandContact] = []
        ligand = [(a, _grid(a)) for a in self.ligand]
        for atom in self.protein:
            x, y, z = _grid(atom)
            for partner, (u, v, w) in ligand:
                distance = math.sqrt((x - u) ** 2 + (y - v) ** 2 + (z - w) ** 2) / 10000
                if distance <= radius:
                    if len(pairs) >= 50000:
                        raise BioError("More than 50,000 pairs. Use a smaller radius.")
                    pairs.append(LigandContact(atom, partner, distance * nm))
        pairs.sort(key=lambda c: (c.distance.value, c.protein.serial, c.ligand.serial))
        info: dict[str, object] = dict(
            source_sha256=self.source_sha256,
            ligand=self.ligand[0].residue,
            ligand_name=self.ligand[0].residue_name,
            altloc=dict(self.alternates),
            excluded_sites=self.excluded_sites,
            within_nm=radius,
            method="Heavy ATOM to chosen heavy HETATM, Euclidean distance <= cutoff, asymmetric unit, no periodic images",
        )
        if self.source_sha256 == _BRD4:
            info["source"] = (
                "PDB 3MXF · Filippakopoulos et al. · https://doi.org/10.2210/pdb3MXF/pdb · CC0"
            )
        return BindingPocket(tuple(pairs), radius * nm, info)
