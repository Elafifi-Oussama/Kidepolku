"""Static intermolecular geometry, with explicit hydrogen evidence and no pose fitting."""

from __future__ import annotations

import json
import math
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ..units import Quantity, nm
from ._common import BioError
from .altloc import PDBSite, PDBStructure
from .complex import ComplexAtom, LigandContact, ProteinComplex, _atom, _element, _grid

if TYPE_CHECKING:
    from ..preparation import PreparedProtein

_SNAPSHOT = "a4c403a6c40be15b8d1b9ed304f24b50c6d21b7db12813dfbbd1b5c4a31e9670"
_POLAR = {"N", "O"}


@dataclass(frozen=True)
class HydrogenGeometry:
    """One N/O–H···N/O test. Acceptor chemistry remains a hypothesis."""

    donor: ComplexAtom
    hydrogen: ComplexAtom
    acceptor: ComplexAtom
    donor_acceptor: Quantity
    hydrogen_acceptor: Quantity
    angle_degrees: float

    @property
    def passes(self) -> bool:
        """Apply the D–A distance window and the strict angle test at H."""
        return 0.20 <= self.donor_acceptor.value < 0.35 and self.angle_degrees > 150


@dataclass(frozen=True)
class Interaction(LigandContact):
    """A heavy pair and all evaluated triples, including failed geometries."""

    kind: str
    tests: tuple[HydrogenGeometry, ...]


@dataclass(frozen=True)
class InteractionReport:
    """Distance-ordered contacts, explicit hydrogen tests and their provenance."""

    contacts: tuple[Interaction, ...]
    provenance: dict[str, Any]

    @property
    def hydrogen_bond_candidates(self) -> tuple[HydrogenGeometry, ...]:
        """Get passing triples only. An empty tuple may reflect missing H evidence."""
        return tuple(t for c in self.contacts for t in c.tests if t.passes)


def _identity(atom: ComplexAtom) -> str:
    return f"{atom.residue}:{atom.residue_name}:{atom.name}"


def _prepared_source(model: ProteinComplex, prepared: PreparedProtein) -> dict[str, Any]:
    """Map only N/O donors retained at the exact original coordinates."""
    p = prepared.provenance
    review = p["review"]
    if (
        review["source_sha256"] != model.source_sha256
        or review["altloc"] != (model.alternates[0][1] if model.alternates else None)
        or sha256(json.dumps(prepared.bonds).encode()).hexdigest() != p.get("bonds_sha256")
        or sha256(prepared.pdb).hexdigest() != p["output_sha256"]
        or not p["reviewed"]
        or not p["protein_only"]
    ):
        raise BioError("Protein model, PDB hash or alternate selection differs.")
    sites = PDBStructure.from_bytes(prepared.pdb).sites
    serials = {int(a._record[6:11]): a for a in sites}
    original = {_identity(a): a.serial for a in model.protein}
    if original != p["retained_serials"]:
        raise BioError("Original protein sites differ from the preparation record.")
    mapped = {}
    for atom in model.protein:
        new = p["exported_serials"].get(_identity(atom))
        if new not in serials:
            raise BioError("Original donor mapping is incomplete.")
        retained = _atom(serials[new])
        if (_identity(retained), retained.element, retained.position) != (
            _identity(atom),
            atom.element,
            atom.position,
        ):
            raise BioError("Protein coordinates or atom identities changed.")
        if atom.element in _POLAR:
            mapped[new] = atom.serial
    links = []
    for i, j in prepared.bonds:
        if i not in serials or j not in serials or i == j:
            raise BioError("Invalid prepared bond serials.")
        if _element(serials[i]) == "H":
            i, j = j, i
        if _element(serials[j]) == "H":
            links.append((mapped.get(i), serials[j]))
    if len(links) != p["hydrogens_added"] or len(
        {site._record for _, site in links}
    ) != len(links):
        raise BioError("Expected one topology bond for each modelled hydrogen.")
    rows = [
        [donor, site._record.decode("ascii").rstrip()]
        for donor, site in links
        if donor is not None
    ]
    return dict(
        provenance=dict(
            source="Isolated protein model",
            pH=p["pH"],
            seed=p["seed"],
            openmm=review["openmm"],
            pdbfixer=review["pdbfixer"],
            force_field=p["force_field"],
            protein_sha256=p["output_sha256"],
            bonds_sha256=p["bonds_sha256"],
            amber_template_sha256=p["amber_template_sha256"],
            source_sha256=review["source_sha256"],
            altloc=review["altloc"],
            hydrogen_serials="Prepared protein PDB",
            warning=p["protonation"],
        ),
        rows=rows,
    )


def _sources(
    model: ProteinComplex, choice: str | PreparedProtein
) -> tuple[list[tuple[int, PDBSite]], dict[str, Any]]:
    if choice == "pdb":
        adjacency: dict[int, set[int]] = defaultdict(set)
        for i, j in model._connections:
            adjacency[i].add(j)
            adjacency[j].add(i)
        linked = []
        for site in model._hydrogens:
            ids = adjacency[int(site._record[6:11])]
            if len(ids) == 1:
                linked.append((next(iter(ids)), site))
        return linked, dict(
            source="Input PDB",
            hydrogen_serials="Input PDB",
            hydrogen_count=len(model._hydrogens),
            without_unique_link=len(model._hydrogens) - len(linked),
            warning="Only H with a unique CONECT partner can be screened.",
        )
    if choice == "recorded":
        if not model.has_recorded_hydrogens:
            raise BioError(
                "Recorded hydrogens require the exact 3MXF example, JQ1 A:1, altloc A."
            )
        raw = (Path(__file__).parent.parent / "data" / "3MXF-donors.json").read_bytes()
        if sha256(raw).hexdigest() != _SNAPSHOT:
            raise BioError("Recorded 3MXF hydrogen data failed the hash check.")
        data = json.loads(raw)
        data["provenance"]["snapshot_sha256"] = _SNAPSHOT
    else:
        from ..preparation import PreparedProtein

        if not isinstance(choice, PreparedProtein):
            raise BioError(
                "Choose 'pdb', 'recorded' for 3MXF, or a matching PreparedProtein."
            )
        data = _prepared_source(model, choice)
    rows = data["rows"]
    if not rows:
        return [], data["provenance"]
    sources = PDBStructure.from_bytes("".join(row + "\n" for _, row in rows).encode()).sites
    return [(row[0], site) for row, site in zip(rows, sources, strict=True)], data[
        "provenance"
    ]


def _donors(
    model: ProteinComplex, choice: str | PreparedProtein
) -> tuple[dict[int, list[ComplexAtom]], dict[str, Any]]:
    rows, info = _sources(model, choice)
    heavy = {a.serial: a for a in (*model.protein, *model.ligand)}
    donors: dict[int, list[ComplexAtom]] = defaultdict(list)
    rejected = []
    for parent, site in rows:
        atom = heavy.get(parent)
        if atom is None or atom.element not in _POLAR:
            continue
        if (atom.residue, atom.residue_name) != (site.residue, site.residue_name):
            raise BioError("Hydrogen and donor belong to different residues.")
        h = _atom(site, hydrogen=True)
        if not 600 <= math.dist(_grid(h), _grid(atom)) <= 1300:
            rejected.append(h.serial)
            continue
        donors[parent].append(h)
        if len(donors[parent]) > 3:
            raise BioError("Too many linked hydrogens at a single N/O donor.")
    info.update(
        usable_hydrogens=sum(map(len, donors.values())), rejected_dh_length=rejected
    )
    return donors, info


def _test(
    d: ComplexAtom, h: ComplexAtom, a: ComplexAtom, distance: Quantity
) -> HydrogenGeometry:
    # Vectors point away from H. Integer differences preserve the PDB grid.
    hd = tuple(x - y for x, y in zip(_grid(d), _grid(h), strict=True))
    ha = tuple(x - y for x, y in zip(_grid(a), _grid(h), strict=True))
    length = math.hypot(*ha)
    if length == 0:
        raise BioError("Coincident H and acceptor make the angle undefined.")
    dot = sum(x * y for x, y in zip(hd, ha, strict=True))
    norm = math.hypot(*hd) * length
    angle = math.degrees(math.acos(max(-1, min(1, dot / norm))))
    return HydrogenGeometry(d, h, a, distance, (length / 10000) * nm, angle)


def inspect_contacts(
    model: ProteinComplex, within: Quantity, hydrogens: str | PreparedProtein
) -> InteractionReport:
    """Classify the same deposited pairs returned by binding_pocket."""
    shell = model.binding_pocket(within=within)
    donors, info = _donors(model, hydrogens)
    connected = set(model._connections)
    records = []
    for pair in shell.contacts:
        a, b = pair.protein, pair.ligand
        elements = {a.element, b.element}
        kind = "other"
        tests = []
        if (min(a.serial, b.serial), max(a.serial, b.serial)) in connected:
            kind = "linked"
        elif elements == {"C"}:
            kind = "carbon"
        elif elements <= _POLAR:
            kind = "polar"
            for d, acceptor in ((a, b), (b, a)):
                for h in donors.get(d.serial, ()):
                    tests.append(_test(d, h, acceptor, pair.distance))
        records.append(Interaction(a, b, pair.distance, kind, tuple(tests)))
    return InteractionReport(
        tuple(records),
        dict(
            **shell.provenance,
            hydrogens=info,
            screen="N/O pairs, both directions, 0.06 <= D-H <= 0.13 nm, 0.20 <= D-A < 0.35 nm, D-H-A > 150 degrees at H. Direct CONECT pairs excluded from screening.",
            limits="Geometry only. Check donor and acceptor chemistry. No typing, protonation inference, water bridges, energy or affinity.",
        ),
    )
