"""One fixed Sage graph assignment with an explicit external charge vector."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from importlib import import_module
from importlib.metadata import version
from itertools import combinations
from pathlib import Path
from typing import Any

from .._engine import fresh, record
from ..units import e
from ._graph import ChargeAssignment, ReviewedLigand, _review, chemistry, parse

FIELD = "openff_unconstrained-2.2.1.offxml"
SHA256 = "124f46daf213453d33d773497c35b34f29e752a42b658223355072663ba05a47"
PINS = {
    "openff-toolkit": "0.19.1",
    "openff-forcefields": "2026.11.0.post1",
    "openff-units": "0.5.0",
}
PathKey = tuple[int, ...]


@dataclass(frozen=True)
class Assignment:
    """Hash-bound mapped parameter table with an explicit graph charge override."""

    directory: Path
    charges: ChargeAssignment
    counts: dict[str, int]
    ledger_sha256: str


SAGE_FIELDS = {
    "2.2.1": (FIELD, SHA256),
    "2.3.0": (
        "openff_unconstrained-2.3.0.offxml",
        "65b926cf38ae4bc2f6f9cac907c3cadba154cc84988dd10ab2c3895aaf2dd995",
    ),
}


def _sage(release: str = "2.2.1") -> tuple[Any, Any]:
    """Load the reviewed Sage file and check its identity and nonbonded rules."""
    try:
        toolkit = import_module("openff.toolkit")
        fields = import_module("openforcefields")
    except ImportError as exc:
        raise RuntimeError("Install the optional kidepolku[openff] profile.") from exc
    if any(version(pkg) != pin for pkg, pin in PINS.items()):
        raise RuntimeError("Use the pinned OpenFF assignment profile.")
    if not fields.__file__:
        raise RuntimeError("Missing OFFXML package path.")
    if release not in SAGE_FIELDS:
        raise ValueError("Choose a supported Sage release.")
    filename, digest = SAGE_FIELDS[release]
    path = Path(fields.__file__).parent / "offxml" / filename
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("Unexpected OFFXML hash.")
    ff = toolkit.ForceField(str(path))
    for key, scale in (("vdW", 0.5), ("Electrostatics", 0.8333333333)):
        h = ff[key]
        if (h.scale12, h.scale13, h.scale14, h.scale15) != (0.0, 0.0, scale, 1.0):
            raise ValueError("Unexpected nonbonded scaling.")
    if ff["vdW"].combining_rules != "Lorentz-Berthelot":
        raise ValueError("Unexpected mixing rule.")
    return toolkit, ff


def _model(graph: ReviewedLigand) -> tuple[Any, Any]:
    toolkit, ff = _sage()
    chem = chemistry()
    mol = parse(graph._raw)
    # Map numbers distinguish chemically equivalent H in some stereo perception tools.
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    mol.ClearComputedProps()
    chem.SanitizeMol(mol)
    chem.AssignStereochemistry(
        mol, cleanIt=True, force=True, flagPossibleStereoCenters=True
    )
    molecule = toolkit.Molecule.from_rdkit(
        mol, hydrogens_are_explicit=True, allow_undefined_stereo=False
    )
    stereo = tuple(
        (graph.atom_maps[i], a.stereochemistry)
        for i, a in enumerate(molecule.atoms)
        if a.stereochemistry
    )
    mapped = {
        frozenset((graph.atom_maps[b.atom1_index], graph.atom_maps[b.atom2_index]))
        for b in molecule.bonds
    }
    if (
        tuple(a.symbol for a in molecule.atoms) != graph.elements
        or stereo != graph.stereo
        or mapped != {frozenset((i, j)) for i, j, _ in graph.bonds}
    ):
        raise ValueError("Changed OpenFF atom order, bonds or stereo.")
    return molecule, ff


def _key(path: PathKey) -> PathKey:
    return min(path, path[::-1])


def _coverage(
    graph: ReviewedLigand, labels: dict[str, Any]
) -> dict[str, list[dict[str, object]]]:
    neighbours: dict[int, set[int]] = {i: set() for i in graph.atom_maps}
    for i, j, _ in graph.bonds:
        neighbours[i].add(j)
        neighbours[j].add(i)
    paths: set[PathKey] = {(i,) for i in graph.atom_maps}
    ledger = {}
    for name in ("vdW", "Bonds", "Angles", "ProperTorsions"):
        expected = {_key(path) for path in paths}
        rows = []
        for indices, parameter in labels[name].items():
            mapped = tuple(graph.atom_maps[i] for i in indices)
            if _key(mapped) not in expected or not getattr(parameter, "id", None):
                raise ValueError(f"Duplicated or untyped {name} assignment.")
            expected.remove(_key(mapped))
            rows.append(dict(maps=mapped, parameters=parameter.to_dict()))
        if expected:
            raise ValueError(f"Untyped {name} site or term {min(expected)}.")
        ledger[name] = rows
        paths = {
            (*path, j) for path in paths for j in neighbours[path[-1]] if j not in path
        }
    if any(terms for name, terms in labels.items() if name not in ledger):
        raise ValueError("Unexpected improper, constraint or additional parameter.")
    return ledger


def _verify_charges(charges: ChargeAssignment) -> None:
    graph = charges.graph
    if _review(graph._raw) != graph or charges.method != "Gasteiger":
        raise ValueError("Unreviewed charge assignment.")
    raw = (charges.directory / "charges.csv").read_bytes()
    if hashlib.sha256(raw).hexdigest() != charges.csv_sha256:
        raise ValueError("Changed charge CSV.")
    expected = [
        f"{i},{el},{q.to(e).value!r}"
        for i, el, q in zip(graph.atom_maps, graph.elements, charges.values, strict=True)
    ]
    if (
        raw.decode().splitlines()[1:] != expected
        or abs(math.fsum(q.value for q in charges.values)) > 1e-10
    ):
        raise ValueError("Charge identity or total differs.")


def parameterize(
    charges: ChargeAssignment, field: str, output: Path | str | None
) -> Assignment:
    """Audit the fixed Sage terms without invoking its default charge generator."""
    if field != FIELD:
        raise ValueError(f"Use {FIELD} only.")
    _verify_charges(charges)
    graph = charges.graph
    molecule, ff = _model(graph)
    ledger = _coverage(graph, ff.label_molecules(molecule.to_topology())[0])
    pairs = []
    scales = {1: (0.0, 0.0), 2: (0.0, 0.0), 3: (0.5, 0.8333333333)}
    spans = {
        _key((r["maps"][0], r["maps"][-1])): length
        for length, name in enumerate(("Bonds", "Angles", "ProperTorsions"), 1)
        for r in ledger[name]
        if isinstance(r["maps"], tuple)
    }
    for pair in combinations(graph.atom_maps, 2):
        v, q = scales.get(spans.get(_key(pair), 4), (1.0, 1.0))
        pairs.append(dict(maps=pair, vdW=v, electrostatics=q))
    data = dict(
        terms=ledger,
        pairs=pairs,
        charges_e=[x.value for x in charges.values],
        atom_maps=graph.atom_maps,
        source="Open Force Field Initiative, Sage 2.2.1, CC BY 4.0",
        offxml_sha256=SHA256,
    )
    raw = json.dumps(data, default=str, indent=2, allow_nan=False).encode()
    directory = fresh(output, "assignment")
    (directory / "ledger.json").write_bytes(raw)
    counts = {name: len(rows) for name, rows in ledger.items()}
    record(
        directory,
        dict(
            graph=graph.provenance,
            versions=PINS,
            field=field,
            offxml_sha256=SHA256,
            charge_override=charges.method,
            csv_sha256=charges.csv_sha256,
            counts=counts,
            mixing="Lorentz-Berthelot",
            limits="Explicit graph charge override. No Sage charge generation.",
        ),
        (),
    )
    return Assignment(directory, charges, counts, hashlib.sha256(raw).hexdigest())
