"""Read and audit the explicit, synthetic four-site bonded topology format."""

from __future__ import annotations

import json
import math
from collections.abc import Mapping
from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from types import MappingProxyType

from .units import Quantity, Unit, e, g_per_mol, kJ_per_mol, nm, one

_FORMAT = "kidepolku.linear4.v1"
_RAD = Unit("rad", one.dimensions)
_BOND = {"length": nm, "k": kJ_per_mol / nm**2}
_ANGLE = {"angle": _RAD, "k": kJ_per_mol / _RAD**2}
_PROPER = {"k": kJ_per_mol, "periodicity": one, "phase": _RAD}


def _symbol(unit: Unit) -> str:
    # The file uses successive divisions, without display parentheses.
    return unit.symbol.replace("(", "").replace(")", "")


def _unique(pairs: list[tuple[str, object]]) -> dict[str, object]:
    record: dict[str, object] = {}
    for key, value in pairs:
        if key in record:
            raise ValueError(f"Duplicate topology field {key!r}.")
        record[key] = value
    return record


def _fields(value: object, section: str, expected: set[str]) -> dict[str, object]:
    if not isinstance(value, dict):
        raise ValueError(f"Expected a {section} object.")
    if missing := expected.difference(value):
        raise ValueError(f"Missing {section} field(s) {sorted(missing)}.")
    if extra := value.keys() - expected:
        raise ValueError(f"Unexpected {section} field(s) {sorted(extra)}.")
    return value


def _rows(value: object, section: str) -> list[object]:
    if not isinstance(value, list):
        raise ValueError(f"Expected a list for {section}.")
    return value


def _identity(value: object) -> int:
    if type(value) is not int or value <= 0:
        raise ValueError("Atom and residue IDs must be positive integers.")
    return value


def _label(value: object) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Missing atom or residue name.")
    return value


def _quantity(field: str, value: object, unit: Unit) -> Quantity:
    if not isinstance(value, list) or len(value) != 2 or value[1] != _symbol(unit):
        raise ValueError(f"Expected {field} as [number, unit] in {_symbol(unit)}.")
    number = value[0]
    if type(number) not in (int, Decimal):
        raise ValueError(f"Expected a finite number for {field}.")
    # Refuse silent loss of decimal digits on import and export.
    numeric = float(Decimal(number))
    if not math.isfinite(numeric) or Decimal(str(numeric)) != number:
        raise ValueError(f"Cannot preserve {field} as a finite quantity.")
    return Quantity(numeric, unit)


def _pair(q: Quantity) -> list[float | str]:
    return [q.value, _symbol(q.unit)]


@dataclass(frozen=True)
class TopologyAtom:
    """One labelled atom in input order, addressed by its original ID."""

    id: int
    name: str
    residue_id: int
    residue_name: str
    mass: Quantity
    charge: Quantity

    @classmethod
    def _read(cls, row: object) -> TopologyAtom:
        data = _fields(
            row, "atom", {"id", "name", "residue_id", "residue_name", "mass", "charge"}
        )
        mass = _quantity("mass", data["mass"], g_per_mol)
        if mass.value <= 0:
            raise ValueError("Atom mass must be positive.")
        return cls(
            _identity(data["id"]),
            _label(data["name"]),
            _identity(data["residue_id"]),
            _label(data["residue_name"]),
            mass,
            _quantity("charge", data["charge"], e),
        )

    def _record(self) -> dict[str, object]:
        return {
            "id": self.id,
            "name": self.name,
            "residue_id": self.residue_id,
            "residue_name": self.residue_name,
            "mass": _pair(self.mass),
            "charge": _pair(self.charge),
        }


@dataclass(frozen=True)
class BondedTerm:
    """An explicit term with the input orientation and named, unit-bearing parameters."""

    atom_ids: tuple[int, ...]
    form: str
    parameters: Mapping[str, Quantity]

    def _record(self) -> dict[str, object]:
        return {
            "atoms": self.atom_ids,
            "form": self.form,
            **{name: _pair(q) for name, q in self.parameters.items()},
        }


def _terms(
    data: dict[str, object],
    chain: tuple[int, ...],
    section: str,
    size: int,
    form: str,
    units: dict[str, Unit],
) -> tuple[BondedTerm, ...]:
    # The separately declared chain is a checklist. Never synthesize missing terms.
    required = {chain[i : i + size] for i in range(len(chain) - size + 1)}
    seen = set()
    terms = []
    for row in _rows(data[section], section):
        fields = _fields(row, section, {"atoms", "form", *units})
        if fields["form"] != form:
            raise ValueError(f"Unknown functional form for {section}. Expected {form}.")
        ids = tuple(_identity(i) for i in _rows(fields["atoms"], section))
        if absent := set(ids).difference(chain):
            raise ValueError(f"{section} references missing atom IDs {sorted(absent)}.")
        key = ids if ids in required else ids[::-1]
        if key not in required:
            raise ValueError(f"Unexpected {section} path {ids} for the declared chain.")
        if key in seen:
            raise ValueError(f"Duplicate {section} term {ids}.")
        seen.add(key)
        params = {name: _quantity(name, fields[name], unit) for name, unit in units.items()}
        if "periodicity" in params:
            n = params["periodicity"].value
            if not n.is_integer() or n <= 0:
                raise ValueError("Proper torsion periodicity must be a positive integer.")
        terms.append(BondedTerm(ids, form, MappingProxyType(params)))
    if missing := required - seen:
        raise ValueError(f"Missing {section} term(s) {sorted(missing)}.")
    return tuple(terms)


@dataclass(frozen=True)
class Topology:
    """An ordered, explicitly parameterized four-site chain for inspection only."""

    atoms: tuple[TopologyAtom, ...]
    chain: tuple[int, ...]
    bonds: tuple[BondedTerm, ...]
    angles: tuple[BondedTerm, ...]
    torsions: tuple[BondedTerm, ...]
    source_sha256: str

    @classmethod
    def read(cls, path: str | Path) -> Topology:
        """Read a linear4 JSON file, validating every required term before returning."""
        raw = Path(path).read_bytes()
        data = _fields(
            json.loads(raw, object_pairs_hook=_unique, parse_float=Decimal),
            "topology",
            {"format", "atoms", "chain", "bonds", "angles", "torsions"},
        )
        if data["format"] != _FORMAT:
            raise ValueError(f"Unsupported topology format. Expected {_FORMAT}.")
        atoms = tuple(TopologyAtom._read(row) for row in _rows(data["atoms"], "atoms"))
        ids = {atom.id for atom in atoms}
        if len(ids) != len(atoms):
            raise ValueError("Duplicate atom ID.")
        chain = tuple(_identity(i) for i in _rows(data["chain"], "chain"))
        if len(chain) != 4 or len(ids) != 4 or set(chain) != ids:
            raise ValueError(
                "The chain must reference exactly four distinct, declared atoms."
            )
        return cls(
            atoms,
            chain,
            _terms(data, chain, "bonds", 2, "harmonic", _BOND),
            _terms(data, chain, "angles", 3, "harmonic", _ANGLE),
            _terms(data, chain, "torsions", 4, "periodic_proper", _PROPER),
            sha256(raw).hexdigest(),
        )

    @property
    def total_mass(self) -> Quantity:
        """Sum atom masses in g/mol."""
        return math.fsum(a.mass.value for a in self.atoms) * g_per_mol

    @property
    def total_charge(self) -> Quantity:
        """Sum signed charges in elementary charge units."""
        return math.fsum(a.charge.value for a in self.atoms) * e

    @property
    def counts(self) -> dict[str, int]:
        """Count sites and each kind of explicit term."""
        return {
            "atoms": len(self.atoms),
            "bonds": len(self.bonds),
            "angles": len(self.angles),
            "torsions": len(self.torsions),
        }

    @property
    def provenance(self) -> dict[str, str]:
        """Identify the format and the exact source bytes."""
        return {"format": _FORMAT, "source_sha256": self.source_sha256}

    def write(self, path: str | Path) -> None:
        """Export the parsed values in input order, without renumbering or fitting."""
        data = {
            "format": _FORMAT,
            "chain": self.chain,
            "atoms": [a._record() for a in self.atoms],
            "bonds": [t._record() for t in self.bonds],
            "angles": [t._record() for t in self.angles],
            "torsions": [t._record() for t in self.torsions],
        }
        Path(path).write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )

    def check_graph(self, psf: str | Path) -> dict[str, object]:
        """Compare ordered labels and connectivity to the independent linear4 PSF."""
        from importlib import import_module
        from io import StringIO

        raw = Path(psf).read_bytes()
        digest = sha256(raw).hexdigest()
        if digest != "84c5e490427f1b4e0f958edc99221a57cabe475f4944424667dbfbb0b1eb800b":
            raise ValueError("Expected the frozen linear4 PSF. Its SHA-256 differs.")
        try:
            reader = import_module("MDAnalysis.topology.PSFParser")
        except ImportError as exc:
            raise RuntimeError("Install kidepolku[mdanalysis] for PSF comparison.") from exc
        version = import_module("MDAnalysis").__version__
        if version != "2.11.0":
            raise ValueError("This check requires MDAnalysis 2.11.0.")
        graph = reader.PSFParser(StringIO(raw.decode("ascii"))).parse()
        # This PSF has one residue. Its type column maps one-based PSF slots to source IDs.
        ids = tuple(int(label[1:]) for label in graph.types.values)
        if tuple(a.id for a in self.atoms) != ids:
            raise ValueError("Atom order or ID differs from the frozen labelled graph.")
        for i, a in enumerate(self.atoms):
            if (a.name, a.residue_id, a.residue_name, a.mass.value, a.charge.value) != (
                graph.names.values[i],
                graph.resids.values[0],
                graph.resnames.values[0],
                graph.masses.values[i],
                graph.charges.values[i],
            ):
                raise ValueError(f"Atom {a.id} identity, mass or charge mismatch.")

        def key(path: tuple[int, ...]) -> tuple[int, ...]:
            return min(path, path[::-1])

        for terms, paths in [
            (self.bonds, graph.bonds),
            (self.angles, graph.angles),
            (self.torsions, graph.dihedrals),
        ]:
            observed = sorted(key(t.atom_ids) for t in terms)
            expected = sorted(key(tuple(ids[i] for i in row)) for row in paths.values)
            if observed != expected:
                raise ValueError("Connectivity differs from the frozen PSF.")
        return {
            **self.provenance,
            "psf_sha256": digest,
            "provider": f"MDAnalysis {version}",
            "ids": ids,
            "counts": self.counts,
        }
