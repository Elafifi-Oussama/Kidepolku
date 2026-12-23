"""Audit the original Kidepolku synthetic four-site example (Apache-2.0)."""

import hashlib
import json
from decimal import Decimal
from pathlib import Path

import pytest

from kidepolku import Topology, e, g_per_mol, kJ_per_mol, nm

SOURCE = Path(__file__).parent / "fixtures" / "topology" / "linear4.json"
SECTIONS = ["bonds", "angles", "torsions"]


def test_order_and_totals() -> None:
    topology = Topology.read(SOURCE)
    assert topology.counts == {"atoms": 4, "bonds": 3, "angles": 2, "torsions": 1}
    assert topology.chain == (31, 7, 92, 14)
    assert [(a.id, a.name, a.residue_id, a.residue_name) for a in topology.atoms] == [
        (31, "X1", 8, "SYN"),
        (7, "X2", 8, "SYN"),
        (92, "X3", 8, "SYN"),
        (14, "X4", 8, "SYN"),
    ]
    assert [a.mass for a in topology.atoms] == [
        n * g_per_mol for n in (10.25, 11.5, 12.75, 13)
    ]
    assert [a.charge for a in topology.atoms] == [n * e for n in (0.5, -0.25, 0.125, 0.625)]
    # (10.25 + 11.50) + (12.75 + 13.00) = 21.75 + 25.75.
    assert topology.total_mass == 47.5 * g_per_mol
    # (0.50 - 0.25) + (0.125 + 0.625) = 0.25 + 0.75.
    assert topology.total_charge == 1 * e
    assert topology.provenance == {
        "format": "kidepolku.linear4.v1",
        "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    }


def test_terms_and_units() -> None:
    t = Topology.read(SOURCE)
    assert [b.atom_ids for b in t.bonds] == [(31, 7), (7, 92), (92, 14)]
    assert [a.atom_ids for a in t.angles] == [(31, 7, 92), (7, 92, 14)]
    assert all(term.form == "harmonic" for term in t.bonds + t.angles)
    assert t.bonds[1].parameters["length"] == 0.16 * nm
    assert t.bonds[1].parameters["k"] == 1400 * (kJ_per_mol / nm**2)
    assert t.angles[0].parameters["angle"].unit.symbol == "rad"
    assert t.angles[0].parameters["k"].value == 45
    assert t.angles[0].parameters["k"].unit.dimensions == kJ_per_mol.dimensions
    (proper,) = t.torsions
    assert proper.form == "periodic_proper" and proper.atom_ids == t.chain
    assert proper.parameters["periodicity"].unit.symbol == "1"
    assert proper.parameters["periodicity"].value == 3
    assert proper.parameters["phase"].unit.symbol == "rad"
    assert proper.parameters["phase"].value == 0.25
    assert proper.parameters["k"] == 2.5 * kJ_per_mol


@pytest.mark.parametrize("reordered", [False, True])
def test_export_preserves_records(tmp_path: Path, reordered: bool) -> None:
    raw = SOURCE.read_bytes()
    if reordered:
        data = json.loads(raw)
        data["atoms"].reverse()
        data["bonds"].reverse()
        for section in SECTIONS:
            data[section][0]["atoms"].reverse()
        raw = json.dumps(data).encode()
    source = tmp_path / "input.json"
    source.write_bytes(raw)
    t = Topology.read(source)
    source.unlink()
    assert t.source_sha256 == hashlib.sha256(raw).hexdigest()
    assert [a.id for a in t.atoms] == ([14, 92, 7, 31] if reordered else [31, 7, 92, 14])
    output = tmp_path / "out.json"
    t.write(output)
    assert json.loads(output.read_bytes(), parse_float=Decimal) == json.loads(
        raw, parse_float=Decimal
    )
    reread = Topology.read(output)
    assert reread.atoms == t.atoms and reread.chain == t.chain
    assert (reread.bonds, reread.angles, reread.torsions) == (t.bonds, t.angles, t.torsions)
    assert reread.source_sha256 == hashlib.sha256(output.read_bytes()).hexdigest()


def reject(tmp_path: Path, data: object, reason: str) -> None:
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match=reason):
        Topology.read(path)


@pytest.mark.parametrize(
    ("section", "index"),
    [
        ("bonds", 0),
        ("bonds", 1),
        ("bonds", 2),
        ("angles", 0),
        ("angles", 1),
        ("torsions", 0),
    ],
)
def test_missing_term(tmp_path: Path, section: str, index: int) -> None:
    data = json.loads(SOURCE.read_bytes())
    del data[section][index]
    reject(tmp_path, data, f"Missing {section} term")


@pytest.mark.parametrize("section", SECTIONS)
@pytest.mark.parametrize("reverse", [True, False])
def test_duplicate_term(tmp_path: Path, section: str, reverse: bool) -> None:
    data = json.loads(SOURCE.read_bytes())
    row = data[section][0].copy()
    if reverse:
        row["atoms"] = row["atoms"][::-1]
    data[section].append(row)
    reject(tmp_path, data, f"Duplicate {section}")


@pytest.mark.parametrize("section", SECTIONS)
def test_missing_atom_and_unsupported_form(tmp_path: Path, section: str) -> None:
    data = json.loads(SOURCE.read_bytes())
    data[section][0]["atoms"][-1] = 999
    reject(tmp_path, data, "missing atom IDs.*999")
    data = json.loads(SOURCE.read_bytes())
    data[section][0]["form"] = "unrecognized"
    reject(tmp_path, data, "Unknown functional form")


@pytest.mark.parametrize(
    ("section", "field"),
    [
        ("atoms", "mass"),
        ("atoms", "charge"),
        ("bonds", "length"),
        ("bonds", "k"),
        ("angles", "angle"),
        ("angles", "k"),
        ("torsions", "periodicity"),
        ("torsions", "phase"),
        ("torsions", "k"),
    ],
)
def test_explicit_units_and_required_parameters(
    tmp_path: Path, section: str, field: str
) -> None:
    data = json.loads(SOURCE.read_bytes())
    row = data[section][0]
    number = row[field][0]
    row[field] = number
    reject(tmp_path, data, "unit")
    row[field] = [number, "K"]
    reject(tmp_path, data, "unit")
    del row[field]
    reject(tmp_path, data, "Missing")


@pytest.mark.parametrize(
    ("section", "field", "value", "reason"),
    [
        ("atoms", "id", 7, "Duplicate atom ID"),
        ("atoms", "id", True, "positive integers"),
        ("atoms", "name", " ", "name"),
        ("atoms", "mass", [0, "g/mol"], "positive"),
        ("atoms", "mass", [-1, "g/mol"], "positive"),
        ("atoms", "charge", [True, "e"], "finite"),
        ("atoms", "charge", [float("nan"), "e"], "finite"),
        ("atoms", "charge", [2**53 + 1, "e"], "preserve"),
        ("bonds", "atoms", [31, 92], "Unexpected bonds path"),
        ("angles", "atoms", [31, 92, 7], "Unexpected angles path"),
        ("torsions", "atoms", [31, 7, 92, 92], "Unexpected torsions path"),
        ("torsions", "periodicity", [1.5, "1"], "positive integer"),
        ("torsions", "periodicity", [0, "1"], "positive integer"),
        ("torsions", "improper", True, "Unexpected torsions field"),
    ],
)
def test_invalid_record(
    tmp_path: Path, section: str, field: str, value: object, reason: str
) -> None:
    data = json.loads(SOURCE.read_bytes())
    data[section][0][field] = value
    reject(tmp_path, data, reason)


def test_schema(tmp_path: Path) -> None:
    data = json.loads(SOURCE.read_bytes())
    reject(tmp_path, {**data, "format": "unknown"}, "Unsupported topology")
    reject(tmp_path, {**data, "chain": [31, 7, 92, 92]}, "four distinct")
    reject(tmp_path, {**data, "atoms": data["atoms"][:-1]}, "four distinct")
    del data["torsions"]
    reject(tmp_path, data, "Missing topology")
    path = tmp_path / "duplicate.json"
    path.write_bytes(SOURCE.read_bytes().replace(b'"id": 31', b'"id": 99, "id": 31'))
    with pytest.raises(ValueError, match="Duplicate topology field"):
        Topology.read(path)
