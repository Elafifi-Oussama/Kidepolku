"""Checked intermolecular distances, angle geometry and evidence boundaries."""

import io
import math
from collections import Counter
from dataclasses import replace
from unittest.mock import patch

import pytest

from kidepolku import K, ProteinComplex, angstrom, nm
from kidepolku.bio import BioError
from kidepolku.bio.complex import brd4_source
from kidepolku.studio._pocket import pocket_report


def _sample(
    acceptor: tuple[float, float] = (3, 0),
    hydrogen: tuple[float, float] = (1, 0),
    links: tuple[tuple[int, int], ...] = ((1, 5),),
    ligand_donor: bool = False,
) -> ProteinComplex:
    lines = []
    for i, (tag, name, res, num, x, y, element) in enumerate(
        (
            ("ATOM", "N", "GLY", 4, 0, 0, "N"),
            ("ATOM", "CA", "GLY", 4, -1.4, 0, "C"),
            ("ATOM", "C", "GLY", 4, -2, 1.3, "C"),
            ("ATOM", "O", "GLY", 4, -3.2, 1.4, "O"),
            ("HETATM", "H1", "LIG", 7, *hydrogen, "H")
            if ligand_donor
            else ("ATOM", "H", "GLY", 4, *hydrogen, "H"),
            ("HETATM", "C1", "LIG", 7, acceptor[0] + 1.4, acceptor[1], "C"),
            ("HETATM", "O1", "LIG", 7, *acceptor, "O"),
        ),
        1,
    ):
        lines.append(
            f"{tag:<6}{i:5} {name:>4} {res} A{num:4}    {x:8.3f}{y:8.3f}{0:8.3f}{1:6.2f}{10:6.2f}          {element:>2}\n"
        )
    lines.extend(f"CONECT{i:5}{j:5}\n" for i, j in links)
    return ProteinComplex.from_bytes("".join(lines).encode(), ligand="A:7")


@pytest.mark.parametrize(
    ("distance", "passing"),
    [(1.999, False), (2, True), (3, True), (3.499, True), (3.5, False), (3.501, False)],
)
def test_strict_distance_and_units(distance: float, passing: bool) -> None:
    c = _sample((distance, 0))
    check = c.interactions(within=4 * angstrom)
    (test,) = check.contacts[0].tests
    assert (test.donor.serial, test.hydrogen.serial, test.acceptor.serial) == (1, 5, 7)
    assert test.passes is passing and test.angle_degrees == 180
    assert test.donor_acceptor.value == pytest.approx(distance / 10)
    assert test.hydrogen_acceptor.value == pytest.approx((distance - 1) / 10)
    assert len(check.hydrogen_bond_candidates) == int(passing)
    assert c.interactions(within=0.19 * nm).contacts == ()
    with pytest.raises(ValueError, match="radius"):
        c.interactions(within=4 * K)


def test_angle_at_hydrogen_and_reverse_direction() -> None:
    (test,) = _sample((1, 2.4)).interactions(within=0.40 * nm).contacts[0].tests
    assert test.angle_degrees == 90 and not test.passes
    assert not replace(test, angle_degrees=150).passes
    assert replace(test, angle_degrees=150.001).passes
    c = _sample(hydrogen=(2, 0), links=((5, 7), (7, 5)), ligand_donor=True)
    (t,) = c.interactions(within=0.40 * nm).hydrogen_bond_candidates
    assert (t.donor.serial, t.hydrogen.serial, t.acceptor.serial) == (7, 5, 1)
    assert t.hydrogen_acceptor == 0.2 * nm


@pytest.mark.parametrize("links", [(), ((5, 1), (2, 5)), ((5, 2),)])
def test_no_hydrogen_assignment_from_distance(links: tuple[tuple[int, int], ...]) -> None:
    report = _sample(links=links).interactions(within=0.4 * nm)
    assert report.contacts[0].kind == "polar" and not report.contacts[0].tests
    assert report.provenance["hydrogens"]["usable_hydrogens"] == 0


def test_invalid_hydrogen_link_evidence() -> None:
    report = _sample(hydrogen=(1.31, 0)).interactions(within=0.4 * nm)
    assert not report.contacts[0].tests
    assert report.provenance["hydrogens"]["rejected_dh_length"] == [5]
    linked = _sample(links=((1, 5), (7, 1))).interactions(within=0.4 * nm)
    assert linked.contacts[0].kind == "linked" and not linked.contacts[0].tests
    with pytest.raises(BioError, match="different residues"):
        _sample(links=((5, 7),)).interactions(within=0.4 * nm)
    with pytest.raises(BioError, match="Coincident"):
        _sample((1, 0)).interactions(within=0.4 * nm)


def test_no_silent_model_and_no_heavy_site_changes() -> None:
    c = ProteinComplex.example()
    original = c.binding_pocket(within=0.4 * nm)
    report = c.interactions(within=0.4 * nm)
    assert not any(pair.tests for pair in report.contacts)
    assert report.provenance["hydrogens"]["hydrogen_count"] == 0
    assert Counter(pair.kind for pair in report.contacts) == {
        "carbon": 28,
        "polar": 3,
        "other": 16,
    }
    model = c.interactions(within=0.4 * nm, hydrogens="recorded")
    for a, b in zip(original.contacts, model.contacts, strict=True):
        assert (a.protein, a.ligand, a.distance) == (b.protein, b.ligand, b.distance)
    assert sum(len(pair.tests) for pair in model.contacts) == 4
    first, second = model.contacts[0].tests
    assert model.hydrogen_bond_candidates == (first,)
    assert (first.donor.serial, first.hydrogen.name, first.acceptor.serial) == (
        854,
        "HD21",
        1091,
    )
    assert first.hydrogen.serial == 1668 and first.angle_degrees == pytest.approx(
        162.58297484
    )
    assert first.hydrogen_acceptor.value == pytest.approx(0.2179399229)
    assert second.hydrogen.name == "HD22" and second.angle_degrees == pytest.approx(
        46.06028654
    )
    assert not second.passes
    src = model.provenance["hydrogens"]
    assert src["altloc"] == "A" and src["pH"] == 7 and src["seed"] == 42
    assert src["usable_hydrogens"] == 228 and src["source_sha256"] == c.source_sha256
    assert not c.interactions(within=0.31 * nm, hydrogens="recorded").contacts


@pytest.mark.parametrize(("label", "ligand"), [("B", "A:1"), ("A", "A:3")])
def test_reject_incompatible_recorded_model(label: str, ligand: str) -> None:
    c = ProteinComplex.from_bytes(brd4_source(), ligand=ligand, altloc=label)
    assert not c.has_recorded_hydrogens
    with pytest.raises(BioError, match="exact 3MXF"):
        c.interactions(within=0.4 * nm, hydrogens="recorded")
    with pytest.raises(BioError, match="Choose"):
        c.interactions(within=0.4 * nm, hydrogens="infer")


def test_recorded_digest_is_checked() -> None:
    c = ProteinComplex.example()
    with (
        patch("kidepolku.bio.interactions._SNAPSHOT", "0" * 64),
        pytest.raises(BioError, match="hash"),
    ):
        c.interactions(within=0.4 * nm, hydrogens="recorded")


def test_studio_reports_separate_evidence() -> None:
    r = pocket_report(ProteinComplex.example())
    assert len(r["contacts"]) == 508 and r["tests"] == []
    assert r["provenance"]["hydrogens"]["source"] == "Input PDB"
    tests = r["recorded"]["tests"]
    assert sum(t["passes"] for t in tests) == 1
    assert tests[0]["hydrogen"]["position_nm"] == pytest.approx([3.3715, 1.8008, -0.1801])
    local = pocket_report(_sample())
    assert "recorded" not in local
    assert local["tests"][0]["passes"]


def test_mdanalysis_angles_and_distances() -> None:
    mda = pytest.importorskip("MDAnalysis")
    pdb = mda.Universe(io.StringIO(brd4_source().decode()), format="PDB")
    xyz = {atom.id: atom.position for atom in pdb.atoms}
    report = ProteinComplex.example().interactions(within=0.6 * nm, hydrogens="recorded")
    for pair in report.contacts:
        for t in pair.tests:
            d, a = xyz[t.donor.serial], xyz[t.acceptor.serial]
            h = pytest.importorskip("numpy").array(
                [q.to(angstrom).value for q in t.hydrogen.position]
            )
            angle = math.degrees(mda.lib.distances.calc_angles(d, h, a))
            assert abs(angle - t.angle_degrees) < 0.001
            assert (
                abs(mda.lib.distances.calc_bonds(h, a) / 10 - t.hydrogen_acceptor.value)
                < 5e-7
            )
