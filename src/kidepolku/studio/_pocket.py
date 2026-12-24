"""Translate a checked PDB contact set for local interactive inspection."""

from __future__ import annotations

from ..bio.complex import ComplexAtom, ProteinComplex
from ..bio.interactions import InteractionReport
from ..units import nm
from ._science import Data


def _site(atom: ComplexAtom) -> Data:
    return dict(
        serial=atom.serial,
        name=atom.name,
        element=atom.element,
        residue=atom.residue,
        resname=atom.residue_name,
        position_nm=[x.value for x in atom.position],
        occupancy=atom.occupancy,
    )


def _tests(report: InteractionReport) -> list[Data]:
    return [
        dict(
            protein=c.protein.serial,
            ligand=c.ligand.serial,
            donor=t.donor.serial,
            hydrogen=_site(t.hydrogen),
            acceptor=t.acceptor.serial,
            donor_acceptor_nm=t.donor_acceptor.value,
            hydrogen_acceptor_nm=t.hydrogen_acceptor.value,
            angle_degrees=t.angle_degrees,
            passes=t.passes,
        )
        for c in report.contacts
        for t in c.tests
    ]


def pocket_report(system: ProteinComplex) -> Data:
    """Supply sorted pairs once. Keep the optional recorded H layer separate."""
    shell = system.interactions(within=0.60 * nm)
    report = dict(
        format="kidepolku.pocket.v2",
        protein=[_site(a) for a in system.protein],
        ligand=[_site(a) for a in system.ligand],
        links=system.ligand_links,
        contacts=[
            dict(
                protein=c.protein.serial,
                ligand=c.ligand.serial,
                distance_nm=c.distance.value,
                kind=c.kind,
            )
            for c in shell.contacts
        ],
        tests=_tests(shell),
        provenance=shell.provenance,
    )
    if system.has_recorded_hydrogens:
        recorded = system.interactions(within=0.60 * nm, hydrogens="recorded")
        report["recorded"] = dict(tests=_tests(recorded), provenance=recorded.provenance)
    return report


def inspect_pdb(raw: bytes, data: Data) -> Data:
    """List choices before accepting the exact residue and optional alternate label."""
    if data["metric"] == "ligands":
        candidates, labels = ProteinComplex.options(raw)
        if not candidates:
            raise ValueError(
                "No carbon-containing HETATM residue with two or more heavy atoms."
            )
        return dict(candidates=candidates, labels=labels)
    return pocket_report(
        ProteinComplex.from_bytes(raw, ligand=data["ligand"], altloc=data["altloc"])
    )
