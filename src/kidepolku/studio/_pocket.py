"""Translate a checked PDB contact set for local interactive inspection."""

from __future__ import annotations

from ..bio.complex import ComplexAtom, ProteinComplex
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


def pocket_report(system: ProteinComplex) -> Data:
    """Supply sorted pairs once. Studio filters this list without changing geometry."""
    shell = system.binding_pocket(within=0.60 * nm)
    return dict(
        format="kidepolku.pocket.v1",
        protein=[_site(a) for a in system.protein],
        ligand=[_site(a) for a in system.ligand],
        links=system.ligand_links,
        contacts=[
            dict(
                protein=c.protein.serial,
                ligand=c.ligand.serial,
                distance_nm=c.distance.value,
            )
            for c in shell.contacts
        ],
        provenance=shell.provenance,
    )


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
