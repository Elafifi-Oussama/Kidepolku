"""Explicit, local 3D choices derived from a checked public compound record."""

from __future__ import annotations

import hashlib
import math
from importlib import import_module
from typing import Any

from ..bio._graph import chemistry
from ..bio._pubchem import (
    PubChemPreparation,
    checked_graph,
    embed_graph,
    parent_graph,
    verified_origin,
)
from ..bio.search import _receipt
from ..ligand_preparation import _verified_sdf
from ..molecule import Atom, Molecule
from ..units import angstrom
from ._geometry import PREPARED, PREPARED_LIMIT, LocalGeometry, _snapshot, geometry
from ._ligand import _drawing
from ._science import Candidate, Data, _integer


def _label(graph: Any) -> str:
    """Site numbers refer to the displayed model, not to the source SMILES."""
    chem = chemistry()
    graph = chem.Mol(graph)
    chem.AssignCIPLabels(graph)
    labels = [
        f"{atom.GetIdx() + 1} {atom.GetProp('_CIPCode')}"
        for atom in graph.GetAtoms()
        if atom.HasProp("_CIPCode")
    ]
    for bond in graph.GetBonds():
        if bond.HasProp("_CIPCode"):
            labels.append(
                f"{bond.GetBeginAtomIdx() + 1}–{bond.GetEndAtomIdx() + 1} {bond.GetProp('_CIPCode')}"
            )
    return ", ".join(labels) or "As specified"


def _choices(candidate: Candidate, data: Data) -> tuple[PubChemPreparation, int, list[str]]:
    seed = _integer(data.get("seed"), 1, 2147483645, "Seed")
    origin = verified_origin(candidate.ligand(), data["cid"], 0, seed)
    chem = chemistry()
    parent = parent_graph(origin)
    count = int(chem.AddHs(parent).GetNumAtoms())
    if not 2 <= count <= PREPARED_LIMIT:
        raise ValueError(f"Prepare 3D supports 2–{PREPARED_LIMIT} atoms including H.")
    missing = 0
    for site in chem.FindPotentialStereo(parent):
        if str(site.type) not in ("Atom_Tetrahedral", "Bond_Double"):
            raise ValueError("Unsupported stereo type. Choose a specific record.")
        if str(site.specified) != "Specified":
            missing += 1
    if missing > 3:
        raise ValueError(
            "More than three unspecified sites. Choose a more specific record."
        )
    enum = import_module("rdkit.Chem.EnumerateStereoisomers")
    opts = enum.StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=8)
    variants = sorted(
        {
            str(chem.MolToSmiles(g))
            for g in enum.EnumerateStereoisomers(parent, options=opts)
        }
    )
    if not variants:
        raise ValueError("No supported stereochemical assignment.")
    return origin, count, variants


def conformer_options(candidate: Candidate, data: Data) -> Data:
    if set(data) != {"key", "cid", "seed"}:
        raise ValueError("Review a source CID and seed first.")
    _, count, variants = _choices(candidate, data)
    return dict(
        atoms=count,
        variants=[
            dict(smiles=s, label=_label(checked_graph(s)), image=_drawing(s))
            for s in variants
        ],
    )


def _mechanics(full: Any, action: str) -> Data:
    """RDKit MMFF94 returns kcal/mol. Never substitute a different force field."""
    if action == "embed":
        return {}
    ff = import_module("rdkit.Chem.rdForceFieldHelpers")
    # MMFF typing can change aromaticity flags. Keep the export graph untouched.
    working = chemistry().Mol(full)
    props = ff.MMFFGetMoleculeProperties(working, mmffVariant="MMFF94")
    if props is None:
        raise ValueError("No complete MMFF94 parameters. Choose 3D coordinates only.")
    field = ff.MMFFGetMoleculeForceField(working, props)
    if field is None:
        raise ValueError("Cannot initialize MMFF94 for this structure.")
    initial = float(field.CalcEnergy()) * 4.184
    if action == "minimize":
        if field.Minimize(maxIts=1000) != 0:
            raise ValueError(
                "MMFF94 did not converge in 1000 iterations. Try another seed."
            )
        full.RemoveAllConformers()
        full.AddConformer(working.GetConformer(), assignId=True)
    final = float(field.CalcEnergy()) * 4.184
    if not all(map(math.isfinite, (initial, final))) or final > initial + 1e-6:
        raise ValueError("Invalid MMFF94 energy. Check the starting geometry.")
    return dict(
        method="MMFF94",
        minimized=action == "minimize",
        initial_kj_mol=initial,
        final_kj_mol=final,
    )


def build_conformer(candidate: Candidate, data: Data) -> LocalGeometry:
    """Rebuild choices server-side. Never attach a parent CID as a local isomer ID."""
    if set(data) != {"key", "cid", "seed", "smiles", "action"} or data.get(
        "action"
    ) not in ("embed", "energy", "minimize"):
        raise ValueError("Select one stereoisomer and a 3D preparation method.")
    origin, _, variants = _choices(candidate, data)
    smiles = data["smiles"]
    if smiles not in variants:
        raise ValueError("Choose a listed stereoisomer for the selected CID.")
    graph = checked_graph(smiles)
    label = _label(graph)
    full = embed_graph(graph, origin.seed)
    mechanics = _mechanics(full, data["action"])
    sdf = _verified_sdf(full, graph)
    digest = hashlib.sha256(sdf).hexdigest()
    conformer = full.GetConformer()
    molecule = Molecule(
        [
            Atom(
                a.GetSymbol(),
                tuple(float(v) * angstrom for v in conformer.GetAtomPosition(a.GetIdx())),
            )
            for a in full.GetAtoms()
        ],
        source_sha256=digest,
    )
    title = candidate.hit.title or candidate.hit.iupac_name or f"CID {origin.cid}"
    receipt = dict(
        origin=PREPARED,
        title=f"{title} · site {label}" if label != "As specified" else f"{title} · 3D",
        parent=_receipt(candidate.page, candidate.hit),
        parent_url=origin.url,
        citation=origin.citation,
        fetched_at=origin.fetched_at,
        smiles=smiles,
        stereo=label,
        seed=origin.seed,
        embedding=origin.embedding,
        rdkit=origin.rdkit,
        action=data["action"],
        mechanics=mechanics,
        unit="nm",
        sdf=sdf.decode("ascii"),
        file_sha256=digest,
        source_bonds=[
            [b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1] for b in full.GetBonds()
        ],
        edits=[],
    )
    local = _snapshot(molecule, receipt)
    receipt["prepared_sha256"] = geometry(local.molecule)["sha256"]
    return local
