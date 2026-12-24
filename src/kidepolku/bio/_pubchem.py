"""Turn one explicitly confirmed PubChem graph into a seeded geometry."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from importlib import import_module
from importlib.metadata import version
from typing import TYPE_CHECKING, Any

from ..molecule import Atom, Bond, Molecule
from ..units import angstrom, e
from ._cache import _host
from ._common import BioError
from ._graph import chemistry
from .search import SearchChoice, verify_choice

if TYPE_CHECKING:
    from .ligand import Ligand


@dataclass(frozen=True)
class PubChemPreparation:
    """Identity, public source and reproducible local embedding recipe."""

    cid: int
    formula: str
    smiles: str
    charge_number: int
    url: str
    citation: str
    fetched_at: str
    record_sha256: str
    rdkit: str
    seed: int
    embedding: str = "ETKDGv3 with explicit hydrogen atoms, one thread"

    search_choice: SearchChoice | None = None

    def check_geometry(self, molecule: Molecule) -> None:
        """Check site order, estimated connectivity and specified 3D stereo."""
        chem = chemistry()
        graph = _graph(self)
        full = chem.AddHs(graph)
        if tuple(a.GetSymbol() for a in full.GetAtoms()) != tuple(
            a.symbol for a in molecule.atoms
        ):
            raise BioError("PubChem element order changed.")
        conformer = chem.Conformer(len(molecule.atoms))
        for i, site in enumerate(molecule.atoms):
            conformer.SetAtomPosition(i, tuple(q.to(angstrom).value for q in site.position))
        full.AddConformer(conformer, assignId=True)
        inferred = chem.Mol(full)
        import_module("rdkit.Chem.rdDetermineBonds").DetermineConnectivity(
            inferred, useVdw=True, covFactor=1.3
        )
        if _edges(inferred) != _edges(full):
            raise BioError("Distances disagree with the confirmed PubChem connectivity.")
        chem.RemoveStereochemistry(full)
        chem.AssignStereochemistryFrom3D(full, replaceExistingTags=True)
        if chem.MolToSmiles(chem.RemoveHs(full)) != chem.MolToSmiles(graph):
            raise BioError(
                "3D stereochemistry disagrees with the confirmed PubChem record."
            )


def _edges(mol: Any) -> set[tuple[int, int]]:
    return {
        (min(i, j), max(i, j))
        for b in mol.GetBonds()
        for i, j in [(b.GetBeginAtomIdx(), b.GetEndAtomIdx())]
    }


def _organic_graph(smiles: str) -> Any:
    """Check the chemical domain before checking or enumerating stereo."""
    chem = chemistry()
    params = chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    params.removeHs = False
    mol = chem.MolFromSmiles(smiles, params)
    if mol is None or len(chem.GetMolFrags(mol)) != 1:
        raise BioError("Use one connected, sanitised structure.")
    if any(
        a.GetIsotope()
        or a.GetNumRadicalElectrons()
        or a.GetAtomMapNum()
        or a.GetSymbol() not in ("H", "C", "N", "O", "F")
        for a in mol.GetAtoms()
    ):
        raise BioError("Require standard H, C, N, O and F without radicals or atom maps.")
    return mol


def checked_graph(smiles: str) -> Any:
    """Parse one small organic graph with fully specified supported stereo."""
    chem = chemistry()
    mol = _organic_graph(smiles)
    if any(
        str(site.specified) != "Specified"
        or str(site.type) not in ("Atom_Tetrahedral", "Bond_Double")
        for site in chem.FindPotentialStereo(mol)
    ):
        raise BioError(
            "Unresolved or unsupported stereochemistry. Choose a specific stereoisomer."
        )
    return mol


def parent_graph(origin: PubChemPreparation) -> Any:
    """Verify the original record before proposing any local stereo choices."""
    return _verify_parent(origin, _organic_graph(origin.smiles))


def _graph(origin: PubChemPreparation) -> Any:
    return _verify_parent(origin, checked_graph(origin.smiles))


def _verify_parent(origin: PubChemPreparation, mol: Any) -> Any:
    chem = chemistry()
    formula = import_module("rdkit.Chem.rdMolDescriptors").CalcMolFormula(mol)
    if formula != origin.formula or chem.GetFormalCharge(mol) != origin.charge_number:
        raise BioError("PubChem formula or charge disagrees with SMILES.")
    if origin.search_choice and origin.search_choice.inchikey:
        if chem.MolToInchiKey(mol) != origin.search_choice.inchikey:
            raise BioError("PubChem InChIKey disagrees with the selected structure.")
    return mol


def verified_origin(
    ligand: Ligand, confirm_cid: int, charge: int, seed: int
) -> PubChemPreparation:
    """Check the selected CID and the unmodified response before using its SMILES."""
    if type(confirm_cid) is not int or confirm_cid != ligand.cid:
        raise BioError("Inspect the compound and confirm its exact PubChem CID.")
    if type(charge) is not int or charge * e != ligand.charge:
        raise BioError("The selected charge differs from the PubChem formal charge.")
    if type(seed) is not int or not 1 <= seed < 2**31:
        raise BioError("Specify a positive signed 32-bit integer seed.")
    if not ligand.smiles or not ligand.assets:
        raise BioError("A PubChem record with isomeric SMILES is required.")
    asset = ligand.assets[0]
    if ligand.search_choice is not None:
        verify_choice(ligand)
    elif (
        len(ligand.assets) != 1
        or _host(asset.url) != "pubchem.ncbi.nlm.nih.gov"
        or asset.source != "PubChem PUG REST"
        or hashlib.sha256(asset.data).hexdigest() != asset.sha256
        or ligand._parse(asset, confirm_cid) != ligand
    ):
        raise BioError("Changed PubChem record or identity.")
    chemistry()
    return PubChemPreparation(
        confirm_cid,
        ligand.formula,
        ligand.smiles,
        charge,
        asset.url,
        asset.citation,
        asset.fetched_at,
        asset.sha256,
        version("rdkit"),
        seed,
        search_choice=ligand.search_choice,
    )


def embed_graph(graph: Any, seed: int) -> Any:
    """Embed a single checked graph with explicit hydrogen sites."""
    full = chemistry().AddHs(graph)
    embed = import_module("rdkit.Chem.rdDistGeom")
    settings = embed.ETKDGv3()
    settings.randomSeed = seed
    settings.numThreads = 1
    settings.enforceChirality = True
    if embed.EmbedMolecule(full, settings) < 0 or full.GetNumConformers() != 1:
        raise BioError("ETKDGv3 failed. Inspect the graph or choose a different seed.")
    return full


def prepare(
    ligand: Ligand, confirm_cid: int, charge: int, seed: int
) -> tuple[Molecule, PubChemPreparation]:
    """Bind the submitted identity to the exact response bytes before embedding."""
    origin = verified_origin(ligand, confirm_cid, charge, seed)
    full = embed_graph(_graph(origin), seed)
    asset = ligand.assets[0]
    conformer = full.GetConformer()
    sites = [
        Atom(
            a.GetSymbol(),
            tuple(float(v) * angstrom for v in conformer.GetAtomPosition(a.GetIdx())),
        )
        for a in full.GetAtoms()
    ]
    molecule = Molecule(sites, [Bond(i, j) for i, j in sorted(_edges(full))], asset.sha256)
    origin.check_geometry(molecule)
    return molecule, origin
