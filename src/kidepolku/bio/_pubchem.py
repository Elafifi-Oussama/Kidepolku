"""Turn one explicitly confirmed PubChem graph into a seeded geometry."""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, replace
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
        check_graph_geometry(_graph(self), molecule, "PubChem")


def check_graph_geometry(graph: Any, molecule: Molecule, label: str) -> None:
    """Check positions against the actual selected graph, including formal charges."""
    chem = chemistry()
    full = chem.AddHs(graph)
    if tuple(a.GetSymbol() for a in full.GetAtoms()) != tuple(
        a.symbol for a in molecule.atoms
    ):
        raise BioError(f"{label} element order changed.")
    conformer = chem.Conformer(len(molecule.atoms))
    for i, site in enumerate(molecule.atoms):
        conformer.SetAtomPosition(i, tuple(q.to(angstrom).value for q in site.position))
    full.AddConformer(conformer, assignId=True)
    inferred = chem.Mol(full)
    import_module("rdkit.Chem.rdDetermineBonds").DetermineConnectivity(
        inferred, useVdw=True, covFactor=1.3
    )
    if _edges(inferred) != _edges(full):
        raise BioError(f"Distances disagree with the confirmed {label} connectivity.")
    chem.RemoveStereochemistry(full)
    chem.AssignStereochemistryFrom3D(full, replaceExistingTags=True)
    if chem.MolToSmiles(chem.RemoveHs(full)) != chem.MolToSmiles(graph):
        raise BioError(f"3D stereochemistry disagrees with the confirmed {label} record.")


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


def mmff94(full: Any, *, minimize: bool) -> dict[str, Any]:
    """RDKit MMFF94 returns kcal/mol. Never substitute a different force field."""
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
    if minimize:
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
        minimized=minimize,
        initial_kj_mol=initial,
        final_kj_mol=final,
    )


def prepare(
    ligand: Ligand,
    confirm_cid: int,
    charge: int,
    seed: int,
    *,
    pre_optimize: str | None = None,
) -> tuple[Molecule, PubChemPreparation]:
    """Bind the submitted identity to the exact response bytes before embedding."""
    origin = verified_origin(ligand, confirm_cid, charge, seed)
    if pre_optimize not in (None, "MMFF94"):
        raise ValueError("Choose MMFF94 or omit pre_optimize.")
    full = embed_graph(_graph(origin), seed)
    if pre_optimize:
        if charge != 0 or not 2 <= full.GetNumAtoms() <= 64:
            raise ValueError(
                "Direct MMFF94 pre-optimization needs a neutral molecule of 2–64 atoms."
            )
        mmff94(full, minimize=True)
        origin = replace(
            origin, embedding=origin.embedding + ", MMFF94 pre-optimization in vacuum"
        )
    molecule = from_conformer(full, ligand.assets[0].sha256)
    origin.check_geometry(molecule)
    return molecule, origin


def from_conformer(full: Any, digest: str) -> Molecule:
    """Read explicit sites and full-precision RDKit coordinates in angstrom."""
    conformer = full.GetConformer()
    sites = [
        Atom(
            a.GetSymbol(),
            tuple(float(v) * angstrom for v in conformer.GetAtomPosition(a.GetIdx())),
        )
        for a in full.GetAtoms()
    ]
    return Molecule(sites, [Bond(i, j) for i, j in sorted(_edges(full))], digest)
