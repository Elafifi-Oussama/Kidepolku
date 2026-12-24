"""Review one ligand graph, explicitly select a form and save a checked 3D SDF."""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, field
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from itertools import combinations
from pathlib import Path
from typing import Any

from ._engine import fresh
from .bio import Ligand
from .bio._graph import chemistry
from .bio._pubchem import _edges, _graph, checked_graph, embed_graph, verified_origin
from .units import Quantity, e

Data = dict[str, Any]
# Only these two local edits are offered. The patterns do not rank protonation states.
_RULES = (
    (
        "[O;D1]-[C;X3;+0](=[O;X1;+0])-[#6]",
        {"carboxylic acid": (0, 1), "carboxylate": (-1, 0)},
    ),
    ("[N;D1]-[C;X4;+0]", {"amine": (0, 2), "ammonium": (1, 3)}),
)


def _forms(graph: Any) -> tuple[dict[str, Any], int | None, str | None]:
    chem = chemistry()
    sites = []
    for pattern, states in _RULES:
        for index, *_ in graph.GetSubstructMatches(chem.MolFromSmarts(pattern)):
            atom = graph.GetAtomWithIdx(index)
            if (atom.GetFormalCharge(), atom.GetTotalNumHs()) in states.values():
                sites.append((index, pattern, states))
    if len(sites) != 1 or any(
        a.GetFormalCharge() and a.GetIdx() != sites[0][0] for a in graph.GetAtoms()
    ):
        return {"as supplied": graph}, None, None
    index, pattern, states = sites[0]
    options: dict[str, Any] = {}
    for label, (charge, hydrogens) in states.items():
        mol = chem.Mol(graph)
        atom = mol.GetAtomWithIdx(index)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(hydrogens)
        atom.SetFormalCharge(charge)
        chem.SanitizeMol(mol)
        options[label] = mol
    return options, index + 1, pattern


def _describe(mol: Any) -> Data:
    chem = chemistry()
    return dict(
        smiles=chem.MolToSmiles(mol),
        formula=import_module("rdkit.Chem.rdMolDescriptors").CalcMolFormula(mol),
        charge_e=chem.GetFormalCharge(mol),
        hydrogens=sum(a.GetTotalNumHs() for a in mol.GetAtoms()),
    )


def _inspect(
    smiles: str, seed: int, ligand: Ligand | None, cid: int | None
) -> tuple[Data, Data]:
    if type(seed) is not int or not 1 <= seed < 2**31:
        raise ValueError("Use a positive signed 32-bit integer seed.")
    if not isinstance(smiles, str) or not re.fullmatch(
        r"[a-zA-Z0-9@+\-=\[\]()#%/\\.]{1,256}", smiles
    ):
        raise ValueError("Supply one SMILES of 1–256 characters without a title or maps.")
    if ligand is not None and cid is not None:
        origin = verified_origin(ligand, cid, int(ligand.charge.to(e).value), seed)
        if smiles != origin.smiles:
            raise ValueError("The reviewed PubChem SMILES changed.")
        graph = _graph(origin)
        source = dict(
            cid=cid,
            record_sha256=origin.record_sha256,
            url=origin.url,
            citation=origin.citation,
            fetched_at=origin.fetched_at,
            index_sha256=origin.search_choice.index_sha256
            if origin.search_choice
            else None,
        )
    elif ligand is None and cid is None:
        graph = checked_graph(smiles)
        source = dict(cid=None)
    else:
        raise ValueError("Confirm the PubChem CID.")
    if not any(a.GetAtomicNum() == 6 for a in graph.GetAtoms()) or any(
        a.GetAtomicNum() == 1 for a in graph.GetAtoms()
    ):
        raise ValueError("Use a carbon-containing graph without separate hydrogen atoms.")
    if abs(chemistry().GetFormalCharge(graph)) > 1:
        raise ValueError("Use a net formal charge of −1, 0 or +1 e.")
    forms, site, rule = _forms(graph)
    supplied = _describe(graph)
    choices = {}
    for name, mol in forms.items():
        info = _describe(mol)
        if graph.GetNumAtoms() + info["hydrogens"] > 64:
            raise ValueError("Each offered form must have at most 64 atoms including H.")
        choices[name] = dict(
            **info,
            supplied=info == supplied,
            delta_h=info["hydrogens"] - supplied["hydrogens"],
        )
    if sum(info["supplied"] for info in choices.values()) != 1:
        raise ValueError("The supplied graph was not retained uniquely.")
    review = dict(
        source=source,
        input_smiles=smiles,
        input_sha256=sha256(smiles.encode()).hexdigest(),
        rdkit=version("rdkit"),
        seed=seed,
        heavy_atoms=graph.GetNumAtoms(),
        site=site,
        rule=rule,
        forms=choices,
        limits="Local choices only. No pKa, pH ranking, tautomer search, partial charges or bound pose.",
    )
    return review, forms


def _verified_sdf(full: Any, graph: Any) -> bytes:
    """Reinfer stereo and distance-based connectivity from the actual exported coordinates."""
    chem = chemistry()
    block: str = chem.MolToMolBlock(full)
    mol = chem.MolFromMolBlock(block, removeHs=False, strictParsing=True)
    if mol is None or not mol.GetConformer().Is3D():
        raise ValueError("Failed to read the exported 3D model.")
    expected = chem.AddHs(graph)

    def signature(m: Any) -> tuple[Any, ...]:
        return (
            [(a.GetSymbol(), a.GetFormalCharge()) for a in m.GetAtoms()],
            sorted(
                (
                    min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    b.GetBondTypeAsDouble(),
                )
                for b in m.GetBonds()
            ),
        )

    if signature(mol) != signature(expected):
        raise ValueError("Atom order, formal charges or bonds changed during export.")
    positions = mol.GetConformer().GetPositions()
    if any(not math.isfinite(x) for xyz in positions for x in xyz) or any(
        math.dist(a, b) < 0.5 for a, b in combinations(positions, 2)
    ):
        raise ValueError("Nonfinite coordinates or overlapping sites in ligand.")
    inferred = chem.Mol(mol)
    import_module("rdkit.Chem.rdDetermineBonds").DetermineConnectivity(
        inferred, useVdw=True, covFactor=1.3
    )
    if _edges(inferred) != _edges(mol):
        raise ValueError("3D distances disagree with the chosen connectivity.")
    chem.RemoveStereochemistry(mol)
    chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    if chem.MolToSmiles(chem.RemoveHs(mol)) != chem.MolToSmiles(graph):
        raise ValueError("3D stereochemistry disagrees with the selected form.")
    return (block + "$$$$\n").encode("ascii")


@dataclass(frozen=True)
class PreparedLigand:
    """One explicit-H 3D record in angstrom and its preparation record."""

    sdf: bytes = field(repr=False)
    charge: Quantity
    formula: str
    provenance: Data = field(repr=False)

    def save(self, directory: str | Path) -> Path:
        """Save the unmodified model and review in a new or empty directory."""
        path = fresh(directory, "ligand")
        (path / "ligand.sdf").write_bytes(self.sdf)
        (path / "preparation.json").write_text(
            json.dumps(self.provenance, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        return path


@dataclass(frozen=True)
class LigandPreparation:
    """Review explicit forms before generating a single isolated conformer."""

    _smiles: str
    _seed: int
    _ligand: Ligand | None = field(repr=False)
    _cid: int | None
    _snapshot: str = field(repr=False)

    @classmethod
    def from_smiles(cls, smiles: str, *, seed: int = 42) -> LigandPreparation:
        """Review one local isomeric SMILES without a database request."""
        review, _ = _inspect(smiles, seed, None, None)
        return cls(smiles, seed, None, None, json.dumps(review, sort_keys=True))

    @classmethod
    def from_pubchem(
        cls, ligand: Ligand, *, confirm_cid: int, seed: int = 42
    ) -> LigandPreparation:
        """Check the selected PubChem bytes and CID before offering forms."""
        smiles = ligand.smiles or ""
        review, _ = _inspect(smiles, seed, ligand, confirm_cid)
        return cls(smiles, seed, ligand, confirm_cid, json.dumps(review, sort_keys=True))

    @property
    def review(self) -> Data:
        """Return a fresh copy of the input identity, options and limits."""
        result: Data = json.loads(self._snapshot)
        return result

    @property
    def forms(self) -> Data:
        """List choices with formula, formal charge in e and hydrogen counts."""
        forms: Data = self.review["forms"]
        return forms

    def _selected_graph(self, form: str) -> Any:
        review, graphs = _inspect(self._smiles, self._seed, self._ligand, self._cid)
        if review != self.review or not isinstance(form, str) or form not in graphs:
            raise ValueError("Choose one reviewed form for this exact input and seed.")
        return graphs[form]

    def prepare(self, *, form: str, reviewed: bool) -> PreparedLigand:
        """Embed the chosen state and require MMFF94s convergence and SDF readback."""
        review, graphs = _inspect(self._smiles, self._seed, self._ligand, self._cid)
        if reviewed is not True or review != self.review:
            raise ValueError("Review this exact input, options and seed before preparing.")
        if not isinstance(form, str) or form not in graphs:
            raise ValueError("Choose one reviewed form explicitly.")
        graph = graphs[form]
        full = embed_graph(graph, self._seed)
        ff = import_module("rdkit.Chem.rdForceFieldHelpers")
        if not ff.MMFFHasAllMoleculeParams(full):
            raise ValueError("MMFF94s parameters are missing. No fallback.")
        if ff.MMFFOptimizeMolecule(full, mmffVariant="MMFF94s", maxIters=500) != 0:
            raise ValueError("MMFF94s did not converge within 500 iterations.")
        sdf = _verified_sdf(full, graph)
        info = review["forms"][form]
        record = dict(
            review=review,
            form=form,
            reviewed=True,
            model=info,
            atoms=full.GetNumAtoms(),
            method="ETKDGv3, one thread, explicit H, MMFF94s",
            max_iterations=500,
            converged=True,
            coordinates="angstrom",
            output_sha256=sha256(sdf).hexdigest(),
            formal_charges_e=[a.GetFormalCharge() for a in full.GetAtoms()],
        )
        return PreparedLigand(sdf, info["charge_e"] * e, info["formula"], record)
