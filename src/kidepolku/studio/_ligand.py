"""Local ligand review, inline 2D depictions and 3D views of the exported SDF."""

from __future__ import annotations

import base64
import json
from hashlib import sha256
from importlib import import_module

from ..bio import Ligand
from ..bio._graph import chemistry
from ..ligand_preparation import LigandPreparation
from ._science import Data


def _drawing(smiles: str) -> str:
    draw = import_module("rdkit.Chem.Draw.rdMolDraw2D")
    canvas = draw.MolDraw2DSVG(340, 172)
    canvas.drawOptions().bondLineWidth = 2.8
    draw.PrepareAndDrawMolecule(canvas, chemistry().MolFromSmiles(smiles))
    canvas.FinishDrawing()
    return "data:image/svg+xml;base64," + base64.b64encode(
        canvas.GetDrawingText().encode()
    ).decode("ascii")


def review_id(plan: LigandPreparation) -> str:
    """Bind the parent structure, candidate forms and seed together."""
    return sha256(json.dumps(plan.review, sort_keys=True).encode()).hexdigest()


def ligand_preparation(data: Data, ligand: Ligand | None) -> Data:
    """Bind the settings to the review before building the requested form."""
    action = data.get("action")
    fields = {"seed", "action"} | ({"smiles"} if ligand is None else {"key", "cid"})
    if action == "build":
        fields.update(("form", "reviewed", "review_id"))
    if action not in ("review", "build") or set(data) != fields:
        raise ValueError("Provide exactly one ligand source and the required settings.")
    plan = (
        LigandPreparation.from_smiles(data["smiles"], seed=data["seed"])
        if ligand is None
        else LigandPreparation.from_pubchem(
            ligand, confirm_cid=data["cid"], seed=data["seed"]
        )
    )
    review = plan.review
    digest = review_id(plan)
    if action == "review":
        return dict(
            review_id=digest,
            review=review,
            images={name: _drawing(info["smiles"]) for name, info in plan.forms.items()},
        )
    if data["review_id"] != digest:
        raise ValueError("Ligand or settings changed. Review the forms again.")
    result = plan.prepare(form=data["form"], reviewed=data["reviewed"])
    sdf = result.sdf.decode("ascii")
    mol = chemistry().MolFromMolBlock(sdf, removeHs=False)
    return dict(
        sdf=sdf,
        provenance=result.provenance,
        geometry=dict(
            symbols=[a.GetSymbol() for a in mol.GetAtoms()],
            points=[[v / 10 for v in xyz] for xyz in mol.GetConformer().GetPositions()],
            bonds=[
                [b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1] for b in mol.GetBonds()
            ],
        ),
    )
