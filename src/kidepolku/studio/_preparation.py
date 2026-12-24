"""Review and model one isolated protein through the same local Python API."""

from __future__ import annotations

import base64
import json
from hashlib import sha256

from ..bio import PDBStructure, ProteinComplex
from ..bio.complex import brd4_source
from ..preparation import ProteinPreparation
from ._protein_water import WaterReviews
from ._science import Data


def protein_preparation(body: Data, water: WaterReviews | None = None) -> Data:
    """Check selected bytes and bind consent to the displayed review and settings."""
    fields = {"source", "action"}
    if body.get("source") == "3MXF":
        raw = brd4_source()
    elif body.get("source") == "pdb" and isinstance(body.get("file"), str):
        fields.add("file")
        raw = base64.b64decode(body["file"], validate=True)
    else:
        raise ValueError("Select the example or provide local PDB bytes.")
    action = body.get("action")
    if action == "options" and set(body) == fields:
        return dict(labels=ProteinComplex.options(raw)[1])
    fields.update(("altloc", "pH", "seed"))
    if action == "build":
        fields.update(("reviewed", "rebuild_missing", "review_id"))
    if action not in ("review", "build") or set(body) != fields:
        raise ValueError("Supply the required preparation settings.")
    pH, seed = body["pH"], body["seed"]
    if (
        type(pH) not in (float, int)
        or not 6 <= pH <= 8
        or type(seed) is not int
        or not 1 <= seed <= 2147483647
    ):
        raise ValueError("Choose pH 6–8 and a positive 32-bit seed.")
    plan = ProteinPreparation.from_bytes(raw, altloc=body["altloc"])
    review = dict(review=plan.review, pH=float(pH), seed=seed)
    review["review_id"] = sha256(json.dumps(review, sort_keys=True).encode()).hexdigest()
    if action == "review":
        return review
    if body["review_id"] != review["review_id"]:
        raise ValueError("The selection or settings changed. Review them again.")
    result = plan.prepare(
        pH=pH, seed=seed, reviewed=body["reviewed"], rebuild_missing=body["rebuild_missing"]
    )
    groups: Data = {}
    original = result.provenance["retained_serials"]
    for site in PDBStructure.from_bytes(result.pdb).sites:
        key = site.residue + ":" + site.residue_name
        groups.setdefault(key, []).append(
            dict(
                name=site.atom_name,
                serial=int(site._record[6:11]),
                element=site._record[76:78].decode().strip(),
                deposited=(key + ":" + site.atom_name) in original,
                xyz=[q.value for q in site.position],
            )
        )
    return dict(
        pdb=result.pdb.decode("ascii"),
        provenance=result.provenance,
        groups=groups,
        bonds=result.bonds,
        **({"model": water.remember(result)} if water is not None else {}),
    )
