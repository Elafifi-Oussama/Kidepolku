"""Bind local Studio confirmation to one receptor, ligand and set of search inputs."""

from __future__ import annotations

import json
import secrets
from hashlib import sha256
from pathlib import Path

from ..bio import ProteinComplex
from ..docking import Docking, DockingResult
from ..ligand_preparation import PreparedLigand
from ..units import e
from ._pocket import _site, pocket_report
from ._science import Data


def remember(result: Data, cache: dict[str, PreparedLigand]) -> Data:
    if "sdf" in result:
        prov = result["provenance"]
        info = prov["model"]
        token = secrets.token_hex(16)
        if len(cache) >= 8:
            del cache[next(iter(cache))]
        cache[token] = PreparedLigand(
            result["sdf"].encode("ascii"), info["charge_e"] * e, info["formula"], prov
        )
        result["docking_key"] = token
    return result


def display(run: DockingResult) -> Data:
    frames = []
    for p in run.poses:
        frame = pocket_report(p.structure)
        frame["provenance"].update(
            source="Predicted Vina pose. Heavy sites only.",
            rank=p.rank,
            score_kcal_per_mol=p.score_kcal_per_mol,
            search=run.provenance["search"],
            receptor_sha256=run.provenance["sha256"]["receptor.pdbqt"],
            ligand_sha256=run.provenance["sha256"]["ligand.pdbqt"],
        )
        frames.append(frame)
    ref = ProteinComplex.example()
    return dict(
        frames=frames,
        record=run.provenance,
        folder=run.directory.name,
        reference=dict(atoms=[_site(a) for a in ref.ligand], links=ref.ligand_links)
        if run.provenance["review"]["control"]
        else None,
        pdbqt=(run.directory / "poses.pdbqt").read_text(),
    )


def docking(data: Data, root: Path, cache: dict[str, PreparedLigand]) -> Data:
    action = data.get("action")
    fields = {"action", "ligand", "seed", "exhaustiveness"}
    if action == "run":
        fields.update(("reviewed", "review_id"))
    if set(data) != fields or action not in ("review", "run"):
        raise ValueError("Supply the required docking settings only.")
    key = data["ligand"]
    if not isinstance(key, str) or (key != "jq1" and key not in cache):
        raise ValueError("Prepare this ligand again in the current Studio session.")
    seed, effort = data["seed"], data["exhaustiveness"]
    if (
        type(seed) is not int
        or not 1 <= seed < 2**31
        or type(effort) is not int
        or effort not in (1, 4, 8, 16)
    ):
        raise ValueError("Choose a positive 32-bit seed and a listed exhaustiveness.")
    plan = Docking.example(ligand=None if key == "jq1" else cache[key])
    review = dict(plan=plan.review, seed=seed, exhaustiveness=effort)
    digest = sha256(json.dumps(review, sort_keys=True).encode()).hexdigest()
    if action == "review":
        return dict(review_id=digest, **review)
    if data["review_id"] != digest or data["reviewed"] is not True:
        raise ValueError("Recheck this exact docking plan before running.")
    return display(
        plan.run(
            seed=seed,
            exhaustiveness=effort,
            reviewed=True,
            directory=root / ("docking-" + secrets.token_hex(8)),
        )
    )
