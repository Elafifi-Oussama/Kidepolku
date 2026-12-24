"""Bind local Studio confirmation to one receptor, ligand and set of search inputs."""

from __future__ import annotations

import json
import secrets
from hashlib import sha256
from pathlib import Path

from ..bio import ProteinComplex
from ..complex_md import ComplexRun
from ..docking import Docking, DockingResult
from ..ligand_preparation import PreparedLigand
from ..units import e
from ._pocket import _site, pocket_report
from ._science import Data
from ._stability import keep_complex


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


def docking(
    data: Data,
    root: Path,
    cache: dict[str, PreparedLigand],
    completed: dict[str, DockingResult] | None = None,
) -> Data:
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
    run = plan.run(
        seed=seed,
        exhaustiveness=effort,
        reviewed=True,
        directory=root / ("docking-" + secrets.token_hex(8)),
    )
    result = display(run)
    if completed is not None:
        token = secrets.token_hex(16)
        if len(completed) >= 4:
            del completed[next(iter(completed))]
        completed[token] = run
        result["key"] = token
    return result


def complex_dynamics(
    data: Data,
    root: Path,
    completed: dict[str, DockingResult],
    runs: dict[str, ComplexRun] | None = None,
) -> Data:
    """Allow only an explicitly reviewed pose from this session, never a client path."""
    action = data.get("action")
    fields = {"action", "key", "pose"}
    if "seed" in data:
        fields.add("seed")
    if action == "run":
        fields.update(("reviewed", "review_id"))
    if set(data) != fields or action not in ("review", "run"):
        raise ValueError("Supply the required complex settings only.")
    key = data["key"]
    if not isinstance(key, str) or key not in completed:
        raise ValueError("Dock this ligand in the current Studio session first.")
    plan = completed[key].dynamics(pose=data["pose"])
    seed = data.get("seed", 42)
    if type(seed) is not int or not 1 <= seed < 2147483646:
        raise ValueError("Choose a positive startup seed below 2147483646.")
    settings = dict(steps=200, every=10, seed=seed)
    review = dict(plan=plan.review, **settings)
    digest = sha256(json.dumps(review, sort_keys=True).encode()).hexdigest()
    if action == "review":
        return dict(review_id=digest, **review)
    if data["reviewed"] is not True or data["review_id"] != digest:
        raise ValueError("Recheck this exact pose and simulation before running.")
    run = plan.run(
        reviewed=True, directory=root / ("complex-" + secrets.token_hex(8)), **settings
    )
    return dict(
        complex_key=keep_complex(runs, run) if runs is not None else None,
        record=run.provenance,
        folder=run.directory.name,
        motion=json.loads((run.directory / "motion.json").read_bytes()),
    )
