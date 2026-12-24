"""Restrict equilibration and stability queries to recent Studio simulations."""

from __future__ import annotations

import gzip
import json
import secrets
from hashlib import sha256
from pathlib import Path
from typing import Any

from .._complex_extension import plan as npt_plan
from ..complex_md import ComplexRun
from ..units import bar
from ._science import Data


def keep_complex(runs: dict[str, ComplexRun], run: ComplexRun) -> str:
    """Issue a session-local handle. Clients never supply native file paths."""
    if len(runs) >= 8:
        del runs[next(iter(runs))]
    token = secrets.token_hex(16)
    runs[token] = run
    return token


def stability(data: Data, root: Path, runs: dict[str, ComplexRun]) -> Data:
    """Inspect one run or approve a continuation bound to the reviewed parent."""
    if data == {"action": "water-example"} or data == {"action": "water-startup"}:
        name = (
            "water-example.json.gz"
            if data["action"] == "water-example"
            else "water-startup.json.gz"
        )
        with gzip.open(Path(__file__).with_name(name)) as stream:
            water: Data = json.load(stream)
            return water
    if data == {"action": "interaction-example"}:
        with gzip.open(Path(__file__).with_name("interaction-example.json.gz")) as stream:
            recorded: Data = json.load(stream)
            return recorded
    if data == {"action": "example"}:
        with gzip.open(Path(__file__).with_name("complex-example.json.gz")) as stream:
            example: Data = json.load(stream)
            return example
    if data == {"action": "list"}:
        return dict(
            runs=[
                dict(
                    key=k, folder=run.directory.name, pose=run.provenance["review"]["pose"]
                )
                for k, run in reversed(runs.items())
            ]
        )
    action, key = data.get("action"), data.get("key")
    if not isinstance(key, str) or key not in runs:
        raise ValueError("Select a recent complex run from this session.")
    run = runs[key]
    if action in ("interactions", "water-bridges"):
        if set(data) != {"action", "key"}:
            raise ValueError("Select one reviewed complex run without extra settings.")
        return run.interactions() if action == "interactions" else run.water_bridges()
    if action == "analyze" and set(data) == {"action", "key"}:
        return dict(
            report=run.stability(), record=run.provenance, folder=run.directory.name
        )
    extension = "equilibration" in run.provenance
    fields = {"action", "key"}
    settings: dict[str, Any]
    if extension:
        fields.update(("steps", "every", "seed"))
        settings = {k: data.get(k) for k in ("steps", "every", "seed")}
        plan = npt_plan(run, **settings)
        if plan["steps"] > 20_000:
            raise ValueError("Studio supports up to 20,000 steps per reviewed NPT block.")
    else:
        settings = dict(seed=84, nvt_steps=500, npt_steps=2500, every=25)
        plan = dict(
            **settings,
            pressure_bar=1,
            temperature_K=300,
            parent=run.directory.name,
            state_sha256=run.provenance["sha256"]["final.xml.gz"],
        )
    digest = sha256(json.dumps([key, plan], sort_keys=True).encode()).hexdigest()
    if action == "review" and set(data) == fields:
        return dict(plan=plan, review_id=digest)
    if (
        action != "run"
        or set(data) != fields | {"review_id", "reviewed"}
        or data["reviewed"] is not True
        or data["review_id"] != digest
    ):
        raise ValueError("Review and confirm this exact continuation plan.")
    if extension:
        result = run.extend_npt(
            **settings, reviewed=True, directory=root / ("npt-" + secrets.token_hex(8))
        )
    else:
        result = run.equilibrate(
            **settings,
            pressure=1 * bar,
            reviewed=True,
            directory=root / ("equilibration-" + secrets.token_hex(8)),
        )
    return dict(key=keep_complex(runs, result), folder=result.directory.name)
