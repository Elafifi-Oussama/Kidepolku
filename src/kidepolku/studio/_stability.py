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
from ..interaction_replicas import compare_interactions
from ..ligand_stability import compare_ligand_stability
from ..pocket_dynamics import compare_pocket_dynamics
from ..units import bar
from ._science import Data


def keep_complex(runs: dict[str, ComplexRun], run: ComplexRun) -> str:
    """Issue a session-local handle. Clients never supply native file paths."""
    if len(runs) >= 8:
        del runs[next(iter(runs))]
    token = secrets.token_hex(16)
    runs[token] = run
    return token


def _compare(keys: object, runs: dict[str, ComplexRun], action: str) -> Data:
    minimum = 2 if action == "compare-interactions" else 1
    if (
        not isinstance(keys, list)
        or not minimum <= len(keys) <= 8
        or any(not isinstance(key, str) or key not in runs for key in keys)
        or len(set(keys)) != len(keys)
    ):
        raise ValueError(f"Select {minimum}–8 different complex runs from this session.")
    selected = [runs[key] for key in keys]
    if any("extension" in r.provenance for r in selected):
        raise ValueError(
            "Select startups or their first conditioning runs. NPT extensions are parts of one trajectory."
        )
    if len(selected) == 1:
        report = (
            selected[0].pocket_dynamics()
            if action == "pocket-dynamics"
            else selected[0].ligand_stability()
        )
        return dict(runs=[report], comparisons=[])
    compare = {
        "compare-interactions": compare_interactions,
        "ligand-stability": compare_ligand_stability,
        "pocket-dynamics": compare_pocket_dynamics,
    }[action]
    stages = [r.provenance.get("equilibration") for r in selected]
    if not any(stages):
        return compare(*selected)
    if not all(stages):
        raise ValueError("Select only startups or only NVT + NPT runs.")
    parents = {
        sha256((r.directory / "complex.json").read_bytes()).hexdigest(): r
        for r in runs.values()
        if "equilibration" not in r.provenance and (r.directory / "complex.json").is_file()
    }
    ids = [stage["parent_sha256"] for stage in stages if stage]
    if any(key not in parents for key in ids):
        raise ValueError(
            "Parent startup missing or changed. Open the original runs in Python."
        )
    return compare(*selected, startups=[parents[k] for k in ids])


def stability(data: Data, root: Path, runs: dict[str, ComplexRun]) -> Data:
    """Inspect one run or approve a continuation bound to the reviewed parent."""
    examples = {
        "replica-example": "interaction-replicas.json.gz",
        "ligand-example": "ligand-stability.json.gz",
        "pocket-example": "pocket-dynamics.json.gz",
    }
    action = data.get("action")
    if isinstance(action, str) and action in examples and set(data) == {"action"}:
        name = examples[action]
        with gzip.open(Path(__file__).with_name(name)) as stream:
            comparison: Data = json.load(stream)
            return comparison
    if action in ("compare-interactions", "ligand-stability", "pocket-dynamics") and set(
        data
    ) == {
        "action",
        "keys",
    }:
        return _compare(data["keys"], runs, action)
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
                    key=k,
                    folder=run.directory.name,
                    pose=run.provenance["review"]["pose"],
                    seed=run.provenance.get("ion_seed"),
                    kind="extension"
                    if "extension" in run.provenance
                    else "conditioning"
                    if "equilibration" in run.provenance
                    else "startup",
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
        if "seed" in data:
            fields.add("seed")
        seed = data.get("seed", 84)
        if type(seed) is not int or not 1 <= seed < 2147483647:
            raise ValueError("Choose a positive conditioning seed below 2147483647.")
        if {seed, seed + 1}.intersection(
            run.provenance.get(name)
            for name in ("ion_seed", "thermostat_seed", "velocity_seed")
        ):
            raise ValueError("Choose fresh conditioning streams outside the startup seeds.")
        settings = dict(seed=seed, nvt_steps=500, npt_steps=2500, every=25)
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
