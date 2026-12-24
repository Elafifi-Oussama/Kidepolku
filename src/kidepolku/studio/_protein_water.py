"""One-use Studio reviews for prepared, isolated protein chains."""

from __future__ import annotations

import gzip
import hashlib
import json
import secrets
from pathlib import Path

from ..openmm_backend import OpenMM, ProteinRun
from ..preparation import PreparedProtein
from ..protein_water import ProteinWaterPlan
from ..units import K, bar, fs, kJ_per_mol, mol_per_liter, nm
from ._science import Data, _number


class WaterReviews:
    """Own only session-local models. A request never supplies paths or serialized systems."""

    def __init__(self) -> None:
        self.runs: dict[str, ProteinRun] = {}
        self.extensions: dict[str, tuple[str, int]] = {}
        self.models: dict[str, PreparedProtein] = {}
        self.plans: dict[str, ProteinWaterPlan] = {}

    def remember(self, model: PreparedProtein) -> str:
        """Register the reviewed output of the preparation action."""
        key = secrets.token_hex(16)
        if len(self.models) >= 4:
            self.models.pop(next(iter(self.models)))
        self.models[key] = model
        return key

    def _result(self, result: ProteinRun, key: str | None = None) -> Data:
        raw = (result.directory / "provenance.json").read_bytes()
        if hashlib.sha256(raw).hexdigest() != result._record_sha256:
            raise ValueError("The stored run changed. Review the original.")
        info = json.loads(raw)
        if key is None:
            if len(self.runs) >= 8:
                self.runs.pop(next(iter(self.runs)))
            key = secrets.token_hex(16)
            self.runs[key] = result
        return dict(
            key=key,
            review=info["preparation"],
            measurements=result.measurements,
            record=info,
            folder=result.directory.name,
        )

    def _continue(self, data: Data, root: Path) -> Data:
        if data == {"action": "recent"}:
            return dict(
                runs=[
                    dict(key=k, folder=run.directory.name, step=run.thermo[-1].step)
                    for k, run in reversed(self.runs.items())
                ]
            )
        if data.get("action") in ("inspect", "review-extension"):
            key = data.get("key")
            if not isinstance(key, str) or key not in self.runs:
                raise ValueError("Choose a completed protein run in this Studio session.")
            run = self.runs[key]
            if data == {"action": "inspect", "key": key}:
                return self._result(run, key)
            if (
                set(data) != {"action", "key", "steps"}
                or data["action"] != "review-extension"
            ):
                raise ValueError("Provide only a saved run and extra NPT steps.")
            plan = run.review_extension(steps=data["steps"])
            if len(self.extensions) >= 4:
                self.extensions.pop(next(iter(self.extensions)))
            ticket = secrets.token_hex(16)
            self.extensions[ticket] = (key, data["steps"])
            return dict(review_id=ticket, plan=plan)
        approval = data.get("review_id")
        if (
            set(data) != {"action", "review_id", "reviewed"}
            or data["reviewed"] is not True
            or not isinstance(approval, str)
            or approval not in self.extensions
        ):
            raise ValueError("Review and confirm this exact NPT extension first.")
        parent, steps = self.extensions.pop(approval)
        if parent not in self.runs:
            raise ValueError("The selected protein run expired. Reopen it in Python.")
        return self._result(
            self.runs[parent].extend_npt(
                steps=steps,
                reviewed=True,
                directory=root / ("protein-water-" + secrets.token_hex(8)),
            )
        )

    def dispatch(self, data: Data, root: Path) -> Data:
        """Only a confirmed, single-use plan can start OpenMM."""
        if data == {"action": "example"}:
            with gzip.open(Path(__file__).with_name("protein-water.json.gz")) as stream:
                demo: Data = json.load(stream)
                return demo
        if data.get("action") == "protein-stability":
            key = data.get("key")
            if (
                set(data) != {"action", "key"}
                or not isinstance(key, str)
                or key not in self.runs
            ):
                raise ValueError("Choose one saved protein run from this Studio session.")
            return self.runs[key].protein_stability()
        if data.get("action") in ("recent", "inspect", "review-extension", "extend"):
            return self._continue(data, root)
        if data.get("action") == "review":
            if set(data) != {
                "action",
                "model",
                "seed",
                "nvt_steps",
                "npt_steps",
                "temperature",
                "pressure",
                "timestep",
                "padding",
                "salt",
                "spring",
            }:
                raise ValueError("Provide only the specified protein water settings.")
            key = data["model"]
            if not isinstance(key, str) or key not in self.models:
                raise ValueError("Prepare this chain again in this Studio session.")
            spring = data["spring"]
            plan = self.models[key].in_water(
                seed=data["seed"],
                nvt_steps=data["nvt_steps"],
                npt_steps=data["npt_steps"],
                temperature=_number(data["temperature"], 275, 325, "Temperature in K") * K,
                pressure=_number(data["pressure"], 0.1, 10, "Pressure in bar") * bar,
                timestep=_number(data["timestep"], 1, 2, "Timestep in fs") * fs,
                padding=_number(data["padding"], 1, 1.5, "Padding in nm") * nm,
                salt=_number(data["salt"], 0, 0.5, "Added salt in mol/L") * mol_per_liter,
                ca_restraint=None
                if spring is None
                else _number(spring, 0, 1000, "Spring strength") * kJ_per_mol / nm**2,
            )
            if len(self.plans) >= 2:
                self.plans.pop(next(iter(self.plans)))
            issued = secrets.token_hex(16)
            self.plans[issued] = plan
            return dict(review_id=issued, review=plan.review)
        ticket = data.get("review_id")
        if (
            set(data) != {"action", "review_id", "reviewed"}
            or data["action"] != "run"
            or data["reviewed"] is not True
            or not isinstance(ticket, str)
            or ticket not in self.plans
        ):
            raise ValueError("Review and confirm this exact water box before running.")
        plan = self.plans.pop(ticket)
        result = plan.run(
            backend=OpenMM(directory=root / ("protein-water-" + secrets.token_hex(8))),
            reviewed=True,
        )
        return self._result(result)
