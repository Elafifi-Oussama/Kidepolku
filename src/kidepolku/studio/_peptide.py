"""One-use choices for the native peptide tool in the local engine library."""

from __future__ import annotations

import json
import secrets
import shutil
from pathlib import Path
from typing import Any

from .._gmx_peptide import MinimizedPeptide, PeptidePlan
from ..gromacs import GROMACS
from ..units import K, nm

Data = dict[str, Any]


def _plan(root: Path, data: Data) -> PeptidePlan:
    if set(data) != {
        "source",
        "pdb",
        "padding_nm",
        "temperature_K",
        "nacl_pairs",
        "steps",
        "seed",
    }:
        raise ValueError(
            "Provide only the peptide, padding, temperature, salt pairs, steps and seed."
        )
    if any(
        type(data[k]) not in (int, float) or not 0 < data[k] <= 1000
        for k in ("padding_nm", "temperature_K")
    ):
        raise ValueError("Provide numeric padding in nm and temperature in K.")
    source = data["source"]
    if source in ("GAG", "GKG") and data["pdb"] is None:
        pdb = (Path(__file__).parents[1] / "data" / f"{source}.pdb").read_bytes()
    elif source == "upload" and isinstance(data["pdb"], str) and data["pdb"].isascii():
        pdb = data["pdb"].encode("ascii")
    else:
        raise ValueError("Choose a built-in peptide or supply an ASCII PDB.")
    return GROMACS(
        directory=root / "gromacs-peptide" / secrets.token_hex(8)
    ).peptide_in_water(
        pdb,
        padding=data["padding_nm"] * nm,
        temperature=data["temperature_K"] * K,
        steps=data["steps"],
        seed=data["seed"],
        nacl_pairs=data["nacl_pairs"],
    )


class PeptideReviews:
    """Access under the session calculation lock. No browser paths or engine arguments."""

    def __init__(self) -> None:
        self.pending: dict[str, PeptidePlan | MinimizedPeptide] = {}

    def _issue(self, item: PeptidePlan | MinimizedPeptide) -> str:
        key = secrets.token_urlsafe(24)
        if len(self.pending) >= 12:
            self.pending.pop(next(iter(self.pending)))
        self.pending[key] = item
        return key

    def dispatch(self, root: Path, action: str, data: Data) -> Data:
        if action == "peptide-review":
            plan = _plan(root, data)
            return dict(
                **plan.inputs, ticket=self._issue(plan), detected=bool(shutil.which("gmx"))
            )
        if (
            set(data) != {"ticket", "confirmed"}
            or data["confirmed"] is not True
            or not isinstance(data["ticket"], str)
        ):
            raise ValueError("Confirm the reviewed settings without changes.")
        item = self.pending.get(data["ticket"])
        if action == "peptide-minimize" and isinstance(item, PeptidePlan):
            self.pending.pop(data["ticket"])
            try:
                minimum = item.minimize(reviewed=True)
            except (RuntimeError, ValueError) as exc:
                raise ValueError(
                    f"{exc} Run folder: gromacs-peptide/{Path(str(item.engine.directory)).name}."
                ) from exc
            return dict(
                report=minimum.report,
                ticket=self._issue(minimum),
                folder=minimum.directory.relative_to(root.resolve()).as_posix(),
            )
        if action == "peptide-nvt" and isinstance(item, MinimizedPeptide):
            self.pending.pop(data["ticket"])
            run = item.start_nvt(reviewed=True)
            return dict(
                report=run.report,
                csv=(run.directory / "startup.csv").read_text(),
                folder=run.directory.relative_to(root.resolve()).as_posix(),
                recorded=False,
            )
        raise ValueError("Review again. The ticket is stale, used or for another stage.")


def recorded_startup() -> Data:
    """Only derived observables and hashes from the synthetic GAG example."""
    data: Data = json.loads(Path(__file__).with_name("peptide-startup.json").read_bytes())
    return dict(**data, recorded=True)
