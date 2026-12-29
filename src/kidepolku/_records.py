"""Fetch or accept one record and hand it to the preparation with its evidence."""

from __future__ import annotations

import math
import os
import re
from collections.abc import Mapping
from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any

from ._build import WATER_MODELS
from ._pack import side_for
from ._prepare import (
    COMPOUNDS,
    STRUCTURES,
    Medium,
    PreparationError,
    Prepared,
    prepare,
)
from .bio import BioError, Protein
from .bio._cache import Asset
from .bio.search import CompoundMatch, compound
from .study import FLUID

# A saturated solution of NaCl at 25 °C. More salt would not stay dissolved.
_SATURATED = 6.1  # mol/L
_CROWD = 100  # atoms in 1 nm3 of water
# Packing and analysis keep the box in memory several times. This needs about 4 GB.
_ATOMS = 1_000_000


@dataclass(frozen=True)
class Given:
    """The unchanged input of a preparation, its name and where it came from."""

    data: bytes = field(repr=False)
    filename: str
    name: str
    source: Mapping[str, Any]

    def prepare(self, choices: Mapping[str, Any], name: str | None = None) -> Prepared:
        """Prepare this record with these choices, under another name if needed."""
        return prepare(
            self.data,
            self.filename,
            name=name or self.name,
            source=self.source,
            choices=choices,
        )


def _evidence(asset: Asset, database: str, identifier: str, origin: str) -> dict[str, Any]:
    return dict(
        database=database,
        id=identifier,
        url=asset.url,
        fetched_at=asset.fetched_at,
        citation=asset.citation,
        origin=origin,
    )


def file_name(title: str) -> str:
    """Make the name of the files from a title."""
    from ._compound_read import short_name

    return short_name(title, 40)


def from_smiles(smiles: str, name: str) -> Given:
    """Take a structure that the researcher wrote."""
    smiles = smiles.strip()
    if not smiles or not smiles.isprintable() or " " in smiles:
        raise PreparationError("Write one SMILES without spaces, for example CCO.")
    title = " ".join(name.split())
    return Given(
        f"{smiles} {title}\n".encode(),
        "structure.smi",
        file_name(title),
        dict(database="SMILES", id=smiles[:200], origin="calculated"),
    )


def from_pubchem(hit: CompoundMatch, asset: Asset) -> Given:
    """Take the structure of a PubChem record. Its shape is calculated here."""
    if not hit.smiles:
        raise BioError(f"PubChem lists no structure for CID {hit.cid}.")
    title = " ".join((hit.title or hit.iupac_name or f"CID {hit.cid}").split())
    given = from_smiles(hit.smiles, title)
    name = given.name if given.name != "molecule" else f"CID-{hit.cid}"
    source = _evidence(asset, "PubChem", str(hit.cid), "calculated")
    return Given(given.data, f"{name}.smi", name, source)


def from_cid(cid: int, cache: Path | None, offline: bool) -> Given:
    """Read one PubChem record by its number."""
    return from_pubchem(*compound(cid, cache_dir=cache, offline=offline))


def from_rcsb(identifier: str, cache: Path | None, offline: bool) -> Given:
    """Read one experimental structure in PDB format."""
    asset = Protein.from_rcsb(identifier, cache_dir=cache, offline=offline).assets[-1]
    code = identifier.upper()
    return Given(
        asset.data, f"{code}.pdb", code, _evidence(asset, "RCSB PDB", code, "experimental")
    )


def from_alphafold(identifier: str, cache: Path | None, offline: bool) -> Given:
    """Read one predicted model. It is called predicted everywhere."""
    asset = Protein.from_alphafold(identifier, cache_dir=cache, offline=offline).assets[-1]
    code = identifier.upper()
    source = _evidence(asset, "AlphaFold DB", code, "predicted")
    return Given(asset.data, f"AF-{code}.pdb", f"AF-{code}", source)


def from_file(name: str, data: bytes) -> Given:
    """Take a file of the researcher. Its folder is not part of the record."""
    known = (*COMPOUNDS, *STRUCTURES)
    if Path(name).suffix.casefold() not in known:
        raise PreparationError(f"{name[:80]}: use a file that ends in {', '.join(known)}.")
    stem = Path(name).stem
    # A database number alone, such as 2244, is a poor name but a correct one.
    stem = re.sub(r"[^A-Za-z0-9_-]+", "-", stem).strip("-_")[:40] or "molecule"
    return Given(data, name, stem, {})


def describe(record: Mapping[str, Any]) -> str:
    """Write a preparation as text: molecules, changes, choices and problems."""
    source = record["source"]
    atoms = record["atoms"]
    # A record with an open question has no hydrogens yet, so nobody knows the total.
    now = (
        f"{atoms['total']} prepared"
        if "total" in atoms
        else f"{atoms.get('kept', 0)} kept, not prepared yet"
    )
    out = [
        f"{record['name']} · {record['kind']} · {record['title']}",
        f"  source     {source['database']} {source['id']}, {source['origin']} coordinates",
        f"  atoms      {atoms['deposited']} in the record, {now}",
    ]
    if record["extent_nm"]:
        out.append(f"  width      {record['extent_nm']:.2f} nm")
    if record["molecules"]:
        out += ["", "Molecules"]
    for item in record["molecules"]:
        charge = f"{item['charge']:+d}" if item["charge"] else "0"
        out.append(
            f"  {item['count']} × {item['name']}, {item['atoms']} atoms, {charge} e, "
            f"{item['mass']:.2f} g/mol"
        )
        out += [f"      {line}" for line in item["lines"]]
    if record["changes"]:
        out += ["", "Changes"]
    for change in record["changes"]:
        setting = f", change it with {change['setting']}" if change["setting"] else ""
        out.append(f"  {change['what']:9}  {change['subject']}  [{change['by']}{setting}]")
        out.append(f"             {change['reason']}")
    if record["options"]:
        out += ["", "Choices"]
    for option in record["options"]:
        out.append(f"  {option['setting']} = {_value(option['value'])}")
        if option["type"] == "number":
            low, high, _ = option["values"]
            out.append(f"      a number from {low:g} to {high:g}")
        elif option["type"] == "yes":
            out.append("      yes or no")
        else:
            out += [
                f"      {label if str(value) in label else f'{value}   ({label})'}"
                for value, label in option["values"]
                if value != ""
            ]
    if record["problems"]:
        out += ["", "Problems"]
    for problem in record["problems"]:
        out.append(f"  {problem['severity'].upper()}  {problem['message']}")
        out.append(f"      {problem['fix']}")
    return "\n".join(out)


def next_step(record: Mapping[str, Any]) -> str:
    """Tell how the command line answers the first open question of a record."""
    for option in record["options"]:
        if option["value"] == "" and len(option["values"]) > 1:
            # The letters before the colon, such as R, are enough to name an isomer.
            answer = option["values"][1][1].split(":")[0]
            return f"Answer with --set {option['setting']}={answer} or another of the list."
    if record["options"]:
        return "Answer the problems with --set setting=value."
    return "No choice can solve these problems."


def _value(value: Any) -> str:
    if value == "" or value == []:
        return "(nothing chosen)"
    if isinstance(value, bool):
        return "yes" if value else "no"
    return ",".join(value) if isinstance(value, list) else str(value)


def read_choices(record: Mapping[str, Any], items: list[str]) -> dict[str, Any]:
    """Turn setting=value texts into the types that the options of a record need."""
    options = {o["setting"]: o for o in record["options"]}
    found: dict[str, Any] = {}
    for item in items:
        setting, equals, text = item.partition("=")
        setting, text = setting.strip(), text.strip()
        if not equals or not setting:
            raise PreparationError(f"Write --set setting=value, not {item!r}.")
        if setting not in options:
            offered = ", ".join(options) or "nothing"
            raise PreparationError(f"{setting}: this record offers {offered}.")
        kind = options[setting]["type"]
        if kind == "yes":
            if text.casefold() not in ("yes", "no"):
                raise PreparationError(f"{setting}: write yes or no.")
            found[setting] = text.casefold() == "yes"
        elif kind == "number":
            try:
                found[setting] = float(text)
            except ValueError:
                raise PreparationError(f"{setting}: {text!r} is not a number.") from None
        elif kind == "many":
            found[setting] = [part.strip() for part in text.split(",") if part.strip()]
        else:
            found[setting] = text
    return found


def usable_cores() -> int:
    """Take half of the processor threads, at most 8, so the computer stays usable.

    Two threads often share one core, and engines gain little from the second. A login node
    of a cluster shows a hundred cores that belong to other people.
    """
    found = getattr(os, "sched_getaffinity", None)
    threads = len(found(0)) if found else os.cpu_count() or 1
    return max(1, min(8, threads // 2))


def surroundings(data: object) -> Medium:
    """Check the surroundings. A missing entry keeps its default."""
    if not isinstance(data, dict):
        raise ValueError("Describe the surroundings.")
    known = {f.name for f in fields(Medium)} - {"seed"}
    if unknown := sorted(map(str, data.keys() - known)):
        raise ValueError(f"{unknown[0]}: not used here. Use {', '.join(sorted(known))}.")
    if data.get("water", "TIP3P") not in (None, *WATER_MODELS):
        raise ValueError(f"water: choose {', '.join(WATER_MODELS)} or none.")
    if type(data.get("neutralize", True)) is not bool:
        raise ValueError("neutralize: use yes or no.")
    if data.get("engine", "all") not in (*FLUID, "all"):
        raise ValueError(f"engine: choose {', '.join(FLUID)} or all.")
    for name in ("salt", "padding", "temperature", "pressure", "time"):
        value = data.get(name, 1)
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
            raise ValueError(f"{name}: use a positive number.")
        if value == 0 and name != "salt":
            raise ValueError(f"{name}: use a number above zero.")
    cores = data.get("cores", usable_cores())
    if type(cores) is not int or not 1 <= cores <= 1024:
        raise ValueError("cores: use a whole number from 1.")
    if data.get("salt", 0) > _SATURATED:
        raise ValueError(f"salt: water dissolves at most {_SATURATED} mol/L of NaCl.")
    return Medium(**{**data, "cores": cores})


def fits(record: Mapping[str, Any], medium: Medium) -> None:
    """Refuse a box that cannot work before any file is written."""
    models = {
        line.removeprefix("model: ") for m in record["molecules"] for line in m["lines"]
    } & set(WATER_MODELS)
    if models and medium.water not in models:
        raise ValueError(
            f"water: the crystal water that you kept is {models.pop()}. Choose this model, or "
            "leave the crystal water out in components."
        )
    side = side_for(record["extent_nm"], medium.padding)
    if medium.water and side**3 * _CROWD > _ATOMS:
        raise ValueError(
            f"padding: a box of {side:.0f} nm holds about {side**3 * _CROWD:.2g} atoms. That is "
            "more than the memory of a workstation. Use a smaller value."
        )
