"""Take one database record from its identifier to a study that is ready to run."""

from __future__ import annotations

import json
import math
import secrets
from collections.abc import Mapping
from dataclasses import dataclass, fields
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path
from threading import Lock
from typing import Any

from .._build import WATER_MODELS
from .._pack import side_for
from .._prepare import Medium, PreparationError, Prepared, compose
from .._records import (
    Given,
    from_alphafold,
    from_file,
    from_pubchem,
    from_rcsb,
    from_smiles,
)
from ..bio import BioError
from ..study import FLUID
from ._language import LanguageStudies
from ._science import Candidate

Data = dict[str, Any]
OPEN = 8  # preparations kept in memory
_TEXT = 4 * 1024**2  # bytes of one local file
_CHOICE = 20_000  # characters of one choice, which can be a long SMILES
# A saturated solution of NaCl at 25 °C. More salt would not stay dissolved.
_SATURATED = 6.1  # mol/L
_CROWD = 100  # atoms in 1 nm3 of water
# Packing and analysis keep the box in memory several times. This needs about 4 GB.
_ATOMS = 1_000_000


@dataclass(frozen=True)
class _Open:
    given: Given
    choices: Data
    found: Prepared


class Simulate:
    """Hold the open preparations of one Studio session."""

    def __init__(
        self, language: LanguageStudies, cache: Path | None, offline: bool
    ) -> None:
        self.language = language
        self.cache = cache
        self.offline = offline
        self.lock = Lock()
        self.open: dict[str, _Open] = {}

    def dispatch(self, action: str, data: Data, records: Data) -> Data:
        """Route the requests of the simulate dialog. None of them starts an engine."""
        if action == "simulate-open" and set(data) == {"source"}:
            given = self._given(data["source"], records)
            return self._keep(secrets.token_hex(16), given, {})
        if action == "simulate-review" and set(data) == {"ticket", "choices"}:
            item = self._item(data["ticket"])
            return self._keep(data["ticket"], item.given, _choices(data["choices"]))
        if action == "simulate-study" and set(data) == {"ticket", "medium"}:
            return self._study(self._item(data["ticket"]), data["medium"])
        raise ValueError("Unknown simulate request.")

    def _item(self, ticket: object) -> _Open:
        with self.lock:
            item = self.open.get(ticket) if isinstance(ticket, str) else None
        if item is None:
            raise ValueError("This preparation is closed. Press Simulate again.")
        return item

    def _keep(self, ticket: str, given: Given, choices: Data) -> Data:
        found = given.prepare(choices)
        with self.lock:
            # The one used last is closed last.
            self.open.pop(ticket, None)
            self.open[ticket] = _Open(given, choices, found)
            while len(self.open) > OPEN:
                self.open.pop(next(iter(self.open)))
        return dict(ticket=ticket, record=found.record, ok=found.ok, view=_view(found))

    def _given(self, source: object, records: Mapping[str, Any]) -> Given:
        """Fetch the record again through its checked provider. The page sends names only."""
        if not isinstance(source, dict):
            raise ValueError("Choose a record to simulate.")
        database = source.get("database")
        names = {
            "PubChem": ("key",),
            "RCSB PDB": ("id",),
            "AlphaFold DB": ("id",),
            "SMILES": ("smiles", "name"),
            "local file": ("name", "text"),
        }.get(database if isinstance(database, str) else "")
        if names is None or set(source) != {"database", *names}:
            raise ValueError(
                "Choose a record of PubChem, RCSB PDB or AlphaFold DB, or a file."
            )
        words = [source[name] for name in names]
        if not all(isinstance(w, str) and w.strip() for w in words):
            raise ValueError(f"{database}: fill in {' and '.join(names)}.")
        if database == "PubChem":
            item = records.get(words[0])
            if not isinstance(item, Candidate):
                raise ValueError("Selection expired. Search for this compound again.")
            asset = item.page.choose(cid=item.hit.cid).assets[0]
            return from_pubchem(item.hit, asset)
        if database == "SMILES":
            if len(words[0]) > _CHOICE or len(words[1]) > 200 or not words[1].isprintable():
                raise ValueError("Use one SMILES and a short name.")
            return from_smiles(*words)
        if database == "local file":
            if Path(words[0]).name != words[0] or not words[0].isprintable():
                raise ValueError("Choose a file by its name only.")
            data = words[1].encode()
            if len(data) > _TEXT:
                raise ValueError("Use a file of at most 4 MB.")
            return from_file(words[0][:200], data)
        fetch = from_rcsb if database == "RCSB PDB" else from_alphafold
        try:
            return fetch(words[0], self.cache, self.offline)
        except BioError as exc:
            if self.offline and "cache miss" in str(exc):
                raise ValueError(
                    f"This session is offline and {words[0]} was not opened here before. Start "
                    "Studio without --offline, or choose it as a local file."
                ) from exc
            raise

    def _study(self, item: _Open, given: object) -> Data:
        """Save the prepared files, write the study and check it as if it had been typed."""
        if not item.found.ok:
            raise ValueError("Solve the problems of this preparation first.")
        medium = _medium(given)
        _fits(item.found.record, medium)
        found = self._save(item)
        text = compose(found.record, medium)
        study = self.language._read(text)
        check = self.language._check(study)
        setup = study.setup()
        names = FLUID if medium.engine == "all" else (medium.engine,)
        return dict(
            text=text,
            check=check,
            atoms=setup.atoms,
            box_nm=[float(x) for x in setup.box],
            estimates=_estimates(setup, names),
        )

    def _save(self, item: _Open) -> Prepared:
        """Save under the first name that is free or already holds the same preparation."""
        folder = self.language.files
        base = item.found.record["name"]
        for number in range(1, 1000):
            name = base if number == 1 else f"{base[:36]}-{number}"
            # Compare first, because preparing again can take seconds.
            if not _free(folder / f"{name}.preparation.json", item.found.record):
                continue
            found = item.found if number == 1 else item.given.prepare(item.choices, name)
            try:
                found.save(folder)
            except PreparationError:
                continue  # A file of the researcher has this name.
            return found
        raise ValueError(f"{base}: too many files with this name in the Studio folder.")


def _free(path: Path, record: Mapping[str, Any]) -> bool:
    """Report a name without a preparation, or with this one."""
    if path.is_symlink():
        return False
    if not path.exists():
        return True
    try:
        saved = json.loads(path.read_bytes())
        # The files and the blocks repeat the name. Everything else has to be equal.
        parts = [k for k in record if k not in ("name", "files", "molecules")]
        return all(saved[k] == json.loads(json.dumps(record[k])) for k in parts)
    except (ValueError, KeyError, TypeError):
        return False


def _view(found: Prepared) -> Data:
    """Return coordinates that the page can draw."""
    if found.record["kind"] == "molecule":
        from .._prepare_compound import drawing

        return dict(format="sdf", text=drawing(found))
    files = sorted(found.files.items(), key=lambda pair: ".prepared." not in pair[0])
    return dict(format="pdb", text=files[0][1].decode("utf-8", "replace"))


def _choices(data: object) -> Data:
    """Accept texts, numbers, yes or no, and lists of texts."""

    def plain(value: object) -> bool:
        if isinstance(value, str):
            return len(value) <= _CHOICE
        return isinstance(value, bool) or (
            isinstance(value, (int, float)) and math.isfinite(value)
        )

    if (
        not isinstance(data, dict)
        or len(data) > 20
        or not all(isinstance(key, str) and len(key) <= 40 for key in data)
        or not all(
            plain(v)
            or (
                isinstance(v, list)
                and len(v) <= 1000
                and all(isinstance(x, str) and plain(x) for x in v)
            )
            for v in data.values()
        )
    ):
        raise ValueError("Send the choices of the review only.")
    return dict(data)


def _medium(data: object) -> Medium:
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
    if data.get("salt", 0) > _SATURATED:
        raise ValueError(f"salt: water dissolves at most {_SATURATED} mol/L of NaCl.")
    return Medium(**data)


def _fits(record: Mapping[str, Any], medium: Medium) -> None:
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


def _estimates(setup: Any, engines: tuple[str, ...]) -> list[Data]:
    """Give a rough time for each engine, or nothing without a measured law."""
    if find_spec("kidepolku._estimate") is None:
        return []
    estimate = import_module("kidepolku._estimate").estimate
    rows = [estimate(setup, name) for name in engines]
    return [dict(engine=r.engine, seconds=r.seconds, memory_mb=r.memory_mb) for r in rows]
