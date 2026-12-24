"""Private project notebooks. Snapshots are data, never executable requests."""

from __future__ import annotations

import hashlib
import json
import re
import secrets
import sqlite3
from collections.abc import Iterator
from contextlib import contextmanager
from datetime import UTC, datetime
from pathlib import Path

from ..molecule import Atom, Molecule
from ..units import nm
from ._geometry import LocalGeometry, _snapshot, geometry
from ._history import reopen
from ._science import Candidate, Data, _integer, lookup

_FORMAT = "kidepolku.project.v1"
_SCHEMA = """CREATE TABLE IF NOT EXISTS projects (
    id TEXT PRIMARY KEY, version INTEGER NOT NULL, label TEXT NOT NULL UNIQUE,
    modified TEXT NOT NULL, content TEXT NOT NULL, digest TEXT NOT NULL
)"""
_STALE = "This project changed in another window. Copy your notes, then reload the project."


def _digest(data: Data) -> str:
    raw = json.dumps(data, sort_keys=True, allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def _text(value: object, size: int, field: str) -> str:
    if (
        not isinstance(value, str)
        or len(value) > size
        or re.search(
            r"[\x00-\x08\x0b-\x1f\x7f\ud800-\udfff\u202a-\u202e\u2066-\u2069]", value
        )
    ):
        raise ValueError(f"Use plain text up to {size} characters for {field}.")
    if field == "name":
        if not value.strip() or not value.isprintable():
            raise ValueError("Choose a non-empty project name on one line.")
        return value.strip()
    return value


def _identifier(value: object) -> str:
    if not isinstance(value, str) or not re.fullmatch("[a-f0-9]{24}", value):
        raise ValueError("Choose an existing project.")
    return value


def _summary(doc: Data) -> Data:
    return dict(
        id=doc["id"],
        name=doc["name"],
        revision=doc["revision"],
        updated=doc["updated"],
        structures=len(doc["structures"]),
        runs=len(doc["runs"]),
    )


class Projects:
    """One local SQLite database per Studio output folder, opened only on demand."""

    def __init__(self, root: Path):
        self.root = root
        self.path = root / "studio-projects.sqlite3"

    @contextmanager
    def _database(self, *, create: bool = False) -> Iterator[sqlite3.Connection]:
        if self.path.is_symlink() or self.path.exists() and not self.path.is_file():
            raise ValueError("Use a regular local project database in a trusted folder.")
        if create:
            self.root.mkdir(parents=True, exist_ok=True)
        elif not self.path.is_file():
            raise ValueError("No project database here. Check your Studio output folder.")
        try:
            db = sqlite3.connect(self.path, timeout=3)
            try:
                db.execute("PRAGMA trusted_schema=OFF")
                if create:
                    db.execute(_SCHEMA)
                with db:
                    yield db
            finally:
                db.close()
        except sqlite3.IntegrityError as exc:
            raise ValueError(
                "Choose a different name. A project with this name already exists."
            ) from exc
        except sqlite3.Error as exc:
            raise ValueError(
                "Cannot access the project database. Check permissions, free space and the original file."
            ) from exc

    def _save(self, doc: Data) -> Data:
        previous = doc["revision"]
        doc["revision"] = previous + 1
        doc["updated"] = datetime.now(UTC).isoformat()
        fields = (
            doc["revision"],
            doc["name"].casefold(),
            doc["updated"],
            json.dumps(doc, allow_nan=False),
            _digest(doc),
            doc["id"],
        )
        with self._database(create=not previous) as db:
            if not previous:
                db.execute(
                    "INSERT INTO projects(version,label,modified,content,digest,id) VALUES (?,?,?,?,?,?)",
                    fields,
                )
            else:
                changed = db.execute(
                    "UPDATE projects SET version=?,label=?,modified=?,content=?,digest=? WHERE id=? AND version=?",
                    (*fields, previous),
                )
                if changed.rowcount != 1:
                    raise ValueError(_STALE)
        return doc

    @staticmethod
    def _decode(row: tuple[object, ...]) -> Data:
        key, revision, label, updated, content, digest = row
        try:
            doc = json.loads(str(content))
            if (
                not isinstance(doc, dict)
                or doc["format"] != _FORMAT
                or doc["id"] != key
                or _identifier(key) != key
                or doc["revision"] != revision
                or doc["name"].casefold() != label
                or doc["updated"] != updated
                or _digest(doc) != digest
            ):
                raise ValueError
            return doc
        except (ValueError, TypeError, KeyError, AttributeError, RecursionError) as exc:
            raise ValueError(
                "Project record failed validation. Restore a trusted backup."
            ) from exc

    def _get(self, key: object) -> Data:
        key = _identifier(key)
        with self._database() as db:
            row = db.execute(
                "SELECT id,version,label,modified,content,digest FROM projects WHERE id=?",
                (key,),
            ).fetchone()
        if row is None:
            raise ValueError("Project unavailable in this output folder.")
        return self._decode(row)

    def _list(self) -> Data:
        items = []
        skipped = 0
        if self.path.exists() or self.path.is_symlink():
            with self._database() as db:
                for row in db.execute(
                    "SELECT id,version,label,modified,content,digest FROM projects ORDER BY modified DESC"
                ):
                    try:
                        items.append(_summary(self._decode(row)))
                    except ValueError:
                        skipped += 1
        return dict(items=items, skipped=skipped)

    def dispatch(self, action: str, data: Data, structure: Data | None = None) -> Data:
        """A project edit never mutates an engine folder or a source molecule."""
        if action == "projects" and not data:
            return self._list()
        if action == "project-create" and set(data) == {"name"}:
            return self._save(
                dict(
                    format=_FORMAT,
                    id=secrets.token_hex(12),
                    revision=0,
                    name=_text(data["name"], 80, "name"),
                    notes="",
                    structures=[],
                    runs=[],
                )
            )
        if action == "project-read" and set(data) == {"id"}:
            return self._get(data["id"])
        doc = self._get(data.get("id"))
        if type(data.get("revision")) is not int or data["revision"] != doc["revision"]:
            raise ValueError(_STALE)
        fields = set(data) - {"id", "revision"}
        if action == "project-edit" and fields == {"name", "notes"}:
            doc["name"] = _text(data["name"], 80, "name")
            doc["notes"] = _text(data["notes"], 4000, "notes")
        elif action == "project-add" and not fields and structure is not None:
            self._append(doc["structures"], structure)
        elif action == "project-link" and fields == {"run"}:
            result = reopen(self.root, data["run"])
            entry = {field: result[field] for field in ("id", "title", "cid", "settings")}
            entry.update(
                record_sha256=_digest(result),
                geometry_sha256=result["request"]["geometry"]["sha256"],
            )
            self._append(doc["runs"], entry)
        elif action == "project-remove" and fields == {"group", "item"}:
            group = data["group"]
            if group not in ("runs", "structures"):
                raise ValueError("Select a project item.")
            doc[group].remove(self._member(doc[group], data["item"]))
        elif action == "project-view" and fields == {"item"}:
            return self._member(doc["structures"], data["item"])
        elif action == "project-result" and fields == {"run"}:
            link = self._member(doc["runs"], data["run"])
            result = reopen(self.root, link["id"])
            if _digest(result) != link["record_sha256"]:
                raise ValueError(
                    "The original result changed after linking. Inspect the run folder."
                )
            return result
        else:
            raise ValueError("Invalid project request.")
        return self._save(doc)

    @staticmethod
    def _member(entries: list[Data], key: object) -> Data:
        for entry in entries:
            if entry["id"] == key:
                return entry
        raise ValueError("Item is not in this project.")

    @staticmethod
    def _append(entries: list[Data], entry: Data) -> None:
        if any(row["id"] == entry["id"] for row in entries):
            raise ValueError("Already in this project.")
        if len(entries) >= 100:
            raise ValueError("Up to 100 entries of each type per project.")
        entries.insert(0, entry)


def snapshot(item: Candidate | LocalGeometry, data: Data) -> Data:
    """Only save coordinates reconstructed by Studio from its own session objects."""
    if set(data) - {"pre_optimize"} != {"id", "revision", "key", "geometry", "seed"}:
        raise ValueError("Use the displayed structure and seed.")
    if isinstance(item, LocalGeometry):
        if data["seed"] is not None:
            raise ValueError("Local coordinates do not use a seed.")
        view = item.preview()
        title = item.title
        cid = None
        formula = item.card("")["formula"]
        source = "local"
    else:
        view = item.preview(
            _integer(data["seed"], 1, 2147483645, "Seed"), data.get("pre_optimize")
        )
        title = item.hit.title or item.hit.iupac_name or f"CID {item.hit.cid}"
        cid = item.hit.cid
        formula = item.hit.formula
        source = "example" if item.sample else "pubchem"
    if data["geometry"] != view["sha256"]:
        raise ValueError("Geometry changed. Review the current coordinates first.")
    entry = dict(
        title=title,
        cid=cid,
        formula=formula,
        unit="nm",
        seed=data["seed"],
        source=source,
        view=view,
    )
    return dict(id=_digest(entry), **entry)


def restore(
    entry: Data, samples: dict[str, Candidate], cache: Path | None
) -> Candidate | LocalGeometry:
    """Revalidate the original source offline. Never silently replace a conformer."""
    view = entry["view"]
    if entry["unit"] != "nm":
        raise ValueError("Project coordinates must use nm.")
    receipt = view["receipt"]
    if entry["source"] == "local":
        atoms = [
            Atom(symbol, tuple(x * nm for x in position))
            for symbol, position in zip(view["symbols"], view["points"], strict=True)
        ]
        local = _snapshot(
            Molecule(atoms, source_sha256=receipt.get("file_sha256")), receipt
        )
        if geometry(local.molecule)["sha256"] != view["sha256"]:
            raise ValueError("Local geometry or connectivity changed.")
        return local
    if entry["source"] == "example":
        candidate = samples.get(str(entry["cid"]))
    else:
        mode = {
            "molecular formula": "formula",
            "SMILES": "smiles",
            "word": "name",
            "complete name": "exact",
        }
        page = lookup(
            dict(
                mode=mode.get(receipt["mode"]), query=receipt["query"], page=receipt["page"]
            ),
            cache,
            True,
        )
        candidate = next(
            (Candidate(page, hit) for hit in page.matches if hit.cid == entry["cid"]), None
        )
    if candidate is not None:
        fresh = candidate.preview(entry["seed"], view.get("pre_optimize"))
        if fresh["sha256"] == view["sha256"] and fresh["receipt"] == receipt:
            return candidate
    raise ValueError(
        "Original PubChem evidence or geometry changed. Use the saved XYZ for a local copy."
    )
