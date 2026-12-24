"""Read-only discovery and integrity checks for local Studio results."""

from __future__ import annotations

import hashlib
import json
import math
import re
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from ..engine_choice import MODELS
from ._geometry import atom_limit, extended_study

Data = dict[str, Any]
_RUN_ID = re.compile("[0-9a-f]{16}")
_INDEX = "studio-run.json"
_ERRORS = (ValueError, KeyError, TypeError, OSError, OverflowError, RecursionError)
_LIMIT = 8 * 1024 * 1024
_KINDS = ("point", "optimize", "frequencies", "infrared", "water")


def _digest(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def _read(path: Path, limit: int = _LIMIT) -> bytes:
    if path.is_symlink() or not path.is_file() or path.stat().st_size > limit:
        raise ValueError("Missing or unsupported Studio file.")
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    if len(raw) > limit:
        raise ValueError("Oversized Studio file.")
    return raw


def _object(raw: bytes) -> Data:
    obj = json.loads(raw.decode("utf-8"))
    if not isinstance(obj, dict):
        raise ValueError("Expected a Studio record.")
    json.dumps(obj, allow_nan=False)
    return obj


def _summary(data: Data, run_id: str) -> Data:
    settings = data["settings"]
    cid = data["cid"]
    if (
        data["id"] != run_id
        or not isinstance(data["title"], str)
        or not data["title"]
        or (cid is not None and (type(cid) is not int or cid <= 0))
        or not isinstance(settings, dict)
        or settings["kind"] not in _KINDS
        or settings["engine"] not in (*MODELS, "OpenMM", "GROMACS")
    ):
        raise ValueError("Unrecognised run metadata.")
    return {k: data[k] for k in ("id", "title", "cid", "settings")}


def save_result(output: Path, result: Data) -> None:
    """Write a small commit record last. A partial write cannot look complete."""
    result["completed_at"] = datetime.now(UTC).isoformat()
    raw = json.dumps(result, indent=2, allow_nan=False).encode()
    index = dict(
        **_summary(result, output.name),
        version=1,
        completed_at=result["completed_at"],
        request_sha256=_digest((output / "request.json").read_bytes()),
        result_sha256=_digest(raw),
    )
    (output / "result.json").write_bytes(raw)
    (output / _INDEX).write_text(json.dumps(index, allow_nan=False), encoding="utf-8")


def _index(folder: Path) -> Data | None:
    path = folder / _INDEX
    if not path.is_symlink() and not path.exists():
        return None
    data = _object(_read(path, 32768))
    if data["version"] != 1 or datetime.fromisoformat(data["completed_at"]).tzinfo is None:
        raise ValueError("Unsupported Studio index.")
    return data


def _vectors(rows: Any, count: int) -> bool:
    return (
        isinstance(rows, list)
        and len(rows) == count
        and all(isinstance(row, list) and len(row) == 3 and _numbers(row) for row in rows)
    )


def _numbers(values: Any) -> bool:
    return isinstance(values, list) and all(
        type(x) in (float, int) and math.isfinite(x) for x in values
    )


def _check_shapes(record: Data) -> None:
    """Check the arrays consumed by charts and 3D views, including older results."""
    g = record["request"]["geometry"]
    n = len(g["symbols"])
    identity = record["request"].get("identity", {})
    limit = atom_limit(identity) if extended_study(identity, record["settings"]) else 64
    digest = _digest(json.dumps([g["symbols"], g["points"], g["bonds"]]).encode())
    if not (
        2 <= n <= limit
        and digest == g["sha256"]
        and _vectors(g["points"], n)
        and isinstance(record["csv"], str)
        and isinstance(record["provenance"], dict)
    ):
        raise ValueError("Inconsistent geometry or export.")
    result = record["results"]
    if not isinstance(result, dict):
        raise ValueError("Invalid saved calculation results.")
    kind = record["settings"]["kind"]
    solvent = record["settings"].get("solvent")
    if solvent is not None or result.get("energy_kind") == "alpb_total_energy":
        from ..xtb import ALPB_SOLVENTS

        model = record["provenance"].get("parameters")
        if not (
            isinstance(solvent, str)
            and solvent in ALPB_SOLVENTS
            and record["settings"]["engine"] == "XTB"
            and kind in ("point", "optimize")
            and result.get("energy_kind") == "alpb_total_energy"
            and isinstance(model, dict)
            and model.get("solvent_model") == "ALPB"
            and model.get("solvent") == solvent
        ):
            raise ValueError("Inconsistent solvent evidence in saved result.")
    if "protocol_sha256" in record["settings"] or (
        isinstance(identity, dict) and identity.get("origin") == "Water preparation"
    ):
        from ..water_protocol import WaterProtocol

        s = record["settings"]
        protocol = WaterProtocol.from_json(identity["protocol_text"])
        params = identity["preparation"]
        if not (
            kind == "water"
            and protocol.fingerprint == s["protocol_sha256"]
            and params == record["provenance"]["parameters"]
            and params["protocol"] == json.loads(protocol.to_json())
            and params["selected_form"] == s["form"]
            and params["counterion"] == s["counterion"]
            and params["sodium_count"] == result["sodium"]
            and params["chloride_count"] == result["chloride"]
            and params["box_lengths_nm"] == result["box_lengths_nm"]
            and params["solute_atoms"] == n
            and result["atoms"]
            == n + 3 * result["waters"] + result["sodium"] + result["chloride"]
        ):
            raise ValueError("Inconsistent water preparation receipt.")
    if kind == "water":
        times = result["times"]
        if not (
            _numbers(times)
            and 1 <= len(times) <= 201
            and isinstance(result["series"], dict)
            and result["series"]
            and all(_numbers(y) and len(y) == len(times) for y in result["series"].values())
        ):
            raise ValueError("Inconsistent time series.")
        return
    if not _numbers([result["energy"]]) or not _vectors(result["forces"], n):
        raise ValueError("Inconsistent energy or forces.")
    if kind != "point":
        opt = result["optimized"]
        if opt["symbols"] != g["symbols"] or not _vectors(opt["points"], n):
            raise ValueError("Inconsistent optimized geometry.")
    if kind in ("frequencies", "infrared"):
        values = result["wavenumbers"]
        if not _numbers(values) or not 1 <= len(values) <= 3 * n:
            raise ValueError("Inconsistent modes.")
        if "mode_vectors" in result and (
            len(result["mode_vectors"]) != len(values)
            or not all(_vectors(v, n) for v in result["mode_vectors"])
        ):
            raise ValueError("Inconsistent mode vectors.")
        if kind == "infrared" and (
            not _numbers(result["intensities"]) or len(result["intensities"]) != len(values)
        ):
            raise ValueError("Inconsistent intensities.")


def _load(folder: Path, index: Data | None) -> Data:
    raw = _read(folder / "result.json")
    request = _read(folder / "request.json")
    if index is not None and (
        index["result_sha256"] != _digest(raw)
        or index["request_sha256"] != _digest(request)
    ):
        raise ValueError("Changed result or request.")
    data = _object(raw)
    summary = _summary(data, folder.name)
    if index is None:
        if "completed_at" in data:
            raise ValueError("Incomplete save.")
    elif (
        summary != _summary(index, folder.name)
        or data["completed_at"] != index["completed_at"]
    ):
        raise ValueError("Mismatched index.")
    if (
        data["request"] != _object(request)
        or data["request"]["settings"] != data["settings"]
    ):
        raise ValueError("Mismatched calculation settings.")
    _check_shapes(data)
    return data


def reopen(root: Path, run_id: object) -> Data:
    """Never use a path supplied by a browser or by an archived record."""
    if not isinstance(run_id, str) or not _RUN_ID.fullmatch(run_id):
        raise ValueError("Choose a saved run ID.")
    folder = root / run_id
    try:
        if folder.is_symlink() or not folder.is_dir():
            raise ValueError("Unknown run.")
        return _load(folder, _index(folder))
    except _ERRORS as exc:
        raise ValueError(
            "Cannot reopen this run. Check the original folder for missing, changed or unsupported Studio files."
        ) from exc


def history(root: Path, active: list[Data]) -> Data:
    """List small summaries only. Read full indexed results on explicit open."""
    rows = list(active)
    exclude = {row["id"] for row in active}
    skipped = 0
    if root.is_dir():
        for folder in root.iterdir():
            if folder.name in exclude or not _RUN_ID.fullmatch(folder.name):
                continue
            try:
                if folder.is_symlink() or not folder.is_dir():
                    continue
                path = folder / "result.json"
                if path.is_symlink() or not path.is_file():
                    raise ValueError("Incomplete result.")
                index = _index(folder)
                if index is None:
                    item = _summary(_load(folder, None), folder.name)
                    item.update(
                        state="legacy",
                        date=datetime.fromtimestamp(path.stat().st_mtime, UTC).isoformat(),
                    )
                else:
                    item = _summary(index, folder.name)
                    item.update(state="saved", date=index["completed_at"])
                rows.append(item)
            except _ERRORS:
                skipped += 1
    rows.sort(key=lambda r: (r["state"] == "running", r["date"]), reverse=True)
    return dict(rows=rows, skipped=skipped)
