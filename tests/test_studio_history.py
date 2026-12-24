"""Recovery across sessions and the real Classroom water handoff."""

import hashlib
import json
from concurrent.futures import Future
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Substance
from kidepolku.studio._geometry import geometry
from kidepolku.studio._history import history, reopen, save_result
from kidepolku.studio._science import Data, Plan, providers
from kidepolku.studio._server import Session

_ID = "a123456789abcdef"


def _saved(root: Path, indexed: bool = True) -> Data:
    folder = root / _ID
    folder.mkdir(parents=True)
    model = dict(method="RHF", basis="STO-3G")
    settings = dict(engine="PySCF", kind="point", **model)
    molecule = (
        Substance("hydrogen")
        .quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
        .molecule
    )
    request = dict(
        settings=settings, geometry=geometry(molecule), identity=dict(origin="XYZ")
    )
    result = dict(
        id=_ID,
        settings=settings,
        title="Test only",
        cid=None,
        request=request,
        csv="test",
        provenance={},
        results=dict(energy=-1.0, forces=[[0, 0, 0], [0, 0, 0]]),
    )
    (folder / "request.json").write_text(json.dumps(request))
    if indexed:
        save_result(folder, result)
    else:
        (folder / "result.json").write_text(json.dumps(result))
    record: Data = json.loads(json.dumps(result))
    return record


@pytest.mark.parametrize("indexed", [True, False])
def test_local_history_is_read_only(tmp_path: Path, indexed: bool) -> None:
    s = Session(tmp_path / "out", None, True)
    with (
        patch.object(Plan, "execute") as launch,
        patch("kidepolku.studio._server.lookup") as network,
    ):
        assert s.dispatch("history", {}) == dict(rows=[], skipped=0)
        assert not s.root.exists()
        expected = _saved(s.root, indexed)
        (s.root / ("0" * 16)).mkdir()
        (s.root / "other").mkdir()
        past = s.dispatch("history", {})
        assert past["skipped"] == 1 and len(past["rows"]) == 1
        row = past["rows"][0]
        assert row["state"] == ("saved" if indexed else "legacy")
        assert "results" not in row and "csv" not in row and row["id"] == _ID
        assert s.dispatch("reopen", dict(id=_ID)) == expected
        with pytest.raises(ValueError):
            s.dispatch("history", dict(path="/tmp"))
        with pytest.raises(ValueError):
            s.dispatch("reopen", dict(id=_ID, path=".."))
        assert not s.pending and not s.runs
        launch.assert_not_called()
        network.assert_not_called()
    s.pool.shutdown()


@pytest.mark.parametrize("filename", ["request.json", "result.json", "studio-run.json"])
def test_any_changed_result_or_missing_index_is_refused(
    tmp_path: Path, filename: str
) -> None:
    _saved(tmp_path)
    path = tmp_path / _ID / filename
    if filename == "studio-run.json":
        path.rename(path.with_suffix(".missing"))
    else:
        path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="Cannot reopen"):
        reopen(tmp_path, _ID)


@pytest.mark.parametrize(
    "case", ["id", "settings", "geometry", "forces", "nan", "size", "empty", "wrong type"]
)
def test_invalid_legacy_data_is_omitted(tmp_path: Path, case: str) -> None:
    data = _saved(tmp_path, False)
    path = tmp_path / _ID / "result.json"
    if case == "id":
        data["id"] = "3" * 16
    if case == "settings":
        data["settings"]["engine"] = "Psi4"
    if case == "geometry":
        data["request"]["geometry"]["points"][0][0] = 42
    if case == "forces":
        data["results"]["forces"] = []
    if case == "nan":
        data["results"]["energy"] = float("nan")
    if case == "wrong type":
        data["results"] = None
    path.write_text(json.dumps(data))
    if case == "size":
        with path.open("ab") as stream:
            stream.truncate(8 * 1024 * 1024 + 1)
    if case == "empty":
        path.write_text("")
    assert history(tmp_path, []) == dict(rows=[], skipped=1)
    with pytest.raises(ValueError, match="Cannot reopen"):
        reopen(tmp_path, _ID)


def test_scoped_run_ids_and_no_symlinks(tmp_path: Path) -> None:
    root = tmp_path / "studies"
    root.mkdir()
    _saved(tmp_path / "other")
    folder = tmp_path / "other" / _ID
    try:
        (root / _ID).symlink_to(folder, target_is_directory=True)
    except OSError:
        pytest.skip("Symlink creation unavailable")
    for key in (
        _ID,
        "../other/" + _ID,
        str(folder),
        "",
        None,
        "x" * 16,
        _ID + "/result.json",
    ):
        with pytest.raises(ValueError):
            reopen(root, key)
    assert not history(root, [])["rows"]
    dest = tmp_path / "separate"
    _saved(dest)
    path = dest / _ID / "result.json"
    path.rename(path.with_suffix(".orig"))
    path.symlink_to(path.with_suffix(".orig"))
    with pytest.raises(ValueError):
        reopen(dest, _ID)


def test_running_and_failed_rows_do_not_start_a_second_job(tmp_path: Path) -> None:
    s = Session(tmp_path, None, True)
    pending: Future[Data] = Future()
    s.runs[_ID] = pending
    s.started[_ID] = dict(id=_ID, date="2026-01-01", title="Example", settings={})
    assert s.dispatch("history", {})["rows"][0]["state"] == "running"
    assert s.dispatch("result", dict(id=_ID)) == dict(running=True)
    pending.set_exception(ValueError("Test failure"))
    assert s.dispatch("history", {})["rows"][0]["state"] == "failed"
    with pytest.raises(ValueError, match="Test failure"):
        s.dispatch("result", dict(id=_ID))
    s.pool.shutdown()


@pytest.mark.parametrize(
    "data",
    [
        {},
        {"basis": "unknown"},
        {"basis": "STO-3G", "reason": "private"},
        {"basis": "STO-3G", "engine": "Other"},
        {"basis": None},
    ],
)
def test_lab_accepts_only_basis(tmp_path: Path, data: Data) -> None:
    s = Session(tmp_path, None, True)
    with pytest.raises(ValueError, match="Classroom"):
        s.dispatch("review-water", data)
    assert not s.pending and not s.runs
    s.pool.shutdown()


def test_missing_lab_provider_cannot_launch(tmp_path: Path) -> None:
    s = Session(tmp_path, None, True)
    with patch(
        "kidepolku.studio._science.providers",
        return_value={"PySCF": {"reason": "missing provider"}},
    ):
        plan = s.dispatch("review-water", dict(basis="STO-3G"))
    assert plan["reason"] == "missing provider"
    with pytest.raises(ValueError, match="missing provider"):
        s.dispatch("run", dict(ticket=plan["ticket"], geometry=plan["geometry"]["sha256"]))
    assert not s.runs
    s.pool.shutdown()


@pytest.mark.parametrize(
    ("basis", "expected"),
    [("STO-3G", [2170.046, 4140.006, 4391.069]), ("6-31G", [1737.007, 3988.500, 4145.432])],
)
def test_real_water_lab_and_restart(
    tmp_path: Path, basis: str, expected: list[float]
) -> None:
    pytest.importorskip("scipy")
    pytest.importorskip("pyscf")
    if providers()["PySCF"]["reason"]:
        pytest.skip("Optional PySCF profile unavailable")
    s = Session(tmp_path, None, True)
    p = s.dispatch("review-water", dict(basis=basis))
    assert p["identity"] == dict(origin="Classroom water", unit="nm", edits=[])
    assert p["settings"] == dict(
        engine="PySCF", kind="frequencies", method="RHF", basis=basis
    )
    assert not s.runs and not list(tmp_path.iterdir())
    job = dict(ticket=p["ticket"], geometry=p["geometry"]["sha256"])
    with pytest.raises(ValueError):
        s.dispatch("run", dict(job, geometry="wrong"))
    handle = s.dispatch("run", job)
    with pytest.raises(ValueError):
        s.dispatch("run", job)
    result = s.runs[handle["id"]].result(timeout=180)
    s.pool.shutdown()
    values = result["results"]
    assert values["wavenumbers"] == pytest.approx(expected, abs=0.005)
    assert values["imaginary"] == () and values["warnings"] == ()
    folder = tmp_path / handle["id"]
    index = json.loads((folder / "studio-run.json").read_bytes())
    for name in ("request", "result"):
        assert (
            index[name + "_sha256"]
            == hashlib.sha256((folder / (name + ".json")).read_bytes()).hexdigest()
        )
    new = Session(tmp_path, None, True)
    assert new.dispatch("history", {})["rows"][0]["state"] == "saved"
    assert new.dispatch("reopen", handle) == json.loads(json.dumps(result))
    new.pool.shutdown()
