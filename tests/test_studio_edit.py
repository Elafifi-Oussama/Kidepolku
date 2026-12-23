"""One local XYZ, one-site edits, source integrity and reviewed calculations."""

from __future__ import annotations

import base64
import hashlib
import json
from collections.abc import Iterator
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Molecule, angstrom
from kidepolku.studio._geometry import Data, import_xyz
from kidepolku.studio._server import Session

XYZ = b"3\r\nprivate comment\r\nO 0 0 0\r\nH 0.968 0 0\r\nH -0.212 0.948 0\r\n"
SETTINGS = dict(kind="point", engine="TBLite", method="GFN2-xTB", basis=None)


def upload(content: bytes = XYZ, unit: str = "angstrom") -> Data:
    return dict(content=base64.b64encode(content).decode(), unit=unit)


@pytest.fixture
def session(tmp_path: Path) -> Iterator[Session]:
    pytest.importorskip("rdkit")
    s = Session(tmp_path, None, True)
    try:
        yield s
    finally:
        s.pool.shutdown()


def test_input_bytes_and_units(session: Session) -> None:
    with patch("kidepolku.studio._server.lookup") as network:
        card = session.dispatch("import", upload())
        assert card["cid"] is None and card["formula"] == "H2O"
        view = session.dispatch("view", card)
        assert view["bonds"] == [[1, 2], [1, 3]]
        assert view["receipt"]["file_sha256"] == hashlib.sha256(XYZ).hexdigest()
        assert "private comment" not in json.dumps(view)
        assert view["points"][1][0] == pytest.approx(0.0968)
        assert (
            view["points"][1]
            == Molecule.from_xyz(XYZ, unit=angstrom).atoms[1].coordinates_nm()
        )
        assert import_xyz(upload(unit="nm")).preview()["points"][1][0] == 0.968
        network.assert_not_called()


@pytest.mark.parametrize(
    "data",
    [
        dict(path="/file", unit="angstrom"),
        dict(content="*", unit="nm"),
        upload(unit=""),
        upload(b"x" * 16385),
        upload(XYZ + XYZ),
        upload(XYZ.replace(b"0.968", b"NaN")),
        upload(XYZ.replace(b"0.968", b"0.001")),
        upload(XYZ.replace(b"0.968", b"150")),
        upload(XYZ.replace(b"O ", b"Fe ")),
        upload(b"2\n\nH 0 0 0\nO 1 0 0"),
        upload(XYZ.replace(b"private comment", b"Kidepolku Studio | unit=nm")),
    ],
)
def test_bad_files(session: Session, data: Data) -> None:
    with pytest.raises(ValueError):
        session.dispatch("import", data)
    assert not session.local


def test_edit_of_database_example_is_local(session: Session) -> None:
    original = dict(key="962", seed=42)
    prior = session.dispatch("view", original)
    moved = list(prior["points"][0])
    moved[1] += 0.001
    edit = dict(**original, geometry=prior["sha256"], atom=1, point_nm=moved)
    card = session.dispatch("edit", edit)
    view = session.dispatch("view", card)
    assert view["sha256"] != prior["sha256"] and view["points"][0] == tuple(moved)
    assert view["points"][1:] == prior["points"][1:]
    assert view["receipt"]["parent"]["cid"] == 962 and card["cid"] is None
    assert session.dispatch("view", original) == prior
    request = dict(key=card["key"], settings=SETTINGS, geometry=view["sha256"])
    mismatches: list[Data] = [
        dict(cid=962),
        dict(settings=dict(kind="water", engine="OpenMM")),
        dict(geometry=prior["sha256"]),
        dict(settings=dict(**SETTINGS, seed=42)),
    ]
    for bad in mismatches:
        with pytest.raises(ValueError):
            session.dispatch("review", {**request, **bad})
    invalid: list[Data] = [
        dict(atom=True),
        dict(atom=4),
        dict(geometry="wrong"),
        dict(seed=1),
        dict(point_nm=[0, 0]),
        dict(point_nm=[1, False, 0]),
        dict(point_nm=[0, float("inf"), 0]),
    ]
    for wrong in invalid:
        with pytest.raises(ValueError):
            session.dispatch("edit", {**edit, **wrong})


def test_edited_snapshot_to_real_result(session: Session) -> None:
    pytest.importorskip("tblite.interface")
    source = session.dispatch("import", upload())
    prior = session.dispatch("view", source)
    moved = [0.0968, 0.0001, 0.0]
    card = session.dispatch(
        "edit", dict(key=source["key"], geometry=prior["sha256"], atom=2, point_nm=moved)
    )
    view = session.dispatch("view", card)
    request = dict(key=card["key"], settings=SETTINGS, geometry=view["sha256"])
    plan = session.dispatch("review", request)
    assert plan["identity"]["edits"][0]["before_nm"] == prior["points"][1]
    assert plan["identity"]["edits"][0]["after_nm"] == moved
    assert "molecule.quantum" in plan["code"] and "cid" not in plan["code"]
    launch = dict(ticket=plan["ticket"], geometry=view["sha256"])
    for wrong in [
        dict(ticket=plan["ticket"], cid=962),
        dict(ticket=plan["ticket"], geometry="wrong"),
    ]:
        with pytest.raises(ValueError, match="geometry"):
            session.dispatch("run", wrong)
    job = session.dispatch("run", launch)
    result = session.runs[job["id"]].result(timeout=30)
    assert result["cid"] is None
    params = result["provenance"]["parameters"]
    assert params["coordinates_nm"][1][1] == moved
    assert params["source_sha256"] == hashlib.sha256(XYZ).hexdigest()
    assert len(result["results"]["forces"]) == 3
    with pytest.raises(ValueError):
        session.dispatch("run", launch)
