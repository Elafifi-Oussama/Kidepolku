"""Offline desktop session boundaries and scientific handoff."""

import hashlib
import http.client
import json
import math
import shutil
import threading
from collections.abc import Iterator
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Ligand
from kidepolku.bio import BioError
from kidepolku.bio._cache import _host
from kidepolku.studio import example
from kidepolku.studio._science import Data, Plan, _samples, providers
from kidepolku.studio._server import Session, Studio

_DOWNLOAD = "kidepolku.bio._cache._download"
_XTB = dict(kind="point", engine="XTB", method="GFN2-xTB", basis=None, seed=42)
_MD = dict(
    kind="water",
    engine="GROMACS",
    temperature=300,
    duration=0.1,
    pressure=1,
    charges="Gasteiger",
    salt=0,
    concentration=0.1,
    seed=42,
)


def test_examples_have_original_evidence() -> None:
    with patch(_DOWNLOAD) as downloaded:
        for cid in (2519, 2244, 241, 702, 180, 962):
            ligand = example(cid)
            assert ligand.cid == cid and ligand.search_choice and ligand.search_choice.exact
            assert all(
                hashlib.sha256(a.data).hexdigest() == a.sha256 for a in ligand.assets
            )
        with pytest.raises(ValueError):
            example(12)
        downloaded.assert_not_called()


@pytest.fixture
def session(tmp_path: Path) -> Iterator[Session]:
    pytest.importorskip("rdkit")
    s = Session(tmp_path / "local", tmp_path / "cache", True)
    try:
        yield s
    finally:
        s.pool.shutdown()


def _request(session: Session, settings: Data, cid: int = 2519) -> Data:
    geom = session.dispatch("view", dict(key=str(cid), seed=42))
    return dict(key=str(cid), geometry=geom["sha256"], settings=settings, cid=cid)


def test_3d_identity_and_distance(session: Session) -> None:
    with patch(_DOWNLOAD) as network:
        init = session.dispatch("init", {})
        assert len(init["samples"]) == 6 and init["offline"]
        assert init["samples"][0]["image"].startswith("data:image/svg+xml;base64,")
        view = session.dispatch("view", dict(key="2519", seed=42))
        assert len(view["points"]) == 24 and view["symbols"][:3] == ["C", "N", "C"]
        assert [1, 2] in view["bonds"] and [2, 3] in view["bonds"]
        assert math.dist(view["points"][0], view["points"][1]) == pytest.approx(
            0.14332, abs=5e-6
        )
        assert session.dispatch("view", dict(key="2519", seed=42)) == view
        assert (
            session.dispatch("view", dict(key="2519", seed=43))["sha256"] != view["sha256"]
        )
        with pytest.raises(BioError, match="Offline"):
            session.dispatch("search", dict(mode="name", query="unknown", page=1))
        network.assert_not_called()


@pytest.mark.parametrize(
    "bad",
    [
        dict(kind="other"),
        dict(engine="bad"),
        dict(engine="OpenMM"),
        dict(method="PBE"),
        dict(seed=42.5),
        dict(seed=True),
        dict(seed=44),
        dict(basis="random"),
        dict(executable="my-engine"),
        dict(directory="."),
        dict(kind="optimize", engine="PySCF", method="RHF", basis="STO-3G"),
    ],
)
def test_bad_plan_cannot_launch(session: Session, bad: Data) -> None:
    with patch.object(Plan, "execute") as launch, pytest.raises(ValueError):
        session.dispatch("review", _request(session, {**_XTB, **bad}))
    launch.assert_not_called()
    assert not session.pending and not session.root.exists()


@pytest.mark.parametrize(
    "field,bad",
    [
        ("pressure", 0),
        ("pressure", math.nan),
        ("duration", 2.01),
        ("duration", 11),
        ("temperature", 350),
        ("salt", 6),
        ("charges", "unspecified"),
        ("concentration", 1),
        ("engine", "XTB"),
    ],
)
def test_bad_solution(session: Session, field: str, bad: object) -> None:
    with pytest.raises(ValueError):
        session.dispatch("review", _request(session, {**_MD, field: bad}))


def test_review_does_not_run(session: Session) -> None:
    with patch.object(Plan, "execute") as launch:
        for engine, method, basis in [
            ("XTB", "GFN2-xTB", None),
            ("NWChem", "PBE0", "6-31G"),
            ("PySCF", "RHF", "STO-3G"),
            ("CP2K", "PBE", "DZVP-MOLOPT-GTH"),
            ("MOPAC", "PM7", None),
            ("TBLite", "GFN1-xTB", None),
            ("TBLite", "GFN2-xTB", None),
            ("ORCA", "RHF", "STO-3G"),
            ("DFTBPlus", "SCC-DFTB", None),
            ("QuantumEspresso", "PBE", "PW-PAW-50RY"),
            ("Psi4", "RHF", "STO-3G"),
        ]:
            settings = dict(_XTB, engine=engine, method=method, basis=basis)
            plan = session.dispatch("review", _request(session, settings, 962))
            assert plan["identity"]["cid"] == 962 and plan["geometry"]["symbols"] == [
                "O",
                "H",
                "H",
            ]
            assert engine + "()" in plan["code"] and plan["input"]
        for engine in ("OpenMM", "GROMACS"):
            plan = session.dispatch("review", _request(session, dict(_MD, engine=engine)))
            assert "pressure=1 * bar" in plan["code"]
            assert plan["input"] is None
        launch.assert_not_called()
        assert not session.root.exists()


def test_explicit_cid_and_one_time_run(session: Session) -> None:
    request = _request(session, _XTB)
    for wrong in (dict(cid=702), dict(geometry="wrong"), dict(key="expired")):
        with pytest.raises(ValueError):
            session.dispatch("review", {**request, **wrong})
    with patch("kidepolku.studio._science.providers", return_value={"XTB": {"reason": ""}}):
        ticket = session.dispatch("review", request)["ticket"]
    with patch.object(Plan, "execute", return_value={"ok": True}) as launch:
        args = dict(cid=2519, ticket=ticket)
        for override in (dict(cid=702), dict(engine="PySCF"), dict(ticket="unreviewed")):
            with pytest.raises(ValueError):
                session.dispatch("run", {**args, **override})
        launch.assert_not_called()
        run = session.dispatch("run", args)
        session.runs[run["id"]].result(timeout=3)
        assert session.dispatch("result", run) == {"ok": True}
        with pytest.raises(ValueError):
            session.dispatch("run", args)
        launch.assert_called_once()


def test_engine_unavailable(session: Session) -> None:
    with patch(
        "kidepolku.studio._science.providers",
        return_value={"XTB": {"reason": "missing engine"}},
    ):
        review = session.dispatch("review", _request(session, _XTB))
    assert review["reason"] == "missing engine"
    with pytest.raises(ValueError, match="missing"):
        session.dispatch("run", dict(ticket=review["ticket"], cid=2519))


def test_merge_pressure_only_on_matching_times(tmp_path: Path) -> None:
    (tmp_path / "samples.csv").write_text("step,time_ps,temperature_K\n0,0,290\n")
    cell = tmp_path / "cell.csv"
    cell.write_text("time_ps,pressure_bar\n0.0,12.5\n")
    assert _samples(tmp_path, True).splitlines() == [
        "step,time_ps,temperature_K,pressure_bar",
        "0,0,290,12.5",
    ]
    cell.write_text("time_ps,pressure_bar\n0.1,12.5\n")
    with pytest.raises(ValueError, match="times"):
        _samples(tmp_path, True)


@pytest.mark.skipif(not shutil.which("xtb"), reason="Optional xTB")
def test_real_studio_result(session: Session) -> None:
    review = session.dispatch("review", _request(session, _XTB, 962))
    run = session.dispatch("run", dict(ticket=review["ticket"], cid=962))
    session.runs[run["id"]].result(timeout=60)
    data = session.dispatch("result", run)
    assert data["provenance"]["engine"] == "XTB"
    assert data["provenance"]["parameters"]["pubchem"]["cid"] == 962
    assert len(data["results"]["forces"]) == 3
    folder = session.root / run["id"]
    assert (folder / "forces.csv").read_text() == data["csv"]
    assert json.loads((folder / "result.json").read_text())["results"] == data["results"]


def test_studio_local_session(tmp_path: Path) -> None:
    with Studio(tmp_path, None, True) as server:
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:

            def request(
                path: str, method: str = "GET", **changes: str
            ) -> tuple[int, bytes]:
                connection = http.client.HTTPConnection(server.address, timeout=4)
                headers = {
                    "Content-Type": "application/json",
                    "Origin": "http://" + server.address,
                    "X-Studio-Token": server.token,
                    **changes,
                }
                connection.request(method, path, body=b"{}", headers=headers)
                response = connection.getresponse()
                body = response.read()
                connection.close()
                return response.status, body

            assert server.server_address[0] == "127.0.0.1"
            for path in [
                "/",
                "/style.css",
                "/studio.js",
                "/viewer.js",
                "/learn.js",
                "/classroom.js",
                "/classroom-ui.js",
                "/analysis.js",
                "/structure.js",
                "/3Dmol.js",
                "/THIRD_PARTY.txt",
                "/explorer.js",
                "/pocket.js",
                "/preparation.js",
                "/protein-water.js",
                "/protein-stability.js",
                "/ligand.js",
                "/protein.js",
                "/comparison.js",
                "/projects.js",
            ]:
                status, body = request(path)
                assert status == 200 and server.token.encode() not in body
            assert request("/examples.json")[0] == 404
            assert request("/", Host="invalid.example")[0] == 403
            assert request("/api/init", "POST", Origin="https://invalid.example")[0] == 403
            assert request("/api/init", "POST", **{"X-Studio-Token": "wrong"})[0] == 403
            assert request("/api/result", "POST")[0] == 400
        finally:
            server.shutdown()
            thread.join(3)


@pytest.mark.parametrize(
    "bad",
    ["C?", " CC", "CC ethanol", "C>O", "C&bad", "*", "notasmiles", "C" * 257, "[C:2]"],
)
def test_reject_unsafe_smiles_before_network(bad: str, tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    with patch(_DOWNLOAD) as network, pytest.raises(BioError):
        Ligand.search(smiles=bad, cache_dir=tmp_path)
    network.assert_not_called()


def test_smiles_identity_replay_and_refusal(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    records, index = example(702).assets
    with patch(_DOWNLOAD, side_effect=[(index.data, None), (records.data, None)]):
        hits = Ligand.search(smiles="OCC", cache_dir=tmp_path)
    assert hits.index.url.endswith("smiles/cids/JSON?smiles=OCC")
    selected = hits.choose(cid=702)
    assert selected.search_choice and selected.search_choice.by_smiles
    assert hits == Ligand.search(smiles="OCC", offline=True, cache_dir=tmp_path)
    for suffix in ["&extra", "%00", "#unsafe"]:
        with pytest.raises(BioError):
            _host(hits.index.url + suffix)
    with (
        patch(_DOWNLOAD, return_value=(index.data, None)),
        pytest.raises(BioError, match="structure"),
    ):
        Ligand.search(smiles="COC", cache_dir=tmp_path)
    with pytest.raises(BioError):
        Ligand.search("ethanol", smiles="CCO", cache_dir=tmp_path)
    assert set(providers()) == {
        "XTB",
        "PySCF",
        "CP2K",
        "OpenMM",
        "GROMACS",
        "NWChem",
        "TBLite",
        "MOPAC",
        "ORCA",
        "Psi4",
        "DFTBPlus",
        "QuantumEspresso",
    }


def test_asset_request_body_arriving_after_headers(tmp_path: Path) -> None:
    """A split request must still return the entire 3D viewer."""
    import time

    with Studio(tmp_path, None, True) as server:
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        connection = http.client.HTTPConnection(server.address, timeout=4)
        try:
            connection.putrequest("GET", "/3Dmol.js")
            connection.putheader("Content-Length", "2")
            connection.endheaders()
            time.sleep(0.01)
            connection.send(b"{}")
            response = connection.getresponse()
            assert response.status == 200
            assert len(response.read()) == int(response.headers["Content-Length"])
        finally:
            connection.close()
            server.shutdown()
            thread.join(3)
