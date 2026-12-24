"""Private project notebooks and scientific identity across Studio restarts."""

import base64
import hashlib
import json
import sqlite3
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Ligand
from kidepolku.studio import example
from kidepolku.studio._history import save_result
from kidepolku.studio._projects import Projects
from kidepolku.studio._science import Data, Plan, providers
from kidepolku.studio._server import Session

_DOWNLOAD = "kidepolku.bio._cache._download"


def _rev(doc: Data) -> Data:
    return {"id": doc["id"], "revision": doc["revision"]}


def _pin(s: Session, doc: Data, key: str, seed: int | None) -> Data:
    view = s.dispatch("view", dict(key=key, seed=seed))
    return s.dispatch(
        "project-add", dict(**_rev(doc), key=key, seed=seed, geometry=view["sha256"])
    )


def test_create_edit_rename_and_stale_tabs(tmp_path: Path) -> None:
    root = tmp_path / "private"
    a, b = Projects(root), Projects(root)
    assert a.dispatch("projects", {}) == {"items": [], "skipped": 0} and not root.exists()
    doc = a.dispatch("project-create", dict(name="  Water  "))
    assert doc["name"] == "Water" and doc["revision"] == 1
    with pytest.raises(ValueError, match="already exists"):
        b.dispatch("project-create", dict(name="WATER"))
    notes = "محاكاة الماء\n<script>plain text</script>"
    edit = dict(**_rev(doc), name="Water · basis comparison", notes=notes)
    changed = a.dispatch("project-edit", edit)
    assert changed["revision"] == 2
    with pytest.raises(ValueError, match="another window"):
        b.dispatch("project-edit", dict(edit, notes="stale text"))
    assert b.dispatch("project-read", dict(id=doc["id"])) == changed
    other = b.dispatch("project-create", dict(name="Water"))
    with pytest.raises(ValueError, match="already exists"):
        b.dispatch(
            "project-edit", dict(**_rev(other), name=changed["name"], notes="duplicate")
        )
    assert b.dispatch("project-read", dict(id=other["id"])) == other
    assert "notes" not in a.dispatch("projects", {})["items"][0]
    assert not Projects(tmp_path / "elsewhere").dispatch("projects", {})["items"]


@pytest.mark.parametrize(
    "bad", ["", "  ", "Hi\nthere", "a" * 81, "a\0", "a\u202e", None, False]
)
def test_bad_names_have_no_side_effect(tmp_path: Path, bad: object) -> None:
    book = Projects(tmp_path)
    with pytest.raises(ValueError):
        book.dispatch("project-create", dict(name=bad))
    assert not book.path.exists()


def test_reject_bad_revision_or_browser_path(tmp_path: Path) -> None:
    s = Session(tmp_path, None, True)
    p = s.dispatch("project-create", dict(name="Water"))
    for data in [
        dict(**_rev(p), notes="x" * 4001, name="ok"),
        dict(id=p["id"], revision=True, name="x", notes=""),
        dict(**_rev(p), name="abc", notes="y", path="/tmp/elsewhere"),
        dict(id="../test", revision=1),
    ]:
        with pytest.raises(ValueError):
            s.dispatch("project-edit", data)
    for action, data in [
        ("project-read", dict(id=p["id"], path="other")),
        ("project-link", dict(**_rev(p), run="../invalid")),
        ("project-add", dict(**_rev(p), key="missing", seed=42, geometry="unknown")),
    ]:
        with pytest.raises(ValueError):
            s.dispatch(action, data)
    assert s.dispatch("project-read", dict(id=p["id"])) == p


def test_database_corruption_isolated_and_symlink_refusal(tmp_path: Path) -> None:
    book = Projects(tmp_path)
    a = book.dispatch("project-create", dict(name="A"))
    b = book.dispatch("project-create", dict(name="B"))
    conn = sqlite3.connect(book.path)
    with conn:
        conn.execute("UPDATE projects SET digest='changed' WHERE id=?", (a["id"],))
    conn.close()
    with pytest.raises(ValueError, match="validation"):
        book.dispatch("project-read", dict(id=a["id"]))
    assert book.dispatch("project-read", dict(id=b["id"])) == b
    assert book.dispatch("projects", {})["skipped"] == 1
    other = Projects(tmp_path / "other")
    other.root.mkdir()
    try:
        other.path.symlink_to(book.path)
    except OSError:
        pytest.skip("Symlink creation unavailable")
    with pytest.raises(ValueError, match="regular"):
        other.dispatch("projects", {})


def test_two_seeds_one_cid_across_restart_and_detach(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    s = Session(tmp_path, None, True)
    first = s.dispatch("project-create", dict(name="Conformers"))
    other = s.dispatch("project-create", dict(name="Different study"))
    with patch(_DOWNLOAD) as network, patch.object(Plan, "execute") as launch:
        a = _pin(s, first, "2519", 42)
        with pytest.raises(ValueError, match="Already"):
            _pin(s, a, "2519", 42)
        with pytest.raises(ValueError, match="Geometry changed"):
            s.dispatch(
                "project-add",
                dict(
                    **_rev(a),
                    key="2519",
                    seed=43,
                    geometry=a["structures"][0]["view"]["sha256"],
                ),
            )
        b = _pin(s, a, "2519", 43)
        assert [x["seed"] for x in b["structures"]] == [43, 42]
        t = Session(tmp_path, None, True)
        doc = t.dispatch("project-read", dict(id=b["id"]))
        entry = doc["structures"][1]
        assert entry["unit"] == "nm"
        item = entry["id"]
        card = t.dispatch("project-view", dict(**_rev(doc), item=item))
        restored = t.dispatch("view", dict(key=card["key"], seed=42))
        assert json.loads(json.dumps(restored)) == entry["view"]
        assert card["cid"] == 2519
        with pytest.raises(ValueError, match="not in this project"):
            t.dispatch("project-view", dict(**_rev(other), item=item))
        changed = t.dispatch(
            "project-remove", dict(**_rev(doc), group="structures", item=item)
        )
        assert len(changed["structures"]) == 1
        assert t.dispatch("view", dict(key=card["key"], seed=42)) == restored
        launch.assert_not_called()
        network.assert_not_called()


def test_local_coordinates_and_edits_preserve_provenance(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    s = Session(tmp_path, None, True)
    raw = b"3\nlocal\nO 0 0 0\nH 0.96 0 0\nH -0.21 0.95 0\n"
    key = s.dispatch(
        "import", dict(unit="angstrom", content=base64.b64encode(raw).decode())
    )["key"]
    doc = s.dispatch("project-create", dict(name="Geometry"))
    before = _pin(s, doc, key, None)
    view = before["structures"][0]["view"]
    assert view["points"][1][0] == pytest.approx(0.096)
    after = s.dispatch(
        "edit", dict(key=key, geometry=view["sha256"], atom=2, point_nm=[0.1, 0, 0])
    )
    saved = _pin(s, before, after["key"], None)
    t = Session(tmp_path, None, True)
    for entry in saved["structures"]:
        card = t.dispatch("project-view", dict(**_rev(saved), item=entry["id"]))
        result = t.dispatch("view", dict(key=card["key"]))
        assert card["local"] and card["cid"] is None
        assert result["receipt"]["file_sha256"] == hashlib.sha256(raw).hexdigest()
        assert result["sha256"] == entry["view"]["sha256"]
    assert (
        saved["structures"][0]["view"]["receipt"]["edits"][0]["parent_sha256"]
        == view["sha256"]
    )


def test_cached_search_is_verified_offline(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    cache = tmp_path / "cache"
    records, index = example(702).assets
    with patch(_DOWNLOAD, side_effect=[(index.data, None), (records.data, None)]):
        Ligand.search(smiles="OCC", cache_dir=cache)
    with patch(_DOWNLOAD) as network:
        s = Session(tmp_path, cache, True)
        hit = s.dispatch("search", dict(mode="smiles", query="OCC", page=1))["rows"][0]
        doc = s.dispatch("project-create", dict(name="Search"))
        saved = _pin(s, doc, hit["key"], 42)
        item = dict(**_rev(saved), item=saved["structures"][0]["id"])
        t = Session(tmp_path, cache, False)
        card = t.dispatch("project-view", item)
        assert card["cid"] == 702
        assert (
            t.dispatch("view", dict(key=card["key"], seed=42))["receipt"]["query"] == "OCC"
        )
        with pytest.raises(ValueError, match="Offline"):
            Session(tmp_path, tmp_path / "empty", False).dispatch("project-view", item)
        network.assert_not_called()


def test_real_study_link_rechecks_and_never_reruns(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    pytest.importorskip("pyscf")
    if providers()["PySCF"]["reason"]:
        pytest.skip("Optional PySCF profile unavailable")
    s = Session(tmp_path, None, True)
    review = s.dispatch("review-water", dict(basis="STO-3G"))
    run = s.dispatch(
        "run", dict(ticket=review["ticket"], geometry=review["geometry"]["sha256"])
    )["id"]
    result = s.runs[run].result(timeout=180)
    s.pool.shutdown()
    doc = s.dispatch("project-create", dict(name="Vibrations"))
    other = s.dispatch("project-create", dict(name="Other"))
    link = s.dispatch("project-link", dict(**_rev(doc), run=run))
    t = Session(tmp_path, None, True)
    with patch.object(Plan, "execute") as launch:
        opened = t.dispatch("project-result", dict(**_rev(link), run=run))
        assert opened == json.loads(json.dumps(result))
        with pytest.raises(ValueError, match="not in this project"):
            t.dispatch("project-result", dict(**_rev(other), run=run))
        with pytest.raises(ValueError, match="Already"):
            t.dispatch("project-link", dict(**_rev(link), run=run))
        folder = tmp_path / run
        result["results"]["energy"] += 1
        save_result(folder, result)
        with pytest.raises(ValueError, match="changed after linking"):
            t.dispatch("project-result", dict(**_rev(link), run=run))
        detached = t.dispatch("project-remove", dict(**_rev(link), group="runs", item=run))
        assert not detached["runs"] and (folder / "result.json").exists()
        launch.assert_not_called()
