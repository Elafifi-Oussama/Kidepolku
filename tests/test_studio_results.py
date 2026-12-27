"""One list joins simulations, simple fluids and single calculations."""

import json
import os
from pathlib import Path

from test_studio_history import _ID, _saved

from kidepolku.studio._results import listing
from kidepolku.studio._server import Session

_PROTEIN = """\
temperature: 300 K
study: simulation
engine: all

molecule protein: 1
  file: 1UBQ.prepared.pdb
  forcefield: ff14SB

molecule chloride: 12
  model: Cl-

molecule water: 5120
  model: TIP3P
"""


def _study(root: Path, name: str, text: str, engines: list[str], when: int) -> Path:
    folder = root / name
    folder.mkdir(parents=True)
    (folder / "request.study").write_text(text, encoding="utf-8")
    record = folder / "results.json"
    record.write_text(json.dumps(dict(results=[dict(engine=e) for e in engines])))
    os.utime(record, (when, when))
    return folder


def test_an_empty_folder_is_not_created(tmp_path: Path) -> None:
    root = tmp_path / "out"
    assert listing(root) == dict(rows=[], skipped=0)
    assert not root.exists()


def test_every_route_is_in_one_list_with_the_newest_first(tmp_path: Path) -> None:
    _study(tmp_path / "studies", "001", _PROTEIN, ["OpenMM", "GROMACS"], 1_000)
    named = "# Aspirin in water\n" + _PROTEIN
    _study(tmp_path / "studies", "002", named, ["LAMMPS"], 3_000)
    energy = "study: energy\nsmiles: O\nmethod: RHF\n"
    _study(tmp_path / "studies", "003", energy, ["PySCF"], 500)
    fluid = "study: fluid\nsubstance: argon\nensemble: NVT\ntemperature: 85 K\n"
    _study(tmp_path / "fluids", "001", fluid, ["OpenMM"], 2_000)
    _saved(tmp_path)
    found = listing(tmp_path)
    assert found["skipped"] == 0
    keys = {"id", "route", "kind", "title", "date", "engines", "state"}
    assert all(set(row) == keys for row in found["rows"])
    shown = [(r["route"], r["id"], r["kind"], r["title"]) for r in found["rows"]]
    assert shown == [
        ("run", _ID, "point", "Test only"),
        ("study", "002", "simulation", "Aspirin in water"),
        ("fluid", "001", "fluid", "argon, 85 K, NVT"),
        ("study", "001", "simulation", "1UBQ + 12 chloride + 5120 water"),
        ("study", "003", "energy", "O"),
    ]
    assert found["rows"][3]["engines"] == ["OpenMM", "GROMACS"]
    assert found["rows"][0]["engines"] == ["PySCF"]
    assert found["rows"][1]["date"] == "1970-01-01T00:50:00+00:00"
    assert {r["state"] for r in found["rows"]} == {"saved"}


def test_unreadable_results_are_counted_and_not_hidden(tmp_path: Path) -> None:
    folder = _study(tmp_path / "studies", "001", _PROTEIN, ["OpenMM"], 1)
    (folder / "results.json").write_text("{")
    _study(tmp_path / "studies", "002", "", ["OpenMM"], 2)
    (tmp_path / "studies" / "002" / "request.study").unlink()
    # A run without a result may still be going on, and other folders are not studies.
    (tmp_path / "studies" / "003").mkdir()
    (tmp_path / "studies" / "files").mkdir()
    # An older single calculation has no index. It stays in the list.
    _saved(tmp_path, indexed=False)
    found = listing(tmp_path)
    assert found["skipped"] == 2
    assert [r["state"] for r in found["rows"]] == ["legacy"]


def test_links_are_never_followed(tmp_path: Path) -> None:
    outside = _study(tmp_path / "elsewhere", "001", _PROTEIN, ["OpenMM"], 1)
    root = tmp_path / "out"
    (root / "studies").mkdir(parents=True)
    try:
        (root / "studies" / "001").symlink_to(outside, target_is_directory=True)
    except OSError:
        return  # Windows without the right to make links.
    assert listing(root)["rows"] == []


def test_the_page_reads_the_same_list(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    _study(tmp_path / "studies", "001", _PROTEIN, ["OpenMM"], 1_000)
    assert session.dispatch("results", {}) == listing(tmp_path)
    saved = session.dispatch("language-options", {})["saved"]
    assert [s["id"] for s in saved] == ["001"]
    session.pool.shutdown()
