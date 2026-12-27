"""The language page of Studio uses the same parser and keeps to its own folder."""

import re
import time
from concurrent.futures import ThreadPoolExecutor
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import pytest

from kidepolku.studio._server import _ASSETS, Session
from kidepolku.study import _KEYS, KINDS, TEMPLATES, words

pytest.importorskip("numpy")
FOLDER = Path(__file__).parents[1] / "src" / "kidepolku" / "studio"
ARGON = """\
study: simulation
ensemble: NVT
temperature: 120 K
time: 0.4 ps
box: 2.4 nm
cutoff: 0.9 nm
rdf: ar.Ar ar.Ar
engine: OpenMM
molecule ar: 150
  atoms: element sigma[nm] epsilon[K]
    Ar 0.3405 119.8
"""


@pytest.fixture
def session(tmp_path: Path) -> Session:
    return Session(tmp_path, None, True)


def test_every_word_is_explained_in_both_languages() -> None:
    found = words()
    for kind, keys in _KEYS.items():
        for key in keys:
            if key == "seed" and kind in ("energy", "optimize", "frequencies", "infrared"):
                continue  # Accepted by the parser only to be refused with a reason.
            row = found[key]
            assert row["kinds"] == ["*"] or kind in row["kinds"], (kind, key)
    for word, row in found.items():
        assert row["en"] and row["example"], word
        assert re.search("[\u0600-\u06ff]", row["ar"]), word
        assert row["kinds"] == ["*"] or set(row["kinds"]) <= set(KINDS), word


def test_options_and_check(session: Session) -> None:
    data = session.dispatch("language-options", {})
    assert set(data["templates"]) == set(TEMPLATES)
    review = session.dispatch("language-check", {"text": ARGON.replace("OpenMM", "LAMMPS")})
    assert {f["severity"] for f in review["findings"]} <= {"ok", "warning"}
    assert "mixing: Lorentz-Berthelot" in review["text"]
    with pytest.raises(ValueError, match="Line 11"):
        session.dispatch("language-check", {"text": ARGON.replace(" 119.8", "")})
    for bad in ({}, {"text": 3}, {"text": ""}, {"text": "x" * 70000}):
        with pytest.raises(ValueError):
            session.dispatch("language-check", bad)
    with pytest.raises(ValueError, match="offline"):
        session.dispatch("language-check", {"text": TEMPLATES["solution"]})


def test_translation_is_shown_without_running(session: Session, tmp_path: Path) -> None:
    data = session.dispatch("language-translate", {"text": ARGON, "engine": "GROMACS"})
    assert {f["name"] for f in data["files"]} >= {"system.top", "system.gro"}
    assert any(e["word"] == "cutoff" and "0.9" in e["native"] for e in data["ledger"])
    assert not (tmp_path / "studies").exists()
    with pytest.raises(ValueError, match="v-rescale"):
        text = ARGON + "thermostat: v-rescale\n"
        session.dispatch("language-translate", {"text": text, "engine": "OpenMM"})


@pytest.mark.parametrize(
    "line",
    [
        "coordinates: /etc/hostname.xyz",
        "coordinates: ../secret.xyz",
        "coordinates: \\\\server\\share\\x.xyz",
        "coordinates: missing.xyz",
    ],
)
def test_only_uploaded_files_are_read(session: Session, line: str, tmp_path: Path) -> None:
    (tmp_path / "studies" / "files").mkdir(parents=True)
    (tmp_path / "studies" / "secret.xyz").write_text("1\n\nAr 0 0 0\n")
    with pytest.raises(ValueError, match="Add file|Network paths"):
        session.dispatch("language-check", {"text": f"{line}\n{ARGON}"})


def test_files_in_blocks_and_basis_sets_are_guarded(session: Session) -> None:
    text = (
        "study: energy\nmethod: RHF\nbasis: /tmp/x.nw\ngeometry: nm\n  H 0 0 0\n"
        "  H 0 0 0.074\n"
    )
    with pytest.raises(ValueError, match="Add file"):
        session.dispatch("language-check", {"text": text})
    named = text.replace("basis: /tmp/x.nw", "basis: h.nw")
    basis = "basis x spherical\nH S\n 1.2 1\nH S\n 0.2 1\nend\n"
    session.dispatch("language-file", {"name": "h.nw", "text": basis})
    session.dispatch("language-file", {"name": "h.nw", "text": basis})
    with pytest.raises(ValueError, match="other content"):
        session.dispatch("language-file", {"name": "h.nw", "text": basis + "#\n"})
    shown = session.dispatch("language-translate", {"text": named, "engine": "NWChem"})
    assert "4 functions" in str(shown["ledger"])
    for name in ("../h.nw", "run.py", ".nw", "a/b.xyz", "x" * 90 + ".xyz"):
        with pytest.raises(ValueError, match="simple file name"):
            session.dispatch("language-file", {"name": name, "text": "1"})
    block = "study: simulation\nmolecule a: 2\n  file: ../../x.sdf\n"
    with pytest.raises(ValueError, match="Add file"):
        session.dispatch("language-check", {"text": block})


@pytest.mark.skipif(not find_spec("openmm"), reason="openmm")
def test_run_and_reopen(session: Session) -> None:
    review = session.dispatch("language-check", {"text": ARGON})
    job = session.dispatch("language-run", {"ticket": review["ticket"]})
    with pytest.raises(ValueError, match="Check this study again|Another local run"):
        session.dispatch("language-run", {"ticket": review["ticket"]})
    data: dict[str, Any] = {"running": True}
    while data.get("running"):
        time.sleep(0.2)
        data = session.dispatch("language-result", job)
    assert data["results"][0]["engine"] == "OpenMM"
    assert all(c["ok"] for c in data["checks"]["OpenMM"])
    plot = data["plots"]["OpenMM"]
    assert plot["rdf"]["r"] and len(plot["series"]["columns"]["time_ps"]) > 5
    saved = session.dispatch("language-options", {})["saved"]
    assert saved == [dict(id="001", title="simulation, ar, OpenMM")]
    assert session.dispatch("language-open", {"id": "001"})["text"] == data["text"]
    for bad in ("../001", "files", 1, "002"):
        with pytest.raises(ValueError):
            session.dispatch("language-open", {"id": bad})
    session.pool.shutdown()


@pytest.mark.skipif(not find_spec("pyscf"), reason="pyscf")
def test_molecular_study_from_the_page(session: Session) -> None:
    text = "study: energy\nsmiles: O\nmethod: B3LYP\nbasis: 6-31G*\nengine: PySCF\n"
    pytest.importorskip("rdkit")
    review = session.dispatch("language-check", {"text": text})
    job = session.dispatch("language-run", {"ticket": review["ticket"]})
    data: dict[str, Any] = {"running": True}
    while data.get("running"):
        time.sleep(0.2)
        data = session.dispatch("language-result", job)
    (result,) = data["results"]
    assert result["values"][0]["name"] == "total energy"
    assert data["plots"] == {} and data["checks"] == {}
    session.pool.shutdown()


def test_older_fluid_page_still_writes_a_fluid_study(session: Session) -> None:
    settings = dict(
        substance="argon", density="1.35 g/cm3", temperature="85 K", time="1 ps"
    )
    review = session.fluids.dispatch(
        "fluid-review", {"words": settings | {"engine": "OpenMM"}}, ThreadPoolExecutor(1)
    )
    assert review["text"].startswith("substance: argon") or "study: fluid" in review["text"]


def test_arabic_covers_the_language_page_and_the_frame() -> None:
    script = (FOLDER / "arabic.js").read_text(encoding="utf-8")
    known = set(re.findall(r'"((?:[^"\\]|\\.)*)": "[^"]*[\u0600-\u06ff]', script))
    page = (FOLDER / "language.js").read_text(encoding="utf-8")
    used = set(re.findall(r'say\("\w+", "([^"]+)"', page))
    used |= set(re.findall(r'(?<![\w.])(?:t|btn)\("([^"]+)"', page))
    assert len(used) > 50
    assert not {u for u in used if u not in known and u != "\\n"}, used - known
    frame = (FOLDER / "index.html").read_text(encoding="utf-8")
    texts = {x.strip() for x in re.findall(r">([^<>]+)<", frame)}
    same = {"Kidepolku", "NVT", "NPT", "SMILES", "Gasteiger", "AM1-BCC", "xTB"}
    left = {
        x
        for x in texts - known - same
        if re.search("[A-Za-z]{3}", x) and "Kidepolku Studio" not in x
    }
    assert not left, left
    for name in ("/language.js", "/arabic.js"):
        assert name in _ASSETS and f'src="{name[1:]}"' in frame


@pytest.mark.parametrize(
    "name", ["home.js", "databases.js", "results.js", "simulate.js", "boxview.js"]
)
def test_arabic_covers_the_pages_of_the_header(name: str) -> None:
    """Every sentence with a space, wherever the page writes it, has a translation."""
    text = r'"((?:[^"\\]|\\.)*)"'
    script = (FOLDER / "arabic.js").read_text(encoding="utf-8")
    known = set(re.findall(text + r': "[^"]*[\u0600-\u06ff]', script))
    page = (FOLDER / name).read_text(encoding="utf-8")
    page = re.sub(r"(?m)^\s*//.*$", "", page)
    # Names of databases. The two last words of the first line are never shown.
    kept = {"AlphaFold DB", "RCSB PDB", "Empty structure", "Preview size limit"}
    kept |= {"UniProtKB · parent entries", "PubChem, UniProt and PDBe"}
    used = {x for x in re.findall(text, page) if re.match(r"[A-Z][^.<]*[a-z] [\w(]", x)}
    left = {x for x in used - known - kept if not x.endswith(" ")}
    assert not left, left


def test_the_motion_of_a_protein_is_shown_if_the_engine_wrote_it(tmp_path: Path) -> None:
    folder = tmp_path / "studies" / "001"
    (folder / "OpenMM").mkdir(parents=True)
    (folder / "request.study").write_text("study: simulation\n")
    (folder / "results.json").write_text('{"results": [{"engine": "OpenMM"}]}')
    session = Session(tmp_path, None, True)
    data = session.dispatch("language-open", {"id": "001"})
    assert data["solutes"] == {} and data["start"] is None
    (folder / "OpenMM" / "solute.csv").write_text(
        "stage,step,time_ps,rmsd_nm,gyration_nm\n"
        "warm,0,0,0,1.17\nwarm,50,0.1,0.02,1.18\nrun,0,0,0.02,1.18\nrun,50,0.1,0.04,1.19\n"
    )
    row = "{:6}{:5d} {:4} {:3} {}{:4d}    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00           {}\n"
    (folder / "OpenMM" / "start.pdb").write_text(
        "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1           1\n"
        + row.format("ATOM", 1, " CA ", "MET", "A", 1, 1.0, 2.0, 3.0, "C")
        + row.format("HETATM", 2, " O  ", "HOH", "B", 1, 9.0, 2.0, 3.0, "O")
        + row.format("ATOM", 3, " OW ", "SOL", "B", 2, 9.0, 8.0, 3.0, "O")
        + "CONECT    1    3\nEND\n"
    )
    data = session.dispatch("language-open", {"id": "001"})
    motion = data["solutes"]["OpenMM"]
    assert motion["columns"]["rmsd_nm"] == [0, 0.02, 0.02, 0.04]
    assert motion["columns"]["time_ps"] == [0, 0.1, 0.1, 0.2]
    # Water is counted and left out. It would only hide the ribbon.
    assert data["start"]["engine"] == "OpenMM" and data["start"]["water"] == 2
    assert "MET A" in data["start"]["text"] and "HOH" not in data["start"]["text"]
    session.pool.shutdown()
