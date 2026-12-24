"""Preparation, environment and provider are separate, reviewable decisions."""

import json
import math
import shutil
from collections.abc import Iterator
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import XTB, Atom, Molecule, Substance, TBLite, kJ_per_mol, nm
from kidepolku.studio import example
from kidepolku.studio._science import Data
from kidepolku.studio._server import Session
from kidepolku.xtb import ALPB_CONTROL, ALPB_SOLVENTS, _check_environment

_NATIVE = pytest.mark.skipif(not shutil.which("xtb"), reason="Native xTB not installed")
_POINT = dict(kind="point", engine="XTB", method="GFN2-xTB", basis=None, seed=42)
_WATER = dict(
    kind="water",
    temperature=300,
    duration=0.1,
    pressure=None,
    charges="Gasteiger",
    seed=42,
    concentration=0.1,
    salt=0,
)


@pytest.fixture
def session(tmp_path: Path) -> Iterator[Session]:
    pytest.importorskip("rdkit")
    s = Session(tmp_path / "runs", tmp_path / "cache", True)
    try:
        yield s
    finally:
        s.pool.shutdown()


def test_vacuum_unchanged_and_implicit_study_fingerprint(tmp_path: Path) -> None:
    gas = Substance("water").quantum(method="GFN2-xTB", charge=0, multiplicity=1)
    original = gas.fingerprint
    liquid = gas.in_solvent("DMSO")
    assert gas.solvent is None and gas.fingerprint == original
    assert "--alpb" not in XTB().command(gas)
    assert liquid.molecule == gas.molecule
    assert (
        len({gas.fingerprint, liquid.fingerprint, gas.in_solvent("water").fingerprint}) == 3
    )
    assert liquid.parameters["solvent_model"] == "ALPB"
    assert liquid.parameters["solvent_temperature_K"] == 298.15
    for limit in (None, 200):
        assert XTB().command(liquid, max_steps=limit)[-4:] == (
            "--alpb",
            "dmso",
            "--input",
            "solvation.inp",
        )
    with patch("subprocess.run") as launch:
        for name in ["", "water --opt", "ether", "implicit", "water\n"]:
            with pytest.raises(ValueError, match="ALPB"):
                gas.in_solvent(name)
        with pytest.raises(ValueError, match="ALPB"):
            replace(liquid, method="GFN1-xTB")
        with pytest.raises(ValueError, match="neutral"):
            replace(liquid, charge=1)
        with pytest.raises(ValueError, match="ALPB"):
            liquid.run(backend=TBLite(directory=tmp_path / "bad"))
        with pytest.raises(ValueError, match="ALPB"):
            liquid.optimize(backend=TBLite(directory=tmp_path / "bad"))
        launch.assert_not_called()
    assert not list(tmp_path.iterdir())


# Selected native xTB 6.7.1 solvent settings. An echoed argument is not evidence.
_NATIVE_SETTINGS = """* Solvation model:               ALPB
        Solvent                        water
        Parameter file                 internal GFN2-xTB/ALPB
        Reference state                gsolv [1 M gas/solution]
        Temperature                        2.9815E+02 K
        Grid points                              5810 per atom
          :  GBSA solvation                   true          :
"""


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("Solvation model:", "Ignored:"),
        ("water", "ethanol"),
        ("ALPB", "GBSA"),
        ("5810", "230"),
        ("2.9815", "3.1000"),
        ("gsolv", "bar1M"),
        ("true", "false"),
        ("internal", "unknown"),
        ("* Solvation", "[WARNING]\n* Solvation"),
    ],
)
def test_require_native_solvent_evidence(old: str, new: str) -> None:
    gas = Substance("water").quantum(method="GFN2-xTB", charge=0, multiplicity=1)
    liquid = gas.in_solvent("water")
    _check_environment(liquid, _NATIVE_SETTINGS)
    with pytest.raises(ValueError, match="Unexpected solvent"):
        _check_environment(gas, _NATIVE_SETTINGS)
    with pytest.raises(ValueError, match="ALPB"):
        _check_environment(
            liquid, "xtb coord --alpb water\n" + _NATIVE_SETTINGS.replace(old, new)
        )


def test_preopt_restores_the_original_and_survives_projects(session: Session) -> None:
    data = dict(key="702", seed=42)
    original = session.dispatch("view", data)
    pre = dict(data, pre_optimize="MMFF94")
    g = session.dispatch("view", pre)
    assert g["symbols"] == original["symbols"] and g["bonds"] == original["bonds"]
    assert g["sha256"] != original["sha256"]
    assert session.dispatch("view", data) == original
    assert "MMFF94" in g["source"]
    args = dict(pre, geometry=g["sha256"])
    options = session.dispatch("options", dict(args, task="point", solvent="water"))
    assert [o["engine"] for o in options["options"]] == ["XTB"]
    p = session.dispatch("project-create", dict(name="Setup"))
    p = session.dispatch("project-add", dict(args, id=p["id"], revision=p["revision"]))
    entry = p["structures"][0]
    assert entry["view"]["pre_optimize"] == "MMFF94"
    card = session.dispatch(
        "project-view", dict(id=p["id"], revision=p["revision"], item=entry["id"])
    )
    assert session.dispatch("view", dict(pre, key=card["key"])) == g
    with pytest.raises(ValueError, match="Geometry mismatch"):
        session.dispatch(
            "review", dict(key="702", cid=702, geometry=g["sha256"], settings=_POINT)
        )
    assert not session.runs


@pytest.mark.parametrize("prep", [None, "MMFF94"])
@pytest.mark.parametrize("engine", ["OpenMM", "GROMACS", "XTB"])
def test_explicit_and_implicit_setup(
    session: Session, engine: str, prep: str | None
) -> None:
    fields = dict(pre_optimize=prep) if prep else {}
    view = session.dispatch("view", dict(key="702", seed=42, **fields))
    settings: Data = (
        dict(_POINT, solvent="water") if engine == "XTB" else dict(_WATER, engine=engine)
    )
    settings.update(fields)
    plan = session.dispatch(
        "review", dict(key="702", cid=702, settings=settings, geometry=view["sha256"])
    )
    assert plan["geometry"]["sha256"] == view["sha256"]
    assert ("pre_optimize='MMFF94'" in plan["code"]) == bool(prep)
    if engine == "XTB":
        assert "study.in_solvent('water')" in plan["code"]
        assert plan["solvation"]["control"] == ALPB_CONTROL
        assert "--alpb" in plan["solvation"]["gradient"]
    else:
        assert "compound.dissolve" in plan["code"] and "solvation" not in plan
        sol = session.pending[plan["ticket"]].study
        assert sol.parameters["water_model"] == "rigid TIP3P"
        assert ("MMFF94" in str(sol.parameters["geometry"])) == bool(prep)
    assert not session.runs


@pytest.mark.parametrize(
    "settings",
    [
        dict(_POINT, solvent="unknown"),
        dict(_POINT, solvent=None),
        dict(_POINT, solvent="water", engine="TBLite"),
        dict(_POINT, solvent="water", kind="infrared"),
        dict(_POINT, pre_optimize="guess"),
        dict(_WATER, engine="OpenMM", solvent="water"),
    ],
)
def test_no_fallback_or_mixed_settings(session: Session, settings: Data) -> None:
    view = session.dispatch("view", dict(key="702", seed=42))
    with pytest.raises(ValueError):
        session.dispatch(
            "review", dict(key="702", cid=702, settings=settings, geometry=view["sha256"])
        )
    assert not session.pending and not session.runs


@_NATIVE
@pytest.mark.parametrize("solvent", list(ALPB_SOLVENTS))
def test_native_acetone_solvent_force(tmp_path: Path, solvent: str) -> None:
    pytest.importorskip("rdkit")
    q = (
        example(cid=180)
        .quantum(confirm_cid=180, seed=42, method="GFN2-xTB", charge=0, multiplicity=1)
        .in_solvent(solvent)
    )
    point = q.run(backend=XTB(directory=tmp_path / "center"))
    assert point.energy_kind == "alpb_total_energy"
    assert (point.directory / "solvation.inp").read_text() == ALPB_CONTROL
    assert "alpb_total_energy" in point.export_csv(tmp_path / "forces.csv").read_text()
    force = point.forces[0][0].to(kJ_per_mol / nm).value
    assert math.hypot(*(sum(f[k].value for f in point.forces) for k in range(3))) < 1e-5

    def energy(delta: float) -> float:
        atoms = list(q.molecule.atoms)
        x, y, z = atoms[0].coordinates_nm()
        atoms[0] = Atom(atoms[0].symbol, ((x + delta) * nm, y * nm, z * nm))
        moved = replace(q, molecule=Molecule(atoms), pubchem=None)
        return (
            moved.run(backend=XTB(directory=tmp_path / str(delta)))
            .energy.to(kJ_per_mol)
            .value
        )

    for h in (1e-5, 2e-6):
        assert abs(force - (energy(-h) - energy(h)) / (2 * h)) < 0.01


@_NATIVE
def test_native_alpb_optimization_and_reload(session: Session) -> None:
    view = session.dispatch("view", dict(key="180", seed=42))
    settings = dict(_POINT, kind="optimize", solvent="water")
    plan = session.dispatch(
        "review", dict(key="180", cid=180, settings=settings, geometry=view["sha256"])
    )
    assert "--alpb" in plan["solvation"]["optimization"]
    run = session.dispatch("run", dict(ticket=plan["ticket"], cid=180))
    session.runs[run["id"]].result()
    result = session.dispatch("reopen", run)
    assert result["settings"] == settings
    assert result["provenance"]["parameters"]["solvent"] == "water"
    assert result["results"]["energy"] < result["results"]["initial"]
    assert result["results"]["energy_kind"] == "alpb_total_energy"
    for stage in ("initial", "optimization", "final"):
        folder = session.root / run["id"] / "engine" / stage
        assert (folder / "solvation.inp").read_text() == ALPB_CONTROL
        args = json.loads((folder / "command.json").read_text())["arguments"]
        assert args[args.index("--alpb") + 1] == "water"
