"""Positive and refusal controls for native peptide preparation and startup."""

import csv
import hashlib
import io
import json
import shutil
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import GROMACS, K, MPa, nm
from kidepolku._gmx_peptide import _minimum, _validate_system
from kidepolku.studio._server import Session

DATA = Path(__file__).parents[1] / "src" / "kidepolku" / "data"
GAG = (DATA / "GAG.pdb").read_bytes()
GKG = (DATA / "GKG.pdb").read_bytes()
OPTIONS: dict[str, Any] = dict(
    padding=1.1 * nm, nacl_pairs=1, temperature=300 * K, steps=100, seed=42
)
REQUEST: dict[str, Any] = dict(
    source="GAG",
    pdb=None,
    padding_nm=1.1,
    nacl_pairs=1,
    temperature_K=300,
    steps=100,
    seed=42,
)
NATIVE = pytest.mark.skipif(not shutil.which("gmx"), reason="Optional GROMACS CLI")


def test_review_offline_and_engine_gate(tmp_path: Path) -> None:
    engine = GROMACS(directory=tmp_path)
    with (
        patch("shutil.which", return_value=None),
        patch("subprocess.run", side_effect=AssertionError),
    ):
        p = engine.peptide_in_water(GAG, **OPTIONS)
        assert p.settings["source_sha256"] == hashlib.sha256(GAG).hexdigest()
        assert p.chain.encode() == GAG and p.heavy_atoms == 14
        assert p.charge_e == 0 and p.sodium == p.chloride == 1
        assert "-ff amber99sb-ildn -water tip3p" in p.commands["pdb"]
        assert "-np 1 -nn 1 -seed 42" in p.commands["ion"]
        assert all("-maxwarn" not in cmd for cmd in p.commands.values())
        assert "gen-seed = 42" in p.files["nvt.mdp"]
        assert "coulombtype = PME" in p.files["min.mdp"]
        assert p.inputs == engine.peptide_in_water(GAG, **OPTIONS).inputs
        with pytest.raises(ValueError, match="Review"):
            p.minimize(reviewed=False)
        with pytest.raises(ValueError, match="PATH"):
            p.minimize(reviewed=True)
        s = Session(tmp_path, None, True)
        page = s.dispatch("peptide-review", REQUEST)
        assert not page["detected"]
        invalid_requests: list[dict[str, Any]] = [
            dict(confirmed=1),
            dict(confirmed=False),
            dict(confirmed=True, steps=80),
        ]
        for invalid in invalid_requests:
            with pytest.raises(ValueError, match="Confirm"):
                s.dispatch("peptide-minimize", dict(ticket=page["ticket"], **invalid))
        valid = dict(ticket=page["ticket"], confirmed=True)
        with pytest.raises(ValueError, match="ticket"):
            s.dispatch("peptide-nvt", valid)
        with pytest.raises(ValueError, match="PATH"):
            s.dispatch("peptide-minimize", valid)
        with pytest.raises(ValueError, match="ticket"):
            s.dispatch("peptide-minimize", valid)
    assert not list(tmp_path.iterdir())


def test_ions_are_counts_and_salt_is_optional() -> None:
    args: dict[str, Any] = OPTIONS | {"nacl_pairs": 0}
    p = GROMACS().peptide_in_water(GAG, **args)
    assert "ion" not in p.commands and "ions.mdp" not in p.files
    assert p.inputs["copies"]["system.gro"] == "wet.gro"
    positive = GROMACS().peptide_in_water(GKG, **args)
    assert (positive.charge_e, positive.sodium, positive.chloride) == (1, 0, 1)
    assert positive.inputs["stdin"]["ion"] == "SOL\n"


@pytest.mark.parametrize(
    "change",
    [
        dict(seed=True),
        dict(seed=0),
        dict(nacl_pairs=-1),
        dict(nacl_pairs=6),
        dict(steps=51),
        dict(steps=1000),
        dict(temperature=300),
        dict(temperature=85 * K),
        dict(padding=1.1 * K),
        dict(padding=0.1 * nm),
    ],
)
def test_bad_physical_settings(change: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        GROMACS().peptide_in_water(GAG, **(OPTIONS | change))


@pytest.mark.parametrize(
    "bad",
    [
        GAG.replace(b"ALA", b"HIS"),
        GAG.replace(b"ALA", b"CYS"),
        GAG.replace(b"1.00  0.00", b"0.50  0.00", 1),
        GAG.replace(b"OXT", b"OXX"),
        GAG.replace(b"CB ", b"CG "),
        GAG.replace(b"END", b"CONECT    1    2\nEND"),
        GAG.replace(b" N\n", b" N1+\n", 1),
        GAG.replace(b"ATOM     14", b"HETATM   14"),
        GAG.replace(b" A   2", b" B   2"),
    ],
)
def test_unresolved_pdb_is_never_built(bad: bytes) -> None:
    assert bad != GAG
    with pytest.raises(ValueError):
        GROMACS().peptide_in_water(bad, **OPTIONS)


@pytest.mark.parametrize(
    "change",
    [
        dict(executable="my-gmx"),
        dict(path="chain.pdb"),
        dict(source="../data/GAG"),
        dict(source="upload", pdb="bad"),
        dict(temperature_K=True),
        dict(padding_nm=float("nan")),
    ],
)
def test_studio_accepts_only_review_fields(tmp_path: Path, change: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        Session(tmp_path, None, True).dispatch("peptide-review", REQUEST | change)


def test_logged_minimum_is_required_even_on_successful_exit(tmp_path: Path) -> None:
    path = tmp_path / "min.log"
    log = """GROMACS version: 2025.2
Steepest Descents converged to Fmax < 500 in 400 steps
Potential Energy  = -4.0231758e+04
Maximum force     =  4.7901575e+02 on atom 25
Finished mdrun on rank 0
"""
    path.write_text(log)
    assert _minimum(path)["max_force_kJ_mol_nm"] == pytest.approx(479.01575)
    for bad in [
        log.replace("converged", "did not converge"),
        log.replace("4.7901575e+02", "500"),
        log.replace("Finished mdrun", "aborted"),
        log + "LINCS WARNING",
        log.replace("-4.0231758e+04", "nan"),
    ]:
        path.write_text(bad)
        with pytest.raises(ValueError):
            _minimum(path)


def test_saved_example_is_distinct_and_physically_consistent(tmp_path: Path) -> None:
    data = Session(tmp_path, None, True).dispatch("peptide-example", {})
    r = data["report"]
    assert data["recorded"] and "ticket" not in data and "folder" not in data
    assert r["settings"] == GROMACS().peptide_in_water(GAG, **OPTIONS).settings
    assert [
        (a["pdb_serial"], a["gro_id"], a["gro_atom"]) for a in r["heavy_atom_map"][-2:]
    ] == [(13, 27, "OC2"), (14, 26, "OC1")]
    assert (
        hashlib.sha256(data["csv"].encode()).hexdigest() == r["files_sha256"]["startup.csv"]
    )
    rows = list(csv.DictReader(io.StringIO(data["csv"])))
    assert len(rows) == r["samples"] == 101
    assert r["system_atoms"] == 27 + 3 * 856 + 2 and r["dof"] == 3 * 2597 - 3 - 13 - 3 * 856
    for i, row in enumerate(rows):
        assert float(row["time_ps"]) == pytest.approx(i / 1000)
        ke = float(row["kinetic_kJ_mol"])
        assert float(row["temperature_K"]) == pytest.approx(
            2 * ke / (5207 * 0.008314462618), rel=2e-6
        )
        assert float(row["total_kJ_mol"]) == pytest.approx(
            ke + float(row["potential_kJ_mol"]), abs=0.006
        )
    assert float(rows[-1]["temperature_K"]) == pytest.approx(204.64850)


@NATIVE
def test_native_studio_review_to_energy(tmp_path: Path) -> None:
    s = Session(tmp_path, None, True)
    p = s.dispatch("peptide-review", REQUEST | dict(source="upload", pdb=GAG.decode()))
    m = s.dispatch("peptide-minimize", dict(ticket=p["ticket"], confirmed=True))
    folder = tmp_path / m["folder"]
    assert not (folder / "nvt.tpr").exists()
    r = m["report"]
    assert (
        r["hydrogens"] == 13
        and r["system_charge_e"] == 0
        and r["max_force_kJ_mol_nm"] < 500
    )
    assert (
        r["waters"] == r["initial_waters"] - 2
        and r["system_atoms"] == 27 + 3 * r["waters"] + 2
    )
    assert r["box_nm"] == pytest.approx(2.9594, abs=0.002)
    assert json.loads((folder / "plan.json").read_text())["files"] == p["files"]
    confirmed = dict(ticket=m["ticket"], confirmed=True)
    data = s.dispatch("peptide-nvt", confirmed)
    assert data["recorded"] is False
    assert data["csv"] == (folder / "startup.csv").read_text()
    assert data["report"]["samples"] == 101 and data["report"]["duration_ps"] == 0.1
    assert (folder / "nvt.xtc").stat().st_size > 0
    with pytest.raises(ValueError, match="ticket"):
        s.dispatch("peptide-nvt", confirmed)
    assert [a["pdb_serial"] for a in r["heavy_atom_map"]] == list(range(1, 15))
    chain = folder / "peptide.gro"
    text = chain.read_text()
    lines = text.splitlines()
    # Make the two terminal O positions indistinguishable after GRO rounding.
    lines[-2] = lines[-2][:20] + lines[-3][20:]
    chain.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="ambiguous GRO match"):
        _validate_system(folder, GROMACS().peptide_in_water(GAG, **OPTIONS))
    chain.write_text(text)
    top = folder / "expanded.top"
    top.write_text(top.read_text().replace("-0.834 ", "-0.734 "))
    with pytest.raises(ValueError, match="charges"):
        _validate_system(folder, GROMACS().peptide_in_water(GAG, **OPTIONS))


@NATIVE
@pytest.mark.parametrize("pdb", [GAG, GKG], ids=["ion-free", "counterion"])
def test_salt_free_run_and_changed_minimum(tmp_path: Path, pdb: bytes) -> None:
    args: dict[str, Any] = OPTIONS | dict(nacl_pairs=0)
    p = GROMACS(directory=tmp_path).peptide_in_water(pdb, **args)
    m = p.minimize(reviewed=True)
    assert m.report["system_charge_e"] == 0
    assert m.report["initial_waters"] - m.report["waters"] == int(pdb == GKG)
    with pytest.raises(ValueError, match="Review"):
        m.start_nvt(reviewed=False)
    gro = tmp_path / "min.gro"
    original = gro.read_bytes()
    gro.write_bytes(original + b"\n")
    with pytest.raises(ValueError, match="changed"):
        m.start_nvt(reviewed=True)
    assert not (tmp_path / "nvt.tpr").exists()
    gro.write_bytes(original)
    run = m.start_nvt(reviewed=True)
    assert len(run.thermo) == 101 and run.thermo[-1].step == 100
    last = (tmp_path / "nvt.xvg").read_text().splitlines()[-1].split()
    assert run.thermo[-1].pressure.to(MPa).value == pytest.approx(float(last[5]) / 10)
    with pytest.raises(ValueError, match="already"):
        m.start_nvt(reviewed=True)
