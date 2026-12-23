"""One Ar profile with native GROMACS processed control checks."""

import hashlib
import json
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    GROMACS,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    Simulation,
    System,
    Thermostat,
    e,
    fs,
    g_per_mol,
    nm,
    ps,
)
from kidepolku.gromacs import _processed


def argon_bath() -> Simulation:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    return Simulation(
        System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        NVT(85 * K, Thermostat(100 * fs)),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )


def test_real_bath(tmp_path: Path) -> None:
    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    folder = GROMACS(directory=tmp_path).prepare_v_rescale(argon_bath(), 20, group="System")
    info = json.loads((folder / "provenance.json").read_text())
    assert info["degrees_of_freedom"] == 645
    assert info["inputs"]["ensemble"]["name"] == "NVT"
    assert not (folder / "run.trr").exists()
    assert (
        info["sha256"]["run.tpr"]
        == hashlib.sha256((folder / "run.tpr").read_bytes()).hexdigest()
    )
    _processed(
        folder,
        {
            "tcoupl": "v-rescale",
            "tau-t": "0.1",
            "ref-t": "85",
            "tc-grps": "System",
            "pcoupl": "no",
            "ld-seed": "42",
        },
        645,
    )


def test_wrong_profile(tmp_path: Path) -> None:
    sim = argon_bath()
    for ensemble, group in (
        (NVT(85 * K), "System"),
        (NVT(85 * K, Thermostat(1 * ps)), "Ar"),
        (NVT(85 * K, Thermostat(1 * nm)), "System"),
    ):
        with pytest.raises(ValueError):
            GROMACS(directory=tmp_path).prepare_v_rescale(
                replace(sim, ensemble=ensemble), 20, group=group
            )
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "line",
    [
        "tcoupl = berendsen",
        "tcoupl = no",
        "tcoupl = v-rescale\ntcoupl = no",
        "tcoupl = v-rescale",
    ],
)
def test_substitution(tmp_path: Path, line: str) -> None:
    (tmp_path / "mdout.mdp").write_text(line)
    (tmp_path / "grompp.txt").write_text(
        "Number of degrees of freedom in T-Coupling group System is 648.00"
    )
    with pytest.raises(ValueError, match="tcoupl|degrees"):
        _processed(tmp_path, {"tcoupl": "v-rescale"}, 645)
