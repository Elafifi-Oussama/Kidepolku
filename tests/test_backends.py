import json
import platform
import shutil
import subprocess
from dataclasses import replace
from datetime import datetime
from pathlib import Path

import pytest

from kidepolku import __version__
from kidepolku.backends import DryRun, Local, Slurm
from kidepolku.ensembles import NPT, Barostat, Thermostat
from kidepolku.molecule import Molecule
from kidepolku.simulation import Simulation
from kidepolku.system import System
from kidepolku.units import K, Quantity, bar, e, nm, ps


def test_local(simulation: Simulation, tmp_path: Path) -> None:
    plan = simulation.run(100)
    assert isinstance(plan, DryRun) and isinstance(plan.backend, Local)
    assert plan.script is None and plan.report.ok
    with pytest.raises(ValueError, match="no batch"):
        plan.write_script(tmp_path / "job.sbatch")
    record = json.loads(plan.export_provenance(tmp_path / "test.json").read_text())
    assert record["backend"] == {"name": "Local"}
    assert record["inputs"]["molecules"][0]["bonds"] == [[0, 1], [0, 2]]
    for steps in (0, -1, True):
        with pytest.raises(ValueError, match="steps"):
            simulation.run(steps)
    with pytest.raises(ValueError, match="timestep"):
        replace(simulation, timestep=1 * nm).run(3, Slurm())


def test_script(simulation: Simulation, tmp_path: Path) -> None:
    plan = simulation.run(100_000, Slurm(4, "02:00:00"))
    path = plan.write_script(tmp_path / "water.sbatch")
    script = path.read_text()
    assert script == plan.script and script.startswith("#!/bin/bash\n#SBATCH")
    for fragment in (
        "--account=project_XXXXXXX",
        "--nodes=4",
        "--time=02:00:00",
        "--partition=large",
        "1 fs",
        "100000",
        "Seed: 42",
        "NVT",
        "300 K",
        "DRY RUN ONLY",
    ):
        assert fragment in script
    assert "sbatch " not in script and "srun " not in script
    assert Slurm().partition == "small"
    assert [line for line in script.splitlines() if line and not line.startswith("#")] == [
        "set -euo pipefail",
        "printf '%s\\n' 'Kidepolku dry run only. No dynamics or submission.'",
    ]
    if shutil.which("bash"):
        subprocess.run(["bash", "-n", str(path)], check=True)


@pytest.mark.parametrize(
    "time",
    ["-1", "00:00:00", "20:60:00", "01:00:60", "1:00:00", "00:10:00\n#bad", "00:10:00\n"],
)
def test_wall_time(time: str) -> None:
    with pytest.raises(ValueError, match="wall time"):
        Slurm(time=time)


@pytest.mark.parametrize("nodes", [0, -1, False])
def test_bad_nodes(nodes: int) -> None:
    with pytest.raises(ValueError, match="nodes"):
        Slurm(nodes=nodes)


class UnusedPotential:
    token = "do-not-serialize"

    def energy(self, system: System) -> Quantity:
        raise AssertionError("potential should not run")

    def forces(self, system: System) -> list[tuple[Quantity, Quantity, Quantity]]:
        raise AssertionError("potential should not run")


def test_provenance(
    simulation: Simulation, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("MY_PASSWORD", "private-test-string")
    xyz = tmp_path / "secret-input-name.xyz"
    xyz.write_text("1\nconfidential comment\nNe 1 2 3\n")
    mol = Molecule.from_file(xyz).with_charges([0 * e])
    sim = replace(
        simulation,
        system=System([mol], simulation.system.box),
        potential=UnusedPotential(),
        ensemble=NPT(300 * K, 1 * bar, Thermostat(1 * ps), Barostat(2 * ps)),
    )
    plan = sim.run(100, Slurm(2, "01:00:00"))
    assert plan.script and "100000 Pa" in plan.script
    text = plan.export_provenance(tmp_path / "plan.json").read_text()
    record = json.loads(text)
    for private in (
        "MY_PASSWORD",
        "private-test-string",
        "confidential",
        "secret-input-name",
        "do-not-serialize",
        str(tmp_path),
    ):
        assert private not in text
    assert record["mode"] == "dry-run" and record["seed"] == 42 and record["steps"] == 100
    assert record["versions"] == {
        "kidepolku": __version__,
        "python": platform.python_version(),
    }
    assert record["platform"]["system"] == platform.system()
    assert len(record["package_source_sha256"]) == 64
    assert record["backend"]["nodes"] == 2 and record["backend"]["time"] == "01:00:00"
    assert datetime.fromisoformat(record["created_at"]) <= datetime.fromisoformat(
        record["exported_at"]
    )
    inputs = record["inputs"]
    assert inputs["ensemble"]["barostat"]["coupling_fs"] == 2000
    assert inputs["ensemble"]["thermostat"]["coupling_fs"] == 1000
    assert inputs["ensemble"]["pressure_Pa"] == 100000
    assert inputs["timestep_fs"] == 1 and inputs["box_nm"] == [3.1] * 3
    assert inputs["molecules"][0]["xyz_sha256"] == mol.source_sha256
    assert inputs["molecules"][0]["atoms"][0] == {
        "symbol": "Ne",
        "position_nm": [0.1, 0.2, 0.3],
        "charge_e": 0,
    }
