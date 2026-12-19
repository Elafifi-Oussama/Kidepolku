import json
import subprocess
import sys
from pathlib import Path

from kidepolku import __version__

EXAMPLE = Path(__file__).parents[1] / "examples" / "water_check.py"


def test_version_and_example(tmp_path: Path) -> None:
    assert (
        subprocess.check_output(["kidepolku", "--version"], text=True).strip()
        == f"kidepolku {__version__}"
    )
    output = subprocess.check_output(
        ["kidepolku", "check", str(EXAMPLE)], text=True, cwd=tmp_path
    )
    assert "overlap" in output and "Evidence links" in output
    folder = tmp_path / "water-output"
    assert not folder.exists()
    log = subprocess.check_output([sys.executable, str(EXAMPLE)], text=True, cwd=tmp_path)
    assert "33.567" in log and "no job was submitted" in log
    assert (folder / "water.sbatch").read_text() in log
    assert "## Claims" in (folder / "draft.md").read_text()
    record = json.loads((folder / "provenance.json").read_text())
    assert len(record["inputs"]["molecules"]) == 1000 and record["steps"] == 100000


def test_cli_failures(tmp_path: Path) -> None:
    job = tmp_path / "job.py"
    args = ["kidepolku", "check", str(job)]
    assert subprocess.run(args, capture_output=True).returncode == 2
    job.write_text("x = 3\n")
    missing = subprocess.run(args, capture_output=True, text=True)
    assert missing.returncode == 2 and "module-level" in missing.stderr
    job.write_text(
        "from kidepolku import *\n"
        "system = System([Molecule.water()], Box.cubic(2*nm))\n"
        "simulation = Simulation(system, NVT(), 10*fs)\n"
    )
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 1 and "Missing temperature" in result.stdout
    assert "seed.missing" in result.stdout and "timestep.large" in result.stdout
