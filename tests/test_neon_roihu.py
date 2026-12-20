"""Offline checks for the fixed, non-submitting P10 benchmark."""

import hashlib
import json
import os
import runpy
import shutil
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "examples/neon_roihu.sbatch"
api = runpy.run_path(str(SCRIPT.with_suffix(".py")))


def log(ranks: int, steps: int, loop: float) -> str:
    return (
        f"  {ranks} by 1 by 1 MPI processor grid\n"
        f"Loop time of {loop} on {ranks} procs for {steps} steps with 4000 atoms\n"
        "Dangerous builds = 0\n"
    )


def test_timer_checks_actual_mpi_grid() -> None:
    parse = api["loop_seconds"]
    good = log(8, 2000, 4.7).replace("8 by 1 by 1", "2 by 2 by 2")
    assert parse(good, 8, 2000) == 4.7
    for bad in (
        good + good,
        good.replace("2 by", "1 by"),
        good.replace("8 procs", "1 procs"),
        good.replace("4000", "3999"),
        good.replace("2000", "1"),
        good.replace("4.7", "nan"),
        good.replace("= 0", "= 1"),
        "plugin load failed",
    ):
        with pytest.raises(ValueError):
            parse(bad, 8, 2000)


def test_failed_plugin_stops_before_timing(tmp_path: Path) -> None:
    bench = api["benchmark"]
    with patch.dict(os.environ, {"KIDEPOLKU_NEON_PLUGIN": str(tmp_path)}):
        with pytest.raises(RuntimeError, match="STOP at probe"):
            bench(tmp_path / "missing", 8, "unused", False)
    with (
        patch.dict(bench.__globals__, verified_root=lambda _: tmp_path),
        patch.dict(os.environ, {"KIDEPOLKU_NEON_PLUGIN": str(tmp_path)}),
    ):
        with patch(
            "kidepolku.LAMMPS.execute", side_effect=RuntimeError("plugin load failed")
        ) as run:
            with pytest.raises(RuntimeError, match="plugin load failed"):
                bench(tmp_path / "failed", 8, "unused", False)
            assert run.call_count == 1
            assert run.call_args.args[1] == 1
    assert "STOP at probe" in (tmp_path / "failed/FAILED.txt").read_text()
    assert not (tmp_path / "failed/complete").exists()


def test_only_fixed_benchmark_cases(tmp_path: Path) -> None:
    bench = api["benchmark"]
    labels: list[str] = []

    def record(root: Path, label: str, *args: object) -> None:
        labels.append(label)

    with patch.dict(bench.__globals__, verified_root=lambda _: tmp_path, run_case=record):
        bench(tmp_path / "probe", 32, "unused", True)
        assert labels == ["probe"]
        assert not (tmp_path / "probe/complete").exists()
        labels.clear()
        bench(tmp_path / "batch", 64, "unused", False)
        assert labels == ["probe", "M1", "M3"]
        assert (tmp_path / "batch/complete").read_text().strip() == "64"
        with pytest.raises(FileExistsError):
            bench(tmp_path / "batch", 64, "unused", False)
    assert api["STEPS"] == 2000


def job(directory: Path, ranks: int, m3: float) -> Path:
    root = directory / str(ranks)
    root.mkdir()
    (root / "complete").write_text(str(ranks))
    for label, seconds in [("probe", 1.0), ("M1", 100 / ranks), ("M3", m3)]:
        steps = 1 if label == "probe" else 2000
        folder = root / label
        folder.mkdir()
        files = {}
        for name, value in [
            ("in.lammps", label),
            ("system.data", "data"),
            ("log.lammps", log(ranks, steps, seconds)),
        ]:
            (folder / name).write_text(value)
            files[name] = hashlib.sha256(value.encode()).hexdigest()
        row = dict(
            case=label,
            ranks=ranks,
            steps=steps,
            files=files,
            version="fixture",
            initial_pressure_MPa=20,
            initial_pe_kJ_mol=-100,
            loop_s=seconds,
            elapsed_s=seconds + 3,
        )
        (folder / "timing.json").write_text(json.dumps(row))
    return root


def test_cost_includes_one_setup_and_margin(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    cost, longest = api["project"](8, [(10, 13), (100, 103)])
    assert longest == pytest.approx(1.25 * 10003 / 3600)
    assert cost == pytest.approx(8 * 20 * 1.25 * (11000 + 6) / 3600)
    with pytest.raises(ValueError):
        api["project"](8, [(10, 3), (100, 103)])
    base = job(tmp_path, 1, 22000)
    slow = job(tmp_path, 8, 6000)
    fast = job(tmp_path, 64, 350)
    summarize = api["summarize"]
    summarize([fast, base, slow])
    rows = capsys.readouterr().out.splitlines()
    assert rows[1].endswith("HOLD")
    assert rows[2].endswith("HOLD")
    assert rows[3].startswith("64 64.000 62.857") and rows[3].endswith("REVIEW")
    with pytest.raises(ValueError, match="baseline"):
        summarize([fast])
    with pytest.raises(ValueError, match="unique"):
        summarize([base, base])
    (fast / "M3/log.lammps").write_text("truncated")
    with pytest.raises(ValueError, match="Changed file"):
        summarize([base, fast])


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_batch_launch_and_refusal(tmp_path: Path) -> None:
    subprocess.run(["bash", "-n", str(SCRIPT)], check=True)
    for name, body in {
        "module": "exit 0",
        "timeout": 'test "$1 $2" = "--kill-after=30s 600s"\nshift 2\nexec "$@"',
        "srun": 'test "$1 $2" = "--kill-on-bad-exit=1 --ntasks=32"\necho launch >> "$KIDEPOLKU_OUTPUT/calls"\nexit 42',
    }.items():
        stub = tmp_path / name
        stub.write_text("#!/bin/bash\nset -eu\n" + body + "\n")
        stub.chmod(0o700)
    check = tmp_path / "check.py"
    check.write_text("""import sys, subprocess, pathlib
assert sys.argv[1:4] == ['examples/neon_roihu.py','--ranks','32']
folder=pathlib.Path(sys.argv[5])/'probe'
folder.mkdir(parents=True)
assert subprocess.run([sys.argv[7]],cwd=folder).returncode==42
""")
    wrapper = tmp_path / "test-driver"
    wrapper.write_text(f'#!/bin/bash\nexec "{sys.executable}" "{check}" "${{@:2}}"\n')
    wrapper.chmod(0o700)
    env = dict(
        os.environ,
        PATH=str(tmp_path) + ":" + os.environ["PATH"],
        SLURM_SUBMIT_DIR=str(ROOT),
        SLURM_NTASKS="32",
        SLURM_JOB_ID="stub",
        KIDEPOLKU_PYTHON=str(wrapper),
        KIDEPOLKU_LMP="/unused",
        KIDEPOLKU_NEON_PLUGIN=str(tmp_path),
        KIDEPOLKU_OUTPUT=str(tmp_path),
    )
    subprocess.run(["bash", str(SCRIPT)], env=env, check=True)
    assert subprocess.run(["bash", str(SCRIPT), "--full-task"], env=env).returncode == 2
    env["SLURM_NTASKS"] = "96"
    assert subprocess.run(["bash", str(SCRIPT)], env=env).returncode == 2
    assert (tmp_path / "calls").read_text() == "launch\n"
