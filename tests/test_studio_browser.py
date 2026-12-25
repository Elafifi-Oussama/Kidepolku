"""Run the browser checks where Node and Playwright are installed."""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPTS = sorted(Path(__file__).parent.glob("studio_*.cjs"))


def _ready() -> bool:
    node = shutil.which("node")
    if node is None or shutil.which("kidepolku") is None:
        return False
    test = [node, "-e", "require('playwright')"]
    return subprocess.run(test, capture_output=True, check=False).returncode == 0


@pytest.mark.skipif(not _ready(), reason="Needs Node with Playwright")
@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.stem)
def test_browser(script: Path, tmp_path: Path) -> None:
    env = dict(os.environ, FLUID_PS="10")
    env.pop("SHOTS", None)
    done = subprocess.run(
        ["node", str(script)], cwd=tmp_path, env=env, capture_output=True, text=True,
        timeout=300,
    )  # fmt: skip
    assert done.returncode == 0, (done.stdout + done.stderr)[-3000:]
