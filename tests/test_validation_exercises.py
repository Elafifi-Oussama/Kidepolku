"""Each case must stop on its intended finding without running external commands."""

import runpy
import subprocess
from pathlib import Path
from typing import Never

import pytest

CASES = Path(__file__).parents[1] / "examples" / "validation"


@pytest.mark.parametrize(
    "case,expected",
    [
        ("01", "[ERROR] Incompatible units fs and nm"),
        ("02", "[ERROR] overlap: Atoms 0 and 1 are 0.02 nm apart"),
        ("03", "[WARNING] seed.missing"),
        ("04", "[WARNING] timestep.large: 100 fs"),
        ("05", "[WARNING] charge.net: The periodic cell has net charge 0.8 e"),
        ("06", "[ERROR] LAMMPS NPT is unsupported"),
        ("07", "[ERROR] claim.unregistered"),
    ],
)
def test_safe_case(
    case: str,
    expected: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    def forbid(*args: object, **kwargs: object) -> Never:
        pytest.fail("A review exercise tried to launch a process")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(subprocess, "Popen", forbid)
    monkeypatch.setattr("os.system", forbid)
    with pytest.raises(SystemExit) as stopped:
        runpy.run_path(str(CASES / f"case_{case}.py"), run_name="__main__")
    code = stopped.value.code
    assert code == 1 or isinstance(code, str)
    output = capsys.readouterr().out + str(code)
    assert expected in output
    assert output.count("[ERROR]") + output.count("[WARNING]") == 1
    assert not list(tmp_path.iterdir())
