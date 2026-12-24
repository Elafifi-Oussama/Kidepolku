"""Independent checks on the saved M47 benchmark and its fail-closed paths."""

import hashlib
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import m47
import pytest

from kidepolku import Trajectory, nm


def test_replay(tmp_path: Path) -> None:
    """Parse two complete exports and check their scientific claims from the bytes."""
    first, second = tmp_path / "one.json", tmp_path / "two.json"
    assert m47.main([str(first)]) == m47.main([str(second)]) == 0
    assert first.read_bytes() == second.read_bytes()
    record = json.loads(first.read_bytes())
    assert record["status"] == "PASS"
    assert record["versions"]["mdtraj"] == "1.11.2"
    assert record["versions"]["MDAnalysis"] == "2.11.0"
    assert len(record["revision"]) == 40
    assert (
        record["runner_sha256"]
        == hashlib.sha256(Path(m47.__file__).read_bytes()).hexdigest()
    )
    assert record["inputs_sha256"] == {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in m47.FIXTURE.glob("backbone.*")
    }
    assert record["swapped_map"] == "rejected"
    assert record["times_ps"] == [0, 0.01, 0.02, 0.03, 0.04]
    for key in ("raw", "fitted"):
        result = record[key]
        prov = result["provenance"]
        assert prov["reference_frame"] == 0 and prov["unit"] == "nm"
        assert prov["weighting"] == "uniform" and prov["selection"] == list(range(12))
        assert prov["transforms"] == (
            ["no_jump", "align"] if key == "fitted" else ["no_jump"]
        )
        assert prov["files_sha256"] == record["inputs_sha256"]
        assert prov["diagnostics"] is None and "Too short" in prov["warnings"][0]
        assert [atom["serial"] for atom in prov["atoms"]] == list(range(1, 13))
        values = result["values_nm"]
        assert len(values) == 5 and values[:2] == [0, 0]
        differences = [
            abs(x - y) for x, y in zip(values, result["reference_nm"], strict=True)
        ]
        assert max(differences) < 1e-6
        assert result["comparison"]["max_abs_nm"] == max(differences)
        assert result["comparison"]["frame"] == differences.index(max(differences))
    raw = record["raw"]["values_nm"]
    fitted = record["fitted"]["values_nm"]
    expected = [math.sqrt(total / 12) / 10 for total in (0, 0, 818, 25, 488)]
    assert record["raw"]["analytic_nm"] == expected
    errors = [abs(v - e) for v, e in zip(raw, expected, strict=True)]
    assert record["raw"]["analytic_comparison"] == {
        "frame": errors.index(max(errors)),
        "max_abs_nm": max(errors),
    }
    assert max(errors) <= 1e-14
    assert 0 <= fitted[2] < 1e-12
    assert 0 < fitted[3] < raw[3] and fitted[4] > 0.05
    assert record["fitted"]["rotation_determinants"] == pytest.approx(
        [1] * 5, abs=1e-12, rel=0
    )


@pytest.mark.parametrize(
    "filename", ["backbone.pdb", "backbone.dcd", "backbone.dcd.atoms.json"]
)
def test_changed_input(tmp_path: Path, filename: str) -> None:
    """Refuse even a whitespace edit to a pinned input before taking measurements."""
    for name in m47.INPUTS:
        shutil.copyfile(m47.FIXTURE / name, tmp_path / name)
    with (tmp_path / filename).open("ab") as stream:
        stream.write(b" ")
    with (
        patch.object(m47, "FIXTURE", tmp_path),
        patch.object(Trajectory, "rmsd") as rmsd,
    ):
        output = tmp_path / "changed.json"
        assert m47.main([str(output)]) == 1
        result = json.loads(output.read_bytes())
        assert result["status"] == "FAIL" and filename in result["reason"]
        assert "raw" not in result
        rmsd.assert_not_called()


def test_broken_map() -> None:
    """The actual DCD reader must refuse a swapped writer order before RMSD."""
    with patch.object(Trajectory, "rmsd") as rmsd:
        m47.reject_swapped_map(m47.FIXTURE)
        rmsd.assert_not_called()
    with patch.object(Trajectory, "open", return_value=None):
        with pytest.raises(ValueError, match="swapped"):
            m47.reject_swapped_map(m47.FIXTURE)


def test_no_independent_reader(tmp_path: Path) -> None:
    """Absence of the reference has a distinct non-success outcome."""
    output = tmp_path / "absent.json"
    with patch.dict("sys.modules", {"mdtraj": None}):
        assert m47.main([str(output)]) == 2
    record = json.loads(output.read_bytes())
    assert record["status"] == "UNVERIFIED" and "mdtraj" in record["reason"]
    assert "raw" not in record and "fitted" not in record


def test_unqualified_reader_version() -> None:
    """A different build cannot inherit the checked reader's status."""
    with patch("mdtraj.__version__", "unknown"):
        record = m47.report()
    assert record["status"] == "UNVERIFIED" and "1.11.2" in record["reason"]


@pytest.mark.parametrize(("fit", "reason"), [(False, "analytic"), (True, "Rigid")])
def test_stricter_geometric_controls(fit: bool, reason: str) -> None:
    """A 10⁻⁹ nm error can pass reader parity but fail an analytic or rigid gate."""
    trace = Trajectory.open(
        m47.FIXTURE / "backbone.pdb", m47.FIXTURE / "backbone.dcd"
    ).unwrap()
    selection = trace.select(indices=list(range(12)))
    with pytest.warns(RuntimeWarning, match="Too short"):
        raw = trace.rmsd(selection, align=False)
        fitted = trace.rmsd(selection, align=True)
    altered = fitted if fit else raw
    values = list(altered.values)
    values[2] = values[2] + 1e-9 * nm
    changed = replace(altered, values=tuple(values))
    with patch.object(Trajectory, "rmsd", side_effect=[raw, changed] if fit else [changed]):
        record = m47.report()
    assert record["status"] == "FAIL" and reason in record["reason"]
    assert "raw" not in record and "fitted" not in record


@pytest.mark.parametrize("bad", [0.125, math.nan, math.inf])
def test_bad_reference(tmp_path: Path, bad: float) -> None:
    """Disagreeing or nonfinite reference output must fail."""
    with patch("MDAnalysis.analysis.rms.rmsd", return_value=bad):
        output = tmp_path / "mismatch.json"
        assert m47.main([str(output)]) == 1
        assert json.loads(output.read_bytes())["status"] == "FAIL"


def test_preserve_file(tmp_path: Path) -> None:
    """Do not overwrite a previous result."""
    output = tmp_path / "saved.json"
    output.write_text("saved")
    assert m47.main([str(output)]) != 0
    assert output.read_text() == "saved"
