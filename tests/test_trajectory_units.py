"""V02b checks against OpenMM's writer settings and an independent MDTraj read."""

import hashlib
import json
import struct
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Trajectory, angstrom, nm, ps

FIXTURES = Path(__file__).parent / "fixtures" / "trajectory"
PDB = FIXTURES / "sites.pdb"
DCD = FIXTURES / "two.dcd"
MAP = FIXTURES / "two.dcd.atoms.json"


def test_exact_length_and_writer_clock() -> None:
    pytest.importorskip("MDAnalysis")
    result = Trajectory.open(PDB, DCD)
    first, second = result.frames
    assert (10 * angstrom).to(nm).value == 1.0
    assert all(c.unit == nm for f in result.frames for xyz in f.positions for c in xyz)
    # The first two sites have the same y and z, with x = 1 and 11 angstrom.
    a, b = first.positions[:2]
    assert a[1:] == b[1:]
    assert (b[0] - a[0]).value == 1.0
    assert second.positions[1][1].value == 0.225
    assert [f.step for f in result.frames] == [0, 10]
    assert [(f.time.value, f.time.unit) for f in result.frames] == [(0.0, ps), (0.01, ps)]


def test_mdtraj_reference() -> None:
    pytest.importorskip("MDAnalysis")
    md = pytest.importorskip("mdtraj")
    result = Trajectory.open(PDB, DCD)
    reference = md.load_dcd(str(DCD), top=str(PDB))
    assert reference.xyz.shape == (2, 3, 3)
    assert [(a.serial, a.name, a.element.symbol) for a in reference.topology.atoms] == [
        (a.serial, a.name, a.element) for a in result.atoms
    ]
    # MDTraj supplies frame ordinals for DCD. Independently use the known
    # OpenMM writer settings (firstStep=0, interval=10, dt=0.001 ps).
    assert reference.time.tolist() == [0, 1]
    for frame, index, coordinates in zip(
        result.frames, reference.time, reference.xyz, strict=True
    ):
        assert frame.index == index
        assert frame.time.value == (0 + int(index) * 10) * 0.001
        for xyz, expected in zip(frame.positions, coordinates, strict=True):
            for value, component in zip(xyz, expected, strict=True):
                # Single-precision MDTraj coordinates on this 1.1 nm fixture.
                assert value.value == pytest.approx(float(component), rel=0, abs=1e-7)


@pytest.mark.parametrize("origin", [None, False, -1, 0.5, "0"])
def test_invalid_origin(tmp_path: Path, origin: object) -> None:
    mapping = json.loads(MAP.read_bytes())
    mapping["time_origin_step"] = origin
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    path = tmp_path / DCD.name
    path.write_bytes(DCD.read_bytes())
    with pytest.raises(ValueError, match="time_origin_step"):
        Trajectory.open(PDB, path)


def test_missing_origin_even_with_header(tmp_path: Path) -> None:
    mapping = json.loads(MAP.read_bytes())
    mapping.pop("time_origin_step", None)
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    path = tmp_path / DCD.name
    path.write_bytes(DCD.read_bytes())
    with patch("kidepolku.trajectory.import_module") as loader:
        with pytest.raises(ValueError, match="time_origin_step"):
            Trajectory.open(PDB, path)
        loader.assert_not_called()


@pytest.mark.parametrize(
    ("field", "value"),
    [("time_origin_step", 1), ("stride_steps", 5), ("timestep_fs", 2)],
)
def test_clock_conflicts_with_dcd(tmp_path: Path, field: str, value: int) -> None:
    pytest.importorskip("MDAnalysis")
    mapping = json.loads(MAP.read_bytes())
    mapping[field] = value
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    path = tmp_path / DCD.name
    path.write_bytes(DCD.read_bytes())
    with pytest.raises(ValueError, match="DCD clock"):
        Trajectory.open(PDB, path)


def test_nonzero_origin_preserved(tmp_path: Path) -> None:
    pytest.importorskip("MDAnalysis")
    # Change ISTART and NSTEP on a copy, keeping both coordinate frames intact.
    data = bytearray(DCD.read_bytes())
    struct.pack_into("<i", data, 12, 125)
    struct.pack_into("<i", data, 20, 135)
    path = tmp_path / DCD.name
    path.write_bytes(data)
    mapping = json.loads(MAP.read_bytes())
    mapping["time_origin_step"] = 125
    mapping["dcd_sha256"] = hashlib.sha256(data).hexdigest()
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    frames = Trajectory.open(PDB, path).frames
    assert [f.step for f in frames] == [125, 135]
    assert [f.time.value for f in frames] == [0.125, 0.135]


def test_unreviewed_reader_version() -> None:
    with patch("kidepolku.trajectory.import_module") as loader:
        loader.return_value.__version__ = "3.0.0"
        with pytest.raises(RuntimeError, match="2.11.0"):
            Trajectory.open(PDB, DCD)
        loader.return_value.Universe.assert_not_called()
