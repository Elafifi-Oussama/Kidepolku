"""Orthorhombic V03 control. OpenMM 8.6.1 wrote five synthetic snapshots.

The writer folded integer angstrom positions into [0,L) by modulo, saving
the quotients in DCD column order in the sidecar. The reference below uses
only the starting points and constant increments, independent of the images.
"""

import hashlib
import json
import struct
from pathlib import Path

import pytest

from kidepolku import Trajectory, nm

ROOT = Path(__file__).parent / "fixtures" / "trajectory"
PDB = ROOT / "sites.pdb"
DCD = ROOT / "crossing.dcd"
MAP = ROOT / "crossing.dcd.atoms.json"


def test_known_path() -> None:
    pytest.importorskip("MDAnalysis")
    raw = Trajectory.open(PDB, DCD)
    assert raw.frame_indices == (0, 1, 2, 3, 4)
    assert raw.frames[1].image_flags == ((1, 0, 1), (-1, 1, 0), (0, 0, 0))
    assert raw.frames[4].image_flags == ((1, -1, 1), (-2, 1, 0), (0, 0, 0))
    path = raw.unwrap()
    assert path.transforms == ("no_jump",)
    assert path.atoms == raw.atoms and path.files_sha256 == raw.files_sha256
    assert raw.transforms == ()
    assert raw.frames[1].positions[0][0] == 0.1 * nm
    assert path.frames[1].positions[0][0] == 2.1 * nm
    starts = ((19, 3, 39), (1, 29, 12), (6, 12, 16))
    steps = ((2, -2, 2), (-6, 3, 0), (0, 0, 0))
    for i, (frame, source) in enumerate(zip(path.frames, raw.frames, strict=True)):
        assert frame.index == i and frame.step == 10 * i and frame.time == source.time
        assert frame.box is not None and frame.box.lengths_nm == (2, 3, 4)
        assert frame.image_flags == source.image_flags
        for atom, xyz in enumerate(frame.positions):
            for axis, value in enumerate(xyz):
                expected = (starts[atom][axis] + i * steps[atom][axis]) / 10
                assert value.unit == nm
                assert value.value == pytest.approx(expected, rel=0, abs=1e-12)
    with pytest.raises(ValueError, match="already"):
        path.unwrap()


def test_no_images_no_guess() -> None:
    pytest.importorskip("MDAnalysis")
    raw = Trajectory.open(PDB, ROOT / "two.dcd")
    with pytest.raises(ValueError, match="image flags"):
        raw.unwrap()


@pytest.mark.parametrize("change", ["frame", "atom", "axis", "float", "bool", "wrong"])
def test_bad_flags(tmp_path: Path, change: str) -> None:
    pytest.importorskip("MDAnalysis")
    mapping = json.loads(MAP.read_bytes())
    flags = mapping["image_flags"]
    if change == "frame":
        flags.pop()
    elif change == "atom":
        flags[2].pop()
    elif change == "axis":
        flags[2][0].pop()
    elif change == "float":
        flags[2][0][0] = 1.0
    elif change == "bool":
        flags[2][0][0] = True
    else:
        flags[1][0][0] = 0  # Apparent -1.8 nm jump. Do not silently add a box.
    (tmp_path / DCD.name).write_bytes(DCD.read_bytes())
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    message = "half" if change == "wrong" else "image flags"
    with pytest.raises(ValueError, match=message):
        Trajectory.open(PDB, tmp_path / DCD.name).unwrap()


# This little-endian fixture has a 276-byte header and 116 bytes per frame.
LAST = 276 + 4 * 116


def _variant(tmp_path: Path, data: bytearray, image: int = 0) -> Trajectory:
    mapping = json.loads(MAP.read_bytes())
    mapping["dcd_sha256"] = hashlib.sha256(data).hexdigest()
    mapping["image_flags"][-1][2][0] = image
    (tmp_path / DCD.name).write_bytes(data)
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    return Trajectory.open(PDB, tmp_path / DCD.name)


@pytest.mark.parametrize(("x", "image"), [(16, 0), (17, 0), (16, -1), (15, -1)])
def test_half_box_or_larger(tmp_path: Path, x: int, image: int) -> None:
    pytest.importorskip("MDAnalysis")
    # Ar starts at 6 Å. Try +10, +11, -10 and -11 Å on a 20 Å axis.
    data = bytearray(DCD.read_bytes())
    struct.pack_into("<f", data, LAST + 56 + 4 + 8, x)
    with pytest.raises(ValueError, match="half"):
        _variant(tmp_path, data, image).unwrap()


@pytest.mark.parametrize(("axis", "x"), [(1, 27), (2, 36)])
def test_half_of_longer_side(tmp_path: Path, axis: int, x: int) -> None:
    pytest.importorskip("MDAnalysis")
    # Ar starts at y=12 and z=16 Å. Each Cartesian record occupies 20 bytes.
    data = bytearray(DCD.read_bytes())
    struct.pack_into("<f", data, LAST + 56 + 20 * axis + 4 + 8, x)
    with pytest.raises(ValueError, match="half"):
        _variant(tmp_path, data).unwrap()


def test_below_half_box(tmp_path: Path) -> None:
    pytest.importorskip("MDAnalysis")
    data = bytearray(DCD.read_bytes())
    struct.pack_into("<f", data, LAST + 56 + 4 + 8, 15.99)
    # A y displacement of 14 Å exceeds half the x length, but is valid on y.
    struct.pack_into("<f", data, LAST + 56 + 20 + 4 + 8, 26)
    final = _variant(tmp_path, data).unwrap().frames[-1]
    assert final.positions[2][0].value == pytest.approx(1.599, abs=1e-7)
    assert final.positions[2][1] == 2.6 * nm


@pytest.mark.parametrize("x", [-1, 20])
def test_outside_primary_cell(tmp_path: Path, x: int) -> None:
    pytest.importorskip("MDAnalysis")
    data = bytearray(DCD.read_bytes())
    struct.pack_into("<f", data, LAST + 56 + 4 + 8, x)
    with pytest.raises(ValueError, match="wrapped coordinates"):
        _variant(tmp_path, data).unwrap()


@pytest.mark.parametrize(
    ("cell", "message"),
    [
        ((20, 0.5, 30, 0, 0, 40), "orthorhombic"),
        ((0, 0, 0, 0, 0, 0), "cell"),
        ((21, 0, 30, 0, 0, 40), "fixed"),
    ],
)
def test_invalid_last_cell(tmp_path: Path, cell: tuple[float, ...], message: str) -> None:
    pytest.importorskip("MDAnalysis")
    data = bytearray(DCD.read_bytes())
    struct.pack_into("<6d", data, LAST + 4, *cell)
    with pytest.raises(ValueError, match=message):
        _variant(tmp_path, data).unwrap()
