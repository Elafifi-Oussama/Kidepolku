"""V02a. Synthetic He, Ne, Ar in writer order, independent of the PDB parser.

OpenMM 8.6.1 DCDFile wrote two hand-set arrays in angstrom (no simulation).
The writer's topology supplied the sidecar labels. The timestamp was replaced
by a fixed title. The PDB and expected positions are independent controls.
"""

import hashlib
import json
import struct
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Trajectory, angstrom

FIXTURES = Path(__file__).parent / "fixtures" / "trajectory"
PDB = FIXTURES / "sites.pdb"
DCD = FIXTURES / "two.dcd"
MAP = FIXTURES / "two.dcd.atoms.json"


def test_two_frames() -> None:
    mda = pytest.importorskip("MDAnalysis")
    result = Trajectory.open(PDB, DCD, reader="MDAnalysis")
    assert result.reader_version == mda.__version__
    assert result.frame_indices == (0, 1)
    assert [
        (a.serial, a.name, a.element, a.chain, a.resid, a.resname) for a in result.atoms
    ] == [
        (31, "HE", "He", "A", 1, "HE"),
        (7, "NE", "Ne", "A", 2, "NE"),
        (18, "AR", "Ar", "A", 3, "AR"),
    ]
    assert result.files_sha256 == {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (PDB, DCD, MAP)
    }
    expected = (
        ((1, 2, 3), (11, 2, 3), (1, 8, 4)),
        ((1.5, 2, 3), (11, 2.25, 3), (1, 8, 5)),
    )
    for frame, xyz in zip(result.frames, expected, strict=True):
        assert frame.positions == tuple(
            (x * angstrom, y * angstrom, z * angstrom) for x, y, z in xyz
        )


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ("remove", "number of atoms|atom count"),
        ("swap", "atom order"),
        ("rename", "atom identity"),
        ("change_chain", "atom identity"),
        ("duplicate", "duplicate"),
        ("unlabelled", "label"),
    ],
)
def test_topology_mismatch(tmp_path: Path, change: str, reason: str) -> None:
    pytest.importorskip("MDAnalysis")
    lines = PDB.read_text().splitlines()
    if change == "remove":
        lines.pop(1)
    elif change == "swap":
        lines[0], lines[1] = lines[1], lines[0]
    elif change == "rename":
        lines[1] = lines[1].replace(" NE ", " NX ", 1)  # Keep the serial.
    elif change == "change_chain":
        lines[1] = lines[1].replace(" A   2", " B   2")
    elif change == "duplicate":
        lines[1] = lines[1].replace("    7", "   31", 1)
    elif change == "unlabelled":
        lines[0] = lines[0].replace(" A   1", " A    ")
    other = tmp_path / "other.pdb"
    other.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match=reason):
        Trajectory.open(other, DCD)


def test_swapped_dcd_columns(tmp_path: Path) -> None:
    # Exchange the first two X coordinates only in frame 1. Header and count survive.
    raw = DCD.read_bytes()
    original = struct.pack("<3f", 1.5, 11, 1)
    assert raw.count(original) == 1
    swapped = tmp_path / DCD.name
    swapped.write_bytes(raw.replace(original, struct.pack("<3f", 11, 1.5, 1)))
    (tmp_path / MAP.name).write_bytes(MAP.read_bytes())
    with pytest.raises(ValueError, match="SHA-256"):
        Trajectory.open(PDB, swapped)


def test_only_one_frame(tmp_path: Path) -> None:
    pytest.importorskip("MDAnalysis")
    # This fixture has a 276-byte header and two 116-byte records.
    # Set NSET to one and remove the second record, with a matching digest.
    data = bytearray(DCD.read_bytes()[: 276 + 116])
    struct.pack_into("<i", data, 8, 1)
    path = tmp_path / DCD.name
    path.write_bytes(data)
    mapping = json.loads(MAP.read_bytes())
    mapping["dcd_sha256"] = hashlib.sha256(data).hexdigest()
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    with pytest.raises(ValueError, match="exactly two frames"):
        Trajectory.open(PDB, path)


@pytest.mark.parametrize(
    ("change", "reason"), [("drop", "atom count"), ("reverse", "atom order")]
)
def test_inconsistent_writer_map(tmp_path: Path, change: str, reason: str) -> None:
    pytest.importorskip("MDAnalysis")
    path = tmp_path / DCD.name
    path.write_bytes(DCD.read_bytes())
    mapping = json.loads(MAP.read_bytes())
    if change == "drop":
        mapping["atoms"].pop()
    else:
        mapping["atoms"].reverse()
    (tmp_path / MAP.name).write_text(json.dumps(mapping))
    with pytest.raises(ValueError, match=reason):
        Trajectory.open(PDB, path)


@pytest.mark.parametrize("change", ["missing", "incomplete", "bad_json"])
def test_missing_correspondence(tmp_path: Path, change: str) -> None:
    path = tmp_path / DCD.name
    path.write_bytes(DCD.read_bytes())
    if change == "incomplete":
        mapping = json.loads(MAP.read_bytes())
        del mapping["atoms"][0]["name"]
        (tmp_path / MAP.name).write_text(json.dumps(mapping))
    elif change == "bad_json":
        (tmp_path / MAP.name).write_text("{")
    with pytest.raises(ValueError, match="atom map"):
        Trajectory.open(PDB, path)


def test_reader_unavailable() -> None:
    with (
        patch("kidepolku.trajectory.import_module", side_effect=ImportError),
        pytest.raises(RuntimeError, match=r"kidepolku\[mdanalysis\]"),
    ):
        Trajectory.open(PDB, DCD)


def test_unsupported_reader() -> None:
    with pytest.raises(ValueError, match="Only the MDAnalysis"):
        Trajectory.open(PDB, DCD, reader="other")
