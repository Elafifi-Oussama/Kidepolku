"""V04. OpenMM 8.6.1 DCDFile wrote two synthetic six-site snapshots.

Coordinates are integer angstroms. Frame 1 maps (x, y, z) to
(12 - y, 5 + x, z + 2). Labels are for testing, not a physical peptide.
"""

from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import Trajectory, nm

ROOT = Path(__file__).parent / "fixtures" / "trajectory"
PDB = ROOT / "rigid.pdb"
DCD = ROOT / "rigid.dcd"
REFERENCE = ((1, 2, 3), (4, 2, 3), (2, 6, 3), (2, 3, 8), (3, 4, 5), (5, 5, 7))


@pytest.fixture
def trace() -> Trajectory:
    pytest.importorskip("MDAnalysis")
    return Trajectory.open(PDB, DCD)


def test_scientific_words(trace: Trajectory) -> None:
    carbon = trace.select(element="C")
    ala = trace.select(residue_name="ALA", residue_number=7)
    ca = trace.select(atom_name="CA")
    assert carbon.indices == (1, 2, 5)
    assert ca.indices == (1, 5)
    assert ala.and_(carbon).indices == (1, 2)
    assert ala.and_(trace.select(element="H").not_()).indices == (0, 1, 2, 3)
    assert carbon.or_(ca).indices == (1, 2, 5)
    assert trace.select(residue_number=8).or_(ala).indices == tuple(range(6))
    assert trace.select(indices=[5, 1]).indices == (5, 1)
    assert trace.select(indices=[5, 1], residue_name="GLY").indices == (5,)
    assert [a.serial for a in ca.atoms] == [12, 16]
    with pytest.raises(TypeError, match="and_"):
        bool(ca)


@pytest.mark.parametrize("indices", [[], [1, 1], [-1], [6], [True]])
def test_bad_indices(trace: Trajectory, indices: list[int]) -> None:
    with pytest.raises(ValueError):
        trace.select(indices=indices)


def test_invalid_selections(trace: Trajectory) -> None:
    with pytest.raises(ValueError, match="empty"):
        trace.select()
    with pytest.raises(ValueError, match="unknown"):
        trace.select(element="Xx")
    with pytest.raises(ValueError, match="unknown"):
        trace.select(atom_name="CB")
    with pytest.raises(ValueError, match="unknown"):
        trace.select(residue_name="PRO")
    with pytest.raises(ValueError, match="unknown"):
        trace.select(residue_number=42)
    with pytest.raises(ValueError, match="integer"):
        trace.select(residue_number=True)
    with pytest.raises(ValueError, match="empty"):
        trace.select(element="H", atom_name="CA")
    with pytest.raises(ValueError, match="empty"):
        trace.select(element="H").and_(trace.select(element="O"))
    with pytest.raises(ValueError, match="empty"):
        trace.select(indices=list(range(6))).not_()


def test_swapped_frame_ids(trace: Trajectory) -> None:
    selection = trace.select(residue_name="ALA")
    first, second = trace.frames
    swapped = (trace.atoms[1], trace.atoms[0], *trace.atoms[2:])
    broken = replace(trace, frames=(first, replace(second, atoms=swapped)))
    with pytest.raises(ValueError, match="identit"):
        broken.select(residue_name="ALA")
    with pytest.raises(ValueError, match="identit"):
        broken.align(selection)
    other = replace(
        trace, atoms=swapped, frames=tuple(replace(f, atoms=swapped) for f in trace.frames)
    )
    with pytest.raises(ValueError, match="identit"):
        other.align(selection)
    with pytest.raises(ValueError, match="identit"):
        selection.or_(other.select(element="C"))


def test_known_rigid_motion(trace: Trajectory) -> None:
    np = pytest.importorskip("numpy")
    fit = trace.select(residue_name="ALA").and_(trace.select(element="H").not_())
    before = trace.frames
    aligned = trace.align(fit, reference=0)
    assert aligned is not trace and trace.frames == before
    assert trace.frames[1].positions[5] == (0.7 * nm, 1 * nm, 0.9 * nm)
    assert trace.transforms == () and trace.alignments == ()
    assert aligned.files_sha256 == trace.files_sha256 and aligned.atoms == trace.atoms
    assert aligned.transforms == ("align",)
    (record,) = aligned.alignments
    assert record.method == "Kabsch" and record.weighting == "uniform"
    assert record.selection == fit and record.reference_frame == 0
    assert record.selection.indices == (0, 1, 2, 3)
    for frame, source, transform in zip(
        aligned.frames, trace.frames, record.transforms, strict=True
    ):
        assert frame.index == source.index and frame.time == source.time
        assert np.linalg.det(transform.rotation) == pytest.approx(1.0, abs=1e-12)
        for xyz, initial, expected in zip(
            frame.positions, source.positions, REFERENCE, strict=True
        ):
            actual = [v.to(nm).value for v in xyz]
            assert actual == pytest.approx([v / 10 for v in expected], rel=0, abs=1e-12)
            replayed = np.array([v.value for v in initial]) @ transform.rotation + [
                v.value for v in transform.translation
            ]
            assert actual == pytest.approx(replayed.tolist(), rel=0, abs=1e-12)


def test_independent_superpose(trace: Trajectory) -> None:
    md = pytest.importorskip("mdtraj")
    aligned = trace.align(trace.select(indices=[0, 1, 2, 3]), reference=0)
    reference = md.load_dcd(str(DCD), top=str(PDB))
    reference.superpose(reference, frame=0, atom_indices=[0, 1, 2, 3], parallel=False)
    for frame, sites in zip(aligned.frames, reference.xyz, strict=True):
        for xyz, expected in zip(frame.positions, sites, strict=True):
            assert [v.value for v in xyz] == pytest.approx(
                expected.tolist(), rel=0, abs=1e-6
            )


def test_independent_probe_and_reference(trace: Trajectory) -> None:
    first, second = trace.frames
    # Change only the held-out GLY CA. A fit including it would move the ALA sites.
    shifted = (*second.positions[:5], (0.7 * nm, 1 * nm, 1.1 * nm))
    moving = replace(trace, frames=(first, replace(second, positions=shifted)))
    probe = moving.select(residue_name="GLY", atom_name="CA")
    aligned = moving.align(moving.select(indices=[2, 0, 1]), reference=1)
    assert aligned.alignments[0].reference_frame == 1
    for i in range(5):
        for a, b in zip(aligned.frames[0].positions[i], second.positions[i], strict=True):
            assert a.value == pytest.approx(b.value, abs=1e-12)
    (j,) = probe.indices
    dz = aligned.frames[1].positions[j][2] - aligned.frames[0].positions[j][2]
    assert dz.value == pytest.approx(0.2, abs=1e-12)


def test_mirror_is_not_a_rotation(trace: Trajectory) -> None:
    np = pytest.importorskip("numpy")
    first, second = trace.frames
    reflected = tuple((-x, y, z) for x, y, z in first.positions)
    mirror = replace(trace, frames=(first, replace(second, positions=reflected)))
    fitted = mirror.align(mirror.select(indices=[0, 1, 2, 3]))
    rotation = fitted.alignments[0].transforms[1].rotation
    assert np.linalg.det(rotation) == pytest.approx(1.0, abs=1e-12)
    residual = max(
        abs((a - b).value)
        for p, q in zip(first.positions[:4], fitted.frames[1].positions[:4], strict=True)
        for a, b in zip(p, q, strict=True)
    )
    assert residual > 0.1


@pytest.mark.parametrize("frame", [0, 1])
def test_collinear(trace: Trajectory, frame: int) -> None:
    frames = list(trace.frames)
    line = tuple((i * nm, 2 * i * nm, 0 * nm) for i in range(6))
    frames[frame] = replace(frames[frame], positions=line)
    with pytest.raises(ValueError, match="collinear"):
        replace(trace, frames=tuple(frames)).align(trace.select(residue_name="ALA"))


def test_bad_fit(trace: Trajectory) -> None:
    with pytest.raises(ValueError, match="three"):
        trace.align(trace.select(atom_name="CA"))
    for ref in (-1, 2, True):
        with pytest.raises(ValueError, match="reference"):
            trace.align(trace.select(residue_name="ALA"), reference=ref)


def test_unwrap_before_cartesian_alignment() -> None:
    pytest.importorskip("MDAnalysis")
    raw = Trajectory.open(ROOT / "sites.pdb", ROOT / "crossing.dcd")
    fit = raw.select(indices=[0, 1, 2])
    with pytest.raises(ValueError, match="unwrap"):
        raw.align(fit)
    continuous = raw.unwrap()
    result = continuous.align(fit, reference=2)
    assert result.transforms == ("no_jump", "align")
    assert len(result.alignments[0].transforms) == 5
    assert all(f.box is None and f.image_flags is None for f in result.frames)
    assert all(f.box is not None and f.image_flags is not None for f in continuous.frames)
