"""M47 on a synthetic ALA–GLY–ALA backbone, not a physical trajectory.

OpenMM 8.6.1 DCDFile wrote N, CA, C, O per residue in a 50 Å cube, all
images zero. In Å, the five frames are the PDB, its duplicate, (16-y,4+x,z+2),
the PDB with the last O moved by (3,4,0), and the reflection (16-x,y,z).
"""

import json
import math
from dataclasses import replace
from pathlib import Path
from random import Random

import pytest

from kidepolku import Trajectory, diagnose, fs, nm, ps
from kidepolku._alignment import Selection

ROOT = Path(__file__).parent / "fixtures" / "trajectory"
PDB = ROOT / "backbone.pdb"
DCD = ROOT / "backbone.dcd"


@pytest.fixture
def raw() -> Trajectory:
    pytest.importorskip("MDAnalysis")
    return Trajectory.open(PDB, DCD)


@pytest.fixture
def trace(raw: Trajectory) -> Trajectory:
    return raw.unwrap()


@pytest.fixture
def backbone(trace: Trajectory) -> Selection:
    return (
        trace.select(atom_name="N")
        .or_(trace.select(atom_name="CA"))
        .or_(trace.select(atom_name="C"))
        .or_(trace.select(atom_name="O"))
    )


def test_known_distances(trace: Trajectory, backbone: Selection) -> None:
    with pytest.warns(RuntimeWarning, match="Too short"):
        raw = trace.rmsd(backbone, reference=0, align=False)
    assert raw.summary is None and "Too short" in raw.warnings[0]
    assert raw.times == tuple(i * 0.01 * ps for i in range(5))
    assert raw.values[:2] == (0 * nm, 0 * nm)
    # Exact sums over all sites and axes from the integer Å fixture.
    for value, squared in zip(raw.values, (0, 0, 818, 25, 488), strict=True):
        assert value.unit == nm
        assert value.value == pytest.approx(math.sqrt(squared / 12) / 10, abs=1e-14)
    with pytest.warns(RuntimeWarning, match="Too short"):
        fitted = trace.rmsd(backbone, reference=0, align=True)
    assert fitted.values[:2] == (0 * nm, 0 * nm)
    assert fitted.values[2].value < 1e-12
    assert 0 * nm < fitted.values[3] < raw.values[3]
    assert fitted.values[4] > 0.05 * nm  # a reflection would give zero
    assert trace.transforms == ("no_jump",)
    record = json.loads(json.dumps(fitted.provenance, allow_nan=False))
    assert record["selection"] == list(range(12))
    assert record["reference_frame"] == 0 and record["align"] is True
    assert record["alignment_method"] == "Kabsch"
    assert record["method"] == "Cartesian RMSD" and record["weighting"] == "uniform"
    assert record["files_sha256"] == trace.files_sha256
    assert record["diagnostics"] is None
    assert raw.provenance["alignment_method"] is None


@pytest.mark.parametrize("align", [False, True])
def test_independent_reader_and_qcp(
    trace: Trajectory, backbone: Selection, align: bool
) -> None:
    md = pytest.importorskip("mdtraj")
    rms = pytest.importorskip("MDAnalysis.analysis.rms")
    other = md.load_dcd(str(DCD), top=str(PDB))
    with pytest.warns(RuntimeWarning, match="Too short"):
        series = trace.rmsd(backbone, align=align)
    for value, xyz in zip(series.values, other.xyz, strict=True):
        # MDTraj reads nm. MDAnalysis uses QCP for a fitted comparison.
        expected = rms.rmsd(xyz, other.xyz[0], superposition=align)
        assert abs(value.value - expected) < 1e-6


def test_reference_and_subset(trace: Trajectory) -> None:
    oxygen = trace.select(indices=[11])
    with pytest.warns(RuntimeWarning, match="Too short"):
        result = trace.rmsd(oxygen, align=False, reference=3)
    assert result.values[3] == 0 * nm
    assert result.values[0].value == pytest.approx(0.5, abs=1e-14)
    assert result.provenance["reference_frame"] == 3
    with pytest.raises(ValueError, match="three"):
        trace.rmsd(oxygen, align=True)
    # A previous fit must be retained, without fitting the probe again.
    fixed = trace.align(oxygen.not_())
    with pytest.warns(RuntimeWarning, match="Too short"):
        probe = fixed.rmsd(oxygen, align=False)
    assert probe.values[3].value == pytest.approx(0.5, abs=1e-14)
    assert probe.alignments == fixed.alignments and not probe.align


@pytest.mark.parametrize("align", [True, False])
def test_refusals(
    raw: Trajectory, trace: Trajectory, backbone: Selection, align: bool
) -> None:
    with pytest.raises(ValueError, match="unwrap"):
        raw.rmsd(backbone, align=align)
    for ref in (-1, 5, True):
        with pytest.raises(ValueError, match="reference"):
            trace.rmsd(backbone, align=align, reference=ref)
    with pytest.raises(ValueError, match="empty"):
        trace.rmsd(trace.select(indices=[]), align=align)
    with pytest.raises(ValueError, match="unknown"):
        trace.rmsd(trace.select(atom_name="NZ"), align=align)
    for atoms in (trace.atoms[::-1], (replace(trace.atoms[0], name="X"), *trace.atoms[1:])):
        with pytest.raises(ValueError, match="identities"):
            trace.rmsd(Selection(atoms, backbone.indices), align=align)
        for i in (0, 2):
            frames = list(trace.frames)
            frames[i] = replace(frames[i], atoms=atoms)
            with pytest.raises(ValueError, match="identities"):
                replace(trace, frames=tuple(frames)).rmsd(backbone, align=align)


def test_alignment_choice_required(trace: Trajectory, backbone: Selection) -> None:
    with pytest.raises(TypeError, match="align"):
        trace.rmsd(backbone)  # type: ignore[call-arg]
    with pytest.raises(ValueError, match="align"):
        trace.rmsd(backbone, align="no")  # type: ignore[arg-type]


def test_correlated_trace(trace: Trajectory, backbone: Selection) -> None:
    rng = Random(42)
    noise = rng.gauss(0, 1)
    first = trace.frames[0]
    frames = []
    x, y, z = first.positions[-1]
    for i in range(1000):
        noise = 0.8 * noise + 0.6 * rng.gauss(0, 1)
        dx = (0.0 if i == 0 else 0.2 + 0.04 * noise) * nm
        frames.append(
            replace(
                first,
                index=i,
                step=10 * i,
                time=10 * i * fs,
                positions=(*first.positions[:-1], (x + dx, y, z)),
            )
        )
    series = replace(trace, frames=tuple(frames)).rmsd(backbone, align=True)
    summary = series.summary
    assert summary is not None and not series.warnings
    assert summary == diagnose(series.values, times=series.times)
    assert summary.mean.unit == nm and summary.uncertainty is not None
    assert summary.uncertainty.unit == nm and summary.uncertainty > summary.naive_sem
    assert summary.window.start == 0 and summary.window.stop == 1000
    assert summary.g > 5 and summary.effective_sample_size < 200
    assert series.provenance["diagnostics"] == summary.provenance


def test_invariant_and_drifting_series(trace: Trajectory) -> None:
    first = trace.frames[0]
    frames = tuple(
        replace(first, index=i, step=10 * i, time=10 * i * fs) for i in range(200)
    )
    oxygen = trace.select(indices=[11])
    with pytest.warns(RuntimeWarning, match="Constant"):
        invariant = replace(trace, frames=frames).rmsd(oxygen, align=False)
    assert invariant.values == (0 * nm,) * 200 and invariant.summary is None
    x, y, z = first.positions[-1]
    shifted = tuple(
        replace(f, positions=(*f.positions[:-1], (x + i * 0.001 * nm, y, z)))
        for i, f in enumerate(frames)
    )
    with pytest.warns(RuntimeWarning, match="drift"):
        drift = replace(trace, frames=shifted).rmsd(oxygen, align=False)
    assert drift.summary is not None and drift.summary.drift
    assert drift.warnings and drift.summary.uncertainty is None
