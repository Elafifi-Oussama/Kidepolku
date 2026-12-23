"""Hand-displaced oxygen and three frames equivalent under rigid motion."""

import math
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import Trajectory, nm


@pytest.fixture
def backbone() -> Trajectory:
    pytest.importorskip("MDAnalysis")
    root = Path(__file__).parent / "fixtures" / "trajectory"
    return Trajectory.open(root / "backbone.pdb", root / "backbone.dcd")


def test_rmsf(backbone: Trajectory) -> None:
    full = backbone.unwrap()
    trace = replace(full, frames=full.frames[:4])
    probe = trace.select(indices=[11, 0])
    fixed = trace.select(indices=range(11))
    out = trace.rmsf(probe, fit=fixed, block_size=2)
    assert out.selection.atoms == (trace.atoms[11], trace.atoms[0])
    # Three observations at zero and one displacement of length 0.5 nm.
    assert out.values[0].to(nm).value == pytest.approx(0.5 * math.sqrt(3) / 4, abs=1e-14)
    assert out.values[1].value < 1e-14
    assert out.blocks[0][0].value < 1e-14
    assert out.blocks[1][0].value == pytest.approx(0.25, abs=1e-14)
    assert out.provenance["files_sha256"] == trace.files_sha256
    assert out.provenance["frames"] == (0, 1, 2, 3)
    assert trace.transforms == ("no_jump",)
    print(out.values)


def test_rmsf_failures(backbone: Trajectory) -> None:
    oxygen = backbone.select(indices=[11])
    fit = oxygen.not_()
    with pytest.raises(ValueError, match="unwrap"):
        backbone.rmsf(oxygen, fit=fit)
    trace = backbone.unwrap()
    with pytest.raises(ValueError, match="three"):
        trace.rmsf(oxygen, fit=oxygen)
    with pytest.raises(ValueError, match="blocks"):
        trace.rmsf(oxygen, fit=fit, block_size=2)
    with pytest.raises(ValueError, match="before fitting"):
        trace.align(fit).rmsf(oxygen, fit=fit)
    swapped = replace(oxygen, topology=trace.atoms[::-1])
    with pytest.raises(ValueError, match="identities"):
        trace.rmsf(swapped, fit=fit)
