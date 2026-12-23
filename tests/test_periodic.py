"""Explicit 27-image enumeration and independent MDTraj distances."""

import math
from dataclasses import replace
from itertools import product
from pathlib import Path

import pytest

from kidepolku import Trajectory, nm, ps

ROOT = Path(__file__).parent / "fixtures" / "trajectory"


@pytest.fixture
def crossing() -> Trajectory:
    pytest.importorskip("MDAnalysis")
    return Trajectory.open(ROOT / "sites.pdb", ROOT / "crossing.dcd")


def test_contacts(crossing: Trajectory) -> None:
    md = pytest.importorskip("mdtraj")
    all_sites = crossing.select(indices=[2, 1, 0])
    result = crossing.contacts(all_sites, all_sites, 1.3 * nm, exclude_same_residue=True)
    assert result.pairs == ((0, 1), (0, 2), (1, 2))
    assert result.counts == (2, 0, 3) and result.occupancy == (0.4, 0, 0.6)
    assert result.provenance["files_sha256"] == crossing.files_sha256
    other = md.load_dcd(str(ROOT / "crossing.dcd"), top=str(ROOT / "sites.pdb"))
    reference = md.compute_distances(other, result.pairs, periodic=True)
    errors = []
    for k, (i, j) in enumerate(result.pairs):
        manual = []
        for t, frame in enumerate(crossing.frames):
            a, b = [[x.value for x in frame.positions[s]] for s in (i, j)]
            d = min(
                math.dist(a, [b[0] + x, b[1] + y, b[2] + z])
                for x, y, z in product((-2, 0, 2), (-3, 0, 3), (-4, 0, 4))
            )
            manual.append(d)
            assert result.distances[k][t].value == pytest.approx(d, abs=1e-14)
            errors.append(abs(d - float(reference[t, k])))
        assert sum(d < 1.3 for d in manual) == result.counts[k]
    assert max(errors) < 5e-7
    print(max(errors))
    assert (
        crossing.unwrap()
        .contacts(all_sites, all_sites, 1.3 * nm, exclude_same_residue=True)
        .counts
        == result.counts
    )


def test_threshold_and_policy(crossing: Trajectory) -> None:
    a, b = crossing.select(indices=[0]), crossing.select(indices=[1])
    f = crossing.frames[0]
    trace = replace(
        crossing,
        frames=(
            replace(
                f,
                positions=(
                    (1.9 * nm, 0 * nm, 0 * nm),
                    (0.1 * nm, 0 * nm, 0 * nm),
                    f.positions[2],
                ),
            ),
        ),
    )
    assert trace.contacts(a, b, 0.2 * nm, exclude_same_residue=False).counts == (0,)
    with pytest.raises(ValueError, match="pairs"):
        crossing.contacts(a, a, 1 * nm, exclude_same_residue=False)
    with pytest.raises(ValueError):
        crossing.contacts(a, b, 1 * ps, exclude_same_residue=True)
    with pytest.raises(ValueError, match="cells"):
        replace(crossing, frames=(replace(f, box=None),)).contacts(
            a, b, 1 * nm, exclude_same_residue=True
        )
    with pytest.raises(ValueError, match="identities"):
        crossing.contacts(
            a, replace(b, topology=b.topology[::-1]), 1 * nm, exclude_same_residue=True
        )


def test_same_residue_exclusion(crossing: Trajectory) -> None:
    atoms = tuple(replace(atom, resid=1, resname="SYN") for atom in crossing.atoms)
    trace = replace(
        crossing,
        atoms=atoms,
        frames=tuple(replace(f, atoms=atoms) for f in crossing.frames),
    )
    both = trace.select(indices=[0, 1])
    with pytest.raises(ValueError, match="pairs"):
        trace.contacts(both, both, 1.3 * nm, exclude_same_residue=True)
    assert trace.contacts(both, both, 1.3 * nm, exclude_same_residue=False).counts == (2,)
