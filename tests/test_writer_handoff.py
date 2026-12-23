"""Round-trip actual OpenMM coordinates and test the precision of independent fits."""

import json
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    NVE,
    Atom,
    Box,
    K,
    LennardJones,
    OpenMM,
    Simulation,
    System,
    Trajectory,
    e,
    fs,
    g_per_mol,
    nm,
    ps,
)

pytest.importorskip("MDAnalysis")


def test_writer_evidence(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    sim = Simulation(
        System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        NVE(initial_temperature=85 * K, shared_velocities=True),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = sim.run(20, backend=OpenMM(tmp_path))
    trace = run.read_trajectory()
    assert trace.frame_indices == tuple(range(21))
    assert trace.frames[-1].time == 0.02 * ps
    assert trace.select(element="Ar").indices == tuple(range(216))
    assert trace.atoms[-1].serial == 216
    assert trace.unwrap().frames[0].positions[0][0].value == pytest.approx(
        next(iter(sim.system.atoms())).coordinates_nm()[0], abs=2e-7
    )
    assert trace == Trajectory.open(tmp_path / "system.pdb", run.trajectory)
    side = tmp_path / "trajectory.dcd.atoms.json"
    data = json.loads(side.read_bytes())
    data["image_flags"][2][0][0] += 1
    side.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="SHA-256"):
        run.read_trajectory()


def test_writer_boundary_crossing(tmp_path: Path) -> None:
    mm = pytest.importorskip("openmm")
    a = Atom("Ar", (0.00001 * nm, 0 * nm, 0 * nm), 0 * e, 39.948 * g_per_mol)
    b = replace(a, position=(0.99999 * nm, 1 * nm, 1 * nm))
    sim = Simulation(
        System.from_atoms([a, b], Box.cubic(2 * nm)),
        NVE(initial_temperature=85 * K, shared_velocities=True),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )
    with pytest.warns(RuntimeWarning):
        run = sim.run(6, backend=OpenMM(tmp_path))
    trace = run.read_trajectory()
    flags = trace.frames[-1].image_flags
    assert flags is not None and any(i for site in flags for i in site)
    final = mm.XmlSerializer.deserialize((tmp_path / "final.xml").read_text())
    for xyz, expected in zip(
        trace.unwrap().frames[-1].positions,
        final.getPositions().value_in_unit(mm.unit.nanometer),
        strict=True,
    ):
        assert [x.value for x in xyz] == pytest.approx(list(expected), abs=2e-7)


def test_planar_fit_against_double_precision_qcp_on_mdtraj_input() -> None:
    np = pytest.importorskip("numpy")
    md = pytest.importorskip("mdtraj")
    rotation = pytest.importorskip("MDAnalysis.analysis.align").rotation_matrix
    root = Path(__file__).parent / "fixtures" / "trajectory"
    pdb, dcd = root / "backbone.pdb", root / "backbone.dcd"
    trace = Trajectory.open(pdb, dcd).unwrap()
    probe = trace.select(element="O")
    fit = probe.not_()
    rmsf = trace.rmsf(probe, fit=fit, reference=1)
    with pytest.warns(RuntimeWarning):
        rmsd = trace.align(fit, reference=1).rmsd(probe, align=False, reference=1)
    other = md.load_dcd(str(dcd), top=str(pdb))
    images = np.array(
        json.loads((root / "backbone.dcd.atoms.json").read_text())["image_flags"]
    )
    coords = other.xyz.astype(float) + images * other.unitcell_lengths[:, None, :]
    centered = coords - coords[:, fit.indices].mean(axis=1, keepdims=True)
    ref = centered[1, fit.indices]
    oxy = np.array(
        [
            row[list(probe.indices)] @ rotation(row[list(fit.indices)], ref)[0].T
            for row in centered
        ]
    )
    d = np.sqrt(np.sum((oxy - oxy[1]) ** 2, axis=2).mean(axis=1))
    f = np.sqrt(np.sum((oxy - oxy.mean(axis=0)) ** 2, axis=2).mean(axis=0))
    assert max(abs(d - [x.value for x in rmsd.values])) < 1e-6
    assert max(abs(f - [x.value for x in rmsf.values])) < 1e-6
