from kidepolku import J, Pa, Simulation, bar, check_observables, fs, kJ, m, mol, nm, s


def test_single_frame(simulation: Simulation) -> None:
    report = check_observables(
        simulation.system,
        energy=-2 * J,
        forces=[[1 * J / nm] * 3] * 3,
        velocities=[[1 * nm / fs] * 3] * 3,
        pressure=-1 * bar,
    )
    assert report.status == "ok"
    assert {f.code for f in report.findings} == {
        "energy",
        "forces",
        "velocities",
        "pressure",
    }


def test_mixed_errors(simulation: Simulation) -> None:
    report = check_observables(
        simulation.system,
        energy=1 * kJ / mol,
        forces=[[1 * J / nm] * 2] * 3,
        velocities=[[1 * m / s] * 3],
        pressure=1 * nm,
    )
    assert {f.code for f in report.findings if f.severity == "error"} == {
        "energy",
        "pressure",
        "forces.shape",
        "velocities.shape",
    }
    assert "forces[0,0]" in str(
        check_observables(simulation.system, forces=[[1 * Pa] * 3] * 3)
    )
    assert not check_observables(simulation.system).ok
