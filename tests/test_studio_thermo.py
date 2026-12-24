"""Labelled OpenMM and GROMACS measurements in the same Studio analysis path."""

import base64
import hashlib

import pytest

from kidepolku._portable import R
from kidepolku.studio._analysis import analyze
from kidepolku.studio._science import Data

_OPEN = """#"Step","Time (ps)","Potential Energy (kJ/mole)","Kinetic Energy (kJ/mole)","Total Energy (kJ/mole)","Temperature (K)","Box Volume (nm^3)","Density (g/mL)"
20,0.12,-4,3,-1,300,110,1.1
30,0.14,-5,4,-1,305,112,1.08
40,0.16,-5,3,-2,299,111,1.09
"""

_GMX = f"""@ xaxis label "Time (ps)"
@ yaxis label "(kJ/mol), (K), (bar)"
@ s0 legend "Potential"
@ s1 legend "Kinetic En."
@ s2 legend "Total Energy"
@ s3 legend "Temperature"
@ s4 legend "Pressure"
0.000000 -4 3 -1 {2 / R} 10
0.002000 -5 4 -1 {8 / (3 * R)} -1
"""


def read(source: str, metric: str, text: str, **settings: object) -> Data:
    return analyze(
        dict(
            source=source,
            metric=metric,
            files=[base64.b64encode(text.encode()).decode()],
            **settings,
        )
    )


@pytest.mark.parametrize(
    "metric,unit,first",
    [
        ("temperature", "K", 300),
        ("potential_energy", "kJ/mol", -4),
        ("total_energy", "kJ/mol", -1),
        ("kinetic_energy", "kJ/mol", 3),
        ("volume", "nm³", 110),
        ("density", "g/cm³", 1.1),
    ],
)
def test_openmm_recorded_clock(metric: str, unit: str, first: float) -> None:
    result = read("state", metric, _OPEN)
    assert result["steps"] == [20, 30, 40] and result["times_ps"] == [0.12, 0.14, 0.16]
    assert result["values"][0] == first and result["unit"] == unit
    assert result["files_sha256"]["state.csv"] == hashlib.sha256(_OPEN.encode()).hexdigest()
    assert result["sem"] is None and result["warnings"]


@pytest.mark.parametrize(
    "old,new",
    [
        ("Time (ps)", "Time (fs)"),
        ("Temperature (K)", "Box Volume (nm^3)"),
        ("40,", "41,"),
        ("0.14", "0.15"),
        ("0.12", "nan"),
        ("1.09", "inf"),
        ("-4,3,-1", "-4,3,1"),
        ("110,", "0,"),
        ("20,", "2.5,"),
        ("g/mL", "kg/m^3"),
        ("40,0.16", "30,0.16"),
    ],
)
def test_invalid_report(old: str, new: str) -> None:
    with pytest.raises(ValueError):
        read("state", "potential_energy", _OPEN.replace(old, new))


def test_unreported_quantity() -> None:
    with pytest.raises(ValueError, match="did not record"):
        read("state", "pressure", _OPEN)


def test_xvg_bar_to_mpa() -> None:
    report = read("xvg", "pressure", _GMX, timestep_fs=2, atoms=2)
    assert report["values"] == [1, -0.1] and report["unit"] == "MPa"
    assert report["times_ps"] == [0, 0.002] and report["steps"] == [0, 1]
    assert report["files_sha256"]["energy.xvg"] == hashlib.sha256(_GMX.encode()).hexdigest()
    assert report["sem"] is None


@pytest.mark.parametrize(
    "data,dt,atoms",
    [
        (_GMX, 1, 2),
        (_GMX, 2, 3),
        (_GMX.replace("(bar)", "(MPa)"), 2, 2),
        (_GMX.replace("Kinetic En.", "Temperature"), 2, 2),
        (_GMX.replace("-4 3", "-3 3"), 2, 2),
        (_GMX + '@ xaxis label "Time (fs)"', 2, 2),
    ],
)
def test_wrong_xvg_contract(data: str, dt: int, atoms: int) -> None:
    with pytest.raises(ValueError):
        read("xvg", "pressure", data, timestep_fs=dt, atoms=atoms)


def test_explicit_reporter_window() -> None:
    report = read("state", "temperature", _OPEN, discard=1)
    assert report["discarded_samples"] == 1 and report["input_samples"] == 3
    assert report["steps"] == [30, 40] and report["times_ps"] == [0.14, 0.16]
    assert report["mean"] == 302 and report["sem"] is None
    with pytest.raises(ValueError, match="OpenMM sample"):
        read("state", "temperature", _OPEN.replace("20,", "x,"), discard=1)


@pytest.mark.parametrize("discard", [True, -1, 2, 0.5])
def test_invalid_discard(discard: object) -> None:
    with pytest.raises(ValueError):
        read("state", "temperature", _OPEN, discard=discard)


def test_same_window_across_formats() -> None:
    xvg = _GMX + f"0.004000 -5 3 -2 {2 / R} 0\n"
    report = read("xvg", "potential_energy", xvg, timestep_fs=2, atoms=2, discard=1)
    assert report["steps"] == [1, 2] and report["times_ps"] == [0.002, 0.004]
    assert report["values"] == read("state", "potential_energy", _OPEN, discard=1)["values"]


def test_lammps_explicit_discard_and_diagnostics() -> None:
    import random

    rng = random.Random(582)
    log = "LAMMPS\nunits real\ntimestep 2\nthermo_modify norm no\nStep Temp Press PotEng KinEng TotEng\n"
    log += "".join(f"{i * 10} {85 + rng.gauss(0, 1)} 2 -5 1 -4\n" for i in range(500))
    log += "Loop time of 1\n"
    report = read("log", "temperature", log, discard=10)
    assert report["input_samples"] == 500 and len(report["values"]) == 490
    assert report["diagnostics"]["discarded_samples"] == 10
    assert report["steps"][0] == 100
    assert report["sem"] == report["diagnostics"]["reported_sem"]
