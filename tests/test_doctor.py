"""Presence detection does not execute scientific or shell code."""

import subprocess
from unittest.mock import patch

from kidepolku import engines


def test_discovery() -> None:
    with (
        patch("kidepolku._discovery.shutil.which", return_value=None),
        patch("kidepolku._discovery.find_spec", return_value=None),
        patch.dict("os.environ", {"KIDEPOLKU_ORCA": ""}),
        patch("subprocess.run") as launch,
    ):
        items = engines()
        assert {info.name for info in items} == {
            "XTB",
            "PySCF",
            "NWChem",
            "CP2K",
            "TBLite",
            "MOPAC",
            "ORCA",
            "Psi4",
            "DFTBPlus",
            "QuantumEspresso",
            "OpenMM",
            "LAMMPS",
            "GROMACS",
        }
        assert not any(info.detected for info in items)
        assert [x.name for x in items if "quantum" in x.tasks] == [
            "XTB",
            "PySCF",
            "NWChem",
            "CP2K",
            "TBLite",
            "MOPAC",
            "ORCA",
            "Psi4",
            "DFTBPlus",
            "QuantumEspresso",
        ]
        assert [x.name for x in items if "optimize" in x.tasks] == [
            "XTB",
            "PySCF",
            "TBLite",
            "Psi4",
            "DFTBPlus",
        ]
        assert [x.name for x in items if "frequencies" in x.tasks] == [
            "PySCF",
            "TBLite",
            "Psi4",
            "DFTBPlus",
        ]
        launch.assert_not_called()


def test_doctor_command() -> None:
    result = subprocess.check_output(["kidepolku", "doctor"], text=True)
    for info in engines():
        line = next(row for row in result.splitlines() if row.startswith(info.name))
        assert ("FOUND" if info.detected else "MISSING") in line
    assert "No calculation" in result and "kidepolku[openff]" in result
