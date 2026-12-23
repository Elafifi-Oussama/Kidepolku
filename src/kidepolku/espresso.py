"""Small neutral molecules in PWscf, with explicit PAW data and isolated electrostatics."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from ._electronic_io import executable, invoke, library, number, parameters, vectors
from .quantum import ElectronicOutput, QuantumStudy

# SHA-256 of Debian quantum-espresso-data 6.7-3 files, not distributed here.
_UPF = {
    "C": (
        "C.pbe-n-kjpaw_psl.0.1.UPF",
        "edee02c289adea864d21a70d9fa3d40db3d477348030456f5e86ff1ef7aa2aef",
    ),
    "H": (
        "H.pbe-kjpaw.UPF",
        "3dff2b910b26915af44a0849cb7527c9c6e4bc527edcc4050c6ab4056bb01b66",
    ),
    "N": (
        "N.pbe-kjpaw.UPF",
        "3f54d6986e00d7e7beaa44febc1411f053489aaf99fa6bb3ead79eeb8771ed42",
    ),
    "O": (
        "O.pbe-kjpaw.UPF",
        "2b6ba2a535fad72e0dd8046da3f14876a13829f33e398447fc366012bd7b8999",
    ),
}
_MASS = {"O": 15.999, "H": 1.008, "C": 12.011, "N": 14.007}
_SIDE = 22
_WFC = 50
_RHO = 400


def assets(study: QuantumStudy) -> dict[str, str]:
    """Map each required external filename to its verified digest."""
    return dict(_UPF[s] for s, _ in study.centers)


def profile(study: QuantumStudy) -> dict[str, object]:
    """The numerical profile is part of the shared request fingerprint."""
    return dict(
        scope="isolated neutral PBE/PAW single point, fixed nuclei",
        active_electrons=study.active_electrons,
        pseudopotentials_sha256=assets(study),
        cell_side_bohr=_SIDE,
        origin_shift_bohr_per_axis=_SIDE / 2,
        cutoff_Ry=_WFC,
        density_cutoff_Ry=_RHO,
        k_points="gamma",
        isolation="Martyna-Tuckerman",
        scf_threshold_Ry=1e-10,
    )


@dataclass(frozen=True)
class QuantumEspresso:
    """One local pw.x process with the molecular PBE plane-wave profile."""

    executable: str = "pw.x"
    directory: Path | str | None = None
    data_dir: Path | str | None = None
    input_name: ClassVar[str] = "point.in"

    def require(self) -> str:
        """Resolve the local installation without starting a calculation."""
        path = executable(self.executable)
        library(self.data_dir, "KIDEPOLKU_QE_PSEUDO")
        return path

    def check_data(self, study: QuantumStudy, out: Path | None = None) -> None:
        """Check the required hashes before running and again when staging."""
        parameters(library(self.data_dir, "KIDEPOLKU_QE_PSEUDO"), assets(study), out)

    def translate(self, study: QuantumStudy) -> str:
        """Write the reviewed single-point input in the native coordinate unit."""
        if study.method != "PBE" or study.basis != "PW-PAW-50RY":
            raise ValueError(
                "QuantumEspresso requires PBE and the PW-PAW-50RY basis profile."
            )
        if any(abs(x) > 4.5 for _, p in study.centers for x in p):
            raise ValueError(
                "Centre the small molecule within ±4.5 bohr per axis for this fixed Quantum ESPRESSO cell."
            )
        kinds = list(dict.fromkeys(s for s, _ in study.centers))
        species = "\n".join(f"{s} {_MASS[s]} {_UPF[s][0]}" for s in kinds)
        positions = "\n".join(
            s + " " + " ".join(f"{x + _SIDE / 2:.15f}" for x in point)
            for s, point in study.centers
        )
        return f"""&CONTROL
 calculation='scf', prefix='point', pseudo_dir='./', outdir='./',
 tprnfor=.true., disk_io='nowf', verbosity='low'
/
&SYSTEM
 ibrav=1, celldm(1)={_SIDE}.0, nat={len(study.centers)}, ntyp={len(kinds)}, ecutwfc={_WFC}.0, ecutrho={_RHO}.0,
 occupations='fixed', nspin=1, tot_charge=0, nosym=.true., noinv=.true.,
 assume_isolated='mt'
/
&ELECTRONS
 conv_thr=1.0d-10, mixing_beta=0.4, electron_maxstep=120
/
ATOMIC_SPECIES
{species}
ATOMIC_POSITIONS bohr
{positions}
K_POINTS gamma
"""

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Run once and validate the native result before returning forces."""
        self.check_data(study, out)
        return parse(study, invoke(self.require(), ("-in", self.input_name), out))


def parse(study: QuantumStudy, text: str) -> ElectronicOutput:
    """Check low-verbosity output. One Ry is half a hartree."""
    versions = re.findall(r"Program PWSCF v\.(\S+)", text)
    energies = re.findall(r"(?m)^!\s+total energy\s*=\s*(\S+) Ry", text)
    electrons = re.findall(r"number of electrons\s*=\s*(\S+)", text)
    cell = re.findall(r"lattice parameter \(alat\)\s*=\s*(\S+)", text)
    if (
        len(versions) != 1
        or len(energies) != 1
        or text.count("JOB DONE.") != 1
        or text.count("convergence has been achieved") != 1
        or "convergence NOT achieved" in text
        or "Martyna-Tuckerman" not in text
        or not re.search(r"Exchange-correlation=\s+SLA\s+PW\s+PBX\s+PBC", text)
        or len(electrons) != 1
        or number(electrons[0]) != study.active_electrons
        or len(cell) != 1
        or number(cell[0]) != _SIDE
    ):
        raise ValueError(
            "Expected one converged isolated PWscf PBE calculation with the reviewed cell and electrons."
        )
    rows = re.findall(r"(?m)^\s*(\d+)\s+(\w+)\s+tau\(\s*(\d+)\)\s*=\s*\(([^)]+)\)", text)
    label = "Forces acting on atoms (cartesian axes, Ry/au):"
    block = text.partition(label)[2].partition("Total force =")[0]
    forces = re.findall(r"(?m)^\s*atom\s+(\d+)\s+type\s+(\d+)\s+force\s*=([^\n]+)", block)
    if (
        text.count(label) != 1
        or len(rows) != len(study.centers)
        or len(forces) != len(rows)
    ):
        raise ValueError("Missing or repeated PWscf atom or force rows.")
    kinds = list(dict.fromkeys(s for s, _ in study.centers))
    values: list[float] = []
    for i, ((symbol, point), (idx, s, site, xyz), (atom, kind, row)) in enumerate(
        zip(study.centers, rows, forces, strict=True), 1
    ):
        # PWscf prints fractional positions to seven decimal places.
        if (
            s != symbol
            or not i == int(idx) == int(site) == int(atom)
            or int(kind) != kinds.index(s) + 1
            or len(xyz.split()) != 3
            or len(row.split()) != 3
            or any(
                abs(number(v) - 0.5 - x / _SIDE) > 5.1e-8
                for v, x in zip(xyz.split(), point, strict=True)
            )
        ):
            raise ValueError("PWscf atom order, coordinates or force identity changed.")
        values.extend(-number(x) / 2 for x in row.split())
    return ElectronicOutput(
        versions[0], number(energies[0]) / 2, vectors(values, len(rows))
    )
