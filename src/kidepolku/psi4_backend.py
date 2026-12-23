"""One serial closed-shell Psi4 gradient via the local Psithon interpreter."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from ._electronic_io import check_centers, executable, invoke, number, vectors
from .quantum import ElectronicOutput, QuantumStudy


@dataclass(frozen=True)
class Psi4:
    """RHF with conventional integrals in a researcher-installed Psi4 environment."""

    executable: str = "psi4"
    directory: Path | str | None = None
    input_name: ClassVar[str] = "point.dat"

    def require(self) -> str:
        """Resolve the local installation without starting a calculation."""
        return executable(self.executable)

    def translate(self, study: QuantumStudy) -> str:
        """Only validated tokens and numbers enter the generated Psithon program."""
        if study.method != "RHF" or study.basis not in ("STO-3G", "6-31G"):
            raise ValueError("Psi4 requires RHF with STO-3G or 6-31G.")
        coords = "\n".join(
            f"{s} {x:.15f} {y:.15f} {z:.15f}" for s, (x, y, z) in study.centers
        )
        return f"""memory 512 MB
molecule mol {{
{study.charge} 1
{coords}
units bohr
symmetry c1
no_com
no_reorient
}}
set {{
 basis {study.basis.lower()}
 reference rhf
 scf_type pk
 guess core
 e_convergence 10
 d_convergence 9
 maxiter 100
 fail_on_maxiter true
}}
grad, wfn = gradient('scf', return_wfn=True)
import json
import psi4
# In C1 the RHF alpha density and dipole integrals share the AO basis.
integrals = psi4.core.MintsHelper(wfn.basisset()).ao_dipole()
nuclear = mol.nuclear_dipole()
dipole = [2 * wfn.Da().vector_dot(integrals[i]) + nuclear[i] for i in range(3)]
record = dict(dipole_e_bohr=dipole, version=psi4.__version__, energy=wfn.energy(), gradient=grad.np.tolist(),
              coords=mol.geometry().np.tolist(), symbols=[mol.symbol(i) for i in range(mol.natom())],
              alpha=wfn.nalpha(), beta=wfn.nbeta(), basis=wfn.basisset().name())
with open("point.json","x") as handle:
    json.dump(record, handle)
"""

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Run once and validate the native result before returning forces."""
        path = out / self.input_name
        if path.read_text() != self.translate(study):
            raise ValueError("Changed Psi4 input. Review the study again.")
        invoke(self.require(), ("-i", self.input_name, "-o", "point.out", "-n", "1"), out)
        return parse(
            study, (out / "point.out").read_text(), (out / "point.json").read_text()
        )


def parse(study: QuantumStudy, text: str, raw: str) -> ElectronicOutput:
    """Compare the returned wavefunction with the SCF log and all input centers."""
    data = json.loads(raw)
    energies = re.findall(r"@RHF Final Energy:\s+(\S+)", text)
    if (
        len(energies) != 1
        or text.count("Psi4 exiting successfully") != 1
        or not isinstance(data, dict)
        or not data.get("version")
        or data.get("basis") != study.basis
        or data.get("alpha") != study.electrons // 2
        or data.get("beta") != study.electrons // 2
    ):
        raise ValueError(
            "Expected one successful Psi4 RHF calculation with the requested basis and spin."
        )
    energy = number(str(data.get("energy")))
    if abs(number(energies[0]) - energy) > 1e-8:
        raise ValueError("Inconsistent Psi4 RHF energy.")

    def values(key: str) -> list[float]:
        rows = data.get(key)
        if (
            not isinstance(rows, list)
            or len(rows) != len(study.centers)
            or any(not isinstance(row, list) or len(row) != 3 for row in rows)
        ):
            raise ValueError(f"Expected ordered Psi4 vectors for {key}.")
        return [number(str(x)) for row in rows for x in row]

    check_centers(study, data.get("symbols", []), values("coords"))
    dipole = data.get("dipole_e_bohr")
    if dipole is not None and (not isinstance(dipole, list) or len(dipole) != 3):
        raise ValueError("Invalid Psi4 dipole.")
    return ElectronicOutput(
        data["version"],
        energy,
        vectors(values("gradient"), len(study.centers)),
        vectors([number(str(x)) for x in dipole], 1)[0] if dipole is not None else None,
    )
