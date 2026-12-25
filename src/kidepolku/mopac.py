"""Local PM7 heat of formation and Cartesian forces from MOPAC AUX."""

from __future__ import annotations

import re
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from ._electronic_io import check_centers, invoke, number, vectors
from ._engine import native_text
from .quantum import BOHR_NM, HARTREE_KJ_MOL, ElectronicOutput, QuantumStudy


@dataclass(frozen=True)
class MOPAC:
    """One neutral PM7 gradient. The reported scalar is heat of formation."""

    executable: str = "mopac"
    directory: Path | str | None = None
    input_name: ClassVar[str] = "point.mop"

    def require(self) -> str:
        """Check for a locally installed executable before reserving output."""
        path = shutil.which(self.executable)
        if not path:
            raise FileNotFoundError("Install OpenMOPAC and put mopac on PATH.")
        return str(Path(path).absolute())

    def translate(self, study: QuantumStudy) -> str:
        """1SCF fixes the geometry. The flags request derivatives on all axes."""
        if study.method != "PM7" or study.charge:
            raise ValueError("MOPAC requires neutral PM7 in this profile.")
        rows = [
            "PM7 1SCF GRADIENTS AUX(PRECISION=9) XYZ CHARGE=0 PRECISE",
            "Kidepolku PM7",
            "",
        ]
        for atom in study.molecule.atoms:
            xyz = " ".join(f"{10 * v:.14f} 1" for v in atom.coordinates_nm())
            rows.append(f"{atom.symbol} {xyz}")
        return "\n".join([*rows, "", ""])

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Retain the native AUX and check termination separately from the exit code."""
        invoke(self.require(), self.input_name, out)
        return parse(study, native_text(out / "point.out"), native_text(out / "point.aux"))


def parse(study: QuantumStudy, log: str, aux: str) -> ElectronicOutput:
    """Convert kcal/mol and kcal/mol/angstrom to the common atomic-unit transport."""
    if (
        log.count("SCF FIELD WAS ACHIEVED") != 1
        or "== MOPAC DONE ==" not in log
        or "END OF MOPAC PROGRAM" not in aux
    ):
        raise ValueError("Expected one completed, converged MOPAC calculation.")

    def field(name: str, size: int = 0) -> list[str]:
        suffix = rf"\[0*{size}\]" if size else ""
        matches = re.findall(
            r"(?m)^[ \t]*" + re.escape(name) + suffix + r"=([^\n]*(?:\n[ \t]+[^=\n]+$)*)",
            aux,
        )
        if len(matches) != 1 or len(matches[0].split()) != (size or 1):
            raise ValueError(f"Missing, duplicate or incomplete MOPAC field {name}.")
        return str(matches[0]).split()

    count = len(study.centers)
    if (
        field("METHOD") != ["PM7"]
        or int(field("NUM_ELECTRONS")[0]) != study.active_electrons
    ):
        raise ValueError("MOPAC method or electron count mismatch.")
    symbols = field("ATOM_EL", count)
    for name in ("ATOM_X", "ATOM_X_OPT"):
        coords = field(name + ":ANGSTROMS", 3 * count)
        check_centers(study, symbols, [number(x) / (10 * BOHR_NM) for x in coords])
    scale = 4.184 / HARTREE_KJ_MOL
    heat = number(field("HEAT_OF_FORMATION:KCAL/MOL")[0])
    gradients = field("GRADIENTS:KCAL/MOL/ANGSTROM", 3 * count)
    return ElectronicOutput(
        field("MOPAC_VERSION")[0],
        heat * scale,
        vectors([number(x) * scale * 10 * BOHR_NM for x in gradients], count),
    )
