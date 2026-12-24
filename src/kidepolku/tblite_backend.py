"""Optional tblite calculator for isolated GFN1 and GFN2 single points."""

from __future__ import annotations

import json
from dataclasses import dataclass
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import ClassVar

from .quantum import _CHARGES, ElectronicOutput, QuantumStudy


@dataclass(frozen=True)
class TBLite:
    """Run the Python bindings locally, with no external basis or parameter file."""

    directory: Path | str | None = None
    input_name: ClassVar[str] = "tblite.json"

    def require(self) -> None:
        """Load the compiled binding only for execution."""
        try:
            import_module("tblite.interface")
        except (ImportError, OSError) as exc:
            raise RuntimeError("Install kidepolku[tblite] for this backend.") from exc

    def translate(self, study: QuantumStudy) -> str:
        """Expose calculator inputs in atomic units including electronic temperature."""
        if study.solvent:
            raise ValueError("Implicit ALPB solvent requires the native XTB backend.")
        if study.method not in ("GFN1-xTB", "GFN2-xTB"):
            raise ValueError("TBLite requires GFN1-xTB or GFN2-xTB.")
        request = dict(
            method=study.method,
            numbers=[_CHARGES[s] for s, _ in study.centers],
            positions_bohr=[p for _, p in study.centers],
            charge=study.charge,
            uhf=0,
            temperature_hartree=300 * 1.380649e-23 / 4.3597447222060e-18,
            accuracy=0.1,
        )
        return json.dumps(request, indent=2, allow_nan=False) + "\n"

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """A failed SCC raises a binding error. Do not retry with a different model."""
        np = import_module("numpy")
        calculator = import_module("tblite.interface").Calculator
        args = json.loads((out / self.input_name).read_text())
        calc = calculator(
            args["method"],
            np.array(args["numbers"], dtype="int32"),
            np.array(args["positions_bohr"]),
            charge=float(args["charge"]),
            uhf=args["uhf"],
        )
        calc.set("accuracy", args["accuracy"])
        calc.set("temperature", args["temperature_hartree"])
        calc.set("verbosity", 0)
        result = calc.singlepoint()
        x_mu, y_mu, z_mu = result.get("dipole")
        return ElectronicOutput(
            version("tblite"),
            float(result.get("energy")),
            tuple((float(x), float(y), float(z)) for x, y, z in result.get("gradient")),
            (float(x_mu), float(y_mu), float(z_mu)),
        )
