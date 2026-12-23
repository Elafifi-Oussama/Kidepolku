"""Optional local PySCF adapter for a closed-shell energy and analytic gradient."""

from __future__ import annotations

import json
from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
from typing import ClassVar

from .quantum import ElectronicOutput, QuantumStudy


@dataclass(frozen=True)
class PySCF:
    """PySCF Python API, with an inspectable JSON description of its arguments."""

    directory: Path | str | None = None
    input_name: ClassVar[str] = "pyscf.json"

    def require(self) -> None:
        """Require PySCF only when executing a quantum calculation."""
        try:
            import_module("pyscf")
        except ImportError as exc:
            raise RuntimeError("Install kidepolku[pyscf] for this backend.") from exc

    def translate(self, study: QuantumStudy) -> str:
        """Generate the PySCF API arguments in input order."""
        if study.method == "PBE":
            raise ValueError("PBE with GTH pseudopotentials requires CP2K.")
        if study.basis is None:
            raise ValueError("This method needs XTB, TBLite or MOPAC.")
        args = dict(
            molecule=dict(
                atom=study.centers,
                unit="Bohr",
                charge=study.charge,
                spin=study.multiplicity - 1,
                basis=study.basis.lower(),
                symmetry=False,
                cart=False,
            ),
            driver="RHF" if study.method == "RHF" else "RKS",
            conv_tol=1e-10,
            conv_tol_grad=1e-7,
            max_cycle=100,
        )
        if study.method == "PBE0":
            args.update(xc="pbe0", grid_level=5, grid_response=True)
        return json.dumps(args, indent=2, allow_nan=False) + "\n"

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Check electron count, order and convergence before taking derivatives."""
        pyscf = import_module("pyscf")
        args = json.loads((out / self.input_name).read_text())
        with (out / "pyscf.log").open("x") as log:
            mol = pyscf.gto.Mole()
            mol.stdout = log
            mol.build(parse_arg=False, dump_input=False, verbose=4, **args["molecule"])
            if mol.nelectron != study.electrons or any(
                mol.atom_symbol(i) != symbol
                or max(abs(a - b) for a, b in zip(mol.atom_coord(i), point, strict=True))
                > 1e-10
                for i, (symbol, point) in enumerate(study.centers)
            ):
                raise ValueError("PySCF electron count, atom order or coordinates changed.")
            if args["driver"] == "RHF":
                solver = pyscf.scf.RHF(mol)
            else:
                solver = import_module("pyscf.dft").RKS(mol, xc=args["xc"])
                solver.grids.level = args["grid_level"]
            solver.chkfile = None
            solver.conv_tol = args["conv_tol"]
            solver.conv_tol_grad = args["conv_tol_grad"]
            solver.max_cycle = args["max_cycle"]
            energy = solver.kernel()
            if not solver.converged:
                raise RuntimeError(f"PySCF did not converge. Inspect {out / 'pyscf.log'}.")
            derivative = solver.nuc_grad_method()
            if "grid_response" in args:
                derivative.grid_response = args["grid_response"]
            gradient = derivative.kernel()
            x_mu, y_mu, z_mu = solver.dip_moment(unit="AU", verbose=0)
        return ElectronicOutput(
            pyscf.__version__,
            float(energy),
            tuple((float(x), float(y), float(z)) for x, y, z in gradient),
            (float(x_mu), float(y_mu), float(z_mu)),
        )
