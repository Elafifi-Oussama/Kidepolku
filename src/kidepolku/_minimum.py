"""Observation of OpenMM minimization without changing its stopping logic."""

import math
from dataclasses import dataclass
from importlib import import_module
from typing import Any

from .units import Quantity, kJ_per_mol, nm


@dataclass(frozen=True)
class MinimumReport:
    """Observed stopping evidence, not the native optimizer's internal return code."""

    status: str
    force_rms: Quantity
    objective_rms: Quantity | None
    passes: tuple[int, ...]
    constraints: int
    cap: int
    tolerance: Quantity

    def record(self) -> dict[str, object]:
        """Serialize component RMS diagnostics for the run's hashed minimized state."""
        return dict(
            status=self.status,
            force_rms_kJ_mol_nm=self.force_rms.value,
            last_objective_rms_kJ_mol_nm=self.objective_rms.value
            if self.objective_rms is not None
            else None,
            iterations_per_pass=self.passes,
            constraints=self.constraints,
            max_iterations=self.cap,
            tolerance_kJ_mol_nm=self.tolerance.value,
            norm="sqrt(sum of squared Cartesian components / (3N))",
        )


def _rms(components: tuple[float, ...], n: int) -> Quantity:
    if n <= 0 or len(components) != 3 * n:
        raise ValueError("Expected three force components per particle.")
    return math.sqrt(math.fsum(x * x for x in components) / (3 * n)) * (kJ_per_mol / nm)


def minimize(context: Any, *, cap: int, tolerance: Quantity) -> MinimumReport:
    """Collect pass boundaries and the raw post-minimization force on the CPU/Reference route."""
    limit = tolerance.to(kJ_per_mol / nm)
    if type(cap) is not int or cap < 1 or limit.value <= 0:
        raise ValueError("Use a positive cap and force tolerance.")
    mm = import_module("openmm")
    system = context.getSystem()
    n = system.getNumParticles()
    passes: list[int] = []
    last: tuple[float, ...] = ()

    # The optional SWIG base is imported only for an OpenMM run.
    class Reporter(mm.MinimizationReporter):  # type: ignore[misc,name-defined]
        def report(
            self, iteration: int, x: Any, grad: tuple[float, ...], args: Any
        ) -> bool:
            nonlocal last
            if iteration == 0:
                passes.append(0)
            passes[-1] = iteration + 1
            last = tuple(grad)
            return False

    mm.LocalEnergyMinimizer.minimize(context, limit.value, cap, Reporter())
    forces = (
        context.getState(getForces=True)
        .getForces()
        .value_in_unit(mm.unit.kilojoule_per_mole / mm.unit.nanometer)
    )
    rms = _rms(tuple(x for row in forces for x in row), n)
    constraints = system.getNumConstraints()
    if constraints:
        status = "constrained_cap_observed" if cap in passes else "constrained_unverified"
    elif rms <= limit:
        status = "converged_by_force_rms"
    elif cap in passes:
        status = "iteration_cap"
    else:
        status = "stopped_above_tolerance"
    return MinimumReport(
        status, rms, _rms(last, n) if last else None, tuple(passes), constraints, cap, limit
    )
