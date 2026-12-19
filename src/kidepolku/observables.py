"""Runtime boundary checks for values supplied by an external simulation engine."""

from collections.abc import Sequence

from .report import Report
from .system import System
from .units import J, Pa, Quantity, Unit, m, s

Vectors = Sequence[Sequence[Quantity]]


def check_observables(
    system: System,
    *,
    energy: Quantity | None = None,
    forces: Vectors | None = None,
    velocities: Vectors | None = None,
    pressure: Quantity | None = None,
) -> Report:
    """Check supplied single-frame quantities, e.g. check_observables(sys, pressure=p)."""
    report = Report()
    if all(value is None for value in (energy, forces, velocities, pressure)):
        report.error(
            "observables",
            "No observables supplied.",
            "Pass at least one quantity or vector field to check.",
        )
    for name, value, unit in (("energy", energy, J), ("pressure", pressure, Pa)):
        if (
            value is not None
            and report.scalar(name, value, unit, positive=False) is not None
        ):
            report.passed(name, f"{name} has dimensions compatible with {unit}.")
    for name, vectors, unit in (
        ("forces", forces, J / m),
        ("velocities", velocities, m / s),
    ):
        if vectors is not None:
            _check_vectors(report, name, vectors, unit, system.inspect().atoms)
    return report


def _check_vectors(
    report: Report, name: str, rows: Vectors, unit: Unit, atoms: int
) -> None:
    if len(rows) != atoms or any(
        not isinstance(row, Sequence) or len(row) != 3 for row in rows
    ):
        report.error(
            f"{name}.shape",
            f"{name} must have shape ({atoms}, 3).",
            "Supply one Cartesian vector per atom in system order.",
        )
        return
    for i, vector in enumerate(rows):
        for j, value in enumerate(vector):
            if report.scalar(f"{name}[{i},{j}]", value, unit, positive=False) is None:
                return
    report.passed(
        name, f"{atoms} Cartesian vectors have dimensions compatible with {unit}."
    )
