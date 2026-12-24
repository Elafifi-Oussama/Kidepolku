"""Simulation inputs and scientific preflight checks. No time integration."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from fractions import Fraction
from typing import TYPE_CHECKING, Protocol, overload

from .ensembles import NPT, NVE, NVT, Ensemble
from .feynman_hibbs import FeynmanHibbsLennardJones
from .lj import LennardJones
from .neon import EDGE, NeonHellmann2021
from .report import Report
from .system import DEFAULT_DISTANCE, System
from .units import K, Quantity, e, fs, nm, ps

if TYPE_CHECKING:
    from ._engine import Dynamics
    from .backends import Backend, DryRun
    from .gromacs import GROMACS
    from .lammps.runner import LAMMPS, LAMMPSRun
    from .openmm_backend import OpenMM, OpenMMLangevin


def _steps_for(duration: Quantity, timestep: Quantity) -> int:
    if not isinstance(duration, Quantity) or not isinstance(timestep, Quantity):
        raise ValueError("Give duration and timestep with time units.")
    dt = Fraction(str(timestep.to(fs).value))
    span = Fraction(str(duration.to(fs).value))
    if dt <= 0 or span <= 0 or (span / dt).denominator != 1:
        raise ValueError("Duration must be a positive whole number of positive timesteps.")
    return int(span / dt)


class Potential(Protocol):
    """Contract for a future per-system potential in energy and energy/length units."""

    def energy(self, system: System) -> Quantity:
        """Return total energy for one configuration."""
        ...

    def forces(self, system: System) -> Sequence[tuple[Quantity, Quantity, Quantity]]:
        """Return one force vector per atom, in system order."""
        ...


@dataclass(frozen=True)
class Simulation:
    """A checkable simulation specification with no implicit physical engine."""

    system: System
    ensemble: Ensemble
    timestep: Quantity
    seed: int | None = None
    potential: (
        Potential | LennardJones | FeynmanHibbsLennardJones | NeonHellmann2021 | None
    ) = None
    min_distance: Quantity = field(default_factory=lambda: DEFAULT_DISTANCE)
    stress_every: int | None = field(default=None, kw_only=True)

    def __post_init__(self) -> None:
        if self.stress_every is not None:
            if type(self.stress_every) is not int or self.stress_every < 1:
                raise ValueError(
                    "Stress sampling needs a positive integer number of steps."
                )
            if not isinstance(self.potential, NeonHellmann2021):
                raise ValueError("Stress sampling requires neon M1 or M3 in LAMMPS.")

    def sample_stress(self, *, every: int) -> Simulation:
        """Return a new study sampling the pressure tensor every N integration steps."""
        if every is None:
            raise ValueError("Stress sampling needs a positive integer number of steps.")
        return replace(self, stress_every=every)

    def check(
        self, backend: LAMMPS | OpenMM | OpenMMLangevin | GROMACS | None = None
    ) -> Report:
        """Collect all independent scientific checks without invoking a potential."""
        report = Report()
        if isinstance(self.ensemble, (NVE, NVT, NPT)):
            report = self.ensemble.check()
        else:
            report.error(
                "ensemble",
                "The requested ensemble is unsupported.",
                "Choose NVE, NVT or NPT.",
            )
        step = report.scalar("timestep", self.timestep, fs)
        if step is not None:
            hydrogen = any(atom.symbol == "H" for atom in self.system.atoms())
            limit = 1 if hydrogen else 2
            reason = "hydrogen sites are present" if hydrogen else "constraints are unknown"
            if step > limit:
                report.warn(
                    "timestep.large",
                    f"{step:g} fs exceeds the {limit} fs screening threshold because {reason}.",
                    f"Start at or below {limit} fs and verify constraints and energy drift.",
                )
            else:
                report.passed("timestep", f"{step:g} fs is within the screening threshold.")
        if self.seed is None:
            report.warn(
                "seed.missing",
                "No seed was recorded for reproducibility.",
                "Set an explicit integer seed before production.",
            )
        elif type(self.seed) is not int or self.seed < 0:
            report.error(
                "seed.invalid",
                "The seed must be a nonnegative integer.",
                "Use an integer such as seed=42.",
            )
        else:
            report.passed("seed", f"Seed {self.seed} recorded.")
        charge = self.system.inspect().total_charge
        if charge is None:
            report.warn(
                "charge.unknown",
                "Some atomic charges are missing. Net charge is unknown.",
                "Assign charges from a verified model in atom order.",
            )
        elif abs(charge.value) > 1e-6:
            report.warn(
                "charge.net",
                f"The periodic cell has net charge {charge}.",
                "Review the charge model, counterions and electrostatic boundary conditions.",
            )
        else:
            report.passed("charge", f"Net charge {charge} is within 1e-6 e of zero.")
        if report.scalar("min_distance", self.min_distance, nm) is not None:
            pair = self.system.first_overlap(self.min_distance)
            if pair is not None:
                report.error(
                    "overlap",
                    f"Atoms {pair.i} and {pair.j} are {pair.distance} apart, below {self.min_distance}.",
                    "Check XYZ units and placement. Pack distinct molecules before dynamics.",
                )
            else:
                report.passed(
                    "overlap",
                    f"No pair closer than {self.min_distance} under periodic boundaries.",
                )
        from .gromacs import GROMACS, clock_error
        from .lammps.runner import LAMMPS
        from .openmm_backend import OpenMM, OpenMMLangevin

        if backend is not None and not isinstance(
            backend, (GROMACS, LAMMPS, OpenMM, OpenMMLangevin)
        ):
            report.error(
                "engine.dynamics",
                "This engine does not support Simulation dynamics.",
                "Choose LAMMPS, OpenMM or GROMACS.",
            )
            return report
        if isinstance(backend, GROMACS) and step is not None:
            if problem := clock_error(self.timestep.to(ps).value):
                report.findings.append(problem)
        if isinstance(backend, LAMMPS):
            from .lammps.inputs import input_errors

            report.findings.extend(input_errors(self))

        if isinstance(self.potential, NeonHellmann2021):
            neon = self.potential
            report.warn(
                "m1.table",
                "The M1 table has an energy jump near 1.2 angstrom.",
                "Keep pairs at least 1.21 angstrom apart. Inspect screen.txt for table warnings.",
            )
            if (
                not isinstance(self.ensemble, NVT)
                or not isinstance(self.ensemble.temperature, Quantity)
                or self.ensemble.temperature.unit.dimensions != K.dimensions
                or self.ensemble.temperature != neon.temperature
            ):
                report.error(
                    "m1.temperature", "M1 requires NVT at 30.26 K.", "Set NVT(30.26*K)."
                )
            if any(
                a.symbol != "Ne" or a.mass != neon.mass or a.charge != 0 * e
                for a in self.system.atoms()
            ):
                report.error(
                    "m1.species",
                    "M1 requires neutral natural Ne.",
                    "Use Ne with 20.1797 g/mol and charge=0*e.",
                )
            if neon.three_body:
                if self.system.inspect().atoms < 3:
                    report.error(
                        "m3.atoms",
                        "M3 requires at least three atoms.",
                        "Supply a neon trimer or larger system.",
                    )
                if isinstance(backend, LAMMPS) and report.ok:
                    from .lammps.ne3 import verified_root

                    try:
                        verified_root(backend.neon_plugin)
                    except (ValueError, OSError) as exc:
                        report.error(
                            "m3.plugin",
                            str(exc),
                            "Set neon_plugin to the original plugin directory.",
                        )
            cutoff = EDGE[1] if neon.three_body else neon.cutoff
            if 2 * cutoff.to(nm).value >= min(self.system.box.lengths_nm):
                report.error(
                    f"{neon.model.lower()}.cutoff",
                    f"{neon.model} cutoff reaches half the box.",
                    f"Use box sides above {2 * cutoff}.",
                )
            if self.system.first_overlap(neon.dynamics_minimum) is not None:
                report.error(
                    "m1.core",
                    "M1 has an energy jump near 1.2 angstrom.",
                    "Keep separations at least 1.21 angstrom for dynamics.",
                )
        if isinstance(self.potential, FeynmanHibbsLennardJones):
            model = self.potential
            if (
                not isinstance(self.ensemble, NVT)
                or not isinstance(self.ensemble.temperature, Quantity)
                or self.ensemble.temperature.unit.dimensions != K.dimensions
                or self.ensemble.temperature != model.temperature
            ):
                report.error(
                    "fh2.temperature",
                    "FH2 requires NVT at the fixed potential temperature.",
                    "Match the NVT target to the FH2 temperature.",
                )
            if any(atom.mass != 2 * model.reduced_mass for atom in self.system.atoms()):
                report.error(
                    "fh2.mass",
                    "FH2 reduced mass must equal half the site mass.",
                    "Set identical site masses and the corresponding reduced mass.",
                )
            if model.cutoff > 4 * model.sigma or 2 * model.cutoff.to(nm).value >= min(
                self.system.box.lengths_nm
            ):
                report.error(
                    "fh2.cutoff",
                    "FH2 table cutoff exceeds 4 sigma or reaches half the box.",
                    "Use a shorter cutoff or a larger box.",
                )
            if self.system.first_overlap(model.inner_radius) is not None:
                report.error(
                    "fh2.core",
                    "Initial pair inside the FH2 table core.",
                    "Keep all pair distances at least 0.65 sigma.",
                )
        if (
            isinstance(self.ensemble, NVE) and self.ensemble.shared_velocities is not False
        ) or (backend is not None and not isinstance(backend, LAMMPS)):
            from ._portable import validate

            validate(self, report, langevin=isinstance(backend, OpenMMLangevin))
        elif isinstance(backend, LAMMPS) and isinstance(self.ensemble, NPT):
            report.error(
                "lammps.ensemble", "LAMMPS NPT is unsupported.", "Select NVE or NVT."
            )
        return report

    def steps_for(self, duration: Quantity) -> int:
        """Translate a duration to whole timesteps without rounding the request."""
        return _steps_for(duration, self.timestep)

    @overload
    def run(
        self, *, duration: Quantity, backend: GROMACS | OpenMM | OpenMMLangevin
    ) -> Dynamics: ...
    @overload
    def run(self, *, duration: Quantity, backend: LAMMPS) -> LAMMPSRun: ...
    @overload
    def run(self, *, duration: Quantity, backend: Backend | None = None) -> DryRun: ...
    @overload
    def run(self, steps: int, backend: GROMACS | OpenMM | OpenMMLangevin) -> Dynamics: ...
    @overload
    def run(self, steps: int, backend: LAMMPS) -> LAMMPSRun: ...
    @overload
    def run(self, steps: int, backend: Backend | None = None) -> DryRun: ...

    def run(
        self,
        steps: int | None = None,
        backend: Backend | LAMMPS | GROMACS | OpenMM | OpenMMLangevin | None = None,
        *,
        duration: Quantity | None = None,
    ) -> DryRun | LAMMPSRun | Dynamics:
        """Execute only an explicit engine. Local and Slurm remain dry runs."""
        from .backends import DryRun, Local
        from .gromacs import GROMACS
        from .lammps.runner import LAMMPS
        from .openmm_backend import OpenMM, OpenMMLangevin

        if duration is not None:
            if steps is not None:
                raise ValueError("Specify either steps or duration, never both.")
            steps = self.steps_for(duration)
        if steps is None:
            raise ValueError("Specify steps or duration.")
        if isinstance(backend, (LAMMPS, GROMACS, OpenMM, OpenMMLangevin)):
            return backend.execute(self, steps)

        if type(steps) is not int or steps <= 0:
            raise ValueError("Plan a positive integer number of steps.")
        if backend is not None and not callable(getattr(backend, "render", None)):
            raise ValueError(
                "Choose LAMMPS, OpenMM or GROMACS for dynamics or a planning backend."
            )
        report = self.check()
        if not report.ok:
            raise ValueError(
                f"Resolve the following setup errors before planning:\n{report}"
            )
        target = Local() if backend is None else backend
        return DryRun(self, steps, target, report, target.render(self, steps))
