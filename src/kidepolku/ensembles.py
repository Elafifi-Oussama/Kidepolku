"""Declarative control settings for three common statistical ensembles."""

from dataclasses import dataclass, field

from .report import Report
from .units import K, Pa, Quantity, fs


@dataclass(frozen=True)
class Thermostat:
    """Request temperature control, optionally declaring a coupling time."""

    coupling_time: Quantity | None = None


@dataclass(frozen=True)
class Barostat:
    """Request pressure control, optionally declaring a coupling time."""

    coupling_time: Quantity | None = None


@dataclass(frozen=True)
class NVE:
    """Constant particle number, volume and energy in an isolated system."""

    thermostat: Thermostat | None = None
    barostat: Barostat | None = None

    initial_temperature: Quantity | None = None
    shared_velocities: bool = False

    def check(self) -> Report:
        """Check that no bath exchanges energy or changes the cell."""
        report = Report()
        if self.initial_temperature is not None:
            report.scalar("initial_temperature", self.initial_temperature, K)
        if self.thermostat is not None or self.barostat is not None:
            report.error(
                "nve.controls",
                "NVE cannot maintain fixed energy with bath controls.",
                "Remove the thermostat and barostat or choose NVT or NPT.",
            )
        else:
            report.passed("ensemble", "NVE has no bath controls.")
        return report


@dataclass(frozen=True)
class NVT:
    """Constant particle number, volume and target temperature."""

    temperature: Quantity | None = None
    thermostat: Thermostat | None = field(default_factory=Thermostat)
    pressure: Quantity | None = None
    barostat: Barostat | None = None

    def check(self) -> Report:
        """Validate the heat bath and reject a pressure target at fixed volume."""
        report = _temperature(self.temperature, self.thermostat)
        if self.pressure is not None or self.barostat is not None:
            report.error(
                "nvt.pressure",
                "NVT fixes volume. A target pressure or barostat conflicts with it.",
                "Remove pressure controls or select NPT with a variable box.",
            )
        if report.ok:
            report.passed("ensemble", f"NVT with target temperature {self.temperature}.")
        return report


@dataclass(frozen=True)
class NPT:
    """Constant particle number, pressure and temperature with a variable cell."""

    temperature: Quantity | None = None
    pressure: Quantity | None = None
    thermostat: Thermostat | None = field(default_factory=Thermostat)
    barostat: Barostat | None = field(default_factory=Barostat)
    fixed_volume: bool = False

    def check(self) -> Report:
        """Require pressure and temperature targets, both baths and variable volume."""
        report = _temperature(self.temperature, self.thermostat)
        pressure = report.scalar("pressure", self.pressure, Pa, positive=False)
        if pressure is not None and pressure <= 0:
            report.warn(
                "pressure.range",
                f"Target pressure is {self.pressure}.",
                "Confirm vacuum or tension is intended and check phase stability.",
            )
        if not isinstance(self.barostat, Barostat):
            report.error(
                "barostat",
                "NPT needs a barostat to adjust pressure.",
                "Supply Barostat() or choose NVT.",
            )
        elif self.barostat.coupling_time is not None:
            report.scalar("barostat.coupling_time", self.barostat.coupling_time, fs)
        if self.fixed_volume:
            report.error(
                "npt.volume",
                "A fixed box prevents NPT pressure control.",
                "Allow volume changes or choose NVT.",
            )
        if report.ok:
            report.passed(
                "ensemble",
                f"NPT targets {self.temperature} and {self.pressure} with a variable box.",
            )
        return report


def _temperature(value: Quantity | None, control: Thermostat | None) -> Report:
    report = Report()
    report.scalar("temperature", value, K)
    if not isinstance(control, Thermostat):
        report.error(
            "thermostat",
            "A temperature target needs a thermostat.",
            "Supply Thermostat() or use NVE.",
        )
    elif control.coupling_time is not None:
        report.scalar("thermostat.coupling_time", control.coupling_time, fs)
    return report


Ensemble = NVE | NVT | NPT
