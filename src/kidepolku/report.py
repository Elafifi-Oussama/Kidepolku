"""Structured, readable findings shared by simulations and experiments."""

from dataclasses import dataclass, field
from typing import Literal

from .molecule import magnitude
from .units import Quantity, Unit, UnitError

Severity = Literal["error", "warning", "ok"]


@dataclass(frozen=True)
class Finding:
    """One stable rule code, its outcome and an optional corrective action."""

    code: str
    severity: Severity
    message: str
    fix: str = ""

    def __str__(self) -> str:
        suffix = f" Fix: {self.fix}" if self.fix else ""
        return f"[{self.severity.upper()}] {self.code}: {self.message}{suffix}"


@dataclass
class Report:
    """A list of findings. Errors block planning, warnings remain visible."""

    findings: list[Finding] = field(default_factory=list)

    @property
    def status(self) -> Severity:
        """Return the most severe outcome."""
        if any(f.severity == "error" for f in self.findings):
            return "error"
        if any(f.severity == "warning" for f in self.findings):
            return "warning"
        return "ok"

    @property
    def ok(self) -> bool:
        """Return True when the report has no blocking errors."""
        return self.status != "error"

    def error(self, code: str, message: str, fix: str) -> None:
        """Add a problem that must be resolved before proceeding."""
        self.findings.append(Finding(code, "error", message, fix))

    def warn(self, code: str, message: str, fix: str) -> None:
        """Record a scientific concern for the researcher to review."""
        self.findings.append(Finding(code, "warning", message, fix))

    def passed(self, code: str, message: str) -> None:
        """Record a completed check."""
        self.findings.append(Finding(code, "ok", message))

    def scalar(
        self, code: str, value: Quantity | None, unit: Unit, *, positive: bool = True
    ) -> float | None:
        """Validate a required parameter and report the value in its expected unit."""
        if value is None:
            self.error(code, f"Missing {code}.", f"Set {code} using {unit}.")
            return None
        try:
            number = magnitude(value, unit, code)
        except UnitError as exc:
            self.error(code, str(exc), f"Specify {code} in {unit} or a compatible unit.")
            return None
        if positive and number <= 0:
            self.error(
                code,
                f"{code} must be positive, got {value}.",
                f"Use a value above 0 {unit}.",
            )
            return None
        return number

    def __str__(self) -> str:
        return "\n".join(map(str, self.findings))
