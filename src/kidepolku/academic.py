"""Research statements, quantities with uncertainty and explicit evidence links."""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass

from .report import Report
from .units import Quantity, Unit


@dataclass(frozen=True)
class Question:
    """A research question written in the researcher's own words."""

    text: str


@dataclass(frozen=True)
class Hypothesis:
    """A proposed answer that still needs testing."""

    text: str


@dataclass(frozen=True, eq=False)
class Result:
    """A named quantity with absolute uncertainty, e.g. Result("p", p, sigma)."""

    name: str
    value: Quantity
    uncertainty: Quantity | None = None
    uncertainty_note: str = ""

    def __post_init__(self) -> None:
        if not isinstance(self.value, Quantity):
            raise ValueError("A result needs a value with units, for example 1 * bar.")

    @property
    def unit(self) -> Unit:
        """Return the unit attached to this result's value."""
        return self.value.unit

    def check(self) -> Report:
        """Flag missing, negative or dimensionally incompatible uncertainties."""
        report = Report()
        if not self.name.strip():
            report.error(
                "result.name",
                "Unnamed result.",
                "Describe the observable or derived quantity.",
            )
        number = report.scalar("uncertainty", self.uncertainty, self.unit, positive=False)
        if number is not None:
            if number < 0:
                report.error(
                    "uncertainty.negative",
                    f"{self.name} has negative uncertainty.",
                    "Provide an absolute, nonnegative uncertainty.",
                )
            elif number == 0 and not self.uncertainty_note.strip():
                report.warn(
                    "uncertainty.zero",
                    f"{self.name} has zero uncertainty.",
                    "Explain why it is exact or estimate the uncertainty from data.",
                )
        if report.status == "ok":
            report.passed("result", f"{self.name} includes a compatible uncertainty.")
        return report

    def __str__(self) -> str:
        uncertainty = "missing uncertainty"
        if isinstance(self.uncertainty, Quantity):
            uncertainty = str(self.uncertainty)
            if self.uncertainty.unit.dimensions == self.unit.dimensions:
                uncertainty = str(self.uncertainty.to(self.unit))
        note = f" ({self.uncertainty_note})" if self.uncertainty_note else ""
        if self.uncertainty is None:
            return f"{self.name}: {self.value} (missing uncertainty){note}"
        return f"{self.name}: {self.value} ± {uncertainty}{note}"


@dataclass(frozen=True)
class Claim:
    """A statement referencing the actual results registered in an experiment."""

    text: str
    evidence: Sequence[Result] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "evidence", tuple(self.evidence))

    def check(self, results: Sequence[Result]) -> Report:
        """Reject absent, external or incomplete evidence."""
        report = Report()
        if not self.text.strip():
            report.error(
                "claim.text",
                "The claim is empty.",
                "Write the statement supported by the evidence.",
            )
        if not self.evidence:
            report.error(
                "claim.unsupported",
                "This claim has no linked evidence.",
                "Pass evidence=[result] or move it to the hypothesis.",
            )
        elif any(item not in results for item in self.evidence):
            report.error(
                "claim.unregistered",
                "A cited result is outside this experiment.",
                "Register that same result with add_result() first.",
            )
        elif any(not item.check().ok for item in self.evidence):
            report.error(
                "claim.incomplete",
                "The evidence contains an incomplete result.",
                "Resolve result errors before relying on this claim.",
            )
        if report.ok:
            report.passed("claim", "Evidence links refer to registered results.")
        return report


@dataclass(frozen=True)
class Citation:
    """A reference with a bare DOI and optional title."""

    doi: str
    title: str = ""

    def check(self) -> Report:
        """Screen common DOI syntax offline. This cannot confirm registration."""
        report = Report()
        if re.fullmatch(r"10\.[0-9]{4,9}/[-._;()/:A-Za-z0-9]+", self.doi):
            report.passed(
                "citation", "DOI syntax accepted. Registration has not been verified."
            )
        else:
            report.error(
                "citation.doi",
                "Missing or malformed DOI.",
                "Use a bare DOI such as 10.1021/j100308a038 and verify it at doi.org.",
            )
        return report
