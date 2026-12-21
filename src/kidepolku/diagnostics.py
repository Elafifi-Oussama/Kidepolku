"""Stationarity screens and correlation diagnostics for regularly sampled scalars."""

from __future__ import annotations

import math
import statistics
import sys
import warnings
from collections.abc import Sequence
from dataclasses import dataclass, replace

from .units import Quantity, Unit, ps

_MIN_SAMPLES = 100
_MIN_EFFECTIVE = 20
_MAX_LAG = 4096


class _UnresolvedWindow(ValueError):
    """The measured values can be retained but cannot support a SEM."""


class _ConstantWindow(_UnresolvedWindow):
    """A window whose variance cannot resolve correlations."""


def _dot(a: list[float], b: list[float]) -> float:
    if sys.version_info >= (3, 12):
        return math.sumprod(a, b)
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


@dataclass(frozen=True)
class Window:
    """Descriptive statistics over [start, stop). Both SEMs are diagnostics."""

    start: int
    stop: int
    mean: Quantity
    naive_sem: Quantity
    corrected_sem: Quantity
    g: float
    last_lag: int
    truncated: bool

    @property
    def effective_sample_size(self) -> float:
        """Return the estimated equivalent count of independent observations."""
        return (self.stop - self.start) / self.g

    def _record(self) -> dict[str, object]:
        return {
            "start": self.start,
            "stop_exclusive": self.stop,
            "unit": self.mean.unit.symbol,
            "mean": self.mean.value,
            "naive_sem_comparison_only": self.naive_sem.value,
            "corrected_sem_diagnostic": self.corrected_sem.value,
            "g": self.g,
            "effective_sample_size": self.effective_sample_size,
            "last_included_lag": self.last_lag,
            "lag_limit_reached": self.truncated,
        }


def _window(data: list[float], start: int, stop: int, unit: Unit) -> Window:
    values = data[start:stop]
    n = len(values)
    mean = statistics.fmean(values)
    centered = [x - mean for x in values]
    squares = _dot(centered, centered)
    if squares == 0 or min(values) == max(values):
        raise _ConstantWindow(
            f"Constant window [{start}, {stop}). Correlation and SEM are unresolved."
        )
    # With a common denominator the lag product already includes the
    # finite-record weight (1 - lag/N). Do not apply it a second time.
    correlations = []
    limit = min(n // 2, _MAX_LAG)
    for lag in range(1, limit + 1):
        correlation = _dot(centered[:-lag], centered[lag:]) / squares
        if lag > 3 and correlation <= 0:
            break
        correlations.append(correlation)
    g = max(1.0, 1 + 2 * math.fsum(correlations))
    naive = math.sqrt(squares / (n - 1) / n)
    return Window(
        start,
        stop,
        mean * unit,
        naive * unit,
        (naive * math.sqrt(g)) * unit,
        g,
        len(correlations),
        len(correlations) == limit,
    )


@dataclass(frozen=True)
class Diagnostics:
    """A window review. Use uncertainty for reporting, never the naive SEM."""

    window: Window
    first_half: Window
    second_half: Window
    interval: Quantity
    suggested_discard: int | None = None

    @property
    def mean(self) -> Quantity:
        """Return the descriptive mean, including on a flagged window."""
        return self.window.mean

    @property
    def naive_sem(self) -> Quantity:
        """Return the independent-sample SEM for comparison only."""
        return self.window.naive_sem

    @property
    def corrected_sem(self) -> Quantity:
        """Return the correlation diagnostic, conditional on stationarity."""
        return self.window.corrected_sem

    @property
    def g(self) -> float:
        """Return the estimated statistical inefficiency, floored at one."""
        return self.window.g

    @property
    def effective_sample_size(self) -> float:
        """Return N/g for the requested window."""
        return self.window.effective_sample_size

    @property
    def autocorrelation_time(self) -> Quantity:
        """Return the integrated positive-lag time (g-1) times interval / 2."""
        return ((self.g - 1) / 2) * self.interval

    @property
    def difference_sem(self) -> Quantity:
        """Combine half-window SEMs in quadrature, neglecting cross-half covariance."""
        a, b = self.first_half.corrected_sem, self.second_half.corrected_sem
        return math.hypot(a.value, b.value) * a.unit

    @property
    def drift(self) -> bool:
        """Screen for a change larger than twice the combined corrected SEM."""
        return abs(self.second_half.mean - self.first_half.mean) > 2 * self.difference_sem

    @property
    def warnings(self) -> tuple[str, ...]:
        """Explain why a window cannot support a reported uncertainty."""
        issues = []
        if self.drift:
            issues.append(
                "Possible drift: half means differ by more than twice the combined corrected SEM."
            )
        for label, window in (
            ("full", self.window),
            ("first half", self.first_half),
            ("second half", self.second_half),
        ):
            if window.truncated:
                issues.append(f"Unresolved correlation in {label}: lag limit reached.")
            if window.effective_sample_size < _MIN_EFFECTIVE:
                issues.append(
                    f"Too short in {label}: fewer than {_MIN_EFFECTIVE} effective samples."
                )
        return tuple(issues)

    @property
    def uncertainty(self) -> Quantity | None:
        """Withhold the final SEM on drift, insufficient data or an unresolved tail."""
        return None if self.warnings else self.corrected_sem

    @property
    def provenance(self) -> dict[str, object]:
        """Return JSON-ready evidence of the method, decision and exact sample windows."""
        return {
            "method": "Finite-record ACF sum, stop before first nonpositive lag after 3, g >= 1",
            "sem_method": "Sample SD times sqrt(g/N), conditional on stationarity",
            "time_convention": "(g - 1) * interval / 2",
            "minimum_effective_per_window": _MIN_EFFECTIVE,
            "drift_rule": "Absolute half difference > 2 * hypot(corrected SEMs)",
            "lag_limit": min((self.window.stop - self.window.start) // 2, _MAX_LAG),
            "interval_ps": self.interval.to(ps).value,
            "autocorrelation_time_ps": self.autocorrelation_time.to(ps).value,
            "window": self.window._record(),
            "first_half": self.first_half._record(),
            "second_half": self.second_half._record(),
            "difference_sem": self.difference_sem.value,
            "reported_sem": None if self.uncertainty is None else self.uncertainty.value,
            "drift": self.drift,
            "warnings": self.warnings,
            "suggested_discard_only": self.suggested_discard,
            "discarded_samples": self.window.start,
        }

    def __str__(self) -> str:
        error = self.uncertainty
        if error is None:
            summary = f"Descriptive mean {self.mean}. Uncertainty withheld. " + " ".join(
                self.warnings
            )
        else:
            summary = (
                f"{self.mean} ± {error} (correlation-corrected SEM, "
                f"g={self.g:.4g}, effective N={self.effective_sample_size:.4g})."
            )
        if self.suggested_discard is not None:
            summary += (
                f" Diagnostic suggestion only: start at sample {self.suggested_discard}."
                " This does not establish equilibration."
            )
        return summary

    __repr__ = __str__


def _spacing(
    n: int, interval: Quantity | None, times: Sequence[Quantity] | None
) -> Quantity:
    if (times is None) == (interval is None):
        raise ValueError("Declare a uniform sampling interval or supply time stamps.")
    if times is not None:
        if len(times) != n or not all(isinstance(t, Quantity) for t in times):
            raise ValueError("Supply one time stamp with units per sample.")
        stamps = [t.to(ps).value for t in times]
        dt = (stamps[-1] - stamps[0]) / (n - 1)
        if dt <= 0 or any(
            not math.isclose(b - a, dt, rel_tol=1e-8)
            for a, b in zip(stamps, stamps[1:], strict=False)
        ):
            raise ValueError(
                "Time stamps must be strictly increasing and uniformly spaced. Irregular sampling is unsupported."
            )
        return dt * ps
    if not isinstance(interval, Quantity) or interval.to(ps).value <= 0:
        raise ValueError("Supply a positive sampling interval with time units.")
    return interval


def diagnose(
    series: Sequence[Quantity],
    *,
    interval: Quantity | None = None,
    times: Sequence[Quantity] | None = None,
    discard: int = 0,
    suggest_discard: bool = False,
) -> Diagnostics:
    """Inspect a regular scalar series without silently dropping samples.

    Set interval or supply times. Discard counts leading samples explicitly.
    A suggested start only maximizes effective count among screened candidates.
    Neither that suggestion nor a quiet window establishes equilibration.
    """
    n = len(series)
    if type(discard) is not int or discard < 0:
        raise ValueError("Discard must be a nonnegative integer sample count.")
    if n - discard < _MIN_SAMPLES:
        raise _UnresolvedWindow(f"Too short for g. Retain at least {_MIN_SAMPLES} samples.")
    dt = _spacing(n, interval, times)
    if not all(isinstance(x, Quantity) and math.isfinite(x.value) for x in series):
        raise ValueError("Supply finite scalar samples with units.")
    unit = series[0].unit
    values = [x.value if x.unit == unit else x.to(unit).value for x in series]

    def review(start: int) -> Diagnostics:
        mid = start + (n - start) // 2
        return Diagnostics(
            _window(values, start, n, unit),
            _window(values, start, mid, unit),
            _window(values, mid, n, unit),
            dt,
        )

    report = review(discard)
    if suggest_discard:
        best = report if not report.warnings else None
        for i in range(1, 16):
            start = discard + i * (n - discard) // 20
            if n - start < _MIN_SAMPLES:
                break
            try:
                candidate = review(start)
            except _ConstantWindow:
                # A constant suffix cannot be ranked as independent samples.
                continue
            if not candidate.warnings and (
                best is None or candidate.effective_sample_size > best.effective_sample_size
            ):
                best = candidate
        if best is not None:
            report = replace(report, suggested_discard=best.window.start)
    if report.warnings:
        warnings.warn(str(report), RuntimeWarning, stacklevel=2)
    return report
