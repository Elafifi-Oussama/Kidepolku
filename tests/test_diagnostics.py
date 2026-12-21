"""Fixed scalar controls for M25. No external data or simulation required."""

import json
import math
import statistics
from random import Random
from typing import cast

import pytest

from kidepolku import K, MPa, Quantity, UnitError, bar, diagnose, fs, kJ_per_mol, nm, ps
from kidepolku.diagnostics import Diagnostics, _window


def _samples(kind: str, seed: int, n: int) -> list[float]:
    rng = Random(seed)
    x = rng.gauss(0, 1)
    result = []
    for i in range(n):
        if i:
            z = rng.gauss(0, 1)
            x = 0.8 * x + 0.6 * z if kind == "ar" else z
        trend = 0.0
        if kind == "drift":
            trend = 10 * i / (n - 1)
        elif kind == "transient" and i < 900:
            trend = 8.0
        result.append(10 + x + trend)
    return result


def _pressure(kind: str, seed: int, n: int) -> list[Quantity]:
    return [x * MPa for x in _samples(kind, seed, n)]


def test_independent_noise() -> None:
    data = _pressure("iid", 2027, 100_000)
    # This fixed seed also demonstrates a false alarm at a one-SEM threshold.
    report = diagnose(data, interval=50 * fs)
    delta = abs(report.first_half.mean - report.second_half.mean)
    assert report.g == pytest.approx(1, abs=0.1)
    assert report.naive_sem.value == pytest.approx(
        statistics.stdev(x.value for x in data) / math.sqrt(len(data))
    )
    assert report.corrected_sem.value == pytest.approx(report.naive_sem.value, rel=0.05)
    assert report.difference_sem < delta < 2 * report.difference_sem
    assert not report.warnings and report.uncertainty == report.corrected_sem


def test_ar_control() -> None:
    data = _pressure("ar", 0, 100_000)
    report = diagnose(data, interval=50 * fs)
    assert not report.warnings
    assert report.g == pytest.approx((1 + 0.8) / (1 - 0.8), rel=0.20)
    assert report.effective_sample_size == pytest.approx(len(data) / report.g)
    assert report.effective_sample_size < len(data) / 7
    assert report.autocorrelation_time.value == pytest.approx((report.g - 1) * 25)
    assert report.autocorrelation_time.unit == fs
    assert report.uncertainty == report.corrected_sem
    assert report.corrected_sem.value == pytest.approx(
        report.naive_sem.value * math.sqrt(report.g)
    )
    for window in (report.window, report.first_half, report.second_half):
        assert window.mean.unit == window.corrected_sem.unit == window.naive_sem.unit == MPa
    assert report.difference_sem.value == pytest.approx(
        math.hypot(
            report.first_half.corrected_sem.value, report.second_half.corrected_sem.value
        )
    )
    assert "correlation-corrected SEM" in str(report)


def test_ar_median_50_seeds() -> None:
    # METHOD_TESTING_STRATEGY.md fixes the size, coefficient and 20% gate.
    estimates = [
        _window(_samples("ar", seed, 100_000), 0, 100_000, MPa).g for seed in range(50)
    ]
    assert statistics.median(estimates) == pytest.approx(9, rel=0.20)


def test_linear_drift() -> None:
    with pytest.warns(RuntimeWarning, match="Possible drift"):
        report = diagnose(_pressure("drift", 52, 5000), interval=50 * fs)
    assert report.drift
    assert report.second_half.mean - report.first_half.mean > 2 * report.difference_sem
    assert report.uncertainty is None
    assert "±" not in repr(report)
    assert report.provenance["reported_sem"] is None
    assert any("effective samples" in text for text in report.warnings)


def test_transient_suggestion_never_changes_window() -> None:
    data = _pressure("transient", 53, 5000)
    with pytest.warns(RuntimeWarning, match="Diagnostic suggestion only"):
        report = diagnose(data, interval=50 * fs, suggest_discard=True)
    assert report.window.start == 0 and report.window.stop == 5000
    assert report.mean.value == pytest.approx(statistics.fmean(q.value for q in data))
    # The transient exceeds one SEM but not two. Low effective count still blocks it.
    delta = abs(report.first_half.mean - report.second_half.mean)
    assert report.difference_sem < delta < 2 * report.difference_sem
    assert not report.drift and report.uncertainty is None
    assert any("effective samples" in message for message in report.warnings)
    start = report.suggested_discard
    assert start is not None and 900 <= start < 2500
    reviewed = diagnose(data, interval=50 * fs, discard=start)
    assert reviewed.mean.value == pytest.approx(10, abs=0.1)
    assert reviewed.uncertainty is not None
    assert reviewed.suggested_discard is None
    record = json.loads(json.dumps(reviewed.provenance, allow_nan=False))
    assert record["discarded_samples"] == record["first_half"]["start"] == start
    assert record["second_half"]["stop_exclusive"] == len(data)
    assert record["window"]["g"] == reviewed.g
    assert record["window"]["effective_sample_size"] == reviewed.effective_sample_size
    assert record["window"]["unit"] == "MPa"
    assert record["reported_sem"] == reviewed.uncertainty.value
    assert "ACF" in record["method"]


@pytest.mark.parametrize(
    ("kind", "seed", "size"),
    [
        ("iid", 2027, 100_000),
        ("ar", 0, 100_000),
        ("drift", 52, 5000),
        ("transient", 53, 5000),
    ],
)
def test_pymbar_reference(kind: str, seed: int, size: int) -> None:
    reference = pytest.importorskip("pymbar.timeseries")
    np = pytest.importorskip("numpy")
    samples = _samples(kind, seed, size)
    expected = reference.statistical_inefficiency(
        np.asarray(samples), fast=False, mintime=3
    )
    assert _window(samples, 0, size, MPa).g == pytest.approx(expected, rel=1e-10, abs=1e-10)


def test_invalid_windows() -> None:
    with pytest.raises(ValueError, match="Too short"):
        diagnose(_pressure("iid", 0, 99), interval=1 * fs)
    with pytest.raises(ValueError, match="Too short"):
        diagnose(_pressure("iid", 0, 100), interval=1 * fs, discard=1)
    with pytest.raises(ValueError, match="Constant"):
        diagnose([1 * K] * 100, interval=1 * fs)
    with pytest.raises(ValueError, match="Constant"):
        diagnose([1 * K] * 50 + [2 * K] * 50, interval=1 * fs)
    for count in (-1, True):
        with pytest.raises(ValueError, match="Discard"):
            diagnose([1 * K] * 100, interval=1 * fs, discard=count)


@pytest.mark.parametrize("bad", [math.nan, math.inf, -math.inf])
def test_nonfinite(bad: float) -> None:
    with pytest.raises(ValueError, match="finite"):
        bad * MPa
    with pytest.raises(ValueError, match="finite"):
        diagnose([1 * MPa] * 99 + [cast(Quantity, bad)], interval=1 * fs)


def test_spacing() -> None:
    data = _pressure("ar", 0, 1000)
    times = [i * ps for i in range(len(data))]
    with pytest.raises(ValueError, match="interval"):
        diagnose(data)
    with pytest.raises(ValueError, match="interval"):
        diagnose(data, times=times, interval=1 * ps)
    with pytest.raises(ValueError, match="positive"):
        diagnose(data, interval=0 * ps)
    with pytest.raises(UnitError):
        diagnose(data, interval=2 * nm)
    with pytest.raises(ValueError, match="per sample"):
        diagnose(data, times=times[1:])
    for value in (8, 9, 10.5):
        times[10] = value * ps
        with pytest.raises(ValueError, match="uniform"):
            diagnose(data, times=times)


def test_odd_window_and_units() -> None:
    data = [1 * MPa, 11 * bar] * 100 + [1 * MPa]
    report = diagnose(data, times=[i * 50 * fs for i in range(len(data))])
    assert report.interval == 0.05 * ps
    assert report.mean.unit == MPa
    assert report.mean.value == pytest.approx(211 / 201)
    assert report.first_half.stop == report.second_half.start == 100
    assert report.second_half.stop == 201
    assert report.g >= 1
    assert report.corrected_sem >= report.naive_sem
    for unit in (K, kJ_per_mol, nm):
        other = diagnose([x.value * unit for x in data], interval=0.05 * ps)
        assert other.mean.unit == other.corrected_sem.unit == unit
    with pytest.raises(UnitError):
        diagnose([1 * K] + data, interval=1 * ps)


def test_slow_oscillation_without_half_shift() -> None:
    period = [math.sin(2 * math.pi * i / 500) * K for i in range(500)]
    with pytest.warns(RuntimeWarning, match="effective samples"):
        result = diagnose(period * 2, interval=1 * ps)
    assert not result.drift and result.effective_sample_size < 20
    assert result.uncertainty is None


def test_unresolved_lag_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    # Exercise the censoring rule cheaply with an AR tail longer than the cap.
    monkeypatch.setattr("kidepolku.diagnostics._MAX_LAG", 4)
    with pytest.warns(RuntimeWarning, match="lag limit"):
        result = diagnose(_pressure("ar", 0, 2000), interval=1 * ps)
    assert result.window.last_lag == 4 and result.window.truncated
    assert result.uncertainty is None


@pytest.mark.parametrize(("kind", "old", "new"), [("iid", 301, 46), ("ar", 311, 49)])
def test_stationary_false_alarms(kind: str, old: int, new: int) -> None:
    # Same seeds, windows and ACF estimator for the two decision rules.
    previous = current = 0
    for seed in range(1000):
        samples = _samples(kind, seed, 4096)
        report = Diagnostics(
            _window(samples, 0, 4096, MPa),
            _window(samples, 0, 2048, MPa),
            _window(samples, 2048, 4096, MPa),
            50 * fs,
        )
        delta = abs(report.first_half.mean - report.second_half.mean)
        previous += delta > report.difference_sem
        assert report.drift == (delta > 2 * report.difference_sem)
        current += report.drift
    assert (previous, current) == (old, new)
