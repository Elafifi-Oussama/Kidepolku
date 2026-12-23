"""Block standard errors for regularly spaced, post-equilibration thermo samples."""

import math
import statistics
import warnings
from dataclasses import dataclass

from ..academic import Result
from ..diagnostics import Diagnostics, diagnose
from ..units import Quantity
from .parse import Thermo


@dataclass(frozen=True)
class Sampling:
    """Sampling window and the number of equal, consecutive blocks actually used."""

    discard_through_step: int
    first_step: int
    last_step: int
    samples: int
    block_size: int
    complete_blocks: int
    excluded_tail: int
    warnings: tuple[str, ...]


def summarize(
    rows: tuple[Thermo, ...],
    *,
    thermo_every: int,
    equilibration_fraction: float,
    block_size: int,
) -> tuple[Sampling, tuple[Result, ...]]:
    """Exclude the initial window, then estimate SE from equal non-overlapping blocks."""
    if type(block_size) is not int or block_size < 2:
        raise ValueError("Use at least two thermo samples per block.")
    if not 0 <= equilibration_fraction < 1:
        raise ValueError("Choose an equilibration fraction in [0, 1).")
    if thermo_every <= 0 or len(rows) < 2 or rows[-1].step <= 0:
        raise ValueError(
            "Supply a positive interval and a completed run with at least two rows."
        )
    cutoff = math.floor(rows[-1].step * equilibration_fraction)
    eligible = [r for r in rows if r.step > cutoff]
    # LAMMPS also prints the final step when it is off the regular sampling grid.
    regular = [r for r in eligible if r.step % thermo_every == 0]
    if any(
        b.step - a.step != thermo_every for a, b in zip(regular, regular[1:], strict=False)
    ):
        raise ValueError("Cannot block average irregular thermo output.")
    nblocks = len(regular) // block_size
    enough = nblocks >= 5 and nblocks * block_size >= 50
    selected = regular[: nblocks * block_size] if enough else regular or eligible
    problems = []
    if not enough:
        problems.append(
            f"Too few data for a block standard error ({len(regular)} regular samples, {nblocks} complete blocks). Require at least 5 blocks and 50 samples. Run longer."
        )
    note = (
        f"Mean over {len(selected)} samples from step {selected[0].step} to {selected[-1].step}. "
        f"Discarded through step {cutoff}."
    )

    def estimate(name: str, values: list[Quantity]) -> Result:
        unit = values[0].unit
        numbers = [q.to(unit).value for q in values]
        error = None
        if enough:
            means = [
                statistics.fmean(numbers[i : i + block_size])
                for i in range(0, len(numbers), block_size)
            ]
            se = statistics.stdev(means) / math.sqrt(nblocks)
            if se > 0:
                error = se * unit
            else:
                problems.append(
                    f"Identical block means for {name}. Standard error is unresolved."
                )
        method = (
            f"Block SE from {nblocks} blocks of {block_size}. Independence unverified."
            if error is not None
            else "Standard error unavailable."
        )
        return Result(name, statistics.fmean(numbers) * unit, error, f"{note} {method}")

    results = (
        estimate("Temperature", [r.temperature for r in selected]),
        estimate("Pressure", [r.pressure for r in selected]),
        estimate("Potential energy", [r.potential_energy for r in selected]),
        estimate("Kinetic energy", [r.kinetic_energy for r in selected]),
        estimate("Total energy", [r.total_energy for r in selected]),
    )
    for problem in problems:
        warnings.warn(problem, RuntimeWarning, stacklevel=2)
    return Sampling(
        cutoff,
        selected[0].step,
        selected[-1].step,
        len(selected),
        block_size,
        nblocks,
        len(eligible) - len(selected),
        tuple(problems),
    ), results


def diagnose_thermo(
    rows: tuple[Thermo, ...],
    timestep: Quantity,
    observable: str,
    discard: int,
) -> Diagnostics:
    """Use actual saved steps for the diagnostic, including step zero if present."""
    if observable not in (
        "temperature",
        "pressure",
        "potential_energy",
        "kinetic_energy",
        "total_energy",
    ):
        raise ValueError(
            "Choose temperature, pressure, potential_energy, kinetic_energy or total_energy."
        )
    return diagnose(
        [getattr(row, observable) for row in rows],
        times=[row.step * timestep for row in rows],
        discard=discard,
    )
