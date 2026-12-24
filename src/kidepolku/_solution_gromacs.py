"""GROMACS CPU dynamics from the shared, relaxed solution and OpenFF Interchange."""

from __future__ import annotations

import math
import re
import shutil
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

from .ensembles import NPT, Barostat
from .gromacs import (
    _CELL_COMMAND,
    _CELL_TERMS,
    _COMMANDS,
    _SELECTION,
    GROMACS,
    CellSample,
    IsotropicCRescale,
    _call,
    _cell_series,
    _processed,
    _read_xvg,
    clock_error,
)
from .lammps.parse import Thermo
from .units import K, bar, ps

if TYPE_CHECKING:
    from ._solution_openmm import _Packed


def require(engine: GROMACS, dt: float) -> None:
    """Check optional dependencies before assigning charges or preparing the cell."""
    if not shutil.which(engine.executable):
        raise FileNotFoundError(
            "Install GROMACS or set GROMACS(executable=...) to a local gmx."
        )
    if issue := clock_error(dt):
        raise ValueError(str(issue))
    try:
        import_module("MDAnalysis.coordinates.TRR")
    except ImportError as exc:
        raise RuntimeError(
            "Install kidepolku[mdanalysis] to check GROMACS solution TRR files."
        ) from exc


def _topology(out: Path, box: _Packed, u: Any) -> None:
    """Export the same parameters and check charge, mass, labels and multiplicities."""
    path = out / "system.top"
    box.interchange.to_top(path)
    lines = path.read_text().splitlines()
    section = ""
    groups: list[list[list[str]]] = []
    names = []
    copies = []
    for i, line in enumerate(lines):
        text = line.partition(";")[0].strip()
        if not text:
            continue
        if text.startswith("["):
            section = text.strip("[] ")
            if section == "atoms":
                groups.append([])
            continue
        tokens = text.split()
        if section == "defaults":
            if tokens != ["1", "2", "yes", "0.500000", "0.833333"]:
                raise ValueError("Unexpected Interchange 1-4 scaling.")
            # Restore the pinned OFFXML precision lost to the six-place TOP writer.
            lines[i] = "1 2 yes 0.5 0.8333333333"
        elif section == "moleculetype":
            names.append(tokens[0])
        elif section == "atoms":
            groups[-1].append(tokens)
        elif section == "molecules":
            copies.append((tokens[0], int(tokens[1])))
        elif section == "system":
            lines[i] = "Kidepolku explicit TIP3P solution"
    ion_counts = [box.ions.count(symbol) for symbol in ("Na", "Cl") if symbol in box.ions]
    counts = [1, box.waters, *ion_counts]
    if (
        len(names) != len(counts)
        or len(set(names)) != len(counts)
        or copies != list(zip(names, counts, strict=True))
        or [len(g) for g in groups] != [len(box.charges), 3] + [1] * len(ion_counts)
    ):
        raise ValueError("Unexpected solute or solvent count in topology.")
    sites = [
        row
        for group, copies_of_group in zip(groups, counts, strict=True)
        for row in group * copies_of_group
    ]
    expected = box.charges + [-0.834, 0.417, 0.417] * box.waters
    expected.extend(1.0 if symbol == "Na" else -1.0 for symbol in box.ions)
    for i, (row, atom, q) in enumerate(
        zip(sites, box.topology.atoms(), expected, strict=True)
    ):
        if (
            row[4] != atom.name
            or row[3] != atom.residue.name
            or not math.isclose(float(row[6]), q, abs_tol=1e-10, rel_tol=0)
            or not math.isclose(
                float(row[7]),
                box.system.getParticleMass(i).value_in_unit(u.dalton),
                abs_tol=1e-9,
            )
        ):
            raise ValueError(f"GROMACS topology differs at ordered site {i + 1}.")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _controls(
    kelvin: float, dt: float, steps: int, stride: int, seed: int, mesh: list[float]
) -> dict[str, str]:
    alpha, x, y, z = mesh
    # OpenMM defines alpha directly. GROMACS takes the residual erfc(alpha*r_c).
    return dict(
        (key, str(value))
        for key, value in {
            "integrator": "md-vv",
            "nsteps": steps,
            "dt": dt,
            "tcoupl": "V-rescale",
            "tc-grps": "System",
            "nsttcouple": 1,
            "tau-t": 1,
            "ref-t": kelvin,
            "pcoupl": "no",
            "constraints": "none",
            "comm-mode": "Linear",
            "nstcomm": 1,
            "gen-vel": "no",
            "ld-seed": seed,
            # Start from the supplied velocity draw. A VV restart can apply
            # an extra half-kick to the step-zero velocities.
            "continuation": "no",
            "pbc": "xyz",
            "cutoff-scheme": "Verlet",
            "nstlist": 1,
            "verlet-buffer-tolerance": -1,
            "rlist": 0.95,
            "coulombtype": "PME",
            "coulomb-modifier": "None",
            "ewald-rtol": math.erfc(alpha * 0.9),
            "fourier-nx": x,
            "fourier-ny": y,
            "fourier-nz": z,
            "pme-order": 5,
            "rcoulomb": 0.9,
            "vdwtype": "Cut-off",
            "vdw-modifier": "Potential-switch",
            "rvdw-switch": 0.8,
            "rvdw": 0.9,
            "DispCorr": "EnerPres",
            "nstxout": stride,
            "nstvout": steps,
            "nstfout": steps,
            "nstenergy": stride,
            "nstcalcenergy": 1,
            "nstlog": stride,
        }.items()
    )


def _verify_trr(
    path: Path,
    ctx: Any,
    xyz: Any,
    vel: Any,
    series: list[Thermo],
    dt: float,
    stride: int,
    side: float | tuple[float, ...],
    cells: tuple[CellSample, ...] = (),
) -> list[dict[str, float]]:
    """Cross-evaluate native TRR endpoints at their own positions in OpenMM."""
    np = import_module("numpy")
    u = import_module("openmm").unit
    energy = u.kilojoule_per_mole
    n = len(xyz)
    checks = []
    reader = import_module("MDAnalysis.coordinates.TRR")
    with reader.TRRReader(str(path), convert_units=False) as trr:
        if len(trr) != len(series):
            raise ValueError("GROMACS TRR and energy sample counts differ.")
        for i, frame in enumerate(trr):
            step = i * stride
            lengths = np.broadcast_to(
                math.cbrt(cells[i].volume.value) if cells else side, (3,)
            )
            if (
                frame.data["step"] != step
                or not math.isclose(frame.time, step * dt, rel_tol=2e-6, abs_tol=1e-9)
                or frame.dimensions is None
                or min(lengths) <= 1.8
                or not np.allclose(frame.dimensions, [*lengths, 90, 90, 90], rtol=2e-6)
                or not frame.has_positions
                or frame.positions.shape != (n, 3)
                or not np.isfinite(frame.positions).all()
            ):
                raise ValueError("GROMACS TRR clock, periodic box or sites differ.")
            if i not in (0, len(series) - 1):
                continue
            if not frame.has_forces or not np.isfinite(frame.forces).all():
                raise ValueError("Missing or nonfinite endpoint forces.")
            pos = frame.positions.astype(float)
            if i == 0:
                delta = pos - xyz
                if np.max(np.abs(delta - lengths * np.rint(delta / lengths))) > 2e-6:
                    raise ValueError("GROMACS changed initial positions or site order.")
                if not frame.has_velocities:
                    raise ValueError("Missing GROMACS initial velocities.")
                velocity_error = float(np.max(np.abs(frame.velocities - vel)))
                if not velocity_error <= 1e-4:
                    raise ValueError("GROMACS changed initial velocities.")
            if cells:
                ctx.setPeriodicBoxVectors(
                    *(row * u.nanometer for row in frame.triclinic_dimensions.astype(float))
                )
            ctx.setPositions(pos * u.nanometer)
            obs = ctx.getState(getForces=True, getEnergy=True)
            pe = obs.getPotentialEnergy().value_in_unit(energy)
            diff = (
                obs.getForces(asNumpy=True).value_in_unit(energy / u.nanometer)
                - frame.forces
            )
            error = abs(pe - series[i].potential_energy.value)
            rms = float(np.sqrt(np.mean(diff**2)))
            peak = float(np.max(np.abs(diff)))
            checks.append(
                dict(
                    step=step,
                    openmm_kJ_mol=pe,
                    gromacs_kJ_mol=series[i].potential_energy.value,
                    absolute_difference_kJ_mol=error,
                    force_rms_kJ_mol_nm=rms,
                    force_max_kJ_mol_nm=peak,
                )
            )
            if i == 0:
                checks[-1]["initial_velocity_max_nm_ps"] = velocity_error
            if not (error <= 0.002 * n and rms <= 0.1 and peak <= 1.0):
                raise ValueError(
                    f"OpenMM/GROMACS endpoint translation check failed: {checks[-1]}"
                )
    return checks


def execute(
    engine: GROMACS,
    out: Path,
    box: _Packed,
    ctx: Any,
    kelvin: float,
    dt: float,
    steps: int,
    stride: int,
    seed: int,
    target_bar: float | None,
) -> tuple[list[Thermo], tuple[CellSample, ...], dict[str, Any]]:
    """Run native velocity Verlet and stochastic velocity rescaling on the shared cell."""
    mm = import_module("openmm")
    u = mm.unit
    start = ctx.getState(getPositions=True, getVelocities=True)
    xyz = start.getPositions(asNumpy=True).value_in_unit(u.nanometer)
    vel = start.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond)
    n = len(xyz)
    lengths = tuple(
        v.value_in_unit(u.nanometer)[i]
        for i, v in enumerate(box.system.getDefaultPeriodicBoxVectors())
    )
    _topology(out, box, u)
    with (out / "system.gro").open("x", encoding="ascii") as f:
        print("Kidepolku solution in nm and nm/ps", n, sep="\n", file=f)
        for i, site in enumerate(box.topology.atoms()):
            fields = [f"{x:15.10f}" for x in xyz[i]] + [f"{v:15.11f}" for v in vel[i]]
            if any(len(part) != 15 for part in fields):
                raise ValueError("Initial state exceeds the supported GRO precision.")
            f.write(
                f"{site.residue.index + 1:5d}{site.residue.name:<5}{site.name:>5}{i + 1:5d}"
                + "".join(fields)
                + "\n"
            )
        print(*lengths, file=f)
    (nb,) = [
        force for force in box.system.getForces() if isinstance(force, mm.NonbondedForce)
    ]
    mesh = nb.getPMEParametersInContext(ctx)
    controls = _controls(kelvin, dt, steps, stride, seed, mesh)
    pressure_controls = {}
    if target_bar is not None:
        ensemble = NPT(
            temperature=kelvin * K, pressure=target_bar * bar, barostat=Barostat(5 * ps)
        )
        pressure_controls = IsotropicCRescale(4.5e-5 * bar**-1, every=10).controls(ensemble)
        controls.update(pressure_controls)
    (out / "run.mdp").write_text(
        "".join(f"{key} = {value}\n" for key, value in controls.items())
    )
    _call(engine, out, _COMMANDS[:1])
    constraints = box.system.getNumConstraints()
    _processed(
        out,
        {key.lower(): value for key, value in controls.items()},
        3 * n - constraints - 3,
    )
    _call(engine, out, _COMMANDS[1:])
    rows = _read_xvg(
        out / "energy.xvg", steps // stride, dt * stride, n, constraints=constraints
    )
    cells: tuple[CellSample, ...] = ()
    if target_bar is not None:
        _call(engine, out, (_CELL_COMMAND,), selection=_CELL_TERMS, log_name="cell-energy")
        cells = _cell_series(
            out / "cell.xvg", box.mass, dt * stride, steps // stride, math.prod(lengths)
        )
    checks = _verify_trr(out / "run.trr", ctx, xyz, vel, rows, dt, stride, lengths, cells)
    binary = re.search(r"gmx mdrun, (\S+)", (out / "mdrun.txt").read_text())
    if not binary:
        raise ValueError("Could not identify the GROMACS build.")
    return (
        rows,
        cells,
        dict(
            pressure_controls=pressure_controls,
            pressure_method="Native GROMACS energy Pressure" if cells else None,
            cell_command=_CELL_COMMAND if cells else None,
            cell_stdin=_CELL_TERMS if cells else None,
            engine="GROMACS",
            gromacs=binary[1],
            commands=_COMMANDS,
            energy_stdin=_SELECTION,
            integrator="md-vv",
            thermostat="V-rescale",
            coupling_ps=1,
            preparation="OpenFF and OpenMM CPU",
            trajectory_unit="nm",
            reader="MDAnalysis " + version("MDAnalysis"),
            trajectory="run.trr",
            pme_alpha_per_nm_and_grid=mesh,
            endpoint_checks=checks,
            comparison="Absolute energy per cell and Cartesian force differences on the same TRR positions",
        ),
    )
