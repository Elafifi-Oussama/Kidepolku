"""Optional explicit-solvent CPU protocol. The base import never loads OpenMM."""

from __future__ import annotations

import csv
import json
import math
import warnings
from dataclasses import dataclass, field, replace
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from ._isolated import IsolatedPoint
    from .bio._assignment import Assignment
    from .bio._graph import Conformer

from ._engine import Dynamics, estimate, fresh, record
from ._minimum import MinimumReport, minimize
from ._prepare_protein import prepare, seeded_preparation, validate_source
from ._restraint import Point, SpringReading, position
from .academic import Result
from .bio import Protein
from .ensembles import NPT, Ensemble
from .lammps.parse import Thermo
from .molecule import Atom
from .report import Report
from .simulation import Simulation
from .system import Box
from .units import K, Quantity, bar, fs, kg, kJ_per_mol, m, nm


@dataclass(frozen=True)
class Amber14:
    """Amber ff14SB protein parameters distributed with OpenMM."""


@dataclass(frozen=True)
class TIP3P:
    """Amber14 TIP3P water with its matching monovalent ion definitions."""


@dataclass(frozen=True)
class ProteinRun(Dynamics):
    """NPT estimates and a DCD trajectory in angstroms with periodic boxes."""

    density: Result
    minimization: MinimumReport = field(kw_only=True)
    measurements: dict[str, Any] = field(default_factory=dict, kw_only=True, repr=False)

    _record_sha256: str = field(default="", kw_only=True, repr=False)

    @classmethod
    def open(cls, directory: str | Path) -> ProteinRun:
        """Verify and reopen a trusted prepared-chain NPT block without running OpenMM."""
        from ._protein_checkpoint import reopen

        return reopen(Path(directory))

    def npt_window(self, *following: ProteinRun, discard: int = 0) -> dict[str, Any]:
        """Diagnose consecutive checkpoint blocks as one correlated NPT trajectory."""
        from ._protein_checkpoint import window

        return window((self, *following), discard)

    def protein_stability(self, *following: ProteinRun, discard: int = 0) -> dict[str, Any]:
        """Describe Cα fluctuations, size, backbone H bonds and DSSP on saved NPT frames."""
        from ._protein_stability import analyze

        return analyze((self, *following), discard)

    def review_extension(self, *, steps: int) -> dict[str, Any]:
        """Inspect the checkpoint identity, fixed settings and additional NPT time."""
        from ._protein_checkpoint import review

        return review(self, steps)

    def extend_npt(
        self,
        *,
        steps: int,
        reviewed: bool = False,
        directory: str | Path | None = None,
    ) -> ProteinRun:
        """Resume the native checkpoint into a new directory without repeating warmup."""
        from ._protein_checkpoint import extend

        return extend(self, steps, reviewed, directory)

    @property
    def results(self) -> tuple[Result, ...]:
        """Return common observables and mass density."""
        return (*super().results, self.density)


@dataclass(frozen=True)
class ProteinSimulation:
    """Review a specific structure, then minimise and warm up before NPT sampling."""

    protein: Protein
    force_field: Amber14
    water: TIP3P
    ensemble: Ensemble
    timestep: Quantity
    seed: int
    nvt_steps: int
    reviewed: bool = False

    def check(self) -> Report:
        """Reject unsupported physical combinations before loading an engine."""
        r = Report()
        if not isinstance(self.ensemble, NPT):
            r.error(
                "ensemble",
                "This protocol requires NPT after NVT.",
                "Choose NPT with temperature and pressure.",
            )
        else:
            r = self.ensemble.check()
            for bath in (self.ensemble.thermostat, self.ensemble.barostat):
                if bath is not None and getattr(bath, "coupling_time", None) is not None:
                    r.error(
                        "controls",
                        "Custom coupling times are unsupported.",
                        "Use the documented Langevin and Monte Carlo controls.",
                    )
            if (
                self.ensemble.pressure is not None
                and r.ok
                and self.ensemble.pressure.to(bar).value <= 0
            ):
                r.error(
                    "pressure", "Positive pressure is required.", "Review the NPT target."
                )
        if type(self.force_field) is not Amber14 or type(self.water) is not TIP3P:
            r.error(
                "model",
                "Unsupported force field and water combination.",
                "Use Amber14() and TIP3P() together.",
            )
        dt = r.scalar("timestep", self.timestep, fs)
        if dt is not None and dt > 2:
            r.error(
                "timestep",
                "Step exceeds 2 fs with constrained hydrogen bonds.",
                "Use 1 or 2 fs.",
            )
        if type(self.seed) is not int or not 1 <= self.seed <= 2147483645:
            r.error(
                "seed",
                "Seed must be an integer from 1 through 2147483645.",
                "Reserve two following seeds for dynamics.",
            )
        if type(self.nvt_steps) is not int or self.nvt_steps < 1:
            r.error("nvt", "A positive integer NVT warmup is required.", "Set nvt_steps.")
        try:
            validate_source(self.protein)
        except ValueError as exc:
            r.error("structure", str(exc), "Use a reviewed 1UBQ chain A from RCSB.")
        r.warn(
            "review",
            "Downloaded structures are not automatically simulation-ready. Review 1UBQ A73–76 low occupancies, gaps, waters and pH 7 protonation.",
            "Check the deposited coordinates and preparation assumptions.",
        )
        if self.reviewed is not True:
            r.error(
                "approval",
                "Structure review is required.",
                "Set reviewed=True only after reviewing the model choices.",
            )
        return r

    def run(self, steps: int, backend: OpenMM) -> ProteinRun:
        """Sample the NPT segment only, with at least one barostat attempt."""
        report = self.check()
        if not report.ok:
            raise ValueError(str(report))
        if not isinstance(backend, OpenMM):
            raise ValueError("This protein protocol requires OpenMM().")
        if type(steps) is not int or steps < 25 or steps % 5:
            raise ValueError("Use at least 25 NPT steps in multiples of five.")
        return backend._protein(self, steps, report)


@dataclass(frozen=True)
class OpenMMLangevin:
    """Explicit CPU Langevin-middle protocol for neutral, monatomic argon."""

    every: int
    directory: str | Path | None

    def __post_init__(self) -> None:
        if type(self.every) is not int or self.every <= 0:
            raise ValueError("Choose a positive integer sampling stride in steps.")

    def execute(self, simulation: Simulation, steps: int) -> Dynamics:
        """Save temperature, trajectory and half-step velocities on the same clock."""
        from ._openmm_lj import execute

        return execute(simulation, steps, self.directory, bath=self)


@dataclass(frozen=True)
class OpenMM:
    """Run on OpenMM's CPU platform in a fresh local directory."""

    directory: str | Path | None = None

    @staticmethod
    def langevin_middle(
        *, every: int = 1, directory: str | Path | None = None
    ) -> OpenMMLangevin:
        """Select NVT with friction equal to the inverse thermostat coupling time."""
        return OpenMMLangevin(every, directory)

    def execute(self, simulation: Simulation, steps: int) -> Dynamics:
        """Run the shared NVE Lennard-Jones protocol."""
        from ._openmm_lj import execute

        return execute(simulation, steps, self.directory)

    def isolated_ligand(self, model: Assignment, geometry: Conformer) -> IsolatedPoint:
        """Evaluate the assigned control as an isolated nonperiodic single point."""
        from ._isolated import single_point

        return single_point(model, geometry, self.directory)

    def restrain_position(
        self, site: Atom, *, reference: Point, spring: Quantity, box: Box
    ) -> SpringReading:
        """Evaluate one static periodic position restraint on OpenMM Reference."""
        return position(self.directory, site, reference, spring, box)

    def _protein(self, spec: ProteinSimulation, steps: int, report: Report) -> ProteinRun:
        try:
            mm = import_module("openmm")
            import_module("openmm.app")
            import_module("pdbfixer")
        except ImportError as exc:
            raise RuntimeError(
                "Install the optional dependencies with pip install 'kidepolku[openmm]'."
            ) from exc
        platform = mm.Platform.getPlatformByName("CPU")
        directory = fresh(self.directory, "openmm")
        with seeded_preparation(spec.seed):
            model, ff, preparation = prepare(spec.protein, directory, spec.seed, platform)
        ensemble = spec.ensemble
        assert (
            isinstance(ensemble, NPT)
            and ensemble.temperature is not None
            and ensemble.pressure is not None
        )
        temp = ensemble.temperature.to(K).value
        pressure = ensemble.pressure.to(bar).value
        timestep = spec.timestep.to(fs).value
        return self._propagate(
            model,
            _periodic_system(ff, model.topology),
            directory,
            preparation,
            str(report),
            temp=temp,
            pressure=pressure,
            timestep=timestep,
            seed=spec.seed,
            nvt_steps=spec.nvt_steps,
            steps=steps,
            prepared=False,
        )

    def _propagate(
        self,
        model: Any,
        system: Any,
        directory: Path,
        preparation: dict[str, Any],
        check: str,
        *,
        temp: float,
        pressure: float,
        timestep: float,
        seed: int,
        nvt_steps: int,
        steps: int,
        prepared: bool,
    ) -> ProteinRun:
        """Share one minimization, NVT and NPT implementation across protein inputs."""
        mm, app = map(import_module, ("openmm", "openmm.app"))
        u = mm.unit
        platform = mm.Platform.getPlatformByName("CPU")
        nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
        net = math.fsum(
            nonbonded.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
            for i in range(system.getNumParticles())
        )
        if not math.isclose(net, 0, abs_tol=1e-6):
            raise ValueError(f"Solvated cell is not neutral ({net:g} e). Review the ions.")
        preparation["net_charge_e"] = net
        spring = preparation.get("ca_spring_kJ_mol_nm2")
        if spring is not None:
            from ._protein_measure import ca_springs

            anchors = ca_springs(mm, preparation["ca_indices"], model.positions, spring)
            system.addForce(anchors)
        barostat = mm.MonteCarloBarostat(pressure * u.bar, temp * u.kelvin, 0)
        barostat.setRandomNumberSeed(seed + 2)
        system.addForce(barostat)
        integrator = mm.LangevinMiddleIntegrator(
            temp * u.kelvin, 1 / u.picosecond, timestep * u.femtosecond
        )
        integrator.setRandomNumberSeed(seed + 1)

        def save(name: str, obj: Any) -> None:
            (directory / name).write_text(mm.XmlSerializer.serialize(obj), encoding="utf-8")

        save("integrator.xml", integrator)
        save("nvt.xml", system)
        properties = {"Threads": "1", "DeterministicForces": "true"}
        sim = app.Simulation(model.topology, system, integrator, platform, properties)
        context = sim.context
        context.setPositions(model.positions)
        if prepared:
            sim.saveState(str(directory / "initial.xml"))
        stop = minimize(context, cap=100, tolerance=10 * kJ_per_mol / nm)
        context.setVelocitiesToTemperature(temp * u.kelvin, seed)
        context.applyVelocityConstraints(integrator.getConstraintTolerance())
        sim.saveState(str(directory / "minimized.xml"))
        ca_frames = []
        if prepared:
            from ._protein_measure import ca_positions

            ca_frames.append(ca_positions(context, preparation["ca_indices"], u))
        sim.step(nvt_steps)
        sim.saveState(str(directory / "after-nvt.xml"))
        bias = None
        if spring is not None:
            bias = (
                context.getState(getEnergy=True, groups={31})
                .getPotentialEnergy()
                .value_in_unit(u.kilojoule_per_mole)
            )
            anchors.setGlobalParameterDefaultValue(0, 0.0)
            context.setParameter("k_ca", 0.0)
        barostat.setFrequency(25)
        save("npt.xml", system)
        context.reinitialize(preserveState=True)
        if spring is not None and context.getParameter("k_ca") != 0:
            raise ValueError("The Cα restraint was not released before NPT.")
        return _sample_npt(
            sim,
            directory,
            preparation,
            stop,
            steps=steps,
            nvt_steps=nvt_steps,
            check=check,
            temp=temp,
            pressure=pressure,
            timestep=timestep,
            seed=seed,
            ca_frames=ca_frames,
            bias=bias,
        )


def _sample_npt(
    sim: Any,
    directory: Path,
    preparation: dict[str, Any],
    stop: MinimumReport,
    *,
    steps: int,
    nvt_steps: int,
    check: str,
    temp: float,
    pressure: float,
    timestep: float,
    seed: int,
    ca_frames: list[Any],
    bias: float | None,
    parent: dict[str, Any] | None = None,
) -> ProteinRun:
    """Write one NPT block. Its first observation follows the starting state by five steps."""
    from ._protein_measure import ca_positions

    mm, app = map(import_module, ("openmm", "openmm.app"))
    u = mm.unit
    context = sim.context
    start = context.getStepCount()
    prepared = bool(ca_frames)
    platform = context.getPlatform()
    properties = {
        key: platform.getPropertyValue(context, key)
        for key in ("Threads", "DeterministicForces")
    }
    system = sim.system
    (barostat,) = (f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat))
    mass = sum(
        system.getParticleMass(i).value_in_unit(u.dalton)
        for i in range(system.getNumParticles())
    )
    dof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    gas = u.MOLAR_GAS_CONSTANT_R.value_in_unit(u.kilojoules_per_mole / u.kelvin)
    trajectory = directory / "npt.dcd"
    rows: list[tuple[float, ...]] = []
    volumes: list[float] = []
    with (
        trajectory.open("xb") as stream,
        (directory / "npt.csv").open("x", newline="") as out,
    ):
        dcd = app.DCDFile(
            stream,
            sim.topology,
            timestep * u.femtosecond,
            firstStep=start + 5,
            interval=5,
        )
        writer = csv.writer(out)
        writer.writerow(
            (
                "npt_step",
                "K",
                "bar",
                "potential_kJ_mol",
                "kinetic_kJ_mol",
                "total_kJ_mol",
                "kg_m3",
                "volume_nm3",
            )
        )
        for step in range(5, steps + 1, 5):
            sim.step(5)
            obs = context.getState(
                getPositions=True, getEnergy=True, enforcePeriodicBox=True
            )
            dcd.writeModel(
                obs.getPositions(), periodicBoxVectors=obs.getPeriodicBoxVectors()
            )
            volume = obs.getPeriodicBoxVolume().value_in_unit(u.nanometer**3)
            pe = obs.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
            ke = obs.getKineticEnergy().value_in_unit(u.kilojoules_per_mole)
            p = barostat.computeCurrentPressure(context).value_in_unit(u.bar)
            rows.append(
                (2 * ke / (dof * gas), p, pe, ke, pe + ke, mass / volume / 0.602214076)
            )
            if prepared:
                if (
                    obs.getStepCount() != start + step
                    or not math.isclose(
                        obs.getTime().value_in_unit(u.picosecond),
                        (start + step) * timestep / 1000,
                        abs_tol=1e-10,
                    )
                    or not math.isfinite(volume)
                    or volume <= 8
                    or ke < 0
                ):
                    raise ValueError("Invalid NPT clock, volume or kinetic energy.")
                volumes.append(volume)
                ca_frames.append(ca_positions(context, preparation["ca_indices"], u))
            writer.writerow((step, *rows[-1], volume))
    sim.saveState(str(directory / "final.xml"))
    metadata: dict[str, Any] = {}
    if prepared:
        from ._complex_extension import _runtime

        sim.saveCheckpoint(str(directory / "restart.chk"))
        metadata["checkpoint"] = dict(
            schema="protein-npt-v1",
            block=parent["block"] if parent else 0,
            start_step=start,
            end_step=start + steps,
            runtime=_runtime(mm),
            parent=parent,
        )
    names = (
        "Temperature",
        "Pressure",
        "Potential energy",
        "Kinetic energy",
        "Total energy",
        "Density",
    )
    units = (K, bar, kJ_per_mol, kJ_per_mol, kJ_per_mol, kg / m**3)
    thermo = tuple(
        Thermo(
            start + i * 5,
            t * K,
            p * bar,
            pe * kJ_per_mol,
            ke * kJ_per_mol,
            total * kJ_per_mol,
        )
        for i, (t, p, pe, ke, total, _) in enumerate(rows, 1)
    )
    measurements: dict[str, Any] = {}
    if prepared:
        from ._protein_measure import measure

        results, measurements = measure(
            sim.topology,
            preparation,
            rows,
            names,
            units,
            volumes,
            ca_frames,
            bias,
            start_step=start,
        )
        (directory / "measurements.json").write_text(
            json.dumps(measurements, allow_nan=False), encoding="utf-8"
        )
    else:
        results = [
            estimate(name, [row[i] for row in rows], units[i])
            for i, name in enumerate(names)
        ]
    run = ProteinRun(
        directory,
        trajectory,
        *results,
        minimization=stop,
        thermo=thermo,
        timestep=timestep * fs,
        measurements=measurements,
    )
    record(
        directory,
        dict(
            **metadata,
            engine="OpenMM",
            version=version("openmm"),
            build=mm.version.full_version,
            pdbfixer=version("pdbfixer"),
            preparation=preparation,
            platform=platform.getName(),
            properties=properties,
            reviewed=True,
            check=check,
            force_field="amber14/protein.ff14SB.xml",
            water="amber14/tip3p.xml",
            nonbonded="PME",
            cutoff_nm=1,
            ewald_tolerance=0.0005,
            constraints="HBonds and rigid water",
            degrees_of_freedom=dof,
            minimization=stop.record(),
            nvt_steps=nvt_steps,
            npt_steps=steps,
            timestep_fs=timestep,
            sample_every=5,
            target_K=temp,
            target_bar=pressure,
            seed=seed,
            langevin_seed=seed + 1,
            barostat_seed=seed + 2,
            friction_per_ps=1,
            barostat_interval=25,
            trajectory_unit="angstrom",
            pressure_method="instantaneous molecular virial via MonteCarloBarostat",
        ),
        run.results,
    )
    if any(result.uncertainty is None for result in run.results):
        warnings.warn(
            "Standard errors unavailable for some NPT measurements. Check their diagnostics."
            if prepared
            else "Short or constant NPT series. Standard errors unavailable. Run longer.",
            RuntimeWarning,
            stacklevel=2,
        )
    return (
        replace(
            run,
            _record_sha256=sha256((directory / "provenance.json").read_bytes()).hexdigest(),
        )
        if prepared
        else run
    )


def _periodic_system(ff: Any, topology: Any) -> Any:
    app = import_module("openmm.app")
    u = import_module("openmm.unit")
    return ff.createSystem(
        topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1 * u.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        removeCMMotion=True,
        ewaldErrorTolerance=0.0005,
    )
