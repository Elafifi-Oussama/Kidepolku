"""Explicit, portable records for planned setups. Never capture the environment wholesale."""

from __future__ import annotations

import hashlib
import json
import platform
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

from . import neon
from .backends import DryRun, Local, Slurm
from .ensembles import NPT, NVE, NVT
from .experiment import Experiment
from .feynman_hibbs import FeynmanHibbsLennardJones
from .lammps import fh_table, real, stress
from .lammps.runner import ARGUMENTS, LAMMPS, LAMMPSPlan, LAMMPSRun
from .lj import LennardJones
from .simulation import Simulation
from .units import K, Pa, angstrom, e, fs, g_per_mol, kJ_per_mol, nm


def _source_hash() -> str:
    digest = hashlib.sha256()
    root = Path(__file__).parent
    for path in sorted(root.rglob("*.py")):
        digest.update(
            path.relative_to(root).as_posix().encode() + b"\0" + path.read_bytes() + b"\0"
        )
    return digest.hexdigest()


def _lj_parameters(lj: LennardJones | FeynmanHibbsLennardJones) -> dict[str, float | bool]:
    values: dict[str, float | bool] = {
        "epsilon_kJ_per_mol": lj.epsilon.to(kJ_per_mol).value,
        "sigma_nm": lj.sigma.to(nm).value,
        "cutoff_nm": lj.cutoff.to(nm).value,
        "shift": lj.shift,
    }

    if isinstance(lj, FeynmanHibbsLennardJones):
        values.update(
            temperature_K=lj.temperature.to(K).value,
            reduced_mass_g_per_mol=lj.reduced_mass.to(g_per_mol).value,
            order=lj.order,
        )
    return values


def _lj_record(lj: LennardJones | FeynmanHibbsLennardJones) -> dict[str, object]:
    active = _lj_parameters(lj)
    record: dict[str, object] = {"name": "lj/cut", **active, "tail": False}
    if isinstance(lj, FeynmanHibbsLennardJones):
        record.update(
            name="FeynmanHibbsLennardJones",
            coefficient_nm2=lj.coefficient.value,
            source=lj.source,
            limits=lj.limits,
            order_convention="highest retained power of hbar",
        )
    entry = lj.preset
    if entry is not None:
        defaults = _lj_parameters(entry.defaults)
        record["preset"] = {
            "name": entry.name,
            "substance": entry.substance,
            "database_version": entry.database_version,
            "form": entry.form,
            "source": entry.source,
            "notes": entry.notes,
            "defaults": defaults,
            "overrides": {k: v for k, v in active.items() if v != defaults[k]},
        }
    return record


def _inputs(simulation: Simulation) -> dict[str, object]:
    ensemble = simulation.ensemble
    controls: dict[str, object] = {"name": "NVE"}
    if isinstance(ensemble, NVE) and ensemble.initial_temperature is not None:
        controls["initial_temperature_K"] = ensemble.initial_temperature.to(K).value
        if ensemble.shared_velocities:
            controls["shared_velocities"] = (
                "Gaussian, remove COM, rescale to 3N-3 degrees of freedom"
            )
    if isinstance(ensemble, (NVT, NPT)):
        controls["name"] = "NPT" if isinstance(ensemble, NPT) else "NVT"
        if ensemble.temperature is not None:
            controls["temperature_K"] = ensemble.temperature.to(K).value
        if ensemble.thermostat is not None:
            t = ensemble.thermostat.coupling_time
            controls["thermostat"] = {
                "coupling_fs": t.to(fs).value if t is not None else None
            }
    if isinstance(ensemble, NPT):
        controls["fixed_volume"] = ensemble.fixed_volume
        if ensemble.pressure is not None:
            controls["pressure_Pa"] = ensemble.pressure.to(Pa).value
        if ensemble.barostat is not None:
            t = ensemble.barostat.coupling_time
            controls["barostat"] = {
                "coupling_fs": t.to(fs).value if t is not None else None
            }
    molecules = []
    for molecule in simulation.system.molecules:
        molecules.append(
            {
                "xyz_sha256": molecule.source_sha256,
                "bonds": [[b.i, b.j] for b in molecule.bonds],
                "atoms": [
                    {
                        "symbol": a.symbol,
                        **(
                            {"mass_g_per_mol": a.mass.to(g_per_mol).value}
                            if a.mass is not None
                            else {}
                        ),
                        "position_nm": a.coordinates_nm(),
                        "charge_e": a.charge.to(e).value if a.charge is not None else None,
                    }
                    for a in molecule.atoms
                ],
            }
        )
    potential: object = (
        "provided, unevaluated" if simulation.potential is not None else None
    )
    if isinstance(simulation.potential, (LennardJones, FeynmanHibbsLennardJones)):
        potential = _lj_record(simulation.potential)
    elif isinstance(simulation.potential, neon.NeonHellmann2021):
        m1 = simulation.potential
        potential = dict(
            name="NeonHellmann2021",
            model=m1.model,
            order=2,
            temperature_K=m1.temperature.to(K).value,
            mass_g_per_mol=m1.mass.to(g_per_mol).value,
            source=m1.source,
            doi=neon.DOI,
            version=neon.VERSION,
            license="CC BY 4.0",
            table_sha256=neon.SHA256,
            cutoff_nm=m1.cutoff.to(nm).value,
            switch_start_nm=m1.switch_start.to(nm).value,
            additional_shift=False,
            dynamics_minimum_angstrom=m1.dynamics_minimum.to(angstrom).value,
            excluded_interval_rows=[1277, 1278],
        )
        if m1.three_body:
            potential["ne3"] = dict(
                surface_doi="10.1063/5.0324867",
                fh_correction=False,
                atm_nu_K_A9=neon.NU.value,
                damping_b_Ainv=neon.DAMPING.value,
                edge_A=[r.value for r in neon.EDGE],
                geometric_mean_A=[r.value for r in neon.GEOMETRIC],
                perimeter_A=[r.value for r in neon.PERIMETER],
                switch="quintic decreasing",
                styles=[neon.ATM_STYLE, neon.SHORT_STYLE],
                source="Ne.atm.params schema 1 and in.nvt.m3",
            )
    return {
        "molecules": molecules,
        "box_nm": simulation.system.box.lengths_nm,
        "ensemble": controls,
        "timestep_fs": simulation.timestep.to(fs).value,
        "min_distance_nm": simulation.min_distance.to(nm).value,
        "potential": potential,
    }


def _research(exp: Experiment) -> dict[str, object]:
    # The draft holds the prose. Keep only a digest, numeric values and evidence links here.
    report = exp.check()
    if not report.ok:
        raise ValueError(f"Resolve research errors before exporting evidence.\n{report}")
    results = []
    for i, result in enumerate(exp.results, 1):
        unit = result.unit
        uncertainty = result.uncertainty
        results.append(
            {
                "id": f"R{i}",
                **({"observable": result.name} if exp.run is not None else {}),
                "value": result.value.value,
                "uncertainty": uncertainty.to(unit).value
                if uncertainty is not None
                else None,
                "unit": {
                    "powers_m_kg_s_K_mol_e": unit.dimensions,
                    "power_of_ten": unit.exponent,
                },
            }
        )
    return {
        "draft_sha256": hashlib.sha256(exp.to_paper_draft().encode("utf-8")).hexdigest(),
        "results": results,
        "claims": [
            {
                "id": f"C{i}",
                "evidence": [f"R{exp.results.index(item) + 1}" for item in claim.evidence],
            }
            for i, claim in enumerate(exp.claims, 1)
        ],
    }


@dataclass(frozen=True)
class Provenance:
    """Record scientific inputs and selected metadata for plans and completed runs."""

    plan: DryRun | LAMMPSPlan | LAMMPSRun
    experiment: Experiment | None = None

    def as_dict(self) -> dict[str, object]:
        """Build a JSON-compatible record without user paths or arbitrary object state."""
        execution = self.plan if isinstance(self.plan, LAMMPSRun) else None
        plan = self.plan.plan if isinstance(self.plan, LAMMPSRun) else self.plan
        backend = plan.backend
        settings: dict[str, object] = {
            "name": "Local" if isinstance(backend, Local) else "custom"
        }
        if isinstance(backend, Slurm):
            settings = {
                "name": "Slurm",
                "nodes": backend.nodes,
                "time": backend.time,
                "partition": backend.partition,
                "account": "project_XXXXXXX",
            }
        if isinstance(backend, LAMMPS):
            settings = {
                "name": "LAMMPS",
                "units": "real",
                "thermo_every": backend.thermo_every,
                "dump_every": backend.dump_every,
                "velocities": backend.velocities,
                "forces": backend.forces,
                **({"image_flags": True} if backend.image_flags else {}),
                "equilibration_fraction": backend.equilibration_fraction,
                "block_size": backend.block_size,
                "arguments": ARGUMENTS,
            }
            model = plan.simulation.potential
            if isinstance(model, FeynmanHibbsLennardJones):
                settings["pair_table"] = dict(
                    file=fh_table.FILENAME,
                    points=fh_table.POINTS,
                    interpolation="linear",
                    grid="RSQ",
                    inner_nm=model.inner_radius.to(nm).value,
                    cutoff_nm=model.cutoff.to(nm).value,
                    outer_node="left limit",
                )
            elif isinstance(model, neon.NeonHellmann2021):
                settings["pair_table"] = dict(
                    file=neon.FILENAME,
                    section=neon.SECTION,
                    grid="R",
                    points=neon.POINTS,
                    interpolation="linear",
                    internal_grid="RSQ",
                    inner_nm=model.inner_radius.to(nm).value,
                    cutoff_nm=model.cutoff.to(nm).value,
                )
                if backend.monitor_minimum:
                    settings["minimum_distance"] = dict(
                        file="minimum.dat", every_steps=1, unit="angstrom"
                    )
                every = plan.simulation.stress_every
                if every is not None:
                    settings["stress"] = dict(
                        file=stress.FILENAME,
                        every_steps=every,
                        interval_fs=every * plan.simulation.timestep.to(fs).value,
                        first_step=0,
                        samples=plan.steps // every + 1,
                        components=stress.COMPONENTS,
                        channels=stress.channels(model.three_body),
                        convention="pressure, compression positive",
                        averaging="instantaneous",
                        raw_unit="atm",
                        unit="MPa",
                        MPa_per_atm=real.PA_PER_ATM / 1e6,
                    )
                if model.three_body:
                    settings["arguments"] = (
                        *ARGUMENTS,
                        "-var",
                        "ne3_root",
                        "<plugin directory>",
                    )
                    settings["external_plugin"] = dict(
                        license="GPL-2.0-only",
                        archive="neon3b-plugin.zip",
                        archive_sha256="04e238c71e49ca99bfa82a8a4c14ee2e8b932ecbc47ee874fa1063f10c8022fc",
                        required_sha256={
                            neon.PLUGIN: neon.PLUGIN_SHA256,
                            neon.PARAMS: neon.PARAMS_SHA256,
                        },
                        verified_before_launch=execution is not None,
                    )
            ensemble = plan.simulation.ensemble
            if isinstance(ensemble, NVT) and ensemble.thermostat is not None:
                damping = (
                    ensemble.thermostat.coupling_time or 100 * plan.simulation.timestep
                )
                settings["damping_fs"] = damping.to(fs).value
        record: dict[str, object] = {
            "schema_version": 1,
            "mode": "dry-run",
            "created_at": plan.created_at.isoformat(),
            "exported_at": datetime.now(UTC).isoformat(),
            "seed": plan.simulation.seed,
            "steps": plan.steps,
            "inputs": _inputs(plan.simulation),
            "backend": settings,
            "versions": {
                "kidepolku": version("kidepolku"),
                "python": platform.python_version(),
            },
            "package_source_sha256": _source_hash(),
            "platform": {
                "system": platform.system(),
                "release": platform.release(),
                "machine": platform.machine(),
            },
            "checks": [
                {"code": f.code, "severity": f.severity} for f in plan.report.findings
            ],
        }

        if isinstance(plan, LAMMPSPlan):
            record["schema_version"] = 2
            record["files_sha256"] = plan.hashes
        if execution is not None:
            record.update(
                {
                    "mode": "local-execution",
                    "finished_at": execution.finished_at.isoformat(),
                    "engine_version": execution.engine_version,
                    "files_sha256": execution.hashes,
                    "sampling": asdict(execution.sampling),
                    "observables": {
                        result.name: {
                            "mean": result.value.value,
                            "unit": result.unit.symbol,
                            "standard_error": result.uncertainty.value
                            if result.uncertainty is not None
                            else None,
                        }
                        for result in execution.results
                    },
                }
            )
        if self.experiment is not None:
            if self.experiment.run is not execution:
                raise ValueError(
                    "Use Experiment(..., run=run) and export with that same run."
                )
            if self.experiment.simulation is not plan.simulation:
                raise ValueError(
                    "This plan belongs to a different simulation. Call experiment.simulation.run() first."
                )
            record["research"] = _research(self.experiment)
        return record

    def export(self, path: str | Path) -> Path:
        """Write a versioned UTF-8 JSON record, rejecting nonfinite data."""
        target = Path(path)
        target.write_text(
            json.dumps(self.as_dict(), indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        return target
