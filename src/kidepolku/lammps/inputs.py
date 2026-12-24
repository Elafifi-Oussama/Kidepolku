"""Deterministic LAMMPS input for a fixed periodic cell with one neutral species."""

from collections.abc import Iterator
from dataclasses import dataclass

from .. import neon
from ..ensembles import NPT, NVE, NVT
from ..feynman_hibbs import FeynmanHibbsLennardJones
from ..lj import LennardJones
from ..report import Finding
from ..simulation import Simulation
from ..units import K, angstrom, e, fs, g_per_mol
from . import fh_table, ne3, stress
from .real import to_kcal_per_mol


@dataclass(frozen=True)
class InputFiles:
    """Text of in.lammps and system.data, both using units real."""

    script: str
    data: str
    table: str | None = None
    table_filename: str = fh_table.FILENAME


def input_errors(sim: Simulation) -> Iterator[Finding]:
    """Check LAMMPS inputs without rendering, resolving plugins or calling check()."""
    if type(sim.seed) is not int or not 1 <= sim.seed <= 900_000_000:
        yield Finding(
            "lammps.seed",
            "error",
            "LAMMPS velocity initialization needs an integer seed from 1 to 900000000.",
            "Set seed=42 or another integer in that range.",
        )
    if isinstance(sim.ensemble, NVE) and sim.ensemble.initial_temperature is None:
        yield Finding(
            "lammps.initial_temperature",
            "error",
            "NVE needs an initial temperature to initialize velocities.",
            "Set the starting temperature, for example NVE(initial_temperature=85*K).",
        )
    model = sim.potential
    box = sim.system.box
    if not isinstance(
        model, (LennardJones, FeynmanHibbsLennardJones, neon.NeonHellmann2021)
    ):
        yield Finding(
            "lammps.potential",
            "error",
            "LAMMPS requires a supported potential.",
            "Specify LennardJones, FeynmanHibbsLennardJones or NeonHellmann2021.",
        )
    elif any(2 * model.cutoff >= side for side in (box.x, box.y, box.z)):
        yield Finding(
            "lammps.cutoff",
            "error",
            f"The cutoff {model.cutoff} reaches or exceeds half the shortest box length.",
            "Use a cutoff strictly below half the shortest periodic box length.",
        )

    atoms = list(sim.system.atoms())
    if len(atoms) < 2 or any(len(m.atoms) != 1 for m in sim.system.molecules):
        yield Finding(
            "lammps.sites",
            "error",
            "Expected independent monatomic sites.",
            "Use System.from_atoms with at least two atoms.",
        )
    if atoms and (
        atoms[0].mass is None
        or any(a.mass != atoms[0].mass or a.symbol != atoms[0].symbol for a in atoms)
    ):
        yield Finding(
            "lammps.species",
            "error",
            "Require one species with a common explicit mass.",
            "Specify the same atom symbol and mass in g_per_mol at every site.",
        )
    if any(a.charge is not None and a.charge != 0 * e for a in atoms):
        yield Finding(
            "lammps.charge",
            "error",
            "Only neutral particles are supported, even at zero net charge.",
            "Use uncharged sites. This adapter has no electrostatics.",
        )


def _data(sim: Simulation) -> str:
    atoms = list(sim.system.atoms())
    first = atoms[0]
    assert first.mass is not None
    box = sim.system.box
    lines = [
        f"Kidepolku {sim.potential.model} neon (real units)"
        if isinstance(sim.potential, neon.NeonHellmann2021)
        else "Kidepolku monatomic LJ (real units)",
        "",
        f"{len(atoms)} atoms",
        "1 atom types",
        "",
    ]
    for axis, side in zip("xyz", (box.x, box.y, box.z), strict=True):
        lines.append(f"0 {side.to(angstrom).value:.15g} {axis}lo {axis}hi")
    lines.extend(
        [
            "",
            "Masses",
            "",
            f"1 {first.mass.to(g_per_mol).value:.16g}",
            "",
            "Atoms # atomic",
            "",
        ]
    )
    for i, atom in enumerate(atoms, 1):
        xyz = " ".join(f"{p.to(angstrom).value:.15g}" for p in atom.position)
        lines.append(f"{i} 1 {xyz}")
    if isinstance(sim.ensemble, NVE) and sim.ensemble.shared_velocities:
        from .._portable import initial_state

        lines.extend(["", "Velocities", ""])
        for i, velocity in enumerate(initial_state(sim, 1).velocities, 1):
            # One nm/ps is 0.01 angstrom/fs in units real.
            xyz = " ".join(f"{v * 0.01:.17g}" for v in velocity)
            lines.append(f"{i} {xyz}")
    return "\n".join(lines) + "\n"


def _controls(sim: Simulation) -> tuple[float, str]:
    ensemble = sim.ensemble
    if isinstance(ensemble, NVE):
        assert ensemble.initial_temperature is not None
        return ensemble.initial_temperature.to(K).value, "nve"
    if not isinstance(ensemble, NVT):
        raise ValueError("Use NVE or NVT for this adapter.")
    if ensemble.temperature is None or ensemble.thermostat is None:
        raise ValueError("NVT needs a temperature and thermostat.")
    temp = ensemble.temperature.to(K).value
    damping = ensemble.thermostat.coupling_time or 100 * sim.timestep
    return temp, f"nvt temp {temp:.16g} {temp:.16g} {damping.to(fs).value:.16g}"


def render_inputs(
    sim: Simulation,
    steps: int,
    *,
    thermo_every: int = 10,
    dump_every: int = 500,
    velocities: bool = False,
    forces: bool = False,
    monitor_minimum: bool = False,
    image_flags: bool = False,
) -> InputFiles:
    """Validate the setup and render both files without a LAMMPS installation."""
    for name, value in (
        ("steps", steps),
        ("thermo_every", thermo_every),
        ("dump_every", dump_every),
    ):
        if type(value) is not int or value <= 0:
            raise ValueError(f"{name} must be a positive integer.")
    if isinstance(sim.ensemble, NPT):
        raise ValueError("LAMMPS NPT is unsupported. Choose NVE or NVT with a fixed cell.")
    report = sim.check()
    report.findings.extend(input_errors(sim))
    if not report.ok:
        raise ValueError(f"Fix the setup before LAMMPS execution.\n{report}")
    temp, integrator = _controls(sim)
    model = sim.potential
    if type(image_flags) is not bool:
        raise ValueError("Use a boolean for image_flags.")
    columns = "id x y z"
    if image_flags:
        columns += " ix iy iz"
    if velocities:
        columns += " vx vy vz"
    if forces:
        columns += " fx fy fz"
    table = None
    sampling: list[str] = []
    extra_thermo = ""
    table_filename = fh_table.FILENAME
    title = "# Kidepolku single-species Lennard-Jones"
    if isinstance(model, neon.NeonHellmann2021):
        title = f"# Kidepolku {model.model} neon. {model.source}"
        if sim.stress_every is not None:
            sampling = stress.commands(sim.stress_every, model.three_body)
        table = model.table
        table_filename = neon.FILENAME
        pair_commands = [
            f"pair_style table linear {neon.POINTS}",
            f"pair_coeff 1 1 {table_filename} {neon.SECTION}",
        ]
        if model.three_body:
            pair_commands = ne3.commands()
            extra_thermo = " c_m1 c_atm c_short"
        pair_commands += [
            "compute distances all pair/local dist",
            "compute closest all reduce min c_distances inputs local",
            "variable min_pair equal c_closest",
            f"fix guard all halt 1 v_min_pair < {model.dynamics_minimum.to(angstrom).value} error hard",
        ]
    elif isinstance(model, FeynmanHibbsLennardJones):
        pair_commands = [
            f"pair_style table linear {fh_table.POINTS}",
            f"pair_coeff 1 1 {fh_table.FILENAME} FH2",
        ]
        table = fh_table.render(model)
    else:
        assert isinstance(model, LennardJones)
        pair_commands = [
            f"pair_style lj/cut {model.cutoff.to(angstrom).value:.15g}",
            f"pair_coeff 1 1 {to_kcal_per_mol(model.epsilon):.16g} {model.sigma.to(angstrom).value:.15g}",
            f"pair_modify shift {'yes' if model.shift else 'no'} tail no",
        ]
    neighbors = "neigh_modify delay 0 every 1 check yes"
    if monitor_minimum:
        if not isinstance(model, neon.NeonHellmann2021):
            raise ValueError("Minimum distance monitoring requires a neon table.")
        if not model.three_body:
            pair_commands.append("neighbor 2.0 bin")
        neighbors += " one 5000 page 500000"
        sampling.append(
            'fix nearest all ave/time 1 1 1 c_closest file minimum.dat format " %.17g"'
        )
    commands = [
        title,
        "units real",
        "atom_style atomic",
        "boundary p p p",
        "read_data system.data",
        *pair_commands,
        neighbors,
        f"timestep {sim.timestep.to(fs).value:.16g}",
        f"velocity all create {temp:.16g} {sim.seed} mom yes rot no dist gaussian",
        f"fix integrate all {integrator}",
        f"thermo {thermo_every}",
        "thermo_style custom step temp press pe ke etotal" + extra_thermo,
        "thermo_modify norm no lost error format float %.16g",
        f"dump frames all custom {dump_every} trajectory.dump {columns}",
        "dump_modify frames sort id pbc yes format float %.16g",
        *sampling,
        f"run {steps}",
    ]
    if isinstance(sim.ensemble, NVE) and sim.ensemble.shared_velocities:
        commands = [c for c in commands if not c.startswith("velocity all create ")]
    return InputFiles("\n".join(commands) + "\n", _data(sim), table, table_filename)
