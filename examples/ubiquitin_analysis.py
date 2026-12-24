"""Write a short mapped 1UBQ trajectory for Studio using the reviewed OpenMM preparation."""

import argparse
import hashlib
import json
import random
from importlib import import_module
from importlib.metadata import version
from pathlib import Path

from kidepolku import Trajectory, kJ_per_mol, nm
from kidepolku._minimum import minimize
from kidepolku._prepare_protein import prepare
from kidepolku.bio import Protein


def digest(path: Path) -> str:
    """Identify exact writer output bytes."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Generate fixed-cell NVT frames, keeping the first chain and absolute images."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("ubiquitin"))
    parser.add_argument("--offline", action="store_true", help="Require a cached 1UBQ.")
    args = parser.parse_args()
    mm = import_module("openmm")
    app = import_module("openmm.app")
    np = import_module("numpy")
    u = mm.unit
    source = Protein.from_rcsb("1UBQ", offline=args.offline)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    platform = mm.Platform.getPlatformByName("CPU")
    seed, stride, dt, steps = 42, 20, 2, 600
    random.seed(seed)
    model, ff, preparation = prepare(source, out, seed, platform)
    system = ff.createSystem(
        model.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1 * u.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        removeCMMotion=True,
        ewaldErrorTolerance=0.0005,
    )
    integrator = mm.LangevinMiddleIntegrator(
        300 * u.kelvin, 1 / u.picosecond, dt * u.femtosecond
    )
    integrator.setRandomNumberSeed(seed + 1)
    sim = app.Simulation(
        model.topology,
        system,
        integrator,
        platform,
        {"Threads": "1", "DeterministicForces": "true"},
    )
    context = sim.context
    context.setPositions(model.positions)
    minimum = minimize(context, cap=100, tolerance=10 * kJ_per_mol / nm)
    context.setVelocitiesToTemperature(300 * u.kelvin, seed)
    context.applyVelocityConstraints(integrator.getConstraintTolerance())

    # PDB labels and support data come directly from the writer topology, before DCD export.
    protein = app.Modeller(model.topology, model.positions)
    chains = list(protein.topology.chains())
    protein.delete(chains[1:])
    atoms = list(protein.topology.atoms())
    n = len(atoms)
    if (
        protein.topology.getNumResidues() != 76
        or list(chains[0].atoms()) != list(model.topology.atoms())[:n]
    ):
        raise ValueError("Expected the first 76-residue chain in particle order.")
    labels = [
        dict(
            serial=i + 1,
            name=a.name,
            element=a.element.symbol,
            chain="A",
            resid=a.residue.index + 1,
            resname=a.residue.name,
        )
        for i, a in enumerate(atoms)
    ]
    masses = [system.getParticleMass(i).value_in_unit(u.dalton) for i in range(n)]
    bonds = [[a.index + 1, b.index + 1] for a, b in protein.topology.bonds()]
    cell = model.topology.getUnitCellDimensions().value_in_unit(u.nanometer)
    pdb = out / "protein.pdb"
    dcd = out / "protein.dcd"
    images = []
    with dcd.open("xb") as stream:
        writer = app.DCDFile(
            stream, protein.topology, dt * u.femtosecond, firstStep=0, interval=stride
        )
        for step in range(0, steps + 1, stride):
            if step:
                sim.step(stride)
            state = context.getState(getPositions=True, enforcePeriodicBox=False)
            xyz = state.getPositions(asNumpy=True).value_in_unit(u.nanometer)[:n]
            flags = np.floor(xyz / cell).astype(int)
            wrapped = (xyz - flags * cell) * u.nanometer
            if step == 0:
                with pdb.open("x", encoding="ascii") as output:
                    app.PDBFile.writeFile(protein.topology, wrapped, output)
            writer.writeModel(wrapped)
            images.append(flags.tolist())
    sidecar = out / "protein.dcd.atoms.json"
    sidecar.write_text(
        json.dumps(
            dict(
                dcd_sha256=digest(dcd),
                length_unit="angstrom",
                atoms=labels,
                time_origin_step=0,
                stride_steps=stride,
                timestep_fs=dt,
                image_flags=images,
                analysis=dict(pdb_sha256=digest(pdb), masses_g_mol=masses, bonds=bonds),
            ),
            separators=(",", ":"),
        )
        + "\n",
        encoding="utf-8",
    )
    metadata = dict(
        preparation=preparation,
        minimum=minimum.record(),
        openmm=version("openmm"),
        platform="CPU",
        ensemble="NVT",
        temperature_K=300,
        friction_per_ps=1,
        seed=seed,
        integrator_seed=seed + 1,
        timestep_fs=dt,
        steps=steps,
        stride_steps=stride,
        exported="Protein chain A only. Explicit solvent and ions simulated.",
        files_sha256={f.name: digest(f) for f in (pdb, dcd, sidecar)},
    )
    (out / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    trace = Trajectory.open(pdb, dcd).unwrap()
    print(
        len(trace.atoms),
        "protein sites,",
        len(trace.frames),
        "frames through",
        trace.frames[-1].time,
    )
    for a in trace.atoms:
        if (a.resid, a.name) in {(27, "N"), (27, "H"), (23, "O")}:
            print(a)
    print("Short NVT check including startup. No equilibrium or stability inference.")


if __name__ == "__main__":
    main()
