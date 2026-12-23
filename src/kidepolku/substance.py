"""Small English name catalogue for reproducible local calculations."""

from __future__ import annotations

import hashlib
import math
import shutil
from dataclasses import dataclass
from importlib.metadata import version
from importlib.resources import files

from ._engine import fresh, record
from ._geometries import TEMPLATES, template
from ._isolated import IsolatedPoint, single_point
from .bio._assignment import FIELD, SHA256
from .bio._graph import ETHANOL_SHA256, ReviewedLigand, _review
from .ensembles import NVE
from .gromacs import GROMACS
from .lammps.runner import LAMMPS
from .lj import LennardJones
from .molecule import Atom, Molecule
from .openmm_backend import OpenMM
from .quantum import QuantumStudy
from .simulation import Simulation
from .system import Box, System
from .units import Quantity, e, g_per_mol, kJ_per_mol, nm

_ALCOHOLS = {
    "ethanol": ("ethanol.sdf", ETHANOL_SHA256, "CCO"),
    "(S)-butan-2-ol": (
        "butanol.sdf",
        "6dcd2a9002e45a0220d7926221e2d33bf0184f0e81fdb5023c7e67ce5b44aaa6",
        "CC[C@H](C)O",
    ),
}


@dataclass(frozen=True)
class Substance:
    """Resolve an explicit English name locally, preserving stereochemistry."""

    name: str

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.isascii():
            raise ValueError("Use an English substance name.")
        name = self.name.strip()
        if name.lower() in ("argon", "ethanol") or name.lower() in TEMPLATES:
            name = name.lower()
        elif name.startswith("(S)-") and name[4:].lower() in ("2-butanol", "butan-2-ol"):
            name = "(S)-butan-2-ol"
        elif "butan" in name.lower():
            raise ValueError(
                "Specify stereochemistry. Only (S)-butan-2-ol is available. No isomer substitution."
            )
        else:
            raise ValueError(
                "Unknown substance. Choose "
                + ", ".join(self.names())
                + ". For other quantum geometries use Molecule.from_file."
            )
        object.__setattr__(self, "name", name)

    @staticmethod
    def names() -> tuple[str, ...]:
        """List canonical names, independent of installed engines."""
        return tuple(sorted(("argon", *TEMPLATES, *_ALCOHOLS)))

    def quantum(
        self,
        *,
        method: str,
        basis: str | None = None,
        charge: int,
        multiplicity: int,
        seed: int | None = None,
    ) -> QuantumStudy:
        """Use a fixed example geometry or a seeded, stereo-checked alcohol conformer."""
        if self.name in TEMPLATES:
            if seed is not None:
                raise ValueError("This fixed geometry takes no seed.")
            molecule = template(self.name)
            source = f"Kidepolku idealised {self.name} geometry (angstrom)"
        elif self.name in _ALCOHOLS:
            if seed is None:
                raise ValueError("Specify a seed for the alcohol geometry.")
            _, graph = _alcohol(self.name)
            sdf, points = graph._embed(seed)
            molecule = Molecule(
                [Atom(el, xyz) for el, xyz in zip(graph.elements, points, strict=True)],
                source_sha256=hashlib.sha256(sdf).hexdigest(),
            )
            source = (
                f"{self.name}, graph SHA-256 {graph.source_sha256}, "
                f"RDKit {version('rdkit')} ETKDGv3 seed {seed}, mapped SDF coordinates"
            )
        else:
            raise ValueError(
                "Named argon supports dynamics. Choose a molecular quantum geometry."
            )
        if charge != 0:
            raise ValueError(
                "Named examples are neutral. Supply an explicit molecule for ions."
            )
        return QuantumStudy(molecule, method, basis, charge, multiplicity, source)

    def single_point(self, *, seed: int) -> SinglePoint:
        """Plan one fixed-geometry potential energy and force calculation."""
        return SinglePoint(self.name, seed)

    def dynamics(
        self,
        *,
        grid: tuple[int, int, int],
        box: Box,
        initial_temperature: Quantity,
        timestep: Quantity,
        seed: int,
    ) -> Simulation:
        """Build the cross-engine shifted-LJ NVE profile with one shared velocity draw."""
        if self.name != "argon":
            raise ValueError(
                "Named NVE dynamics supports argon only. For molecules choose an available single point."
            )
        if (
            len(grid) != 3
            or any(type(n) is not int or n < 1 for n in grid)
            or not 2 <= math.prod(grid) <= 99999
        ):
            raise ValueError("Choose three positive grid counts for 2 to 99999 atoms.")
        atom = Atom("Ar", charge=0 * e, mass=39.948 * g_per_mol)
        return Simulation(
            system=System.from_atoms([atom] * math.prod(grid), box).on_grid(grid),
            ensemble=NVE(initial_temperature=initial_temperature, shared_velocities=True),
            timestep=timestep,
            seed=seed,
            potential=LennardJones.for_substance(self.name),
        )


@dataclass(frozen=True)
class SinglePoint:
    """One neutral isolated molecule, ETKDGv3 geometry, Sage and Gasteiger charges."""

    name: str
    seed: int

    def __post_init__(self) -> None:
        if self.name not in _ALCOHOLS:
            raise ValueError("Choose ethanol or (S)-butan-2-ol for single_point.")
        if type(self.seed) is not int or not 1 <= self.seed < 2**31:
            raise ValueError("Specify a positive signed 32-bit integer seed.")

    @property
    def parameters(self) -> dict[str, object]:
        """Display the model and identity choices before running any engine."""
        filename, digest, smiles = _ALCOHOLS[self.name]
        return dict(
            name=self.name,
            source=f"Kidepolku synthetic {filename}",
            sdf_sha256=digest,
            smiles=smiles,
            formal_charge_e=0,
            geometry="ETKDGv3",
            seed=self.seed,
            charges="Gasteiger",
            force_field=FIELD,
            offxml_sha256=SHA256,
            scope="isolated classical single point",
        )

    def run(self, *, backend: OpenMM | GROMACS | LAMMPS) -> IsolatedPoint:
        """Evaluate the same mapped molecule on one explicit local engine."""
        if type(backend) not in (OpenMM, GROMACS, LAMMPS):
            raise ValueError("Select a local OpenMM, GROMACS or LAMMPS backend.")
        if isinstance(backend, LAMMPS) and backend != LAMMPS(
            executable=backend.executable, directory=backend.directory
        ):
            raise ValueError(
                "Use a plain LAMMPS backend. Dynamics options do not apply to a single point."
            )
        if isinstance(backend, (GROMACS, LAMMPS)) and not shutil.which(backend.executable):
            raise FileNotFoundError(
                f"Install {type(backend).__name__} or set its executable."
            )
        raw, graph = _alcohol(self.name)
        directory = fresh(backend.directory, "point")
        (directory / "source.sdf").write_bytes(raw)
        shape = graph.conformer(seed=self.seed, directory=directory / "geometry")
        charges = graph.charges(method="Gasteiger", directory=directory / "charges")
        model = charges.parameterize(force_field=FIELD, directory=directory / "parameters")
        out = directory / "engine"
        if isinstance(backend, OpenMM):
            result = single_point(model, shape, out)
            engine_version = version("openmm")
        else:
            from ._native_point import evaluate

            result, engine_version = evaluate(backend, model, shape, out)
        # Each component inventory pins its input and native output files.
        inventories = {
            f.name: hashlib.sha256((f / "provenance.json").read_bytes()).hexdigest()
            for f in (shape.directory, charges.directory, model.directory, out)
        }
        record(
            directory,
            dict(
                engine=type(backend).__name__,
                version=engine_version,
                parameters=self.parameters,
                graph=graph.provenance,
                component_provenance_sha256=inventories,
                conformer_sha256=shape.sdf_sha256,
                charges_sha256=charges.csv_sha256,
                ledger_sha256=model.ledger_sha256,
                energy_kJ_mol=result.energy.to(kJ_per_mol).value,
                forces_kJ_mol_nm=[
                    [x.to(kJ_per_mol / nm).value for x in xyz] for xyz in result.forces
                ],
            ),
            (),
        )
        return IsolatedPoint(directory, result.atom_maps, result.energy, result.forces)


def _alcohol(name: str) -> tuple[bytes, ReviewedLigand]:
    filename, digest, smiles = _ALCOHOLS[name]
    raw = files("kidepolku").joinpath("data", filename).read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Changed molecular name record. Check the installed package.")
    graph = _review(raw)
    if graph.smiles != smiles or graph.charge != 0 * e:
        raise ValueError("Named graph identity or charge mismatch.")
    return raw, graph
