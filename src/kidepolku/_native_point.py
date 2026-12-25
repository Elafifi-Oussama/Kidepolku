"""Translate the two isolated Sage systems to native step-zero calculations."""

from __future__ import annotations

import math
import re
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from importlib import import_module
from importlib.metadata import version
from itertools import combinations
from pathlib import Path
from typing import Any

from ._engine import native_error, record
from ._isolated import IsolatedPoint, build_system
from .bio._assignment import Assignment
from .bio._graph import Conformer, Point
from .gromacs import _COMMANDS, GROMACS, _call, _read_xvg
from .lammps.parse import parse_dump, parse_thermo
from .lammps.runner import ARGUMENTS, LAMMPS
from .units import KJ_PER_KCAL, Quantity, kJ_per_mol, nm

# The molecule is translated into a 4 nm cube. All direct pairs must be
# inside 1.1 nm, and all periodic copies outside. Never shift or truncate a pair.
_CUTOFF = 1.1


@dataclass(frozen=True)
class _Site:
    element: str
    xyz: tuple[float, float, float]
    mass: float
    charge: float
    sigma: float
    epsilon: float


@dataclass(frozen=True)
class _Terms:
    """One-based IDs. Lengths in nm, angles in degrees, energies in kJ/mol."""

    offset: tuple[float, ...]
    sites: list[_Site]
    bonds: list[tuple[int, int, float, float]]
    angles: list[tuple[int, int, int, float, float]]
    torsions: list[tuple[int, int, int, int, int, float, float]]
    pairs: list[tuple[int, int]]


def _terms(system: Any, geometry: Conformer) -> _Terms:
    mm = import_module("openmm")
    u = mm.unit
    energy = u.kilojoule_per_mole
    graph = geometry.graph
    forces = {type(f).__name__: f for f in system.getForces()}
    if len(forces) != system.getNumForces() or set(forces) - {"CMMotionRemover"} != {
        "NonbondedForce",
        "HarmonicBondForce",
        "HarmonicAngleForce",
        "PeriodicTorsionForce",
    }:
        raise ValueError("Untranslated, missing or duplicate OpenFF force.")
    nonbond = forces["NonbondedForce"]
    # Keep translated coordinates small to preserve absolute precision in
    # mixed-precision GRO/TRR workflows. Move every site by the same vector.
    offset = tuple(
        0.01 - min(v.to(nm).value for v in axis)
        for axis in zip(*geometry.positions, strict=True)
    )
    sites = []
    for i, (el, point) in enumerate(zip(graph.elements, geometry.positions, strict=True)):
        q, sigma, eps = nonbond.getParticleParameters(i)
        x, y, z = (v.to(nm).value + d for v, d in zip(point, offset, strict=True))
        sites.append(
            _Site(
                el,
                (x, y, z),
                system.getParticleMass(i).value_in_unit(u.dalton),
                q.value_in_unit(u.elementary_charge),
                sigma.value_in_unit(u.nanometer),
                eps.value_in_unit(energy),
            )
        )
    if any(not 0 < x < 4 for s in sites for x in s.xyz) or any(
        not 0 < math.dist(a.xyz, b.xyz) < _CUTOFF - 1e-5 for a, b in combinations(sites, 2)
    ):
        raise ValueError("Geometry outside the isolated all-pairs envelope.")
    bonds = []
    force = forces["HarmonicBondForce"]
    for row in range(force.getNumBonds()):
        i, j, r, k = force.getBondParameters(row)
        bonds.append(
            (
                i + 1,
                j + 1,
                r.value_in_unit(u.nanometer),
                k.value_in_unit(energy / u.nanometer**2),
            )
        )
    angles = []
    force = forces["HarmonicAngleForce"]
    for row in range(force.getNumAngles()):
        i, j, h, theta, k = force.getAngleParameters(row)
        angles.append(
            (
                i + 1,
                j + 1,
                h + 1,
                theta.value_in_unit(u.degree),
                k.value_in_unit(energy / u.radian**2),
            )
        )
    torsions = []
    force = forces["PeriodicTorsionForce"]
    for row in range(force.getNumTorsions()):
        i, j, h, last, n, phase, k = force.getTorsionParameters(row)
        torsions.append(
            (
                i + 1,
                j + 1,
                h + 1,
                last + 1,
                int(n),
                phase.value_in_unit(u.degree),
                k.value_in_unit(energy),
            )
        )

    # Verify the graph's actual exceptions before using engine-wide 1-4 scales.
    excluded = {tuple(sorted((i, j))) for i, j, *_ in bonds}
    excluded.update(tuple(sorted((i, h))) for i, _, h, *_ in angles)
    pairs = sorted({tuple(sorted((i, last))) for i, j, h, last, *_ in torsions})
    remaining = excluded.union(pairs)
    for row in range(nonbond.getNumExceptions()):
        a, b, qq, sig, eps = nonbond.getExceptionParameters(row)
        pair = tuple(sorted((a + 1, b + 1)))
        if pair not in remaining:
            raise ValueError("Unexpected pair exception.")
        remaining.remove(pair)
        left, right = sites[a], sites[b]
        factor = 0 if pair in excluded else 1
        if (
            abs(
                qq.value_in_unit(u.elementary_charge**2)
                - factor * left.charge * right.charge * 0.8333333333
            )
            > 1e-10
            or abs(
                eps.value_in_unit(energy)
                - factor * 0.5 * math.sqrt(left.epsilon * right.epsilon)
            )
            > 1e-10
            or (
                factor
                and abs(sig.value_in_unit(u.nanometer) - (left.sigma + right.sigma) / 2)
                > 1e-10
            )
        ):
            raise ValueError("Unmatched exclusions or 1-4 parameters.")
    if remaining or excluded.intersection(pairs):
        raise ValueError("Missing or ambiguous pair exceptions.")
    return _Terms(offset, sites, bonds, angles, torsions, pairs)


def _gmx_files(t: _Terms, out: Path) -> None:
    top = ["[ defaults ]", "1 2 yes 0.5 0.8333333333", "[ atomtypes ]"]
    gro = ["Kidepolku isolated single point", str(len(t.sites))]
    atoms = []
    for i, s in enumerate(t.sites, 1):
        top.append(f"T{i} {s.mass} 0 A {s.sigma} {s.epsilon}")
        atoms.append(f"{i} T{i} 1 MOL {s.element}{i} {i} {s.charge} {s.mass}")
        gro.append(
            f"{1:5d}{'MOL':<5}{s.element + str(i):>5}{i:5d}"
            + "".join(f"{x:15.10f}" for x in s.xyz)
        )
    top += ["[ moleculetype ]", "MOL 3", "[ atoms ]", *atoms, "[ bonds ]"]
    top += [f"{i} {j} 1 {r} {k}" for i, j, r, k in t.bonds]
    top += ["[ angles ]", *[f"{i} {j} {h} 1 {a} {k}" for i, j, h, a, k in t.angles]]
    top += [
        "[ dihedrals ]",
        *[f"{i} {j} {h} {last} 1 {p} {k} {n}" for i, j, h, last, n, p, k in t.torsions],
    ]
    top += ["[ pairs ]", *[f"{i} {j} 1" for i, j in t.pairs]]
    top += ["[ system ]", "Isolated molecule", "[ molecules ]", "MOL 1"]
    (out / "system.top").write_text("\n".join(top) + "\n")
    (out / "system.gro").write_text("\n".join([*gro, "4 4 4"]) + "\n")
    (out / "run.mdp").write_text(f"""integrator = md-vv
nsteps = 0
dt = 0.001
constraints = none
gen-vel = no
continuation = no
pbc = xyz
cutoff-scheme = Verlet
verlet-buffer-tolerance = -1
nstlist = 1
rlist = {_CUTOFF}
rcoulomb = {_CUTOFF}
rvdw = {_CUTOFF}
coulombtype = Cut-off
coulomb-modifier = None
vdwtype = Cut-off
vdw-modifier = None
DispCorr = no
nstxout = 1
nstfout = 1
nstenergy = 1
nstcalcenergy = 1
""")


def _lmp_files(t: _Terms, out: Path) -> None:
    # Harmonic LAMMPS coefficients incorporate the factor 1/2. Bond k
    # additionally changes from per nm^2 to per angstrom^2.
    kcal = KJ_PER_KCAL
    groups: dict[tuple[int, int, int, int], list[str]] = defaultdict(list)
    for i, j, h, last, n, p, k in t.torsions:
        groups[i, j, h, last].append(f"{k / kcal} {n} {p}")
    lines = ["Kidepolku isolated single point (real)", ""]
    for kind, count in [
        ("atom", len(t.sites)),
        ("bond", len(t.bonds)),
        ("angle", len(t.angles)),
        ("dihedral", len(groups)),
    ]:
        lines.extend([f"{count} {kind}s", f"{count} {kind} types"])
    lines += ["", *[f"0 40 {x}lo {x}hi" for x in "xyz"]]

    def section(name: str, values: list[str]) -> None:
        lines.extend(["", name, "", *[f"{i} {v}" for i, v in enumerate(values, 1)]])

    section("Masses", [str(a.mass) for a in t.sites])
    section("Pair Coeffs", [f"{a.epsilon / kcal} {10 * a.sigma}" for a in t.sites])
    section("Bond Coeffs", [f"{k / (200 * kcal)} {10 * r}" for i, j, r, k in t.bonds])
    section("Angle Coeffs", [f"{k / (2 * kcal)} {theta}" for i, j, h, theta, k in t.angles])
    section(
        "Dihedral Coeffs",
        [f"{len(values)} {' '.join(values)}" for values in groups.values()],
    )
    section(
        "Atoms # full",
        [
            f"1 {i} {a.charge} " + " ".join(str(x * 10) for x in a.xyz)
            for i, a in enumerate(t.sites, 1)
        ],
    )
    section("Bonds", [f"{idx} {i} {j}" for idx, (i, j, r, k) in enumerate(t.bonds, 1)])
    section(
        "Angles",
        [f"{idx} {i} {j} {h}" for idx, (i, j, h, theta, k) in enumerate(t.angles, 1)],
    )
    section(
        "Dihedrals",
        [f"{idx} {i} {j} {h} {last}" for idx, (i, j, h, last) in enumerate(groups, 1)],
    )
    (out / "system.data").write_text("\n".join(lines) + "\n")
    (out / "in.lammps").write_text(f"""units real
atom_style full
boundary p p p
pair_style lj/cut/coul/cut {10 * _CUTOFF}
pair_modify mix arithmetic shift no tail no
bond_style harmonic
angle_style harmonic
dihedral_style fourier
special_bonds lj 0 0 0.5 coul 0 0 0.8333333333
read_data system.data
thermo_style custom step temp press pe ke etotal
thermo_modify norm no lost error format float %.16g
dump frames all custom 1 trajectory.dump id x y z fx fy fz
dump_modify frames sort id format float %.16g
run 0
""")


def _lmp(engine: LAMMPS, t: _Terms, out: Path) -> tuple[Quantity, tuple[Point, ...], str]:
    _lmp_files(t, out)
    binary = shutil.which(engine.executable)
    if not binary:
        raise FileNotFoundError("Install LAMMPS with MOLECULE and dihedral_style fourier.")
    with (out / "screen.txt").open("xb") as screen:
        proc = subprocess.run(
            [str(Path(binary).absolute()), *ARGUMENTS],
            cwd=out,
            stdout=screen,
            stderr=subprocess.STDOUT,
        )
    if proc.returncode:
        raise RuntimeError(
            f"LAMMPS single point failed. Check MOLECULE and fourier support in {out / 'screen.txt'}."
            f"{native_error(out / 'screen.txt')}"
        )
    log = out / "log.lammps"
    (obs,) = parse_thermo(log)
    (frame,) = parse_dump(out / "trajectory.dump", units="real")
    if obs.step or frame.step or frame.forces is None:
        raise ValueError("Expected one LAMMPS force frame at step zero.")
    _check_order(t, [[x.to(nm).value for x in point] for point in frame.positions])
    return obs.potential_energy, frame.forces, log.read_text().splitlines()[0]


def _check_order(t: _Terms, positions: list[list[float]]) -> None:
    for s, xyz in zip(t.sites, positions, strict=True):
        if not math.dist(s.xyz, xyz) < 1e-6:
            raise ValueError("Changed native positions or atom order.")


def _gmx(engine: GROMACS, t: _Terms, out: Path) -> tuple[Quantity, tuple[Point, ...], str]:
    try:
        reader = import_module("MDAnalysis.coordinates.TRR")
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[mdanalysis] to read GROMACS forces.") from exc
    _gmx_files(t, out)
    _call(engine, out, _COMMANDS)
    with reader.TRRReader(str(out / "run.trr"), convert_units=False) as trr:
        frame = trr[0]
        if (
            len(trr) != 1
            or frame.data["step"] != 0
            or frame.time != 0
            or not frame.has_forces
        ):
            raise ValueError("Expected a single TRR force frame at step zero.")
        _check_order(t, frame.positions.tolist())
        unit = kJ_per_mol / nm
        forces = tuple((x * unit, y * unit, z * unit) for x, y, z in frame.forces.tolist())
    obs = _read_xvg(out / "energy.xvg", 0, 0.001, len(t.sites))[0]
    info = re.search(r"(?m)^GROMACS version:\s*(\S+)", (out / "run.log").read_text())
    if not info:
        raise ValueError("Missing GROMACS version.")
    return obs.potential_energy, forces, info[1]


def evaluate(
    backend: GROMACS | LAMMPS, model: Assignment, geometry: Conformer, out: Path
) -> tuple[IsolatedPoint, str]:
    """Build a checked native deck and read one energy and every mapped force."""
    system = build_system(model, geometry)
    terms = _terms(system, geometry)
    out.mkdir()
    if isinstance(backend, LAMMPS):
        energy, forces, engine_version = _lmp(backend, terms, out)
    else:
        energy, forces, engine_version = _gmx(backend, terms, out)
    if len(forces) != len(terms.sites):
        raise ValueError("Missing native force vectors.")
    record(
        out,
        dict(
            engine=type(backend).__name__,
            version=engine_version,
            commands=[ARGUMENTS] if isinstance(backend, LAMMPS) else _COMMANDS,
            openmm_export=version("openmm"),
            interchange=version("openff-interchange"),
            atom_maps=geometry.graph.atom_maps,
            translation_nm=terms.offset,
            cutoff_nm=_CUTOFF,
            box_nm=[4] * 3,
            method="single point, all intramolecular pairs, no periodic images within cutoff",
            energy_kJ_mol=energy.value,
            forces_kJ_mol_nm=[[x.value for x in row] for row in forces],
        ),
        (),
    )
    return IsolatedPoint(out, geometry.graph.atom_maps, energy, forces), engine_version
