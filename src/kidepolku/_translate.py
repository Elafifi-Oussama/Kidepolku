"""Translate one engine-neutral setup into native input files, commands and a ledger.

Every translator names what it cannot express. Nothing is replaced by something similar.
"""

from __future__ import annotations

import json
import math
import re
from collections import Counter
from dataclasses import dataclass
from importlib import resources
from string import ascii_letters
from typing import Any

from ._native import gromacs_options, lammps_parts, openmm_module
from ._setup import Setup, Site, Species, Stage, type_key

_KCAL = 4.184
_ATM = 0.101325
ENGINES = ("LAMMPS", "OpenMM", "GROMACS")
# The first entry is used when the study names no method. The ledger always shows it.
THERMOSTATS = {
    "LAMMPS": ("nose-hoover", "v-rescale", "langevin"),
    "OpenMM": ("nose-hoover", "langevin"),
    "GROMACS": ("v-rescale", "nose-hoover", "langevin"),
}
BAROSTATS = {
    "LAMMPS": ("nose-hoover",),
    "OpenMM": ("monte-carlo",),
    "GROMACS": ("c-rescale",),
}
# The check uses a finer mesh than the run, so it tests the translation and not the mesh.
CHECK_ACCURACY = 1e-6
FORCE_TARGET = 100.0  # kJ/mol/nm, the same end of a minimization on every engine
_SPRING = 836_800.0  # kJ/mol/nm2 in k/2 (r - r0)^2, twice a real bond with hydrogen


@dataclass(frozen=True)
class Entry:
    """Show how one word of the study appears in one native file."""

    word: str
    value: str
    file: str
    native: str


@dataclass(frozen=True)
class Translation:
    """Native inputs that can be read, kept and run without Kidepolku."""

    engine: str
    files: dict[str, str]
    commands: tuple[tuple[str, ...], ...]
    ledger: tuple[Entry, ...]

    def table(self) -> str:
        """Print the ledger as aligned columns."""
        rows = [(e.word, e.value, e.file, e.native) for e in self.ledger]
        widths = [max(len(r[i]) for r in rows) for i in range(3)]
        return "\n".join(
            "  ".join([*(c.ljust(w) for c, w in zip(r, widths, strict=False)), r[3]])
            for r in rows
        )


def methods(stage: Stage, engine: str) -> tuple[str | None, str | None]:
    """Return the thermostat and barostat of a stage on one engine."""
    bath = None if stage.ensemble == "NVE" else stage.thermostat or THERMOSTATS[engine][0]
    piston = None if stage.ensemble != "NPT" else stage.barostat or BAROSTATS[engine][0]
    return bath, piston


def limits(setup: Setup, engine: str) -> list[str]:
    """List every part of the study that this engine cannot do as written."""
    found = []
    spoken = {n.engine for n in setup.native}
    if spoken and engine not in spoken:
        found.append(
            f"native: the study has native lines for {' and '.join(sorted(spoken))} only. "
            f"{engine} would calculate something else."
        )
    for stage in setup.stages:
        for word, wanted, offered in (
            ("thermostat", stage.thermostat, THERMOSTATS),
            ("barostat", stage.barostat, BAROSTATS),
        ):
            if wanted and wanted not in offered[engine]:
                others = [e for e in ENGINES if wanted in offered[e]]
                found.append(
                    f"{word}: {engine} has no {wanted} here. "
                    + (f"Use {' or '.join(others)}, " if others else "Use ")
                    + f"or choose {' or '.join(offered[engine])}."
                )
    for kind, _ in setup.contents:
        found += _constraint_limits(kind, engine)
    if engine == "GROMACS" and sum(k.water_like for k, _ in setup.contents) > 1:
        found.append(
            "molecule: GROMACS allows one kind of rigid three-site water in a study. Use "
            "LAMMPS or OpenMM."
        )
    f = setup.interactions
    has14 = any(d == 3 for kind, _ in setup.contents for d in kind.separations().values())
    if engine == "LAMMPS" and f.shift and has14 and f.lj14:
        found.append(
            "vdw: LAMMPS also shifts scaled 1-4 pairs. Use vdw: cut, or another engine."
        )
    return list(dict.fromkeys(found))


def _constraint_limits(kind: Species, engine: str) -> list[str]:
    fixed = [b[:2] for b in kind.bonds if b[3] is None]
    angles = [a[:3] for a in kind.angles if a[4] is None]
    if not fixed or kind.water_like:
        return []
    if engine == "GROMACS" and angles:
        return [
            f"molecule {kind.name}: GROMACS fixes angles only in three-site water with equal "
            "bonds. Use LAMMPS or OpenMM, or give the angle a force constant."
        ]
    if engine != "LAMMPS":
        return []
    counts = Counter(i for pair in fixed for i in pair)
    for i, j in fixed:
        if counts[i] > 1 and counts[j] > 1:
            break
    else:
        crowded = max(counts.values()) > 3
        alone = all(
            counts[a[1]] == 2 and counts[a[0]] == 1 and counts[a[2]] == 1 for a in angles
        )
        if not crowded and alone:
            return []
    # The bonds of a named force field are not written in the study, but it has another file.
    named = re.match(r"openff-(\S+)", kind.source)
    other = (
        f"write forcefield: openff_unconstrained-{named[1]} with timestep: 1 fs."
        if named
        else "give these bonds a force constant."
    )
    return [
        f"molecule {kind.name}: LAMMPS SHAKE fixes one central atom with up to three "
        f"neighbours, or three atoms with their angle. Use OpenMM or GROMACS, or {other}"
    ]


def _g(value: float) -> str:
    return f"{value:.15g}"


def _pressure(stage: Stage) -> str:
    return f"{stage.pressure:.6g} MPa" if stage.pressure is not None else ""


def label(index: int, stage: Stage) -> str:
    """Name the files of one stage in the order they run."""
    return f"stage-{index}-{stage.name}"


# LAMMPS


def lammps(setup: Setup) -> Translation:
    """Write a data file in units real, one deck for the check and one for the run."""
    ledger: list[Entry] = []

    def note(word: str, value: str, native: str, file: str = "in.lammps") -> str:
        ledger.append(Entry(word, value, file, native))
        return native

    f = setup.interactions
    types = setup.types()
    index = {type_key(s): i for i, s in enumerate(types, 1)}
    data, tables = _lammps_data(setup, index)
    for kind, n in setup.contents:
        ledger.append(
            Entry(
                f"molecule {kind.name}",
                f"{n} × {len(kind.sites)} atoms",
                "system.data",
                "Atoms, Velocities, Bonds, Angles, Dihedrals",
            )
        )
    rc = _g(10 * f.cutoff)
    style = f"lj/cut/coul/long {rc} {rc}" if f.pme else f"lj/cut {rc}"
    model = ["units real", "atom_style full", "boundary p p p"]
    bonded = _lammps_styles(tables)
    model += bonded
    model.append(note("cutoff", f"{f.cutoff:g} nm", f"pair_style {style}"))
    if f.pme:
        model.append(
            note("accuracy", f"{f.accuracy:g}", f"kspace_style pppm {f.accuracy:g}")
        )
    model.append(
        note(
            "pairs14",
            f"{f.lj14:g} {f.q14:g}",
            f"special_bonds lj 0 0 {_g(f.lj14)} coul 0 0 {_g(f.q14)}",
        )
    )
    model.append("read_data system.data")
    for i, a in enumerate(types, 1):
        for j, b in enumerate(types[i - 1 :], i):
            sigma, epsilon = f.pair(a, b)
            line = f"pair_coeff {i} {j} {_g(epsilon / _KCAL)} {_g(10 * sigma)}"
            model.append(line)
            if (i, j) in ((1, 1), (1, 2)):
                note("mixing", f"{f.mixing}, {a.element} {b.element}", line)
    model.append(
        note(
            "vdw, tail",
            f"{'shift' if f.shift else 'cut'}, {'yes' if f.tail else 'no'}",
            f"pair_modify shift {'yes' if f.shift else 'no'} tail {'yes' if f.tail else 'no'}",
        )
    )
    model += ["neighbor 2 bin", "neigh_modify delay 0 every 1 check yes"]
    shake = _lammps_shake(setup, tables)
    if shake:
        note("fixed", f"{setup.fixed} distances", shake)
        model.append(shake)
    terms = "ebond eangle edihed evdwl ecoul elong pe".split()
    check = [
        *(
            f"kspace_style pppm {CHECK_ACCURACY:g}" if x.startswith("kspace_style") else x
            for x in model
        ),
        "thermo_modify norm no",
        "run 0",
        'print "KIDEPOLKU ' + " ".join(f"$({t}:%.16g)" for t in terms) + '"',
        "",
    ]
    deck = [*model, note("timestep", f"{1000 * setup.timestep:g} fs",
                         f"timestep {_g(1000 * setup.timestep)}")]  # fmt: skip
    if setup.minimize:
        # The restraint that stands for SHAKE here has no energy term, so the line search of
        # conjugate gradients fails. FIRE follows the forces and does not need the energy.
        deck += [
            "min_style fire",
            "min_modify norm max",
            "timestep 0.5",
            note(
                "minimize",
                f"{setup.minimize} steps",
                f"minimize 0 {_g(FORCE_TARGET / 41.84)} {setup.minimize} {10 * setup.minimize}",
            ),
            f"timestep {_g(1000 * setup.timestep)}",
            f"velocity all create {_g(setup.stages[0].temperature)} {setup.seed} mom yes "
            "rot no dist gaussian loop geom",
        ]
        if shake:
            deck += ["run 0", f"velocity all scale {_g(setup.stages[0].temperature)}"]
    model_lines = [
        note("native", "unchanged", line)
        for part in setup.lines_for("LAMMPS")
        for line in lammps_parts(part)[0]
    ]
    if model_lines:
        # New interactions must be there before the first energy or force is needed.
        place = deck.index(f"timestep {_g(1000 * setup.timestep)}")
        deck[place:place] = model_lines
    for i, stage in enumerate(setup.stages, 1):
        deck += _lammps_stage(setup, i, stage, note, shake)
    files = {
        "system.data": data,
        "in.verify": "# Kidepolku: energy of the starting structure\n" + "\n".join(check),
        "in.lammps": "# Kidepolku. Written for units real\n" + "\n".join(deck) + "\n",
    }
    command: tuple[str, ...] = ("lmp", "-in", "in.lammps", "-log", "log.lammps")
    if setup.cores > 1:
        command += ("-sf", "omp", "-pk", "omp", str(setup.cores))
    ledger.append(Entry("cores", str(setup.cores), "command", " ".join(command)))
    return Translation("LAMMPS", files, (command,), tuple(ledger))


def _lammps_data(setup: Setup, index: dict[Any, int]) -> tuple[str, dict[str, Any]]:
    bond_types: dict[Any, int] = {}
    angle_types: dict[Any, int] = {}
    torsion_types: dict[Any, int] = {}
    atoms: list[str] = []
    bonds: list[str] = []
    angles: list[str] = []
    torsions: list[str] = []
    x, v = 10 * setup.positions, setup.velocities / 100
    for molecule, (kind, first) in enumerate(setup.molecules, 1):
        for i, s in enumerate(kind.sites):
            a = first + i
            place = " ".join(_g(float(c)) for c in x[a])
            mark = f" # {s.residue} {s.name}" if s.residue else ""
            atoms.append(
                f"{a + 1} {molecule} {index[type_key(s)]} {_g(s.charge)} {place}{mark}"
            )
        for i, j, r, k in kind.bonds:
            t = bond_types.setdefault((r, k), len(bond_types) + 1)
            bonds.append(f"{len(bonds) + 1} {t} {first + i + 1} {first + j + 1}")
        for i, j, end, degrees, k in kind.angles:
            t = angle_types.setdefault((degrees, k), len(angle_types) + 1)
            members = f"{first + i + 1} {first + j + 1} {first + end + 1}"
            angles.append(f"{len(angles) + 1} {t} {members}")
        for a, b, c, d, n, phase, k in kind.torsions + kind.impropers:
            t = torsion_types.setdefault((n, phase, k), len(torsion_types) + 1)
            members = " ".join(str(first + i + 1) for i in (a, b, c, d))
            torsions.append(f"{len(torsions) + 1} {t} {members}")
    rows = ["Kidepolku simulation, units real", "", f"{setup.atoms} atoms"]
    rows += [f"{len(index)} atom types"]
    for name, items, kinds in (
        ("bond", bonds, bond_types),
        ("angle", angles, angle_types),
        ("dihedral", torsions, torsion_types),
    ):
        if items:
            rows += [f"{len(items)} {name}s", f"{len(kinds)} {name} types"]
    rows.append("")
    rows += [
        f"0 {_g(10 * side)} {axis}lo {axis}hi"
        for side, axis in zip(setup.box, "xyz", strict=True)
    ]
    rows += ["", "Masses", ""]
    rows += [f"{i} {_g(s.mass)} # {s.element}" for i, s in enumerate(setup.types(), 1)]
    rows += ["", "Atoms # full", "", *atoms, "", "Velocities", ""]
    rows += [
        f"{i} " + " ".join(f"{float(c):.17g}" for c in row) for i, row in enumerate(v, 1)
    ]
    for title, items in (("Bonds", bonds), ("Angles", angles), ("Dihedrals", torsions)):
        if items:
            rows += ["", title, "", *items]
    tables = dict(bond=bond_types, angle=angle_types, dihedral=torsion_types)
    # Coefficients live in the data file, beside the lists that use them.
    # LAMMPS writes K (x - x0)^2 without the factor one half.
    if bond_types:
        rows += ["", "Bond Coeffs", ""]
        rows += [
            f"{t} {_g((k or 0) / 2 / 418.4)} {_g(10 * r)}"
            for (r, k), t in bond_types.items()
        ]
    if angle_types:
        rows += ["", "Angle Coeffs", ""]
        rows += [
            f"{t} {_g((k or 0) / 2 / _KCAL)} {_g(th)}" for (th, k), t in angle_types.items()
        ]
    if torsion_types:
        rows += ["", "Dihedral Coeffs", ""]
        whole = _whole_phases(torsion_types)
        for (n, phase, k), t in torsion_types.items():
            if whole:
                rows.append(f"{t} {_g(k / _KCAL)} {n} {round(phase)} 0")
            else:
                rows.append(f"{t} 1 {_g(k / _KCAL)} {n} {_g(phase)}")
    return "\n".join(rows) + "\n", tables


def _whole_phases(kinds: dict[Any, int]) -> bool:
    return all(math.isclose(p, round(p), abs_tol=1e-9) for _, p, _ in kinds)


def _lammps_styles(tables: dict[str, Any]) -> list[str]:
    rows = []
    if tables["bond"]:
        rows.append("bond_style harmonic")
    if tables["angle"]:
        rows.append("angle_style harmonic")
    if tables["dihedral"]:
        # charmm with weight zero is the plain cosine and accepts whole degrees only.
        whole = _whole_phases(tables["dihedral"])
        rows.append(f"dihedral_style {'charmm' if whole else 'fourier'}")
    return rows


def _lammps_shake(setup: Setup, tables: dict[str, Any]) -> str:
    bonds = [str(t) for (_, k), t in tables["bond"].items() if k is None]
    angles = [str(t) for (_, k), t in tables["angle"].items() if k is None]
    if not bonds:
        return ""
    text = f"fix fixed all shake 1e-6 200 0 b {' '.join(bonds)}"
    text += f" a {' '.join(angles)}" if angles else ""
    # During minimization springs replace the constraints. The default is so stiff that the
    # molecules cannot turn.
    return text + (f" kbond {_g(_SPRING / 836.8)}" if setup.minimize else "")


def _native_lammps(setup: Setup, stage: str, note: Any) -> tuple[list[str], list[str]]:
    """Return the lines that act during one stage, and the lines that remove them again.

    The steps start from zero in each stage, which LAMMPS refuses while a fix is counting.
    Lines for the whole study are therefore given to every stage anew.
    """
    rows = [
        note(f"stage {stage}, native", "unchanged", line)
        for part in setup.lines_for("LAMMPS", "") + setup.lines_for("LAMMPS", stage)
        for line in lammps_parts(part)[1]
    ]
    undo = {"fix": "unfix", "compute": "uncompute", "dump": "undump"}
    cells = [line.split() for line in rows]
    gone = {tuple(c[:2]) for c in cells}
    ends = [
        f"{undo[c[0]]} {c[1]}"
        for c in reversed(cells)
        if c[0] in undo and len(c) > 1 and (undo[c[0]], c[1]) not in gone
    ]
    return rows, ends


def _lammps_stage(setup: Setup, i: int, stage: Stage, note: Any, shake: str) -> list[str]:
    name = label(i, stage)
    bath, piston = methods(stage, "LAMMPS")
    t, tau = _g(stage.temperature), _g(1000 * stage.tau_t)
    what = f"{stage.ensemble} {stage.temperature:g} K {_pressure(stage)}".strip()
    rows = ["", f"# {name}", f"log {name}.log", "reset_timestep 0"]
    baro = ""
    if stage.pressure is not None:
        p = _g(stage.pressure / _ATM)
        baro = f"iso {p} {p} {_g(1000 * stage.tau_p)}"
    if bath == "nose-hoover":
        moves = "npt" if piston else "nvt"
        fixes = [f"fix move all {moves} temp {t} {t} {tau} {baro}".rstrip()]
    else:
        fixes = [f"fix move all nph {baro}" if piston else "fix move all nve"]
        if bath == "v-rescale":
            fixes.append(f"fix bath all temp/csvr {t} {t} {tau} {setup.seed + i}")
        elif bath == "langevin":
            fixes.append(f"fix bath all langevin {t} {t} {tau} {setup.seed + i} zero yes")
    chosen = ", ".join(x for x in (bath, piston) if x) or "velocity Verlet"
    for line in fixes:
        rows.append(note(f"stage {stage.name}", f"{what} ({chosen})", line))
    lines, ends = _native_lammps(setup, stage.name, note)
    rows += lines
    if shake and (bath == "langevin" or any(x.startswith("fix ") for x in lines)):
        # LAMMPS applies fixes in the order they were made. The constraints must see the
        # random forces, or the molecules are heated by about four kelvin at 2 fs.
        rows += ["unfix fixed", shake]
    rows += [
        f"thermo {setup.stride}",
        "thermo_style custom step temp press pe ke vol",
        "thermo_modify norm no lost error format float %.16g",
        f"dump frames all custom {setup.frame_stride} {name}.dump id xu yu zu",
        "dump_modify frames sort id format float %.10g",
        note(
            f"stage {stage.name}",
            f"{stage.steps * setup.timestep:g} ps",
            f"run {stage.steps}",
        ),
        "undump frames",
        *ends,
        *(f"unfix {line.split()[1]}" for line in fixes),
    ]
    return rows


# GROMACS


def gromacs(setup: Setup) -> Translation:
    """Write coordinates, one topology and one parameter file for each stage."""
    ledger: list[Entry] = []
    f = setup.interactions
    top = _gromacs_topology(setup)
    for kind, n in setup.contents:
        ledger.append(
            Entry(
                f"molecule {kind.name}",
                f"{n} × {len(kind.sites)} atoms",
                "system.top",
                "[ moleculetype ], [ molecules ]",
            )
        )
    a = setup.types()[0]
    sigma, epsilon = f.pair(a, a)
    ledger.append(
        Entry(
            "mixing",
            f"{f.mixing}, {a.element} {a.element}",
            "system.top",
            f"[ nonbond_params ] T1 T1 1 {_g(sigma)} {_g(epsilon)}",
        )
    )
    ledger.append(
        Entry(
            "pairs14",
            f"{f.lj14:g} {f.q14:g}",
            "system.top",
            f"[ pairs ] with scaled epsilon, fudgeQQ {_g(f.q14)}",
        )
    )
    files = {"system.gro": _gromacs_structure(setup), "system.top": top}
    if setup.lines_for("GROMACS"):
        # Native lines can then name water or water_O, as the tools do.
        files["index.ndx"] = _gromacs_index(setup)
    base = _gromacs_base(setup)
    files["verify.mdp"] = _mdp(
        base
        | {"integrator": "md-vv", "nsteps": 0, "dt": _g(setup.timestep)}
        | {"continuation": "yes", "nstenergy": 1, "nstcalcenergy": 1}
        | (
            {
                "ewald-rtol": CHECK_ACCURACY,
                "fourierspacing": _g(round(0.06 * min(1, f.cutoff / 0.8), 4)),
                "pme-order": 6,
            }
            if f.pme
            else {}
        )
    )
    for word, value, key in (
        ("cutoff", f"{f.cutoff:g} nm", "rvdw"),
        ("vdw", "shift" if f.shift else "cut", "vdw-modifier"),
        ("tail", "yes" if f.tail else "no", "DispCorr"),
        ("coulomb", "pme" if f.pme else "none", "coulombtype"),
        ("accuracy", f"{f.accuracy:g}", "ewald-rtol"),
        ("accuracy", f"{f.accuracy:g}", "fourierspacing"),
    ):
        if key in base:
            ledger.append(Entry(word, value, "*.mdp", f"{key} = {base[key]}"))
    commands: list[tuple[str, ...]] = []
    start, state = "system.gro", ""

    def add(name: str) -> None:
        nonlocal start, state
        grompp: tuple[str, ...] = ("gmx", "grompp", "-f", f"{name}.mdp")
        grompp += ("-p", "system.top", "-c", start)
        grompp += ("-n", "index.ndx") if "index.ndx" in files else ()
        if state:
            grompp += ("-t", state)
        commands.append((*grompp, "-o", f"{name}.tpr", "-po", f"{name}.out.mdp"))
        commands.append(
            ("gmx", "mdrun", "-deffnm", name, "-ntomp", str(setup.cores), "-nb", "cpu")
        )
        start = f"{name}.gro"

    if setup.minimize:
        # Steepest descent lengthens its step without a limit. The exact solution for rigid
        # water then has no answer and GROMACS crashed for 3 of 24 starting structures.
        # Stiff springs hold the fixed distances here. The stages use the constraints.
        files["minimize.mdp"] = _mdp(
            ({"define": "-DSPRINGS"} if setup.fixed else {})
            | base
            | {"integrator": "steep", "nsteps": setup.minimize, "emstep": 0.002}
            | {"emtol": _g(FORCE_TARGET), "nstenergy": 1}
        )
        ledger.append(
            Entry(
                "minimize",
                f"{setup.minimize} steps",
                "minimize.mdp",
                f"integrator = steep, nsteps = {setup.minimize}",
            )
        )
        add("minimize")
    for i, stage in enumerate(setup.stages, 1):
        name = label(i, stage)
        controls = _gromacs_stage(setup, i, stage)
        parts = setup.lines_for("GROMACS", "") + setup.lines_for("GROMACS", stage.name)
        extra = gromacs_options(parts, base | controls)
        files[f"{name}.mdp"] = _mdp(base | controls | extra)
        for key, value in extra.items():
            native = f"{key} = {value}"
            ledger.append(Entry("native", "unchanged", f"{name}.mdp", native))
        bath, piston = methods(stage, "GROMACS")
        what = f"{stage.ensemble} {stage.temperature:g} K {_pressure(stage)}".strip()
        chosen = ", ".join(x for x in (bath, piston) if x) or "velocity Verlet"
        for key in ("integrator", "tcoupl", "pcoupl", "nsteps"):
            ledger.append(
                Entry(
                    f"stage {stage.name}",
                    f"{stage.steps * setup.timestep:g} ps"
                    if key == "nsteps"
                    else f"{what} ({chosen})",
                    f"{name}.mdp",
                    f"{key} = {controls[key]}",
                )
            )
        add(name)
        state = f"{name}.cpt"
    ledger.append(
        Entry(
            "timestep",
            f"{1000 * setup.timestep:g} fs",
            "*.mdp",
            f"dt = {_g(setup.timestep)}",
        )
    )
    if setup.fixed:
        native = "[ settles ]" if any(k.water_like for k, _ in setup.contents) else ""
        if any(k.constraints() and not k.water_like for k, _ in setup.contents):
            native = ", ".join(x for x in (native, "[ constraints ] with LINCS") if x)
        ledger.append(Entry("fixed", f"{setup.fixed} distances", "system.top", native))
    return Translation("GROMACS", files, tuple(commands), tuple(ledger))


def _mdp(values: dict[str, Any]) -> str:
    return "".join(f"{k} = {v}\n" for k, v in values.items())


def _residue(site: Site, number: int, name: str) -> tuple[str, str]:
    """Return number and name of the residue. A small molecule is one residue of its own."""
    if not site.residue:
        return str(number), name
    _, number_, name = site.residue.split(":")
    return number_, name


def _gromacs_structure(setup: Setup) -> str:
    rows = ["Kidepolku simulation, nm and nm/ps", str(setup.atoms)]
    names = _residues(setup)
    a = 0
    for m, (kind, _) in enumerate(setup.molecules, 1):
        for s in kind.sites:
            fields = [f"{float(c):15.10f}" for c in setup.positions[a]]
            fields += [f"{float(c):15.11f}" for c in setup.velocities[a]]
            if any(len(part) != 15 for part in fields):
                raise ValueError("A position or velocity exceeds the GRO field width.")
            a += 1
            # This format has no column for an insertion code such as 52A. The topology has.
            number, name = _residue(s, m, names[kind.name])
            count = int(number.rstrip(ascii_letters))
            count = count % 100000 if count > 0 else count
            rows.append(
                f"{count:5d}{name[:5]:<5}{s.name[:5]:>5}{a % 100000:5d}" + "".join(fields)
            )
    rows.append(" ".join(f"{side:.12f}" for side in setup.box))
    return "\n".join(rows) + "\n"


def groups_of(setup: Setup) -> dict[str, list[int]]:
    """Name every group: all atoms, each molecule and each atom name of a molecule.

    protein_CA holds the atom of every residue, and protein_backbone N, CA and C of all.
    """
    return {"System": list(range(setup.atoms))} | _named(setup, "_")


def _named(setup: Setup, mark: str) -> dict[str, list[int]]:
    found: dict[str, list[int]] = {}
    for kind, first in setup.molecules:
        for i, site in enumerate(kind.sites):
            found.setdefault(kind.name, []).append(first + i)
            found.setdefault(f"{kind.name}{mark}{site.name}", []).append(first + i)
    for kind, first in setup.molecules:
        if chain := kind.backbone():
            rows = found.setdefault(f"{kind.name}{mark}backbone", [])
            rows += [first + i for i in chain]
    return found


def _gromacs_index(setup: Setup) -> str:
    rows = []
    for name, atoms in groups_of(setup).items():
        rows.append(f"[ {name} ]")
        rows += [
            " ".join(str(a + 1) for a in atoms[i : i + 15])
            for i in range(0, len(atoms), 15)
        ]
    return "\n".join(rows) + "\n"


_TABLE = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge "
    "As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm "
    "Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()


def _number(element: str) -> int:
    """Return the atomic number, or zero for a site that is not an atom."""
    return _TABLE.index(element) + 1 if element in _TABLE else 0


def _residues(setup: Setup) -> dict[str, str]:
    return {kind.name: f"M{i}" for i, (kind, _) in enumerate(setup.contents, 1)}


def _gromacs_topology(setup: Setup) -> str:
    f = setup.interactions
    types = setup.types()
    index = {type_key(s): f"T{i}" for i, s in enumerate(types, 1)}
    # Every pair is written out, so no mixing rule of the engine is ever used.
    rows = ["; Kidepolku. Pairs, exclusions and mixing are explicit", "[ defaults ]"]
    rows += [f"1 2 no 1 {_g(f.q14)}", "[ atomtypes ]"]
    # Tools such as gmx hbond know an element by its atomic number only.
    rows += [
        f"{index[type_key(s)]} {_number(s.element)} {_g(s.mass)} 0 A {_g(s.sigma)} "
        f"{_g(s.epsilon)} ; {s.element}"
        for s in types
    ]
    rows.append("[ nonbond_params ]")
    for i, a in enumerate(types):
        for b in types[i:]:
            sigma, epsilon = f.pair(a, b)
            rows.append(
                f"{index[type_key(a)]} {index[type_key(b)]} 1 {_g(sigma)} {_g(epsilon)}"
            )
    names = _residues(setup)
    for kind, _ in setup.contents:
        rows += _gromacs_molecule(setup, kind, names[kind.name], index)
    rows += ["[ system ]", "Kidepolku simulation", "[ molecules ]"]
    rows += [f"{names[kind.name]} {n}" for kind, n in setup.contents]
    return "\n".join(rows) + "\n"


def _gromacs_molecule(
    setup: Setup, kind: Species, name: str, index: dict[Any, str]
) -> list[str]:
    f = setup.interactions
    rows = [f"; {kind.name}: {kind.source}", "[ moleculetype ]", f"{name} 0", "[ atoms ]"]
    rows += [
        f"{i} {index[type_key(s)]} {' '.join(_residue(s, 1, name))} {s.name[:5]} {i} "
        f"{_g(s.charge)} {_g(s.mass)}"
        for i, s in enumerate(kind.sites, 1)
    ]
    soft = [b for b in kind.bonds if b[3] is not None]
    if soft:
        rows.append("[ bonds ]")
        rows += [f"{i + 1} {j + 1} 1 {_g(r)} {_g(k or 0)}" for i, j, r, k in soft]
    fixed = kind.constraints()
    if fixed and setup.minimize:
        rows += ["#ifdef SPRINGS", "[ bonds ]"]
        rows += [f"{i + 1} {j + 1} 1 {_g(r)} {_g(_SPRING)}" for i, j, r in fixed]
        rows.append("#else")
    if kind.water_like:
        rows += ["[ settles ]", f"1 1 {_g(fixed[0][2])} {_g(fixed[2][2])}"]
    elif fixed:
        rows.append("[ constraints ]")
        rows += [f"{i + 1} {j + 1} 1 {_g(r)}" for i, j, r in fixed]
    if fixed and setup.minimize:
        rows.append("#endif")
    bent = [a for a in kind.angles if a[4] is not None]
    if bent:
        rows.append("[ angles ]")
        rows += [
            f"{i + 1} {j + 1} {end + 1} 1 {_g(th)} {_g(k or 0)}"
            for i, j, end, th, k in bent
        ]
    for torsions, form in ((kind.torsions, 9), (kind.impropers, 4)):
        if torsions:
            rows.append("[ dihedrals ]")
            rows += [
                f"{a + 1} {b + 1} {c + 1} {d + 1} {form} {_g(phase)} {_g(k)} {n}"
                for a, b, c, d, n, phase, k in torsions
            ]
    apart = kind.separations()
    close = [p for p, d in apart.items() if d == 3]
    if close and (f.lj14 or f.q14):
        rows.append("[ pairs ]")
        for i, j in close:
            sigma, epsilon = f.pair(kind.sites[i], kind.sites[j])
            rows.append(f"{i + 1} {j + 1} 1 {_g(sigma)} {_g(epsilon * f.lj14)}")
    if apart:
        rows.append("[ exclusions ]")
        rows += [f"{i + 1} {j + 1}" for i, j in apart]
    return rows


def _gromacs_base(setup: Setup) -> dict[str, Any]:
    f = setup.interactions
    base: dict[str, Any] = {
        "comm-mode": "Linear",
        "nstcomm": 100,
        "pbc": "xyz",
        "cutoff-scheme": "Verlet",
        "coulombtype": "PME" if f.pme else "Cut-off",
        "coulomb-modifier": "None",
        "rcoulomb": _g(f.cutoff),
        "vdwtype": "Cut-off",
        "vdw-modifier": "Potential-shift" if f.shift else "None",
        "rvdw": _g(f.cutoff),
        "DispCorr": "EnerPres" if f.tail else "no",
        "constraints": "none",
        "constraint-algorithm": "LINCS",
        "lincs-order": 6,
        "lincs-iter": 2,
    }
    if f.pme:
        # The mesh error of order 4 falls with the fourth power of the spacing. The usual
        # GROMACS values of 0.12 nm and 1e-5 are the coarsest that are written here.
        base |= {
            "ewald-rtol": f"{min(1e-5, f.accuracy):g}",
            "pme-order": 4,
            "fourierspacing": _g(round(0.12 * min(1, f.accuracy / 1e-4) ** 0.25, 4)),
        }
    margin = 0.95 if any(s.ensemble == "NPT" for s in setup.stages) else 1.0
    if 2 * (f.cutoff + 0.15) < margin * min(setup.box):
        base |= {"nstlist": 10, "verlet-buffer-tolerance": 0.001}
    else:
        # A small cell has no room for a buffer. The list is rebuilt at every step.
        base |= {"nstlist": 1, "verlet-buffer-tolerance": -1, "rlist": _g(f.cutoff)}
    return base


def _gromacs_stage(setup: Setup, i: int, stage: Stage) -> dict[str, Any]:
    bath, piston = methods(stage, "GROMACS")
    first = i == 1
    rows: dict[str, Any] = {
        "integrator": "sd" if bath == "langevin" else "md-vv",
        "nsteps": stage.steps,
        "dt": _g(setup.timestep),
        "continuation": "no" if first else "yes",
        "gen-vel": "yes" if first and setup.minimize else "no",
        "ld-seed": setup.seed + i,
        "tcoupl": {"v-rescale": "v-rescale", "nose-hoover": "nose-hoover"}.get(
            bath or "", "no"
        ),
        "pcoupl": "C-rescale" if piston else "no",
        "nstxout": setup.frame_stride,
        "nstvout": 0,
        "nstfout": 0,
        "nstenergy": setup.stride,
        "nstcalcenergy": setup.stride,
        "nstlog": max(setup.stride, stage.steps // 10 // setup.stride * setup.stride),
    }
    if first and setup.minimize:
        rows |= {"gen-temp": _g(stage.temperature), "gen-seed": setup.seed}
    if bath:
        rows |= {
            "tc-grps": "System",
            "tau-t": _g(stage.tau_t),
            "ref-t": _g(stage.temperature),
        }
        if bath == "v-rescale":
            rows["nsttcouple"] = 1
    if piston and stage.pressure is not None:
        rows |= {
            "pcoupltype": "isotropic",
            "nstpcouple": 10,
            "tau-p": _g(stage.tau_p),
            # It sets how fast the box reacts. The average volume does not depend on it.
            "compressibility": "4.5e-5",
            "ref-p": _g(10 * stage.pressure),
        }
    return rows


# OpenMM


def openmm(setup: Setup) -> Translation:
    """Write the model as JSON beside a script that needs OpenMM and NumPy only."""
    f = setup.interactions
    stages = []
    ledger = [
        Entry(
            f"molecule {kind.name}",
            f"{n} × {len(kind.sites)} atoms",
            "model.json",
            "HarmonicBondForce, HarmonicAngleForce, PeriodicTorsionForce, constraints",
        )
        for kind, n in setup.contents
    ]
    plain = not f.shift and f.mixing == "Lorentz-Berthelot"
    lj = "NonbondedForce" if plain else "CustomNonbondedForce"
    ledger += [
        Entry(
            "cutoff", f"{f.cutoff:g} nm", "run.py", f"{lj}.setCutoffDistance({f.cutoff:g})"
        ),
        Entry(
            "vdw, mixing",
            f"{'shift' if f.shift else 'cut'}, {f.mixing}",
            "run.py",
            lj if plain else f"{lj} with an explicit formula",
        ),
        Entry(
            "tail",
            "yes" if f.tail else "no",
            "run.py",
            ("setUseDispersionCorrection" if plain else "setUseLongRangeCorrection")
            + f"({f.tail})",
        ),
        Entry(
            "pairs14",
            f"{f.lj14:g} {f.q14:g}",
            "run.py",
            "NonbondedForce.addException for each pair",
        ),
    ]
    if f.pme:
        ledger.append(
            Entry(
                "accuracy",
                f"{f.accuracy:g}",
                "run.py",
                f"setEwaldErrorTolerance({f.accuracy:g})",
            )
        )
    for i, stage in enumerate(setup.stages, 1):
        bath, piston = methods(stage, "OpenMM")
        integrator = {
            None: "CustomIntegrator (velocity Verlet)",
            "nose-hoover": "NoseHooverIntegrator",
            "langevin": "LangevinMiddleIntegrator",
        }[bath]
        what = f"{stage.ensemble} {stage.temperature:g} K {_pressure(stage)}".strip()
        ledger.append(Entry(f"stage {stage.name}", what, "run.py", integrator))
        if piston:
            ledger.append(
                Entry(
                    f"stage {stage.name}",
                    what,
                    "run.py",
                    "MonteCarloBarostat, every 25 steps",
                )
            )
        stages.append(
            dict(
                name=label(i, stage),
                ensemble=stage.ensemble,
                steps=stage.steps,
                temperature_K=stage.temperature,
                pressure_bar=None if stage.pressure is None else 10 * stage.pressure,
                thermostat=bath,
                barostat=piston,
                coupling_ps=stage.tau_t,
            )
        )
    ledger += [
        Entry("timestep", f"{1000 * setup.timestep:g} fs", "model.json", "timestep_ps"),
        Entry(
            "minimize", f"{setup.minimize} steps", "run.py", "LocalEnergyMinimizer.minimize"
        ),
        Entry("cores", str(setup.cores), "run.py", "CPU platform, Threads"),
    ]
    model = dict(
        units="nm, ps, g/mol, kJ/mol, e, degrees. Harmonic terms are k/2 (x - x0)^2",
        molecules=[
            dict(
                name=kind.name,
                count=n,
                source=kind.source,
                sites=[
                    dict(
                        name=s.name,
                        element=s.element,
                        mass=s.mass,
                        charge=s.charge,
                        sigma=s.sigma,
                        epsilon=s.epsilon,
                        **(dict(residue=s.residue) if s.residue else {}),
                    )
                    for s in kind.sites
                ],
                bonds=[b for b in kind.bonds if b[3] is not None],
                angles=[a for a in kind.angles if a[4] is not None],
                torsions=kind.torsions + kind.impropers,
                constraints=kind.constraints(),
                excluded=[p for p, d in kind.separations().items() if d < 3],
                pairs14=[p for p, d in kind.separations().items() if d == 3],
            )
            for kind, n in setup.contents
        ],
        nonbonded=dict(
            cutoff=f.cutoff,
            shift=f.shift,
            tail=f.tail,
            pme=f.pme,
            accuracy=f.accuracy,
            mixing=f.mixing,
            lj14=f.lj14,
            q14=f.q14,
        ),
        box=setup.box,
        minimize=setup.minimize,
        minimize_force=FORCE_TARGET,
        timestep_ps=setup.timestep,
        seed=setup.seed,
        stride=setup.stride,
        frame_stride=setup.frame_stride,
        threads=setup.cores,
        stages=stages,
    )
    start = dict(positions=setup.positions.tolist(), velocities=setup.velocities.tolist())
    script = resources.files("kidepolku").joinpath("_openmm_script.py").read_text("utf-8")
    files = {
        "model.json": json.dumps(model, indent=1) + "\n",
        "start.json": json.dumps(start) + "\n",
        "run.py": script,
    }
    if parts := setup.lines_for("OpenMM"):
        files["native.py"] = openmm_module(parts, _named_atoms(setup))
        for part in parts:
            for line in part.lines:
                where = f"stage {part.stage}, native" if part.stage else "native"
                ledger.append(Entry(where, "unchanged", "native.py", line.strip()))
    return Translation("OpenMM", files, (("python", "run.py"),), tuple(ledger))


def _named_atoms(setup: Setup) -> dict[str, list[int]]:
    """List the atoms of each molecule kind and of each of its sites, counted from zero."""
    return _named(setup, ".")


def translate(setup: Setup, engine: str) -> Translation:
    """Translate, or explain what this engine cannot do."""
    if problems := limits(setup, engine):
        raise ValueError(" ".join(problems))
    return {"LAMMPS": lammps, "GROMACS": gromacs, "OpenMM": openmm}[engine](setup)
