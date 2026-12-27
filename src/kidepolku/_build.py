"""Turn the words and blocks of a simulation study into one engine-neutral setup."""

from __future__ import annotations

import io
import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import replace
from importlib import import_module
from pathlib import Path
from typing import Any

from ._blocks import (
    WORD_UNITS,
    Block,
    StudyError,
    local_file,
    pick,
    quantity,
    table,
    whole,
    whole_steps,
)
from ._native import Native
from ._native import read as read_native
from ._pack import extent, place, side_for, taken_volume
from ._setup import (
    AVOGADRO,
    Interactions,
    R,
    Setup,
    Site,
    Species,
    Stage,
    check_species,
)
from .units import K, MPa, fs, g_per_cm3, nm, ps

# Conventional atomic weights, IUPAC 2021 abridged to four or five digits.
WEIGHTS = dict(
    zip(
        (
            "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu "
            "Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba W "
            "Pt Au Hg Pb"
        ).split(),
        (
            1.008, 4.0026, 6.94, 9.0122, 10.81, 12.011, 14.007, 15.999, 18.998, 20.180,
            22.990, 24.305, 26.982, 28.085, 30.974, 32.06, 35.45, 39.95, 39.098, 40.078,
            44.956, 47.867, 50.942, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.38,
            69.723, 72.630, 74.922, 78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224,
            92.906, 95.95, 101.07, 102.91, 106.42, 107.87, 112.41, 114.82, 118.71, 121.76,
            127.60, 126.90, 131.29, 132.91, 137.33, 183.84, 195.08, 196.97, 200.59, 207.2,
        ),
        strict=True,
    )
)  # fmt: skip

# Rigid three-site water: O-H length, H-O-H angle, sigma, epsilon and hydrogen charge.
_WATER = {
    "SPC/E": (0.1, 109.47, 0.316557, 0.650194, 0.4238, "10.1021/j100308a038"),
    "SPC": (0.1, 109.47, 0.316557, 0.650194, 0.41, "10.1007/978-94-015-7658-1_21"),
    "TIP3P": (0.09572, 104.52, 0.315061, 0.636386, 0.417, "10.1063/1.445869"),
}
WATER_MODELS = tuple(_WATER)
# Density of real water in g/cm3 at 298 K. SPC/E and TIP3P are within two percent of it at
# 300 K. An NPT stage brings the box to the density of the model.
WATER_DENSITY = 0.997

# Ions of Joung and Cheatham as Amber lists them: half the distance of the energy minimum in
# angstrom and its depth in kcal/mol. Each set was fitted in one water model.
_IONS = {
    "SPC/E": {
        "Li+": (0.791, 0.3367344),
        "Na+": (1.212, 0.3526418),
        "K+": (1.593, 0.4297054),
        "Rb+": (1.737, 0.4451036),
        "Cs+": (2.021, 0.0898565),
        "F-": (2.257, 0.0074005),
        "Cl-": (2.711, 0.0127850),
        "Br-": (2.751, 0.0269586),
        "I-": (2.919, 0.0427845),
    },
    "TIP3P": {
        "Li+": (1.025, 0.0279896),
        "Na+": (1.369, 0.0874393),
        "K+": (1.705, 0.1936829),
        "Rb+": (1.813, 0.3278219),
        "Cs+": (1.976, 0.4065394),
        "F-": (2.303, 0.0033640),
        "Cl-": (2.513, 0.0355910),
        "Br-": (2.608, 0.0586554),
        "I-": (2.860, 0.0536816),
    },
}
ION_MODELS = tuple(_IONS["SPC/E"])

SETUP_WORDS = (
    "box",
    "density",
    "padding",
    "coordinates",
    "cutoff",
    "vdw",
    "tail",
    "coulomb",
    "accuracy",
    "mixing",
    "pairs14",
    "ensemble",
    "temperature",
    "pressure",
    "thermostat",
    "barostat",
    "coupling",
    "pcoupling",
    "timestep",
    "time",
    "minimize",
    "sample",
    "frames",
    "equilibrate",
    "rdf",
    "cores",
)
SETUP_DEFAULTS = {
    "cutoff": "1 nm",
    "vdw": "cut",
    "coulomb": "pme",
    "accuracy": "1e-4",
    "mixing": "Lorentz-Berthelot",
    "coupling": "100 fs",
    "pcoupling": "2 ps",
    "timestep": "2 fs",
    "sample": "20 fs",
    "frames": "100",
    "seed": "42",
    "cores": "1",
}
THERMOSTATS = ("nose-hoover", "v-rescale", "langevin")
BAROSTATS = ("nose-hoover", "c-rescale", "monte-carlo")
_STAGE = (
    "ensemble",
    "temperature",
    "pressure",
    "thermostat",
    "barostat",
    "coupling",
    "pcoupling",
)
_CHARGES = {"Gasteiger": "gasteiger", "AM1-BCC": "am1bcc"}


def _water(name: str, model: str) -> Species:
    length, degrees, sigma, epsilon, charge, doi = _WATER[model]
    half = math.radians(degrees / 2)
    x, y = length * math.sin(half), length * math.cos(half)
    hydrogen = {"element": "H", "mass": WEIGHTS["H"], "charge": charge}
    return Species(
        name=name,
        sites=(
            Site("O", "O", WEIGHTS["O"], -2 * charge, sigma, epsilon),
            Site("H1", sigma=0.0, epsilon=0.0, **hydrogen),  # type: ignore[arg-type]
            Site("H2", sigma=0.0, epsilon=0.0, **hydrogen),  # type: ignore[arg-type]
        ),
        shape=((0.0, 0.0, 0.0), (x, y, 0.0), (-x, y, 0.0)),
        bonds=((0, 1, length, None), (0, 2, length, None)),
        angles=((1, 0, 2, degrees, None),),
        source=f"{model} water, https://doi.org/{doi}",
    )


def waters(study: Sequence[Block]) -> tuple[str, ...]:
    """Name the water models of a study. The order of its blocks makes no difference."""
    given = {
        part.value.casefold()
        for block in study
        if block.word == "molecule"
        for part in block.children()
        if part.word == "model"
    }
    return tuple(w for w in WATER_MODELS if w.casefold() in given)


def fills(block: Block) -> bool:
    """Report a molecule whose number follows from the free volume of the box."""
    return block.word == "molecule" and block.value.casefold() == "fill"


def _ion(name: str, model: str, water: tuple[str, ...]) -> Species:
    """Take the values that were fitted in the water of this study."""
    if len(water) != 1 or water[0] not in _IONS:
        here = (
            f"This study has {' and '.join(water)} water, so none of them is right."
            if len(water) > 1
            else f"They are not for {water[0]}."
            if water
            else "This study has no named water."
        )
        raise StudyError(
            f"molecule {name}: the Joung-Cheatham values of {model} belong to one water model, "
            f"either SPC/E or TIP3P. {here} Use one of these two, or write your own values in "
            "an atoms table."
        )
    half, depth = _IONS[water[0]][model]
    element = model[:-1]
    charge = 1.0 if model.endswith("+") else -1.0
    sigma = 0.2 * half / 2 ** (1 / 6)
    return Species(
        name,
        (Site(element, element, WEIGHTS[element], charge, sigma, 4.184 * depth),),
        ((0.0, 0.0, 0.0),),
        source=f"{model} of Joung and Cheatham for {water[0]} water, "
        "https://doi.org/10.1021/jp8001614",
    )


def _written(block: Block, parts: dict[str, Block]) -> Species:
    """Read a molecule whose parameters are all written in the study."""
    if "atoms" not in parts:
        raise StudyError(
            f"Line {block.line}: {block.title} needs an atoms table, or model, smiles or file."
        )
    kinds = {
        "name": "text",
        "element": "text",
        "mass": "mass",
        "charge": "charge",
        "sigma": "length",
        "epsilon": "energy",
        "x": "length",
        "y": "length",
        "z": "length",
    }
    rows = table(parts["atoms"], kinds)
    needed = {"element", "sigma", "epsilon"} | (
        {"x", "y", "z", "name"} if len(rows) > 1 else set()
    )
    if missing := sorted(needed - rows[0].keys()):
        raise StudyError(
            f"Line {parts['atoms'].line}: the atoms table lacks {', '.join(missing)}."
        )
    sites = []
    for row in rows:
        element = row["element"]
        if "mass" not in row and element not in WEIGHTS:
            raise StudyError(f"Line {row['line']}: add a mass column for {element!r}.")
        if not re.fullmatch(r"[A-Z][a-z]?", element):
            raise StudyError(f"Line {row['line']}: {element!r} is not an element symbol.")
        name = row.get("name", element)
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_+-]{0,7}", name):
            raise StudyError(f"Line {row['line']}: use up to 8 letters and digits as name.")
        sites.append(
            Site(
                name,
                element,
                float(row.get("mass", WEIGHTS.get(element, 0))),
                float(row.get("charge", 0)),
                float(row["sigma"]),
                float(row["epsilon"]),
            )
        )
    order = {s.name: i for i, s in enumerate(sites)}

    def atoms(row: Mapping[str, str], count: int) -> list[int]:
        found = []
        for i in range(count):
            name = row[f"a{i}"]
            if name not in order:
                raise StudyError(f"Line {row['line']}: no atom named {name!r}.")
            found.append(order[name])
        if len(set(found)) != count:
            raise StudyError(f"Line {row['line']}: an atom appears twice.")
        return found

    def force(row: Mapping[str, str]) -> float | None:
        return None if row["k"] == "fixed" else float(row["k"])

    def rows_of(word: str, columns: dict[str, str], count: int) -> list[dict[str, str]]:
        if word not in parts:
            return []
        found = table(parts[word], columns, count)
        if missing := sorted(columns.keys() - found[0].keys()):
            raise StudyError(f"Line {parts[word].line}: {word} lacks {', '.join(missing)}.")
        return found

    bonds = tuple(
        (*atoms(r, 2), float(r["length"]), force(r))
        for r in rows_of("bonds", {"length": "length", "k": "bond k"}, 2)
    )
    angles = tuple(
        (*atoms(r, 3), float(r["angle"]), force(r))
        for r in rows_of("angles", {"angle": "angle", "k": "angle k"}, 3)
    )

    def torsions(word: str) -> tuple[Any, ...]:
        columns = {"n": "count", "phase": "angle", "k": "energy"}
        found = []
        for r in rows_of(word, columns, 4):
            if not re.fullmatch(r"[1-6]", r["n"]):
                raise StudyError(f"Line {r['line']}: n is a whole number from 1 to 6.")
            if r["k"] == "fixed":
                raise StudyError(f"Line {r['line']}: only bonds and angles can be fixed.")
            found.append((*atoms(r, 4), int(r["n"]), float(r["phase"]), float(r["k"])))
        return tuple(found)

    shape = tuple(tuple(float(r.get(axis, 0)) for axis in "xyz") for r in rows)
    return Species(
        block.label,
        tuple(sites),
        shape,  # type: ignore[arg-type]
        bonds,  # type: ignore[arg-type]
        angles,  # type: ignore[arg-type]
        torsions("dihedrals"),
        torsions("impropers"),
    )


def _openff(
    block: Block, parts: dict[str, Block], folder: Path | None, seed: int
) -> Species:
    """Assign an OpenFF force field to any molecule given as SMILES or as an SDF file."""
    if "forcefield" not in parts or "charges" not in parts:
        raise StudyError(
            f"Line {block.line}: {block.title} needs forcefield, for example openff-2.2.1, and "
            "charges, either AM1-BCC or Gasteiger. Neither is chosen for you."
        )
    charges = pick(parts["charges"].value, tuple(_CHARGES), "charges")
    name = parts["forcefield"].value
    if not re.fullmatch(r"openff(_unconstrained)?-[0-9]+\.[0-9]+\.[0-9]+", name):
        raise StudyError(
            f"forcefield: {name!r} is unknown. Write a name like openff-2.2.1."
        )
    try:
        toolkit = import_module("openff.toolkit")
        mm = import_module("openmm")
    except ImportError as exc:
        raise StudyError(
            "forcefield: OpenFF is not installed. Run: python -m pip install 'kidepolku[openff]'"
        ) from exc
    notes: tuple[tuple[str, str, str], ...] = ()
    try:
        if "smiles" in parts:
            molecule, notes = _from_smiles(toolkit, block.label, parts["smiles"].value)
        else:
            path = local_file(parts["file"].value, folder, "file")
            molecule = toolkit.Molecule.from_file(str(path))
        if isinstance(molecule, list):
            raise ValueError("The file holds several molecules. Use one for each block.")
        # Name the program, so another charge method can never answer instead.
        tools = import_module("openff.toolkit.utils.toolkits")
        wrapper = {
            "Gasteiger": tools.RDKitToolkitWrapper,
            "AM1-BCC": tools.AmberToolsToolkitWrapper,
        }[charges]
        if not wrapper.is_available():
            raise StudyError(
                f"charges: {charges} needs AmberTools, which was not found. On Linux add it "
                "with: bash install/more.sh FOLDER ambertools. It does not exist for Windows. "
                "Gasteiger charges work everywhere."
            )
        if charges == "AM1-BCC":
            _bond_charges(block.title, molecule, wrapper())
        else:
            molecule.assign_partial_charges(
                _CHARGES[charges],
                use_conformers=molecule.conformers,
                toolkit_registry=wrapper(),
            )
        if not all(math.isfinite(q) for q in molecule.partial_charges.m):
            raise StudyError(
                f"charges: {charges} gives no number for {block.title}. "
                + ("Use AM1-BCC." if charges == "Gasteiger" else "Use Gasteiger.")
            )
        field = toolkit.ForceField(f"{name}.offxml")
        system = field.create_openmm_system(
            molecule.to_topology(), charge_from_molecules=[molecule]
        )
    except StudyError:
        raise
    except Exception as exc:
        raise StudyError(f"{block.title}: OpenFF stopped. {str(exc)[:300]}") from exc
    numbers: dict[str, int] = {}
    labels = []
    for atom in molecule.atoms:
        numbers[atom.symbol] = numbers.get(atom.symbol, 0) + 1
        labels.append(f"{atom.symbol}{numbers[atom.symbol]}")
    shape = [
        tuple(float(v) for v in row) for row in molecule.conformers[0].m_as("nanometer")
    ]
    kind = _from_system(
        mm,
        system,
        block.label,
        labels,
        [a.symbol for a in molecule.atoms],
        shape,
        f"{name} with {charges} charges, {molecule.to_smiles(explicit_hydrogens=False)}",
        [(b.atom1_index, b.atom2_index) for b in molecule.bonds],
    )
    return replace(kind, notes=notes)


def _bond_charges(title: str, molecule: Any, wrapper: Any) -> None:
    """Give the molecule its AM1-BCC charges, or refuse those of a changed molecule."""
    from ._charges import am1bcc

    text = io.StringIO()
    rdkit = import_module("openff.toolkit.utils.toolkits").RDKitToolkitWrapper()
    rdkit.to_file_obj(molecule, text, "sdf")
    found = am1bcc(text.getvalue().encode("ascii"), round(molecule.total_charge.m))
    if found.moved:
        raise StudyError(
            f"charges: AM1-BCC relaxes {title} in vacuum, and there a proton moved to another "
            "atom. The charges would belong to another molecule. Use charges: Gasteiger."
        )
    # Rounding of the program leaves a small rest. OpenFF spreads it over the atoms as well.
    rest = (molecule.total_charge.m - math.fsum(found.values)) / len(found.values)
    np = import_module("numpy")
    unit = import_module("openff.units").unit
    values = np.array([q + rest for q in found.values])
    molecule.partial_charges = unit.Quantity(values, unit.elementary_charge)


def _from_smiles(
    toolkit: Any, name: str, smiles: str
) -> tuple[Any, tuple[tuple[str, str, str], ...]]:
    """Make one shape. If the text leaves the isomer open, a note says which one was made."""
    errors = import_module("openff.toolkit.utils.exceptions")
    try:
        molecule = toolkit.Molecule.from_smiles(smiles)
        molecule.generate_conformers(n_conformers=1)
        return molecule, ()
    except errors.UndefinedStereochemistryError:
        molecule = toolkit.Molecule.from_smiles(smiles, allow_undefined_stereo=True)
        molecule.generate_conformers(n_conformers=1)
    chem = import_module("rdkit.Chem")
    drawn = molecule.to_rdkit()
    chem.AssignStereochemistryFrom3D(drawn)
    made = chem.MolToSmiles(chem.RemoveHs(drawn))
    note = (
        "stereo",
        f"{name}: the smiles line leaves a stereo centre or a double bond open. One isomer "
        f"was made without a reason to prefer it: {made}",
        f"Write the isomer that you study, for example smiles: {made}",
    )
    return molecule, (note,)


def _amber(block: Block, parts: dict[str, Block], folder: Path | None) -> Species:
    """Read a prepared protein, whose hydrogens and termini are complete, with ff14SB."""
    if "forcefield" not in parts:
        raise StudyError(
            f"Line {block.line}: {block.title} needs forcefield: ff14SB for a protein."
        )
    if "charges" in parts:
        raise StudyError(f"{block.title}: the charges of a protein come from ff14SB.")
    pick(parts["forcefield"].value, ("ff14SB",), "forcefield")
    path = local_file(parts["file"].value, folder, "file")
    from ._amber import parameters

    try:
        found = parameters(path.read_bytes())
    except ImportError as exc:
        raise StudyError(
            "forcefield: OpenMM is not installed. Run: python -m pip install 'kidepolku[openmm]'"
        ) from exc
    except (OSError, ValueError) as exc:
        raise StudyError(f"{block.title}, {path.name}: {exc}") from exc
    if not found.names:
        raise StudyError(f"{block.title}: {path.name} holds no atoms.")
    return _from_system(
        import_module("openmm"),
        found.system,
        block.label,
        found.names,
        found.elements,
        found.shape,
        f"ff14SB, {path.name}, https://doi.org/10.1021/acs.jctc.5b00255",
        found.bonds,
        found.residues,
    )


def _from_system(
    mm: Any,
    system: Any,
    name: str,
    labels: list[str],
    elements: list[str],
    shape: list[Any],
    source: str,
    graph: list[tuple[int, int]],
    residues: list[str] | None = None,
) -> Species:
    """Read every parameter back from the system that the force field package built."""
    u = mm.unit
    kj, rad = u.kilojoule_per_mole, u.radian
    bonds: list[Any] = []
    angles: list[Any] = []
    torsions: list[Any] = []
    impropers: list[Any] = []
    sites: list[Site] = []
    joined = {frozenset(p) for p in graph}
    for k in range(system.getNumConstraints()):
        i, j, d = system.getConstraintParameters(k)
        if frozenset((i, j)) not in joined:
            raise StudyError(
                f"{name}: this force field fixes an angle. That is not supported."
            )
        bonds.append((i, j, d.value_in_unit(u.nanometer), None))
    lj14 = q14 = None
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for t in range(force.getNumBonds()):
                i, j, r, k = force.getBondParameters(t)
                k = k.value_in_unit(kj / u.nanometer**2)
                bonds.append((i, j, r.value_in_unit(u.nanometer), k))
        elif isinstance(force, mm.HarmonicAngleForce):
            for t in range(force.getNumAngles()):
                i, j, end, th, k = force.getAngleParameters(t)
                angles.append(
                    (
                        i,
                        j,
                        end,
                        math.degrees(th.value_in_unit(rad)),
                        k.value_in_unit(kj / rad**2),
                    )
                )
        elif isinstance(force, mm.PeriodicTorsionForce):
            for t in range(force.getNumTorsions()):
                a, b, c, d, n, phase, k = force.getTorsionParameters(t)
                k = k.value_in_unit(kj)
                if k == 0:
                    continue
                row = (a, b, c, d, n, math.degrees(phase.value_in_unit(rad)), k)
                chain = all(frozenset(p) in joined for p in ((a, b), (b, c), (c, d)))
                (torsions if chain else impropers).append(row)
        elif isinstance(force, mm.NonbondedForce):
            for i in range(force.getNumParticles()):
                q, s, e = force.getParticleParameters(i)
                sites.append(
                    Site(
                        labels[i],
                        elements[i],
                        system.getParticleMass(i).value_in_unit(u.dalton),
                        q.value_in_unit(u.elementary_charge),
                        s.value_in_unit(u.nanometer),
                        e.value_in_unit(kj),
                    )
                )
            lj14, q14 = _scales(name, force, sites, u)
        elif not isinstance(force, mm.CMMotionRemover):
            raise StudyError(f"{name}: {type(force).__name__} is not supported.")
    # Partial charges are rounded by some tools. Remove a residue below 1e-3 e.
    net = math.fsum(s.charge for s in sites)
    if abs(net - round(net)) > 1e-3:
        raise StudyError(f"{name}: the partial charges sum to {net:.4g} e.")
    if graph and (lj14, q14) != (None, None) and lj14 is not None and q14 is not None:
        if abs(lj14 - 0.5) > 1e-6 or abs(q14 - 5 / 6) > 1e-6:
            raise StudyError(f"{name}: unexpected 1-4 factors {lj14:.6g} and {q14:.6g}.")
    pull = (net - round(net)) / len(sites)
    owners = residues or [""] * len(sites)
    sites = [
        replace(s, charge=s.charge - pull, residue=r)
        for s, r in zip(sites, owners, strict=True)
    ]
    lengths = {frozenset(b[:2]): b[2] for b in bonds if b[3] is None}
    return Species(
        name,
        tuple(sites),
        _snap(shape, lengths, graph),
        tuple(bonds),
        tuple(angles),
        tuple(torsions),
        tuple(impropers),
        source,
        assembly=residues is not None,
        scales=(0.5, 0.8333333333),
    )


def _scales(name: str, force: Any, sites: list[Site], u: Any) -> tuple[Any, Any]:
    """Recover the two 1-4 factors and require that every pair uses the same ones."""
    lj, coulomb = None, None
    for t in range(force.getNumExceptions()):
        i, j, qq, s, e = force.getExceptionParameters(t)
        qq = qq.value_in_unit(u.elementary_charge**2)
        e = e.value_in_unit(u.kilojoule_per_mole)
        full_q = sites[i].charge * sites[j].charge
        full_e = math.sqrt(sites[i].epsilon * sites[j].epsilon)
        if qq == 0 and e == 0:
            continue
        for new, full, old in ((e, full_e, lj), (qq, full_q, coulomb)):
            if full and old is not None and abs(new / full - old) > 1e-6:
                raise StudyError(f"{name}: 1-4 pairs use different factors.")
        lj = e / full_e if full_e and lj is None else lj
        # A tiny product of charges carries no usable digits.
        coulomb = qq / full_q if abs(full_q) > 1e-6 and coulomb is None else coulomb
    return lj, coulomb


def _snap(
    shape: list[Any], lengths: dict[frozenset[int], float], graph: list[tuple[int, int]]
) -> tuple[Any, ...]:
    """Move light end atoms onto their fixed bond length. Other atoms stay in place."""
    degree: dict[int, int] = {}
    for i, j in graph:
        degree[i] = degree.get(i, 0) + 1
        degree[j] = degree.get(j, 0) + 1
    points = [list(p) for p in shape]
    for pair, length in lengths.items():
        i, j = sorted(pair, key=lambda a: degree[a])
        if degree[i] != 1:
            raise StudyError("A fixed bond must end at an atom with a single bond.")
        now = math.dist(points[i], points[j])
        points[i] = [
            b + (a - b) * length / now for a, b in zip(points[i], points[j], strict=True)
        ]
    return tuple(tuple(p) for p in points)


def species(
    block: Block, folder: Path | None, seed: int, water: tuple[str, ...]
) -> tuple[Species, int]:
    """Read one molecule block and its count. Water that fills the box counts zero here."""
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,19}", block.label):
        raise StudyError(f"Line {block.line}: write 'molecule name: count'.")
    count = 0 if fills(block) else whole(block.value, block.title)
    if not fills(block) and not 1 <= count <= 1_000_000:
        raise StudyError(f"{block.title}: the count must be positive.")
    allowed = (
        "model",
        "smiles",
        "file",
        "forcefield",
        "charges",
        "atoms",
        "bonds",
        "angles",
        "dihedrals",
        "impropers",
    )
    parts: dict[str, Block] = {}
    for part in block.children():
        word = pick(part.word, allowed, f"Line {part.line}")
        if word in parts or part.label:
            raise StudyError(f"Line {part.line}: write {word} once, without another name.")
        parts[word] = part
    source = [w for w in ("model", "smiles", "file", "atoms") if w in parts]
    if len(source) > 1:
        raise StudyError(f"{block.title}: choose only one of {', '.join(source)}.")
    model = ""
    if source == ["model"]:
        if len(parts) > 1:
            raise StudyError(f"{block.title}: a named model takes no other lines.")
        named = (*WATER_MODELS, *ION_MODELS)
        model = pick(parts["model"].value, named, f"{block.title} model")
    if fills(block) and model not in WATER_MODELS:
        raise StudyError(
            f"{block.title}: only a named water model can fill the box. Write a number."
        )
    if model in ION_MODELS:
        kind = _ion(block.label, model, water)
    elif model:
        kind = _water(block.label, model)
    elif source and source[0] in ("smiles", "file"):
        if extra := parts.keys() - {source[0], "forcefield", "charges"}:
            raise StudyError(
                f"{block.title}: {sorted(extra)[0]} comes from the force field."
            )
        if parts[source[0]].value.casefold().endswith(".pdb"):
            kind = _amber(block, parts, folder)
        else:
            kind = _openff(block, parts, folder, seed)
    else:
        if extra := parts.keys() & {"forcefield", "charges"}:
            raise StudyError(f"{block.title}: {sorted(extra)[0]} needs smiles or file.")
        kind = _written(block, parts)
    try:
        check_species(kind)
    except ValueError as exc:
        raise StudyError(str(exc)) from exc
    return kind, count


def _yes(words: Mapping[str, str], key: str) -> bool:
    return pick(words[key], ("yes", "no"), key) == "yes"


def _box(
    words: Mapping[str, str], contents: Sequence[tuple[Species, int]]
) -> tuple[float, float, float]:
    if sum(word in words for word in ("box", "density", "padding")) != 1:
        raise StudyError(
            "box: give one of box, density and padding, for example box: 3 nm."
        )
    if "padding" in words:
        large = [(kind, n) for kind, n in contents if len(kind.sites) > 3]
        total = sum(n for _, n in large)
        if total != 1:
            names = ", ".join(kind.name for kind, _ in large)
            found = f"{total} larger molecules, {names}" if large else "no larger molecule"
            raise StudyError(
                "padding: it is the water around one molecule of more than three atoms. This "
                f"study has {found}. Write box instead, for example box: 4 nm."
            )
        width = quantity(words["padding"], nm, "padding").to(nm).value
        return (side_for(extent(large[0][0].shape), width),) * 3
    if "density" in words:
        if any(not n for _, n in contents):
            raise StudyError(
                "density: fill counts the water from the size of the box. Give box or padding."
            )
        density = quantity(words["density"], g_per_cm3, "density").to(g_per_cm3).value
        mass = math.fsum(kind.mass * n for kind, n in contents)
        return ((mass / AVOGADRO / density * 1e21) ** (1 / 3),) * 3
    *numbers, unit = words["box"].split()
    if len(numbers) not in (1, 3) or unit not in WORD_UNITS:
        raise StudyError("box: write 3 nm, or 3 3 6 nm. Only rectangular boxes work.")
    sides = [quantity(f"{x} {unit}", nm, "box").to(nm).value for x in numbers]
    return tuple(sides * 3 if len(sides) == 1 else sides)  # type: ignore[return-value]


def _fill(
    contents: Sequence[tuple[Species, int]], box: tuple[float, float, float]
) -> list[tuple[Species, int]]:
    """Give the water its number from the volume that the other molecules leave free."""
    others = [(kind, n) for kind, n in contents if n]
    free = math.prod(box) - taken_volume(others)
    found = []
    for kind, n in contents:
        count = n or round(free * WATER_DENSITY * AVOGADRO / 1e21 / kind.mass)
        if not 1 <= count <= 1_000_000:
            raise StudyError(
                f"molecule {kind.name}: the other molecules leave no room for water. Use a "
                "larger box."
                if count < 1
                else f"molecule {kind.name}: this box takes {count} molecules, more than a "
                "million. Use a smaller box."
            )
        found.append((kind, count))
    return found


def _neutral(contents: Sequence[tuple[Species, int]], water: tuple[str, ...]) -> None:
    """Refuse a charged box and write the lines that balance it."""
    net = math.fsum(kind.charge * n for kind, n in contents)
    if abs(net) <= 1e-4:
        return
    head = f"charge: the box carries {net:.4g} e."
    for kind, _ in contents:
        if abs(kind.charge - round(kind.charge)) > 1e-4:
            raise StudyError(
                f"{head} One {kind.name} has {kind.charge:.4g} e, which is not a whole number. "
                "Check its atoms table."
            )
    if len(water) != 1 or water[0] not in _IONS:
        raise StudyError(
            f"{head} Add ions until it is neutral. The named ions, such as Na+, need SPC/E or "
            "TIP3P water in the study."
        )
    more = abs(round(net))
    label, model = ("chloride", "Cl-") if net > 0 else ("sodium", "Na+")
    for kind, n in contents:
        if kind.sites == _ion(kind.name, model, water).sites:
            raise StudyError(
                f"{head} Write 'molecule {kind.name}: {n + more}' instead of {n}."
            )
    names = {kind.name for kind, _ in contents}
    choices = (label, f"added-{label}", *(f"{label}-{i}" for i in range(2, len(names) + 3)))
    label = next(x for x in choices if x not in names)
    raise StudyError(f"{head} Add these lines: molecule {label}: {more} / model: {model}")


def _stage(
    name: str, time: str, own: Mapping[str, str], words: Mapping[str, str], dt: float
) -> Stage:
    """Combine the words of one stage with those written for the whole study."""
    merged = {k: words[k] for k in _STAGE if k in words} | dict(own)
    where = f"stage {name}" if name else "study"
    if "ensemble" not in merged:
        raise StudyError(f"ensemble: missing for this {where}. Choose NVE, NVT, NPT.")
    ensemble = pick(merged["ensemble"], ("NVE", "NVT", "NPT"), "ensemble")
    if "temperature" not in merged:
        raise StudyError(f"temperature: missing for this {where}.")
    for key, needs in (("thermostat", "NVE"), ("barostat", "NVE"), ("pressure", "NVE")):
        if key in own and ensemble == needs:
            raise StudyError(f"{key}: {where} is NVE and takes none.")
    for key in ("pressure", "barostat"):
        if key in own and ensemble == "NVT":
            raise StudyError(f"{key}: {where} is NVT. Only NPT controls pressure.")
    pressure = None
    if ensemble == "NPT":
        if "pressure" not in merged:
            raise StudyError(f"pressure: missing for this {where}.")
        pressure = quantity(merged["pressure"], MPa, "pressure").to(MPa).value
    thermostat = barostat = None
    if ensemble != "NVE" and "thermostat" in merged:
        thermostat = pick(merged["thermostat"], THERMOSTATS, "thermostat")
    if ensemble == "NPT" and "barostat" in merged:
        barostat = pick(merged["barostat"], BAROSTATS, "barostat")
    return Stage(
        name=name or "run",
        ensemble=ensemble,  # type: ignore[arg-type]
        steps=whole_steps(time, dt, f"stage {name}" if name else "time"),
        temperature=quantity(merged["temperature"], K, "temperature").to(K).value,
        pressure=pressure,
        thermostat=thermostat,
        barostat=barostat,
        tau_t=quantity(merged["coupling"], fs, "coupling").to(ps).value,
        tau_p=quantity(merged["pcoupling"], ps, "pcoupling").to(ps).value,
    )


def build(
    words: Mapping[str, str], study: Sequence[Block], folder: Path | None = None
) -> Setup:
    """Check every word and return the setup that all translators share."""
    np = import_module("numpy")
    seed = whole(words["seed"], "seed")
    if not 1 <= seed <= 900_000_000:
        raise StudyError("seed: use a number from 1 to 900000000.")
    contents, stage_blocks = [], []
    natives: list[Native] = []
    water = waters(study)
    for block in study:
        if block.word == "molecule":
            contents.append(species(block, folder, seed, water))
        elif block.word == "stage":
            stage_blocks.append(block)
        elif block.word == "native":
            natives.append(read_native(block))
        elif block.word != "tool":
            raise StudyError(f"Line {block.line}: {block.word} takes no indented lines.")
    if not contents:
        raise StudyError(
            "molecule: add at least one block, for example 'molecule water: 500'."
        )
    names = [kind.name for kind, _ in contents]
    if len(set(names)) != len(names):
        raise StudyError("molecule: two blocks have the same name.")

    dt = quantity(words["timestep"], fs, "timestep").to(ps).value
    if stage_blocks:
        for key in ("time", "ensemble"):
            if key == "time" and key in words:
                raise StudyError("time: each stage has its own time. Remove this line.")
        stages = []
        for block in stage_blocks:
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,19}", block.label):
                raise StudyError(f"Line {block.line}: write 'stage name: 100 ps'.")
            own = {}
            for part in block.children():
                if part.word == "native":
                    natives.append(read_native(part, block.label))
                    continue
                word = pick(part.word, _STAGE, f"Line {part.line}")
                own[word] = part.value
            stages.append(_stage(block.label, block.value, own, words, dt))
        if len({s.name for s in stages}) != len(stages):
            raise StudyError("stage: two stages have the same name.")
    else:
        if "time" not in words:
            raise StudyError("time: write time, or at least one stage.")
        stages = [_stage("", words["time"], {}, words, dt)]
    for key, needs in (
        ("thermostat", "NVT or NPT"),
        ("barostat", "NPT"),
        ("pressure", "NPT"),
    ):
        if key in words and not any(s.ensemble in needs for s in stages):
            raise StudyError(f"{key}: no stage is {needs}, so this line has no effect.")

    stride = whole_steps(words["sample"], dt, "sample")
    frames = whole(words["frames"], "frames")
    if frames < 1:
        raise StudyError("frames: use at least 1.")
    for s in stages:
        if s.steps % stride:
            raise StudyError(f"time: stage {s.name} is not a whole number of samples.")

    filled = [block for block in study if fills(block)]
    if len(filled) > 1:
        raise StudyError("molecule: only one block can fill the box. Write a number.")
    if filled and "coordinates" in words:
        raise StudyError(
            f"{filled[0].title}: the coordinates already hold the water. Write the number of "
            "molecules instead of fill."
        )
    interactions = _interactions(words, contents)
    box = _box(words, contents)
    if 2 * interactions.cutoff >= min(box):
        raise StudyError(
            f"cutoff: {interactions.cutoff:g} nm needs a box above {2 * interactions.cutoff:g} "
            f"nm on every side. The shortest side is {min(box):.4g} nm."
        )
    if filled:
        contents = _fill(contents, box)
    _neutral(contents, water)
    if "coordinates" in words:
        positions = _read_coordinates(np, words["coordinates"], contents, folder)
    else:
        positions = place(np, contents, box, seed)
    longest = max(s.steps for s in stages)
    setup = Setup(
        contents=tuple(contents),
        box=box,
        positions=positions,
        velocities=None,
        interactions=interactions,
        minimize=whole(words["minimize"], "minimize"),
        stages=tuple(stages),
        timestep=dt,
        seed=seed,
        stride=stride,
        frame_stride=max(1, longest // stride // frames) * stride,
        cores=whole(words["cores"], "cores"),
        native=tuple(natives),
    )
    if setup.atoms < 2 or setup.degrees < 1:
        raise StudyError("molecule: use at least two atoms that can move.")
    if setup.minimize < 0 or not 1 <= setup.cores <= 1024:
        raise StudyError("minimize and cores: use a whole number that is not negative.")
    return replace(setup, velocities=_velocities(np, setup))


def _interactions(
    words: Mapping[str, str], contents: Sequence[tuple[Species, int]]
) -> Interactions:
    vdw = pick(words["vdw"], ("cut", "shift"), "vdw")
    coulomb = pick(words["coulomb"], ("pme", "none"), "coulomb")
    charged = any(s.charge for kind, _ in contents for s in kind.sites)
    if coulomb == "none" and charged:
        raise StudyError("coulomb: some atoms carry charges. Use pme.")
    mixing = pick(words["mixing"], ("Lorentz-Berthelot", "geometric"), "mixing")
    try:
        accuracy = float(words["accuracy"])
    except ValueError:
        raise StudyError("accuracy: write a number such as 1e-5.") from None
    if not 1e-8 <= accuracy <= 1e-3:
        raise StudyError("accuracy: use a value from 1e-8 to 1e-3.")
    tail = _yes({"tail": "no" if vdw == "shift" else "yes", **words}, "tail")
    if tail and vdw == "shift":
        raise StudyError("tail: a shifted potential takes no correction. Use vdw: cut.")
    has14 = any(d == 3 for kind, _ in contents for d in kind.separations().values())
    wanted = {kind.scales for kind, _ in contents if kind.scales}
    if wanted and mixing != "Lorentz-Berthelot":
        raise StudyError("mixing: OpenFF and Amber force fields need Lorentz-Berthelot.")
    lj14, q14 = 0.0, 0.0
    if "pairs14" in words:
        try:
            lj14, q14 = (float(x) for x in words["pairs14"].split())
        except ValueError:
            raise StudyError(
                "pairs14: write two factors, such as 0.5 0.8333333333."
            ) from None
        if not (0 <= lj14 <= 1 and 0 <= q14 <= 1):
            raise StudyError("pairs14: the factors lie between 0 and 1.")
        if any(abs(lj14 - a) > 1e-6 or abs(q14 - b) > 1e-6 for a, b in wanted):
            raise StudyError(
                "pairs14: OpenFF and Amber force fields need 0.5 0.8333333333."
            )
    elif wanted:
        lj14, q14 = 0.5, 0.8333333333
    elif has14:
        raise StudyError(
            "pairs14: a molecule has atoms three bonds apart. Write the Lennard-Jones and "
            "Coulomb factors of your force field, for example 'pairs14: 0.5 0.8333333333'."
        )
    return Interactions(
        cutoff=quantity(words["cutoff"], nm, "cutoff").to(nm).value,
        shift=vdw == "shift",
        tail=tail,
        pme=coulomb == "pme" and charged,
        accuracy=accuracy,
        mixing=mixing,  # type: ignore[arg-type]
        lj14=lj14,
        q14=q14,
    )


def _read_coordinates(
    np: Any, name: str, contents: Sequence[tuple[Species, int]], folder: Path | None
) -> Any:
    """Read an XYZ file in angstrom that lists the molecules in the order of the study."""
    path = local_file(name, folder, "coordinates")
    if path.suffix.lower() != ".xyz":
        raise StudyError("coordinates: use an .xyz file in angstrom.")
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
        count = int(lines[0])
        rows = [line.split() for line in lines[2 : 2 + count]]
        points = np.array([[float(v) for v in r[1:4]] for r in rows]) / 10
    except (OSError, ValueError, IndexError) as exc:
        raise StudyError(f"coordinates: cannot read {name}. {exc}") from exc
    elements = [s.element for kind, n in contents for _ in range(n) for s in kind.sites]
    if points.shape != (len(elements), 3) or not np.isfinite(points).all():
        raise StudyError(
            f"coordinates: {name} has {len(rows)} atoms, the study has {len(elements)}."
        )
    for i, (row, element) in enumerate(zip(rows, elements, strict=True), 1):
        if row[0] != element:
            raise StudyError(
                f"coordinates: atom {i} is {row[0]}, but the study expects {element}. List "
                "the molecules in the same order."
            )
    first = 0
    for kind, n in contents:
        size = len(kind.sites)
        block = points[first : first + n * size].reshape(n, size, 3)
        for i, j, d in kind.constraints():
            off = abs(np.linalg.norm(block[:, i] - block[:, j], axis=1) - d).max()
            if off > 1e-3:
                raise StudyError(
                    f"coordinates: a fixed distance in {kind.name} is off by {off:.3g} nm. "
                    "Molecules must be whole, not cut by the box."
                )
        first += n * size
    return points


# Up to this number one matrix holds all fixed distances of a molecule, as it always did, so
# older studies keep every digit. The matrix of a protein would take minutes.
_ONE_MATRIX = 200


def _velocities(np: Any, setup: Setup) -> Any:
    """Draw seeded velocities that respect fixed distances and have the exact temperature."""
    draw = np.random.default_rng(setup.seed + 1)
    mass = np.array([s.mass for s in setup.sites])
    target = setup.stages[0].temperature
    v = draw.normal(size=(setup.atoms, 3)) * np.sqrt(R * target / mass)[:, None]
    first = 0
    for kind, n in setup.contents:
        size, fixed = len(kind.sites), kind.constraints()
        if fixed:
            x = setup.positions[first : first + n * size].reshape(n, size, 3)
            u = v[first : first + n * size].reshape(n, size, 3)
            w = 1 / mass[first : first + size]
            pairs = [c[:2] for c in fixed]
            if len(fixed) <= _ONE_MATRIX:
                u -= _along(np, x, u, w, pairs)
            else:
                for (inner, _), members in _clusters(kind, pairs).items():
                    atoms = np.array(members)
                    shape = (-1, atoms.shape[1], 3)
                    part = u[:, atoms]
                    part -= _along(
                        np,
                        x[:, atoms].reshape(shape),
                        part.reshape(shape),
                        w[atoms[0]],
                        inner,
                    ).reshape(part.shape)
                    u[:, atoms] = part
        first += n * size
    v -= (mass[:, None] * v).sum(0) / mass.sum()
    kinetic = 0.5 * float((mass[:, None] * v * v).sum())
    return v * math.sqrt(0.5 * setup.degrees * R * target / kinetic)


def _along(np: Any, x: Any, u: Any, w: Any, pairs: Sequence[tuple[int, int]]) -> Any:
    """Return the part of the velocities u that would change a fixed distance."""
    n, size, _ = x.shape
    i = np.array([p[0] for p in pairs])
    j = np.array([p[1] for p in pairs])
    jacobian = np.zeros((n, len(pairs), size, 3))
    rows = np.arange(len(pairs))
    jacobian[:, rows, i] = x[:, i] - x[:, j]
    jacobian[:, rows, j] = x[:, j] - x[:, i]
    matrix = np.einsum("mcax,a,mdax->mcd", jacobian, w, jacobian)
    speed = np.einsum("mcax,max->mc", jacobian, u)
    force = np.linalg.solve(matrix, speed[..., None])[..., 0]
    return np.einsum("mcax,a,mc->max", jacobian, w, force)


_Pattern = tuple[tuple[tuple[int, int], ...], tuple[float, ...]]


def _clusters(
    kind: Species, pairs: Sequence[tuple[int, int]]
) -> dict[_Pattern, list[list[int]]]:
    """Group fixed distances that share atoms. Equal groups, such as all CH3, come together."""
    owner: dict[int, list[tuple[int, int]]] = {}
    for pair in pairs:
        # A list object stands for a group. Joining two groups moves the members of one.
        ours, other = (owner.setdefault(a, []) for a in pair)
        if ours is not other:
            ours += other
            for a in {a for p in other for a in p} | {pair[1]}:
                owner[a] = ours
        ours.append(pair)
    found: dict[_Pattern, list[list[int]]] = {}
    for group in {id(g): g for g in owner.values()}.values():
        atoms = list(dict.fromkeys(a for p in group for a in p))
        place = {a: i for i, a in enumerate(atoms)}
        inner = tuple((place[i], place[j]) for i, j in group)
        masses = tuple(kind.sites[a].mass for a in atoms)
        found.setdefault((inner, masses), []).append(atoms)
    return found
