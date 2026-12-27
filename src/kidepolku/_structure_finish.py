"""Add the missing atoms and all hydrogens, and write a file that fits ff14SB."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from importlib import import_module
from typing import Any

from ._amber import CAPS, FORCE_FIELD, STANDARD, parameters
from ._pack import extent
from ._prepare import PreparationError
from ._prepare_protein import seeded_preparation
from ._side_chains import build, missing, second_oxygen, shape
from ._structure_notes import Notes
from ._structure_parts import BACKBONE, Part, atom_row, count_of, name_all, near_pairs

MAX_ATOMS = 99_999  # Five columns hold the atom number.
_USUAL = {"ASP": "ASP", "GLU": "GLU", "LYS": "LYS", "CYS": "CYS"}
_LONG = {
    "ASH": "neutral aspartic acid", "GLH": "neutral glutamic acid", "LYN": "neutral lysine",
    "CYM": "negative cysteine", "HID": "proton on ND1", "HIE": "proton on NE2",
    "HIP": "protons on both nitrogens, charge +1",
}  # fmt: skip


def build_missing(parts: Mapping[str, list[Part]], rebuild: bool, notes: Notes) -> None:
    """Build missing side chain atoms and the second oxygen at the end of each chain."""
    np = import_module("numpy")
    lacking: list[tuple[Part, list[str]]] = []
    for part in parts.values():
        for p in part:
            if p.name not in STANDARD | CAPS or (
                p.name not in CAPS and not set(BACKBONE) <= set(p.atoms)
            ):
                continue  # Already named as a problem.
            odd = set(p.atoms) - set(shape(p.name).places)
            odd -= {"OXT"} if p is part[-1] else set()
            if odd:
                notes.error(
                    f"{p.title} has atoms that this amino acid does not have: "
                    f"{', '.join(sorted(odd))}.",
                    "Correct the names in the file, or remove these atoms.",
                )
            gone = missing(p.name, list(p.atoms))
            if gone and p.name in CAPS:
                notes.error(
                    f"{p.title} lacks {', '.join(gone)}.", "Complete this cap in the file."
                )
            elif gone:
                lacking.append((p, gone))
    count = sum(len(gone) for _, gone in lacking)
    listed = "; ".join(f"{p.title}: {', '.join(gone)}" for p, gone in lacking)
    if lacking and not rebuild:
        notes.error(
            f"{count_of(count, 'side chain atom')} missing: {listed}.",
            "Turn on 'Build missing side chain atoms'. ff14SB needs every atom.",
        )
    elif lacking:
        notes.change(
            "added",
            f"{count_of(count, 'side chain atom')} in {count_of(len(lacking), 'residue')}",
            f"Not in the file: {listed}. They are placed without overlaps and relaxed. "
            "Their real place is unknown.",
            "rebuild_missing",
        )
        every_one = sum(len(part) for part in parts.values())
        if len(lacking) > max(3, 0.1 * every_one):
            notes.warn(
                f"{len(lacking)} of {every_one} residues have no complete side chain in the "
                f"file. {count_of(count, 'atom')} are guesses.",
                "The packing inside the protein is then a model of this program, not the "
                "experiment. Take an entry with side chains, or the AlphaFold model.",
            )
    heavy = sum(len(p.places) for part in parts.values() for p in part)
    if 1.8 * heavy > MAX_ATOMS:  # Hydrogens double the number of atoms.
        notes.error(
            f"The protein has {heavy} atoms without hydrogens. With them it does not fit "
            f"into a PDB file, which holds {MAX_ATOMS}.",
            "Keep fewer chains.",
        )
    if notes.failed:
        return
    every = {
        id(p): np.array(list(p.places.values())) / 10
        for part in parts.values()
        for p in part
    }
    for p, _ in lacking:
        own = {n: np.array(x) / 10 for n, x in p.places.items()}
        others = np.concatenate([x for k, x in every.items() if k != id(p)])
        for n, x in build(np, p.name, own, others).items():
            p.added[n] = _place(10 * x)
        every[id(p)] = np.array(list(p.places.values())) / 10
    for part in parts.values():
        last = part[-1]
        if last.name not in CAPS and "OXT" not in last.atoms:
            own = {n: np.array(x) for n, x in last.places.items()}
            last.added["OXT"] = _place(second_oxygen(np, own))
            notes.change(
                "added",
                f"the second oxygen OXT of {last.title}",
                f"Chain {last.chain} ends here as a carboxylate.",
            )


def _place(point: Any) -> tuple[float, float, float]:
    x, y, z = (float(v) for v in point)
    return x, y, z


def _form(p: Part, ph: float, bridged: bool) -> str | None:
    """Choose the form by the usual pKa, with the limits that OpenMM uses."""
    if bridged:
        return "CYX"
    if p.given is not None:
        return p.given
    acid = ph <= 4.4
    rules = {
        "ASP": "ASH" if acid else "ASP",
        "GLU": "GLH" if acid else "GLU",
        "LYS": "LYN" if ph > 10.0 else "LYS",
        "CYS": "CYX" if ph > 8.5 else "CYS",
        "HIS": "HIP" if ph <= 6.5 else None,
    }
    return rules.get(p.name)


def finish(
    parts: Mapping[str, list[Part]],
    bridges: Sequence[tuple[str, str]],
    ph: float,
    predicted: bool,
    name: str,
    notes: Notes,
) -> tuple[bytes, dict[str, Any], dict[str, int], float] | None:
    """Add hydrogens, relax what was built, write the file and read it back with ff14SB."""
    app = import_module("openmm.app")
    mm = import_module("openmm")
    every = [p for part in parts.values() for p in part]
    joined = {t for b in bridges for t in b}
    ends = {id(part[i]) for part in parts.values() for i in (0, -1)}
    forms: list[str | None] = []
    stuck = []
    for p in every:
        form = _form(p, ph, p.tag in joined)
        # ff14SB has these forms inside a chain only.
        if id(p) in ends and p.name in _USUAL and p.tag not in joined and form != p.name:
            form = _USUAL[p.name]
            stuck.append(p)
        forms.append(form)
    topology, positions = _topology(parts, joined, bridges)
    model = app.Modeller(topology, positions)
    field = app.ForceField(FORCE_FIELD)
    platform = mm.Platform.getPlatformByName("Reference")
    with seeded_preparation(1):
        try:
            model.addHydrogens(field, pH=ph, variants=forms, platform=platform)
        except ValueError as exc:
            notes.error(
                f"No hydrogens could be added: {exc}",
                "Look at the named residue in the original file.",
            )
            return None
    places = _relaxed(model, field, platform, every)
    pdb = _text(model.topology, places, parts, bridges, predicted, name)
    if pdb is None:
        notes.error(
            f"The prepared protein has {model.topology.getNumAtoms()} atoms. A PDB file "
            f"holds at most {MAX_ATOMS}.",
            "Keep fewer chains.",
        )
        return None
    try:
        found = parameters(pdb)
    except ValueError as exc:
        notes.error(str(exc), "Look at the named residue in the original file.")
        return None
    sulfur = {
        frozenset(found.residues[i].rpartition(":")[0] for i in b)
        for b in found.bonds
        if all(found.names[i] == "SG" for i in b)
    }
    if sulfur != {frozenset(b) for b in bridges}:
        notes.error(
            "The sulfur atoms of cysteines are so close that other bonds than the chosen "
            "ones would be made.",
            "Choose the disulfides again, or another conformer.",
        )
        return None
    total = [a for r in model.topology.residues() for a in r.atoms()]
    hydrogens = sum(a.element.symbol == "H" for a in total)
    notes.change(
        "added",
        count_of(hydrogens, "hydrogen"),
        "Placed by OpenMM for the chosen pH and relaxed with ff14SB, while the other atoms "
        "stayed in place.",
        "ph",
    )
    _list_forms(model.topology, every, ph, stuck, joined, notes)
    unit = mm.unit
    (charges,) = (f for f in found.system.getForces() if isinstance(f, mm.NonbondedForce))
    size = found.system.getNumParticles()
    charge = math.fsum(
        charges.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(size)
    )
    if abs(charge - round(charge)) > 1e-4:
        raise PreparationError(f"ff14SB gave a total charge of {charge:.4f} e.")
    mass = math.fsum(
        found.system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(size)
    )
    molecule = dict(
        name="protein",
        count=1,
        lines=[f"file: {name}.prepared.pdb", "forcefield: ff14SB"],
        charge=round(charge),
        atoms=size,
        mass=round(mass, 3),
    )
    counts = dict(added=sum(len(p.added) for p in every), hydrogens=hydrogens, total=size)
    return pdb, molecule, counts, extent(found.shape)


def _topology(
    parts: Mapping[str, list[Part]],
    joined: set[str],
    bridges: Sequence[tuple[str, str]],
) -> tuple[Any, Any]:
    """Build the heavy atoms with peptide bonds and the chosen disulfides, and no other."""
    app = import_module("openmm.app")
    unit = import_module("openmm").unit
    topology = app.Topology()
    points = []
    sulfur = {}
    for c, part in parts.items():
        chain = topology.addChain(c)
        for p in part:
            residue = topology.addResidue(p.name, chain, str(p.number), p.code)
            for n, (x, y, z) in p.places.items():
                atom = topology.addAtom(n, app.Element.getBySymbol(n[0]), residue)
                points.append((x / 10, y / 10, z / 10))
                if n == "SG" and p.tag in joined:
                    sulfur[p.tag] = atom
    topology.createStandardBonds()
    for first, second in bridges:
        topology.addBond(sulfur[first], sulfur[second])
    vector = import_module("openmm").Vec3
    return topology, [vector(*x) for x in points] * unit.nanometer


def _relaxed(model: Any, field: Any, platform: Any, every: Sequence[Part]) -> list[Any]:
    """Relax the built atoms and all hydrogens. Atoms of the file have no mass and stay."""
    app = import_module("openmm.app")
    mm = import_module("openmm")
    nm = mm.unit.nanometer
    if not any(set(p.added) - {"OXT"} for p in every):
        return list(model.positions.value_in_unit(nm))
    system = field.createSystem(model.topology, nonbondedMethod=app.CutoffNonPeriodic)
    for residue, p in zip(model.topology.residues(), every, strict=True):
        for atom in residue.atoms():
            if atom.name in p.atoms:
                system.setParticleMass(atom.index, 0)
    context = mm.Context(system, mm.VerletIntegrator(0.001), platform)
    context.setPositions(model.positions)
    mm.LocalEnergyMinimizer.minimize(context, 10, 500)
    state = context.getState(positions=True)
    return list(state.getPositions().value_in_unit(nm))


def _text(
    topology: Any,
    places: Sequence[Any],
    parts: Mapping[str, list[Part]],
    bridges: Sequence[tuple[str, str]],
    predicted: bool,
    name: str,
) -> bytes | None:
    """Write the prepared file. Atoms of the original keep the digits of the original."""
    if topology.getNumAtoms() + len(parts) > MAX_ATOMS:
        return None
    out = [f"REMARK   1 Prepared by Kidepolku. See {name}.preparation.json\n"]
    if predicted:
        out.append("EXPDTA    THEORETICAL MODEL\n")
    serial = 0
    sulfur = {}
    residues = topology.residues()
    for part in parts.values():
        for p in part:
            for atom in next(residues).atoms():
                serial += 1
                old = p.atoms.get(atom.name)
                x, y, z = (10 * v for v in places[atom.index])
                xyz = (x, y, z) if old is None else old.xyz
                out.append(
                    atom_row(serial, p, atom.name, xyz, 0.0 if old is None else old.b)
                )
                if atom.name == "SG":
                    sulfur[p.tag] = serial
        serial += 1
        last = part[-1]
        out.append(
            f"TER   {serial:5}      {last.name:>3} {last.chain}{last.number:4}{last.code}\n"
        )
    for first, second in bridges:
        a, b = sulfur[first], sulfur[second]
        out += [f"CONECT{a:5}{b:5}\n", f"CONECT{b:5}{a:5}\n"]
    return ("".join(out) + "END\n").encode("ascii")


def _list_forms(
    topology: Any,
    every: Sequence[Part],
    ph: float,
    stuck: Sequence[Part],
    joined: set[str],
    notes: Notes,
) -> None:
    """List each histidine and every residue in an unusual form, as they were written."""
    groups: dict[tuple[str, bool], list[Part]] = {}
    changed = []
    acids: list[tuple[Part, tuple[float, float, float]]] = []
    tails = {id(p) for p in every if "OXT" in p.places}
    for residue, p in zip(topology.residues(), every, strict=True):
        names = {a.name for a in residue.atoms()}
        charged = {"ASP": ["OD1", "OD2"], "GLU": ["OE1", "OE2"]}.get(p.name, [])
        charged = [] if {"HD2", "HE2"} & names else charged
        charged += ["O", "OXT"] if id(p) in tails else []
        acids += [(p, p.places[n]) for n in charged]
        if p.name == "HIS":
            form = (
                "HI"
                + {(1, 0): "D", (0, 1): "E", (1, 1): "P"}["HD1" in names, "HE2" in names]
            )
            seen = {"HD1", "HE2"} & p.hydrogens
            if seen and seen != {"HD1", "HE2"} & names:
                was = "HIP" if len(seen) == 2 else "HID" if "HD1" in seen else "HIE"
                changed.append(f"{p.title} ({was})")
        else:
            unusual = {
                "ASP": ("ASH", "HD2" in names),
                "GLU": ("GLH", "HE2" in names),
                "LYS": ("LYN", "HZ3" not in names),
                "CYS": ("CYM", "HG" not in names and p.tag not in joined),
            }
            form, true = unusual.get(p.name, ("", False))
            acid = {"ASP": {"HD1", "HD2"}, "GLU": {"HE1", "HE2"}}.get(p.name, set())
            if acid & p.hydrogens and not true:
                changed.append(f"{p.title} ({form})")
            if not true:
                continue
        groups.setdefault((form, p.given is not None), []).append(p)
    for (form, given), found in sorted(groups.items()):
        if given:
            why = "The residue name in the file asks for this form."
        elif form in ("HID", "HIE"):
            why = (
                f"Neutral at pH {ph:g}. The proton goes to the nitrogen that finds a hydrogen "
                "bond, and to ND1 if neither does."
            )
        else:
            why = f"This is the usual form at pH {ph:g}."
        notes.change(
            "assigned",
            f"{name_all(found)}: {_LONG[form]}",
            f"{form}. {why}",
            None if given else "ph",
            "source" if given else "",
        )
    if changed:
        notes.warn(
            f"The hydrogens of the file gave another form to {', '.join(changed)}.",
            "Compare with the paper of this structure. To use the form of the file, write "
            "it as the residue name in a copy of the file.",
        )
    near = near_pairs([x for _, x in acids], [x for _, x in acids], 3.2)
    pairs = dict.fromkeys(
        f"{acids[i][0].title} and {acids[j][0].title}"
        for i, j, _ in near
        if i < j and acids[i][0] is not acids[j][0]
    )
    if pairs:
        notes.warn(
            f"Two negative acids touch each other, with oxygen atoms within 0.32 nm: "
            f"{'; '.join(pairs)}. Such a pair often shares a proton, which no rule can see.",
            "Look for measured pKa values. To add a proton, name one residue ASH (for ASP) "
            "or GLH (for GLU) in a copy of the file.",
        )
    if stuck:
        notes.warn(
            f"{name_all(stuck)} should have another form at pH {ph:g}, but ff14SB has only the "
            "usual one at the end of a chain.",
            "Choose a pH nearer to 7, or accept the usual form.",
        )
    if not 6 <= ph <= 8:
        limits = [
            "The forms at this pH come from the usual pKa of each amino acid. Inside a "
            "protein the real pKa can differ by several units."
        ]
        if ph > 9:
            limits.append(
                "ff14SB has no negative tyrosine, no neutral arginine and no neutral start of "
                "a chain, so they keep their usual form."
            )
        if ph < 3.5:
            limits.append("ff14SB has no neutral end of a chain, so it stays negative.")
        notes.warn(
            f"pH {ph:g} is outside 6 to 8. {' '.join(limits)}",
            "Compare with measured or calculated pKa values of this protein.",
        )
