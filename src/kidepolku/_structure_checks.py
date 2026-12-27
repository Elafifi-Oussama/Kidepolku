"""Name what a protein loses, what ff14SB cannot describe and where a chain has a gap."""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from importlib import import_module

from ._amber import CAPS, STANDARD
from ._side_chains import handed, shape
from ._structure_file import WATER, Header, Missing, Residue, Structure
from ._structure_notes import Notes
from ._structure_parts import (
    BACKBONE,
    NUCLEIC,
    Part,
    bonded,
    chains_text,
    count_of,
    is_amino,
    name_all,
    near_pairs,
    range_of,
    usual_name,
)

# Sulfur atoms of two cysteines closer than this are bonded. Without a bond they stay
# beyond 0.33 nm.
SULFUR = 0.25
# OpenMM bonds two sulfur atoms up to this distance when it reads a file.
_READ_SULFUR = 0.3
# Molecules of the crystal solution. The protein does not depend on them as a rule.
_SOLVENTS = frozenset(
    "GOL EDO PEG PGE PG4 1PE P6G SO4 PO4 ACT ACY FMT DMS MPD IPA EOH MOH TRS EPE MES CIT "
    "FLC TLA BME DTT IMD NO3 NH4 AZI".split()
)
_METALS = frozenset(
    "LI NA K RB CS MG CA SR BA MN FE CO NI CU ZN CD HG AL GA PB PT PD AG AU MO W V CR".split()
)


def list_removed(
    file: Structure,
    protein: Mapping[str, list[Part]],
    parts: Mapping[str, list[Part]],
    notes: Notes,
) -> None:
    kept = {p.tag for part in parts.values() for p in part}
    chained = {p.tag for part in protein.values() for p in part}
    water = 0
    ions: list[Residue] = []
    ligands: list[Residue] = []
    bases: dict[str, list[str]] = {}
    for r in file.residues:
        heavy = [a for a in r.atoms if a.element not in ("H", "D")]
        if r.names[0] in WATER:
            water += 1
        elif is_amino(r) and r.tag in chained:
            continue
        elif r.names[0] in NUCLEIC or any(a.name in ("C1'", "C1*") for a in heavy[:20]):
            bases.setdefault(r.chain, []).append(r.names[0])
        else:
            (ions if len({a.name for a in heavy}) == 1 else ligands).append(r)
    for c, part in protein.items():
        if c not in parts:
            notes.change(
                "removed",
                f"chain {c} with {count_of(len(part), 'residue')}",
                file.header.molecules.get(c, "") or "It is not among the kept chains.",
                "chains",
            )
    if water:
        notes.change(
            "removed",
            count_of(water, "water"),
            "New water is added around the protein. Waters inside it start empty.",
        )
    for word, found in (("ion", ions), ("ligand", ligands)):
        if found:
            notes.change(
                "removed",
                f"{count_of(len(found), word)}: {_tally(found)}",
                f"Only the protein is simulated yet. Removed: {_names(found)}.",
            )
    for c, names in bases.items():
        notes.change(
            "removed",
            f"chain {c} with {count_of(len(names), 'nucleotide')}",
            f"Nucleic acids cannot be simulated yet. Removed: {' '.join(names)}.",
        )
    if partners := [r for r in ligands if r.names[0] not in _SOLVENTS]:
        notes.warn(
            f"{_tally(partners)} left the model. The protein of the file has its shape with it.",
            "The empty place can close or change in the simulation. This is the protein "
            "alone, not the complex.",
        )
    if bases:
        notes.warn(
            f"The nucleic acid of {chains_text(bases)} was removed. The protein of the file "
            "has its shape with it.",
            "This is the protein alone, not the complex. Parts that touched the nucleic acid "
            "can move away.",
        )
    hydrogens = Counter(
        n for part in parts.values() for p in part for n in sorted(p.hydrogens)
    )
    if hydrogens:
        listed = ", ".join(f"{n} {k}" for n, k in hydrogens.most_common())
        notes.change(
            "removed",
            count_of(hydrogens.total(), "deposited hydrogen"),
            f"All hydrogens are placed again for the chosen pH. Removed: {listed}.",
        )
    _list_holds([*ions, *ligands], parts, notes)
    _list_occupancies([p for part in parts.values() for p in part if p.tag in kept], notes)


def _tally(residues: Iterable[Residue]) -> str:
    found = Counter(r.names[0] for r in residues)
    return ", ".join(f"{k} {n}" if k > 1 else n for n, k in found.items())


def _names(residues: Iterable[Residue]) -> str:
    return ", ".join(f"{r.names[0]} {r.tag}" for r in residues)


def _list_holds(
    removed: Sequence[Residue], parts: Mapping[str, list[Part]], notes: Notes
) -> None:
    """Warn about ions held by the protein and groups bonded to it."""
    outer = [(r, a) for r in removed for a in r.atoms if a.element not in ("H", "D")]
    inner = [(p, n, a) for part in parts.values() for p in part for n, a in p.atoms.items()]
    held: dict[int, tuple[Residue, dict[str, None], bool]] = {}
    for i, j, distance in near_pairs(
        [a.xyz for _, a in outer], [a.xyz for *_, a in inner], 3.0
    ):
        r, a = outer[i]
        p, _, b = inner[j]
        metal = a.element in _METALS
        reach = 3.0 if metal else 2.2 if a.element == b.element == "S" else 2.0
        if distance < reach:
            held.setdefault(id(r), (r, {}, metal))[1][p.title] = None
    for r, places, metal in held.values():
        named = f"{r.names[0]} {r.tag}"
        listed = ", ".join(places)
        if metal:
            notes.warn(
                f"{named} was removed. Its metal ion was held by {listed}.",
                "Do not trust results near this site. Its shape and its protons depend on "
                "the ion. Proteins with metal ions cannot be prepared yet.",
            )
        else:
            notes.warn(
                f"{named} was bonded to {listed} and was removed.",
                "The amino acid is simulated in its plain form. Do not trust results near "
                "this place if the group matters there.",
            )


def _list_occupancies(parts: Sequence[Part], notes: Notes) -> None:
    """Report atoms that were seen in a part of the crystal, or not at all."""
    single = [(p, n, a) for p in parts for n, a in p.atoms.items() if not a.label]
    shares = [a.occupancy for *_, a in single]
    if single and not any(shares):
        notes.warn(
            "The file gives no occupancies, so nobody can tell which atoms were not seen.",
            "This is usual for files from modelling programs.",
        )
        return
    some = [x for x in single if x[2].occupancy and x[2].occupancy < 1]
    none = [x for x in single if x[2].occupancy == 0]
    for found, word in ((some, "partial"), (none, "zero")):
        if found:
            listed: dict[str, list[str]] = {}
            for p, n, a in found:
                listed.setdefault(p.title, []).append(f"{n} {a.occupancy:g}")
            notes.change(
                "kept",
                f"{count_of(len(found), 'atom')} with {word} occupancy",
                "Each is simulated as fully present. "
                + "; ".join(f"{k}: {', '.join(v)}" for k, v in listed.items()),
            )
    if none:
        titles = dict.fromkeys(p.title for p, *_ in none)
        notes.warn(
            f"{count_of(len(none), 'atom')} have zero occupancy: the authors placed them "
            f"without seeing them. They belong to {', '.join(titles)}.",
            "Their start is a guess. Side chains find their place in the simulation, a "
            "backbone may not.",
        )


def _standard(p: Part, header: Header) -> str | None:
    """Return the amino acid that can replace a modified residue without mirroring it."""
    known = import_module("pdbfixer.pdbfixer").substitutions
    name = header.modified.get(p.tag) or known.get(p.source)
    if name not in STANDARD or not set(BACKBONE) <= set(p.atoms):
        return None
    np = import_module("numpy")
    if name != "GLY" and handed(np, name, {n: np.array(v) for n, v in p.places.items()}):
        return None
    return str(name)


def replace_modified(
    file: Structure,
    parts: Mapping[str, list[Part]],
    protein: Mapping[str, list[Part]],
    notes: Notes,
) -> None:
    odd = [p for part in parts.values() for p in part if p.name not in STANDARD | CAPS]
    fitting = {p.tag: name for p in odd if (name := _standard(p, file.header))}
    replace = bool(fitting) and notes.option(
        "replace_modified",
        "yes",
        "Replace modified residues",
        "ff14SB describes the usual amino acids only. A modified residue can be replaced by "
        "the one that it was made from.",
        [],
        False,
    )
    groups: dict[tuple[str, str], list[Part]] = {}
    for p in odd:
        groups.setdefault((p.name, fitting.get(p.tag, "")), []).append(p)
    for (old, new), found in groups.items():
        listed = name_all(found)
        if not new:
            notes.error(
                f"{listed}: ff14SB has no parameters for this residue, and no usual amino "
                "acid can take its place.",
                "Choose chains without it, or another entry of this protein.",
            )
        elif not replace:
            notes.error(
                f"{listed}: ff14SB has no parameters for modified residues.",
                f"Turn on 'Replace modified residues' to simulate {new} instead of {old}. "
                "If the modification matters for your question, use another force field.",
            )
        else:
            lost: Counter[str] = Counter()
            for p in found:
                gone = [n for n in p.atoms if n not in shape(new).places and n != "OXT"]
                lost.update(gone)
                p.name = new
                p.atoms = {n: a for n, a in p.atoms.items() if n not in gone}
            away = ", ".join(lost) or "nothing"
            notes.change(
                "chosen",
                f"{len(found)} {old} become {new}",
                f"{', '.join(p.tag for p in found)}. Removed from each: {away}. What {new} "
                "needs instead is built like missing side chain atoms.",
                "replace_modified",
            )


def _trim(header: Header, chain: str, part: list[Part], notes: Notes) -> list[Part]:
    """Drop one residue at an end whose backbone was not seen completely, and return it."""
    gone = []
    for end in (0, -1):
        p = part[end]
        lack = [n for n in BACKBONE if n not in p.atoms]
        if p.name in CAPS or not lack or len(part) < 4 or set(p.atoms) == {"CA"}:
            continue
        gone.append(part.pop(end))
        header.missing.setdefault(chain, []).append(Missing(p.source, p.number, p.code))
        notes.change(
            "removed",
            f"{p.title} at the end of chain {chain}",
            f"Its backbone was not seen completely. It lacks {', '.join(lack)}.",
        )
    return gone


def check_chains(
    file: Structure,
    protein: Mapping[str, list[Part]],
    parts: Mapping[str, list[Part]],
    notes: Notes,
) -> list[Part]:
    """Name every gap. A chain without faults is offered instead, if there is one.

    The residues that were dropped at the ends are returned.
    """
    trimmed = [p for c, part in parts.items() for p in _trim(file.header, c, part, notes)]
    faults = {c: _faults(file.header, c, part) for c, part in protein.items()}
    whole = [
        c
        for c, found in faults.items()
        if not found and all(p.name in STANDARD | CAPS for p in protein[c])
    ]
    fix = (
        f"Keep only {chains_text(whole)}, which is complete."
        if len(whole) == 1
        else f"Keep only {chains_text(whole)}, which are complete."
        if whole
        else "Loops and backbones cannot be built yet. Take another entry of this protein, "
        "or its predicted model from the AlphaFold DB."
    )
    for c in parts:
        for text in faults[c]:
            notes.error(text, fix)
    return trimmed


def _faults(header: Header, chain: str, part: Sequence[Part]) -> list[str]:
    if all(set(p.atoms) == {"CA"} for p in part):
        return [f"Chain {chain} holds C-alpha atoms only."]
    found = []
    twice = [t for t, n in Counter(p.tag for p in part).items() if n > 1]
    if twice:
        found.append(
            f"Chain {chain} has {count_of(len(twice), 'residue number')} twice, such as "
            f"{twice[0]}. Two molecules seem to share this letter."
        )
    lacking = {
        p.tag: [n for n in BACKBONE if n not in p.atoms] for p in part if p.name not in CAPS
    }
    broken = [f"{p.title} lacks {', '.join(v)}" for p in part if (v := lacking.get(p.tag))]
    if broken:
        found.append(f"The backbone of chain {chain} is broken: {'; '.join(broken)}.")
    for a, b in zip(part, part[1:], strict=False):
        if bonded(a, b) or "C" not in a.atoms or "N" not in b.atoms:
            continue
        distance = math.dist(a.atoms["C"].xyz, b.atoms["N"].xyz) / 10
        ends = (a.number, a.code), (b.number, b.code)
        gone = [
            m
            for m in header.missing.get(chain, ())
            if ends[0] < (m.number, m.code) < ends[1]
        ]
        if gone:
            why = f"{count_of(len(gone), 'residue')} not seen: " + " ".join(
                m.name for m in gone
            )
        elif b.number - a.number > 1:
            why = (
                f"the numbers leave room for {count_of(b.number - a.number - 1, 'residue')}"
            )
        else:
            why = "the file does not say what is missing"
        found.append(
            f"Chain {chain} has a gap between {a.title} and {b.title}, {why}. "
            f"C and N are {distance:.2f} nm apart."
        )
    return found


def find_disulfides(
    header: Header,
    protein: Mapping[str, list[Part]],
    parts: Mapping[str, list[Part]],
    trimmed: Sequence[Part],
    notes: Notes,
) -> list[tuple[str, str]]:
    """Offer every bond between two cysteines, from SSBOND and from the distance."""
    _lost_bridges(parts, trimmed, notes)
    sulfur = {
        p.tag: p.atoms["SG"].xyz
        for part in protein.values()
        for p in part
        if p.name == "CYS" and "SG" in p.atoms
    }
    kept = {p.tag for part in parts.values() for p in part}
    tags = list(sulfur)
    points = list(sulfur.values())
    listed = {frozenset(b) for b in header.bridges}
    found: dict[frozenset[str], float] = {
        frozenset((tags[i], tags[j])): d / 10
        for i, j, d in near_pairs(points, points, 10 * SULFUR)
        if i < j
    }
    for pair in header.bridges:
        if pair[0] in sulfur and pair[1] in sulfur and set(pair) & kept:
            distance = math.dist(sulfur[pair[0]], sulfur[pair[1]]) / 10
            if distance < _READ_SULFUR:
                found.setdefault(frozenset(pair), distance)
            else:
                notes.warn(
                    f"The file lists a disulfide {pair[0]}-{pair[1]}, but the sulfur atoms "
                    f"are {distance:.2f} nm apart. No bond is made.",
                    "Look at these residues. Another conformer may have the bond.",
                )
    offered: dict[str, tuple[str, str]] = {}
    lengths: dict[str, float] = {}
    used: set[str] = set()
    for pair_set, distance in sorted(found.items(), key=lambda x: (x[1], sorted(x[0]))):
        first, second = sorted(pair_set, key=tags.index)
        if pair_set & used or not pair_set & kept:
            continue
        used |= pair_set
        if pair_set <= kept:
            offered[f"{first}-{second}"] = (first, second)
            lengths[f"{first}-{second}"] = distance
        else:
            here, there = (first, second) if first in kept else (second, first)
            notes.warn(
                f"CYS {here} is bonded to CYS {there}, whose chain is not kept. It gets a "
                "hydrogen instead.",
                "Keep both chains to keep this disulfide.",
            )
    for pair in header.outer:
        for tag in set(pair) & kept:
            notes.warn(
                f"CYS {tag} is bonded to a symmetric copy that this file does not hold. It "
                "gets a hydrogen instead.",
                "Results near this residue differ from the real assembly.",
            )
    if not offered:
        return []
    order = sorted(offered, key=lambda x: tags.index(offered[x][0]))
    asked = notes.asked.get("disulfides")
    if isinstance(asked, (list, tuple)):
        # Bonds of chains that are no longer kept may still come from the page.
        gone = set(protein) - set(parts)
        notes.asked["disulfides"] = [
            x for x in asked if not {t.partition(":")[0] for t in str(x).split("-")} & gone
        ]
    bonds: list[str] = notes.option(
        "disulfides",
        "many",
        "Disulfide bonds",
        "Found from the records of the file and from sulfur atoms within 0.25 nm.",
        [
            [x, f"CYS {offered[x][0]} - CYS {offered[x][1]}, {lengths[x]:.3f} nm"]
            for x in order
        ],
        order,
    )
    for x in order:
        first, second = offered[x]
        said = frozenset(offered[x]) in listed
        by = "" if "disulfides" in notes.asked else "source" if said else "program"
        if x in bonds:
            notes.change(
                "kept",
                f"disulfide CYS {first} - CYS {second}",
                f"The sulfur atoms are {lengths[x]:.3f} nm apart"
                + (" and SSBOND lists the bond." if said else ". SSBOND does not list it."),
                "disulfides",
                by,
            )
        else:
            notes.change(
                "removed",
                f"disulfide CYS {first} - CYS {second}",
                "Both cysteines get a hydrogen on their sulfur.",
                "disulfides",
            )
            notes.warn(
                f"CYS {first} and CYS {second} are not bonded, but their sulfur atoms are "
                f"{lengths[x]:.3f} nm apart.",
                "Without the bond they repel each other strongly. Minimize the energy first "
                "and let the protein relax before you measure anything.",
            )
    return [offered[x] for x in bonds]


def _lost_bridges(
    parts: Mapping[str, list[Part]], trimmed: Sequence[Part], notes: Notes
) -> None:
    """Warn about a cysteine whose partner was dropped with the end of a chain."""
    lone = [p for p in trimmed if p.name == "CYS" and "SG" in p.atoms]
    kept = [p for part in parts.values() for p in part if "SG" in p.atoms]
    for i, j, distance in near_pairs(
        [p.atoms["SG"].xyz for p in lone], [p.atoms["SG"].xyz for p in kept], 10 * SULFUR
    ):
        notes.warn(
            f"{kept[j].title} is bonded to {lone[i].title} in the file, {distance / 10:.3f} nm "
            "apart. That residue was dropped, because its backbone is not complete. "
            f"{kept[j].title} gets a hydrogen instead, and this disulfide is lost.",
            "Do not trust the shape near this residue. Complete the backbone of "
            f"{lone[i].title} in the file to keep the bond.",
        )


def check_places(
    parts: Mapping[str, list[Part]], bridges: Sequence[tuple[str, str]], notes: Notes
) -> None:
    """Find atoms at the same place, bonds that ff14SB lacks and strong overlaps."""
    rows = [
        (p, i, n, a.xyz, a.element)
        for i, p in enumerate(p for part in parts.values() for p in part)
        for n, a in p.atoms.items()
    ]
    points = [r[3] for r in rows]
    same: dict[str, None] = {}
    links: list[str] = []
    close: list[str] = []
    joined = {frozenset(b) for b in bridges}
    for i, j, distance in near_pairs(points, points, 2.0):
        if i >= j:
            continue
        (p, m, a, _, x), (q, n, b, _, y) = rows[i], rows[j]
        if distance < 0.5:
            same[f"{a} of {p.title} and {b} of {q.title}"] = None
        elif p is q:
            # Ring closures of a replaced residue, or atoms pushed together by a bad fit.
            known = shape(p.name).near if p.name in STANDARD else {}
            if a in known and b in known and b not in known[a]:
                close.append(f"{a} and {b} of {p.title}")
        elif p.chain == q.chain and n == m + 1 and (a, b) == ("C", "N"):
            continue
        elif {x, y} == {"S"}:
            continue
        elif (
            distance > 1.0 and "C" in (x, y) and distance < (1.95 if "S" in (x, y) else 1.7)
        ):
            links.append(f"{a} of {p.title} and {b} of {q.title}")
        elif frozenset((p.tag, q.tag)) not in joined:
            close.append(f"{a} of {p.title} and {b} of {q.title}")
    if same:
        notes.error(
            f"Atoms at the same place: {_first(list(same))}.",
            "Correct the file, or choose another conformer or model.",
        )
    if links:
        notes.error(
            f"These atoms are as close as a bond: {_first(links)}. ff14SB joins amino acids "
            "only by peptide bonds along a chain and by disulfides.",
            "Choose chains without this link, or another conformer if it is no real bond.",
        )
    if close:
        notes.warn(
            f"Atoms without a bond are nearer than 0.2 nm: {_first(close)}.",
            "Minimize the energy before the first stage and look at these residues.",
        )
    np = import_module("numpy")
    mirrored = [
        p.title
        for part in parts.values()
        for p in part
        if p.name in STANDARD
        and handed(np, p.name, {n: np.array(x) for n, x in p.places.items()})
    ]
    if mirrored:
        notes.warn(
            f"These residues have the mirrored form of natural amino acids: "
            f"{', '.join(mirrored)}.",
            "Check whether the entry has D-amino acids. An error of the model stays in the "
            "simulation.",
        )


def _first(found: Sequence[str]) -> str:
    rest = f" and {len(found) - 6} more" if len(found) > 6 else ""
    return "; ".join(found[:6]) + rest


def check_confidence(parts: Mapping[str, list[Part]], folded: bool, notes: Notes) -> None:
    """Point out uncertain regions. AlphaFold and its relatives write pLDDT as B-factor."""
    notes.change(
        "kept",
        "the shape of a predicted model",
        "It was computed from the sequence and never measured.",
        by="source",
    )
    score = {
        id(p): next((a.b for n, a in p.atoms.items() if n in ("CA", "C")), 0.0)
        for part in parts.values()
        for p in part
    }
    scale = 100 if max(score.values()) <= 1 else 1
    if not folded or not 0 < max(score.values()) * scale <= 100:
        notes.warn(
            "This is a predicted model without a confidence that can be read.",
            "Look up the confidence of each region where the model comes from.",
        )
        return
    low = {c: [p for p in part if score[id(p)] * scale < 70] for c, part in parts.items()}
    if any(low.values()):
        listed = ", ".join(range_of(found, parts[c]) for c, found in low.items() if found)
        notes.warn(
            f"This is a predicted model. Its confidence pLDDT is below 70 in "
            f"{count_of(sum(map(len, low.values())), 'residue')}: {listed}.",
            "Such regions are often flexible or wrong. Do not interpret their shape.",
        )


def _outside(
    header: Header, chain: str, part: Sequence[Part]
) -> tuple[list[str], list[str]] | None:
    """Return the residues of the real chain before and after this one, or None."""
    first, last = (part[0].number, part[0].code), (part[-1].number, part[-1].code)
    gone = header.missing.get(chain, [])
    before = [m.name for m in gone if (m.number, m.code) < first]
    after = [m.name for m in gone if (m.number, m.code) > last]
    if before or after:
        return before, after
    whole = header.sequences.get(chain)
    if not whole:
        return None if not gone else ([], [])
    seen = [usual_name(p.source)[0] for p in part]
    whole = [usual_name(n)[0] for n in whole]
    size = len(seen)
    fits = [i for i in range(len(whole) - size + 1) if whole[i : i + size] == seen]
    if len(fits) != 1:
        return None
    return whole[: fits[0]], whole[fits[0] + size :]


def list_ends(file: Structure, parts: Mapping[str, list[Part]], notes: Notes) -> None:
    for c, part in parts.items():
        first, last = part[0], part[-1]
        start = (
            f"{first.title} caps the start"
            if first.name in CAPS
            else f"{first.title} starts with NH3+"
            if first.name != "PRO"
            else f"{first.title} starts with NH2+"
        )
        end = (
            f"{last.title} caps the end"
            if last.name in CAPS
            else f"{last.title} ends with COO-"
        )
        outside = _outside(file.header, c, part)
        if outside is None:
            why = "The file does not say whether the real chain continues."
        elif not any(outside):
            why = "The entry has no residues before or after."
        else:
            why = "The real chain continues."
        notes.change("assigned", f"chain {c}: {start}, {end}", why)
        if outside is None or not any(outside):
            continue
        told = []
        for names, where, p in zip(
            outside, ("before", "after"), (first, last), strict=True
        ):
            if names:
                more = "" if len(names) <= 12 else f" and {len(names) - 12} more"
                told.append(
                    f"{count_of(len(names), 'residue')} {where} {p.title} "
                    f"({' '.join(names[:12])}{more})"
                )
        notes.warn(
            f"The real chain {c} has {' and '.join(told)}. They are not in the model.",
            "The new end is charged, which the real chain is not at this place. Do not "
            "interpret results next to it.",
        )
