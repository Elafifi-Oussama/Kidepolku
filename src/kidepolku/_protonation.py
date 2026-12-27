"""Common protonation states at pH 7 from textbook pKa values of groups.

These rules know functional groups, not the whole molecule. They are no pKa calculation.
A group whose pKa lies near 7 is reported by undecided() and never changed.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from typing import Any


@dataclass(frozen=True)
class Change:
    """One proton that was removed (charge -1) or added (charge +1)."""

    group: str
    pka: str
    atom: int
    charge: int


# An acyl, sulfonyl, nitroso, cyano, amino or hydroxy neighbour makes these bases weak.
_WEAK = "!$(C~[#7]~[#6,#7,#16]=[OX1]);!$(C~[#7]-[CX2]#N);!$(C~[#7]~[#7,#8])"
_ENOL = "[#6;R]=,:[#6;R]-,:[#6;R](=[OX1])-,:[#8;R]"
# Group, typical pKa of the acid form, pattern with the changed atom first, charge change.
# The order matters: a phosphate loses its first proton before its second.
_RULES: tuple[tuple[str, str, str, int], ...] = (
    # Given with a charge that the group does not carry at pH 7.
    (
        "phenolate",
        "about 10",
        "[OX1-]-[c;!$(c:[c][N+](=O)[O-]);!$(c:c:c:[c][N+](=O)[O-]);"
        f"!$(c(:c[F,Cl,Br,I]):c[F,Cl,Br,I]);!$({_ENOL})]",
        1,
    ),
    ("alkoxide", "about 16", "[OX1-]-[CX4]", 1),
    ("aliphatic thiolate", "8 to 11", "[SX1-]-[CX4]", 1),
    ("protonated aniline", "3 to 5", "[NX4+;H1,H2,H3]-c", -1),
    (
        "protonated pyridine",
        "5 to 6",
        "[nX3+;H1]1:[c;!$(c-[#7;X3])]:c:[c;!$(c-[#7;X3])]:c:[c;!$(c-[#7;X3])]:1",
        -1,
    ),
    # Acids.
    (
        "carboxylic acid",
        "2 to 5",
        "[OX2H1]-[CX3;!$(C(-[OX2H1])(=[OX1])-[#7,#8,#16])]=[OX1]",
        -1,
    ),
    ("sulfonic or sulfuric acid", "below 2", "[OX2H1]-S(=[OX1])=[OX1]", -1),
    (
        "phosphoric or phosphonic acid, first proton",
        "1 to 3",
        "[OX2H1]-[PX4;!$(P-[OX1-])]=[OX1]",
        -1,
    ),
    (
        "phosphate ester, second proton",
        "6 to 7",
        "[OX2H1]-[PX4;$(P-[OX1-]);$(P-[OX2]-[#6,#15])]=[OX1]",
        -1,
    ),
    ("tetrazole", "4.5 to 6", "[nX3H1;$(n1nnnc1),$(n1ncnn1)]", -1),
    ("N-acyl sulfonamide", "2 to 6", "[NX3H1](-S(=[OX1])=[OX1])-[CX3]=[OX1]", -1),
    ("enol of a cyclic keto ester", "4 to 5", f"[OX2H1]-{_ENOL}", -1),
    # Bases. In a biguanide the proton belongs to an outer nitrogen.
    (
        "biguanide",
        "11 to 13",
        "[NX2;+0]=[CX3](-[NX3;+0])-[#7;+0;$(N=C),$([NX3H1]-C=[NX2])]~[CX3](~[#7;+0])~[#7;+0]",
        1,
    ),
    (
        "guanidine",
        "11 to 14",
        f"[NX2;+0]=[CX3;{_WEAK};!$(C~[#7]-c:[n,o,s])](-[NX3;+0])-[NX3;+0]",
        1,
    ),
    (
        "amidine",
        "10 to 13",
        f"[NX2;+0;!$(N-a)]=[CX3;$(C-[#6]),H1;{_WEAK}]-[NX3;+0]",
        1,
    ),
    ("ammonia", "9.2", "[NX3H3]", 1),
)
# sp3 nitrogen bound to carbon only. A C-F3, C-CN, N-C-N or N-C-O neighbour makes it weak.
_AMINE = (
    "[NX3;+0;{h};$(N-[CX4]);!$(N~[!#6;!#1]);!$(N-[#6;!X4]);"
    "!$(N-[CX4]-[#7,#8,#16,F,Cl,Br,I]);!$(N-[CX4]-[CX2]#N);!$(N-[CX4]-C(F)(F)F)]"
)
# In water secondary amines are usually the strongest bases and tertiary ones the weakest.
_AMINES = tuple(_AMINE.format(h=h) for h in ("H1", "H2", "H0"))
# A ring carbon without a halogen or nitro group, which would make imidazole much weaker.
_BARE = "[c;R1;!$(c-[F,Cl,Br,I]);!$(c-[N+])]"
_NEAR: tuple[tuple[str, str, str], ...] = (
    ("imidazole", "6 to 7.5", f"[nX2]1:{_BARE}:[nX3;+0]:{_BARE}:{_BARE}:1"),
    (
        "guanidine on an aromatic heterocycle",
        "6 to 8",
        "[NX2;+0;$(N=C(-[NX3])-[NX3])]=C~[#7]-c:[n,o,s]",
    ),
    (
        "guanidine on an aromatic heterocycle",
        "6 to 8",
        "[NX2;+0;$(N=C(-[NX3])-[NX3])]-c:[n,o,s]",
    ),
    ("enol beside a carbonyl group", "3 to 9", "[OX2H1]-[#6;R]=[#6;R]-[CX3]=[OX1]"),
    ("uric acid", "5.4", "O=c1[nX3]c(=O)c2[nX3]c(=O)[nX3]c2[nX3]1"),
    (
        "sulfonamide on an aromatic heterocycle",
        "5 to 8",
        "[NX3H1;+0](-S(=[OX1])=[OX1])-c:[n,o,s]",
    ),
    (
        "sulfonamide on an aromatic heterocycle",
        "5 to 8",
        "[NX3H1;+0](-S(=[OX1])=[OX1])-c:c:[n,o,s]",
    ),
    ("nitrophenol", "0 to 8", "[OX2H1]-c:c-[N+](=O)[O-]"),
    ("nitrophenol", "0 to 8", "[OX2H1]-c:c:c:c-[N+](=O)[O-]"),
    ("aromatic thiol", "about 6.5", "[SX2H1]-c"),
    ("barbiturate", "4 to 8", "[NX3H1]1-C(=O)-[#6]-C(=O)-[NX3]-C1=[O,S]"),
    (
        "phosphonic or phosphoric acid, second proton",
        "5.5 to 8.5",
        "[OX2H1]-[PX4;$(P-[OX1-])]=[OX1]",
    ),
    (
        "2- or 4-aminopyridine",
        "7 to 9.5",
        "[nX2;r6;$(n1c([NX3;!$(N-[C,S]=[O,S,N])])cccc1),"
        "$(n1ccc([NX3;!$(N-[C,S]=[O,S,N])])cc1)]",
    ),
)
_ACTIVE = "[+;!$([+]~[OX1-])]"


def _pattern(text: str) -> Any:
    made = import_module("rdkit.Chem").MolFromSmarts(text)
    if made is None:
        raise ValueError(f"Invalid pattern {text}.")
    return made


def adjust(mol: Any) -> tuple[Any, list[Change]]:
    """Return a copy in its usual form at pH 7 and every change, with atoms of the input.

    The molecule needs explicit hydrogen atoms. Heavy atoms keep their order and place.
    """
    chem = import_module("rdkit.Chem")
    work = chem.RWMol(mol)
    for atom in work.GetAtoms():
        atom.SetIntProp("_given", atom.GetIdx())
    changes: list[Change] = []

    def move(index: int, charge: int, group: str, pka: str) -> None:
        nonlocal work
        atom = work.GetAtomWithIdx(index)
        changes.append(Change(group, pka, atom.GetIntProp("_given"), charge))
        atom.SetFormalCharge(atom.GetFormalCharge() + charge)
        if charge < 0:
            work.RemoveAtom(
                next(n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1)
            )
            work.UpdatePropertyCache(strict=False)
        else:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(1)
            work.UpdatePropertyCache(strict=False)
            grown = chem.AddHs(
                work, addCoords=bool(work.GetNumConformers()), onlyOnAtoms=[index]
            )
            work = chem.RWMol(grown)
        chem.SanitizeMol(work)

    for group, pka, smarts, charge in _RULES:
        pattern = _pattern(smarts)
        # Search again after every change, because one proton can decide about the next.
        while hits := work.GetSubstructMatches(pattern):
            free = [h[0] for h in hits if charge < 0 or not _crowded(work, h[0], 4)]
            if not free:
                break
            move(min(free), charge, group, pka)
    for smarts in _AMINES:
        pattern = _pattern(smarts)
        while hits := work.GetSubstructMatches(pattern):
            free = [h[0] for h in hits if not _crowded(work, h[0], 3)]
            if not free:
                break
            move(min(free), 1, "aliphatic amine", "8 to 11")
    return work.GetMol(), changes


def _crowded(mol: Any, index: int, reach: int) -> bool:
    """Report a cation within reach bonds. It makes a second proton bind weakly."""
    if mol.GetAtomWithIdx(index).GetFormalCharge() < 0:
        return False
    distance = import_module("rdkit.Chem").GetDistanceMatrix(mol)
    charged = [h[0] for h in mol.GetSubstructMatches(_pattern(_ACTIVE))]
    return any(0 < distance[index][other] <= reach for other in charged)


def undecided(mol: Any) -> list[tuple[str, str]]:
    """List groups with a pKa near 7, or one that depends on the rest of the molecule."""
    found: dict[str, str] = {}
    for group, pka, smarts in _NEAR:
        if mol.HasSubstructMatch(_pattern(smarts)):
            found[group] = pka
    return list(found.items())
