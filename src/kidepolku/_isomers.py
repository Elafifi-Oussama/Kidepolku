"""Tell real stereoisomers, which the researcher chooses, from those that exist only on paper."""

from __future__ import annotations

from dataclasses import dataclass, field
from importlib import import_module
from typing import Any

MOST = 16  # More rows than this cannot be reviewed.


@dataclass(frozen=True)
class Isomer:
    """One stereoisomer with its CIP labels in the order of the SMILES atoms."""

    label: str
    smiles: str
    mol: Any = field(repr=False, compare=False)


@dataclass(frozen=True)
class Settled:
    """A centre or double bond that got an arbitrary form, because it has no lasting one."""

    subject: str
    reason: str


# Pattern with the atom first. Its four neighbours differ on paper only.
_ATOMS = (
    (
        "[P,S,As,Se;$([*](=[OX1])[OX2H1]),$([*](=[OX1])[OX1-])]",
        "its two oxygen atoms share the charge or the proton, so it has no fixed handedness",
    ),
    (
        "[NX4+;H1,H2,H3]",
        "water exchanges the proton of an ammonium group within microseconds to "
        "milliseconds. A classical run keeps the side chosen here",
    ),
)
# Double bonds from carbon to nitrogen whose two forms change into each other.
_BONDS = (
    (
        "[CX3]=[NX2H1]",
        "the hydrogen atom of a C=N-H group moves between both sides through water. A "
        "classical run keeps the side chosen here",
    ),
    (
        "[CX3;$(C[#7X3])]=[NX3+]",
        "the charge is shared by all nitrogen atoms at this carbon, so no bond is a fixed "
        "double bond",
    ),
)


def _open(mol: Any) -> list[Any]:
    """List stereo sites that the structure leaves undefined."""
    chem = import_module("rdkit.Chem")
    return [
        site
        for site in chem.FindPotentialStereo(mol)
        if str(site.specified) == "Unspecified"
    ]


def _paper(mol: Any) -> tuple[dict[int, str], dict[int, str]]:
    """Return atoms and bonds without a lasting form, each with the reason."""
    chem = import_module("rdkit.Chem")
    atoms = {
        hit[0]: reason
        for smarts, reason in _ATOMS
        for hit in mol.GetSubstructMatches(chem.MolFromSmarts(smarts))
    }
    bonds = {
        mol.GetBondBetweenAtoms(*hit).GetIdx(): reason
        for smarts, reason in _BONDS
        for hit in mol.GetSubstructMatches(chem.MolFromSmarts(smarts))
    }
    return atoms, bonds


def settle(mol: Any) -> tuple[Any, list[Settled]]:
    """Fix every centre that has no lasting form, and say which. Real ones stay open.

    The result has explicit hydrogen atoms, because some of these forms need them.
    """
    chem = import_module("rdkit.Chem")
    mol = chem.AddHs(mol, addCoords=bool(mol.GetNumConformers()))
    atoms, bonds = _paper(mol)
    notes = []
    for site in _open(mol):
        where = site.centeredOn
        if str(site.type) == "Atom_Tetrahedral" and where in atoms:
            atom = mol.GetAtomWithIdx(where)
            atom.SetChiralTag(chem.ChiralType.CHI_TETRAHEDRAL_CW)
            # A small bridged ring may allow one side only.
            if where in _bridgeheads(mol) and not _possible(mol):
                atom.SetChiralTag(chem.ChiralType.CHI_TETRAHEDRAL_CCW)
            notes.append(
                Settled(f"the {atom.GetSymbol()} atom {_place(atom)}", atoms[where])
            )
        elif str(site.type) == "Bond_Double" and where in bonds:
            bond = mol.GetBondWithIdx(where)
            # Two atoms at each end, where a number beyond the molecule means a lone pair.
            left, right = list(site.controllingAtoms)[:2], list(site.controllingAtoms)[2:]
            size = mol.GetNumAtoms()
            bond.SetStereoAtoms(
                next(i for i in left if i < size), next(i for i in right if i < size)
            )
            bond.SetStereo(chem.BondStereo.STEREOTRANS)
            ends = (bond.GetBeginAtom(), bond.GetEndAtom())
            nitrogen = next(a for a in ends if a.GetSymbol() == "N")
            notes.append(Settled(f"the C=N bond {_place(nitrogen)}", bonds[where]))
    chem.SetDoubleBondNeighborDirections(mol)
    chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol, notes


def _lasting(mol: Any) -> Any:
    """Return a copy without hydrogen atoms that shows real stereo only."""
    chem = import_module("rdkit.Chem")
    mol = chem.Mol(mol)
    atoms, bonds = _paper(mol)
    for i in atoms:
        mol.GetAtomWithIdx(i).SetChiralTag(chem.ChiralType.CHI_UNSPECIFIED)
    for i in bonds:
        bond = mol.GetBondWithIdx(i)
        bond.SetStereo(chem.BondStereo.STEREONONE)
        for end in (bond.GetBeginAtom(), bond.GetEndAtom()):
            for near in end.GetBonds():
                near.SetBondDir(chem.BondDir.NONE)
    chem.SetDoubleBondNeighborDirections(mol)
    mol = chem.RemoveHs(mol)
    chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _place(atom: Any) -> str:
    """Describe an atom by its heavy neighbours, because numbers change with the SMILES."""
    near = sorted(a.GetSymbol() for a in atom.GetNeighbors() if a.GetAtomicNum() > 1)
    return f"bound to {', '.join(near)}"


def _bridgeheads(mol: Any) -> set[int]:
    """Return atoms that join three bridges, all of them in rings of at most eight atoms."""
    describe = import_module("rdkit.Chem.rdMolDescriptors")
    found: list[int] = []
    describe.CalcNumBridgeheadAtoms(mol, found)
    rings = mol.GetRingInfo()
    return {i for i in found if max(rings.AtomRingSizes(i)) <= 8}


def _possible(mol: Any) -> bool:
    """Report whether RDKit finds a three-dimensional shape with this stereo."""
    embed = import_module("rdkit.Chem.rdDistGeom")
    settings = embed.ETKDGv3()
    settings.randomSeed = 1
    settings.maxIterations = 10
    return bool(embed.EmbedMolecule(import_module("rdkit.Chem").Mol(mol), settings) == 0)


def isomers(mol: Any) -> list[Isomer]:
    """List the isomers that the structure leaves open, or nothing if it is complete.

    More than MOST rows mean that the list is not complete. One row means that a bridged
    ring allows a single isomer.
    """
    chem = import_module("rdkit.Chem")
    tools = import_module("rdkit.Chem.EnumerateStereoisomers")
    names = import_module("rdkit.Chem.rdCIPLabeler")
    mol, _ = settle(mol)
    sites = _open(mol)
    if not sites:
        return []
    options = tools.StereoEnumerationOptions(
        onlyUnassigned=True, unique=True, maxIsomers=8 * MOST
    )
    found: dict[str, tuple[Any, Any]] = {}
    for item in tools.EnumerateStereoisomers(mol, options=options):
        plain = _lasting(item)
        found.setdefault(chem.MolToSmiles(plain), (plain, item))
    if len(found) <= MOST and _bridgeheads(mol) & {
        s.centeredOn for s in sites if str(s.type) == "Atom_Tetrahedral"
    }:
        # In a small bridged ring one bridgehead decides the other.
        kept = {s: pair for s, pair in found.items() if _possible(pair[1])}
        found = kept or found
    rows = []
    for smiles, (plain, _) in found.items():
        # Read it back, so that the labels follow the atoms of the printed SMILES.
        shown = chem.MolFromSmiles(smiles)
        names.AssignCIPLabels(shown)
        codes = [x.GetProp("_CIPCode") for x in shown.GetAtoms() if x.HasProp("_CIPCode")]
        codes += [x.GetProp("_CIPCode") for x in shown.GetBonds() if x.HasProp("_CIPCode")]
        rows.append(Isomer(",".join(codes), smiles, plain))
    if len(rows) == 1 and not rows[0].label:
        return []  # SMILES cannot write what is still open. See unwritten().
    return sorted(rows, key=lambda row: row.smiles)


def unwritten(mol: Any) -> bool:
    """Report stereo that SMILES cannot express, such as the axis of an allene."""
    return bool(_open(settle(mol)[0])) and not isomers(mol)
