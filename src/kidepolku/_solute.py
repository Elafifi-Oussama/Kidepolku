"""Follow the large molecule of a run: its shape against the start, and a file for viewers."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

from ._setup import Setup, Site, Species

HEAVY = 20  # A molecule with more heavy atoms than this has a shape worth following.


def rotation(np: Any, moving: Any, target: Any) -> Any:
    """Return the proper rotations that bring centred points nearest to centred targets.

    Both hold sets of points in the last two axes. Rows are multiplied from the left:
    moving @ rotation. A mirror image is never used, because it is another molecule.
    """
    u, _, v = np.linalg.svd(np.swapaxes(moving, -1, -2) @ target)
    u = u.copy()
    u[..., -1] *= np.sign(np.linalg.det(u @ v))[..., None]
    return u @ v


@dataclass(frozen=True)
class Solute:
    """The atoms whose shape is followed. Several copies of a protein are averaged."""

    kind: Species
    first: int
    copies: int
    atoms: tuple[int, ...]  # compared with the start, counted in the molecule
    label: str

    def measure(self, np: Any, x: Any) -> tuple[float, float]:
        """Return RMSD to the start after superposition and radius of gyration, in nm.

        The atoms of the RMSD have equal weights. The radius of gyration uses the mass of
        every atom of the molecule. Molecules must be whole.
        """
        size = len(self.kind.sites)
        found = x[self.first : self.first + self.copies * size].reshape(-1, size, 3)
        chosen = list(self.atoms)
        target = np.array(self.kind.shape)[chosen]
        target = target - target.mean(axis=0)
        now = found[:, chosen] - found[:, chosen].mean(axis=1, keepdims=True)
        away = now @ rotation(np, now, target) - target
        rmsd = np.sqrt((away**2).sum(-1).mean(-1))
        mass = np.array([s.mass for s in self.kind.sites])[:, None]
        middle = (mass * found).sum(1, keepdims=True) / mass.sum()
        radius = np.sqrt((mass * (found - middle) ** 2).sum((1, 2)) / mass.sum())
        return float(rmsd.mean()), float(radius.mean())


def solute(setup: Setup) -> Solute | None:
    """Choose the protein, or the largest molecule that is there once. None if all are small."""
    found: list[tuple[bool, int, Solute]] = []
    first = 0
    for kind, n in setup.contents:
        heavy = tuple(i for i, s in enumerate(kind.sites) if s.element not in ("H", ""))
        alpha = tuple(
            i for i, s in enumerate(kind.sites)
            if s.residue and s.name == "CA" and s.element == "C"
        )  # fmt: skip
        if alpha or (n == 1 and len(heavy) > HEAVY):
            # Two residues give a line. Three points are needed for a superposition.
            use, label = (alpha, "C-alpha") if len(alpha) > 2 else (heavy, "heavy atoms")
            found.append((bool(alpha), len(heavy), Solute(kind, first, n, use, label)))
        first += n * len(kind.sites)
    return max(found, key=lambda row: row[:2])[2] if found else None


_DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def hybrid36(value: int, width: int) -> str:
    """Write a number in a narrow PDB column. After 9999 comes A000, after ZZZZ comes a000."""
    if value < 10**width:
        return f"{value:{width}d}"
    value -= 10**width
    block = 26 * 36 ** (width - 1)
    lower, value = divmod(value, block)
    if lower > 1:
        raise ValueError("Too many atoms or residues for the PDB format.")
    value += 10 * 36 ** (width - 1)
    text = ""
    while value:
        value, rest = divmod(value, 36)
        text = _DIGITS[rest] + text
    return text.lower() if lower else text


def start_pdb(setup: Setup) -> str:
    """Write the starting box as a PDB file with the chains and residues of the protein.

    Numbers beyond 99999 atoms or 9999 residues are written in hybrid-36, which common
    viewers read. Water is HOH, an ion has its element as name, and other molecules are M1,
    M2 and so on in the order of the study, as in the GROMACS files.
    """
    a, b, c = (10 * side for side in setup.box)
    rows = ["REMARK   Starting structure of a Kidepolku simulation, before minimization"]
    names = {}
    used = {_split(s)[0] for kind, _ in setup.contents for s in kind.sites if s.residue}
    other = next(letter for letter in " WXYZ0123456789" if letter not in used)
    for i, (kind, n) in enumerate(setup.contents, 1):
        names[kind.name] = f"M{i}"
        if kind.water_like:
            names[kind.name] = "HOH"
        elif len(kind.sites) == 1:
            names[kind.name] = kind.sites[0].element.upper()
        if not kind.sites[0].residue:
            rows.append(f"REMARK   {names[kind.name]} is {kind.name}, {n} molecules")
    rows.append(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}  90.00  90.00  90.00 P 1           1")
    number = residue = 0
    x = 10 * setup.positions
    for kind, _ in setup.molecules:
        if not kind.sites[0].residue:
            residue += 1
        before = None
        for site in kind.sites:
            if site.residue:
                chain, order, code, title = _split(site)
                where = f"{chain}{order:>4}{code}"
                if before not in (None, chain):
                    rows.append("TER")
                before, record = chain, "ATOM  "
            else:
                title, record = names[kind.name], "HETATM"
                where = f"{other}{hybrid36(residue, 4)} "
            place = "".join(f"{float(v):8.3f}" for v in x[number])
            number += 1
            label = site.name[:4]
            if len(label) < 4 and len(site.element) < 2:
                label = " " + label
            rows.append(
                f"{record}{hybrid36(number, 5)} {label:<4} {title[:3]:>3} {where}   {place}"
                f"  1.00  0.00          {site.element.upper():>2}"
            )
        if before is not None:
            rows.append("TER")
    return "\n".join([*rows, "END"]) + "\n"


def _split(site: Site) -> tuple[str, str, str, str]:
    """Take a residue such as A:12B:LYS apart into chain, number, insertion code and name."""
    chain, number, name = site.residue.split(":")
    found = re.fullmatch(r"\s*(-?\d+)([A-Za-z]?)\s*", number)
    order, code = found.groups() if found else (number.strip()[:4], "")
    return chain.strip()[-1:] or " ", order[:4], code or " ", name
