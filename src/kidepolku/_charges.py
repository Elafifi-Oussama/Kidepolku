"""AM1-BCC charges from AmberTools, with a look at what the program did to the molecule."""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path


@dataclass(frozen=True)
class Charges:
    """Partial charges in e, and whether the relaxation moved a hydrogen to another atom."""

    values: tuple[float, ...]
    moved: bool


@lru_cache(maxsize=64)
def am1bcc(sdf: bytes, charge: int, timeout: float | None = None) -> Charges:
    """Run antechamber as OpenFF does and compare the relaxed molecule with the given one.

    AmberTools relaxes the molecule in vacuum. There the acid group of a zwitterion such as
    beta-alanine takes the proton of the ammonium group. The charges then belong to another
    molecule and look normal, so only the geometry shows the mistake. Results are kept while
    the program runs, because a change of salt or temperature asks for the same charges.
    """
    program = shutil.which("antechamber")
    if program is None:
        raise FileNotFoundError("antechamber of AmberTools was not found.")
    first = "-i m.sdf -fi sdf -o m.mol2 -fo mol2 -pf yes -dr n -c bcc -nc".split()
    second = "-i m.mol2 -fi mol2 -o n.mol2 -fo mol2 -pf yes -dr n -c wc -cf q.txt".split()
    with tempfile.TemporaryDirectory(prefix="kidepolku-") as folder:
        home = Path(folder)
        (home / "m.sdf").write_bytes(sdf)
        for arguments in ([*first, str(charge)], second):
            done = subprocess.run(
                [program, *arguments], cwd=home, capture_output=True, timeout=timeout
            )
            if done.returncode:
                raise ValueError(
                    "AM1-BCC charges failed. antechamber or sqm stopped: "
                    + " ".join(done.stdout.decode(errors="replace").split())[-200:]
                )
        values = tuple(float(q) for q in (home / "q.txt").read_text().split())
        relaxed = (home / "sqm.pdb").read_text(encoding="utf-8").splitlines()
    symbols, bonds = _graph(sdf)
    places = [
        tuple(float(row[i : i + 8]) for i in (30, 38, 46))
        for row in relaxed
        if row.startswith(("ATOM", "HETATM"))
    ]
    if not len(symbols) == len(places) == len(values):
        raise ValueError("AM1-BCC charges failed. AmberTools returned another molecule.")
    moved = any(
        "H" in (symbols[i], symbols[j]) and math.dist(places[i], places[j]) > 1.3
        for i, j in bonds
    )
    return Charges(values, moved)


def _graph(sdf: bytes) -> tuple[list[str], list[tuple[int, int]]]:
    """Read elements and bonds of one record in the V2000 format."""
    lines = sdf.decode("ascii").splitlines()
    if not re.fullmatch(r"[ \d]{6}.*V2000\s*", lines[3]):
        raise ValueError("AM1-BCC charges need a molecule with fewer than 1000 atoms.")
    atoms, bonds = int(lines[3][:3]), int(lines[3][3:6])
    rows = lines[4 : 4 + atoms]
    pairs = lines[4 + atoms : 4 + atoms + bonds]
    return (
        [row[31:34].strip() for row in rows],
        [(int(row[:3]) - 1, int(row[3:6]) - 1) for row in pairs],
    )
