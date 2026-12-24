"""Checked AmberTools AM1-BCC charge assignment for one explicitly charged molecular graph."""

from __future__ import annotations

import csv
import hashlib
import math
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

from ._engine import record
from .bio._graph import chemistry
from .molecule import Molecule
from .units import angstrom

_ARGS = (
    "-i",
    "solute.sdf",
    "-fi",
    "sdf",
    "-o",
    "charged.mol2",
    "-fo",
    "mol2",
    "-c",
    "bcc",
    "-nc",
    "0",
    "-m",
    "1",
    "-eq",
    "1",
    "-at",
    "gaff",
    "-pf",
    "n",
    "-s",
    "2",
)


def require() -> Path:
    """Locate a complete local AmberTools command set without running a job."""
    binary = shutil.which("antechamber")
    if not binary or not shutil.which("sqm"):
        raise FileNotFoundError(
            "AM1-BCC requires AmberTools with antechamber and sqm on PATH. "
            "Activate the AmberTools environment. No charge model was substituted."
        )
    return Path(binary).absolute()


def _mulliken(text: str, elements: list[str], formal_charge: int = 0) -> tuple[str, float]:
    version = re.search(r"AMBER SQM VERSION\s+(\S+)", text)
    header = re.search(r"Atom\s+Element\s+Mulliken Charge\s*\n", text)
    if (
        not version
        or not header
        or not re.search(r"QMMM:\s+AM1\s", text)
        or "geometry converged" not in text
        or "Calculation Completed" not in text
        or re.search(r"failed|not converged|convergence failure|fatal error", text, re.I)
    ):
        raise ValueError("Missing or unconverged AmberTools SQM AM1 calculation.")
    rows, _, tail = text[header.end() :].partition("Total Mulliken Charge")
    total = re.match(r"\s*=\s*(\S+)", tail)
    if not total or float(total[1]) != formal_charge:
        raise ValueError("SQM did not report the expected formal charge.")
    partial = []
    for i, (row, symbol) in enumerate(
        zip(rows.strip().splitlines(), elements, strict=True), 1
    ):
        index, element, q = row.split()
        if int(index) != i or element != symbol or not math.isfinite(float(q)):
            raise ValueError("Changed SQM site identity, order or charge.")
        partial.append(float(q))
    return version[1], math.fsum(partial)


def _charges(
    sqm: str, mol2: str, molecule: Molecule, *, formal_charge: int = 0
) -> tuple[list[float], dict[str, Any]]:
    elements = [a.symbol for a in molecule.atoms]
    n = len(elements)
    version, total = _mulliken(sqm, elements, formal_charge)
    header, _, body = mol2.partition("@<TRIPOS>ATOM")
    rows, _, tail = body.partition("@<TRIPOS>BOND")
    bonds = tail.partition("@<TRIPOS>SUBSTRUCTURE")[0]
    if not re.search(r"(?m)^bcc\s*$", header) or not bonds:
        raise ValueError("Expected a complete AM1-BCC MOL2.")
    seen = Counter[str]()
    raw = []
    for i, (row, atom) in enumerate(
        zip(rows.strip().splitlines(), molecule.atoms, strict=True), 1
    ):
        index, name, x, y, z, kind, _, _, charge = row.split()
        seen[atom.symbol] += 1
        # Amber's intermediate AC coordinates have three decimal places in Å.
        if (
            int(index) != i
            or name != f"{atom.symbol}{seen[atom.symbol]}"
            or not kind.lower().startswith(atom.symbol.lower())
            or not math.isfinite(float(charge))
            or any(
                not math.isclose(
                    float(a), b.to(angstrom).value, rel_tol=0, abs_tol=0.000551
                )
                for a, b in zip((x, y, z), atom.position, strict=True)
            )
        ):
            raise ValueError("Changed AmberTools atom identity, coordinates or charge.")
        raw.append(float(charge))
    expected = {tuple(sorted((b.i + 1, b.j + 1))) for b in molecule.bonds}
    for line in bonds.strip().splitlines():
        _, i1, i2, kind = line.split()
        pair = tuple(sorted((int(i1), int(i2))))
        if pair not in expected or kind not in ("1", "2", "3", "ar", "am"):
            raise ValueError("Changed AmberTools connectivity or unknown bond type.")
        expected.remove(pair)
    if expected:
        raise ValueError("Missing AmberTools bonds.")
    # SQM prints 3 decimal charges. Bond corrections conserve the total,
    # subject to printing the final equivalent-site averages to 6 decimals.
    residual = math.fsum(raw)
    if (
        abs(total - formal_charge) > n * 0.0005 + 1e-12
        or abs(residual - total) > n * 0.0000005 + 1e-12
    ):
        raise ValueError("AM1-BCC net charge exceeds the SQM/MOL2 rounding bounds.")
    offset = (formal_charge - residual) / n
    corrected = [q + offset for q in raw]
    return corrected, dict(
        sqm_version=version,
        raw_e=raw,
        mulliken_sum_e=total,
        raw_sum_e=residual,
        uniform_offset_e=offset,
        corrected_sum_e=math.fsum(corrected),
    )


def _check_orders(graph: Any, mol2: str) -> None:
    """Compare the returned bond orders under the input aromaticity convention."""
    chem = chemistry()
    probe = chem.Mol(graph)
    chem.Kekulize(probe, clearAromaticFlags=True)
    types = {
        "1": chem.BondType.SINGLE,
        "am": chem.BondType.SINGLE,
        "2": chem.BondType.DOUBLE,
        "3": chem.BondType.TRIPLE,
        "ar": chem.BondType.AROMATIC,
    }
    # Connectivity, unique edges and supported types have already been checked.
    bonds = mol2.partition("@<TRIPOS>BOND")[2].partition("@<TRIPOS>SUBSTRUCTURE")[0]
    for line in bonds.strip().splitlines():
        _, i, j, kind = line.split()
        probe.GetBondBetweenAtoms(int(i) - 1, int(j) - 1).SetBondType(types[kind])
    if chem.SanitizeMol(probe, catchErrors=True) or any(
        b.GetBondType() != graph.GetBondWithIdx(b.GetIdx()).GetBondType()
        for b in probe.GetBonds()
    ):
        raise ValueError("Changed AmberTools bond orders.")


def assign(
    graph: Any, molecule: Molecule, directory: Path, *, preserve_orders: bool = False
) -> list[float]:
    """Run Antechamber locally, retain native files and transfer charges only."""
    binary = require()
    directory.mkdir()
    chem = chemistry()
    charge = chem.GetFormalCharge(graph)
    if charge not in {-1, 0, 1} or (charge and not preserve_orders):
        raise ValueError("Unexpected AmberTools formal charge.")
    args = list(_ARGS)
    if preserve_orders:
        args[args.index("-nc") + 1] = str(charge)
        args.extend(("-j", "5"))
    mol = chem.Mol(graph)
    mol.RemoveAllConformers()
    frame = chem.Conformer(len(molecule.atoms))
    for i, a in enumerate(molecule.atoms):
        frame.SetAtomPosition(i, tuple(q.to(angstrom).value for q in a.position))
    mol.AddConformer(frame)
    (directory / "solute.sdf").write_text(
        chem.MolToMolBlock(mol) + "$$$$\n", encoding="ascii"
    )
    log = directory / "antechamber.log"
    with log.open("x") as stream:
        process = subprocess.run(
            [str(binary), *args],
            cwd=directory,
            stdout=stream,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            check=False,
        )
    text = log.read_text(errors="replace")
    if process.returncode or re.search(
        r"fatal|warning|failed|cannot|error:|ATTN|no bcc|not found", text, re.I
    ):
        raise RuntimeError(f"AmberTools AM1-BCC failed or issued a warning. Inspect {log}.")
    if not all((directory / f).is_file() for f in ("sqm.out", "charged.mol2")):
        raise RuntimeError(f"Incomplete AmberTools AM1-BCC output. Inspect {log}.")
    mol2 = (directory / "charged.mol2").read_text()
    charges, details = _charges(
        (directory / "sqm.out").read_text(), mol2, molecule, formal_charge=charge
    )
    _check_orders(graph, mol2)
    with (directory / "charges.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("site", "element", "raw_e", "applied_e"))
        for i, (atom, q) in enumerate(zip(molecule.atoms, charges, strict=True)):
            writer.writerow((i + 1, atom.symbol, details["raw_e"][i], q))
    base = binary.parent
    inputs = [
        binary,
        base / "sqm",
        base / "am1bcc",
        base / "atomtype",
        base / "bondtype",
        base.parent / "dat" / "antechamber" / "BCCPARM.DAT",
        base.parent / "dat" / "antechamber" / "ATOMTYPE_BCC.DEF",
    ]
    inputs.extend(
        (base / "wrapped_progs" / name)
        for name in ("antechamber", "am1bcc", "atomtype", "bondtype")
    )
    record(
        directory,
        dict(
            details,
            method="AM1-BCC",
            command=["antechamber", *args],
            equalization="atomic paths",
            normalization="uniform offset to formal charge, OpenFF convention",
            provider_sha256={
                str(p.relative_to(base.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in inputs
                if p.is_file()
            },
        ),
        (),
    )
    return charges
