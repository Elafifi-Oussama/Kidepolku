"""One molecular electronic structure request for PySCF, Psi4 and NWChem.

The basis set is written number by number into every native input, so the same name can
never mean different functions. Each engine reports the nuclear repulsion, the number of
functions and the electrons of each spin. These are compared with values worked out here
before any energy is accepted.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import sys
from dataclasses import asdict, dataclass, replace
from functools import cached_property
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from threading import Event
from typing import Any

from ._blocks import StudyError, local_file, pick, whole
from ._engine import record
from ._fluid import _run
from ._md import write
from ._translate import Entry, Translation
from .molecule import Atom, Molecule
from .quantum import BOHR_NM, HARTREE_KJ_MOL
from .units import nm
from .vibrations import _basis, _modes

Vector = tuple[float, float, float]
ENGINES = ("PySCF", "Psi4", "NWChem")
_ORDER = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr"
).split()
NUMBERS = {symbol: z for z, symbol in enumerate(_ORDER, 1)}
# Mass of the most common isotope in g/mol, the values used by PySCF.
_MASSES = (
    "1.007825 4.002603 7.016004 9.012182 11.009305 12.0 14.003074 15.994915 "
    "18.998403 19.99244 22.98977 23.985042 26.981538 27.976927 30.973762 "
    "31.972071 34.968853 39.962383 38.963707 39.962591 44.95591 47.947947 "
    "50.943964 51.940512 54.93805 55.934942 58.9332 57.935348 62.929601 "
    "63.929147 68.925581 73.921178 74.921596 79.916522 78.918338 83.911507"
)
ISOTOPES = dict(zip(_ORDER, map(float, _MASSES.split()), strict=True))
# The word, then the native name in PySCF, Psi4 and NWChem, then what it means.
METHODS: dict[str, tuple[str, str, str, str]] = {
    "RHF": ("", "scf", "", "Hartree-Fock with paired electrons"),
    "UHF": ("", "scf", "", "Hartree-Fock with separate orbitals for each spin"),
    "BLYP": ("b88,lyp", "blyp", "becke88 lyp", "Becke 88 exchange, LYP correlation"),
    "PBE": ("pbe,pbe", "pbe", "xpbe96 cpbe96", "PBE exchange and correlation"),
    "B3LYP": (
        "b3lypg",
        "b3lyp",
        "b3lyp",
        "B3LYP with the VWN fit to the RPA, as in Gaussian (VWN3 there)",
    ),
    "PBE0": ("pbe0", "pbe0", "pbe0", "PBE with 25 % exact exchange"),
}
_SHIPPED = {
    "STO-3G": "sto-3g",
    "3-21G": "3-21g",
    "6-31G": "6-31g",
    "6-31G*": "6-31gs",
    "6-31G**": "6-31gss",
    "6-31+G*": "6-31pgs",
    "6-311G**": "6-311gss",
    "6-311+G**": "6-311pgss",
    "6-311++G**": "6-311ppgss",
    "cc-pVDZ": "cc-pvdz",
    "cc-pVTZ": "cc-pvtz",
    "aug-cc-pVDZ": "aug-cc-pvdz",
    "def2-SVP": "def2-svp",
    "def2-TZVP": "def2-tzvp",
}
BASES = tuple(_SHIPPED)
_OTHER_NAMES = {
    "6-31g(d)": "6-31G*",
    "6-31g(d,p)": "6-31G**",
    "6-31+g(d)": "6-31+G*",
    "6-311g(d,p)": "6-311G**",
    "6-311+g(d,p)": "6-311+G**",
    "6-311++g(d,p)": "6-311++G**",
}
# Points on the sphere, with the number NWChem gives to each of these grids.
_ANGULAR = {302: 11, 350: 12, 434: 13, 590: 14, 770: 15, 974: 16}
_LETTERS = "SPDFGHI"
FORCE_TARGET = 1e-4  # hartree/bohr, largest component after optimization
_FINE_TARGET = 1e-5  # the same before frequencies
_DISPLACEMENT = 0.005  # bohr
MAX_FUNCTIONS = 2000


@dataclass(frozen=True)
class Shell:
    """One contracted shell. An SP shell has two columns of coefficients."""

    letters: str
    exponents: tuple[float, ...]
    coefficients: tuple[tuple[float, ...], ...]

    def functions(self, spherical: bool) -> int:
        """Count the functions of this shell on one atom."""
        total = 0
        columns = len(self.coefficients) // len(self.letters)
        for letter in self.letters:
            n = _LETTERS.index(letter)
            total += columns * (2 * n + 1 if spherical else (n + 1) * (n + 2) // 2)
        return total


@dataclass(frozen=True)
class Electrons:
    """Fixed nuclei in bohr and one method. Nothing here belongs to an engine."""

    symbols: tuple[str, ...]
    positions: tuple[Vector, ...]
    charge: int
    multiplicity: int
    method: str
    basis: str
    shells: dict[str, tuple[Shell, ...]]
    spherical: bool
    grid: tuple[int, int]
    cores: int
    source: str

    def __post_init__(self) -> None:
        if self.electrons < 1:
            raise StudyError(f"charge: {self.charge} leaves no electrons.")
        unpaired = self.multiplicity - 1
        if self.multiplicity < 1 or (self.electrons - unpaired) % 2:
            raise StudyError(
                f"multiplicity: {self.multiplicity} is impossible for {self.electrons} "
                f"electrons. Use an {'odd' if self.electrons % 2 == 0 else 'even'} number."
            )
        if self.beta < 0 or self.alpha > self.functions:
            raise StudyError(
                f"multiplicity: {self.functions} basis functions and {self.electrons} "
                f"electrons cannot give multiplicity {self.multiplicity}."
            )
        if self.method == "RHF" and unpaired:
            raise StudyError(
                "method: RHF pairs all electrons. Use UHF for this multiplicity."
            )
        if self.functions > MAX_FUNCTIONS:
            raise StudyError(f"basis: {self.functions} functions exceed {MAX_FUNCTIONS}.")
        for i, a in enumerate(self.positions):
            for b in self.positions[:i]:
                if math.dist(a, b) * BOHR_NM < 0.03:
                    raise StudyError(
                        "molecule: two nuclei are closer than 0.03 nm. Check the unit."
                    )

    @property
    def electrons(self) -> int:
        """Count all electrons."""
        return sum(NUMBERS[s] for s in self.symbols) - self.charge

    @property
    def alpha(self) -> int:
        """Count the electrons of the larger spin."""
        return (self.electrons + self.multiplicity - 1) // 2

    @property
    def beta(self) -> int:
        """Count the electrons of the smaller spin."""
        return self.electrons - self.alpha

    @property
    def paired(self) -> bool:
        """Tell whether both spins share their orbitals."""
        return self.method != "UHF" and self.multiplicity == 1

    @property
    def density(self) -> bool:
        """Tell whether the method integrates a density functional on a grid."""
        return bool(METHODS[self.method][0])

    @cached_property
    def functions(self) -> int:
        """Count the basis functions."""
        return sum(
            shell.functions(self.spherical)
            for s in self.symbols
            for shell in self.shells[s]
        )

    @cached_property
    def repulsion(self) -> float:
        """Return the nuclear repulsion in hartree."""
        z = [NUMBERS[s] for s in self.symbols]
        return math.fsum(
            z[i] * z[j] / math.dist(a, self.positions[j])
            for i, a in enumerate(self.positions)
            for j in range(i)
        )

    def at(self, x: Any) -> Electrons:
        """Return the same request with new nuclear positions in bohr."""
        rows = tuple(tuple(float(c) for c in row) for row in x.reshape(-1, 3))
        return replace(self, positions=rows)  # type: ignore[arg-type]


# Basis sets


def read_basis(text: str, title: str) -> tuple[dict[str, tuple[Shell, ...]], bool | None]:
    """Read the NWChem format, which every basis set library can write."""
    found: dict[str, list[Shell]] = {}
    spherical: bool | None = None
    head: tuple[str, str] | None = None
    rows: list[tuple[float, ...]] = []

    def close() -> None:
        nonlocal rows
        if head is None:
            return
        symbol, letters = head
        widths = {len(r) for r in rows}
        if (
            len(widths) != 1
            or min(widths) < 1 + len(letters)
            or (len(letters) > 1 and widths != {1 + len(letters)})
            or any(r[0] <= 0 or not all(map(math.isfinite, r)) for r in rows)
        ):
            raise StudyError(f"basis: incomplete {symbol} {letters} shell in {title}.")
        columns = tuple(zip(*rows, strict=True))
        found.setdefault(symbol, []).append(Shell(letters, columns[0], columns[1:]))
        rows = []

    for number, raw in enumerate(text.splitlines(), 1):
        words = raw.split("#", 1)[0].split()
        if not words:
            continue
        first = words[0].upper()
        if first == "BASIS":
            upper = {w.upper() for w in words}
            if upper & {"SPHERICAL", "CARTESIAN"}:
                spherical = "SPHERICAL" in upper
        elif first == "END":
            break
        elif first == "ECP":
            raise StudyError(
                f"basis: {title} has core potentials, which are not supported."
            )
        elif re.fullmatch(r"[A-Za-z]{1,2}", words[0]) and len(words) == 2:
            close()
            symbol, letters = words[0].capitalize(), words[1].upper()
            if symbol not in NUMBERS or any(c not in _LETTERS for c in letters):
                raise StudyError(f"basis: line {number} of {title} is not understood.")
            head = symbol, letters
        else:
            try:
                row = tuple(float(w.upper().replace("D", "E")) for w in words)
            except ValueError:
                row = ()
            if head is None or not row:
                raise StudyError(f"basis: line {number} of {title} is not understood.")
            rows.append(row)
    close()
    return {k: tuple(v) for k, v in found.items()}, spherical


def basis_set(
    word: str, folder: Path | None
) -> tuple[str, dict[str, tuple[Shell, ...]], bool]:
    """Return the shells of a shipped name or of a file in the NWChem format."""
    if word.casefold().endswith(".nw"):
        path = local_file(word, folder, "basis")
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            raise StudyError(f"basis: cannot read {word}.") from exc
        shells, spherical = read_basis(text, word)
        if spherical is None:
            raise StudyError(
                f"basis: the first line of {word} must say SPHERICAL or CARTESIAN."
            )
        return word, shells, spherical
    name = _OTHER_NAMES.get(word.casefold(), word)
    if name.casefold() not in {b.casefold() for b in BASES}:
        raise StudyError(
            f"basis: {word} is not shipped. Use {', '.join(BASES)}, or a file from "
            "www.basissetexchange.org saved in the NWChem format, for example my.nw."
        )
    name = pick(name, BASES, "basis")
    file = Path(__file__).with_name("data") / "basis" / f"{_SHIPPED[name]}.nw"
    shells, spherical = read_basis(file.read_text(encoding="ascii"), name)
    assert spherical is not None
    return name, shells, spherical


# From words to numbers

WORDS = ("smiles", "multiplicity", "functions", "grid", "cores")


def from_smiles(text: str) -> tuple[Molecule, int]:
    """Build a starting geometry with RDKit and return it with its formal charge."""
    try:
        chem = import_module("rdkit.Chem")
        shapes = import_module("rdkit.Chem.AllChem")
    except ImportError as exc:
        raise StudyError("smiles: install kidepolku[rdkit], or give coordinates.") from exc
    flat = chem.MolFromSmiles(text)
    if flat is None:
        raise StudyError(f"smiles: {text!r} is not a molecule.")
    molecule = chem.AddHs(flat)
    if shapes.EmbedMolecule(molecule, randomSeed=42) != 0:
        raise StudyError("smiles: RDKit found no shape. Give coordinates.")
    if shapes.MMFFHasAllMoleculeParams(molecule):
        shapes.MMFFOptimizeMolecule(molecule, maxIters=2000)
    places = molecule.GetConformer().GetPositions() / 10
    atoms = [
        Atom(a.GetSymbol(), tuple(float(x) * nm for x in xyz))
        for a, xyz in zip(molecule.GetAtoms(), places, strict=True)
    ]
    return Molecule(atoms), int(chem.GetFormalCharge(molecule))


def needed(words: dict[str, str], symbols: tuple[str, ...]) -> bool:
    """Tell whether the words go beyond the fixed profiles of the older adapters."""
    method = words["method"].upper()
    basis = words.get("basis", "").upper()
    if any(w in words for w in WORDS) or method in ("UHF", "BLYP", "B3LYP"):
        return True
    if method == "PBE":
        return basis not in ("DZVP-MOLOPT-GTH", "PW-PAW-50RY")
    if method not in ("RHF", "PBE0"):
        return False
    return (
        basis not in ("STO-3G", "6-31G")
        or any(s not in ("H", "C", "N", "O", "F") for s in symbols)
        or (method == "PBE0" and words["engine"] == "Psi4")
    )


def build(words: dict[str, str], molecule: Molecule, folder: Path | None) -> Electrons:
    """Resolve every word. The defaults are written back, so they can be read."""
    if "solvent" in words:
        raise StudyError("solvent: only GFN2-xTB with XTB has a solvent model here.")
    if "basis" not in words:
        raise StudyError(
            f"basis: missing. Use {', '.join(BASES)}, or a file such as my.nw."
        )
    symbols = tuple(a.symbol for a in molecule.atoms)
    name, shells, spherical = basis_set(words["basis"], folder)
    if missing := sorted({s for s in symbols if s not in shells}):
        raise StudyError(f"basis: {name} has no functions for {', '.join(missing)}.")
    words["basis"] = name
    words.setdefault("multiplicity", "1")
    words.setdefault("functions", "spherical" if spherical else "cartesian")
    words["functions"] = pick(words["functions"], ("spherical", "cartesian"), "functions")
    words.setdefault("cores", "1")
    grid = (99, 590)
    if METHODS[words["method"]][0]:
        words.setdefault("grid", "99 590")
        parts = words["grid"].split()
        if len(parts) != 2 or not all(p.isdecimal() for p in parts):
            raise StudyError("grid: write radial and angular points, for example 99 590.")
        grid = int(parts[0]), int(parts[1])
        if not 50 <= grid[0] <= 300 or grid[1] not in _ANGULAR:
            raise StudyError(
                "grid: use 50 to 300 radial points and "
                f"{', '.join(map(str, _ANGULAR))} angular points."
            )
    elif "grid" in words:
        raise StudyError("grid: Hartree-Fock has no grid. Remove this line.")
    cores = whole(words["cores"], "cores")
    if not 1 <= cores <= 128:
        raise StudyError("cores: use 1 to 128.")
    places = [a.coordinates_nm() for a in molecule.atoms]
    return Electrons(
        symbols=symbols,
        positions=tuple((x / BOHR_NM, y / BOHR_NM, z / BOHR_NM) for x, y, z in places),
        charge=whole(words["charge"], "charge"),
        multiplicity=whole(words["multiplicity"], "multiplicity"),
        method=words["method"],
        basis=name,
        shells={s: shells[s] for s in dict.fromkeys(symbols)},
        spherical=words["functions"] == "spherical",
        grid=grid,
        cores=cores,
        source=molecule.source_sha256 or "coordinates in the study",
    )


def _rows(shell: Shell) -> list[tuple[str, ...]]:
    columns = (shell.exponents, *shell.coefficients)
    return [tuple(f"{x:.15g}" for x in row) for row in zip(*columns, strict=True)]


def _shell_rows(request: Electrons, symbol: str) -> list[str]:
    rows = []
    for shell in request.shells[symbol]:
        rows.append(f"{symbol} {shell.letters}")
        rows += ["  " + " ".join(row) for row in _rows(shell)]
    return rows


def _psi4_basis(request: Electrons) -> list[str]:
    rows = ["spherical" if request.spherical else "cartesian", "****"]
    for symbol in dict.fromkeys(request.symbols):
        rows.append(f"{symbol} 0")
        for shell in request.shells[symbol]:
            table = _rows(shell)
            step = len(shell.letters)
            # This format holds one contraction, so a general contraction is written out.
            for column in range(0, len(shell.coefficients), step):
                kept = [
                    row
                    for row in table
                    if any(float(c) for c in row[1 + column : 1 + column + step])
                ]
                rows.append(f"{shell.letters} {len(kept)} 1.0")
                rows += [
                    "  " + " ".join((row[0], *row[1 + column : 1 + column + step]))
                    for row in kept
                ]
        rows.append("****")
    return rows


# Translation


def limits(request: Electrons, engine: str, task: str = "energy") -> list[str]:
    """Name every word this engine cannot express. An empty list means that it can."""
    found = []
    if engine not in ENGINES:
        return [f"engine: {engine} cannot run {request.method} with {request.basis}."]
    if engine == "NWChem" and request.cores > 1:
        found.append("cores: NWChem runs on one core here. Use PySCF or Psi4.")
    if engine == "NWChem" and task in ("frequencies", "infrared"):
        found.append(
            f"study: NWChem prints forces with six decimals, too few for {task} here. "
            "Use PySCF or Psi4."
        )
    if task == "infrared" and request.charge:
        found.append("charge: infrared intensities need a neutral molecule here.")
    return found


def translate(request: Electrons, engine: str) -> Translation:
    """Write the native input of one engine and say where each word went."""
    engine = pick(engine, ENGINES, "engine")
    if problems := limits(request, engine):
        raise StudyError(" ".join(problems))
    return {"PySCF": _pyscf, "Psi4": _psi4, "NWChem": _nwchem}[engine](request)


def _ledger(request: Electrons, file: str, lines: dict[str, str]) -> tuple[Entry, ...]:
    values = {
        "molecule": f"{len(request.symbols)} nuclei, {request.electrons} electrons",
        "charge": f"{request.charge:+d}" if request.charge else "0",
        "multiplicity": str(request.multiplicity),
        "method": f"{request.method}, {'shared' if request.paired else 'separate'} orbitals",
        "basis": f"{request.basis}, {request.functions} functions",
        "functions": "spherical" if request.spherical else "cartesian",
        "grid": " ".join(map(str, request.grid)),
        "cores": str(request.cores),
    }
    return tuple(Entry(w, values[w], file, line) for w, line in lines.items())


def _centers(request: Electrons) -> list[str]:
    return [
        f"{s} " + " ".join(f"{c:.12f}" for c in xyz)
        for s, xyz in zip(request.symbols, request.positions, strict=True)
    ]


_PYSCF = '''\
"""Written by Kidepolku. Run it with: python input.py"""

import json

import pyscf
from pyscf import dft, gto, lib, scf

# Letter of the shell, then exponent and coefficients in each row.
BASIS = {{
{basis}
}}

lib.num_threads({cores})
mol = gto.Mole()
mol.atom = """
{atoms}
"""
mol.unit = "Bohr"
mol.charge = {charge}
mol.spin = {spin}  # unpaired electrons
mol.basis = {{symbol: gto.basis.parse(text) for symbol, text in BASIS.items()}}
mol.cart = {cartesian}
mol.symmetry = False
mol.verbose = 4
mol.output = "pyscf.log"
mol.build(parse_arg=False, dump_input=False)
{solver}
mf.chkfile = None
mf.conv_tol = 1e-10
mf.conv_tol_grad = 1e-6
mf.max_cycle = 200
energy = mf.kernel()
gradient = mf.nuc_grad_method()
{response}forces = gradient.kernel()
density = mf.make_rdm1()
spin_square = mf.spin_square()[0]
result = dict(
    version=pyscf.__version__,
    converged=bool(mf.converged),
    energy=float(energy),
    nuclear_repulsion=float(mol.energy_nuc()),
    functions=int(mol.nao),
    orbitals=int(mf.mo_coeff.shape[-1]),
    alpha=int(mol.nelec[0]),
    beta=int(mol.nelec[1]),
    spin_square=float(spin_square),
    dipole=[float(x) for x in mf.dip_moment(mol, density, unit="AU", verbose=0)],
    gradient=[[float(x) for x in row] for row in forces],
)
with open("result.json", "x") as out:
    json.dump(result, out, indent=1)
'''


def _pyscf(request: Electrons) -> Translation:
    functional = METHODS[request.method][0]
    letter = "R" if request.paired else "U"
    if functional:
        solver = f'mf = dft.{letter}KS(mol, xc="{functional}")'
        radial, angular = request.grid
        grid = f"mf.grids.atom_grid = ({radial}, {angular})"
        lines = [solver, grid, "mf.grids.prune = None"]
        response = "gradient.grid_response = True\n"
    else:
        solver = f"mf = scf.{letter}HF(mol)"
        grid, lines, response = "", [solver], ""
    text = _PYSCF.format(
        cores=request.cores,
        atoms="\n".join(_centers(request)),
        charge=request.charge,
        spin=request.multiplicity - 1,
        basis="\n".join(
            f'    "{symbol}": """\n' + "\n".join(_shell_rows(request, symbol)) + '\n""",'
            for symbol in dict.fromkeys(request.symbols)
        ),
        cartesian=not request.spherical,
        solver="\n".join(lines),
        response=response,
    )
    ledger = {
        "molecule": 'mol.atom, mol.unit = "Bohr"',
        "charge": f"mol.charge = {request.charge}",
        "multiplicity": f"mol.spin = {request.multiplicity - 1}",
        "method": solver,
        "basis": "mol.basis, every number in BASIS",
        "functions": f"mol.cart = {not request.spherical}",
        **({"grid": grid} if grid else {}),
        "cores": f"lib.num_threads({request.cores})",
    }
    files = {"input.py": text}
    command = ("python", "input.py")
    return Translation("PySCF", files, (command,), _ledger(request, "input.py", ledger))


_PSI4 = """\
# Written by Kidepolku. Run it with: psi4 -i input.dat -o psi4.out -n {cores}
memory 2 GB
molecule mol {{
{charge} {multiplicity}
{atoms}
units bohr
symmetry c1
no_com
no_reorient
}}
basis kidepolku {{
{basis}
}}
set {{
 reference {reference}
 scf_type {integrals}
 ints_tolerance 1e-13
 guess sad
 e_convergence 1e-10
 d_convergence 1e-8
 s_tolerance 1e-9
 maxiter 200
 fail_on_maxiter true
{grid}}}
forces, wfn = gradient('{method}', return_wfn=True)
import json
import numpy
import psi4
S, A, B = (numpy.asarray(m) for m in (wfn.S(), wfn.Da(), wfn.Db()))
half = 0.5 * (wfn.nalpha() - wfn.nbeta())
result = dict(
    version=psi4.__version__,
    converged=True,
    energy=float(wfn.energy()),
    nuclear_repulsion=float(mol.nuclear_repulsion_energy()),
    functions=int(wfn.basisset().nbf()),
    orbitals=int(wfn.nmo()),
    alpha=int(wfn.nalpha()),
    beta=int(wfn.nbeta()),
    spin_square=float(half * (half + 1) + wfn.nbeta() - numpy.trace(A @ S @ B @ S)),
    dipole=[float(x) for x in psi4.variable('SCF DIPOLE')],
    gradient=forces.np.tolist(),
)
with open('result.json', 'x') as out:
    json.dump(result, out, indent=1)
"""


def _psi4(request: Electrons) -> Translation:
    name = METHODS[request.method][1]
    reference = ("r" if request.paired else "u") + ("ks" if request.density else "hf")
    # Conventional integrals. Density fitting would change the energy.
    integrals = "pk" if request.functions <= 200 else "direct"
    radial, angular = request.grid
    grid = (
        f" dft_radial_points {radial}\n dft_spherical_points {angular}\n"
        " dft_pruning_scheme none\n"
        if request.density
        else ""
    )
    text = _PSI4.format(
        cores=request.cores,
        charge=request.charge,
        multiplicity=request.multiplicity,
        atoms="\n".join(_centers(request)),
        basis="\n".join(_psi4_basis(request)),
        reference=reference,
        integrals=integrals,
        grid=grid,
        method=name,
    )
    ledger = {
        "molecule": "molecule mol, units bohr",
        "charge": f"{request.charge} {request.multiplicity}",
        "multiplicity": f"{request.charge} {request.multiplicity}",
        "method": f"gradient('{name}'), reference {reference}, scf_type {integrals}",
        "basis": "basis kidepolku { ... }",
        "functions": _psi4_basis(request)[0],
    }
    if request.density:
        ledger["grid"] = f"dft_radial_points {radial}, dft_spherical_points {angular}"
    command = ("psi4", "-i", "input.dat", "-o", "psi4.out", "-n", str(request.cores))
    ledger["cores"] = " ".join(command)
    entries = _ledger(request, "input.dat", ledger)
    return Translation("Psi4", {"input.dat": text}, (command,), entries)


def _nwchem(request: Electrons) -> Translation:
    unpaired = request.multiplicity - 1
    rows = [
        "# Written by Kidepolku. Run it with: nwchem input.nw",
        "start molecule",
        "memory total 2000 mb",
        "geometry units bohr noautosym nocenter noautoz",
        *(f" {row}" for row in _centers(request)),
        "end",
        f"charge {request.charge}",
        f'basis "ao basis" {"spherical" if request.spherical else "cartesian"}',
        *(
            row
            for symbol in dict.fromkeys(request.symbols)
            for row in _shell_rows(request, symbol)
        ),
        "end",
        "set lindep:tol 1d-9",
    ]
    ledger = {
        "molecule": "geometry units bohr noautosym nocenter noautoz",
        "charge": f"charge {request.charge}",
        "basis": 'basis "ao basis" ... end',
        "functions": f"basis {'spherical' if request.spherical else 'cartesian'}",
    }
    if request.density:
        radial, angular = request.grid
        functional = f"xc {METHODS[request.method][2]}"
        grid = f"grid lebedev {radial} {_ANGULAR[angular]}"
        rows += [
            "dft",
            f" {functional}",
            f" mult {request.multiplicity}",
            f" {grid}",
            " convergence energy 1e-10 density 1e-8 gradient 1e-6",
            " tolerances tight",
            " iterations 200",
            " direct",
            "end",
            "task dft gradient",
        ]
        ledger |= {
            "multiplicity": f"mult {request.multiplicity}",
            "method": functional,
            "grid": grid,
        }
    else:
        kind = "rhf" if request.paired else "uhf"
        rows += [
            "scf",
            f" {kind}",
            f" nopen {unpaired}",
            " thresh 1e-8",
            " tol2e 1e-13",
            " maxiter 200",
            " direct",
            "end",
            "task scf gradient",
        ]
        ledger |= {"multiplicity": f"nopen {unpaired}", "method": f"scf, {kind}"}
    ledger["cores"] = "nwchem input.nw"
    entries = _ledger(request, "input.nw", ledger)
    files = {"input.nw": "\n".join(rows) + "\n"}
    return Translation("NWChem", files, (("nwchem", "input.nw"),), entries)


# Running


@dataclass(frozen=True)
class Point:
    """One verified energy with its gradient, in atomic units."""

    engine: str
    directory: Path
    version: str
    energy: float
    gradient: tuple[Vector, ...]
    spin_square: float
    dipole: Vector | None
    removed: int = 0  # nearly dependent basis functions that the engine left out

    @property
    def largest(self) -> float:
        """Return the largest component of the gradient."""
        return max(abs(c) for row in self.gradient for c in row)


def find(engine: str) -> str:
    """Resolve a local installation without starting a calculation."""
    if engine == "PySCF":
        try:
            import_module("pyscf")
        except ImportError as exc:
            raise FileNotFoundError("Install kidepolku[pyscf] for PySCF.") from exc
        return sys.executable
    path = shutil.which(engine.lower())
    if path is None:
        raise FileNotFoundError(f"{engine} was not found. Install it or activate it.")
    return str(Path(path).absolute())


def _number(text: str) -> float:
    return float(text.upper().replace("D", "E"))


def _read_nwchem(request: Electrons, text: str) -> dict[str, Any]:
    """Take every value from the printed log. Repeated lines must agree."""

    def one(pattern: str, what: str) -> str:
        found = set(re.findall(pattern, text))
        if len(found) != 1:
            raise ValueError(
                f"NWChem printed {len(found)} values for {what}, expected one."
            )
        return str(found.pop())

    if re.search(r"failed to converge|did not converge|not converged", text, re.I):
        raise RuntimeError("NWChem did not converge. Inspect nwchem.log.")
    data: dict[str, Any] = dict(
        version=one(r"\(NWChem\)\s+([0-9][\w.+-]*)", "its version"),
        converged="Total times" in text,
        energy=_number(one(r"(?m)^\s*Total (?:SCF|DFT) energy\s*=\s*(\S+)", "the energy")),
        nuclear_repulsion=_number(
            one(r"Effective nuclear repulsion energy \(a\.u\.\)\s+(\S+)", "the repulsion")
        ),
    )
    if request.density:
        data["functions"] = int(
            one(r"AO basis - number of functions:\s*(\d+)", "functions")
        )
        data["alpha"] = int(one(r"Alpha electrons\s*:\s*(\d+)", "alpha electrons"))
        data["beta"] = int(one(r"Beta electrons\s*:\s*(\d+)", "beta electrons"))
    else:
        data["functions"] = int(one(r"(?m)^\s*functions\s*=\s*(\d+)", "functions"))
        if request.paired:
            data["alpha"] = data["beta"] = int(one(r"closed shells\s*=\s*(\d+)", "shells"))
        else:
            data["alpha"] = int(one(r"alpha electrons\s*=\s*(\d+)", "alpha electrons"))
            data["beta"] = int(one(r"beta\s+electrons\s*=\s*(\d+)", "beta electrons"))
    data["orbitals"] = data["functions"]
    if re.search(r"Found\s+\d+\s+linear dependenc", text):
        raise ValueError("NWChem removed basis functions. Use a smaller basis.")
    data["spin_square"] = 0.0
    if not request.paired:
        found = re.findall(r"(?:<S2>\s*=|S\^2\s*=)\s*(-?[\d.]+)", text)
        if not found:
            raise ValueError("NWChem printed no value of S squared.")
        data["spin_square"] = float(found[-1])
    sections = re.split(r"(?m)^\s*(?:RHF|UHF|DFT) ENERGY GRADIENTS\s*$", text)
    if len(sections) != 2:
        raise ValueError("NWChem printed no single gradient.")
    rows = re.findall(
        r"(?m)^\s*(\d+)\s+([A-Za-z]+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
        sections[1].split("----", 1)[0],
    )
    names = tuple(r[1].capitalize() for r in rows)
    if names != request.symbols:
        raise ValueError("NWChem changed the order of the nuclei.")
    for row, xyz in zip(rows, request.positions, strict=True):
        if any(abs(_number(a) - b) > 2e-6 for a, b in zip(row[2:5], xyz, strict=True)):
            raise ValueError("NWChem moved the nuclei.")
    data["gradient"] = [[_number(x) for x in row[5:8]] for row in rows]
    # The multipole table lists L, the three powers and then the total.
    moments = re.findall(r"(?m)^\s*1\s+([01])\s+([01])\s+([01])\s+(-?\d+\.\d+)", text)
    dipole = [
        float(m[3])
        for axis in (("1", "0", "0"), ("0", "1", "0"), ("0", "0", "1"))
        for m in moments
        if m[:3] == axis
    ]
    data["dipole"] = dipole if len(dipole) == 3 else None
    return data


def verify(request: Electrons, data: dict[str, Any], *, spare: int = 0) -> int:
    """Compare what the engine used with what was asked.

    Return how many nearly dependent basis functions the engine left out. Diffuse functions
    of a large molecule are often so. For one geometry a few do not matter. Along a path the
    number could change and the energy would jump, so 'spare' is zero there.
    """
    expected = dict(
        functions=request.functions,
        alpha=request.alpha,
        beta=request.beta,
    )
    for name, value in expected.items():
        if data.get(name) != value:
            raise ValueError(
                f"Translation refused. The engine used {data.get(name)} {name}, "
                f"the study has {value}."
            )
    removed = request.functions - int(data.get("orbitals") or 0)
    if not 0 <= removed <= spare:
        raise ValueError(
            f"The engine removed {removed} nearly dependent basis functions. "
            "Use a smaller basis."
        )
    difference = float(data["nuclear_repulsion"]) - request.repulsion
    if abs(difference) > 1e-7 * max(1.0, request.repulsion):
        raise ValueError(
            f"Translation refused. The nuclear repulsion differs by {difference:.3g} "
            "hartree, so the geometry or its unit changed."
        )
    rows = data.get("gradient") or []
    numbers = [data["energy"], data["spin_square"], *(c for row in rows for c in row)]
    if (
        data.get("converged") is not True
        or len(rows) != len(request.symbols)
        or any(len(row) != 3 for row in rows)
        or not all(math.isfinite(x) for x in numbers)
    ):
        raise ValueError("The engine returned an incomplete or unconverged result.")
    drift = max(abs(math.fsum(row[i] for row in rows)) for i in range(3))
    if drift > 1e-3:
        raise ValueError(f"The forces do not cancel, {drift:.2g} hartree/bohr is left.")
    return removed


def point(
    request: Electrons,
    engine: str,
    folder: Path,
    stop: Event | None = None,
    *,
    alone: bool = False,
) -> Point:
    """Run one fixed geometry in a new folder and check what the engine reports."""
    translation = translate(request, engine)
    binary = find(engine)
    folder.mkdir(parents=True)
    write(translation, folder)
    if engine == "NWChem":
        _run(engine, [binary, "input.nw"], folder, "nwchem.log", stop)
        log = (folder / "nwchem.log").read_text(encoding="utf-8", errors="replace")
        data = _read_nwchem(request, log)
    else:
        args = list(translation.commands[0][1:])
        _run(engine, [binary, *args], folder, "screen.txt", stop)
        data = json.loads((folder / "result.json").read_text(encoding="utf-8"))
    removed = verify(request, data, spare=request.functions // 100 if alone else 0)
    dipole = data["dipole"] if request.charge == 0 and data["dipole"] else None
    found = Point(
        engine,
        folder,
        str(data["version"]),
        float(data["energy"]),
        tuple((float(x), float(y), float(z)) for x, y, z in data["gradient"]),
        float(data["spin_square"]),
        (float(dipole[0]), float(dipole[1]), float(dipole[2])) if dipole else None,
        removed,
    )
    (folder / "electronic.json").write_text(
        json.dumps(
            dict(
                total_energy_hartree=found.energy,
                gradient_hartree_per_bohr=found.gradient,
                dipole_e_bohr=found.dipole,
                spin_square=found.spin_square,
                centers_bohr=list(zip(request.symbols, request.positions, strict=True)),
            ),
            indent=1,
            allow_nan=False,
        )
        + "\n",
        encoding="utf-8",
    )
    record(
        folder,
        dict(
            engine=engine,
            version=found.version,
            operation="energy and gradient at fixed nuclei",
            request=describe(request),
            verified=dict(
                nuclear_repulsion_hartree=request.repulsion,
                functions=request.functions,
                alpha=request.alpha,
                beta=request.beta,
            ),
            hartree_kJ_mol=HARTREE_KJ_MOL,
            bohr_nm=BOHR_NM,
        ),
        (),
    )
    return found


def describe(request: Electrons) -> dict[str, Any]:
    """Return the full request as plain data."""
    return asdict(request)


@dataclass(frozen=True)
class Relaxed:
    """The first and last geometry of an optimization with their results."""

    directory: Path
    request: Electrons
    start: Point
    end: Point
    evaluations: int


def _tools() -> tuple[Any, Any]:
    try:
        return import_module("numpy"), import_module("scipy.optimize").minimize
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[vibrations] to move the nuclei.") from exc


def relax(
    request: Electrons,
    engine: str,
    folder: Path,
    stop: Event | None = None,
    *,
    fine: bool = False,
    steps: int = 200,
) -> Relaxed:
    """Lower the energy with BFGS until every force component is below the target."""
    np, minimize = _tools()
    if len(request.symbols) < 2:
        raise StudyError("molecule: one atom has no geometry to optimize.")
    target = _FINE_TARGET if fine else FORCE_TARGET
    points: list[tuple[Any, Point]] = []

    def objective(x: Any) -> tuple[float, Any]:
        found = point(request.at(x), engine, folder / f"step-{len(points):03d}", stop)
        points.append((np.array(x), found))
        return found.energy, np.array(found.gradient).ravel()

    # A stretching force constant is near 0.5 hartree/bohr^2, so this first step is short.
    solution = minimize(
        objective,
        np.array(request.positions).ravel(),
        method="BFGS",
        jac=True,
        options=dict(maxiter=steps, gtol=target, norm=np.inf, hess_inv0=1.5 * np.eye(
            3 * len(request.symbols))),
    )  # fmt: skip
    x, end = min(points, key=lambda p: float(np.abs(p[0] - solution.x).max()))
    if end.largest > target:
        raise RuntimeError(
            f"The geometry did not converge. The largest force is {end.largest:.2g} "
            f"hartree/bohr. Inspect {folder}."
        )
    start = points[0][1]
    if end.energy > start.energy + 1e-8:
        raise ValueError("The final energy is above the first one.")
    final = request.at(x)
    rows = [str(len(final.symbols)), f"{request.method} {request.basis} {engine}, angstrom"]
    for symbol, xyz in zip(final.symbols, final.positions, strict=True):
        rows.append(f"{symbol} " + " ".join(f"{10 * BOHR_NM * c:.10f}" for c in xyz))
    (folder / "optimized.xyz").write_text("\n".join(rows) + "\n", encoding="utf-8")
    record(
        folder,
        dict(
            engine=engine,
            version=end.version,
            operation="geometry optimization",
            optimizer=f"Cartesian BFGS, SciPy {version('scipy')}",
            request=describe(request),
            final_positions_bohr=final.positions,
            evaluations=len(points),
            final_step=end.directory.name,
            largest_force_hartree_per_bohr=end.largest,
            target_hartree_per_bohr=target,
        ),
        (),
    )
    return Relaxed(folder, final, start, end, len(points))


@dataclass(frozen=True)
class Modes:
    """Harmonic wavenumbers in cm^-1, imaginary ones negative, and intensities in km/mol."""

    directory: Path
    wavenumbers: tuple[float, ...]
    intensities: tuple[float, ...]
    notes: tuple[str, ...]


def modes(
    relaxed: Relaxed, folder: Path, stop: Event | None = None, *, infrared: bool = False
) -> Modes:
    """Differentiate the gradient at an optimized geometry with 6N displaced points."""
    np, _ = _tools()
    request, engine = relaxed.request, relaxed.end.engine
    if problems := limits(request, engine, "infrared" if infrared else "frequencies"):
        raise StudyError(" ".join(problems))
    x0 = np.array(request.positions).ravel()
    size = len(x0)
    hessian, slopes = np.zeros((size, size)), np.zeros((3, size))
    for i in range(size):
        pair = []
        for sign, word in ((1, "plus"), (-1, "minus")):
            x = x0.copy()
            x[i] += sign * _DISPLACEMENT
            name = f"atom-{i // 3 + 1}-{'xyz'[i % 3]}-{word}"
            pair.append(point(request.at(x), engine, folder / name, stop))
        up, down = pair
        hessian[i] = (np.array(up.gradient) - np.array(down.gradient)).ravel()
        if up.dipole and down.dipole:
            slopes[:, i] = np.array(up.dipole) - np.array(down.dipole)
    hessian /= 2 * _DISPLACEMENT
    slopes /= 2 * _DISPLACEMENT
    masses = np.array([ISOTOPES[s] for s in request.symbols])
    linear, internal = _basis(np, x0.reshape(-1, 3), masses)
    values, asymmetry, translation, vectors = _modes(np, hessian, masses, internal)
    notes = [
        f"most common isotopes, {'linear' if linear else 'nonlinear'} molecule, "
        f"{2 * size} displaced gradients"
    ]
    if any(v < 0 for v in values):
        notes.append("an imaginary mode is present, so this geometry is not a minimum")
    intensities: tuple[float, ...] = ()
    residual = None
    if infrared:
        from .infrared import _project

        found, residual = _project(np, slopes, np.array(vectors))
        intensities = tuple(float(v) for v in found)
    record(
        folder,
        dict(
            engine=engine,
            version=relaxed.end.version,
            operation="harmonic modes from central differences of the gradient",
            request=describe(request),
            displacement_bohr=_DISPLACEMENT,
            masses_g_per_mol=masses.tolist(),
            wavenumbers_cm_inverse=values,
            intensities_km_per_mol=intensities,
            largest_asymmetry_hartree_per_bohr2=asymmetry,
            largest_translation_residual=translation,
            largest_dipole_residual_e=residual,
        ),
        (),
    )
    return Modes(folder, tuple(values), intensities, tuple(notes))
