"""Review a complete peptide, minimize in explicit water and inspect NVT startup."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ._engine import fresh
from .gromacs import _SELECTION, GROMACS, _processed, _processed_options, _read_xvg
from .lammps.parse import Thermo
from .molecule import magnitude
from .preparation import _parse
from .units import K, MPa, Quantity, kJ_per_mol, nm

_SIDE = {
    "GLY": "",
    "ALA": "CB",
    "SER": "CB OG",
    "VAL": "CB CG1 CG2",
    "THR": "CB OG1 CG2",
    "ILE": "CB CG1 CG2 CD1",
    "LEU": "CB CG CD1 CD2",
    "PRO": "CB CG CD",
    "MET": "CB CG SD CE",
    "ASP": "CB CG OD1 OD2",
    "GLU": "CB CG CD OE1 OE2",
    "ASN": "CB CG OD1 ND2",
    "GLN": "CB CG CD OE1 NE2",
    "LYS": "CB CG CD CE NZ",
    "ARG": "CB CG CD NE CZ NH1 NH2",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
}
_PME = """cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
DispCorr = EnerPres
"""
_MIN = (
    "integrator = steep\nnsteps = 1000\nemtol = 500\nemstep = 0.01\n"
    + _PME
    + "nstenergy = 1\n"
)
_IONS = """integrator = steep
nsteps = 0
cutoff-scheme = Verlet
coulombtype = Cut-off
rcoulomb = 1.0
rvdw = 1.0
"""
_MDRUN = "-nt 1 -nb cpu -pme cpu -reprod"
_WARNING = "Short startup check only. No equilibrium, stability or production inference."
Data = dict[str, Any]


def review(
    engine: GROMACS,
    pdb: bytes,
    padding: Quantity,
    nacl_pairs: int,
    temperature: Quantity,
    steps: int,
    seed: int,
) -> PeptidePlan:
    d, t = magnitude(padding, nm, "Padding"), magnitude(temperature, K, "Temperature")
    if not 1 <= d <= 1.5 or not 273 <= t <= 330:
        raise ValueError("Choose 1–1.5 nm padding and 273–330 K.")
    if type(nacl_pairs) is not int or not 0 <= nacl_pairs <= 5:
        raise ValueError("Choose 0–5 whole NaCl pairs in addition to counterions.")
    if type(steps) is not int or not 50 <= steps <= 500 or steps % 10:
        raise ValueError("Choose 50–500 steps in multiples of ten.")
    if type(seed) is not int or not 1 <= seed <= 900000000:
        raise ValueError("Choose a positive integer seed up to 900000000.")
    if not isinstance(pdb, bytes) or len(pdb) > 131072 or not pdb.isascii():
        raise ValueError("Supply ASCII PDB bytes up to 128 KiB.")
    sites, info = _parse(pdb, None)
    if (
        info["partial_occupancy"]
        or info["heterogen_atoms_excluded"]
        or any(line.startswith((b"CONECT", b"HETATM")) for line in pdb.splitlines())
    ):
        raise ValueError(
            "Resolve partial occupancies and remove heterogens and CONECT records first."
        )
    if info["residues"] > 60 or len(sites) > 600:
        raise ValueError("Use 3–60 residues and at most 600 heavy sites.")
    residues: dict[str, str] = {}
    groups: dict[str, set[str]] = {}
    for site in sites:
        if site._record[78:80].strip():
            raise ValueError("Explicit PDB atom charges require separate review.")
        if site.residue_name not in _SIDE:
            raise ValueError("CYS and HIS need separate bonding or protonation decisions.")
        if residues.setdefault(
            site.residue, site.residue_name
        ) != site.residue_name or site.atom_name in groups.setdefault(site.residue, set()):
            raise ValueError("Ambiguous peptide residue or atom identity.")
        groups[site.residue].add(site.atom_name)
    for key, name in residues.items():
        required = {"N", "CA", "C", "O", *_SIDE[name].split()}
        if key == sites[-1].residue:
            required.add("OXT")
        if required != groups[key]:
            raise ValueError(
                f"{key} {name} requires complete heavy atoms, including final OXT. Check {sorted(required ^ groups[key])}."
            )
    positions = [tuple(x.value for x in a.position) for a in sites]
    if (
        max(math.dist(a, b) for i, a in enumerate(positions) for b in positions[:i]) + 2 * d
        > 5.6
    ):
        raise ValueError("Peptide span plus twice the padding must fit within 5.6 nm.")
    sequence = tuple(residues.values())
    charge = sum({"LYS": 1, "ARG": 1, "ASP": -1, "GLU": -1}.get(r, 0) for r in sequence)
    chain = "".join(s._record[:78].decode().rstrip() + "\n" for s in sites) + "END\n"
    return PeptidePlan(
        engine,
        info["source_sha256"],
        chain,
        sequence,
        len(sites),
        charge,
        d,
        nacl_pairs,
        t,
        steps,
        seed,
    )


@dataclass(frozen=True)
class PeptidePlan:
    """Fixed charged termini, one cubic cell and an explicit ion count."""

    engine: GROMACS
    source_sha256: str
    chain: str
    residues: tuple[str, ...]
    heavy_atoms: int
    charge_e: int
    padding_nm: float
    nacl_pairs: int
    temperature_K: float
    steps: int
    seed: int

    @property
    def sodium(self) -> int:
        return self.nacl_pairs + max(0, -self.charge_e)

    @property
    def chloride(self) -> int:
        return self.nacl_pairs + max(0, self.charge_e)

    @property
    def settings(self) -> Data:
        return dict(
            source_sha256=self.source_sha256,
            sequence="–".join(self.residues),
            heavy_atoms=self.heavy_atoms,
            charge_e=self.charge_e,
            padding_nm=self.padding_nm,
            nacl_pairs=self.nacl_pairs,
            sodium=self.sodium,
            chloride=self.chloride,
            temperature_K=self.temperature_K,
            seed=self.seed,
            steps=self.steps,
            dt_ps=0.001,
            force_field="amber99sb-ildn",
            water="TIP3P",
            box="cubic",
            assumptions="Charged termini, Lys/Arg positive, Asp/Glu negative. No pKa prediction.",
            warning=_WARNING,
        )

    @property
    def files(self) -> dict[str, str]:
        nvt = f"""integrator = md
dt = 0.001
nsteps = {self.steps}
{_PME}constraints = h-bonds
tcoupl = V-rescale
tc-grps = System
tau-t = 0.5
ref-t = {self.temperature_K}
pcoupl = no
gen-vel = yes
gen-temp = {self.temperature_K}
gen-seed = {self.seed}
ld-seed = {self.seed}
nstenergy = 1
nstcalcenergy = 1
nstlog = 10
nstxout-compressed = 10
"""
        files = {"chain.pdb": self.chain, "min.mdp": _MIN, "nvt.mdp": nvt}
        if self.sodium or self.chloride:
            files["ions.mdp"] = _IONS
        return files

    @property
    def commands(self) -> dict[str, str]:
        commands = {
            "pdb": "pdb2gmx -f chain.pdb -o peptide.gro -p peptide.top -i posre.itp -ff amber99sb-ildn -water tip3p -noignh -norenum",
            "box": f"editconf -f peptide.gro -o box.gro -c -bt cubic -d {self.padding_nm}",
            "wet": "solvate -cp box.gro -cs spc216.gro -p wet.top -o wet.gro",
        }
        if self.sodium or self.chloride:
            commands.update(
                iprep="grompp -f ions.mdp -c wet.gro -p wet.top -o ions.tpr -po prep.mdp",
                ion=f"genion -s ions.tpr -o system.gro -p system.top -pname NA -nname CL -np {self.sodium} -nn {self.chloride} -seed {self.seed}",
            )
        commands.update(
            minimize="grompp -f min.mdp -c system.gro -p system.top -o min.tpr -po min-processed.mdp -pp expanded.top",
            min=f"mdrun -deffnm min {_MDRUN}",
            grompp="grompp -f nvt.mdp -c min.gro -p system.top -o nvt.tpr -po mdout.mdp -pp nvt-expanded.top",
            nvt=f"mdrun -deffnm nvt {_MDRUN}",
            energy="energy -f nvt.edr -o nvt.xvg -dp -xvg xmgrace",
        )
        return commands

    @property
    def inputs(self) -> Data:
        return dict(
            settings=self.settings,
            files=self.files,
            commands=self.commands,
            stdin={
                "energy": _SELECTION,
                **({"ion": "SOL\n"} if self.sodium or self.chloride else {}),
            },
            copies={
                "wet.top": "peptide.top",
                "system.top": "wet.top",
                **({} if self.sodium or self.chloride else {"system.gro": "wet.gro"}),
            },
        )

    def minimize(self, *, reviewed: bool) -> MinimizedPeptide:
        """Build and minimize only. A second decision is required for dynamics."""
        if reviewed is not True:
            raise ValueError(
                "Review the chain, protonation, ions and settings before building."
            )
        binary = _binary(self.engine)
        folder = fresh(self.engine.directory, "gromacs-peptide")
        _save(folder / "plan.json", self.inputs)
        for name, content in self.files.items():
            (folder / name).write_text(content, encoding="ascii", newline="\n")
        for stage in self.commands:
            if stage == "grompp":
                break
            if stage == "wet":
                shutil.copyfile(folder / "peptide.top", folder / "wet.top")
            if stage in ("ion", "minimize") and not (folder / "system.top").exists():
                shutil.copyfile(folder / "wet.top", folder / "system.top")
                if stage == "minimize":
                    shutil.copyfile(folder / "wet.gro", folder / "system.gro")
            _execute(binary, folder, self, stage)
            if stage == "box":
                _cell(folder / "box.gro")
            if stage == "iprep":
                _processed_options(folder / "prep.mdp", _options(_IONS))
            if stage == "minimize":
                _processed_options(folder / "min-processed.mdp", _options(_MIN))
                composition = _validate_system(folder, self)
        result = _minimum(folder / "min.log")
        if _gro(folder / "min.gro") != _gro(folder / "system.gro"):
            raise ValueError("Minimization changed atom identities or box.")
        report = dict(
            settings=self.settings,
            **composition,
            **result,
            binary_sha256=_hash(binary),
            files_sha256=_inventory(folder),
        )
        _save(folder / "minimized.json", report)
        return MinimizedPeptide(self, folder, _hash(folder / "minimized.json"))


def _options(mdp: str) -> dict[str, str]:
    return {
        key.lower(): value
        for key, value in (line.split(" = ") for line in mdp.splitlines())
    }


def _binary(engine: GROMACS) -> Path:
    found = shutil.which(engine.executable)
    if not found:
        raise ValueError(
            "Install GROMACS with gmx on PATH and restart Studio. Preview needs no engine."
        )
    return Path(found).absolute()


def _hash(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _inventory(folder: Path) -> dict[str, str]:
    return {f.name: _hash(f) for f in sorted(folder.iterdir()) if f.is_file()}


def _save(path: Path, data: Data) -> None:
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _execute(binary: Path, folder: Path, plan: PeptidePlan, stage: str) -> None:
    args = plan.commands[stage].split()
    with (folder / f"{stage}.txt").open("wb") as log:
        try:
            process = subprocess.run(
                [str(binary), *args],
                input=plan.inputs["stdin"].get(stage, "").encode(),
                cwd=folder,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=120,
                check=False,
                env=dict(os.environ, GMX_MAXBACKUP="-1", OMP_NUM_THREADS="1"),
            )
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(f"gmx {args[0]} timed out. Inspect {stage}.txt.") from exc
    if process.returncode:
        raise RuntimeError(
            f"gmx {args[0]} stopped (exit {process.returncode}). Inspect {stage}.txt. Check thread-MPI, amber99sb-ildn.ff and spc216.gro."
        )


def _cell(path: Path) -> float:
    box = [float(x) for x in path.read_text().splitlines()[-1].split()]
    if len(box) != 3 or len(set(box)) != 1 or not 2.0 < box[0] <= 6.0:
        raise ValueError("Expected a cubic peptide box over 2 nm and at most 6 nm.")
    return box[0]


def _gro(path: Path) -> tuple[list[tuple[str, str]], float]:
    lines = path.read_text().splitlines()
    atoms = lines[2:-1]
    if len(atoms) != int(lines[1]) or not all(
        len(row) >= 44
        and int(row[15:20]) == index
        and all(math.isfinite(float(row[i : i + 8])) for i in (20, 28, 36))
        for index, row in enumerate(atoms, 1)
    ):
        raise ValueError("Incomplete GRO coordinates.")
    return [(line[5:10].strip(), line[10:15].strip()) for line in atoms], _cell(path)


def _heavy_map(folder: Path, plan: PeptidePlan, count: int) -> list[Data]:
    """Match original positions before centering. Terminal oxygens can swap names."""
    peptide = (folder / "peptide.gro").read_text().splitlines()[2:-1]
    if len(peptide) != count:
        raise ValueError("Peptide coordinate count changed.")
    ids = [row[:20] for row in peptide]
    for name in ("box.gro", "wet.gro", "system.gro"):
        if [
            row[:20] for row in (folder / name).read_text().splitlines()[2 : 2 + count]
        ] != ids:
            raise ValueError(f"Peptide atom order changed in {name}.")
    mapping = []
    sites, _ = _parse(plan.chain.encode("ascii"), None)
    used: set[int] = set()
    for atom in sites:
        # GROMACS rounds to 0.001 nm per coordinate in this writer.
        matches = [
            row
            for row in peptide
            if int(row[:5]) == int(atom._record[22:26])
            and row[5:10].strip() == atom.residue_name
            and row[10:15].strip().startswith(atom.atom_name[0])
            and all(
                abs(float(row[i : i + 8]) - x.value) <= 0.000501
                for i, x in zip((20, 28, 36), atom.position, strict=True)
            )
        ]
        if len(matches) != 1 or int(matches[0][15:20]) in used:
            raise ValueError(
                f"Missing or ambiguous GRO match for {atom.residue} {atom.atom_name}."
            )
        row = matches[0]
        index = int(row[15:20])
        used.add(index)
        mapping.append(
            dict(
                residue=atom.residue,
                pdb_serial=int(atom._record[6:11]),
                pdb_atom=atom.atom_name,
                gro_id=index,
                gro_atom=row[10:15].strip(),
            )
        )
    return mapping


def _topology(path: Path) -> tuple[dict[str, list[tuple[str, str, float]]], dict[str, int]]:
    """Read only the molecule, charge and count ledger from grompp -pp."""
    types: dict[str, list[tuple[str, str, float]]] = {}
    counts: dict[str, int] = {}
    section = current = ""
    for line in path.read_text().splitlines():
        content = line.partition(";")[0].strip()
        if not content:
            continue
        if content.startswith("["):
            section = content.strip("[] ")
            continue
        cols = content.split()
        if section == "moleculetype":
            current = cols[0]
            if current in types:
                raise ValueError("Duplicate processed molecule definition.")
            types[current] = []
        elif section == "atoms":
            if not current or len(cols) < 7:
                raise ValueError("Incomplete processed atom definition.")
            types[current].append((cols[3], cols[4], float(cols[6])))
        elif section == "molecules":
            if (
                len(cols) != 2
                or cols[0] not in types
                or cols[0] in counts
                or int(cols[1]) <= 0
            ):
                raise ValueError("Unexpected processed molecule counts.")
            counts[cols[0]] = int(cols[1])
    return types, counts


def _validate_system(folder: Path, plan: PeptidePlan) -> Data:
    types, counts = _topology(folder / "expanded.top")
    protein = next(iter(counts), "")
    waters = counts.get("SOL", 0)
    if (
        not protein.startswith("Protein")
        or counts[protein] != 1
        or not waters
        or counts.get("NA", 0) != plan.sodium
        or counts.get("CL", 0) != plan.chloride
        or counts.keys() - {protein, "SOL", "NA", "CL"}
    ):
        raise ValueError("Unexpected peptide, solvent or ion counts.")
    for typ, charges in (("SOL", [-0.834, 0.417, 0.417]), ("NA", [1.0]), ("CL", [-1.0])):
        if typ in counts and [q for _, _, q in types[typ]] != charges:
            raise ValueError("Unexpected TIP3P or ion charges.")
    charge = math.fsum(q for _, _, q in types[protein])
    if not math.isclose(charge + plan.sodium - plan.chloride, 0, abs_tol=1e-4):
        raise ValueError("Expanded topology charge disagrees with the neutralization plan.")
    peptide = [(r, a) for r, a, _ in types[protein]]
    if tuple(r for r, a in peptide if a == "CA") != plan.residues:
        raise ValueError("Processed sequence does not match the reviewed peptide.")
    hydrogen = sum(a.startswith("H") for _, a in peptide)
    if not hydrogen or len(peptide) - hydrogen != plan.heavy_atoms:
        raise ValueError("Unexpected hydrogen or heavy-atom count.")
    wet, box = _gro(folder / "wet.gro")
    system, edge = _gro(folder / "system.gro")
    water = [(r, a) for r, a, _ in types["SOL"]]
    if (
        box != edge
        or box != _cell(folder / "box.gro")
        or wet != peptide + water * (waters + plan.sodium + plan.chloride)
        or system
        != [(r, a) for m, n in counts.items() for _ in range(n) for r, a, _ in types[m]]
    ):
        raise ValueError(
            "GRO atom identities, box or water replacements disagree with topology."
        )
    constraints = hydrogen + 3 * waters
    return dict(
        box_nm=box,
        peptide_atoms=len(peptide),
        heavy_atom_map=_heavy_map(folder, plan, len(peptide)),
        hydrogens=hydrogen,
        initial_waters=waters + plan.sodium + plan.chloride,
        waters=waters,
        system_atoms=len(system),
        system_charge_e=round(charge) + plan.sodium - plan.chloride,
        constraints=constraints,
        dof=3 * len(system) - 3 - constraints,
    )


def _finished(path: Path) -> tuple[str, str]:
    log = path.read_text(errors="replace")
    version = re.search(r"(?m)^GROMACS version:\s*(\S+)", log)
    if (
        not version
        or "Finished mdrun" not in log
        or re.search(r"LINCS WARNING|SETTLE WARNING|could not be settled", log, re.I)
    ):
        raise ValueError(f"Missing completion or constraint failure in {path.name}.")
    return log, version[1]


def _minimum(path: Path) -> Data:
    log, version = _finished(path)
    converged = re.search(r"Steepest Descents converged to Fmax < 500 in (\d+) steps", log)
    energy = re.search(r"Potential Energy\s*=\s*(\S+)", log)
    force = re.search(r"Maximum force\s*=\s*(\S+)", log)
    if (
        not converged
        or not energy
        or not force
        or not math.isfinite(float(energy[1]))
        or not 0 <= float(force[1]) < 500
    ):
        raise ValueError(
            "No verified minimum below 500 kJ/mol/nm. NVT blocked. Inspect min.log."
        )
    return dict(
        gromacs=version,
        iterations=int(converged[1]),
        energy_kJ_mol=float(energy[1]),
        max_force_kJ_mol_nm=float(force[1]),
    )


@dataclass(frozen=True)
class PeptideRun:
    """Instantaneous startup samples including step zero."""

    directory: Path
    thermo: tuple[Thermo, ...]
    report: Data


@dataclass(frozen=True)
class MinimizedPeptide:
    """Bind the second review to the actual local output files."""

    plan: PeptidePlan
    directory: Path
    digest: str

    @property
    def report(self) -> Data:
        path = self.directory / "minimized.json"
        if _hash(path) != self.digest:
            raise ValueError("The minimized report changed. Rebuild before NVT.")
        report: Data = json.loads(path.read_text(encoding="utf-8"))
        return report

    def start_nvt(self, *, reviewed: bool) -> PeptideRun:
        """Run one CPU startup from the inspected minimum, without pooling samples."""
        if reviewed is not True:
            raise ValueError("Review minimization before starting NVT.")
        plan, folder, report = self.plan, self.directory, self.report
        binary = _binary(plan.engine)
        if (
            _inventory(folder) != {**report["files_sha256"], "minimized.json": self.digest}
            or _hash(binary) != report["binary_sha256"]
            or plan.settings != report["settings"]
        ):
            raise ValueError(
                "Files or engine changed, or startup already attempted. Rebuild before NVT."
            )
        _execute(binary, folder, plan, "grompp")
        _processed(folder, _options(plan.files["nvt.mdp"]), report["dof"])
        if _hash(folder / "nvt-expanded.top") != _hash(folder / "expanded.top"):
            raise ValueError("Processed topology changed between minimization and NVT.")
        _execute(binary, folder, plan, "nvt")
        if _finished(folder / "nvt.log")[1] != report["gromacs"] or _gro(
            folder / "nvt.gro"
        ) != _gro(folder / "min.gro"):
            raise ValueError("GROMACS version, atom identities or box changed during NVT.")
        _execute(binary, folder, plan, "energy")
        thermo = tuple(
            _read_xvg(
                folder / "nvt.xvg",
                plan.steps,
                0.001,
                report["system_atoms"],
                constraints=report["constraints"],
            )
        )
        rows = [
            (
                s.step,
                s.step * 0.001,
                s.temperature.to(K).value,
                s.pressure.to(MPa).value,
                s.potential_energy.to(kJ_per_mol).value,
                s.kinetic_energy.to(kJ_per_mol).value,
                s.total_energy.to(kJ_per_mol).value,
            )
            for s in thermo
        ]
        csv = "step,time_ps,temperature_K,pressure_MPa,potential_kJ_mol,kinetic_kJ_mol,total_kJ_mol\n"
        csv += "".join(",".join(map(str, row)) + "\n" for row in rows)
        (folder / "startup.csv").write_text(csv, encoding="ascii")
        report.update(
            files_sha256=_inventory(folder), samples=len(rows), duration_ps=rows[-1][1]
        )
        _save(folder / "startup.json", report)
        return PeptideRun(folder, thermo, report)
