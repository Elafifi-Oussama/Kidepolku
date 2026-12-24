"""Review a deposited chain before building an isolated, unsolvated protein model."""

from __future__ import annotations

import io
import json
import math
import re
from collections import Counter
from dataclasses import dataclass, field
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ._engine import fresh
from ._prepare_protein import _PARAMETERS, seeded_preparation
from ._protein import _STANDARD
from .bio import PDBSite, PDBStructure
from .bio.complex import brd4_source
from .units import K, Quantity, bar, e, fs, mol_per_liter, nm

if TYPE_CHECKING:
    from .protein_water import ProteinWaterPlan

_LIMIT = 4 * 1024**2
_NOTICE = "Protein only. Heterogens are excluded. Review missing atoms, occupancies, termini and protonation before modelling."
_PH = "OpenMM Modeller rules on the isolated protein. No pKa calculation, ligand field, solvent or dynamics."


def _key(site: PDBSite) -> str:
    return f"{site.residue}:{site.residue_name}:{site.atom_name}"


def _identity(atom: Any) -> str:
    r = atom.residue
    return f"{r.chain.id}:{r.id}:{r.name}:{atom.name}"


def _parse(data: bytes, altloc: str | None) -> tuple[tuple[PDBSite, ...], dict[str, Any]]:
    if len(data) > _LIMIT:
        raise ValueError("Supply one PDB up to 4 MiB.")
    pdb = PDBStructure.from_bytes(data)
    if pdb.alternates:
        if not isinstance(altloc, str):
            raise ValueError("Choose an explicit alternate label for this PDB.")
        choices = pdb.choose_altloc(altloc)
        selected = choices.sites
    elif altloc is not None:
        raise ValueError("This PDB has no alternate sites.")
    else:
        selected = pdb.sites
    sites = tuple(a for a in selected if a._record.startswith(b"ATOM  "))
    if not sites or len(sites) > 2400:
        raise ValueError("Use 1–2,400 protein ATOM sites.")
    chain = sites[0].residue.split(":")[0]
    residues: dict[int, dict[str, PDBSite]] = {}
    serials = set()
    for a in sites:
        row = a._record
        if (
            not re.fullmatch(r"[a-zA-Z0-9]", chain)
            or row[21:22] != chain.encode()
            or row[26:27] != b" "
        ):
            raise ValueError("Use one named chain without insertion codes.")
        if a.residue_name not in _STANDARD or not re.fullmatch(
            "[A-Z][A-Z0-9]{0,3}", a.atom_name
        ):
            raise ValueError(
                "Only standard amino acids and PDB heavy atom names are supported."
            )
        if (
            row[76:78].strip() not in {b"C", b"N", b"O", b"S"}
            or row[76:78].strip().decode() != a.atom_name[0]
        ):
            raise ValueError(
                "Supply heavy protein atoms with explicit matching elements and no existing hydrogens."
            )
        if a.occupancy <= 0:
            raise ValueError("Resolve zero occupancy before preparation.")
        serial = row[6:11].strip()
        if not serial.isdigit() or int(serial) <= 0 or int(serial) in serials:
            raise ValueError("Protein atom serials must be positive and unique.")
        serials.add(int(serial))
        number = int(row[22:26])
        if residues and number not in (
            next(reversed(residues)),
            next(reversed(residues)) + 1,
        ):
            raise ValueError("Residue gap or order change. Missing residues are not built.")
        residues.setdefault(number, {})[a.atom_name] = a
    if not 3 <= len(residues) <= 200:
        raise ValueError("Use a single chain with 3–200 consecutive residues.")
    previous = None
    sequence = []
    for group in residues.values():
        if not {"N", "CA", "C", "O"} <= group.keys():
            raise ValueError(
                "Backbone atoms N, CA, C and O are required. No backbone rebuilding."
            )
        if previous is not None:
            gap = math.dist(
                [c.value for c in previous.position], [c.value for c in group["N"].position]
            )
            if not 0.10 <= gap <= 0.17:
                raise ValueError(
                    "Peptide C–N distance outside 0.10–0.17 nm. Review the chain break."
                )
        previous = group["C"]
        sequence.append(group["CA"].residue_name)
    declared = []
    ended = False
    for line in data.splitlines():
        if line.startswith((b"MODRES", b"SSBOND", b"LINK  ")) or re.match(
            rb"REMARK 465\s+(?:\d+\s+)?[A-Z]{3}\s+\S\s+-?\d", line
        ):
            raise ValueError(
                "Modified residues, explicit links or reported missing residues need separate review."
            )
        if line[:6].strip() == b"TER":
            ended = True
        if line.startswith(b"ATOM  ") and ended:
            raise ValueError("Unexpected chain break after TER.")
        if line.startswith(b"SEQRES") and line[11:12] == chain.encode():
            declared.extend(line[19:70].decode("ascii").split())
    if declared and sequence != declared:
        raise ValueError("SEQRES differs from the observed chain. Resolve all gaps first.")
    if len({tuple(x.value for x in s.position) for s in sites}) != len(sites):
        raise ValueError("Coincident heavy sites. Review the deposited coordinates.")
    excluded = Counter(a.residue_name for a in selected if a._record.startswith(b"HETATM"))
    return sites, dict(
        source_sha256=pdb.source_sha256,
        chain=chain,
        residues=len(residues),
        first_residue=sites[0].residue,
        last_residue=sites[-1].residue,
        heavy_atoms=len(sites),
        sequence_matches=True if declared else None,
        altloc=altloc,
        alternate_sites_discarded=len(pdb.sites) - len(selected),
        heterogen_atoms_excluded=dict(excluded),
        partial_occupancy={_key(a): a.occupancy for a in sites if a.occupancy < 1},
        occupancy_policy="Selected partial sites retained as present. See the input for deposited occupancies.",
        warning=_NOTICE,
    )


def _inspect(
    data: bytes, altloc: str | None
) -> tuple[Any, tuple[PDBSite, ...], dict[str, Any]]:
    sites, report = _parse(data, altloc)
    try:
        mm = import_module("openmm")
        provider = import_module("pdbfixer")
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[openmm] for protein preparation.") from exc
    # Deliberately omit other molecules and crystallographic box records. Feed
    # only already selected standard ATOM rows to the local template provider.
    rows = [(s._record[:16] + b" " + s._record[17:]).rstrip(b"\r\n") for s in sites]
    stream = io.StringIO(b"\n".join(rows).decode("ascii") + "\nEND\n")
    fixer = provider.PDBFixer(
        pdbfile=stream, platform=mm.Platform.getPlatformByName("Reference")
    )
    if [_identity(a) for a in fixer.topology.atoms()] != [_key(s) for s in sites]:
        raise ValueError("PDBFixer changed deposited identities or order.")
    if any(b[0].name == b[1].name == "SG" for b in fixer.topology.bonds()):
        raise ValueError("Possible disulfide. Review the crosslink separately.")
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    if fixer.missingResidues or fixer.nonstandardResidues:
        raise ValueError("Missing or nonstandard residues require separate review.")
    fixer.findMissingAtoms()
    missing = [
        f"{r.chain.id}:{r.id}:{r.name}:{a.name}"
        for r, atoms in fixer.missingAtoms.items()
        for a in atoms
    ]
    missing.extend(
        f"{r.chain.id}:{r.id}:{r.name}:{name}"
        for r, names in fixer.missingTerminals.items()
        for name in names
    )
    report.update(
        missing_atoms=missing, openmm=version("openmm"), pdbfixer=version("pdbfixer")
    )
    return fixer, sites, report


@dataclass(frozen=True)
class PreparedProtein:
    """The isolated PDB, its atom changes and Amber partial charge sum."""

    pdb: bytes = field(repr=False)
    charge: Quantity
    bonds: tuple[tuple[int, int], ...] = field(repr=False)
    provenance: dict[str, Any] = field(repr=False)

    _review_sha256: str = field(default="", repr=False)

    def in_water(
        self,
        *,
        seed: int,
        nvt_steps: int,
        npt_steps: int,
        temperature: Quantity = 300 * K,
        pressure: Quantity = 1 * bar,
        timestep: Quantity = 2 * fs,
        padding: Quantity = 1 * nm,
        salt: Quantity = 0.15 * mol_per_liter,
        ca_restraint: Quantity | None = None,
    ) -> ProteinWaterPlan:
        """Build a reviewable explicit-solvent cell. Only a separate approval runs MD."""
        from .protein_water import build

        return build(
            self,
            seed,
            nvt_steps,
            npt_steps,
            temperature,
            pressure,
            timestep,
            padding,
            salt,
            ca_restraint,
        )

    def save(self, directory: str | Path) -> Path:
        """Write the model and its review into a new or empty directory."""
        path = fresh(directory, "protein")
        (path / "protein.pdb").write_bytes(self.pdb)
        (path / "preparation.json").write_text(
            json.dumps(self.provenance, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        return path


@dataclass(frozen=True)
class ProteinPreparation:
    """A read-only review bound to the exact input and selected alternate sites."""

    _data: bytes = field(repr=False)
    _altloc: str | None
    _snapshot: str = field(repr=False)

    @classmethod
    def from_bytes(cls, data: bytes, *, altloc: str | None = None) -> ProteinPreparation:
        """Plan a preparation from local PDB bytes. No external service is contacted."""
        _, _, review = _inspect(data, altloc)
        return cls(data, altloc, json.dumps(review, sort_keys=True))

    @classmethod
    def open(cls, path: str | Path, *, altloc: str | None = None) -> ProteinPreparation:
        """Review one local PDB before any atoms are added."""
        with Path(path).open("rb") as stream:
            return cls.from_bytes(stream.read(_LIMIT + 1), altloc=altloc)

    @classmethod
    def example(cls, *, altloc: str) -> ProteinPreparation:
        """Inspect the bundled 3MXF sample using an explicit conformer choice."""
        return cls.from_bytes(brd4_source(), altloc=altloc)

    @property
    def review(self) -> dict[str, Any]:
        """Get a fresh copy of the input review for display."""
        return dict(json.loads(self._snapshot))

    @property
    def missing_atoms(self) -> tuple[str, ...]:
        """List missing heavy sites by chain, residue number, residue and atom name."""
        return tuple(self.review["missing_atoms"])

    def prepare(
        self, *, pH: float, seed: int, reviewed: bool = False, rebuild_missing: bool = False
    ) -> PreparedProtein:
        """Apply reviewed changes, then check all original heavy sites and Amber templates."""
        if reviewed is not True:
            raise ValueError(
                "Review the exclusions, occupancies and termini before setting reviewed=True."
            )
        if self.missing_atoms and rebuild_missing is not True:
            raise ValueError(
                "Approve the listed missing atoms explicitly with rebuild_missing=True."
            )
        if type(seed) is not int or not 1 <= seed <= 2147483647:
            raise ValueError("Supply a positive 32-bit integer seed.")
        if isinstance(pH, bool) or not isinstance(pH, (int, float)) or not 6 <= pH <= 8:
            raise ValueError("Supply a pH between 6 and 8 for this limited protocol.")
        fixer, sites, review = _inspect(self._data, self._altloc)
        if review != self.review:
            raise ValueError("The input or preparation provider changed after review.")
        with seeded_preparation(seed):
            return _build(fixer, sites, review, pH, seed)


def _build(
    fixer: Any, sites: tuple[PDBSite, ...], review: dict[str, Any], pH: float, seed: int
) -> PreparedProtein:
    app = import_module("openmm.app")
    mm = import_module("openmm")
    xml = Path(app.__file__ or "").parent / "data" / _PARAMETERS[0]
    ff = app.ForceField(str(xml))
    fixer.addMissingAtoms(seed=seed)
    model = app.Modeller(fixer.topology, fixer.positions)
    variants = model.addHydrogens(forcefield=ff, pH=pH, platform=fixer.platform)
    topology = model.topology
    templates = ff.getMatchingTemplates(topology)
    system = ff.createSystem(topology)
    (nonbonded,) = (f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    charge = math.fsum(
        nonbonded.getParticleParameters(i)[0].value_in_unit(mm.unit.elementary_charge)
        for i in range(nonbonded.getNumParticles())
    )
    if not math.isclose(charge, round(charge), abs_tol=1e-6, rel_tol=0):
        raise ValueError("Amber charge sum is not integral. Review the model.")
    stream = io.StringIO()
    app.PDBFile.writeFile(topology, model.positions, stream, keepIds=True)
    # Omit OpenMM's date stamp. A snapshot hash covers the exported bytes.
    pdb = "".join(
        row
        for row in stream.getvalue().splitlines(keepends=True)
        if not row.startswith("REMARK")
    ).encode("ascii")
    exported = PDBStructure.from_bytes(pdb)
    heavy = {
        _key(a): a.position for a in exported.sites if a._record[76:78].strip() != b"H"
    }
    original = {_key(a): a.position for a in sites}
    if set(heavy) != set(original) | set(review["missing_atoms"]) or any(
        heavy[k] != p for k, p in original.items()
    ):
        raise ValueError(
            "The exported PDB changed an original heavy site or added an unreviewed one."
        )
    report: dict[str, Any] = dict(
        review=review,
        reviewed=True,
        rebuild_missing=bool(review["missing_atoms"]),
        seed=seed,
        pH=float(pH),
        protein_only=True,
        platform="Reference",
        amber_template_sha256=sha256(xml.read_bytes()).hexdigest(),
        force_field=_PARAMETERS[0],
        protonation=_PH,
        added_heavy_atoms=review["missing_atoms"],
        hydrogens_added=len(exported.sites) - len(heavy),
        atoms=len(exported.sites),
        charge_e=round(charge),
        output_sha256=exported.source_sha256,
        variants={
            f"{r.chain.id}:{r.id}:{r.name}": v
            for r, v in zip(topology.residues(), variants, strict=True)
            if v is not None
        },
        templates={
            f"{r.chain.id}:{r.id}:{r.name}": t.name
            for r, t in zip(topology.residues(), templates, strict=True)
        },
        retained_serials={_key(a): int(a._record[6:11]) for a in sites},
        exported_serials={_key(a): int(a._record[6:11]) for a in exported.sites},
    )
    serials = report["exported_serials"]
    bonds = tuple(
        (serials[_identity(i)], serials[_identity(j)]) for i, j in topology.bonds()
    )
    report["bonds_sha256"] = sha256(json.dumps(bonds).encode()).hexdigest()
    digest = sha256(
        json.dumps(report, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    return PreparedProtein(pdb, round(charge) * e, bonds, report, digest)
