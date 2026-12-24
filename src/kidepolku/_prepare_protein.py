"""Conservative, explicit preparation of the deposited 1UBQ chain for OpenMM."""

from __future__ import annotations

import random
import threading
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from typing import Any

from .bio import Protein

_PARAMETERS = ("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")


_PREPARATION = threading.Lock()


@contextmanager
def seeded_preparation(seed: int) -> Iterator[None]:
    """Serialize the OpenMM Modeller random stream across both preparation paths."""
    with _PREPARATION:
        state = random.getstate()
        try:
            random.seed(seed)
            yield
        finally:
            random.setstate(state)


def validate_source(protein: Protein) -> None:
    """Reject unsupported inputs before loading an engine or changing coordinates."""
    if not isinstance(protein, Protein):
        raise ValueError("Fetch the source with Protein.from_rcsb('1UBQ').")
    info = protein.inspect()
    if (
        info.identifier != "1UBQ"
        or len(protein.assets) != 1
        or protein.assets[0].source != "RCSB PDB"
        or protein.assets[0].url != "https://files.rcsb.org/download/1UBQ.pdb"
    ):
        raise ValueError("This protocol supports only Protein.from_rcsb('1UBQ').")
    asset = protein.assets[0]
    if sha256(asset.data).hexdigest() != asset.sha256:
        raise ValueError("The protein SHA-256 does not match the cached response.")
    if info.chains != ("A",) or info.missing_residues:
        raise ValueError("Expected one chain A with no reported missing residues.")
    lines = asset.data.decode("ascii").splitlines()
    if not lines or lines[0][62:66] != "1UBQ":
        raise ValueError("Expected the 1UBQ PDB header.")
    sequence = []
    observed: dict[int, str] = {}
    seen: set[tuple[int, str]] = set()
    terminated = False
    for line in lines:
        if line.startswith("TER   "):
            terminated = True
        if line.startswith(("MODEL ", "MODRES", "SSBOND", "LINK  ")):
            raise ValueError("Multiple models or modified residues need separate review.")
        if line.startswith("SEQRES"):
            sequence.extend(line[19:70].split())
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[16:17] != " ":
            raise ValueError("Resolve alternate locations before preparing this structure.")
        name = line[17:20]
        if line.startswith("HETATM"):
            if name != "HOH":
                raise ValueError(f"Unsupported heterogen {name}. Review its identity.")
            continue
        if terminated:
            raise ValueError("Unexpected chain break before the final residue.")
        if line[21:22] != "A" or line[26:27] != " ":
            raise ValueError("Only chain A without insertion codes is supported.")
        index = int(line[22:26])
        atom = line[12:16].strip()
        if (index, atom) in seen or name != observed.setdefault(index, name):
            raise ValueError("Resolve duplicate atoms or ambiguous residue identities.")
        if line[76:78].strip() not in {"C", "N", "O", "S"}:
            raise ValueError("Expected a heavy-atom protein without existing hydrogens.")
        if not 0 < float(line[54:60]) <= 1:
            raise ValueError("Resolve invalid atomic occupancy.")
        seen.add((index, atom))
    if (
        len(sequence) != 76
        or list(observed) != list(range(1, 77))
        or list(observed.values()) != sequence
        or any((i, "CA") not in seen for i in observed)
    ):
        raise ValueError("Expected complete SEQRES and C-alpha coverage of A1–76.")


def prepare(
    protein: Protein, directory: Path, seed: int, platform: Any
) -> tuple[Any, Any, dict[str, Any]]:
    """Build solvent and record changes. The caller seeds Modeller's random stream."""
    validate_source(protein)
    asset = protein.assets[0]
    source = directory / "input.pdb"
    source.write_bytes(asset.data)
    app = import_module("openmm.app")
    unit = import_module("openmm.unit")
    fixer = import_module("pdbfixer").PDBFixer(filename=str(source), platform=platform)
    deposited_waters = sum(r.name == "HOH" for r in fixer.topology.residues())
    fixer.removeHeterogens(keepWater=False)
    if fixer.topology.getNumChains() != 1 or fixer.topology.getNumResidues() != 76:
        raise ValueError("Review chain breaks or residues dropped during import.")
    fixer.findMissingResidues()
    if fixer.missingResidues:
        raise ValueError("PDBFixer detected missing residues. Review the sequence.")
    fixer.findNonstandardResidues()
    if fixer.nonstandardResidues:
        raise ValueError("Nonstandard residues require explicit modelling decisions.")
    fixer.findMissingAtoms()
    missing = [
        f"A:{r.id}:{a.name}" for r, atoms in fixer.missingAtoms.items() for a in atoms
    ]
    missing.extend(
        f"A:{r.id}:{name}" for r, names in fixer.missingTerminals.items() for name in names
    )
    fixer.addMissingAtoms(seed=seed)
    if app.__file__ is None:
        raise RuntimeError("Cannot locate the OpenMM packaged force fields.")
    data = Path(app.__file__).parent / "data"
    ff = app.ForceField(*(str(data / name) for name in _PARAMETERS))
    model = app.Modeller(fixer.topology, fixer.positions)
    heavy = model.topology.getNumAtoms()
    variants = model.addHydrogens(forcefield=ff, pH=7.0, platform=platform)
    hydrogens = model.topology.getNumAtoms() - heavy
    selected = {
        f"A:{r.id}:{r.name}": variant
        for r, variant in zip(model.topology.residues(), variants, strict=True)
        if variant is not None
    }
    model.addSolvent(
        ff,
        model="tip3p",
        padding=1.0 * unit.nanometer,
        boxShape="cube",
        positiveIon="Na+",
        negativeIon="Cl-",
        ionicStrength=0.15 * unit.molar,
        neutralize=True,
    )
    counts = Counter(r.name for r in model.topology.residues())
    with (directory / "solvated.pdb").open("w", encoding="ascii") as output:
        app.PDBFile.writeFile(model.topology, model.positions, output)
    return (
        model,
        ff,
        {
            "identifier": protein.inspect().identifier,
            "source": asset.source,
            "sha256": asset.sha256,
            "url": asset.url,
            "citation": asset.citation,
            "version": asset.version,
            "fetched_at": asset.fetched_at,
            "parameter_sha256": {
                name: sha256((data / name).read_bytes()).hexdigest() for name in _PARAMETERS
            },
            "chain": "A",
            "partial_occupancy_atoms": {
                f"A:{int(line[22:26])}:{line[12:16].strip()}": float(line[54:60])
                for line in asset.data.decode("ascii").splitlines()
                if line.startswith("ATOM  ") and float(line[54:60]) < 1
            },
            "occupancy_assumption": "Retain each deposited site as one fully present atom.",
            "deposited_waters_removed": deposited_waters,
            "missing_residues": [],
            "heavy_atoms_added": missing,
            "hydrogens_added": hydrogens,
            "pH": 7.0,
            "protonation": "OpenMM Modeller defaults at fixed pH, no pKa calculation.",
            "selected_variants": selected,
            "box_shape": "cube",
            "padding_nm": 1.0,
            "water_model": "TIP3P",
            "neutralize": True,
            "added_salt_target_mol_per_L": 0.15,
            "waters": counts["HOH"],
            "sodium_ions": counts["NA"],
            "chloride_ions": counts["CL"],
            "total_atoms": model.topology.getNumAtoms(),
        },
    )
