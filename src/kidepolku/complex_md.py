"""From an explicitly selected Vina pose to a short, solvated OpenMM trajectory."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from typing import Any

from . import _ambertools, _pdbqt
from ._engine import fresh
from .bio._graph import chemistry
from .docking import _structure
from .molecule import Atom, Bond, Molecule
from .units import Quantity, angstrom, bar

Data = dict[str, Any]
_BCC = "8295c6ebfd78a7d9e5478b8f57008b09fb075b23b934296efc595947d1f9ebc7"
_LIMIT = "Short NVT startup including relaxation transients. No equilibration, binding, residence time or stability claim."


def _digest(raw: bytes) -> str:
    return sha256(raw).hexdigest()


def _reference(sdf: bytes) -> Data | None:
    raw = (Path(__file__).parent / "data" / "JQ1-bcc.json").read_bytes()
    if _digest(raw) != _BCC:
        raise ValueError("JQ1 AM1-BCC reference failed its integrity check.")
    record: Data = json.loads(raw)
    return record if record["hashes"]["solute.sdf"] == _digest(sdf) else None


def _charges(original: Any, record: Data | None, out: Path) -> list[float]:
    if record is not None:
        return [v + record["uniform_offset_e"] for v in record["raw_e"]]
    model = Molecule(
        [
            Atom(a.GetSymbol(), [v * angstrom for v in xyz])
            for a, xyz in zip(
                original.GetAtoms(), original.GetConformer().GetPositions(), strict=True
            )
        ],
        [Bond(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in original.GetBonds()],
    )
    return _ambertools.assign(original, model, out / "ambertools", preserve_orders=True)


def _place(original: Any, points: list[_pdbqt.Point]) -> Any:
    """Restore H from the reviewed graph, minimizing H only with heavy positions fixed."""
    chem = chemistry()
    heavy = chem.RemoveHs(original)
    if heavy.GetNumAtoms() != len(points) or heavy.GetNumAtoms() < 2:
        raise ValueError("Wrong number of docked heavy sites.")
    for i, point in enumerate(points):
        heavy.GetConformer().SetAtomPosition(i, point)
    mol = chem.AddHs(heavy, addCoords=True)

    def mapped(graph: Any) -> str:
        copy = chem.Mol(graph)
        for i, a in enumerate(copy.GetAtoms(), 1):
            a.SetAtomMapNum(i)
        return str(chem.MolToSmiles(copy))

    if mapped(original) != mapped(mol):
        raise ValueError("Hydrogen placement changed the ordered ligand graph.")
    helpers = import_module("rdkit.Chem.rdForceFieldHelpers")
    ff = helpers.MMFFGetMoleculeForceField(
        mol, helpers.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    )
    for i in range(len(points)):
        ff.AddFixedPoint(i)
    if ff.Minimize(maxIts=500) != 0:
        raise ValueError("Hydrogen-only minimization did not converge.")
    if any(
        math.dist(mol.GetConformer().GetAtomPosition(i), p) > 1e-8
        for i, p in enumerate(points)
    ):
        raise ValueError("Placement moved a docked heavy atom.")
    probe = chem.Mol(mol)
    chem.RemoveStereochemistry(probe)
    chem.AssignStereochemistryFrom3D(probe, replaceExistingTags=True)
    if chem.MolToSmiles(chem.RemoveHs(probe)) != chem.MolToSmiles(chem.RemoveHs(original)):
        raise ValueError("Docked ligand stereochemistry changed.")
    return mol


def _inputs(folder: Path, pose: int) -> tuple[Data, bytes, bytes, list[_pdbqt.Point]]:
    if type(pose) is not int or not 1 <= pose <= 5:
        raise ValueError("Select an available one-based pose rank.")
    raw = (folder / "docking.json").read_bytes()
    info = json.loads(raw)
    if info.get("reviewed") is not True or pose > len(info["poses"]):
        raise ValueError("Require a reviewed run with the selected pose.")

    def read(name: str) -> bytes:
        path = folder / name
        if path.is_symlink() or not path.is_file() or path.stat().st_size > 4 * 1024**2:
            raise ValueError(f"Missing or invalid docking artifact {name}.")
        data = path.read_bytes()
        if info["sha256"].get(name) != _digest(data):
            raise ValueError(f"Docking hash mismatch for {name}.")
        return data

    pdb = read("protein.pdb")
    read("receptor.pdbqt")
    if json.loads(read("search.json")) != info["search"]:
        raise ValueError("Docking settings differ from the run record.")
    sdf = read("ligand.sdf")
    if _digest(pdb) != info["receptor"]["output_sha256"]:
        raise ValueError("Prepared receptor and docking record differ.")
    original = chemistry().MolFromMolBlock(sdf, removeHs=False)
    if (
        original is None
        or original.GetNumAtoms() > 64
        or not original.GetConformer().Is3D()
    ):
        raise ValueError("Require the prepared 3D ligand SDF.")
    projected = _pdbqt.poses(
        read("poses.pdbqt").decode(),
        read("ligand.pdbqt").decode(),
        json.loads(read("energies.json")),
        original.GetNumHeavyAtoms(),
    )
    if len(projected) != len(info["poses"]):
        raise ValueError("Inconsistent Vina pose count.")
    score, points = projected[pose - 1]
    row = info["poses"][pose - 1]
    expected, model = _structure(
        pdb.decode(), chemistry().RemoveHs(original), points, info["review"]["control"]
    )
    if (
        expected != read(f"pose-{pose}.pdb")
        or row["rank"] != pose
        or score != row["score_kcal_per_mol"]
    ):
        raise ValueError("Selected pose and Vina coordinates or score differ.")
    record = _reference(sdf)
    ligand_q = chemistry().GetFormalCharge(original)
    if ligand_q not in (-1, 0, 1):
        raise ValueError("Unsupported ligand charge.")
    return (
        dict(
            pose=pose,
            score_kcal_per_mol=score,
            docking_sha256=_digest(raw),
            pose_sha256=model.source_sha256,
            receptor_sha256=_digest(pdb),
            ligand_sha256=_digest(sdf),
            receptor_charge_e=info["receptor"]["charge_e"],
            ligand_charge_e=ligand_q,
            ligand=chemistry().MolToSmiles(chemistry().RemoveHs(original)),
            receptor_pH=info["receptor"]["pH"],
            charges="Recorded JQ1 AM1-BCC" if record else "Local AmberTools AM1-BCC",
            protocol="OpenMM CPU, ff14SB, unconstrained Sage 2.2.1, TIP3P, neutralization plus 0.15 M nominal NaCl, PME, 300 K NVT, 1 fs",
            limits=_LIMIT,
        ),
        pdb,
        sdf,
        points,
    )


@dataclass(frozen=True)
class ComplexSample:
    """One sample with a protein-only fit to the recorded reference."""

    step: int
    time: Quantity
    temperature: Quantity
    potential_energy: Quantity
    protein_rmsd: Quantity
    ligand_rmsd: Quantity
    closest_distance: Quantity
    contacts: int
    pressure: Quantity | None = None
    ensemble: str = "NVT"
    volume: Quantity | None = None


@dataclass(frozen=True)
class ComplexRun:
    """Native files, measured samples and preparation evidence."""

    directory: Path
    samples: tuple[ComplexSample, ...]
    provenance: Data = field(repr=False)

    @classmethod
    def open(cls, directory: str | Path) -> ComplexRun:
        """Reopen trusted local output, checking files against the run record."""
        from ._complex_stability import reopen

        return reopen(Path(directory).resolve())

    def stability(self) -> Data:
        """Describe motion and screen each ensemble separately, including startup."""
        from ._complex_stability import analyze

        return analyze(self)

    def interactions(self) -> Data:
        """Track geometric protein–ligand candidates on each saved ensemble separately."""
        from ._complex_interactions import profile

        return profile(self)

    def water_bridges(self) -> Data:
        """Follow individual interfacial waters and single-water bridge candidates."""
        from ._complex_water import analyze

        return analyze(self)

    def ligand_stability(self) -> Data:
        """Track heavy-atom pose, centroid, rotation and shape relative to step zero."""
        from .ligand_stability import analyze

        return analyze(self)

    def pocket_dynamics(self) -> Data:
        """Track the same nearby residues through each saved phase of this complex."""
        from .pocket_dynamics import analyze

        return analyze(self)

    def npt_window(self, *following: ComplexRun, discard: int = 0) -> Data:
        """Screen a continuous NPT series. Count an explicit discard in saved samples."""
        from ._complex_stability import window

        return window((self, *following), discard)

    def extend_npt(
        self,
        *,
        steps: int,
        every: int,
        seed: int | None = None,
        reviewed: bool = False,
        directory: str | Path | None = None,
    ) -> ComplexRun:
        """Continue NPT in a new block. Seed the first block only, then resume natively."""
        from ._complex_extension import extend

        return extend(self, steps, every, seed, reviewed, directory)

    def equilibrate(
        self,
        *,
        seed: int,
        nvt_steps: int = 500,
        npt_steps: int = 2500,
        every: int = 25,
        pressure: Quantity = 1 * bar,
        reviewed: bool = False,
        directory: str | Path | None = None,
    ) -> ComplexRun:
        """Continue a trusted startup at 300 K, then enable isotropic pressure control."""
        from ._complex_equilibration import continue_run

        return continue_run(
            self, nvt_steps, npt_steps, every, pressure, seed, reviewed, directory
        )


@dataclass(frozen=True)
class ComplexDynamics:
    """A fixed pose and a reviewable protocol. Use open or DockingResult.dynamics."""

    directory: Path
    pose: int
    _snapshot: bytes = field(repr=False)

    @classmethod
    def open(cls, directory: str | Path, *, pose: int) -> ComplexDynamics:
        """Review the original Kidepolku docking directory and one ranked pose."""
        path = Path(directory).resolve()
        review, *_ = _inputs(path, pose)
        return cls(path, pose, json.dumps(review, sort_keys=True, allow_nan=False).encode())

    @property
    def review(self) -> Data:
        """Inspect the charge model, pose identity, units and limitations."""
        return dict(json.loads(self._snapshot))

    def run(
        self,
        *,
        seed: int,
        steps: int = 200,
        every: int = 10,
        reviewed: bool = False,
        directory: str | Path | None = None,
    ) -> ComplexRun:
        """Run up to one picosecond on the local CPU with no silent model changes."""
        if reviewed is not True:
            raise ValueError(
                "Review the selected pose and protocol before setting reviewed=True."
            )
        if type(seed) is not int or not 1 <= seed < 2147483646:
            raise ValueError("Use a positive seed below 2147483646.")
        if (
            type(steps) is not int
            or type(every) is not int
            or not 1 <= every <= steps <= 1000
            or steps % every
            or steps // every > 50
        ):
            raise ValueError(
                "Use 1–1000 steps, a positive dividing interval and up to 51 frames."
            )
        review, pdb, sdf, points = _inputs(self.directory, self.pose)
        if review != self.review:
            raise ValueError("Docking data changed after review.")
        from ._complex_run import simulate
        from ._complex_system import assemble

        original = chemistry().MolFromMolBlock(sdf, removeHs=False)
        placed = _place(original, points)
        record = _reference(sdf)
        if record is None:
            _ambertools.require()
        out = fresh(directory, "complex")
        q = _charges(original, record, out)
        if (
            len(q) != placed.GetNumAtoms()
            or any(not math.isfinite(x) for x in q)
            or abs(math.fsum(q) - review["ligand_charge_e"]) > 1e-7
        ):
            raise ValueError("AM1-BCC charges do not match the selected graph.")
        box = assemble(pdb, placed, q, review["receptor_charge_e"], seed)
        (out / "placed.sdf").write_text(
            chemistry().MolToMolBlock(placed) + "$$$$\n", encoding="ascii"
        )
        (out / "charges.json").write_text(
            json.dumps(dict(applied_e=q, record=record), indent=2, allow_nan=False) + "\n"
        )
        return simulate(box, out, review, seed, steps, every)
