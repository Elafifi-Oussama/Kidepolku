"""One reviewed rigid receptor, one flexible ligand and a known binding site."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from copy import deepcopy
from dataclasses import dataclass, field
from hashlib import sha256
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .complex_md import ComplexDynamics

from . import _pdbqt
from ._engine import fresh
from ._pdbqt import Point
from .bio import ProteinComplex
from .bio._graph import chemistry
from .bio._pubchem import embed_graph
from .bio.interactions import _prepared_source
from .ligand_preparation import PreparedLigand, _verified_sdf
from .molecule import magnitude
from .preparation import PreparedProtein, ProteinPreparation
from .units import Quantity, e, kJ_per_mol, nm

Data = dict[str, Any]
# wwPDB CCD JQ1, CACTVS isomeric SMILES and CCD names in that graph order.
_JQ1 = "Cc1sc2c(c1C)C(=N[C@@H](CC(=O)OC(C)(C)C)c3[nH]nc(C)[n+]23)c4ccc(Cl)cc4"
_NAMES = "CAB CAX SAR CBB CBA CAY CAC CAT NAN CBC CAM CAS OAG OAQ CBE CAD CAE CAF CAZ NAP NAO CAV CAA NBD CAW CAK CAI CAU CLAH CAJ CAL".split()
_CCD = dict(
    smiles=_JQ1,
    charge_e=1,
    formula="C23H26ClN4O2S+",
    url="https://files.rcsb.org/ligands/download/JQ1.cif",
    sha256="9652a88ed9dd1f78e4dbfd2fcd127e40a9643fc5b111d84d8e615adc399213e5",
    inchikey="DNVXATUJJDPFDM-KRWDZBQOSA-O",
    seed=42,
    method="ETKDGv3 then MMFF94s, independent of the crystal conformer",
)


def _versions() -> Data:
    required = {"vina": "1.2.7", "meeko": "0.9.0", "rdkit": "2025.9.6", "gemmi": "0.7.5"}
    try:
        if all(version(k) == v for k, v in required.items()):
            return required
    except PackageNotFoundError:
        pass
    raise RuntimeError(
        "Install kidepolku[docking] with the reviewed Vina, Meeko, Gemmi and RDKit versions."
    )


def _jq1() -> bytes:
    chem = chemistry()
    graph = chem.MolFromSmiles(_JQ1)
    if chem.MolToInchiKey(graph) != _CCD["inchikey"]:
        raise ValueError("JQ1 stereo or protonation differs from the CCD record.")
    full = embed_graph(graph, 42)
    ff = import_module("rdkit.Chem.rdForceFieldHelpers")
    if ff.MMFFOptimizeMolecule(full, mmffVariant="MMFF94s", maxIters=500) != 0:
        raise ValueError("JQ1 MMFF94s preparation did not converge.")
    return _verified_sdf(full, graph)


def _checked_ligand(ligand: PreparedLigand) -> Any:
    chem = chemistry()
    info = ligand.provenance
    if (
        not info.get("reviewed")
        or not info.get("converged")
        or info.get("output_sha256") != sha256(ligand.sdf).hexdigest()
    ):
        raise ValueError("The reviewed ligand or SDF hash differs.")
    mol = chem.MolFromMolBlock(ligand.sdf, removeHs=False)
    if (
        mol is None
        or not 2 <= mol.GetNumHeavyAtoms() <= 64
        or not mol.GetConformer().Is3D()
    ):
        raise ValueError("Require one prepared 3D ligand with at least two heavy atoms.")
    if (
        chem.GetFormalCharge(mol) != ligand.charge.to(e).value
        or chem.MolToSmiles(chem.RemoveHs(mol)) != info["model"]["smiles"]
    ):
        raise ValueError("The prepared ligand charge or graph differs.")
    if any(len(r) >= 7 for r in mol.GetRingInfo().AtomRings()):
        raise ValueError(
            "Custom ligands with rings of seven or more atoms require separate review."
        )
    return mol


def _reference(site: ProteinComplex, graph: Any) -> list[list[Point]]:
    """Heavy graph automorphisms respecting bond orders and stereochemistry."""
    atoms = {a.name: a for a in site.ligand}
    ids = [atoms[name].serial for name in _NAMES]
    links = {
        tuple(sorted((ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()])))
        for b in graph.GetBonds()
    }
    matches = graph.GetSubstructMatches(graph, uniquify=False, useChirality=True)
    if set(site.ligand_links) != links or len(matches) != 12:
        raise ValueError("The JQ1 reference graph or its symmetry mappings changed.")
    xyz = [tuple(q.value for q in atoms[name].position) for name in _NAMES]
    return [[(xyz[i][0], xyz[i][1], xyz[i][2]) for i in match] for match in matches]


def _rmsd(xyz: list[Point], references: list[list[Point]]) -> Quantity:
    """Compare in the receptor frame without fitting the ligand."""
    return (
        min(
            math.sqrt(
                math.fsum(math.dist(x, y) ** 2 for x, y in zip(xyz, ref, strict=True))
                / len(xyz)
            )
            for ref in references
        )
        * nm
    )


@dataclass(frozen=True)
class DockedPose:
    """A predicted pose. Only the JQ1 control has an experimental reference."""

    rank: int
    score_kcal_per_mol: float
    rmsd: Quantity | None
    structure: ProteinComplex = field(repr=False)

    @property
    def score(self) -> Quantity:
        """Vina empirical score converted to kJ/mol. No affinity interpretation."""
        return (self.score_kcal_per_mol * 4.184) * kJ_per_mol


@dataclass(frozen=True)
class DockingResult:
    """Ranked poses and original Vina evidence on disk."""

    poses: tuple[DockedPose, ...]
    directory: Path
    provenance: Data = field(repr=False)

    def dynamics(self, *, pose: int) -> ComplexDynamics:
        """Check the selected pose and review its solvated OpenMM setup."""
        from .complex_md import ComplexDynamics

        if json.loads((self.directory / "docking.json").read_bytes()) != json.loads(
            json.dumps(self.provenance)
        ):
            raise ValueError("Docking record changed after the search.")
        return ComplexDynamics.open(self.directory, pose=pose)


def _structure(
    pdb: str, mol: Any, points: list[Point], control: bool
) -> tuple[bytes, ProteinComplex]:
    """Build a heavy-only viewing PDB with SDF connectivity and original receptor IDs."""
    lines = [
        row
        for row in pdb.splitlines()
        if row.startswith("ATOM  ") and row[76:78].strip() != "H"
    ]
    chain = "Z" if lines[0][21] != "Z" else "Y"
    start = max(int(row[6:11]) for row in lines) + 1
    res = "JQ1" if control else "LIG"
    for index, (atom, xyz) in enumerate(zip(mol.GetAtoms(), points, strict=True)):
        el = atom.GetSymbol().upper()
        name = _NAMES[index] if control else el + str(index + 1)
        coords = "".join(f"{v:8.3f}" for v in xyz)
        if len(coords) != 24:
            raise ValueError("Pose exceeds PDB coordinate width.")
        lines.append(
            f"HETATM{start + index:5} {name:>4} {res} {chain}   1    {coords}  1.00  0.00          {el:>2}  "
        )
    for b in mol.GetBonds():
        lines.append(f"CONECT{start + b.GetBeginAtomIdx():5}{start + b.GetEndAtomIdx():5}")
    raw = ("\n".join(lines) + "\nEND\n").encode("ascii")
    return raw, ProteinComplex.from_bytes(raw, ligand=chain + ":1")


def _json(path: Path, data: Data) -> None:
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class Docking:
    """Use a deposited ligand to locate a cubic search box in a reviewed receptor."""

    _site: ProteinComplex = field(repr=False)
    _protein: PreparedProtein | ProteinPreparation = field(repr=False)
    _ligand: PreparedLigand | None = field(repr=False)
    _size: Quantity

    @classmethod
    def example(cls, *, ligand: PreparedLigand | None = None) -> Docking:
        """Redock CCD JQ1 or place a reviewed ligand in the same BRD4 site."""
        _versions()
        return cls(
            ProteinComplex.example(),
            ProteinPreparation.example(altloc="A"),
            ligand,
            2.2 * nm,
        )

    @classmethod
    def at_ligand(
        cls,
        site: ProteinComplex,
        *,
        receptor: PreparedProtein,
        ligand: PreparedLigand,
        box_size: Quantity,
    ) -> Docking:
        """Require a prepared receptor from the exact selected complex."""
        if not isinstance(receptor, PreparedProtein) or not isinstance(
            ligand, PreparedLigand
        ):
            raise ValueError("Supply the prepared protein and ligand.")
        _prepared_source(site, receptor)
        plan = cls(site, receptor, ligand, box_size)
        _ = plan.review
        return plan

    @property
    def review(self) -> Data:
        """Show preparation choices and the declared search box before execution."""
        side = magnitude(self._size, nm, "Docking box side")
        if not 1 <= side <= 3:
            raise ValueError("Choose a cubic box side from 1 to 3 nm.")
        axes = list(
            zip(*[[q.value for q in a.position] for a in self._site.ligand], strict=True)
        )
        if any(max(axis) - min(axis) >= side for axis in axes):
            raise ValueError("The reference ligand does not fit the search box.")
        if self._ligand is not None:
            _checked_ligand(self._ligand)
        p = self._protein
        protein = (
            dict(review=p.review, pH=7, seed=42, rebuild_missing=True)
            if isinstance(p, ProteinPreparation)
            else deepcopy(p.provenance)
        )
        return dict(
            protein=protein,
            ligand=deepcopy(_CCD if self._ligand is None else self._ligand.provenance),
            site=self._site.ligand[0].residue,
            site_sha256=self._site.source_sha256,
            center_nm=[round((max(axis) + min(axis)) / 2, 6) for axis in axes],
            side_nm=side,
            control=self._ligand is None,
            limits="Known site, rigid isolated protein, no water or ions. Vina scores are empirical. No affinity or binding claim.",
        )

    def run(
        self,
        *,
        seed: int,
        reviewed: bool = False,
        exhaustiveness: int = 8,
        directory: str | Path | None = None,
    ) -> DockingResult:
        """Search locally and keep the exact inputs, poses and run record."""
        if reviewed is not True:
            raise ValueError(
                "Check the docking review and explicitly confirm with reviewed=True."
            )
        if (
            type(seed) is not int
            or not 1 <= seed < 2**31
            or type(exhaustiveness) is not int
            or not 1 <= exhaustiveness <= 16
        ):
            raise ValueError(
                "Supply a positive 32-bit seed and exhaustiveness from 1 to 16."
            )
        versions = _versions()
        review = self.review
        receptor = self._protein
        if isinstance(receptor, ProteinPreparation):
            receptor = receptor.prepare(pH=7, seed=42, reviewed=True, rebuild_missing=True)
        _prepared_source(self._site, receptor)
        pdb = receptor.pdb.decode("ascii")
        sdf = _jq1() if self._ligand is None else self._ligand.sdf
        chem = chemistry()
        mol = chem.MolFromMolBlock(sdf, removeHs=False)
        graph = chem.RemoveHs(mol)
        refs = _reference(self._site, graph) if review["control"] else []
        rec, lig = _pdbqt.prepare(pdb, int(receptor.charge.to(e).value), mol)
        path = fresh(directory, "docking")
        (path / "protein.pdb").write_bytes(receptor.pdb)
        (path / "ligand.sdf").write_bytes(sdf)
        (path / "receptor.pdbqt").write_bytes(rec.encode("ascii"))
        (path / "ligand.pdbqt").write_bytes(lig.encode("ascii"))
        config = dict(
            center_angstrom=[round(x * 10, 5) for x in review["center_nm"]],
            box_angstrom=[review["side_nm"] * 10] * 3,
            seed=seed,
            exhaustiveness=exhaustiveness,
            cpu=1,
            scoring="vina",
            max_poses=5,
            range_kcal_per_mol=3.0,
        )
        _json(path / "search.json", config)
        try:
            with (path / "vina.log").open("wb") as stream:
                subprocess.run(
                    [
                        sys.executable,
                        str(Path(__file__).with_name("_vina_worker.py").resolve()),
                    ],
                    cwd=path,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    check=True,
                    timeout=600,
                )
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
            raise RuntimeError(
                f"Vina failed or exceeded 600 s. See {path / 'vina.log'}."
            ) from exc
        parsed = _pdbqt.poses(
            (path / "poses.pdbqt").read_text(),
            lig,
            json.loads((path / "energies.json").read_text()),
            graph.GetNumAtoms(),
        )
        poses = []
        summaries = []
        for rank, (score, points) in enumerate(parsed, 1):
            raw, model = _structure(pdb, graph, points, review["control"])
            (path / f"pose-{rank}.pdb").write_bytes(raw)
            rmsd = (
                _rmsd([(x / 10, y / 10, z / 10) for x, y, z in points], refs)
                if refs
                else None
            )
            poses.append(DockedPose(rank, score, rmsd, model))
            summaries.append(
                dict(
                    rank=rank,
                    score_kcal_per_mol=score,
                    rmsd_nm=rmsd.value if rmsd else None,
                )
            )
        info = dict(
            review=review,
            search=config,
            versions=versions,
            reviewed=True,
            receptor=receptor.provenance,
            ligand_order=_NAMES if refs else "Heavy atoms in prepared SDF order",
            rmsd="12 graph symmetries, heavy sites, receptor frame without ligand fit"
            if refs
            else None,
            poses=summaries,
            sha256={
                p.name: sha256(p.read_bytes()).hexdigest()
                for p in sorted(path.iterdir())
                if p.is_file()
            },
        )
        _json(path / "docking.json", info)
        return DockingResult(tuple(poses), path, info)
