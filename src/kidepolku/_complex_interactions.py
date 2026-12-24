"""Cross-partner geometry on one continuous, verified OpenMM complex trajectory."""

from __future__ import annotations

import hashlib
from collections import defaultdict
from dataclasses import dataclass, field
from importlib import import_module
from importlib.metadata import version
from itertools import product
from typing import Any

from ._complex_stability import _distances, _hydrogens, _occupancy, _read, checked
from .bio._graph import chemistry
from .complex_md import ComplexRun, Data
from .trajectory import AtomIdentity

_Ring = tuple[int, ...]
_HEX = ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")
_RINGS = {
    "PHE": (_HEX,),
    "TYR": (_HEX,),
    "TRP": (
        ("CG", "CD1", "NE1", "CE2", "CD2"),
        ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"),
    ),
}
# Require the expected number of explicitly bonded hydrogens for each charged group.
_IONS = {
    "ASP": (-1, {"OD1": 0, "OD2": 0}),
    "GLU": (-1, {"OE1": 0, "OE2": 0}),
    "LYS": (1, {"NZ": 3}),
    "ARG": (1, {"NE": 1, "NH1": 2, "NH2": 2}),
}

_RULES = dict(
    contact="Protein and ligand heavy atoms ≤0.40 nm apart.",
    hydrophobic="Carbon pairs ≤0.45 nm apart. Protein side chain only. Both sites have only C or H neighbours and at least one carbon neighbour.",
    salt_bridge="Opposite signs ≤0.40 nm apart. Explicit ASP/GLU carboxylate O or LYS/ARG cationic N against formal ligand N+ or O− sites. No partial charges.",
    hydrogen="Explicit N/O–H to N/O. 0.20 ≤ donor–acceptor distance < 0.35 nm and angle at H >150°. Check acceptor chemistry.",
    parallel="Phe, Tyr or Trp vs ligand aromatic rings. Centroids 0.30–0.55 nm apart, plane angle ≤30°, larger in-plane offset ≤0.20 nm.",
    edge_face="Same ring set. Centroids 0.40–0.60 nm apart, plane angle ≥60°, smaller in-plane offset ≤0.20 nm.",
)


@dataclass
class _Partner:
    heavy: list[int] = field(default_factory=list)
    carbon: set[int] = field(default_factory=set)
    ions: dict[int, int] = field(default_factory=dict)
    polar: list[int] = field(default_factory=list)
    donors: list[tuple[int, int]] = field(default_factory=list)
    rings: list[_Ring] = field(default_factory=list)


def _residue(site: AtomIdentity) -> str:
    return f"{site.chain}:{site.resname}{site.resid}"


def _graph(run: ComplexRun, sites: list[AtomIdentity], bonds: list[tuple[int, int]]) -> Any:
    chem = chemistry()
    info = run.provenance
    offset = info["system"]["ligand_first_index"]
    path = run.directory / "placed.sdf"
    if "placed.sdf" not in info["sha256"]:
        raise ValueError(
            "This block lacks the original ligand SDF. Analyze the verified startup or a new continuation from it."
        )
    raw = path.read_bytes()
    if path.is_symlink() or hashlib.sha256(raw).hexdigest() != info["sha256"]["placed.sdf"]:
        raise ValueError("Changed ligand SDF.")
    mol = chem.MolFromMolBlock(raw.decode("ascii"), removeHs=False)
    if (
        mol is None
        or mol.GetNumAtoms() != len(sites) - offset
        or mol.GetNumAtoms() != info["system"]["ligand_sites"]
        or chem.GetFormalCharge(mol) != info["system"]["ligand_charge_e"]
        or chem.GetFormalCharge(mol) != info["review"]["ligand_charge_e"]
        or chem.MolToSmiles(chem.RemoveHs(mol)) != info["review"]["ligand"]
    ):
        raise ValueError(
            "Ligand SDF graph, stereochemistry or charge differs from the review."
        )
    for i, atom in enumerate(mol.GetAtoms()):
        site = sites[i + offset]
        if (
            site.element != atom.GetSymbol()
            or site.name != f"{site.element}{i + 1}"
            or site.resname != "LIG"
            or atom.GetTotalNumHs() != 0
        ):
            raise ValueError("Expected the explicit ligand SDF atom order and hydrogens.")
    expected = {
        frozenset((b.GetBeginAtomIdx() + offset, b.GetEndAtomIdx() + offset))
        for b in mol.GetBonds()
    }
    actual = {frozenset((i, j)) for i, j in bonds if max(i, j) >= offset}
    if expected != actual:
        raise ValueError("Ligand connectivity differs from the SDF.")
    return mol


def _partners(
    sites: list[AtomIdentity],
    bonds: list[tuple[int, int]],
    split: int,
    offset: int,
    mol: Any,
) -> tuple[_Partner, _Partner]:
    neighbours: dict[int, set[int]] = defaultdict(set)
    for i, j in bonds:
        neighbours[i].add(j)
        neighbours[j].add(i)
    protein, ligand = _Partner(), _Partner()
    residues: dict[str, dict[str, int]] = defaultdict(dict)
    for i, site in enumerate(sites):
        if split <= i < offset or site.element == "H":
            continue
        partner = protein if i < split else ligand
        partner.heavy.append(i)
        if i < split:
            group = residues[_residue(site)]
            if site.name in group:
                raise ValueError("Ambiguous system residue atom name.")
            group[site.name] = i
        if site.element in ("N", "O"):
            partner.polar.append(i)
            partner.donors.extend(
                (i, h) for h in sorted(neighbours[i]) if sites[h].element == "H"
            )
        if site.element == "C" and (i >= offset or site.name not in ("CA", "C")):
            elements = {sites[j].element for j in neighbours[i]}
            if "C" in elements and elements <= {"C", "H"}:
                partner.carbon.add(i)
    for group in residues.values():
        res = sites[next(iter(group.values()))].resname
        if res in _IONS:
            charge, counts = _IONS[res]
            if all(
                name in group
                and sum(sites[j].element == "H" for j in neighbours[group[name]]) == n
                for name, n in counts.items()
            ):
                protein.ions.update({group[name]: charge for name in counts})
        for names in _RINGS.get(res, ()):
            if not all(name in group for name in names):
                raise ValueError("Incomplete protein aromatic ring.")
            ring = tuple(group[name] for name in names)
            if not all(ring[k - 1] in neighbours[i] for k, i in enumerate(ring)):
                raise ValueError("Broken protein aromatic ring.")
            protein.rings.append(ring)
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        if (atom.GetSymbol(), charge) in (("N", 1), ("O", -1)) and not any(
            charge * other.GetFormalCharge() < 0 for other in atom.GetNeighbors()
        ):
            ligand.ions[offset + atom.GetIdx()] = charge
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) in (5, 6) and all(
            mol.GetBondBetweenAtoms(ring[k - 1], i).GetIsAromatic()
            for k, i in enumerate(ring)
        ):
            ligand.rings.append(tuple(offset + i for i in ring))
    return protein, ligand


def _ring_geometry(np: Any, a: Any, b: Any) -> tuple[Any, Any, Any, Any]:
    """Unsigned plane angles and both projections, invariant to ring traversal."""
    centers = []
    normals = []
    for points in (a, b):
        center = points.mean(axis=1)
        _, s, v = np.linalg.svd(points - center[:, None, :], full_matrices=False)
        if (s[:, 1] - s[:, 2] <= 1e-8).any():
            raise ValueError("Aromatic plane is undefined for this geometry.")
        centers.append(center)
        normals.append(v[:, -1, :])
    delta = centers[0] - centers[1]
    d = np.linalg.norm(delta, axis=1)
    angle = np.rad2deg(np.arccos(np.clip(abs((normals[0] * normals[1]).sum(axis=1)), 0, 1)))
    offsets = [np.linalg.norm(np.cross(delta, n), axis=1) for n in normals]
    return d, angle, np.maximum(*offsets), np.minimum(*offsets)


def _ring_hits(d: Any, angle: Any, upper: Any, lower: Any) -> tuple[Any, Any]:
    return (
        (d >= 0.30) & (d <= 0.55) & (angle <= 30) & (upper <= 0.20),
        (d >= 0.40) & (d <= 0.60) & (angle >= 60) & (lower <= 0.20),
    )


def _pairs(protein: _Partner, ligand: _Partner, i: int, j: int, d: float) -> list[str]:
    kinds = []
    if d <= 0.40:
        kinds.append("contact")
        if protein.ions.get(i, 0) * ligand.ions.get(j, 0) < 0:
            kinds.append("salt_bridge")
    if d <= 0.45 and i in protein.carbon and j in ligand.carbon:
        kinds.append("hydrophobic")
    return kinds


def _residue_totals(rows: list[Data], n: int) -> list[Data]:
    # Multiple partners at a residue are simultaneous evidence, never extra samples.
    grouped: dict[str, set[int]] = defaultdict(set)
    for row in rows:
        grouped[row["residue"]].update(row["frames"])
    names = dict(enumerate(sorted(grouped)))
    totals = _occupancy({(k,): sorted(grouped[v]) for k, v in names.items()}, names, n)
    for row in totals:
        row["residue"] = row.pop("sites")[0]
    return totals


def _stage(
    np: Any,
    run: ComplexRun,
    indices: list[int],
    xyz: Any,
    sites: list[AtomIdentity],
    bonds: list[tuple[int, int]],
    protein: _Partner,
    ligand: _Partner,
) -> Data:
    n = len(indices)
    samples = [run.samples[i] for i in indices]
    hits: dict[str, dict[tuple[int, ...], list[int]]] = {
        kind: defaultdict(list) for kind in _RULES
    }
    metrics: dict[tuple[int, ...], Data] = {}
    for k, sample in enumerate(samples):
        frame = xyz[k]
        dist = _distances(np, frame, protein.heavy, ligand.heavy, sample)
        for a, b in zip(*np.where(dist <= 0.45), strict=True):
            i, j = protein.heavy[a], ligand.heavy[b]
            for kind in _pairs(protein, ligand, i, j, dist[a, b]):
                hits[kind][(i, j)].append(k)
        for donor, hydrogen, acceptor in _hydrogens(
            np, frame, protein.donors, ligand.polar
        ) + _hydrogens(np, frame, ligand.donors, protein.polar):
            hits["hydrogen"][(donor, hydrogen, acceptor)].append(k)
    for pr, lr in product(protein.rings, ligand.rings):
        d, angle, upper, lower = _ring_geometry(np, xyz[:, pr], xyz[:, lr])
        parallel, edge = _ring_hits(d, angle, upper, lower)
        for kind, mask in (("parallel", parallel), ("edge_face", edge)):
            if mask.any():
                hits[kind][pr + lr] = np.flatnonzero(mask).tolist()
                metrics[pr + lr] = dict(
                    distance_nm=d.tolist(),
                    angle_deg=angle.tolist(),
                    max_offset_nm=upper.tolist(),
                    min_offset_nm=lower.tolist(),
                )
    names = {
        i: f"{_residue(sites[i])} {sites[i].name} #{sites[i].serial}"
        for i in {i for group in hits.values() for key in group for i in key}
    }
    protein_set = set(protein.heavy)
    keep = set(ligand.heavy)
    results: Data = {}
    residue_counts: Data = {}
    for kind, group in hits.items():
        rows = []
        for key, frames in group.items():
            first, last = key[0], key[-1]
            row = _occupancy({key: frames}, names, n)[0]
            row.update(
                residue=_residue(sites[first if first in protein_set else last]),
                serials=[sites[i].serial for i in key],
            )
            if key in metrics:
                row.update(metrics[key])
            else:
                row["distance_nm"] = np.linalg.norm(
                    xyz[:, first] - xyz[:, last], axis=1
                ).tolist()
                if kind == "hydrogen":
                    left = xyz[:, first] - xyz[:, key[1]]
                    right = xyz[:, last] - xyz[:, key[1]]
                    row["angle_deg"] = np.rad2deg(
                        np.arctan2(
                            np.linalg.norm(np.cross(left, right), axis=1),
                            (left * right).sum(axis=1),
                        )
                    ).tolist()
            rows.append(row)
            keep.update(key)
        results[kind] = sorted(rows, key=lambda a: (-a["occupancy"], a["sites"]))
        residue_counts[kind] = _residue_totals(rows, n)
    involved = {_residue(sites[i]) for i in keep if i in protein_set}
    keep.update(i for i in protein_set if _residue(sites[i]) in involved)
    offset = run.provenance["system"]["ligand_first_index"]
    return dict(
        ensemble=samples[0].ensemble,
        frames=n,
        steps=[s.step for s in samples],
        times_ps=[s.time.value for s in samples],
        pairs=results,
        residues=residue_counts,
        view=_view(xyz, sites, bonds, keep, offset),
    )


def _view(
    xyz: Any,
    sites: list[AtomIdentity],
    bonds: list[tuple[int, int]],
    keep: set[int],
    offset: int,
) -> Data:
    """Copy the selected display geometry after all full-precision tests."""
    order = sorted(keep)
    return dict(
        atoms=[
            dict(
                serial=sites[i].serial,
                name=sites[i].name,
                element=sites[i].element,
                residue=_residue(sites[i]),
                ligand=i >= offset,
            )
            for i in order
        ],
        links=[
            [sites[i].serial, sites[j].serial] for i, j in bonds if i in keep and j in keep
        ],
        points_nm=xyz[:, order].round(6).tolist(),
    )


def _load(
    run: ComplexRun,
) -> tuple[
    ComplexRun, Any, list[AtomIdentity], list[tuple[int, int]], _Partner, _Partner, str
]:
    """Check graph and coordinate evidence before describing any candidates."""
    run = checked(run)
    info = run.provenance
    sys = info["system"]
    split, offset = sys["protein_sites"], sys["ligand_first_index"]
    if not 0 < split <= offset < sys["sites"]:
        raise ValueError("Invalid protein or ligand boundaries.")
    positions, sites, bonds, reader = _read(run)
    mol = _graph(run, sites, bonds)
    protein, ligand = _partners(sites, bonds, split, offset, mol)
    if (
        len(protein.heavy) != info["analysis"]["protein_heavy"]
        or len(ligand.heavy) != info["analysis"]["ligand_heavy"]
        or len({site.serial for site in sites}) != len(sites)
    ):
        raise ValueError("Unexpected solute selection or duplicate system serial.")
    return run, positions, sites, bonds, protein, ligand, reader


def profile(run: ComplexRun) -> Data:
    """Report direct interactions on each continuous solute copy."""
    run, positions, sites, bonds, protein, ligand, reader = _load(run)
    info = run.provenance
    sys = info["system"]
    np = import_module("numpy")
    stages = []
    for phase in ("NVT", "NPT"):
        indices = [i for i, sample in enumerate(run.samples) if sample.ensemble == phase]
        if indices:
            stages.append(
                _stage(
                    np,
                    run,
                    indices,
                    positions[indices[0] : indices[-1] + 1],
                    sites,
                    bonds,
                    protein,
                    ligand,
                )
            )
    return dict(
        stages=stages,
        source_sha256=hashlib.sha256(
            (run.directory / "complex.json").read_bytes()
        ).hexdigest(),
        sha256=info["sha256"],
        mdtraj=reader,
        rdkit=version("rdkit"),
        openmm=info["versions"]["openmm"],
        pose=info["review"]["pose"],
        ligand=info["review"]["ligand"],
        ligand_charge_e=sys["ligand_charge_e"],
        minimization=info["minimization"]["status"],
        ligand_ions=[
            dict(serial=sites[i].serial, charge_e=q) for i, q in ligand.ions.items()
        ],
        ligand_rings=[[sites[i].serial for i in ring] for ring in ligand.rings],
        protein_rings=len(protein.rings),
        protein_ion_sites=len(protein.ions),
        rules=_RULES.copy(),
        method="Continuous DCD copies in nm with image counters. Local zero-based frames. Each residue counts at most once per class per saved frame. System PDB serials, donor first for H geometry. Display coordinates rounded to six decimals.",
        limits="Geometry candidates only. Occupancy counts saved samples, including startup when present. No equilibrium, binding affinity, lifetime or interaction energy inference.",
    )
