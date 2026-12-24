"""Interfacial TIP3P waters and simultaneous, single-water hydrogen geometries."""

from __future__ import annotations

import hashlib
from collections import Counter, defaultdict
from importlib import import_module
from importlib.metadata import version
from itertools import product
from typing import Any

from ._complex_interactions import _load, _Partner, _residue, _view
from ._complex_stability import _distances, _hydrogens, _occupancy
from .complex_md import ComplexRun, ComplexSample, Data
from .trajectory import AtomIdentity

_POCKET = 0.40
_Triple = tuple[int, int, int]
_Path = tuple[int, _Triple, _Triple]


def _waters(
    system: Data, sites: list[AtomIdentity], bonds: list[tuple[int, int]]
) -> list[_Triple]:
    """Accept the recorded three-site water topology, never a nearest-H guess."""
    start = system["protein_sites"]
    count = system["waters"]
    offset = system["ligand_first_index"]
    if type(count) is not int or not 1 <= count <= 9500 or start + 3 * count > offset:
        raise ValueError("Expected recorded TIP3P waters between protein and ligand.")
    end = start + 3 * count
    ions = Counter(a.element for a in sites[end:offset])
    if dict(ions) != system["ions"] or not set(ions) <= {"Na", "Cl"}:
        raise ValueError("Water and ion counts disagree with the saved assembly.")
    links: dict[int, list[int]] = defaultdict(list)
    for i, j in bonds:
        if start <= i < end:
            links[i].append(j)
        if start <= j < end:
            links[j].append(i)
    waters = []
    seen = set()
    for o in range(start, end, 3):
        triple = (o, o + 1, o + 2)
        identity = _residue(sites[o])
        if (
            identity in seen
            or any(
                _residue(sites[i]) != identity or sites[i].resname != "HOH" for i in triple
            )
            or [(sites[i].name, sites[i].element) for i in triple]
            != [("O", "O"), ("H1", "H"), ("H2", "H")]
            or sorted(links[o]) != [o + 1, o + 2]
            or links[o + 1] != [o]
            or links[o + 2] != [o]
        ):
            raise ValueError(
                "Ambiguous water identity, order or O–H connectivity in system PDB."
            )
        seen.add(identity)
        waters.append(triple)
    return waters


def _place(np: Any, xyz: Any, cell: Any, water: Any, ligand: list[int]) -> Any:
    """Image whole waters in the private DCD buffer and return possible pocket oxygens."""
    lo = xyz[ligand].min(axis=0)
    hi = xyz[ligand].max(axis=0)
    if not np.isfinite(cell).all() or np.any(hi - lo + 2 * _POCKET >= cell):
        raise ValueError(
            "Ligand and contact shell must fit in one unambiguous orthorhombic cell."
        )
    points = xyz[water]
    oh = np.linalg.norm(points[:, 1:] - points[:, :1], axis=2)
    hh = np.linalg.norm(points[:, 1] - points[:, 2], axis=1)
    if not (
        np.allclose(oh, 0.09572, atol=0.001, rtol=0)
        and np.allclose(hh, 0.15139, atol=0.001, rtol=0)
    ):
        raise ValueError(
            "Broken TIP3P geometry. Check image counters and water identities."
        )
    center = (lo + hi) / 2
    shifts = cell * np.rint((center - points[:, 0]) / cell)
    points += shifts[:, None, :]
    xyz[water] = points
    inside = ((points[:, 0] >= lo - _POCKET) & (points[:, 0] <= hi + _POCKET)).all(axis=1)
    return water[inside, 0]


def _pocket(
    np: Any, xyz: Any, candidates: Any, protein: list[int], ligand: list[int]
) -> list[int]:
    """Require the same oxygen image within both heavy-atom shells."""
    for partner in (ligand, protein):
        if not len(candidates):
            break
        d = np.linalg.norm(xyz[candidates, None] - xyz[None, partner], axis=2)
        candidates = candidates[(d <= _POCKET).any(axis=1)]
    return [int(i) for i in candidates]


def _legs(
    np: Any,
    xyz: Any,
    partner: _Partner,
    oxygens: list[int],
    hydrogens: dict[int, tuple[int, int]],
) -> dict[int, list[_Triple]]:
    result: dict[int, list[_Triple]] = defaultdict(list)
    water_donors = [(o, h) for o in oxygens for h in hydrogens[o]]
    for triple in _hydrogens(np, xyz, water_donors, partner.polar):
        result[triple[0]].append(triple)
    for triple in _hydrogens(np, xyz, partner.donors, oxygens):
        result[triple[2]].append(triple)
    return result


def _paths(
    np: Any,
    xyz: Any,
    protein: _Partner,
    ligand: _Partner,
    oxygens: list[int],
    hydrogens: dict[int, tuple[int, int]],
) -> list[_Path]:
    """Both legs must coexist at this water in this frame, using distinct H sites."""
    left = _legs(np, xyz, protein, oxygens, hydrogens)
    right = _legs(np, xyz, ligand, oxygens, hydrogens)
    return [
        (o, protein_leg, ligand_leg)
        for o in oxygens
        for protein_leg, ligand_leg in product(left[o], right[o])
        if protein_leg[1] != ligand_leg[1]
    ]


def _leg(np: Any, xyz: Any, sites: list[AtomIdentity], leg: _Triple) -> Data:
    d, h, a = leg
    left = xyz[:, d] - xyz[:, h]
    right = xyz[:, a] - xyz[:, h]
    angle = np.rad2deg(
        np.arctan2(
            np.linalg.norm(np.cross(left, right), axis=1), (left * right).sum(axis=1)
        )
    )
    return dict(
        serials=[sites[i].serial for i in leg],
        distance_nm=np.linalg.norm(xyz[:, d] - xyz[:, a], axis=1).tolist(),
        angle_deg=angle.tolist(),
    )


def _nearest(
    np: Any, xyz: Any, sites: list[AtomIdentity], o: int, partner: list[int]
) -> tuple[list[int], list[float]]:
    d = np.linalg.norm(xyz[:, partner] - xyz[:, o, None], axis=2)
    return [sites[partner[j]].serial for j in d.argmin(axis=1)], d.min(axis=1).tolist()


def _endpoints(path: _Path) -> _Triple:
    o, first, last = path
    return (
        first[2] if first[0] == o else first[0],
        o,
        last[2] if last[0] == o else last[0],
    )


def _unions(
    paths: dict[_Path, list[int]], sites: list[AtomIdentity], n: int
) -> tuple[list[Data], list[Data]]:
    """Union over H choices first, then over oxygen identities for each endpoint pair."""
    by_water: dict[tuple[int, ...], set[int]] = defaultdict(set)
    by_pair: dict[tuple[int, ...], dict[int, set[int]]] = defaultdict(
        lambda: defaultdict(set)
    )
    for path, frames in paths.items():
        first, o, last = _endpoints(path)
        by_water[first, o, last].update(frames)
        for k in frames:
            by_pair[first, last][k].add(sites[o].serial)
    names = {
        i: f"{_residue(sites[i])} {sites[i].name} #{sites[i].serial}"
        for key in by_water
        for i in key
    }
    bridges = []
    for key, frames_set in by_water.items():
        row = _occupancy({key: sorted(frames_set)}, names, n)[0]
        row.update(serials=[sites[i].serial for i in key], residue=_residue(sites[key[0]]))
        bridges.append(row)
    connections = []
    for ends, samples in by_pair.items():
        row = _occupancy({ends: sorted(samples)}, names, n)[0]
        row.update(
            serials=[sites[i].serial for i in ends],
            residue=_residue(sites[ends[0]]),
            oxygen_serials_by_frame=[sorted(samples.get(i, ())) for i in range(n)],
        )
        connections.append(row)
    for rows in (bridges, connections):
        rows.sort(key=lambda r: (-r["occupancy"], r["serials"]))
    return bridges, connections


def _stage(
    np: Any,
    samples: list[ComplexSample],
    xyz: Any,
    cells: Any,
    sites: list[AtomIdentity],
    bonds: list[tuple[int, int]],
    waters: list[_Triple],
    protein: _Partner,
    ligand: _Partner,
    offset: int,
) -> Data:
    n = len(samples)
    water = np.asarray(waters)
    hydrogens = {o: (h1, h2) for o, h1, h2 in waters}
    pocket: dict[tuple[int, ...], list[int]] = defaultdict(list)
    paths: dict[_Path, list[int]] = defaultdict(list)
    active: dict[int, list[int]] = defaultdict(list)
    counts = []
    bridge_counts = []
    for k, (frame, cell, sample) in enumerate(zip(xyz, cells, samples, strict=True)):
        _distances(np, frame, protein.heavy, ligand.heavy, sample)
        candidates = _place(np, frame, cell, water, ligand.heavy)
        found = _pocket(np, frame, candidates, protein.heavy, ligand.heavy)
        counts.append(len(found))
        for o in found:
            pocket[(o,)].append(k)
        matches = _paths(np, frame, protein, ligand, found, hydrogens)
        for path in matches:
            paths[path].append(k)
        bridging = {o for o, _, _ in matches}
        bridge_counts.append(len(bridging))
        for o in bridging:
            active[o].append(k)

    names = {o: _residue(sites[o]) for (o,) in pocket}
    keep = set(ligand.heavy)
    rows = []
    for key, frames in pocket.items():
        (o,) = key
        keep.update((o, *hydrogens[o]))
        p_ids, p_nm = _nearest(np, xyz, sites, o, protein.heavy)
        l_ids, l_nm = _nearest(np, xyz, sites, o, ligand.heavy)
        row = _occupancy({key: frames}, names, n)[0]
        row.update(
            oxygen=sites[o].serial,
            hydrogens=[sites[h].serial for h in hydrogens[o]],
            bridge_frames=active[o],
            protein_serials=p_ids,
            ligand_serials=l_ids,
            protein_nm=p_nm,
            ligand_nm=l_nm,
        )
        rows.append(row)
    rows.sort(key=lambda r: (-r["occupancy"], r["oxygen"]))
    nearest = {s for r in rows for s in r["protein_serials"]}
    keep.update(i for i in protein.heavy if sites[i].serial in nearest)
    events = []
    for (o, protein_leg, ligand_leg), hits in paths.items():
        keep.update((*protein_leg, *ligand_leg))
        ends = [sites[i].serial for i in _endpoints((o, protein_leg, ligand_leg))]
        events.append(
            dict(
                serials=ends,
                frames=hits,
                protein=_leg(np, xyz, sites, protein_leg),
                ligand=_leg(np, xyz, sites, ligand_leg),
            )
        )
    bridges, connections = _unions(paths, sites, n)
    involved = {_residue(sites[i]) for i in protein.heavy if i in keep}
    keep.update(i for i in protein.heavy if _residue(sites[i]) in involved)
    return dict(
        ensemble=samples[0].ensemble,
        frames=n,
        steps=[s.step for s in samples],
        times_ps=[s.time.value for s in samples],
        pocket_counts=counts,
        bridging_water_counts=bridge_counts,
        waters=rows,
        bridges=bridges,
        connections=connections,
        paths=events,
        view=_view(xyz, sites, bonds, keep, offset),
    )


def analyze(run: ComplexRun) -> Data:
    """Report interfacial water identity, bridge geometry and site-level persistence."""
    run, xyz, sites, bonds, protein, ligand, reader = _load(run)
    info = run.provenance
    waters = _waters(info["system"], sites, bonds)
    np = import_module("numpy")
    cells = np.asarray(
        info["equilibration"]["cells_nm"]
        if "equilibration" in info
        else [info["box_nm"]] * len(run.samples)
    )
    stages = []
    for phase in ("NVT", "NPT"):
        indices = [i for i, sample in enumerate(run.samples) if sample.ensemble == phase]
        if indices:
            window = slice(indices[0], indices[-1] + 1)
            stages.append(
                _stage(
                    np,
                    list(run.samples[window]),
                    xyz[window],
                    cells[window],
                    sites,
                    bonds,
                    waters,
                    protein,
                    ligand,
                    info["system"]["ligand_first_index"],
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
        ligand_charge_e=info["system"]["ligand_charge_e"],
        minimization=info["minimization"]["status"],
        water_count=len(waters),
        parent_sha256=info.get("equilibration", {}).get("parent_sha256"),
        protocol=info["review"]["protocol"],
        every_steps=info["every"],
        timestep_fs=info["timestep_fs"],
        thermostat_seed=info["thermostat_seed"],
        rules=dict(
            pocket="Same water oxygen ≤0.40 nm from both a protein and a ligand heavy atom.",
            bridge="One water, two simultaneous N/O–H···N/O legs with distinct hydrogens. Each donor–acceptor distance is 0.20 to <0.35 nm and each angle at H exceeds 150°.",
        ),
        method="System PDB serials. Whole TIP3P water images nearest the ligand bounding-box centre per frame. Continuous solute. Leg order D, H, A. Frames start at zero per phase. Occupancy counts saved samples. View rounded to six decimals in nm.",
        limits="Geometric candidates only. Acceptor chemistry unverified. Intermittent sampling cannot establish residence times, equilibrium or binding strength.",
    )
