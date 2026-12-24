"""Orthorhombic nearest-image observables for labelled trajectory sites."""

from __future__ import annotations

import math
from bisect import bisect_right
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate, combinations
from typing import TYPE_CHECKING

from ._alignment import Selection
from .molecule import magnitude
from .system import Box
from .units import Quantity, nm, one

if TYPE_CHECKING:
    from .topology import Topology
    from .trajectory import Trajectory, TrajectoryFrame


@dataclass(frozen=True)
class Contacts:
    """Unique unordered zero-based pairs with pair-major distances and occupancies."""

    pairs: tuple[tuple[int, int], ...]
    times: tuple[Quantity, ...]
    distances: tuple[tuple[Quantity, ...], ...]
    counts: tuple[int, ...]
    occupancy: tuple[float, ...]
    provenance: dict[str, object]


def check_cells(trace: Trajectory, *groups: Selection) -> None:
    """Require intact periodic axes and stable identities for every selected site."""
    if (
        not trace.frames
        or trace.alignments
        or any(not isinstance(f.box, Box) for f in trace.frames)
    ):
        raise ValueError("Require orthorhombic cells in every frame before fitting.")
    if any(not isinstance(g, Selection) or g.topology != trace.atoms for g in groups):
        raise ValueError("Supply selections with the same ordered atom identities.")


def image(frame: TrajectoryFrame, i: int, j: int) -> tuple[Fraction, ...]:
    """Take the closest displacement j minus i in decimal nm before thresholding."""
    assert frame.box is not None
    result = []
    for a, b, side in zip(
        frame.positions[i], frame.positions[j], frame.box.lengths_nm, strict=True
    ):
        delta = Fraction(str(b.to(nm).value)) - Fraction(str(a.to(nm).value))
        length = Fraction(str(side))
        result.append(delta - length * round(delta / length))
    return tuple(result)


def contacts(
    trace: Trajectory,
    a: Selection,
    b: Selection,
    cutoff: Quantity,
    exclude_same_residue: bool,
) -> Contacts:
    """Count strict contacts once per pair and frame, with explicit residue policy."""
    check_cells(trace, a, b)
    radius = magnitude(cutoff, nm, "Contact cutoff")
    if radius <= 0 or type(exclude_same_residue) is not bool:
        raise ValueError("Specify a positive cutoff and residue exclusion policy.")
    residues = [(atom.chain, atom.resid) for atom in trace.atoms]
    pairs = tuple(
        sorted(
            {
                (min(i, j), max(i, j))
                for i in a.indices
                for j in b.indices
                if i != j and (not exclude_same_residue or residues[i] != residues[j])
            }
        )
    )
    if not pairs:
        raise ValueError("No distinct site pairs remain.")
    distances = []
    counts = []
    limit = Fraction(str(radius)) ** 2
    for i, j in pairs:
        squared = [sum(d * d for d in image(f, i, j)) for f in trace.frames]
        distances.append(tuple(math.sqrt(r2) * nm for r2 in squared))
        counts.append(sum(r2 < limit for r2 in squared))
    return Contacts(
        pairs,
        tuple(f.time for f in trace.frames),
        tuple(distances),
        tuple(counts),
        tuple(n / len(trace.frames) for n in counts),
        dict(
            method="minimum image, strict <, unordered distinct pairs",
            cutoff_nm=radius,
            exclude_same_residue=exclude_same_residue,
            groups=[a.indices, b.indices],
            frames=trace.frame_indices,
            files_sha256=dict(trace.files_sha256),
            transforms=trace.transforms,
            uncertainty="Descriptive counts only.",
        ),
    )


@dataclass(frozen=True)
class HydrogenBondEvent:
    """One evaluated frame, including rejected geometries."""

    frame: int
    time: Quantity
    distance: Quantity
    angle_degrees: float
    within_distance: bool
    above_angle: bool

    @property
    def present(self) -> bool:
        """Both strict geometric criteria must hold."""
        return self.within_distance and self.above_angle


@dataclass(frozen=True)
class HydrogenBonds:
    """Geometric evidence for one explicitly assigned D–H···A triple."""

    events: tuple[HydrogenBondEvent, ...]
    occupancy: float
    provenance: dict[str, object]


def hbonds(
    trace: Trajectory,
    topology: Topology | None,
    donor: int,
    hydrogen: int,
    acceptor: int,
    max_distance: Quantity,
    min_angle_degrees: float,
) -> HydrogenBonds:
    """Match serials to the reviewed topology and measure the angle at hydrogen."""
    check_cells(trace)
    labels = [(a.serial, a.name, a.resid, a.resname) for a in trace.atoms]
    if topology is None:
        if trace.site_data is None:
            raise ValueError(
                "Supply an explicit topology or a trusted writer map with bonds."
            )
        edges = [set(edge) for edge in trace.site_data.bonds]
        digest = trace.site_data.source_sha256
    else:
        if labels != [(a.id, a.name, a.residue_id, a.residue_name) for a in topology.atoms]:
            raise ValueError("Topology identity or order differs from trajectory.")
        edges = [set(b.atom_ids) for b in topology.bonds]
        digest = topology.source_sha256
    serials = [item[0] for item in labels]
    ids = (donor, hydrogen, acceptor)
    if len(set(ids)) != 3 or any(type(i) is not int or i not in serials for i in ids):
        raise ValueError("Assign three distinct PDB serials.")
    d, h, a = (serials.index(i) for i in ids)
    if trace.atoms[h].element != "H" or any(trace.atoms[i].element == "H" for i in (d, a)):
        raise ValueError("Confirm the hydrogen and two heavy sites.")
    bonded = [edge for edge in edges if hydrogen in edge]
    if bonded != [{donor, hydrogen}]:
        raise ValueError("Require one assigned donor–hydrogen bond.")
    cutoff = magnitude(max_distance, nm, "D–A cutoff")
    if (
        cutoff <= 0
        or type(min_angle_degrees) not in (int, float)
        or not 0 < min_angle_degrees < 180
    ):
        raise ValueError("Supply a positive distance and an angle in (0, 180) degrees.")
    events = []
    for f in trace.frames:
        assert f.box is not None
        dh, da = image(f, d, h), image(f, d, a)
        if any(
            2 * abs(x) == Fraction(str(length))
            for v in (dh, da)
            for x, length in zip(v, f.box.lengths_nm, strict=True)
        ):
            raise ValueError("Ambiguous half-cell image for angle.")
        hd = tuple(-x for x in dh)
        ha = tuple(y - x for x, y in zip(dh, da, strict=True))
        norm = math.hypot(*hd) * math.hypot(*ha)
        if norm == 0 or not any(da):
            raise ValueError("Coincident sites give undefined geometry.")
        cosine = math.fsum(x * y for x, y in zip(hd, ha, strict=True)) / norm
        angle = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
        squared = sum(x * x for x in da)
        events.append(
            HydrogenBondEvent(
                f.index,
                f.time,
                math.sqrt(squared) * nm,
                angle,
                squared < Fraction(str(cutoff)) ** 2,
                angle > min_angle_degrees,
            )
        )
    return HydrogenBonds(
        tuple(events),
        sum(e.present for e in events) / len(events),
        dict(
            method="D-centred minimum images, D-A < cutoff and D-H-A > threshold",
            serials_DHA=ids,
            max_distance_nm=cutoff,
            min_angle_degrees=min_angle_degrees,
            topology_sha256=digest,
            files_sha256=dict(trace.files_sha256),
            frames=trace.frame_indices,
            uncertainty="Descriptive events only.",
        ),
    )


@dataclass(frozen=True)
class RadialDistribution:
    """Unique pair counts, ideal pair counts, dimensionless RDF and cumulative neighbours."""

    edges: tuple[Quantity, ...]
    counts: tuple[int, ...]
    ideal: tuple[float, ...]
    values: tuple[Quantity, ...]
    coordination: tuple[float, ...]
    provenance: dict[str, object]


def _count_shells(
    frame: TrajectoryFrame,
    indices: tuple[int, ...],
    radii: tuple[float, ...],
    counts: list[int],
) -> None:
    """Scale decimal nm to integers once per frame for exact squared comparisons."""
    assert frame.box is not None
    xyz = [Fraction(str(x.to(nm).value)) for i in indices for x in frame.positions[i]]
    lengths = [Fraction(str(x)) for x in frame.box.lengths_nm]
    edges = [Fraction(str(x)) for x in radii]
    scale = math.lcm(*(x.denominator for x in xyz + lengths + edges))

    def scaled(value: Fraction) -> int:
        return value.numerator * (scale // value.denominator)

    lx, ly, lz = map(scaled, lengths)
    boundaries = [scaled(x) ** 2 for x in edges]
    points = iter(map(scaled, xyz))
    for (x, y, z), (a, b, c) in combinations(zip(points, points, points, strict=True), 2):
        dx, dy, dz = (x - a) % lx, (y - b) % ly, (z - c) % lz
        r2 = min(dx, lx - dx) ** 2 + min(dy, ly - dy) ** 2 + min(dz, lz - dz) ** 2
        if r2 < boundaries[-1]:
            counts[bisect_right(boundaries, r2) - 1] += 1


def rdf(
    trace: Trajectory, sites: Selection, edges: Sequence[Quantity]
) -> RadialDistribution:
    """Normalize once-counted nearest pairs by the summed per-frame ideal shell counts."""
    check_cells(trace, sites)
    n = len(sites.indices)
    if n < 2 or len({a.element for a in sites.atoms}) != 1:
        raise ValueError("Select at least two sites of one element.")
    radii = tuple(magnitude(q, nm, "RDF edge") for q in edges)
    if (
        len(radii) < 2
        or radii[0] != 0
        or any(b <= a for a, b in zip(radii, radii[1:], strict=False))
    ):
        raise ValueError("Supply strictly increasing radial edges from zero.")
    counts = [0] * (len(radii) - 1)
    volumes = []
    for frame in trace.frames:
        assert frame.box is not None
        if radii[-1] > min(frame.box.lengths_nm) / 2:
            raise ValueError("A shell extends beyond half the shortest cell length.")
        volumes.append(frame.box.volume.to(nm**3).value)
        _count_shells(frame, sites.indices, radii, counts)
    scale = math.comb(n, 2) * math.fsum(1 / v for v in volumes)
    ideal = tuple(
        scale * 4 * math.pi / 3 * (b**3 - a**3)
        for a, b in zip(radii, radii[1:], strict=False)
    )
    return RadialDistribution(
        tuple(x * nm for x in radii),
        tuple(counts),
        ideal,
        tuple((c / q) * one for c, q in zip(counts, ideal, strict=True)),
        tuple(2 * c / (n * len(trace.frames)) for c in accumulate(counts)),
        dict(
            method="single element, unique pairs, exclude self only, [lower, upper)",
            selection=sites.indices,
            edges_nm=radii,
            pair_count_per_frame=math.comb(n, 2),
            volumes_nm3=volumes,
            frames=trace.frame_indices,
            normalization="sum over frames of N(N-1) shell_volume/(2V)",
            files_sha256=dict(trace.files_sha256),
            transforms=trace.transforms,
            uncertainty="Descriptive counts only.",
        ),
    )
