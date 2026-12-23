"""Orthorhombic nearest-image observables for labelled trajectory sites."""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from typing import TYPE_CHECKING

from ._alignment import Selection
from .molecule import magnitude
from .system import Box
from .units import Quantity, nm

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
    topology: Topology,
    donor: int,
    hydrogen: int,
    acceptor: int,
    max_distance: Quantity,
    min_angle_degrees: float,
) -> HydrogenBonds:
    """Match serials to the reviewed topology and measure the angle at hydrogen."""
    check_cells(trace)
    labels = [(a.serial, a.name, a.resid, a.resname) for a in trace.atoms]
    if labels != [(a.id, a.name, a.residue_id, a.residue_name) for a in topology.atoms]:
        raise ValueError("Topology identity or order differs from trajectory.")
    serials = [item[0] for item in labels]
    ids = (donor, hydrogen, acceptor)
    if len(set(ids)) != 3 or any(type(i) is not int or i not in serials for i in ids):
        raise ValueError("Assign three distinct PDB serials.")
    d, h, a = (serials.index(i) for i in ids)
    if trace.atoms[h].element != "H" or any(trace.atoms[i].element == "H" for i in (d, a)):
        raise ValueError("Confirm the hydrogen and two heavy sites.")
    bonded = [set(b.atom_ids) for b in topology.bonds if hydrogen in b.atom_ids]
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
            topology_sha256=topology.source_sha256,
            files_sha256=dict(trace.files_sha256),
            frames=trace.frame_indices,
            uncertainty="Descriptive events only.",
        ),
    )
