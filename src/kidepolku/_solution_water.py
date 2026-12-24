"""Frame-wise oxygen structure and directed geometric water hydrogen bonds."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from dataclasses import dataclass
from importlib import import_module
from itertools import accumulate
from typing import TYPE_CHECKING, Any

from ._periodic import RadialDistribution
from .molecule import magnitude
from .units import Quantity, nm, one, ps

if TYPE_CHECKING:
    from .solution import SolutionRun


@dataclass(frozen=True)
class WaterStructure:
    """Water oxygen RDF and counts of water-to-water O-H...O triples per frame."""

    rdf: RadialDistribution
    times: tuple[Quantity, ...]
    hydrogen_bonds: tuple[int, ...]
    provenance: dict[str, object]


def _frame(
    np: Any,
    waters: Any,
    length: Any,
    edges: tuple[float, ...],
    cutoff: float,
    angle: float,
) -> tuple[list[int], int]:
    """Count each oxygen pair once and both possible donor directions separately."""
    if max(cutoff, edges[-1]) > np.min(length) / 2:
        raise ValueError("Water distances exceed half the current box length.")

    def nearest(v: Any) -> Any:
        return v - length * np.rint(v / length)

    oxygens = waters[:, 0]
    a, b = np.triu_indices(len(waters), 1)
    r = np.linalg.norm(nearest(oxygens[a] - oxygens[b]), axis=1)
    if np.any(r == 0):
        raise ValueError("Overlapping water oxygen sites.")
    bins = np.searchsorted(edges, r, side="right") - 1
    counts = np.bincount(bins, minlength=len(edges))[:-1].tolist()
    near = r < cutoff
    donors = np.concatenate((a[near], b[near]))
    acceptors = np.concatenate((b[near], a[near]))
    hydrogen = waters[donors, 1:]
    hd = nearest(oxygens[donors, None] - hydrogen)
    ha = nearest(oxygens[acceptors, None] - hydrogen)
    norm = np.linalg.norm(hd, axis=2) * np.linalg.norm(ha, axis=2)
    if np.any(norm == 0):
        raise ValueError("Undefined O-H...O angle.")
    cosine = np.sum(hd * ha, axis=2) / norm
    return counts, int(np.count_nonzero(cosine < math.cos(math.radians(angle))))


def measure(
    run: SolutionRun,
    edges: Sequence[Quantity],
    max_distance: Quantity,
    min_angle_degrees: float,
) -> WaterStructure:
    """Use only the water block of a completed, file-checked Kidepolku run."""
    radii = tuple(magnitude(q, nm, "Water RDF edge") for q in edges)
    cutoff = magnitude(max_distance, nm, "O-O cutoff")
    if (
        len(radii) < 2
        or radii[0] != 0
        or any(b <= a for a, b in zip(radii, radii[1:], strict=False))
    ):
        raise ValueError("Supply strictly increasing radial edges from zero.")
    if (
        cutoff <= 0
        or type(min_angle_degrees) not in (int, float)
        or not 0 < min_angle_degrees < 180
    ):
        raise ValueError(
            "Choose positive O-O distance and an angle strictly between 0 and 180 degrees."
        )
    info = json.loads((run.directory / "provenance.json").read_bytes())
    gmx = run.engine == "GROMACS"
    names = [run.trajectory.name, "system.pdb"]
    names.extend(["run.tpr", "system.top"] if gmx else ["trajectory.dcd.atoms.json"])
    hashes = {}
    for name in names:
        with (run.directory / name).open("rb") as stream:
            hashes[name] = hashlib.file_digest(stream, "sha256").hexdigest()
        if info["sha256"].get(name) != hashes[name]:
            raise ValueError(f"Changed solution file {name}.")
    n = run.water_count
    start = info["parameters"]["solute_atoms"]
    stop = start + 3 * n
    labels = [
        (row[17:20].strip(), row[12:16].strip(), row[76:78].strip())
        for row in (run.directory / "system.pdb").read_text().splitlines()
        if row.startswith(("ATOM  ", "HETATM"))
    ]
    if (
        info["engine"] != run.engine
        or info["water_count"] != n
        or n < 2
        or len(labels) != run.atom_count
        or run.atom_count != info["atom_count"]
        or labels[start:stop]
        != [("HOH", "O", "O"), ("HOH", "H1", "H"), ("HOH", "H2", "H")] * n
    ):
        raise ValueError("Changed TIP3P block or solution identity.")
    try:
        np = import_module("numpy")
        module = import_module("MDAnalysis.coordinates." + ("TRR" if gmx else "DCD"))
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[mdanalysis] to read solution files.") from exc
    reader = module.TRRReader if gmx else module.DCDReader
    scale = 1.0 if gmx else 0.1
    volumes = []
    contacts = []
    counts = [0] * (len(radii) - 1)
    with reader(str(run.trajectory), convert_units=False) as frames:
        if (
            len(frames) != len(run.times)
            or len(frames) != info["steps"] // info["stride_steps"] + 1
        ):
            raise ValueError("Solution frame count changed.")
        for i, frame in enumerate(frames):
            if (
                frame.dimensions is None
                or frame.positions.shape != (len(labels), 3)
                or not math.isclose(
                    frame.time, run.times[i].to(ps).value, rel_tol=2e-6, abs_tol=1e-10
                )
            ):
                raise ValueError("Invalid solution frame, unit cell or clock.")
            lengths = frame.dimensions[:3].astype(float) * scale
            volume = float(np.prod(lengths))
            expected = (
                run.volume[i].to(nm**3).value if run.volume else run.side.to(nm).value ** 3
            )
            target = (
                [math.cbrt(expected)] * 3
                if run.volume
                else info["parameters"].get("box_lengths_nm", [run.side.value] * 3)
            )
            if not math.isclose(volume, expected, rel_tol=3e-6) or not np.allclose(
                frame.dimensions, [*(np.array(target) / scale), 90, 90, 90], rtol=2e-6
            ):
                raise ValueError("Invalid solution cell volume or shape.")
            xyz = frame.positions[start:stop].astype(float).reshape(n, 3, 3) * scale
            if not np.isfinite(xyz).all():
                raise ValueError("Nonfinite water positions.")
            hist, number = _frame(np, xyz, lengths, radii, cutoff, min_angle_degrees)
            counts = [a + b for a, b in zip(counts, hist, strict=True)]
            contacts.append(number)
            volumes.append(volume)
    scale_factor = math.comb(n, 2) * math.fsum(1 / v for v in volumes)
    ideal = tuple(
        scale_factor * 4 * math.pi / 3 * (b**3 - a**3)
        for a, b in zip(radii, radii[1:], strict=False)
    )
    metadata = dict(
        files_sha256=hashes,
        engine=run.engine,
        water_count=n,
        first_water_index=start,
        method="TIP3P only, nearest periodic O-O distances, unique pairs in [lower, upper)",
        volumes_nm3=volumes,
        edges_nm=radii,
        discarded=0,
        uncertainty="Descriptive counts only.",
    )
    rdf = RadialDistribution(
        tuple(r * nm for r in radii),
        tuple(counts),
        ideal,
        tuple(
            (count / reference) * one
            for count, reference in zip(counts, ideal, strict=True)
        ),
        tuple(2 * c / (n * len(volumes)) for c in accumulate(counts)),
        metadata,
    )
    return WaterStructure(
        rdf,
        run.times,
        tuple(contacts),
        dict(
            metadata,
            hydrogen_bonds="Directed O-H...O triples from distinct waters. Strict distance and angle tests.",
            max_oo_nm=cutoff,
            min_oho_degrees=min_angle_degrees,
        ),
    )
