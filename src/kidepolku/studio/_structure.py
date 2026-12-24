"""Small mapped protein reports and inspectable coordinate frames for Studio."""

from __future__ import annotations

import math

from .._alignment import Selection
from ..trajectory import AtomIdentity, Trajectory
from ..units import nm, ps
from ._science import Data, _number


def _label(site: AtomIdentity) -> str:
    return f"{site.chain} {site.resname}{site.resid} {site.name} (#{site.serial})"


def alpha_carbons(trace: Trajectory) -> Selection:
    """Keep ordered carbon sites named CA, checking chain and residue keys."""
    sites = trace.select(atom_name="CA", element="C")
    if len({(a.chain, a.resid) for a in sites.atoms}) != len(sites.indices):
        raise ValueError("Require one Cα per chain and residue number.")
    return sites


def contact_map(trace: Trajectory, data: Data) -> Data:
    """Count all distinct Cα pairs, with a masked diagonal and ordered labels."""
    sites = alpha_carbons(trace)
    n = len(sites.indices)
    if not 2 <= n <= 200 or math.comb(n, 2) * len(trace.frames) > 250_000:
        raise ValueError("Use 2–200 Cα sites and at most 250,000 pair checks.")
    cutoff = _number(data["cutoff_nm"], 1e-9, 1e6, "Cα contact cutoff in nm")
    table = trace.contacts(sites, sites, cutoff * nm, exclude_same_residue=True)
    order = {index: i for i, index in enumerate(sites.indices)}
    matrix: list[list[int | None]] = [[None] * n for _ in range(n)]
    for (a, b), count in zip(table.pairs, table.counts, strict=True):
        i, j = order[a], order[b]
        matrix[i][j] = matrix[j][i] = count
    return dict(
        title="Cα contact map",
        unit="fraction",
        method="Minimum image · distance < cutoff · all distinct Cα pairs",
        labels=[f"{a.chain} {a.resname}{a.resid}" for a in sites.atoms],
        atom_ids=[a.serial for a in sites.atoms],
        counts=matrix,
        cutoff_nm=cutoff,
        pairs_seen=sum(x > 0 for x in table.counts),
        persistent_pairs=sum(x == len(trace.frames) for x in table.counts),
        provenance=table.provenance,
        warnings=[
            "Each cell gives the fraction of saved frames below the cutoff. Includes sequence neighbors. Diagonal excluded."
        ],
    )


def hydrogen_bond(trace: Trajectory, sites: Selection, data: Data) -> Data:
    """Report one explicitly assigned triple, including failures of either criterion."""
    if len(sites.atoms) != 3:
        raise ValueError("Supply the donor, hydrogen and acceptor serials in order.")
    d, h, a = [x.serial for x in sites.atoms]
    cutoff = _number(data["cutoff_nm"], 1e-9, 1e6, "Donor–acceptor cutoff in nm")
    angle = _number(data["angle_deg"], 0, 180, "Minimum angle in degrees")
    result = trace.hbonds(
        donor=d, hydrogen=h, acceptor=a, max_distance=cutoff * nm, min_angle_degrees=angle
    )
    return dict(
        title="Hydrogen bond",
        unit="nm",
        method="Donor–acceptor distance and angle at H · strict thresholds",
        labels=[_label(x) for x in sites.atoms],
        atom_ids=[d, h, a],
        cutoff_nm=cutoff,
        angle_deg=angle,
        occupancy=result.occupancy,
        times_ps=[e.time.to(ps).value for e in result.events],
        steps=[f.step for f in trace.frames],
        values=[e.distance.to(nm).value for e in result.events],
        angles_deg=[e.angle_degrees for e in result.events],
        present=[e.present for e in result.events],
        provenance=result.provenance,
        warnings=[
            "Geometric occupancy of the assigned triple. Verify the chemistry and protonation. No lifetime or independent-sample uncertainty."
        ],
    )


def movie(trace: Trajectory, sites: Selection, data: Data) -> Data:
    """Keep selected 3D coordinates in stored order, with no interpolation or fitting."""
    mode = data["coordinates"]
    if mode not in ("saved", "continuous"):
        raise ValueError("Choose saved or continuous coordinates explicitly.")
    if mode == "continuous":
        if trace.frames[0].image_flags is None:
            raise ValueError("Continuous playback requires image flags for every frame.")
        trace = trace.unwrap()
    ca = data["sites"] == "CA"
    if ca and mode != "continuous":
        raise ValueError("Choose continuous coordinates for a Cα trace.")
    ids = [a.serial for a in sites.atoms]
    rank = {serial: i + 1 for i, serial in enumerate(ids)}
    links = []
    if ca:
        for i, (a, b) in enumerate(zip(sites.atoms, sites.atoms[1:], strict=False), 1):
            if a.chain == b.chain and a.resid + 1 == b.resid:
                links.append((i, i + 1))
        method = "Cα guide links between consecutive residue numbers within each chain"
    elif trace.site_data is not None and mode == "continuous":
        links = [
            (rank[i], rank[j]) for i, j in trace.site_data.bonds if i in rank and j in rank
        ]
        method = "Writer-declared bonds within the selected sites"
    else:
        method = "Point cloud without inferred bonds"
    return dict(
        title="Trajectory viewer",
        unit="nm",
        method=method,
        coordinates=mode,
        ca=ca,
        labels=[
            _label(a) if data["source"] == "dcd" else f"Atom ID {a.serial}"
            for a in sites.atoms
        ],
        atom_ids=ids,
        symbols=[a.element for a in sites.atoms],
        links=links,
        steps=[f.step for f in trace.frames],
        times_ps=[f.time.to(ps).value for f in trace.frames],
        positions_nm=[
            [[x.to(nm).value for x in f.positions[i]] for i in sites.indices]
            for f in trace.frames
        ],
        warnings=[
            "Saved positions may jump across cell faces."
            if mode == "saved"
            else "Image counters restore continuity. Check that the starting structure is whole."
        ],
    )
