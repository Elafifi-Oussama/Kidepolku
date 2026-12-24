"""Structural observations on the verified OpenMM prepared-chain NPT trajectory."""

from __future__ import annotations

import io
import json
import math
import struct
from collections import defaultdict
from collections.abc import Iterator
from importlib import import_module
from pathlib import Path
from typing import Any
from xml.etree import ElementTree

from ._complex_stability import _screen
from ._profiles import radii
from ._protein_checkpoint import _bytes, verified_blocks
from .openmm_backend import ProteinRun
from .preparation import _identity
from .system import Box
from .trajectory import AtomIdentity, SiteData, Trajectory, TrajectoryFrame
from .units import Quantity, fs, g_per_mol, nm, ps

Data = dict[str, Any]


def _sites(root: Path, info: Data, app: Any) -> SiteData:
    """Match the exact prepared order to the first particles of the solvated system."""
    r = info["preparation"]
    prep = json.loads(_bytes(root, info, "preparation.json"))
    top = app.PDBFile(io.StringIO(_bytes(root, info, "protein.pdb").decode())).topology
    wet = app.PDBFile(io.StringIO(_bytes(root, info, "solvated.pdb").decode())).topology
    protein = list(top.atoms())
    labels = [(_identity(a), int(a.id), a.element.symbol) for a in protein]
    n = len(labels)
    if (
        top.getNumChains() != 1
        or prep["output_sha256"] != r["prepared_sha256"]
        or n != r["protein_atoms"]
        or wet.getNumAtoms() != r["total_atoms"]
        or top.getNumResidues() != r["residues"]
        or {key: serial for key, serial, _ in labels} != prep["exported_serials"]
        or labels
        != [(_identity(a), int(a.id), a.element.symbol) for a in list(wet.atoms())[:n]]
        or [a.index for a in protein if a.name == "CA" and a.element.symbol == "C"]
        != r["ca_indices"]
    ):
        raise ValueError("The solvated protein no longer matches the ordered preparation.")
    atoms = tuple(
        AtomIdentity(
            int(a.id),
            a.name,
            a.element.symbol,
            a.residue.chain.id,
            int(a.residue.id),
            a.residue.name,
        )
        for a in protein
    )
    # Read particle masses directly. The engine can use masses different from element averages.
    try:
        particles = ElementTree.fromstring(_bytes(root, info, "npt.xml")).findall(
            "./Particles/Particle"
        )
        masses = [float(p.attrib["mass"]) for p in particles[:n]]
    except (ElementTree.ParseError, KeyError, ValueError) as exc:
        raise ValueError("Invalid NPT system or particle masses.") from exc
    if len(particles) != r["total_atoms"] or not all(
        math.isfinite(x) and x > 0 for x in masses
    ):
        raise ValueError("Require one positive OpenMM mass per protein particle.")
    return SiteData(
        atoms,
        tuple(x * g_per_mol for x in masses),
        tuple((int(i.id), int(j.id)) for i, j in top.bonds()),
        info["sha256"]["protein.pdb"],
    )


def _header(path: Path, n: int, frames: int, first: int, timestep_fs: float) -> None:
    """Check the little-endian OpenMM DCD layout before invoking the native reader."""
    with path.open("rb") as stream:
        raw = stream.read(276)
    if (
        len(raw) != 276
        or struct.unpack_from("<i4siii", raw) != (84, b"CORD", frames, first, 5)
        or struct.unpack_from("<i", raw, 48)[0] != 1
        or struct.unpack_from("<iii", raw, 264) != (4, n, 4)
        or not math.isclose(
            struct.unpack_from("<f", raw, 44)[0] * 0.04888821,
            timestep_fs / 1000,
            rel_tol=1e-6,
        )
        or path.stat().st_size != 276 + frames * (56 + 3 * (8 + 4 * n))
    ):
        raise ValueError("Unexpected OpenMM DCD atom count, layout or sample clock.")


def _chunks(
    run: ProteinRun, info: Data, sites: SiteData, md: Any, np: Any, skip: int
) -> Iterator[Trajectory]:
    """Read only the protein prefix in small batches, keeping the writer's step clock."""
    data = run.measurements
    steps = data["steps"]
    volumes = data["metrics"]["volume"]["values"]
    _header(
        run.trajectory,
        info["preparation"]["total_atoms"],
        len(steps),
        steps[0],
        info["timestep_fs"],
    )
    indices = np.arange(len(sites.atoms), dtype=np.int32)
    with md.formats.DCDTrajectoryFile(str(run.trajectory)) as reader:
        if len(reader) != len(steps):
            raise ValueError("DCD frame count differs from the NPT record.")
        for start in range(0, len(steps), 25):
            size = min(25, len(steps) - start)
            coords, lengths, angles = reader.read(n_frames=size, atom_indices=indices)
            # MDTraj's low-level DCD reader returns angstroms. Never use its frame index as time.
            xyz = coords.astype(float) / 10
            cells = lengths.astype(float) / 10
            sides = np.cbrt(volumes[start : start + size])
            if (
                xyz.shape != (size, len(indices), 3)
                or not np.isfinite(xyz).all()
                or not np.allclose(angles, 90, rtol=0, atol=1e-4)
                or not np.allclose(cells, sides[:, None], rtol=0, atol=2e-6)
            ):
                raise ValueError("DCD coordinates or cells differ from the NPT record.")
            frames = []
            for j, points in enumerate(xyz):
                i = start + j
                if i < skip:
                    continue
                frames.append(
                    TrajectoryFrame(
                        i,
                        steps[i],
                        data["times_ps"][i] * ps,
                        tuple(
                            (float(x) * nm, float(y) * nm, float(z) * nm)
                            for x, y, z in points
                        ),
                        Box.cubic(float(cells[j, 0]) * nm),
                        atoms=sites.atoms,
                    )
                )
            if frames:
                yield Trajectory(
                    sites.atoms,
                    tuple(frames),
                    info["sha256"],
                    md.__version__,
                    site_data=sites,
                )


def analyze(blocks: tuple[ProteinRun, ...], discard: int) -> Data:
    """Combine consecutive samples before fitting, counting events or estimating uncertainty."""
    checked = verified_blocks(blocks, discard)
    try:
        app, md, np = map(import_module, ("openmm.app", "mdtraj", "numpy"))
    except ImportError as exc:
        raise RuntimeError(
            "Install kidepolku[openmm,mdtraj] for protein stability analysis."
        ) from exc
    if md.__version__ != "1.11.2":
        raise ValueError("Use MDTraj 1.11.2 for protein stability analysis.")
    first, source = checked[0]
    sites = _sites(first.directory, source, app)
    ca = source["preparation"]["ca_indices"]
    atoms = tuple(sites.atoms[i] for i in ca)
    indices = tuple(range(len(sites.atoms)))
    masses = tuple(q.value for q in sites.masses)
    history: list[TrajectoryFrame] = []
    sizes: list[Quantity] = []
    codes: list[str] = []
    events: dict[tuple[int, ...], list[int]] = defaultdict(list)
    skip = discard
    for run, info in checked:
        for chunk in _chunks(run, info, sites, md, np, skip):
            protein = chunk.protein(whole=True)
            codes.extend(protein.secondary_structure())
            sizes.extend(radii(chunk.frames, indices, masses))
            for hit in protein.backbone_hbonds(
                max_distance=0.35 * nm, min_angle_degrees=150
            ):
                serials = hit.provenance["serials_DHA"]
                assert isinstance(serials, tuple)
                events[serials].extend(
                    len(history) + i for i, e in enumerate(hit.events) if e.present
                )
            for frame in chunk.frames:
                history.append(
                    TrajectoryFrame(
                        len(history),
                        frame.step,
                        frame.time,
                        tuple(frame.positions[i] for i in ca),
                        atoms=atoms,
                    )
                )
        skip = max(0, skip - len(run.thermo))
    path = Trajectory(atoms, tuple(history), {}, md.__version__)
    selected = path.select(atom_name="CA")
    values = path.rmsf(selected, fit=selected, reference=0).values
    counts = [0] * len(history)
    names = {a.serial: f"{a.resname}{a.resid} {a.name}" for a in sites.atoms}
    pairs = []
    for ids, frames in sorted(events.items(), key=lambda entry: (-len(entry[1]), entry[0])):
        for index in frames:
            counts[index] += 1
        pairs.append(
            dict(
                atom_ids=list(ids),
                names=[names[i] for i in ids],
                present_frames=frames,
                occupancy=len(frames) / len(history),
            )
        )
    return dict(
        frames=len(history),
        discarded_samples=discard,
        steps=[f.step for f in history],
        times_ps=[f.time.value for f in history],
        labels=[f"{a.chain} {a.resname}{a.resid}" for a in atoms],
        ca_ids=[a.serial for a in atoms],
        residue_numbers=[a.resid for a in atoms],
        ca_rmsf_nm=[q.value for q in values],
        gyration=_screen(sizes, 5 * source["timestep_fs"] * fs),
        backbone=dict(counts=counts, pairs=pairs, cutoff_nm=0.35, angle_deg=150),
        dssp=codes,
        provenance=dict(
            block_sha256=[run._record_sha256 for run, _ in checked],
            dcd_sha256=[info["sha256"]["npt.dcd"] for _, info in checked],
            system_sha256=source["sha256"]["npt.xml"],
            protein_sha256=source["sha256"]["protein.pdb"],
            preparation_sha256=source["sha256"]["preparation.json"],
            protein_atoms=len(indices),
            mass_g_mol=math.fsum(masses),
            openmm=source["build"],
            mdtraj=md.__version__,
            numpy=np.__version__,
            coordinates="OpenMM DCD Å divided by 10. Whole protein only. Each frame uses its own cubic box.",
            rmsf="Uniform Cα Kabsch fit to first retained sample. Population RMSF around each fitted site mean.",
            gyration="All protein particles about instantaneous centre of mass, weighted by NPT system masses.",
            backbone="Explicit backbone N–H···O triples separated by at least two residues. N-centred minimum image. N–O < 0.35 nm and N–H–O > 150°. Zero-based retained frame indices.",
            dssp="Simplified MDTraj DSSP per frame. H helix, E extended, C other.",
        ),
        limits="Descriptive NPT window. A short trajectory cannot establish equilibrium, structural stability or bond lifetimes.",
    )
