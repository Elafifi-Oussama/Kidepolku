"""Writer evidence for monatomic fixed-cell OpenMM DCD trajectories."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from importlib import import_module
from pathlib import Path
from typing import Any, TextIO

from ._portable import State
from .trajectory import AtomIdentity
from .units import fs, ps


def write_labels(directory: Path, symbol: str, state: State, mapping: TextIO) -> None:
    """Bind the engine's particle order to decimal PDB serials and writer labels."""
    labels = []
    with (directory / "system.pdb").open("x", encoding="ascii") as pdb:
        for i, point in enumerate(state.positions):
            chain = chr(ord("A") + i // 9999)
            site = AtomIdentity(i + 1, symbol, symbol, chain, i % 9999 + 1, "LJ")
            labels.append(asdict(site))
            xyz = "".join(
                f"{10 * (x % side):8.3f}" for x, side in zip(point, state.box, strict=True)
            )
            if len(xyz) != 24:
                raise ValueError("Initial coordinates exceed the PDB 8.3 field width.")
            pdb.write(
                f"HETATM{site.serial:5d} {site.name:<4} {site.resname:>3} "
                f"{chain}{site.resid:4d}    {xyz}  1.00  0.00          {symbol:>2}\n"
            )
        pdb.write("END\n")
    header = dict(
        atoms=labels,
        length_unit="angstrom",
        time_origin_step=0,
        stride_steps=1,
        timestep_fs=(state.dt * ps).to(fs).value,
    )
    mapping.write(json.dumps(header, allow_nan=False)[:-1] + ', "image_flags": [\n')


def write_frame(
    dcd: Any, mapping: TextIO, step: int, positions_nm: Any, state: State
) -> None:
    """Wrap the actual continuous integrator state, retaining absolute image counters."""
    np = import_module("numpy")
    if not np.isfinite(positions_nm).all():
        raise ValueError("Nonfinite OpenMM coordinates.")
    images, wrapped = np.divmod(positions_nm, state.box)
    # DCD stores single-precision angstroms. A point rounded onto the
    # upper face belongs to the lower face in the next periodic image.
    edge = (10 * wrapped).astype(np.float32) >= (10 * np.asarray(state.box)).astype(
        np.float32
    )
    images[edge] += 1
    wrapped[edge] = 0
    if not np.all(np.abs(images) < 2**53):
        raise ValueError("Periodic image counters exceed exact integer precision.")
    dcd.writeModel(wrapped)
    if step:
        mapping.write(",\n")
    json.dump(images.astype(np.int64).tolist(), mapping, separators=(",", ":"))


def finish_map(path: Path, mapping: TextIO) -> None:
    """Bind the map after the last write and final DCD header update."""
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    mapping.write('], "dcd_sha256": "' + digest + '"}\n')
