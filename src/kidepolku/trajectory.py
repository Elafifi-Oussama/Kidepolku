"""Eager, order-checked import of a labelled PDB and a two-frame DCD."""

from __future__ import annotations

import hashlib
import io
import json
from collections.abc import Mapping
from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
from types import MappingProxyType

from .units import Quantity, angstrom


@dataclass(frozen=True)
class AtomIdentity:
    """One labelled PDB site in coordinate order, independent of serial sorting."""

    serial: int
    name: str
    element: str
    chain: str
    resid: int
    resname: str

    def __post_init__(self) -> None:
        labels = (self.name, self.element, self.chain, self.resname)
        if (
            type(self.serial) is not int
            or type(self.resid) is not int
            or not all(isinstance(s, str) and s.strip() for s in labels)
        ):
            raise ValueError("Supply complete atom identity labels and integer IDs.")


@dataclass(frozen=True)
class TrajectoryFrame:
    """A zero-based reader index and a snapshot in the writer's atom order."""

    index: int
    positions: tuple[tuple[Quantity, Quantity, Quantity], ...]


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _atom_map(raw: bytes, digest: str) -> tuple[AtomIdentity, ...]:
    try:
        record = json.loads(raw)
        expected_hash = record["dcd_sha256"]
        unit = record["length_unit"]
        atoms = tuple(AtomIdentity(**a) for a in record["atoms"])
    except (ValueError, KeyError, TypeError) as exc:
        raise ValueError(
            "Invalid DCD atom map. Supply the original writer's labels."
        ) from exc
    if expected_hash != digest:
        raise ValueError(
            "DCD SHA-256 differs from the writer's atom map. Check the export."
        )
    if unit != "angstrom":
        raise ValueError("The DCD atom map must declare length_unit as angstrom.")
    if not atoms or len({a.serial for a in atoms}) != len(atoms):
        raise ValueError("Empty atom map or duplicate serials in the writer's atom map.")
    return atoms


def _check_pdb(text: str) -> None:
    # MDAnalysis can assign missing serials or residue numbers. Reject before guessing.
    for line in text.splitlines():
        if line.startswith("MODEL"):
            raise ValueError("Use a single labelled PDB without MODEL records.")
        if line.startswith(("ATOM  ", "HETATM")):
            if not line[6:11].strip().isdigit() or not line[22:26].strip().isdigit():
                raise ValueError(
                    "PDB labels require explicit decimal serial and residue IDs."
                )
            if not line[76:78].strip() or line[16:17].strip() or line[26:27].strip():
                raise ValueError(
                    "Use labelled PDB elements without alternate sites or insertion codes."
                )


def _check_order(
    atoms: tuple[AtomIdentity, ...], expected: tuple[AtomIdentity, ...]
) -> None:
    if len(atoms) != len(expected):
        raise ValueError(
            f"PDB/DCD atom count is {len(atoms)} but the writer mapped {len(expected)}."
        )
    if len({a.serial for a in atoms}) != len(atoms):
        raise ValueError("PDB contains duplicate atom serials. Supply unique labels.")
    if atoms == expected:
        return
    if set(atoms) == set(expected):
        raise ValueError("PDB atom order differs from the DCD. Use the export order.")
    for i, (actual, source) in enumerate(zip(atoms, expected, strict=True), start=1):
        if actual != source:
            raise ValueError(
                f"PDB atom identity at site {i} is {actual}. The DCD writer recorded {source}."
            )


@dataclass(frozen=True)
class Trajectory:
    """Two verified coordinate snapshots. Frame indices do not imply physical time."""

    atoms: tuple[AtomIdentity, ...]
    frames: tuple[TrajectoryFrame, ...]
    files_sha256: Mapping[str, str]
    reader_version: str

    @property
    def frame_indices(self) -> tuple[int, ...]:
        """Return the zero-based indices read from the DCD."""
        return tuple(frame.index for frame in self.frames)

    @classmethod
    def open(
        cls, topology: str | Path, path: str | Path, reader: str = "MDAnalysis"
    ) -> Trajectory:
        """Read a PDB and DCD with a trusted writer-supplied <path>.atoms.json.

        DCD coordinates have no site labels. The map binds the exact DCD bytes
        to ordered identities at export. Never infer that map from the PDB
        being checked. No partial frames are exposed on failure.
        """
        if reader.casefold() != "mdanalysis":
            raise ValueError("Only the MDAnalysis reader supports this PDB/DCD profile.")
        pdb, dcd = Path(topology), Path(path)
        if pdb.suffix.lower() != ".pdb" or dcd.suffix.lower() != ".dcd":
            raise ValueError("Supply a labelled .pdb topology and .dcd trajectory.")
        sidecar = dcd.with_name(dcd.name + ".atoms.json")
        try:
            mapping = sidecar.read_bytes()
        except FileNotFoundError as exc:
            raise ValueError(
                f"Missing writer's atom map {sidecar.name}. DCD alone cannot prove atom order."
            ) from exc
        digest = _digest(dcd)
        expected = _atom_map(mapping, digest)
        raw = pdb.read_bytes()
        text = raw.decode("ascii")
        _check_pdb(text)
        try:
            mda = import_module("MDAnalysis")
        except ImportError as exc:
            raise RuntimeError(
                "Install the optional 'kidepolku[mdanalysis]' extra."
            ) from exc

        # Universe checks the topology against the actual DCD atom count.
        universe = mda.Universe(
            io.StringIO(text),
            str(dcd),
            topology_format="PDB",
            format="DCD",
            to_guess=(),
            convert_units=False,
        )
        with universe.trajectory as stream:
            atoms = tuple(
                AtomIdentity(
                    int(a.id), a.name, a.element, a.chainID, int(a.resid), a.resname
                )
                for a in universe.atoms
            )
            _check_order(atoms, expected)
            if len(stream) != 2:
                raise ValueError("This DCD profile requires exactly two frames.")
            # Copy each timestep before the reader advances its coordinate buffer.
            frames = tuple(
                TrajectoryFrame(
                    int(ts.frame),
                    tuple(
                        (float(x) * angstrom, float(y) * angstrom, float(z) * angstrom)
                        for x, y, z in ts.positions
                    ),
                )
                for ts in stream
            )
        if tuple(f.index for f in frames) != (0, 1) or _digest(dcd) != digest:
            raise ValueError("Incomplete or changed DCD. Supply the original two frames.")
        hashes = {
            pdb.name: hashlib.sha256(raw).hexdigest(),
            dcd.name: digest,
            sidecar.name: hashlib.sha256(mapping).hexdigest(),
        }
        return cls(atoms, frames, MappingProxyType(hashes), mda.__version__)
