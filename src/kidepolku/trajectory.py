"""Order-checked PDB/DCD import, no-jump paths and rigid alignment."""

from __future__ import annotations

import hashlib
import io
import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from importlib import import_module
from pathlib import Path
from types import MappingProxyType

from ._alignment import Alignment, Selection, kabsch
from ._periodic import Contacts, HydrogenBonds, RadialDistribution, contacts, hbonds, rdf
from ._profiles import Gyration, RMSFProfile, gyration, rmsf
from ._protein import ProteinAnalysis
from ._rmsd import RMSDSeries, measure_rmsd
from .diffusion import MSDSeries, measure_msd
from .system import Box
from .topology import Topology
from .units import Quantity, angstrom, fs, g_per_mol, nm, ps

_READER_VERSION = "2.11.0"
_Images = tuple[tuple[int, int, int], ...]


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
    """Reader index, absolute step, time in ps and ordered positions in nm."""

    index: int
    step: int
    time: Quantity
    positions: tuple[tuple[Quantity, Quantity, Quantity], ...]
    box: Box | None = None
    image_flags: _Images | None = None
    atoms: tuple[AtomIdentity, ...] = ()


def _box(dimensions: Sequence[float] | None) -> Box | None:
    if dimensions is None:
        return None
    x, y, z, alpha, beta, gamma = dimensions
    if (alpha, beta, gamma) != (90, 90, 90):
        raise ValueError(
            "Only orthorhombic DCD cells with three 90-degree angles are supported."
        )
    return Box.orthorhombic(
        (float(x) * angstrom).to(nm),
        (float(y) * angstrom).to(nm),
        (float(z) * angstrom).to(nm),
    )


def _images(raw: object, count: int) -> tuple[_Images, ...]:
    if not isinstance(raw, list) or len(raw) < 2:
        raise ValueError("Supply image flags for at least two frames.")
    frames = []
    for frame in raw:
        if not isinstance(frame, list) or len(frame) != count:
            raise ValueError("Supply image flags for each atom in DCD order.")
        sites = []
        for xyz in frame:
            if (
                not isinstance(xyz, list)
                or len(xyz) != 3
                or any(type(i) is not int for i in xyz)
            ):
                raise ValueError("Each atom needs three integer image flags.")
            sites.append((xyz[0], xyz[1], xyz[2]))
        frames.append(tuple(sites))
    return tuple(frames)


@dataclass(frozen=True)
class _Clock:
    """Writer settings. The origin is the first saved step, not a frame number."""

    origin_step: int
    stride: int
    timestep: Quantity

    def check_header(self, stride: int, interval_ps: float, start_ps: float) -> None:
        # DCD stores the integration step in single-precision AKMA units.
        # Use the reader's clock for consistency only, before converting the
        # exact writer steps. Compare the origin in steps, not rounded ps.
        expected = (self.stride * self.timestep).to(ps).value
        if (
            stride != self.stride
            or not math.isclose(interval_ps, expected, rel_tol=1e-6)
            or not math.isclose(
                start_ps / interval_ps * stride, self.origin_step, rel_tol=0, abs_tol=1e-5
            )
        ):
            raise ValueError(
                "DCD clock disagrees with the writer's origin, stride or timestep."
            )


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@dataclass(frozen=True)
class SiteData:
    """Optional DCD writer evidence bound to a specific labelled PDB and atom order."""

    atoms: tuple[AtomIdentity, ...]
    masses: tuple[Quantity, ...]
    bonds: tuple[tuple[int, int], ...]
    source_sha256: str


def _site_data(
    record: object, atoms: tuple[AtomIdentity, ...], pdb_hash: str, map_hash: str
) -> SiteData:
    if not isinstance(record, dict) or set(record) != {
        "pdb_sha256",
        "masses_g_mol",
        "bonds",
    }:
        raise ValueError("Writer analysis needs pdb_sha256, masses_g_mol and bonds.")
    if record["pdb_sha256"] != pdb_hash:
        raise ValueError("PDB SHA-256 differs from the writer's analysis metadata.")
    masses = record["masses_g_mol"]
    if (
        not isinstance(masses, list)
        or len(masses) != len(atoms)
        or any(type(x) not in (int, float) or not 0 < x < math.inf for x in masses)
    ):
        raise ValueError(
            "Require one finite positive mass in g/mol per mapped atom, in order."
        )
    serials = {a.serial for a in atoms}
    pairs = record["bonds"]
    if not isinstance(pairs, list):
        raise ValueError("Supply bonds as pairs of PDB serials.")
    bonds: set[tuple[int, int]] = set()
    for pair in pairs:
        if (
            not isinstance(pair, list)
            or len(pair) != 2
            or any(type(i) is not int or i not in serials for i in pair)
            or pair[0] == pair[1]
        ):
            raise ValueError("A bond must join two distinct mapped PDB serials.")
        edge = (min(pair), max(pair))
        if edge in bonds:
            raise ValueError("Duplicate bond in the writer map.")
        bonds.add(edge)
    return SiteData(
        atoms, tuple(m * g_per_mol for m in masses), tuple(sorted(bonds)), map_hash
    )


def _atom_map(
    raw: bytes, digest: str, pdb_hash: str
) -> tuple[tuple[AtomIdentity, ...], _Clock, tuple[_Images, ...] | None, SiteData | None]:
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
    origin = record.get("time_origin_step")
    stride = record.get("stride_steps")
    dt = record.get("timestep_fs")
    if type(origin) is not int or origin < 0:
        raise ValueError("Supply the writer's time_origin_step as a nonnegative integer.")
    if type(stride) is not int or stride <= 0:
        raise ValueError("Supply the writer's stride_steps as a positive integer.")
    if type(dt) not in (int, float) or not math.isfinite(dt) or dt <= 0:
        raise ValueError("Supply the writer's positive, finite timestep_fs.")
    images = _images(record["image_flags"], len(atoms)) if "image_flags" in record else None
    data = (
        _site_data(record["analysis"], atoms, pdb_hash, hashlib.sha256(raw).hexdigest())
        if "analysis" in record
        else None
    )
    return atoms, _Clock(origin, stride, dt * fs), images, data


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
    """Snapshots in nm and ps with an explicit, header-checked writer clock."""

    atoms: tuple[AtomIdentity, ...]
    frames: tuple[TrajectoryFrame, ...]
    files_sha256: Mapping[str, str]
    reader_version: str
    transforms: tuple[str, ...] = ()
    alignments: tuple[Alignment, ...] = ()
    site_data: SiteData | None = None

    @property
    def frame_indices(self) -> tuple[int, ...]:
        """Return the zero-based indices read from the DCD."""
        return tuple(frame.index for frame in self.frames)

    def _check_identities(self) -> None:
        if self.site_data is not None and self.site_data.atoms != self.atoms:
            raise ValueError("Writer analysis data and trajectory identities differ.")
        for frame in self.frames:
            if frame.atoms != self.atoms or len(frame.positions) != len(self.atoms):
                raise ValueError(
                    f"Frame {frame.index} does not match the ordered atom identities."
                )

    def select(
        self,
        *,
        element: str | None = None,
        atom_name: str | None = None,
        residue_name: str | None = None,
        residue_number: int | None = None,
        indices: Sequence[int] | None = None,
    ) -> Selection:
        """Match all supplied labels exactly, preserving explicit zero-based order."""
        self._check_identities()
        if indices is None and all(
            v is None for v in (element, atom_name, residue_name, residue_number)
        ):
            raise ValueError("An empty selection needs a label or explicit indices.")
        if residue_number is not None and type(residue_number) is not int:
            raise ValueError("Use an integer residue number.")
        ordered = tuple(range(len(self.atoms))) if indices is None else tuple(indices)
        # Validate all supplied indices before filtering can hide a duplicate.
        selected = Selection(self.atoms, ordered)
        for label, field, value in (
            ("element", "element", element),
            ("atom name", "name", atom_name),
            ("residue name", "resname", residue_name),
            ("residue number", "resid", residue_number),
        ):
            if value is None:
                continue
            matches = {
                i for i, atom in enumerate(self.atoms) if getattr(atom, field) == value
            }
            if not matches:
                raise ValueError(
                    f"Selection contains unknown {label} {value!r}. Check the topology."
                )
            selected = Selection(
                self.atoms, tuple(i for i in selected.indices if i in matches)
            )
        return selected

    def align(self, selection: Selection, *, reference: int = 0) -> Trajectory:
        """Return a new Cartesian trajectory fitted on selected atoms by Kabsch."""
        self._check_identities()
        return kabsch(self, selection, reference)

    def rmsd(self, selection: Selection, *, align: bool, reference: int = 0) -> RMSDSeries:
        """Measure equal-weight RMSD in nm against a zero-based frame.

        Set align=True for a Kabsch fit on the measured sites or False to
        use the coordinates as supplied. Unwrap flagged images first.
        """
        self._check_identities()
        return measure_rmsd(self, selection, reference, align)

    def rmsf(
        self,
        selection: Selection,
        *,
        fit: Selection,
        reference: int = 0,
        block_size: int | None = None,
    ) -> RMSFProfile:
        """Fit on explicit sites and return each selected atom's fluctuation in nm."""
        self._check_identities()
        return rmsf(self, selection, fit, reference, block_size)

    def protein(self, *, whole: bool) -> ProteinAnalysis:
        """Inspect one mapped peptide chain with the optional MDTraj provider."""
        return ProteinAnalysis(self, whole=whole)

    def gyration(
        self,
        selection: Selection,
        *,
        masses: Mapping[int, Quantity] | None = None,
        whole: bool,
    ) -> Gyration:
        """Measure whole-coordinate mass-weighted radii using masses keyed by PDB serial."""
        self._check_identities()
        if masses is None:
            if not isinstance(selection, Selection) or selection.topology != self.atoms:
                raise ValueError(
                    "Supply a selection with the same ordered atom identities."
                )
            if self.site_data is None:
                raise ValueError(
                    "Supply explicit masses or a trusted writer map with masses_g_mol."
                )
            masses = {
                self.atoms[i].serial: self.site_data.masses[i] for i in selection.indices
            }
        return gyration(self, selection, masses, whole)

    def contacts(
        self, a: Selection, b: Selection, cutoff: Quantity, *, exclude_same_residue: bool
    ) -> Contacts:
        """Count minimum-image distances strictly below the cutoff for unique site pairs."""
        self._check_identities()
        return contacts(self, a, b, cutoff, exclude_same_residue)

    def hbonds(
        self,
        topology: Topology | None = None,
        *,
        donor: int,
        hydrogen: int,
        acceptor: int,
        max_distance: Quantity,
        min_angle_degrees: float,
    ) -> HydrogenBonds:
        """Inspect one assigned D–H bond and acceptor using explicit PDB serials."""
        self._check_identities()
        return hbonds(
            self, topology, donor, hydrogen, acceptor, max_distance, min_angle_degrees
        )

    def rdf(self, sites: Selection, *, edges: Sequence[Quantity]) -> RadialDistribution:
        """Bin unique single-element pairs in lower-inclusive periodic shells."""
        self._check_identities()
        return rdf(self, sites, edges)

    def msd(self, sites: Selection, *, max_lag: int) -> MSDSeries:
        """Measure lab-frame mean square displacements with lags in saved frames."""
        return measure_msd(self, sites, max_lag)

    def unwrap(self) -> Trajectory:
        """Return a continuous path using absolute per-site image flags.

        For each axis use wrapped x + image * L and require |delta| < L/2
        between consecutive saved frames. Never infer images from positions.
        """
        if "no_jump" in self.transforms:
            raise ValueError("This trajectory is already unwrapped.")
        if len(self.frames) < 2:
            raise ValueError("No-jump paths need at least two frames.")
        previous: dict[tuple[int, int], Fraction] = {}
        snapshots = []
        for frame in self.frames:
            if frame.box is None or frame.box != self.frames[0].box:
                raise ValueError(
                    "No-jump paths need a fixed orthorhombic cell in every frame."
                )
            if frame.image_flags is None:
                raise ValueError(
                    "No-jump paths require trusted image flags in the DCD atom map."
                )
            # Compare decimal nm values exactly so subtraction cannot round a
            # half-box tie down to a nominally acceptable displacement.
            lengths = tuple(Fraction(str(side)) for side in frame.box.lengths_nm)
            positions = []
            for site, (point, flags) in enumerate(
                zip(frame.positions, frame.image_flags, strict=True)
            ):
                xyz = []
                for axis, (x, image, length) in enumerate(
                    zip(point, flags, lengths, strict=True)
                ):
                    wrapped = Fraction(str(x.to(nm).value))
                    if not 0 <= wrapped < length:
                        raise ValueError(
                            "Supply wrapped coordinates in [0, L) on every axis."
                        )
                    value = wrapped + image * length
                    key = (site, axis)
                    if key in previous and 2 * abs(value - previous[key]) >= length:
                        raise ValueError(
                            f"Frame {frame.index}, site {site + 1}, axis {'xyz'[axis]}: "
                            "displacement reaches or exceeds half the box length. "
                            "Check image flags or save frames more frequently."
                        )
                    previous[key] = value
                    xyz.append(float(value) * nm)
                positions.append((xyz[0], xyz[1], xyz[2]))
            snapshots.append(replace(frame, positions=tuple(positions)))
        return replace(
            self, frames=tuple(snapshots), transforms=(*self.transforms, "no_jump")
        )

    @classmethod
    def open(
        cls, topology: str | Path, path: str | Path, reader: str = "MDAnalysis"
    ) -> Trajectory:
        """Read a PDB and DCD with a trusted writer-supplied <path>.atoms.json.

        DCD coordinates have no site labels. The map binds the exact DCD bytes
        to ordered identities at export. Never infer that map from the PDB
        being checked. The writer must also supply time_origin_step, stride_steps
        and timestep_fs. For no-jump paths, image_flags[frame][site] contains
        absolute integer x, y, z images in the same order as the DCD columns.
        No partial frames are exposed on failure.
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
        raw = pdb.read_bytes()
        expected, clock, images, data = _atom_map(
            mapping, digest, hashlib.sha256(raw).hexdigest()
        )
        text = raw.decode("ascii")
        _check_pdb(text)
        try:
            mda = import_module("MDAnalysis")
        except ImportError as exc:
            raise RuntimeError(
                "Install the optional 'kidepolku[mdanalysis]' extra."
            ) from exc
        if mda.__version__ != _READER_VERSION:
            raise RuntimeError(
                f"Unverified MDAnalysis {mda.__version__}. Install MDAnalysis=={_READER_VERSION}."
            )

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
            count = 2 if images is None else len(images)
            if len(stream) != count:
                if images is None:
                    raise ValueError(
                        "DCD import without image flags requires exactly two frames."
                    )
                raise ValueError(
                    "The number of frames with image flags differs from the DCD."
                )
            clock.check_header(stream.skip_timestep, stream.dt, stream.ts.time)
            # Copy each timestep before the reader advances its coordinate buffer.
            snapshots = []
            for ts in stream:
                index = int(ts.frame)
                step = clock.origin_step + index * clock.stride
                positions = tuple(
                    (
                        (float(x) * angstrom).to(nm),
                        (float(y) * angstrom).to(nm),
                        (float(z) * angstrom).to(nm),
                    )
                    for x, y, z in ts.positions
                )
                snapshots.append(
                    TrajectoryFrame(
                        index,
                        step,
                        (step * clock.timestep).to(ps),
                        positions,
                        _box(ts.dimensions),
                        None if images is None else images[index],
                        atoms,
                    )
                )
        frames = tuple(snapshots)
        if tuple(f.index for f in frames) != tuple(range(count)) or _digest(dcd) != digest:
            raise ValueError("Incomplete or changed DCD. Supply the original frames.")
        hashes = {
            pdb.name: hashlib.sha256(raw).hexdigest(),
            dcd.name: digest,
            sidecar.name: hashlib.sha256(mapping).hexdigest(),
        }
        return cls(atoms, frames, MappingProxyType(hashes), mda.__version__, site_data=data)
