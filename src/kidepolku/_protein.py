"""Small, whole, writer-mapped peptide chains. MDTraj stays optional."""

from __future__ import annotations

import math
from dataclasses import dataclass
from importlib import import_module
from itertools import groupby
from typing import TYPE_CHECKING, Any

from ._periodic import HydrogenBonds
from .molecule import magnitude
from .units import Quantity, nm

if TYPE_CHECKING:
    from .trajectory import Trajectory

_STANDARD = set(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)


@dataclass(frozen=True)
class SurfaceArea:
    """Shrake–Rupley total and per-residue areas, plus a denser-grid check."""

    totals: tuple[Quantity, ...]
    residues: tuple[tuple[Quantity, ...], ...]
    refined: tuple[Quantity, ...]
    probe: Quantity
    points: int


@dataclass(frozen=True)
class BackboneAngles:
    """Signed phi and psi in degrees, frame-major, for internal residues only."""

    phi: tuple[tuple[float, ...], ...]
    psi: tuple[tuple[float, ...], ...]
    labels: tuple[str, ...]


class ProteinAnalysis:
    """One explicitly whole protein, with atom order preserved through conversion."""

    def __init__(self, trace: Trajectory, *, whole: bool):
        trace._check_identities()
        if whole is not True:
            raise ValueError("Confirm one whole protein in each frame.")
        if trace.site_data is None or trace.alignments:
            raise ValueError("Use an unfitted protein with a trusted writer bond map.")
        if not trace.frames or len({a.chain for a in trace.atoms}) != 1:
            raise ValueError("Supply a single protein chain.")
        try:
            md = import_module("mdtraj")
            np = import_module("numpy")
        except ImportError as exc:
            raise ValueError("Install kidepolku[mdtraj] for protein analysis.") from exc
        if md.__version__ != "1.11.2":
            raise ValueError("Use MDTraj 1.11.2 for the checked protein methods.")
        self.provider = "MDTraj " + md.__version__
        self._md = md
        self._np = np
        self.trace = trace
        if "no_jump" not in trace.transforms and trace.frames[0].image_flags is not None:
            self.trace = trace.unwrap()
        top = md.Topology()
        chain = top.add_chain(trace.atoms[0].chain)
        labels = []
        sites: list[dict[str, int]] = []
        previous = None
        for resid, group in groupby(enumerate(trace.atoms), lambda p: p[1].resid):
            atoms = list(group)
            name = atoms[0][1].resname
            if name not in _STANDARD or (previous is not None and resid != previous + 1):
                raise ValueError(
                    "Require standard amino acids in consecutive residue order."
                )
            previous = resid
            labels.append(f"{trace.atoms[0].chain} {name}{resid}")
            residue = top.add_residue(name, chain, resSeq=resid)
            indices: dict[str, int] = {}
            for i, atom in atoms:
                if (
                    atom.name in indices
                    or atom.resname != name
                    or atom.element not in {"C", "H", "O", "N", "S"}
                ):
                    raise ValueError(
                        "Check protein atom names, elements and residue identities."
                    )
                indices[atom.name] = i
                top.add_atom(
                    atom.name,
                    md.element.get_by_symbol(atom.element),
                    residue,
                    serial=atom.serial,
                )
            if any(
                k not in indices or trace.atoms[indices[k]].element != k[0]
                for k in ("N", "CA", "C", "O")
            ):
                raise ValueError("Each residue needs N, CA, C and O backbone sites.")
            sites.append(indices)
        if not 3 <= len(sites) <= 200:
            raise ValueError("Use a single chain with 3–200 residues.")
        self.labels = tuple(labels)
        self._sites = sites
        lookup = {a.serial: i for i, a in enumerate(trace.atoms)}
        if len(lookup) != len(trace.atoms):
            raise ValueError("Require unique PDB serials.")
        self.links = tuple((lookup[a], lookup[b]) for a, b in trace.site_data.bonds)
        self._neighbors: list[set[int]] = [set() for a in trace.atoms]
        for i, j in self.links:
            top.add_bond(top.atom(i), top.atom(j))
            self._neighbors[i].add(j)
            self._neighbors[j].add(i)
        for k, r in enumerate(sites):
            sequence = [r["N"], r["CA"], r["C"], r["O"]]
            if k:
                sequence.insert(0, sites[k - 1]["C"])
            if any(
                b not in self._neighbors[a]
                for a, b in zip(sequence, sequence[1:], strict=False)
            ):
                raise ValueError("Missing backbone or peptide bond in the writer map.")
        # Refuse disconnected side chains, misplaced images and coincident sites before
        # passing the model to native geometry routines.
        reached = {0}
        queue = [0]
        while queue:
            for j in self._neighbors[queue.pop()]:
                if j not in reached:
                    reached.add(j)
                    queue.append(j)
        if len(reached) != len(trace.atoms):
            raise ValueError("Require a single connected writer bond graph.")
        points = np.asarray(
            [[[q.to(nm).value for q in p] for p in f.positions] for f in self.trace.frames]
        )
        a_ids, b_ids = zip(*self.links, strict=True)
        distances = np.linalg.norm(points[:, a_ids] - points[:, b_ids], axis=-1)
        if (
            not np.isfinite(points).all()
            or distances.max() > 0.25
            or distances.min() < 0.04
        ):
            raise ValueError(
                "Check images and bond lengths. Expected 0.04–0.25 nm in a whole chain."
            )
        self._points = points
        self._path = md.Trajectory(points, top)
        if any(
            len(np.unique(frame, axis=0)) != len(trace.atoms) for frame in self._path.xyz
        ):
            raise ValueError("Coincident sites in protein coordinates.")

    def sasa(self, *, probe: Quantity = 0.14 * nm, points: int = 960) -> SurfaceArea:
        """Calculate isolated-chain exposure in nm², including all supplied atoms."""
        radius = magnitude(probe, nm, "Probe radius")
        if not 0 < radius <= 1 or type(points) is not int or not 100 <= points <= 2000:
            raise ValueError("Use a probe in (0, 1] nm and 100–2,000 sphere points.")

        def areas(n: int) -> Any:
            return self._md.shrake_rupley(
                self._path, probe_radius=radius, n_sphere_points=n, mode="residue"
            ).astype(float)

        samples = areas(points)
        refined = areas(points * 2)
        return SurfaceArea(
            tuple(float(x) * nm**2 for x in samples.sum(axis=1)),
            tuple(tuple(float(x) * nm**2 for x in f) for f in samples),
            tuple(float(x) * nm**2 for x in refined.sum(axis=1)),
            probe,
            points,
        )

    def secondary_structure(self) -> tuple[str, ...]:
        """Return one simplified DSSP string per frame, in residue order."""
        rows = tuple(
            "".join(row) for row in self._md.compute_dssp(self._path, simplified=True)
        )
        if any(len(s) != len(self.labels) or set(s) - set("HEC") for s in rows):
            raise ValueError("Incomplete DSSP assignment. Check the backbone.")
        return rows

    def ramachandran(self) -> BackboneAngles:
        """Pair phi and psi by atom identity. Omit termini without both angles."""
        np = self._np

        def angles(rows: list[list[int]]) -> tuple[tuple[float, ...], ...]:
            p = self._path.xyz[:, rows, :].astype(float)
            bonds = np.diff(p, axis=2)
            if (
                np.linalg.norm(np.cross(bonds[:, :, :2], bonds[:, :, 1:]), axis=-1) < 1e-8
            ).any():
                raise ValueError("Collinear sites give an undefined backbone torsion.")
            values = self._md.compute_dihedrals(self._path, rows, periodic=False)
            return tuple(
                tuple(max(-180.0, min(180.0, math.degrees(x))) for x in frame)
                for frame in values
            )

        phi, psi = [], []
        for k, r in enumerate(self._sites[1:-1], 1):
            core = [r["N"], r["CA"], r["C"]]
            phi.append([self._sites[k - 1]["C"], *core])
            psi.append([*core, self._sites[k + 1]["N"]])
        return BackboneAngles(angles(phi), angles(psi), self.labels[1:-1])

    def backbone_hbonds(
        self, *, max_distance: Quantity = 0.35 * nm, min_angle_degrees: float = 150
    ) -> tuple[HydrogenBonds, ...]:
        """Find non-neighbor backbone N–H···O events using the assigned-site criteria."""
        cutoff = magnitude(max_distance, nm, "N–O cutoff")
        if (
            not 0 < cutoff <= 0.5
            or type(min_angle_degrees) not in (int, float)
            or not 0 < min_angle_degrees < 180
        ):
            raise ValueError("Use an N–O cutoff in (0, 0.5] nm and an angle in (0, 180).")
        trace = self.trace
        atoms = trace.atoms
        donors = []
        for i, r in enumerate(self._sites):
            nitrogen = r["N"]
            hydrogens = sorted(
                j for j in self._neighbors[nitrogen] if atoms[j].element == "H"
            )
            expected = 0 if atoms[nitrogen].resname == "PRO" else 1
            if (i == 0 and not 1 <= len(hydrogens) <= 3) or (
                i and len(hydrogens) != expected
            ):
                raise ValueError(
                    "Check explicit backbone hydrogens and their writer bonds."
                )
            for h in hydrogens:
                if (
                    self._neighbors[h] != {nitrogen}
                    or atoms[h].resid != atoms[nitrogen].resid
                ):
                    raise ValueError("Ambiguous backbone hydrogen assignment.")
                donors.append((i, nitrogen, h))
        if not donors:
            raise ValueError("Require explicit backbone N–H bonds.")
        if any(f.box is None for f in trace.frames):
            raise ValueError("Backbone hydrogen bonds require orthorhombic cells.")
        np = self._np
        lengths = np.array([f.box.lengths_nm for f in trace.frames if f.box is not None])
        # Screen in double precision, then use the exact same strict event test as
        # a manually selected triple, including D-centred minimum images.
        xyz = self._points
        oxygens = [r["O"] for r in self._sites]
        hits = []
        for i, n, h in donors:
            delta = xyz[:, oxygens] - xyz[:, n : n + 1]
            delta -= np.rint(delta / lengths[:, None]) * lengths[:, None]
            nearby = np.any(np.linalg.norm(delta, axis=-1) <= cutoff + 1e-8, axis=0)
            for k, o in enumerate(oxygens):
                if abs(i - k) < 2 or not nearby[k]:
                    continue
                hit = trace.hbonds(
                    donor=atoms[n].serial,
                    hydrogen=atoms[h].serial,
                    acceptor=atoms[o].serial,
                    max_distance=max_distance,
                    min_angle_degrees=min_angle_degrees,
                )
                if hit.occupancy:
                    hits.append(hit)
        return tuple(sorted(hits, key=lambda entry: -entry.occupancy))
