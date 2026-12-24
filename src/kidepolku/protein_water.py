"""Review and simulate the exact isolated chain produced by ProteinPreparation."""

from __future__ import annotations

import io
import json
import math
from collections import Counter
from dataclasses import dataclass, field
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._engine import fresh
from ._prepare_protein import _PARAMETERS, seeded_preparation
from .molecule import magnitude
from .openmm_backend import OpenMM, ProteinRun, _periodic_system
from .preparation import PreparedProtein, _identity
from .units import K, Quantity, bar, e, fs, kJ_per_mol, mol_per_liter, nm

Data = dict[str, Any]


def _snapshot(protein: PreparedProtein) -> bytes:
    info = protein.provenance
    raw = json.dumps(info, sort_keys=True, allow_nan=False).encode()
    if (
        sha256(raw).hexdigest() != protein._review_sha256
        or info["reviewed"] is not True
        or info["protein_only"] is not True
        or sha256(protein.pdb).hexdigest() != info["output_sha256"]
        or sha256(json.dumps(protein.bonds).encode()).hexdigest() != info["bonds_sha256"]
        or protein.charge.to(e).value != info["charge_e"]
    ):
        raise ValueError(
            "The prepared PDB, bonds, charge or review changed. Prepare it again."
        )
    return raw


def _pdb(app: Any, model: Any) -> bytes:
    stream = io.StringIO()
    app.PDBFile.writeFile(model.topology, model.positions, stream, keepIds=True)
    return "".join(
        line
        for line in stream.getvalue().splitlines(keepends=True)
        if not line.startswith("REMARK")
    ).encode("ascii")


def _xyz(model: Any, unit: Any) -> bytes:
    np = import_module("numpy")
    xyz = np.asarray(model.positions.value_in_unit(unit.nanometer), dtype="<f8")
    if not np.isfinite(xyz).all():
        raise ValueError("Nonfinite solvated positions.")
    return bytes(xyz.tobytes())


@dataclass(frozen=True)
class ProteinWaterPlan:
    """One exact solvent packing and protocol, awaiting the researcher's approval."""

    _protein: PreparedProtein = field(repr=False)
    _model: Any = field(repr=False)
    _system_xml: str = field(repr=False)
    _review: str = field(repr=False)
    _review_sha256: str = field(repr=False)

    @property
    def review(self) -> Data:
        """Return the model, settings, composition and source hashes for review."""
        return dict(json.loads(self._review))

    def run(self, *, backend: OpenMM, reviewed: bool = False) -> ProteinRun:
        """Minimize, warm up at fixed volume and sample an unrestrained NPT segment."""
        if not isinstance(backend, OpenMM):
            raise ValueError("This prepared protein protocol requires OpenMM().")
        if reviewed is not True:
            raise ValueError(
                "Review the solvated system and protocol before setting reviewed=True."
            )
        mm, app = import_module("openmm"), import_module("openmm.app")
        if sha256(self._review.encode()).hexdigest() != self._review_sha256:
            raise ValueError("The protocol changed after review. Build a new plan.")
        review = self.review
        source = _snapshot(self._protein)
        solvated = _pdb(app, self._model)
        if (
            review["preparation_sha256"] != sha256(source).hexdigest()
            or review["solvated_sha256"] != sha256(solvated).hexdigest()
            or review["positions_sha256"] != sha256(_xyz(self._model, mm.unit)).hexdigest()
            or review["system_sha256"] != sha256(self._system_xml.encode()).hexdigest()
            or review["openmm_build"] != mm.version.full_version
        ):
            raise ValueError("Solvated system or provider changed after review.")
        system = mm.XmlSerializer.deserialize(self._system_xml)
        self._model.topology.setPeriodicBoxVectors(system.getDefaultPeriodicBoxVectors())
        out = fresh(backend.directory, "protein-water")
        (out / "protein.pdb").write_bytes(self._protein.pdb)
        (out / "preparation.json").write_bytes(source)
        (out / "solvated.pdb").write_bytes(solvated)
        (out / "system.xml").write_text(self._system_xml, encoding="utf-8")
        return backend._propagate(
            self._model,
            system,
            out,
            review,
            "Reviewed prepared protein in explicit TIP3P water.",
            temp=review["target_K"],
            pressure=review["target_bar"],
            timestep=review["timestep_fs"],
            seed=review["seed"],
            nvt_steps=review["nvt_steps"],
            steps=review["npt_steps"],
            prepared=True,
        )


def build(
    protein: PreparedProtein,
    seed: int,
    nvt_steps: int,
    npt_steps: int,
    temperature: Quantity,
    pressure: Quantity,
    timestep: Quantity,
    padding: Quantity,
    salt: Quantity,
    ca_restraint: Quantity | None,
) -> ProteinWaterPlan:
    """Check inputs before packing and verify the full periodic model before consent."""
    original = _snapshot(protein)
    if type(seed) is not int or not 1 <= seed <= 2147483645:
        raise ValueError("Use an integer dynamics seed from 1 through 2147483645.")
    if (
        type(nvt_steps) is not int
        or not 1 <= nvt_steps <= 1000
        or type(npt_steps) is not int
        or not 25 <= npt_steps <= 1000
        or npt_steps % 5
    ):
        raise ValueError("Use 1–1000 NVT steps and 25–1000 NPT steps in multiples of five.")
    temp = magnitude(temperature, K, "Temperature")
    p = magnitude(pressure, bar, "Pressure")
    dt = magnitude(timestep, fs, "Timestep")
    pad = magnitude(padding, nm, "Padding")
    concentration = magnitude(salt, mol_per_liter, "NaCl concentration")
    spring = (
        None
        if ca_restraint is None
        else magnitude(ca_restraint, kJ_per_mol / nm**2, "Cα spring")
    )
    if not 275 <= temp <= 325 or not 0.1 <= p <= 10 or dt not in (1, 2):
        raise ValueError("For this short control use 275–325 K, 0.1–10 bar and 1 or 2 fs.")
    if not 1 <= pad <= 1.5 or not 0 <= concentration <= 0.5:
        raise ValueError("Use 1–1.5 nm of padding and 0–0.5 mol/L added NaCl.")
    if spring is not None and not 0 < spring <= 1000:
        raise ValueError("Choose a positive Cα spring up to 1000 kJ/mol/nm², or omit it.")
    try:
        mm, app, np = map(import_module, ("openmm", "openmm.app", "numpy"))
    except ImportError as exc:
        raise RuntimeError(
            "Install kidepolku[openmm] for explicit protein solvation."
        ) from exc
    u = mm.unit
    info = protein.provenance
    parent = info["review"]
    data = Path(app.__file__ or "").parent / "data"
    hashes = {name: sha256((data / name).read_bytes()).hexdigest() for name in _PARAMETERS}
    if (
        info["amber_template_sha256"] != hashes[_PARAMETERS[0]]
        or version("openmm") != parent["openmm"]
    ):
        raise ValueError(
            "OpenMM or the Amber template file changed. Prepare the chain again."
        )
    ff = app.ForceField(*(str(data / name) for name in _PARAMETERS))
    pdb = app.PDBFile(io.StringIO(protein.pdb.decode("ascii")))
    top = pdb.topology
    atoms = list(top.atoms())
    actual = [(_identity(a), int(a.id)) for a in atoms]
    bonds = {tuple(sorted((int(a.id), int(b.id)))) for a, b in top.bonds()}
    templates = {
        f"{r.chain.id}:{r.id}:{r.name}": t.name
        for r, t in zip(top.residues(), ff.getMatchingTemplates(top), strict=True)
    }
    ca = [a.index for a in atoms if a.name == "CA" and a.element.symbol == "C"]
    if (
        len(atoms) != info["atoms"]
        or len(ca) != parent["residues"]
        or top.getNumChains() != 1
        or actual != list(info["exported_serials"].items())
        or templates != info["templates"]
        or bonds != {tuple(sorted(pair)) for pair in protein.bonds}
    ):
        raise ValueError(
            "Prepared atom identities, order, bonds or Amber templates changed on import."
        )
    xyz = pdb.getPositions(asNumpy=True).value_in_unit(u.nanometer)
    center = (xyz.min(axis=0) + xyz.max(axis=0)) / 2
    width = max(2 * pad, 2 * float(np.linalg.norm(xyz - center, axis=1).max()) + pad)
    if not 2.1 <= width <= 7.0:
        raise ValueError("Use a compact chain and padding giving a cubic cell of 2.1–7 nm.")
    model = app.Modeller(top, pdb.positions)
    with seeded_preparation(seed):
        model.addSolvent(
            ff,
            model="tip3p",
            padding=pad * u.nanometer,
            boxShape="cube",
            positiveIon="Na+",
            negativeIon="Cl-",
            ionicStrength=concentration * u.molar,
            neutralize=True,
        )
    sites = model.topology.getNumAtoms()
    placed = list(model.topology.atoms())[: len(atoms)]
    if (
        sites > 35000
        or [_identity(a) for a in placed] != [key for key, _ in actual]
        or not np.array_equal(model.positions[: len(atoms)].value_in_unit(u.nanometer), xyz)
    ):
        raise ValueError("Solvation changed the prepared atoms or exceeded 35,000 sites.")
    counts = Counter(r.name for r in model.topology.residues())
    cell = model.topology.getUnitCellDimensions().value_in_unit(u.nanometer)
    if (
        not all(math.isclose(side, width, abs_tol=1e-8) for side in cell)
        or counts["HOH"] < 1
        or sites != len(atoms) + 3 * counts["HOH"] + counts["NA"] + counts["CL"]
        or counts["NA"] - counts["CL"] + info["charge_e"] != 0
    ):
        raise ValueError("Inconsistent cubic cell, water count or counterions.")
    system = _periodic_system(ff, model.topology)
    (nb,) = (f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    charges = [
        nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
        for i in range(sites)
    ]
    if abs(math.fsum(charges[: len(atoms)]) - info["charge_e"]) > 1e-6 or not math.isclose(
        math.fsum(charges), 0, abs_tol=1e-6
    ):
        raise ValueError(
            "The solvated force field changed the protein charge or left a charged cell."
        )
    xml = mm.XmlSerializer.serialize(system)
    review = dict(
        source_sha256=parent["source_sha256"],
        prepared_sha256=info["output_sha256"],
        preparation_sha256=sha256(original).hexdigest(),
        solvated_sha256=sha256(_pdb(app, model)).hexdigest(),
        system_sha256=sha256(xml.encode()).hexdigest(),
        positions_sha256=sha256(_xyz(model, u)).hexdigest(),
        parameter_sha256=hashes,
        openmm_build=mm.version.full_version,
        chain=parent["chain"],
        residues=parent["residues"],
        pH=info["pH"],
        protein_atoms=len(atoms),
        protein_charge_e=info["charge_e"],
        waters=counts["HOH"],
        sodium_ions=counts["NA"],
        chloride_ions=counts["CL"],
        added_pairs=min(counts["NA"], counts["CL"]),
        target_salt_mol_per_L=concentration,
        net_charge_e=math.fsum(charges),
        total_atoms=sites,
        padding_nm=pad,
        side_nm=float(cell[0]),
        seed=seed,
        target_K=temp,
        target_bar=p,
        timestep_fs=dt,
        nvt_steps=nvt_steps,
        npt_steps=npt_steps,
        ca_indices=ca,
        ca_spring_kJ_mol_nm2=spring,
        protocol="OpenMM CPU · Amber ff14SB + TIP3P · PME 1 nm · H bonds constrained · rigid water · 100 minimizer iterations per pass · NVT then NPT",
        restraint="Periodic Cα springs to prepared coordinates during minimization and NVT only."
        if spring
        else "None",
        sampling="Every fifth NPT step. No automatic discard.",
        limits="Isolated protein only. Heterogens excluded. Short startup cannot establish equilibrium or stability.",
    )
    encoded = json.dumps(review, allow_nan=False)
    return ProteinWaterPlan(
        protein, model, xml, encoded, sha256(encoded.encode()).hexdigest()
    )
