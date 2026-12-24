"""Review a fixed form and water protocol locally before issuing a run ticket."""

from __future__ import annotations

import math
import shutil
from pathlib import Path

from ..ligand_preparation import LigandPreparation
from ..units import g_per_cm3, mol_per_liter
from ..water_protocol import WaterProtocol
from ._geometry import LocalGeometry, geometry
from ._ligand import review_id
from ._science import Candidate, Data, Plan, _integer, _number, providers


def _protocol(values: Data) -> WaterProtocol:
    if not isinstance(values, dict) or set(values) != {
        "name",
        "reference_ph",
        "concentration_mol_L",
        "density_g_cm3",
        "nacl_pairs",
        "charges",
        "pre_optimize",
        "box_shape",
        "force_field",
    }:
        raise ValueError("Provide the complete preparation settings.")
    return WaterProtocol(
        name=values["name"],
        reference_ph=values["reference_ph"],
        concentration=_number(values["concentration_mol_L"], 0.05, 0.2, "Solute (mol/L)")
        * mol_per_liter,
        density=_number(values["density_g_cm3"], 0.95, 1.05, "Density (g/cm³)") * g_per_cm3,
        charges=values["charges"],
        nacl_pairs=values["nacl_pairs"],
        box_shape=values["box_shape"],
        force_field=values["force_field"],
        pre_optimize=values["pre_optimize"],
    )


def protocol_file(data: Data) -> Data:
    """Import or export settings only, independently of any selected molecule."""
    if set(data) == {"text"}:
        protocol = WaterProtocol.from_json(data["text"])
    elif set(data) == {"options"}:
        protocol = _protocol(data["options"])
    else:
        raise ValueError("Supply one water protocol.")
    return dict(
        text=protocol.to_json(), settings=protocol.settings, sha256=protocol.fingerprint
    )


def review_solution(data: Data, candidate: Candidate | None, cache: Path | None) -> Plan:
    """Rebuild the selected graph and reject a stale review or unsupported combination."""
    if set(data) != {
        "source",
        "review_id",
        "form",
        "counterion",
        "options",
        "engine",
        "duration",
        "temperature",
        "pressure",
    }:
        raise ValueError("Review the solute and water settings.")
    src = data["source"]
    seed = _integer(src.get("seed"), 1, 2147483645, "Seed")
    code = "from kidepolku import LigandPreparation, WaterProtocol, K, bar, fs, ps\n"
    if candidate is not None and set(src) == {"key", "cid", "seed"}:
        ligand = LigandPreparation.from_pubchem(
            candidate.page.choose(cid=candidate.hit.cid), confirm_cid=src["cid"], seed=seed
        )
        code += (
            candidate.code(cache)
            + f"\nligand = LigandPreparation.from_pubchem(compound, confirm_cid={candidate.hit.cid}, seed={seed})\n"
        )
        title = f"From CID {candidate.hit.cid}"
    elif set(src) == {"smiles", "seed"}:
        ligand = LigandPreparation.from_smiles(src["smiles"], seed=seed)
        code += f"ligand = LigandPreparation.from_smiles({src['smiles']!r}, seed={seed})\n"
        title = "Local SMILES"
    else:
        raise ValueError("Choose the current database record or local SMILES.")
    if data["review_id"] != review_id(ligand):
        raise ValueError("Source or seed changed. Review the forms again.")
    protocol = _protocol(data["options"])
    study = protocol.prepare(ligand, form=data["form"], counterion=data["counterion"])
    engine = data["engine"]
    if engine not in ("OpenMM", "GROMACS"):
        raise ValueError("Choose OpenMM or GROMACS.")
    temp = _number(data["temperature"], 273, 330, "Temperature (K)")
    duration = _number(data["duration"], 0.05, 10, "Duration (ps)")
    if not math.isclose(duration * 20, round(duration * 20), rel_tol=0, abs_tol=1e-10):
        raise ValueError("Use whole 0.05 ps intervals.")
    pressure = data["pressure"]
    if pressure is not None:
        _number(pressure, 0.1, 100, "Pressure (bar)")
        if protocol.box_shape != "cubic":
            raise ValueError("Orthorhombic water boxes currently require NVT.")
    reason = providers()[engine]["reason"]
    if (
        not reason
        and study.charges == "AM1-BCC"
        and not all(shutil.which(x) for x in ("antechamber", "sqm"))
    ):
        reason = "AM1-BCC requires AmberTools antechamber and sqm."
    params = study.parameters
    model = ligand.forms[study.form]
    title = f"{model['formula']} · {study.form} · {title}"
    identity = dict(
        origin="Water preparation",
        title=title,
        review_id=data["review_id"],
        preparation=params,
        protocol_text=protocol.to_json(),
    )
    local = LocalGeometry(study.molecule, identity)
    settings = dict(
        kind="water",
        engine=engine,
        temperature=temp,
        duration=duration,
        pressure=pressure,
        charges=study.charges,
        seed=seed,
        salt=study.nacl_pairs,
        concentration=protocol.settings["concentration_mol_L"],
        pre_optimize=protocol.pre_optimize,
        protocol_sha256=protocol.fingerprint,
        protocol_name=protocol.name,
        form=study.form,
        force_field=study.force_field,
        box_shape=study.box_shape,
        counterion=study.counterion,
    )
    code += (
        f"protocol = WaterProtocol.from_json({protocol.to_json()!r})\n"
        f"solution = protocol.prepare(ligand, form={study.form!r}, counterion={study.counterion!r})\n"
        f"from kidepolku import {engine}\n"
        f"result = solution.simulate(temperature={temp} * K, duration={duration} * ps,\n"
        f"    pressure={str(pressure) + ' * bar' if pressure is not None else 'None'}, "
        f"sample_every=50 * fs, backend={engine}())"
    )
    return Plan(
        local,
        study,
        settings,
        dict(
            settings=settings,
            geometry=geometry(study.molecule),
            identity=identity,
            code=code,
            reason=reason,
            input=None,
        ),
    )
