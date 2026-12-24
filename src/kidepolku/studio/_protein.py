"""Frame-resolved protein data for Studio, with column units and writer provenance."""

from __future__ import annotations

import statistics

from ..trajectory import Trajectory
from ..units import nm, ps
from ._science import Data, _number

SETTINGS = {
    "fold": (),
    "sasa": ("probe_nm",),
    "secondary": (),
    "rama": (),
    "backbone": ("cutoff_nm", "angle_deg"),
}


def protein_report(trace: Trajectory, data: Data) -> Data:
    """Analyze the same ordered whole chain in each view."""
    protein = trace.protein(whole=data["whole"])
    model = protein.trace
    metric = data["metric"]
    result: Data = dict(
        labels=protein.labels,
        times_ps=[f.time.to(ps).value for f in model.frames],
        steps=[f.step for f in model.frames],
        provider=protein.provider,
        transforms=model.transforms,
        whole_confirmed=True,
        warnings=[
            "All saved frames. Descriptive only. No equilibrium or lifetime inference."
        ],
    )
    if metric == "sasa":
        probe = _number(data["probe_nm"], 0.01, 0.5, "Probe radius in nm")
        area = protein.sasa(probe=probe * nm)
        totals = [q.value for q in area.totals]
        refined = [q.value for q in area.refined]
        result.update(
            title="Solvent-accessible area",
            unit="nm²",
            method="Shrake–Rupley · MDTraj element radii · isolated chain · all supplied sites",
            probe_nm=probe,
            points=area.points,
            total_nm2=totals,
            refined_nm2=refined,
            area_nm2=[[q.value for q in frame] for frame in area.residues],
            mean_nm2=statistics.fmean(totals),
            max_change_nm2=max(abs(a - b) for a, b in zip(totals, refined, strict=True)),
        )
    elif metric == "rama":
        angles = protein.ramachandran()
        result.update(
            title="Ramachandran plot",
            unit="degrees",
            method="Signed φ and ψ · internal residues only · no quality regions inferred",
            labels=angles.labels,
            phi_deg=angles.phi,
            psi_deg=angles.psi,
        )
    elif metric == "backbone":
        cutoff = _number(data["cutoff_nm"], 0.01, 0.5, "N–O cutoff in nm")
        angle = _number(data["angle_deg"], 0, 180, "Minimum angle in degrees")
        hits = protein.backbone_hbonds(max_distance=cutoff * nm, min_angle_degrees=angle)
        names = {a.serial: f"{a.resname}{a.resid} {a.name}" for a in trace.atoms}
        pairs: list[Data] = []
        for hit in hits:
            ids = hit.provenance["serials_DHA"]
            assert isinstance(ids, tuple)
            pairs.append(
                dict(
                    atom_ids=ids,
                    names=[names[i] for i in ids],
                    occupancy=hit.occupancy,
                    distances_nm=[e.distance.value for e in hit.events],
                    angles_deg=[e.angle_degrees for e in hit.events],
                    present=[e.present for e in hit.events],
                )
            )
        result.update(
            title="Backbone hydrogen bonds",
            unit="count",
            method="Minimum image about N · explicit N–H to backbone O · residue separation ≥ 2",
            cutoff_nm=cutoff,
            angle_deg=angle,
            pairs=pairs,
            counts=[sum(p["present"][i] for p in pairs) for i in range(len(model.frames))],
        )
    elif metric in ("secondary", "fold"):
        codes = protein.secondary_structure()
        result["warnings"].append(
            "DSSP variants can differ. These classes use MDTraj 1.11.2."
        )
        result.update(
            title="Secondary structure",
            method="Simplified DSSP · H helix, E extended, C other",
            unit="DSSP",
            codes=codes,
        )
        if metric == "fold":
            result.update(
                title="Protein explorer",
                unit="nm",
                method="Writer topology · simplified DSSP per frame · display coordinates rounded to 0.0001 nm",
                atom_ids=[a.serial for a in model.atoms],
                names=[a.name for a in model.atoms],
                symbols=[a.element for a in model.atoms],
                residue_index=[a.resid - model.atoms[0].resid for a in model.atoms],
                links=protein.links,
                positions_nm=[
                    [[round(q.value, 4) for q in p] for p in f.positions]
                    for f in model.frames
                ],
            )
    else:
        raise ValueError("Choose a supported protein observable.")
    return result
