"""Reusable fixed-protonation settings for one organic solute and explicit water."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from typing import Any

from .bio._assignment import SAGE_FIELDS
from .bio._pubchem import check_graph_geometry, embed_graph, from_conformer, mmff94
from .ligand_preparation import LigandPreparation
from .molecule import Molecule, magnitude
from .solution import _WaterModel
from .units import Quantity, g_per_cm3, mol_per_liter

_SCHEMA = "kidepolku.water-preparation.v1"


def _digest(data: dict[str, Any]) -> str:
    raw = json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def _fields(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate protocol key.")
    return result


@dataclass(frozen=True, kw_only=True)
class WaterProtocol:
    """Reusable preparation only. Confirm the form and counterion on each use."""

    name: str
    concentration: Quantity
    density: Quantity
    charges: str
    nacl_pairs: int
    box_shape: str = "cubic"
    force_field: str = "2.2.1"
    pre_optimize: str | None = None
    reference_ph: float | None = None

    def __post_init__(self) -> None:
        if (
            not isinstance(self.name, str)
            or not self.name.isprintable()
            or not 1 <= len(self.name.strip()) <= 80
            or len(self.name) > 80
        ):
            raise ValueError("Give the protocol a name of 1–80 printable characters.")
        if self.reference_ph is not None and (
            type(self.reference_ph) not in (int, float) or not 0 <= self.reference_ph <= 14
        ):
            raise ValueError("Use a reference pH from 0 to 14 or leave it blank.")
        if self.box_shape not in ("cubic", "orthorhombic"):
            raise ValueError("Choose cubic or orthorhombic.")
        if not isinstance(self.force_field, str) or self.force_field not in SAGE_FIELDS:
            raise ValueError("Choose a supported Sage release.")
        if self.pre_optimize not in (None, "MMFF94"):
            raise ValueError("Choose MMFF94 or no pre-optimization.")
        if self.charges not in ("Gasteiger", "AM1-BCC"):
            raise ValueError("Choose Gasteiger or AM1-BCC.")
        if type(self.nacl_pairs) is not int or not 0 <= self.nacl_pairs <= 5:
            raise ValueError("Choose 0 to 5 whole NaCl pairs.")
        if not 0.05 <= magnitude(self.concentration, mol_per_liter, "Concentration") <= 0.2:
            raise ValueError("Choose 0.05 to 0.2 mol/L.")
        if not 0.95 <= magnitude(self.density, g_per_cm3, "Density") <= 1.05:
            raise ValueError("Choose 0.95 to 1.05 g/cm³.")

    @property
    def settings(self) -> dict[str, Any]:
        """Return portable settings with explicit units and the exact field identity."""
        filename, digest = SAGE_FIELDS[self.force_field]
        return dict(
            name=self.name,
            reference_ph=self.reference_ph,
            ph_role="context only, fixed protonation",
            concentration_mol_L=self.concentration.to(mol_per_liter).value,
            density_g_cm3=self.density.to(g_per_cm3).value,
            nacl_pairs=self.nacl_pairs,
            charges=self.charges,
            pre_optimize=self.pre_optimize,
            box_shape=self.box_shape,
            force_field=self.force_field,
            field=filename,
            field_sha256=digest,
            water="TIP3P",
        )

    @property
    def fingerprint(self) -> str:
        """Hash preparation settings separately from the molecule and run."""
        return _digest(dict(schema=_SCHEMA, settings=self.settings))

    def to_json(self) -> str:
        """Export no compound, machine path, job or executable."""
        return json.dumps(
            dict(schema=_SCHEMA, settings=self.settings, sha256=self.fingerprint),
            indent=2,
            allow_nan=False,
        )

    @classmethod
    def from_json(cls, text: str) -> WaterProtocol:
        """Check the format, units, allowed values and checksum before reuse."""
        if not isinstance(text, str) or len(text) > 8192:
            raise ValueError("Choose a small preparation JSON file.")
        try:
            doc = json.loads(text, object_pairs_hook=_fields)
            protocol = cls.from_settings(doc["settings"])
            if doc != json.loads(protocol.to_json()):
                raise ValueError("Changed or unsupported preparation protocol.")
        except (
            KeyError,
            TypeError,
            OverflowError,
            RecursionError,
            json.JSONDecodeError,
        ) as exc:
            raise ValueError("Invalid preparation protocol.") from exc
        return protocol

    @classmethod
    def from_settings(cls, settings: dict[str, Any]) -> WaterProtocol:
        """Read an explicit, closed set of settings with unit-labelled values."""
        if not isinstance(settings, dict):
            raise ValueError("Expected preparation settings.")
        values = dict(settings)
        for key in ("concentration_mol_L", "density_g_cm3"):
            x = values.get(key)
            if (
                not isinstance(x, (float, int))
                or isinstance(x, bool)
                or abs(x) > 2
                or not math.isfinite(x)
            ):
                raise ValueError("Missing or invalid " + key)
        try:
            protocol = cls(
                name=values["name"],
                reference_ph=values["reference_ph"],
                concentration=values["concentration_mol_L"] * mol_per_liter,
                density=values["density_g_cm3"] * g_per_cm3,
                charges=values["charges"],
                nacl_pairs=values["nacl_pairs"],
                pre_optimize=values["pre_optimize"],
                box_shape=values["box_shape"],
                force_field=values["force_field"],
            )
        except KeyError as exc:
            raise ValueError("Incomplete preparation settings.") from exc
        if values != protocol.settings:
            raise ValueError("Unknown or incompatible preparation setting.")
        return protocol

    def prepare(
        self, ligand: LigandPreparation, *, form: str, counterion: str | None
    ) -> PreparedSolution:
        """Build the selected solute and review its periodic cell before any run."""
        return PreparedSolution(self, ligand, form, counterion)


@dataclass(frozen=True)
class PreparedSolution(_WaterModel):
    """Fixed local graph with separate parent evidence and counterion accounting."""

    protocol: WaterProtocol
    ligand: LigandPreparation
    form: str
    counterion: str | None
    molecule: Molecule = field(init=False, repr=False)
    seed: int = field(init=False)
    solvent: str = field(init=False, default="water")
    charges: str = field(init=False)
    concentration: Quantity = field(init=False)
    density: Quantity = field(init=False)
    nacl_pairs: int = field(init=False)
    box_shape: str = field(init=False)
    force_field: str = field(init=False)

    def __post_init__(self) -> None:
        if not isinstance(self.protocol, WaterProtocol) or not isinstance(
            self.ligand, LigandPreparation
        ):
            raise ValueError("Choose a reviewed ligand and water protocol.")
        for attr in (
            "charges",
            "concentration",
            "density",
            "nacl_pairs",
            "box_shape",
            "force_field",
        ):
            object.__setattr__(self, attr, getattr(self.protocol, attr))
        object.__setattr__(self, "seed", self.ligand.review["seed"])
        expected = self._validate_composition()
        graph = self._solute_graph()
        if self.ligand.forms[self.form]["charge_e"] != expected or sum(
            abs(a.GetFormalCharge()) for a in graph.GetAtoms()
        ) != abs(expected):
            raise ValueError(
                "Match one counterion to the selected form. Multiple charged sites are unsupported."
            )
        full = embed_graph(graph, self.seed)
        if self.protocol.pre_optimize:
            mmff94(full, minimize=True)
        molecule = from_conformer(full, _digest(self.ligand.forms[self.form]))
        check_graph_geometry(graph, molecule, "selected form")
        self._check_size(molecule)
        object.__setattr__(self, "molecule", molecule)

    def _solute_graph(self) -> Any:
        return self.ligand._selected_graph(self.form)

    @property
    def parameters(self) -> dict[str, object]:
        """Record original identity, explicit transformation and complete settings."""
        return dict(
            parent_review=self.ligand.review,
            selected_form=self.form,
            model=self.ligand.forms[self.form],
            geometry="RDKit ETKDGv3 + MMFF94"
            if self.protocol.pre_optimize
            else "RDKit ETKDGv3",
            protocol=json.loads(self.protocol.to_json()),
            **self._model_parameters(),
        )
