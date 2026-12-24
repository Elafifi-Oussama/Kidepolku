"""Read selected PubChem properties without inferring a simulation topology."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any
from urllib.parse import quote

if TYPE_CHECKING:
    from .._optimization import Optimization
    from ..quantum import QuantumStudy
    from ..solution import Solution
    from .search import CompoundSearch, SearchChoice

from ..units import Quantity, e
from ._cache import PROPERTIES, Asset, fetch
from ._common import BioError, json_record
from ._graph import ReviewedLigand, review


@dataclass(frozen=True)
class Ligand:
    """PubChem Compound metadata with formal charge in elementary charge units."""

    cid: int
    formula: str
    charge: Quantity
    smiles: str | None
    has_3d: bool | None
    assets: tuple[Asset, ...]
    warnings: tuple[str, ...] = (
        "Check the CID, stereochemistry and protonation. Formal charge is not a set of partial charges.",
        "A conformer count does not establish a bound pose or a simulation-ready force field.",
    )

    search_choice: SearchChoice | None = None

    @staticmethod
    def search(
        name: str | None = None,
        *,
        formula: str | None = None,
        smiles: str | None = None,
        page: int = 1,
        page_size: int = 10,
        exact: bool = False,
        cache_dir: Path | str | None = None,
        offline: bool = False,
    ) -> CompoundSearch:
        """Review one PubChem page by name, molecular formula or exact SMILES."""
        from .search import search

        return search(name, page, page_size, cache_dir, offline, exact, formula, smiles)

    @staticmethod
    def from_selection(path: str | Path, *, cache_dir: Path | str | None = None) -> Ligand:
        """Check a visual choice against the original local PubChem page, offline."""
        from .search import restore_choice

        return restore_choice(Path(path), cache_dir)

    def dissolve(
        self,
        *,
        confirm_cid: int,
        solvent: str,
        concentration: Quantity,
        density: Quantity,
        charges: str,
        seed: int,
        geometry: Optimization | None = None,
        nacl_pairs: int = 0,
        counterion: str | None = None,
        pre_optimize: str | None = None,
    ) -> Solution:
        """Plan one confirmed solute with explicit water and optional ions."""
        from ..solution import Solution

        return Solution(
            self,
            confirm_cid,
            solvent,
            concentration,
            density,
            charges,
            seed,
            geometry,
            nacl_pairs,
            counterion,
            pre_optimize,
        )

    def quantum(
        self,
        *,
        confirm_cid: int,
        seed: int,
        method: str,
        charge: int,
        multiplicity: int,
        basis: str | None = None,
        pre_optimize: str | None = None,
    ) -> QuantumStudy:
        """Prepare one confirmed PubChem species locally and request a quantum study."""
        from ..quantum import QuantumStudy
        from ._pubchem import prepare

        molecule, origin = prepare(
            self, confirm_cid, charge, seed, pre_optimize=pre_optimize
        )
        return QuantumStudy(
            molecule,
            method,
            basis,
            charge,
            multiplicity,
            f"PubChem CID {self.cid}, local RDKit ETKDGv3 conformer"
            + (", MMFF94 pre-optimized" if pre_optimize else ""),
            pubchem=origin,
        )

    @staticmethod
    def review_sdf(path: str | Path) -> ReviewedLigand:
        """Review a mapped S-butanol graph or the packaged ethanol record."""
        return review(path)

    @classmethod
    def from_pubchem(
        cls,
        compound: str | int,
        *,
        cache_dir: Path | str | None = None,
        offline: bool = False,
    ) -> Ligand:
        """Look up one unambiguous record by a simple name or positive integer CID."""
        if type(compound) is int and 0 < compound < 10**10:
            key = f"cid/{compound}"
        elif (
            isinstance(compound, str)
            and len(compound) <= 80
            and re.fullmatch(
                r"(?:\([RS]\)-)?[a-zA-Z0-9][a-zA-Z0-9-]*(?: [a-zA-Z0-9-]+)*", compound
            )
            and not compound.isdigit()
        ):
            # Preserve upper-case stereodescriptors. Lower-case r/s have a
            # distinct meaning for pseudoasymmetric centres.
            prefix = compound[:4] if compound.startswith("(") else ""
            key = "name/" + quote(prefix + compound[len(prefix) :].lower(), safe="")
        else:
            raise BioError(
                "Use a simple compound name such as caffeine or an integer CID such as 2519."
            )
        return fetch(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{key}/property/{PROPERTIES}/JSON",
            source="PubChem PUG REST",
            citation="NCBI PubChem Compound via PUG REST. Kim et al. (2018), https://doi.org/10.1093/nar/gky294",
            cache_dir=cache_dir,
            offline=offline,
            parse=lambda asset: cls._parse(asset, compound),
        )

    @classmethod
    def _parse(cls, asset: Asset, compound: str | int) -> Ligand:
        record = json_record(asset.data, "PubChem")
        table = record.get("PropertyTable")
        items = table.get("Properties") if isinstance(table, dict) else None
        if not isinstance(items, list) or len(items) != 1 or not isinstance(items[0], dict):
            raise BioError(
                "Expected exactly one PubChem compound. Check the name or specify one CID."
            )
        return cls._entry(asset, items[0], compound)

    @classmethod
    def _entry(cls, asset: Asset, entry: dict[str, Any], compound: str | int) -> Ligand:
        cid, formula, charge = (
            entry.get("CID"),
            entry.get("MolecularFormula"),
            entry.get("Charge"),
        )
        count, smiles = entry.get("ConformerCount3D"), entry.get("SMILES")
        if (
            type(cid) is not int
            or cid <= 0
            or (isinstance(compound, int) and cid != compound)
            or not isinstance(formula, str)
            or not formula.strip()
            or not formula.isprintable()
            or type(charge) is not int
            or abs(charge) > 10**6
            or (count is not None and (type(count) is not int or count < 0))
            or (
                smiles is not None
                and (not isinstance(smiles, str) or not smiles.isprintable() or not smiles)
            )
        ):
            raise BioError(
                "Invalid PubChem identity, formula, formal charge or conformer metadata."
            )
        return cls(
            cid, formula, charge * e, smiles, None if count is None else count > 0, (asset,)
        )
