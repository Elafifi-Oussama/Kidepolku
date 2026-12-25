"""Checked molecule previews and bounded desktop calculations using the public profiles."""

from __future__ import annotations

import csv as csv_format
import io
import json
import math
import shutil
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec
from pathlib import Path
from typing import Any

from .. import (
    GROMACS,
    XTB,
    DFTBPlus,
    K,
    Ligand,
    OpenMM,
    PreparedSolution,
    Psi4,
    PySCF,
    QuantumEspresso,
    QuantumStudy,
    Solution,
    TBLite,
    bar,
    engines,
    fs,
    g_per_cm3,
    mol_per_liter,
    ps,
)
from .._relaxation import IR_PROFILES, PROFILES, check_profile
from ..bio._assignment import PINS
from ..bio._cache import Asset
from ..bio._compound_view import _structure
from ..bio._pubchem import prepare
from ..bio.search import (
    _CITATION,
    _SOURCE,
    CompoundMatch,
    CompoundSearch,
    _ids,
    _index_url,
    _receipt,
    _slice,
    _snapshot,
)
from ..engine_choice import BACKENDS as _BACKENDS
from ..engine_choice import MODELS as _MODELS
from ..study import StudyError, from_quantum
from ..xtb import ALPB_CONTROL, ALPB_SOLVENTS
from ._geometry import LocalGeometry, atom_limit, extended_study, geometry
from ._history import save_result

Data = dict[str, Any]
_EXAMPLES = Path(__file__).with_name("examples.json")


def _sample_pages() -> list[CompoundSearch]:
    """Build the same checked assets as the database connector, without a network call."""

    def asset(data: Data, url: str) -> Asset:
        return Asset(
            _EXAMPLES,
            _SOURCE,
            url,
            data["fetched_at"],
            None,
            _CITATION,
            data["sha256"],
            data["data"].encode(),
        )

    pages = []
    for item in json.loads(_EXAMPLES.read_bytes()):
        query = item["name"]
        index = asset(item["index"], _index_url(query, 1, 10, True, False, False))
        _, url = _slice(_ids(index), 1, 10)
        page = _snapshot(query, 1, 10, index, asset(item["records"], url), True, False)
        if page.total != 1:
            raise ValueError("An example must identify one record.")
        pages.append(page)
    return pages


def example(cid: int) -> Ligand:
    """Load one explicitly named Studio example by its public CID, fully offline."""
    for page in _sample_pages():
        if page.matches[0].cid == cid:
            return page.choose(cid=cid)
    raise ValueError("Unknown example CID.")


def _water_requirements() -> list[str]:
    missing = []
    for package, pin in {
        **PINS,
        "openff-interchange": "0.5.5.post1",
        "openmm": "8.6.1",
    }.items():
        try:
            if version(package) == pin:
                continue
        except PackageNotFoundError:
            pass
        missing.append(f"{package} {pin}")
    return missing


def providers() -> Data:
    """Check optional dependencies before offering a local route."""
    info = {}
    water = _water_requirements()
    for item in engines():
        if item.name not in (*_BACKENDS, "OpenMM", "GROMACS"):
            continue
        reason = "" if item.detected else f"Requires {item.requirement}."
        if item.name in ("CP2K", "DFTBPlus", "QuantumEspresso") and not reason:
            try:
                _BACKENDS[item.name]().require()
            except FileNotFoundError as exc:
                reason = str(exc)
        if item.name in ("OpenMM", "GROMACS"):
            missing = water.copy()
            if item.name == "GROMACS" and not find_spec("MDAnalysis"):
                missing.append("MDAnalysis")
            if missing:
                reason = (
                    reason + " Water setup requires " + ", ".join(missing) + "."
                ).strip()
        info[item.name] = dict(
            reason=reason,
            models=_MODELS.get(item.name, {}),
            relaxation=PROFILES.get(item.name, ()),
            infrared=IR_PROFILES.get(item.name, ()),
        )
    return info


def _integer(value: object, low: int, high: int, what: str) -> int:
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"{what} must be an integer from {low} to {high}.")
    return value


def _number(value: object, low: float, high: float, what: str) -> float:
    if (
        not isinstance(value, (int, float))
        or isinstance(value, bool)
        or not low <= value <= high
    ):
        raise ValueError(f"{what} must be between {low} and {high}.")
    return float(value)


def lookup(data: Data, cache: Path | None, offline: bool) -> CompoundSearch:
    """Only explicit name, formula and structure searches can contact PubChem."""
    mode, query = data.get("mode"), data.get("query")
    if mode not in ("name", "exact", "formula", "smiles") or not isinstance(query, str):
        raise ValueError("Select a search mode and enter a query.")
    return Ligand.search(
        query if mode in ("name", "exact") else None,
        exact=mode == "exact",
        formula=query if mode == "formula" else None,
        smiles=query if mode == "smiles" else None,
        page=_integer(data.get("page"), 1, 10000000, "Page"),
        cache_dir=cache,
        offline=offline,
    )


def card(key: str, item: CompoundMatch) -> Data:
    """Expose safe display fields and the RDKit drawing as an image URL only."""
    image = _structure(item)
    thumb = _structure(item, thumbnail=True)
    return dict(
        key=key,
        cid=item.cid,
        title=item.title or item.iupac_name or f"CID {item.cid}",
        formula=item.formula,
        charge=int(item.charge.value),
        iupac=item.iupac_name,
        inchikey=item.inchikey,
        smiles=item.smiles,
        url=item.url,
        thumb=thumb.split('src="', 1)[1].split('"', 1)[0] if thumb else None,
        image=image.split('src="', 1)[1].split('"', 1)[0] if image else None,
    )


@dataclass(frozen=True)
class Candidate:
    """A session-bound PubChem record and the original source page."""

    page: CompoundSearch
    hit: CompoundMatch
    sample: bool = False

    def ligand(self) -> Ligand:
        """Revalidate both response hashes and the molecular identity."""
        item = self.page.choose(cid=self.hit.cid)
        if item.charge.value != 0:
            raise ValueError(
                "Studio calculations require a neutral molecule. Review the graph in Prepare ligand."
            )
        if not item.smiles or len(item.smiles) > 256:
            raise ValueError(
                "Studio needs a small molecule with SMILES of up to 256 characters."
            )
        return item

    def preview(self, seed: int, pre_optimize: str | None = None) -> Data:
        """Generate the same seeded conformation used in both calculation routes."""
        item = self.ligand()
        molecule, source = prepare(item, item.cid, 0, seed, pre_optimize=pre_optimize)
        if not 2 <= len(molecule.atoms) <= 64:
            raise ValueError("Studio accepts 2 to 64 atoms including hydrogens.")
        return dict(
            **geometry(molecule),
            seed=seed,
            **({"pre_optimize": pre_optimize} if pre_optimize else {}),
            source=source.embedding,
            receipt=_receipt(self.page, self.hit),
        )

    def code(self, cache: Path | None) -> str:
        """Show the identity handoff without launching a calculation."""
        if self.sample:
            return f"from kidepolku.studio import example\ncompound = example(cid={self.hit.cid})"
        page = self.page
        key = "formula" if page.by_formula else "smiles" if page.by_smiles else "name"
        folder = f", cache_dir={str(cache)!r}" if cache else ""
        return (
            "from kidepolku import Ligand\n"
            f"hits = Ligand.search({key}={page.query!r}, page={page.page}, "
            f"exact={page.exact!r}, offline=True{folder})\n"
            f"compound = hits.choose(cid={self.hit.cid})"
        )


@dataclass(frozen=True)
class Plan:
    """A single reviewed run. Runs accept no new coordinates, paths or commands."""

    candidate: Candidate | LocalGeometry
    study: QuantumStudy | Solution | PreparedSolution
    settings: Data
    preview: Data

    def execute(self, root: Path, run_id: str) -> Data:
        """Run the exact reviewed study and preserve typed and native evidence locally."""
        output = root / run_id
        output.mkdir(parents=True, exist_ok=False)
        settings = self.settings
        engine = settings["engine"]
        kind = settings["kind"]
        target = output / "engine"
        (output / "request.json").write_text(
            json.dumps(self.preview, indent=2), encoding="utf-8"
        )
        results: Data = {}
        if isinstance(self.study, (Solution, PreparedSolution)):
            dynamics = self.study.simulate(
                temperature=settings["temperature"] * K,
                duration=settings["duration"] * ps,
                pressure=settings["pressure"] * bar
                if settings["pressure"] is not None
                else None,
                sample_every=50 * fs,
                backend=OpenMM(directory=target)
                if engine == "OpenMM"
                else GROMACS(directory=target),
            )
            series = {
                "Temperature (K)": dynamics.temperature,
                "Potential energy (kJ/mol)": dynamics.potential_energy,
                "Kinetic energy (kJ/mol)": dynamics.kinetic_energy,
            }
            if dynamics.pressure:
                series["Pressure (bar)"] = tuple(x.to(bar) for x in dynamics.pressure)
                series["Volume (nm³)"] = dynamics.volume
                series["Density (g/cm³)"] = dynamics.densities
                series["Solute (mol/L)"] = dynamics.concentrations
            results.update(
                times=[x.to(ps).value for x in dynamics.times],
                series={k: [a.value for a in v] for k, v in series.items()},
                waters=dynamics.water_count,
                sodium=dynamics.sodium_count,
                chloride=dynamics.chloride_count,
                box_lengths_nm=[q.value for q in dynamics.box_lengths],
                atoms=dynamics.atom_count,
                minimization=dynamics.minimization.status,
            )
            csv = _samples(target, bool(dynamics.pressure))
            (output / "observables.csv").write_text(csv, encoding="utf-8", newline="")
        else:
            if kind in ("optimize", "frequencies", "infrared"):
                relaxer = _BACKENDS[engine](directory=target)
                if not isinstance(relaxer, (XTB, TBLite, PySCF, Psi4, DFTBPlus)):
                    raise ValueError("Unsupported geometry optimization engine.")
                opt = self.study.optimize(backend=relaxer)
                if kind in ("frequencies", "infrared"):
                    modes = opt.frequencies()
                    results.update(
                        wavenumbers=[x.value for x in modes.wavenumbers],
                        imaginary=modes.imaginary_modes,
                        warnings=modes.warnings,
                        linear=modes.linear,
                        mode_vectors=modes.vectors,
                    )
                    if kind == "infrared":
                        spectrum = modes.infrared_spectrum()
                        results.update(intensities=[x.value for x in spectrum.intensities])
                point = opt.final
                results.update(
                    initial=opt.initial.energy.value,
                    iterations=opt.iterations,
                    optimized=geometry(opt.molecule),
                )
            else:
                point = self.study.run(backend=_BACKENDS[engine](directory=target))
            results.update(
                energy=point.energy.value,
                energy_kind=point.energy_kind,
                forces=[[x.value for x in force] for force in point.forces],
            )
            path = point.export_csv(output / "forces.csv")
            if kind in ("frequencies", "infrared"):
                path = target / "frequencies" / "frequencies.csv"
            if kind == "infrared":
                path = target / "frequencies" / "infrared" / "infrared.csv"
            csv = path.read_text(encoding="utf-8")
        native = json.loads((target / "provenance.json").read_bytes())
        if kind in ("frequencies", "infrared"):
            native["frequencies"] = json.loads(
                (target / "frequencies" / "provenance.json").read_bytes()
            )
        if kind == "infrared":
            native["infrared"] = json.loads(
                (target / "frequencies" / "infrared" / "provenance.json").read_bytes()
            )
        response = dict(
            id=run_id,
            settings=settings,
            cid=self.candidate.hit.cid if isinstance(self.candidate, Candidate) else None,
            title=self.candidate.hit.title
            if isinstance(self.candidate, Candidate)
            else self.candidate.title,
            results=results,
            provenance=native,
            request=self.preview,
            csv=csv,
        )
        save_result(output, response)
        return response


def _samples(target: Path, pressure: bool) -> str:
    """Combine the two verified engine exports only at matching sample times."""
    raw = (target / "samples.csv").read_text(encoding="utf-8")
    if not pressure:
        return raw
    cell = (target / "cell.csv").read_text(encoding="utf-8")
    a, b = csv_format.reader(io.StringIO(raw)), csv_format.reader(io.StringIO(cell))
    combined = io.StringIO()
    writer = csv_format.writer(combined, lineterminator="\n")
    writer.writerow([*next(a), *next(b)[1:]])
    for sample, row in zip(a, b, strict=True):
        if float(sample[1]) != float(row[0]):
            raise ValueError("Cell and energy sample times differ.")
        writer.writerow([*sample, *row[1:]])
    return combined.getvalue()


def prepare_plan(
    candidate: Candidate | LocalGeometry, data: Data, cache: Path | None
) -> Plan:
    """Reject altered identity, geometry, conditions or provider combinations."""
    settings = data.get("settings")
    if not isinstance(settings, dict):
        raise ValueError("Missing calculation settings.")

    kind, engine = settings.get("kind"), settings.get("engine")
    if not isinstance(engine, str) or engine not in providers():
        raise ValueError("Choose a supported local provider.")
    fields = {"engine", "kind"}
    item: Ligand | None = None
    seed = 0
    pre_optimize = settings.get("pre_optimize")
    recipe = ""
    if isinstance(candidate, Candidate):
        if "pre_optimize" in settings:
            if pre_optimize != "MMFF94":
                raise ValueError("Select MMFF94 or omit pre_optimize.")
            fields.add("pre_optimize")
            recipe = ", pre_optimize='MMFF94'"
        item = candidate.ligand()
        if type(data.get("cid")) is not int or data["cid"] != item.cid:
            raise ValueError("Confirm the displayed PubChem CID.")
        seed = _integer(settings.get("seed"), 1, 2147483645, "Seed")
        fields.add("seed")
        request = candidate.code(cache) + "\n"
        identity = _receipt(candidate.page, candidate.hit)
    else:
        if data.get("cid") is not None or kind == "water":
            raise ValueError(
                "Local coordinates have no verified CID. Choose a molecular calculation or use an eligible original record for explicit water."
            )
        request = candidate.code() + "\n"
        identity = candidate.receipt
        if len(candidate.molecule.atoms) > 64 and not extended_study(identity, settings):
            raise ValueError(
                "Above 64 atoms choose xTB single-point energy or optimization."
            )
    study: QuantumStudy | Solution
    if kind == "water":
        if (
            item is None
            or engine not in ("OpenMM", "GROMACS")
            or set(settings)
            != fields
            | {
                "temperature",
                "duration",
                "pressure",
                "charges",
                "concentration",
                "salt",
            }
        ):
            raise ValueError("Invalid water settings. Choose OpenMM or GROMACS.")
        temp = _number(settings["temperature"], 273, 330, "Temperature (K)")
        duration = _number(settings["duration"], 0.05, 10, "Duration (ps)")
        if not math.isclose(duration * 20, round(duration * 20), rel_tol=0, abs_tol=1e-10):
            raise ValueError("Use whole 0.05 ps intervals.")
        pressure = settings["pressure"]
        if pressure is not None:
            _number(pressure, 0.1, 100, "Pressure (bar)")
        charges = settings["charges"]
        if charges == "AM1-BCC" and not all(
            shutil.which(x) for x in ("antechamber", "sqm")
        ):
            raise ValueError("AM1-BCC requires AmberTools antechamber and sqm.")
        molarity = _number(settings["concentration"], 0.05, 0.2, "Molarity (mol/L)")
        salt = _integer(settings["salt"], 0, 5, "NaCl pairs")
        study = item.dissolve(
            confirm_cid=item.cid,
            solvent="water",
            concentration=molarity * mol_per_liter,
            density=1 * g_per_cm3,
            charges=charges,
            seed=seed,
            nacl_pairs=salt,
            pre_optimize=pre_optimize,
        )
        request += (
            f"from kidepolku import {engine}, K, bar, fs, ps, g_per_cm3, mol_per_liter\n"
            f"solution = compound.dissolve(confirm_cid={item.cid}, solvent='water',\n"
            f"    concentration={molarity} * mol_per_liter, density=1 * g_per_cm3,\n"
            f"    charges={charges!r}, seed={seed}, nacl_pairs={salt}{recipe})\n"
            f"result = solution.simulate(temperature={temp} * K, duration={duration} * ps,\n"
            f"    pressure={str(pressure) + ' * bar' if pressure is not None else 'None'}, "
            f"sample_every=50 * fs, backend={engine}())"
        )
        deck = None
    else:
        if "solvent" in settings:
            if (
                engine != "XTB"
                or kind not in ("point", "optimize")
                or not isinstance(settings["solvent"], str)
                or settings["solvent"] not in ALPB_SOLVENTS
            ):
                raise ValueError(
                    "Choose a supported ALPB solvent with xTB energy or optimization."
                )
            fields.add("solvent")
        if (
            kind not in ("point", "optimize", "frequencies", "infrared")
            or engine not in _MODELS
            or set(settings) != fields | {"method", "basis"}
        ):
            raise ValueError("Invalid electronic study or provider.")
        method, basis = settings["method"], settings["basis"]
        if not isinstance(method, str) or basis not in _MODELS[engine].get(method, ()):
            raise ValueError("Incompatible method, basis or engine.")
        if isinstance(candidate, LocalGeometry):
            study = candidate.molecule.quantum(
                method=method, basis=basis, charge=0, multiplicity=1
            )
            call = "study = molecule.quantum("
        else:
            assert item is not None
            study = item.quantum(
                confirm_cid=item.cid,
                seed=seed,
                pre_optimize=pre_optimize,
                charge=0,
                multiplicity=1,
                method=method,
                basis=basis,
            )
            call = f"study = compound.quantum(confirm_cid={item.cid}, seed={seed}{recipe},"
        environment = ""
        if "solvent" in settings:
            study = study.in_solvent(settings["solvent"])
            environment = f"study = study.in_solvent({study.solvent!r})\n"
        if kind in ("frequencies", "infrared") or (kind == "optimize" and engine != "XTB"):
            check_profile(study, engine, infrared=kind == "infrared")
        deck = study.translate(backend=_BACKENDS[engine]())
        request += (
            f"from kidepolku import {engine}\n{call}\n"
            f"    charge=0, multiplicity=1, method={method!r}, basis={basis!r})\n"
            f"{environment}"
            f"result = study.{'optimize' if kind != 'point' else 'run'}(backend={engine}())\n"
            + (
                "print(result.energy_kind, result.energy)"
                if engine == "MOPAC"
                else "print(result.energy)"
            )
        )
        if kind in ("frequencies", "infrared"):
            request += (
                "\nmodes = result.frequencies()\nprint(modes.wavenumbers, modes.warnings)"
            )
        if kind == "infrared":
            request += "\nspectrum = modes.infrared_spectrum()\nprint(spectrum.intensities, spectrum.plot())"
    geo = geometry(study.molecule)
    if (
        len(geo["points"]) > atom_limit(identity)
        or len(geo["points"]) < 2
        or geo["sha256"] != data.get("geometry")
    ):
        raise ValueError("Geometry mismatch. Reload the selected structure and seed.")
    reason = providers()[engine]["reason"]
    if (
        kind in ("optimize", "frequencies", "infrared")
        and engine in PROFILES
        and not all(find_spec(p) for p in ("scipy", "numpy"))
    ):
        reason = "Install kidepolku[vibrations] for BFGS and harmonic modes."
    if not reason and isinstance(study, QuantumStudy):
        backend = _BACKENDS[engine]()
        if isinstance(backend, (DFTBPlus, QuantumEspresso)):
            try:
                backend.check_data(study)
            except (ValueError, OSError) as exc:
                reason = str(exc)
    preview = dict(
        settings=settings,
        geometry=geo,
        code=request,
        input=deck,
        reason=reason,
        identity=identity,
    )
    if isinstance(study, QuantumStudy):
        try:
            preview["study_file"] = from_quantum(study, kind, engine).text()
        except StudyError:
            # Isotope masses stay in the Python request, never silently dropped.
            pass
    if isinstance(study, QuantumStudy) and study.solvent:
        preview["solvation"] = dict(
            solvent=study.solvent,
            model="ALPB",
            control=ALPB_CONTROL,
            gradient=XTB().command(study),
            optimization=XTB().command(study, max_steps=200)
            if kind == "optimize"
            else None,
        )
    return Plan(candidate, study, settings, preview)
