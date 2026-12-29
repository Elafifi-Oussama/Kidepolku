"""The general electronic route gives one answer on PySCF, Psi4 and NWChem."""

import json
import math
import shutil
from dataclasses import replace
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import pytest

from kidepolku import Study, StudyError, _electrons
from kidepolku._electrons import BASES, ISOTOPES, basis_set, point, read_basis, translate

ENGINES = [
    pytest.param("PySCF", marks=pytest.mark.skipif(not find_spec("pyscf"), reason="pyscf")),
    pytest.param("Psi4", marks=pytest.mark.skipif(not shutil.which("psi4"), reason="psi4")),
    pytest.param(
        "NWChem", marks=pytest.mark.skipif(not shutil.which("nwchem"), reason="nwchem")
    ),
]
WATER = """\
study: energy
method: RHF
basis: 6-31G*
geometry: nm
  O 0 0 0.01173
  H 0 0.07572 -0.04692
  H 0 -0.07572 -0.04692
"""


def _request(text: str, **changes: Any) -> _electrons.Electrons:
    request = Study.parse(text, **changes).electrons()
    assert request is not None
    return request


def test_older_profiles_stay_where_they_were() -> None:
    assert Study.parse(WATER, basis="6-31G").electrons() is None
    assert Study.parse(WATER, method="GFN2-xTB", basis="").electrons() is None
    assert Study.parse(WATER, method="PBE", basis="PW-PAW-50RY").electrons() is None


def test_defaults_are_written_back() -> None:
    study = Study.parse(WATER, method="b3lyp", basis="6-31g(d)")
    assert study.words["basis"] == "6-31G*"
    assert study.words["functions"] == "cartesian"
    assert study.words["grid"] == "99 590"
    again = Study.parse(study.text())
    assert again.electrons() == study.electrons()


@pytest.mark.parametrize(
    "change, message",
    [
        ({"multiplicity": "2"}, "Use an odd number"),
        ({"multiplicity": "3"}, "Use UHF"),
        ({"charge": "1"}, "Use an even number"),
        ({"basis": "6-31G(3df)"}, "not shipped"),
        ({"basis": "mine.nw"}, "cannot read"),
        ({"basis": "\\\\server\\x.nw"}, "Network paths"),
        ({"basis": ""}, "basis: missing"),
        ({"grid": "99 590"}, "no grid"),
        ({"method": "PBE", "grid": "99 600"}, "angular"),
        ({"solvent": "water"}, "solvent"),
        ({"smiles": "O"}, "not in two ways"),
    ],
)
def test_mistakes_are_explained(change: dict[str, Any], message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(WATER, **{"cores": "1", **change})


def test_counts_do_not_need_an_engine() -> None:
    request = _request(WATER)
    # Three s, two p and six Cartesian d on oxygen, two s on each hydrogen.
    assert request.functions == 3 + 6 + 6 + 2 * 2
    assert (request.alpha, request.beta) == (5, 5)
    assert replace(request, spherical=True).functions == 18
    away = _request(WATER.replace("0 0 0.01173", "0 0 100"))
    far = math.hypot(100.04692, 0.07572)
    by_hand = 0.0529177210544 * (1 / 0.15144 + 2 * 8 / far)
    assert away.repulsion == pytest.approx(by_hand, rel=1e-12)


@pytest.mark.parametrize("name", BASES)
def test_shipped_basis_sets(name: str) -> None:
    _, shells, spherical = basis_set(name, None)
    assert {"H", "C", "O"} <= set(shells)
    six_d = ("3-21G", "6-31G", "6-31G*", "6-31G**", "6-31+G*")
    assert spherical is (name not in six_d)
    for symbol, rows in shells.items():
        room = sum(shell.functions(spherical) for shell in rows)
        assert 2 * room >= _electrons.NUMBERS[symbol], symbol


@pytest.mark.skipif(not find_spec("basis_set_exchange"), reason="basis_set_exchange")
def test_shipped_numbers_are_the_published_ones() -> None:
    get_basis = import_module("basis_set_exchange").get_basis

    for name in ("6-31G*", "cc-pVTZ", "def2-TZVP"):
        _, shells, _ = basis_set(name, None)
        numbers = [_electrons.NUMBERS[s] for s in shells]
        published = get_basis(name, elements=numbers)["elements"]
        for symbol, z in zip(shells, numbers, strict=True):
            rows = published[str(z)]["electron_shells"]
            ours = sorted(x for s in shells[symbol] for x in s.exponents)
            assert ours == sorted(float(x) for r in rows for x in r["exponents"])


@pytest.mark.skipif(not find_spec("pyscf"), reason="pyscf")
def test_isotope_masses() -> None:
    data = import_module("pyscf.data.elements")
    table = data.COMMON_ISOTOPE_MASSES
    assert ISOTOPES == {data.ELEMENTS[z]: table[z] for z in range(1, 37)}


def test_basis_file_is_read_with_care(tmp_path: Path) -> None:
    text = 'basis "ao basis" spherical\nH S\n 1.0D+00 0.5 0.1\n 2.0 0.5 0.9\nend\n'
    shells, spherical = read_basis(text, "x")
    assert spherical is True
    assert shells["H"][0].exponents == (1.0, 2.0)
    assert shells["H"][0].functions(True) == 2
    for bad in ("H S\n 1.0\n", "H Q\n 1 1\n", "H S\n 1 x\n", "1 1\n", "H SP\n 1 1\n"):
        with pytest.raises(StudyError):
            read_basis(bad, "x")
    with pytest.raises(StudyError, match="core potentials"):
        read_basis(text.replace("end", "ECP"), "x")
    (tmp_path / "my.nw").write_text(text)
    (tmp_path / "h2.study").write_text(
        "study: energy\nmethod: RHF\nbasis: my.nw\ngeometry: nm\n  H 0 0 0\n  H 0 0 0.074\n"
    )
    assert _request((tmp_path / "h2.study").read_text(), basis="STO-3G", cores="1")
    request = Study.read(tmp_path / "h2.study").electrons()
    assert request is not None and request.functions == 4


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize(
    "change, energy",
    [
        # Computed once with PySCF 2.15.1. The other engines must find the same numbers.
        pytest.param({}, -76.0105049953, id="RHF"),
        pytest.param({"method": "B3LYP"}, -76.4087308222, id="B3LYP"),
        pytest.param(
            {"method": "UHF", "charge": "1", "multiplicity": "2", "basis": "cc-pVDZ"},
            -75.6318725943,
            id="UHF",
        ),
    ],
)
def test_one_answer_on_every_engine(
    engine: str, change: dict[str, Any], energy: float, tmp_path: Path
) -> None:
    study = Study.parse(WATER, engine=engine, **change)
    assert study.check().ok
    result = study.run(output=tmp_path)[0]
    found = json.loads((result.directory / "electronic.json").read_text())
    # Hartree-Fock has no grid, so its tolerance is a hundred times smaller.
    assert found["total_energy_hartree"] == pytest.approx(
        energy, abs=3e-7 if "B3LYP" in str(change) else 3e-9
    )
    if "charge" not in change:
        assert result["dipole"].value > 0.04
    else:
        assert result["S squared"].value == pytest.approx(0.7561, abs=1e-4)


@pytest.mark.parametrize("engine", ENGINES)
def test_general_contraction_and_heavy_atoms(engine: str, tmp_path: Path) -> None:
    text = (
        "study: energy\nmethod: RHF\nbasis: cc-pVDZ\ngeometry: nm\n  H 0 0 0\n"
        "  Cl 0.01 0.02 0.126\n"
    )
    found = point(_request(text), engine, tmp_path / "x")
    # Every engine receives the same 23 functions with a general contraction on chlorine.
    assert found.energy == pytest.approx(-460.0889, abs=2e-3)
    pulled = [sum(row[i] for row in found.gradient) for i in range(3)]
    assert max(map(abs, pulled)) < 5e-6


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize(
    "old, new, message",
    [
        ("units", "units ang", "geometry|moved the nuclei"),
        ("charge", "charge", "alpha|beta"),
    ],
)
def test_wrong_translation_is_caught(
    engine: str, old: str, new: str, message: str, tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:  # fmt: skip
    request = _request(WATER)
    good = translate(request, engine)
    ((name, text),) = good.files.items()
    wrong = {
        ("units", "PySCF"): ('"Bohr"', '"Angstrom"'),
        ("units", "Psi4"): ("units bohr", "units angstrom"),
        ("units", "NWChem"): ("units bohr", "units angstrom"),
        ("charge", "PySCF"): ("mol.charge = 0", "mol.charge = 2"),
        ("charge", "Psi4"): ("mol {\n0 1", "mol {\n2 1"),
        ("charge", "NWChem"): ("charge 0", "charge 2"),
    }[old, engine]
    assert wrong[0] in text
    changed = replace(good, files={name: text.replace(*wrong)})
    monkeypatch.setattr(_electrons, "translate", lambda *_: changed)
    with pytest.raises(ValueError, match=message):
        point(request, engine, tmp_path / "x")


@pytest.mark.skipif(
    not (find_spec("pyscf") and find_spec("scipy")), reason="pyscf and scipy"
)
def test_infrared_from_the_general_route(tmp_path: Path) -> None:
    """Published HF/6-31G* values of water are 1827, 4070 and 4189 cm^-1."""
    run = Study.parse(WATER, study="infrared", engine="PySCF").run(output=tmp_path)
    waves = [run[0][f"mode {i}"].value for i in (1, 2, 3)]
    assert waves == pytest.approx([1826.5, 4070.5, 4188.7], abs=0.5)
    assert [run[0][f"intensity {i}"].value for i in (1, 2, 3)] == pytest.approx(
        [107.3, 18.2, 58.1], abs=0.2
    )
    shape = (run[0].directory / "optimize" / "optimized.xyz").read_text().splitlines()
    o, h = ([float(x) for x in shape[i].split()[1:]] for i in (2, 3))
    assert math.dist(o, h) == pytest.approx(0.9473, abs=2e-4)


def test_nwchem_forces_are_too_coarse_for_modes() -> None:
    study = Study.parse(WATER, study="frequencies")
    assert "six decimals" in study.left_out()["NWChem"]
    assert not Study.parse(WATER, study="frequencies", engine="NWChem").check().ok
    assert not Study.parse(WATER, engine="XTB").check().ok


@pytest.mark.skipif(not find_spec("rdkit"), reason="rdkit")
def test_smiles_gives_a_starting_shape() -> None:
    study = Study.parse(
        "study: optimize\nsmiles: C[NH3+]\nmethod: PBE0\nbasis: def2-SVP\nengine: all\n"
    )
    request = study.electrons()
    assert request is not None and request.charge == 1 and len(request.symbols) == 8
    assert study.words["charge"] == "1"
    with pytest.raises(StudyError, match="the smiles line says 1"):
        Study.parse(study.text(), charge="0")


def test_a_few_dependent_functions_are_reported_for_one_geometry() -> None:
    request = _request(WATER, basis="aug-cc-pVDZ")
    data = dict(
        functions=request.functions,
        orbitals=request.functions - 1,
        alpha=request.alpha,
        beta=request.beta,
        nuclear_repulsion=request.repulsion,
        energy=-76.0,
        spin_square=0.0,
        converged=True,
        gradient=[[0.0, 0.0, 0.0]] * 3,
    )
    assert _electrons.verify(request, data, spare=1) == 1
    with pytest.raises(ValueError, match="removed 1 nearly dependent"):
        _electrons.verify(request, data)
    with pytest.raises(ValueError, match="removed 41"):
        _electrons.verify(request, data | {"orbitals": 0}, spare=1)
