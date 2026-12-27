import shutil
from typing import Any

import pytest

from kidepolku import Study, StudyError

pytestmark = pytest.mark.skipif(
    not shutil.which("antechamber") or not shutil.which("sqm"), reason="AmberTools"
)


def study(smiles: str) -> str:
    return (
        f"study: simulation\nmolecule it: 1\n  smiles: {smiles}\n  forcefield: openff-2.2.1\n"
        "  charges: AM1-BCC\nbox: 3 nm\ncutoff: 0.9 nm\ntemperature: 300 K\nensemble: NVT\n"
        "time: 1 ps\n"
    )


@pytest.mark.parametrize("smiles", ["CCO", "CC(=O)[O-]", "CC(=O)OC"])
def test_same_charges_as_openff(smiles: str) -> None:
    toolkit = pytest.importorskip("openff.toolkit")
    tools: Any = pytest.importorskip("openff.toolkit.utils.toolkits")
    text = study(smiles)
    if "-" in smiles:
        text = text.replace(
            "box:", "molecule na: 1\n  model: Na+\nmolecule water: 5\n  model: TIP3P\nbox:"
        )
    kind = Study.parse(text).setup().contents[0][0]
    molecule = toolkit.Molecule.from_smiles(smiles)
    molecule.generate_conformers(n_conformers=1)
    molecule.assign_partial_charges(
        "am1bcc",
        use_conformers=molecule.conformers,
        toolkit_registry=tools.AmberToolsToolkitWrapper(),
    )
    found = [s.charge for s in kind.sites]
    assert found == pytest.approx([float(q.m) for q in molecule.partial_charges], abs=1e-9)


def test_a_proton_that_moves_is_refused() -> None:
    # Beta-alanine: the ammonium proton goes to the carboxylate in vacuum.
    pytest.importorskip("openff.toolkit")
    with pytest.raises(StudyError, match="a proton moved to another atom"):
        Study.parse(study("[NH3+]CCC(=O)[O-]"))


def test_second_study_does_not_calculate_again(monkeypatch: pytest.MonkeyPatch) -> None:
    pytest.importorskip("openff.toolkit")
    Study.parse(study("CC"))
    monkeypatch.setattr("kidepolku._charges.subprocess.run", None)
    assert Study.parse(study("CC").replace("300 K", "310 K")).setup().atoms == 8
