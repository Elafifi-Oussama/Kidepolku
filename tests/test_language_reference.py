"""The guides of the study language stay complete and their examples work."""

import importlib.util
import re
import runpy
from pathlib import Path

import pytest

from kidepolku import Study

ROOT = Path(__file__).parents[1]
GUIDES = ("KIDEPOLKU_LANGUAGE.md", "KIDEPOLKU_LANGUAGE_AR.md")


@pytest.mark.parametrize("name, language", [(GUIDES[0], "en"), (GUIDES[1], "ar")])
def test_word_tables_are_current(name: str, language: str) -> None:
    path = ROOT / "developer" / "language_reference.py"
    spec = importlib.util.spec_from_file_location("language_reference", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    text = (ROOT / "docs" / name).read_text(encoding="utf-8")
    assert module.table(language) in text, "Run python developer/language_reference.py"


@pytest.mark.parametrize("name", GUIDES)
def test_examples_in_the_guides(
    name: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("rdkit")
    pytest.importorskip("openff.toolkit")
    text = (ROOT / "docs" / name).read_text(encoding="utf-8")
    study, protein = re.findall(r"^```text\n(.*?)^```$", text, re.S | re.M)
    # The same study without the slow charge method.
    assert Study.parse(study.replace("AM1-BCC", "Gasteiger")).setup().atoms == 1380
    # The number of salt pairs follows from the rule in the text.
    setup = Study.parse(protein, ROOT / "tests" / "fixtures" / "language").setup()
    assert setup.contents[1][1] == round(0.602 * 0.15 * setup.box[0] ** 3)
    (code,) = re.findall(r"^```python\n(.*?)^```$", text, re.S | re.M)
    script = tmp_path / "guide.py"
    script.write_text(code, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    found = runpy.run_path(str(script))
    assert "xc pbe0" in found["native"].files["input.nw"]


def test_both_guides_have_the_same_parts() -> None:
    counts = []
    for name in GUIDES:
        text = (ROOT / "docs" / name).read_text(encoding="utf-8")
        counts.append([text.count(x) for x in ("\n## ", "\n### ", "\n| ", "```")])
    assert counts[0] == counts[1]
