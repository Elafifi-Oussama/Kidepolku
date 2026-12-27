"""Reading a PDB file needs no optional package."""

import gzip
from pathlib import Path

import pytest

from kidepolku._prepare import PreparationError
from kidepolku._structure_file import read

PROTEINS = Path(__file__).parent / "fixtures" / "proteins"


def deposited(name: str) -> bytes:
    return gzip.decompress((PROTEINS / f"{name}.pdb.gz").read_bytes())


def test_header_of_a_complex() -> None:
    found = read(deposited("3SGB"))
    header = found.header
    assert header.title.startswith("STRUCTURE OF THE COMPLEX OF STREPTOMYCES")
    assert header.molecules["I"] == "TURKEY OVOMUCOID INHIBITOR (OMTKY3)"
    assert [m.name for m in header.missing["I"]] == [
        "LEU",
        "ALA",
        "ALA",
        "VAL",
        "SER",
        "VAL",
    ]
    assert (len(header.sequences["E"]), len(header.sequences["I"])) == (185, 56)
    assert header.unit is not None and header.unit.chains == ("E", "I")
    assert header.unit.copies == {}
    assert ("E:42", "E:58") in header.bridges and len(header.bridges) == 5
    # Four inserted residues follow number 48.
    tags = [r.tag for r in found.residues if r.chain == "E" and r.number == 48]
    assert tags == ["E:48", "E:48A", "E:48B", "E:48C", "E:48D"]


def test_header_names_symmetric_copies_and_modified_residues() -> None:
    header = read(deposited("1A8O")).header
    assert header.unit is not None and header.unit.copies == {"A": 2}
    assert header.modified["A:151"] == "MET"
    assert not header.predicted


def test_models_are_read_one_at_a_time() -> None:
    atom = "ATOM      1  CA  ALA A   1    {:8.3f}   0.000   0.000  1.00  0.00           C\n"
    text = "".join(f"MODEL     {n:4}\n{atom.format(n)}ENDMDL\n" for n in (1, 2, 5))
    assert read(text.encode()).models == (1, 2, 5)
    assert read(text.encode(), 5).residues[0].atoms[0].xyz == (5.0, 0.0, 0.0)


def test_parts_without_a_letter_get_one() -> None:
    row = "ATOM  {0:5}  CA  ALA  {0:4}      0.000   0.000   0.000  1.00  0.00           C\n"
    found = read((row.format(1) + "TER\n" + row.format(2)).encode())
    assert [r.tag for r in found.residues] == ["A:1", "B:2"]
    assert found.lettered == ("A", "B")


@pytest.mark.parametrize(
    ("text", "said"),
    [
        (b"", "no atoms"),
        (b"data_1UBQ\n_entry.id 1UBQ\n", "mmCIF"),
        (b"ATOM      1  CA  ALA A   1       x.000   0.000   0.000\n", "Line 1"),
        (b"ATOM      1  CA  ALA A   1         nan   0.000   0.000\n", "Line 1"),
        (b"ATOM      1  CA  ALA AA0Z0       1.000   0.000   0.000\n", "Line 1"),
    ],
)
def test_unreadable_files_are_named(text: bytes, said: str) -> None:
    with pytest.raises(PreparationError, match=said):
        read(text)
