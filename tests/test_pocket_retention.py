from kidepolku._pocket import Frame, Window
from kidepolku._pocket.retention import measure


def _frame(first: float, second: float) -> Frame:
    return tuple((x, 0.0, 0.0) for x in (0.0, 0.7, 3.0, first, second))


def _window() -> Window:
    return Window(
        residues={"A:TRP40": {"CA": 2}, "A:ASN99": {"CA": 0, "CB": 1}},
        ligand=(3, 4),
        serials=(12, 19, 62, 115, 121),
        reference=_frame(0.40, 2.0),
        frames=(_frame(0.401, 2.8), _frame(2.0, 0.40), _frame(0.40, 2.0)),
        times_ps=(10.0, 20.0, 30.0),
    )


def test_inclusive_cutoff_loss_ligand_atom_swap_and_recovery() -> None:
    row, _ = measure(_window())
    assert row.sites == ("A:ASN99",)
    assert row.details["reference_pairs"] == [
        {"residue_serial": 12, "ligand_serial": 115},
        {"residue_serial": 19, "ligand_serial": 115},
    ]
    assert row.series == (0.5, 0.0, 1.0)
    assert row.value == 0.5


def test_new_contact_cannot_define_retention_without_reference_pairs() -> None:
    _, row = measure(_window())
    assert row.sites == ("A:TRP40",)
    assert row.details["reference_pairs"] == []
    assert row.value is None
    assert row.series == ()
    assert "step zero" in row.note
