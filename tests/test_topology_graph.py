"""One independently authored PSF. No parameters are inferred from it."""

import json
from hashlib import sha256
from pathlib import Path

import pytest

from kidepolku import Topology

source = Path(__file__).parent / "fixtures/topology/linear4.json"
ref = source.with_suffix(".psf")


def test_cross_read() -> None:
    pytest.importorskip("MDAnalysis")
    report = Topology.read(source).check_graph(ref)
    assert report["ids"] == (31, 7, 92, 14)
    assert report["counts"] == dict(atoms=4, bonds=3, angles=2, torsions=1)
    assert report["psf_sha256"] == sha256(ref.read_bytes()).hexdigest()
    assert report["provider"] == "MDAnalysis 2.11.0"


@pytest.mark.parametrize("error", ["order", "label", "mass", "charge", "edges"])
def test_changed_graph(error: str, tmp_path: Path) -> None:
    pytest.importorskip("MDAnalysis")
    data = json.loads(source.read_text())
    row = data["atoms"][0]
    if error == "order":
        data["atoms"].reverse()
    elif error == "label":
        row["name"] = "new"
    elif error == "edges":
        for path in [data["chain"]] + [
            r["atoms"] for section in ("bonds", "angles", "torsions") for r in data[section]
        ]:
            path[:] = [{7: 92, 92: 7}.get(v, v) for v in path]
    else:
        row[error][0] += 0.125
    altered = tmp_path / "test.json"
    altered.write_text(json.dumps(data))
    with pytest.raises(
        ValueError, match={"order": "order", "edges": "Connectivity"}.get(error, "mismatch")
    ):
        Topology.read(altered).check_graph(ref)


def test_corrupt_psf(tmp_path: Path) -> None:
    bad = tmp_path / "bad.psf"
    bad.write_bytes(ref.read_bytes() + b" ")
    with pytest.raises(ValueError, match="SHA-256"):
        Topology.read(source).check_graph(bad)
