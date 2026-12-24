"""Spelling hints never select a compound or replace PubChem evidence."""

import json
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku.bio import BioError
from kidepolku.bio._cache import _host
from kidepolku.studio._server import Session

pytest.importorskip("rdkit")
_DOWNLOAD = "kidepolku.bio._cache._download"
_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/caf/json?limit=10"


def test_first_letter_hints_never_require_network(tmp_path: Path) -> None:
    with patch(_DOWNLOAD) as network:
        session = Session(tmp_path / "runs", tmp_path / "cache", True)
        hints = session.dispatch("init", {})["hints"]
        assert {k for k in hints} == {"name", "formula", "smiles"}
        for mode, prefix, first in [
            ("name", "m", "methane"),
            ("name", "me", "methane"),
            ("name", "ca", "caffeine"),
            ("formula", "CH", "CH4"),
            ("formula", "C2H6", "C2H6O"),
            ("smiles", "CC", "CCO"),
        ]:
            assert next(word for word in hints[mode] if word.startswith(prefix)) == first
        with pytest.raises(ValueError, match="Offline"):
            session.dispatch("suggest", dict(prefix="caf"))
        assert not session.records
        network.assert_not_called()
        session.pool.shutdown()


def test_live_names_are_query_strings_only(tmp_path: Path) -> None:
    session = Session(tmp_path / "runs", tmp_path / "cache", False)
    names = ["Caffeine", "caffeic acid", "ethyl caffeate", "caf<script>"]
    raw = json.dumps(
        dict(status=dict(code=0), total=len(names), dictionary_terms=dict(compound=names))
    )
    with patch(_DOWNLOAD, return_value=(raw.encode(), None)) as network:
        assert session.dispatch("suggest", dict(prefix="caf")) == {"names": names[:2]}
        network.assert_called_once_with(_URL)
        assert _host(_URL) == "pubchem.ncbi.nlm.nih.gov"
        assert not session.records and not (tmp_path / "cache").exists()
    with patch(_DOWNLOAD, return_value=(b'{"status":{"code":0},"total":0}', None)):
        assert session.dispatch("suggest", dict(prefix="abc")) == {"names": []}
    with patch(_DOWNLOAD, return_value=(b'{"status":{"code":0},"total":1}', None)):
        with pytest.raises(BioError, match="Invalid PubChem suggestions"):
            session.dispatch("suggest", dict(prefix="caf"))
    session.pool.shutdown()


@pytest.mark.parametrize(
    "prefix", ["", "c", "ca", "c" * 41, "caf/", "c%20", "caf?", "c#c", "../"]
)
def test_name_prefix_scope(tmp_path: Path, prefix: str) -> None:
    session = Session(tmp_path / "runs", tmp_path / "cache", False)
    with patch(_DOWNLOAD) as network, pytest.raises(BioError):
        session.dispatch("suggest", dict(prefix=prefix))
    network.assert_not_called()
    with pytest.raises(BioError):
        _host(_URL.replace("/caf/", f"/{prefix}/"))
    session.pool.shutdown()
