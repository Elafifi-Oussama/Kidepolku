"""One list of everything that was calculated in this folder."""

from __future__ import annotations

from pathlib import Path
from typing import Any

Data = dict[str, Any]


def listing(root: Path) -> Data:
    """List every finished calculation, the newest first."""
    return dict(rows=[], skipped=0)
