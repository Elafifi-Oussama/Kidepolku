"""Take one database record from its identifier to a study that is ready to run."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ._language import LanguageStudies

Data = dict[str, Any]


class Simulate:
    """Hold the open preparations of one Studio session."""

    def __init__(
        self, language: LanguageStudies, cache: Path | None, offline: bool
    ) -> None:
        self.language = language
        self.cache = cache
        self.offline = offline

    def dispatch(self, action: str, data: Data, records: Data) -> Data:
        """Route the requests of the simulate dialog. None of them starts an engine."""
        raise ValueError("Unknown simulate request.")
