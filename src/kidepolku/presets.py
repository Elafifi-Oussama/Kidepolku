"""Versioned references for built-in models with family-specific defaults."""

from dataclasses import dataclass
from typing import Generic, TypeVar

_Model = TypeVar("_Model")


@dataclass(frozen=True)
class Preset(Generic[_Model]):
    """Scientific attribution for an immutable reference model, before overrides."""

    name: str
    substance: str
    database_version: str
    form: str
    source: str
    notes: str
    defaults: _Model
