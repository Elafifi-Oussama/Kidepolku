"""Collect the options, changes and problems of one protein preparation."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from ._prepare import PreparationError

SETTINGS = (
    "model", "chains", "altloc", "ph", "rebuild_missing", "replace_modified", "disulfides",
)  # fmt: skip


class Notes:
    """Collect the options, changes and problems of one preparation."""

    def __init__(self, asked: Mapping[str, Any]) -> None:
        unknown = [k for k in asked if k not in SETTINGS]
        if unknown:
            raise PreparationError(
                f"{unknown[0]}: a protein has no such setting. Use {', '.join(SETTINGS)}."
            )
        self.asked = {k: v for k, v in asked.items() if v is not None}
        self.options: list[dict[str, Any]] = []
        self.choices: dict[str, Any] = {}
        self.changes: list[dict[str, Any]] = []
        self.problems: list[dict[str, str]] = []

    def option(
        self,
        setting: str,
        kind: str,
        label: str,
        help: str,
        values: list[Any],
        default: Any,
    ) -> Any:
        """Offer a setting and return its value after checking what was asked for."""
        value = default
        if setting in self.asked:
            value = _checked(setting, kind, values, self.asked[setting])
        self.choices[setting] = value
        self.options.append(
            dict(
                setting=setting,
                type=kind,
                label=label,
                help=help,
                values=values,
                value=value,
            )
        )
        return value

    def change(
        self, what: str, subject: str, reason: str, setting: str | None = None, by: str = ""
    ) -> None:
        by = by or ("researcher" if setting in self.asked else "program")
        self.changes.append(
            dict(what=what, subject=subject, reason=reason, by=by, setting=setting)
        )

    def error(self, message: str, fix: str) -> None:
        self.problems.append(dict(severity="error", message=message, fix=fix))

    def warn(self, message: str, fix: str) -> None:
        self.problems.append(dict(severity="warning", message=message, fix=fix))

    @property
    def failed(self) -> bool:
        return any(p["severity"] == "error" for p in self.problems)


def _checked(setting: str, kind: str, values: list[Any], asked: Any) -> Any:
    if kind == "yes":
        if type(asked) is not bool:
            raise PreparationError(f"{setting}: write true or false.")
        return asked
    if kind == "number":
        low, high = values[:2]
        if (
            isinstance(asked, bool)
            or not isinstance(asked, (int, float))
            or not low <= asked <= high
        ):
            raise PreparationError(f"{setting}: give a number from {low} to {high}.")
        return asked
    known = [v[0] for v in values]
    listed = ", ".join(map(str, known[:20]))
    if kind == "one":
        for value in known:
            if str(value) == str(asked):
                return value
        raise PreparationError(f"{setting}: choose one of {listed}.")
    if not isinstance(asked, (list, tuple)) or any(a not in known for a in asked):
        raise PreparationError(f"{setting}: give a list from {listed or 'nothing'}.")
    return [v for v in known if v in asked]
