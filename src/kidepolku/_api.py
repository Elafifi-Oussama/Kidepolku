"""One question in JSON, one answer in JSON, for programs that use Kidepolku from outside.

The caller starts ``kidepolku api``, writes one object to its standard input and reads one
object from its standard output. No port is opened, so it works the same on a laptop and
inside a batch job. Version 1 of the interface:

    {"api": 1, "do": "about"}
    {"api": 1, "do": "check",     "study": TEXT, "folder": PATH, "set": {WORD: VALUE}}
    {"api": 1, "do": "translate", "study": TEXT, ..., "engine": NAME}
    {"api": 1, "do": "run",       "study": TEXT, ..., "output": PATH}

``folder`` holds the files that the study names. ``set`` replaces words of the study.
A failure returns {"api": 1, "error": MESSAGE}.
"""

from __future__ import annotations

import hashlib
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .study import Study

API = 1


def _study(ask: dict[str, Any]) -> Study:
    from .study import Study, StudyError

    text, changes = ask.get("study"), ask.get("set") or {}
    if not isinstance(text, str) or not isinstance(changes, dict):
        raise StudyError("api: give the text of a study, and 'set' as an object.")
    folder = Path(ask["folder"]) if ask.get("folder") else None
    return Study.parse(text, folder, **{str(k): str(v) for k, v in changes.items()})


def _about(ask: dict[str, Any]) -> dict[str, Any]:
    from . import __version__
    from ._discovery import engines
    from .study import KINDS, words

    found = [dict(name=x.name, installed=bool(x.detected)) for x in engines()]
    return dict(
        program="Kidepolku",
        version=__version__,
        kinds=list(KINDS),
        engines=found,
        words={name: dict(en=w["en"], ar=w["ar"]) for name, w in words().items()},
    )


def _check(ask: dict[str, Any]) -> dict[str, Any]:
    study = _study(ask)
    report = study.check()
    issues = [
        dict(level=f.severity, rule=f.code, message=f.message, fix=f.fix)
        for f in report.findings
    ]
    return dict(ok=report.ok, issues=issues, words=dict(study.words), study=study.text())


def _translate(ask: dict[str, Any]) -> dict[str, Any]:
    study = _study(ask)
    made = study.translate(ask.get("engine"))
    return dict(
        engine=made.engine,
        commands=[list(c) for c in made.commands],
        files={
            name: dict(
                sha256=hashlib.sha256(text.encode()).hexdigest(),
                # Coordinates and tables are long. The digest identifies them.
                text=text if len(text) <= 20_000 else "",
            )
            for name, text in made.files.items()
        },
        ledger=[
            dict(word=e.word, value=e.value, file=e.file, line=e.native)
            for e in made.ledger
        ],
    )


def _run(ask: dict[str, Any]) -> dict[str, Any]:
    from . import __version__

    study = _study(ask)
    done = study.run(output=ask.get("output"))
    return dict(
        version=__version__,
        folder=str(done.directory.resolve()),
        study=study.text(),
        **done.record(),
    )


_DO: dict[str, Callable[[dict[str, Any]], dict[str, Any]]] = {
    "about": _about,
    "check": _check,
    "translate": _translate,
    "run": _run,
}


def answer(ask: object) -> dict[str, Any]:
    """Answer one request. Every failure becomes a message for the caller."""
    if not isinstance(ask, dict) or ask.get("api") != API or ask.get("do") not in _DO:
        known = ", ".join(_DO)
        return dict(api=API, error=f"Send {{'api': {API}, 'do': one of {known}}}.")
    try:
        return dict(api=API, **_DO[ask["do"]](ask))
    except (ValueError, RuntimeError, OSError, KeyError, TypeError) as exc:
        return dict(api=API, error=str(exc) or type(exc).__name__)
