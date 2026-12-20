"""LAMMPS boundary for the external, hash-pinned Ne3 plugin."""

import hashlib
from pathlib import Path

from .. import neon
from ..units import Quantity, angstrom


def verified_root(directory: str | Path | None) -> Path:
    """Check both external files before LAMMPS receives their location."""
    if directory is None:
        raise FileNotFoundError(
            "M3 needs LAMMPS(neon_plugin=...) pointing at the plugin directory."
        )
    root = Path(directory).resolve()
    if any(c.isspace() or c in """#$"'&""" for c in str(root)):
        raise ValueError(
            "Use a simple plugin path without spaces or LAMMPS metacharacters."
        )
    for name, digest in (
        (neon.PLUGIN, neon.PLUGIN_SHA256),
        (neon.PARAMS, neon.PARAMS_SHA256),
    ):
        path = root / name
        if not path.is_file():
            raise FileNotFoundError(f"M3 requires {name} under neon_plugin.")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(
                    f"M3 SHA-256 mismatch for {name}. Use the original reviewer package."
                )
    return root


def commands() -> list[str]:
    """Require both plugin styles and account separately for each energy."""

    def window(bounds: tuple[Quantity, Quantity]) -> str:
        return " ".join(f"{r.to(angstrom).value:g}" for r in bounds)

    atm, short = neon.ATM_STYLE, neon.SHORT_STYLE
    return [
        f"plugin load ${{ne3_root}}/{neon.PLUGIN}",
        f'if "$(is_available(pair,{atm})) == 0" then "quit 1"',
        f'if "$(is_available(pair,{short})) == 0" then "quit 1"',
        f"pair_style hybrid/overlay table linear {neon.POINTS} "
        f"{atm} {window(neon.EDGE)} {window(neon.GEOMETRIC)} "
        f"{short} {window(neon.PERIMETER)}",
        f"pair_coeff 1 1 table {neon.FILENAME} {neon.SECTION}",
        f"pair_coeff 1 1 {atm} ${{ne3_root}}/{neon.PARAMS}",
        f"pair_coeff 1 1 {short}",
        "compute m1 all pair table",
        f"compute atm all pair {atm}",
        f"compute short all pair {short}",
        "neighbor 2.0 bin",
    ]
