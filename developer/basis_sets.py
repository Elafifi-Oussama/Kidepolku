"""Write the shipped basis sets from the Basis Set Exchange, elements H to Kr."""

import re
import sys
from pathlib import Path

import basis_set_exchange as bse

NAMES = (
    "STO-3G",
    "3-21G",
    "6-31G",
    "6-31G*",
    "6-31G**",
    "6-31+G*",
    "6-311G**",
    "6-311+G**",
    "6-311++G**",
    "cc-pVDZ",
    "cc-pVTZ",
    "aug-cc-pVDZ",
    "def2-SVP",
    "def2-TZVP",
)


# These sets were published and are used with six d functions. The others use five.
CARTESIAN = ("3-21G", "6-31G", "6-31G*", "6-31G**", "6-31+G*")


def mixed(element: dict[str, list[dict[str, str]]]) -> bool:
    """Tell whether an element needs Cartesian d and spherical f functions together."""
    return len({s["function_type"] for s in element["electron_shells"]} - {"gto"}) > 1


def slug(name: str) -> str:
    """Return a file name without characters that Windows refuses."""
    return name.lower().replace("*", "s").replace("+", "p")


def main(folder: Path) -> None:
    """Keep every published number. Only the spacing changes."""
    for name in NAMES:
        full = bse.get_basis(name)
        # The engines take one kind of function for the whole molecule.
        light = [z for z, e in full["elements"].items() if int(z) <= 36 and not mixed(e)]
        data = bse.get_basis(name, elements=light)
        if any("ecp_potentials" in e for e in data["elements"].values()):
            raise SystemExit(f"{name}: a core potential needs its own reader.")
        kind = "cartesian" if name in CARTESIAN else "spherical"
        keys = sorted(
            {k for e in data["elements"].values() for r in e["references"]
             for k in r["reference_keys"]}
        )  # fmt: skip
        body = bse.get_basis(name, elements=light, fmt="nwchem", header=False)
        rows = [
            f"# {name}, version {data['version']} of the Basis Set Exchange",
            f"# Data references: {', '.join(keys)}",
            f'basis "ao basis" {kind}',
        ]
        for line in body.splitlines():
            words = line.split()
            if not words or line.startswith("#") or words[0].upper() == "BASIS":
                continue
            rows.append(" ".join(re.sub(r"[dD]([+-])", r"E\1", w) if len(w) > 6 else w
                                 for w in words))  # fmt: skip
        (folder / f"{slug(name)}.nw").write_text("\n".join(rows) + "\n", encoding="ascii")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
