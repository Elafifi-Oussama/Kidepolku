"""Small original teaching geometries in angstrom, without force-field sites."""

from .molecule import Atom, Molecule
from .units import angstrom

# Idealised Cartesian examples for testing translations. No equilibrium claims.
TEMPLATES = {
    "hydrogen": (("H", 0, 0, 0), ("H", 0, 0, 0.74)),
    "water": (("O", 0, 0, 0), ("H", 0, -0.757, 0.587), ("H", 0, 0.757, 0.587)),
    "ammonia": (
        ("N", 0, 0, 0),
        ("H", 0.94, 0, -0.38),
        ("H", -0.47, 0.814, -0.38),
        ("H", -0.47, -0.814, -0.38),
    ),
    "methane": (
        ("C", 0, 0, 0),
        ("H", 0.63, 0.63, 0.63),
        ("H", 0.63, -0.63, -0.63),
        ("H", -0.63, 0.63, -0.63),
        ("H", -0.63, -0.63, 0.63),
    ),
    "carbon dioxide": (("C", 0, 0, 0), ("O", 0, 0, -1.16), ("O", 0, 0, 1.16)),
}


def template(name: str) -> Molecule:
    """Return a fixed geometry in the listed order."""
    return Molecule(
        [
            Atom(element, (x * angstrom, y * angstrom, z * angstrom))
            for element, x, y, z in TEMPLATES[name]
        ]
    )
