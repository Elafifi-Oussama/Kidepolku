"""Conversions at the LAMMPS 'units real' boundary. No reduced LJ units."""

from ..units import KJ_PER_KCAL as KJ_PER_KCAL
from ..units import J, Pa, Quantity, angstrom, fs, kJ_per_mol, m, mol, nm, ps

PA_PER_ATM = 101325
AVOGADRO = 6.02214076e23


def to_kcal_per_mol(value: Quantity) -> float:
    """Convert molar energy to LAMMPS real energy."""
    return value.to(kJ_per_mol).value / KJ_PER_KCAL


def energy(value: float) -> Quantity:
    """Convert a kcal/mol thermo entry to kJ/mol of simulation cells."""
    return (value * KJ_PER_KCAL) * kJ_per_mol


def pressure(value: float) -> Quantity:
    """Convert standard atmospheres to pascals."""
    return (value * PA_PER_ATM) * Pa


def position(value: float) -> Quantity:
    """Convert angstroms to nm."""
    return (value * angstrom).to(nm)


def velocity(value: float) -> Quantity:
    """Convert angstrom/fs to nm/ps."""
    return (value * angstrom / fs).to(nm / ps)


def force(value: float) -> Quantity:
    """Convert kcal/(mol angstrom) to kJ/(mol nm)."""
    return (energy(value) / angstrom).to(kJ_per_mol / nm)


def per_cell(value: Quantity) -> Quantity:
    """Convert molar energy or force to J or J/m for one realization of the cell."""
    if value.unit.dimensions == kJ_per_mol.dimensions:
        return (value * mol / AVOGADRO).to(J)
    return (value.to(kJ_per_mol / nm) * mol / AVOGADRO).to(J / m)
