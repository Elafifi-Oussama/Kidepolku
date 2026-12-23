"""Restrict a PubChem formula request to explicit elemental composition."""

import re

from ._common import BioError

_ELEMENTS = frozenset(
    """
    H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu
    Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe
    Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au
    Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf
    Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og
    """.split()
)
_TERM = re.compile(r"([A-Z][a-z]?)([1-9][0-9]{0,4})?")
_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def molecular_formula(text: str) -> str:
    """Normalize simple molecular formulas to Hill order without changing case."""
    if not isinstance(text, str) or not 1 <= len(text) <= 100:
        raise BioError("Enter a molecular formula such as C8H10.")
    text = text.translate(_SUBSCRIPTS)
    counts = {}
    pos = 0
    while pos < len(text):
        term = _TERM.match(text, pos)
        if term is None or term[1] not in _ELEMENTS or term[1] in counts:
            raise BioError(
                "Use a simple molecular formula such as C2H6O, with each element once, "
                "correct capitalization and positive counts. Omit charge and isotope labels."
            )
        counts[term[1]] = int(term[2] or 1)
        pos = term.end()
    order = sorted(counts)
    if "C" in counts:
        order = [x for x in ("C", "H") if x in counts] + [
            x for x in order if x not in ("C", "H")
        ]
    return "".join(x + (str(counts[x]) if counts[x] != 1 else "") for x in order)
