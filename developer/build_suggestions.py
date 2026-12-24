"""Refresh spelling hints only. These strings never identify a compound."""

import hashlib
import json
import re
import sys
from pathlib import Path
from zipfile import ZipFile

from kidepolku.bio._formula import molecular_formula

WHEEL_SHA256 = "f85ef7f36e77fee634686c26562929ee61026cd548d89cebd57b2251ca843d6e"

# Familiar teaching examples first, independent of identifier order or popularity.
NAMES = [
    word.replace("_", " ")
    for word in """
acetone aspirin acetaminophen alanine acetic_acid ammonia argon adenine
benzene butane benzoic_acid caffeine carbon_dioxide calcium calcium_chloride chloroform
dopamine dimethyl_ether diazepam ethanol ethane ethylene formaldehyde fructose
glucose glycine hydrogen helium ibuprofen iron iodine lactose lithium
methane methanol magnesium morphine methylamine nitrogen neon nicotine oxygen octane
paracetamol propane phenol potassium quinine ribose sodium sucrose sulfur
toluene thymine urea uracil vanillin water xylene xenon zinc
creatine creatinine cholesterol citric_acid cysteine calcium_carbonate sodium_chloride
benzaldehyde phenylalanine folic_acid hydrochloric_acid hydrogen_peroxide
methionine methyl_acetate methyl_chloride methylene_chloride methylbenzene
caffeic_acid camphor carbamazepine capsaicin carbon_monoxide chlorobenzene
ethyl_acetate ethylene_glycol ethylbenzene ethanethiol ethylamine ethyne
naproxen naphthalene acetic_anhydride acetaldehyde acetonitrile butanol pentane hexane
""".split()
]
FORMULAS = "CH4 H2O C2H6O CO2 C8H10N4O2 C6H6 C6H12O6 C8H10 NaCl NH3 H2 O2 N2".split()
SMILES = (
    "C CCO COC CC CCC CCCC O O=C=O CC(=O)O CC(C)=O c1ccccc1 C1=CC=CC=C1 N N#N O=O".split()
)


def build(path: Path) -> None:
    """Regenerate the small, non-identifying word lists from the pinned wheel."""
    if hashlib.sha256(path.read_bytes()).hexdigest() != WHEEL_SHA256:
        raise ValueError("Expected the chemicals 1.5.2 PyPI wheel.")
    names: set[str] = set()
    formulas: set[str] = set()
    with ZipFile(path) as wheel:
        for table in (
            "chemical identifiers pubchem small",
            "chemical identifiers pubchem large",
            "Inorganic db",
        ):
            text = wheel.read(f"chemicals/Identifiers/{table}.tsv").decode()
            for row in text.splitlines():
                fields = row.split("\t")
                if len(fields) < 9 or not fields[0].isdecimal():
                    continue
                name = fields[8].strip()
                if re.fullmatch("[a-z]{5,24}", name):
                    names.add(name)
                try:
                    formulas.add(molecular_formula(fields[2]))
                except ValueError:
                    continue

    def hints(first: list[str], terms: set[str], length: int) -> list[str]:
        counts: dict[str, int] = {}
        kept = list(first)
        for word in sorted(terms, key=lambda x: (len(x), x)):
            prefix = word[:length]
            if counts.get(prefix, 0) < 12 and word not in first:
                kept.append(word)
                counts[prefix] = counts.get(prefix, 0) + 1
        return kept

    output = dict(
        name=hints(NAMES, names, 3),
        formula=hints(FORMULAS, formulas, 4),
        smiles=SMILES,
    )
    target = Path("src/kidepolku/studio/suggestions.json")
    target.write_text(json.dumps(output) + "\n", encoding="utf-8")
    print({key: len(value) for key, value in output.items()})


if __name__ == "__main__":
    build(Path(sys.argv[1]))
