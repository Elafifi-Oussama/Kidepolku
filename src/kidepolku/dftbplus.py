"""Non-periodic SCC-DFTB using the external mio-1-1 two-center files."""

from __future__ import annotations

import re
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from typing import ClassVar

from ._electronic_io import executable, invoke, library, number, parameters, vectors
from .quantum import ElectronicOutput, QuantumStudy

# dftbparams/mio 263e52419ce15222c864df9b3f6fbf58bfbdfa0f. No SKF data bundled.
_HASHES: dict[str, str] = {
    "C-C.skf": "a0e2fa003c192f7ff3f518045bd6fca9f146eecb79d44c90fe2ed27a361c8996",
    "C-H.skf": "042957334558349525498a05aaf06933f805680d2d3ee5757800ec849df3351c",
    "C-N.skf": "40b225e63c01a91aa546089fd0e97fe7ee4d0bd1e0fc9eaa837219a12c9de641",
    "C-O.skf": "77bc2c6d41bab506941921e57bbd644c619a8979130788d377f2146767952829",
    "H-C.skf": "439495f6eab744f4f0644f5c0df08e112f6636fd5b08be106a4ea43e9c1b7e2c",
    "H-H.skf": "d43946902e4d120105025683b54c8696856cbd2b459cfd16df166164774359c8",
    "H-N.skf": "3f0d40a747d48b1d904e6062c9dc36d98a0e3f4270bc9937fe482359608433c1",
    "H-O.skf": "e357795fc4da4e6317fa29a1ffe57c13d17b96d8929fc840648cb2430acd1a6d",
    "N-C.skf": "ef2c497b0aa1bf4400750587111320313ed559f9468c9ab6c09d54f666c38b3f",
    "N-H.skf": "9329d21508ef90e20df9baed359dfaf1e36c96a6b7efee05d79af95480d37efd",
    "N-N.skf": "7b22f6cc90b14b579e9c1f4aedf212075e1f2f663796c1441ecf3b41cef9bdb9",
    "N-O.skf": "9d9f0b2c549f76a80c033a28686c3cc03017b941212b9e6507e7a4aa618f98d8",
    "O-C.skf": "7d34e71a15951a1c908dac0a620d5a9111749140a5763bfc0e39365ef4abe0fa",
    "O-H.skf": "0bc4d6d3c013069ac5964cb58d52e50ea05eb7c5e2097fa76dd8255b535727bd",
    "O-N.skf": "236b3906d320fef3b201ed5568a4e82d99cdf3c467f770a2ad0acae97c5cdcb4",
    "O-O.skf": "423de839173a667cc1fd75bd111e6dfa46435b874544a5ce4441b84a31b80b43",
}


def assets(study: QuantumStudy) -> dict[str, str]:
    """Map each required external filename to its verified digest."""
    kinds = sorted({s for s, _ in study.centers})
    return {f"{a}-{b}.skf": _HASHES[f"{a}-{b}.skf"] for a, b in product(kinds, repeat=2)}


@dataclass(frozen=True)
class DFTBPlus:
    """Local DFTB+ using non-spin-polarised SCC, no dispersion and zero K filling."""

    executable: str = "dftb+"
    directory: Path | str | None = None
    data_dir: Path | str | None = None
    input_name: ClassVar[str] = "dftb_in.hsd"

    def require(self) -> str:
        """Resolve the local installation without starting a calculation."""
        path = executable(self.executable)
        library(self.data_dir, "KIDEPOLKU_DFTB_SK")
        return path

    def check_data(self, study: QuantumStudy, out: Path | None = None) -> None:
        """Check the required hashes before running and again when staging."""
        parameters(library(self.data_dir, "KIDEPOLKU_DFTB_SK"), assets(study), out)

    def translate(self, study: QuantumStudy) -> str:
        """Write the reviewed single-point input in the native coordinate unit."""
        if study.method != "SCC-DFTB":
            raise ValueError("DFTBPlus requires SCC-DFTB with mio-1-1.")
        kinds = list(dict.fromkeys(a.symbol for a in study.molecule.atoms))
        rows = [f"{len(study.centers)} C", " ".join(kinds)]
        for index, a in enumerate(study.molecule.atoms, 1):
            xyz = " ".join(f"{10 * x:.15f}" for x in a.coordinates_nm())
            rows.append(f"{index} {kinds.index(a.symbol) + 1} {xyz}")
        coords = "\n".join(rows)
        angular = "\n".join(f'  {s} = "{"s" if s == "H" else "p"}"' for s in kinds)
        return f"""Geometry = GenFormat {{
{coords}
}}
Hamiltonian = DFTB {{
 SCC = Yes
 SCCTolerance = 1e-10
 MaxSCCIterations = 200
 Charge = 0.0
 MaxAngularMomentum {{
{angular}
 }}
 SlaterKosterFiles = Type2FileNames {{
  Prefix = "./"
  Separator = "-"
  Suffix = ".skf"
 }}
 Filling = Fermi {{
  Temperature [Kelvin] = 0.0
 }}
}}
Options {{
 WriteResultsTag = Yes
}}
Analysis {{
 CalculateForces = Yes
}}
ParserOptions {{
 ParserVersion = 9
}}
"""

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Run once and validate the native result before returning forces."""
        self.check_data(study, out)
        text = invoke(self.require(), (), out)
        return parse(
            study,
            text,
            (out / "results.tag").read_text(),
            (out / "detailed.out").read_text(),
            (out / "dftb_pin.hsd").read_text(),
        )


def parse(
    study: QuantumStudy, log: str, tag: str, detail: str, echo: str
) -> ElectronicOutput:
    """Check the parsed geometry, convergence, electron count and ordered forces."""
    version = re.search(r"(?m)^\|\s*DFTB\+ (.+)$", log)
    if (
        not version
        or detail.count("SCC converged") != 1
        or "DFTB+ running times" not in log
        or "SCC is NOT converged" in log
    ):
        raise ValueError("DFTB+ did not finish one converged SCC calculation.")
    geometry = echo.partition("GenFormat {")[2].partition("}")[0]
    expected = DFTBPlus().translate(study).partition("GenFormat {")[2].partition("}")[0]
    if geometry.split() != expected.split():
        raise ValueError("Changed DFTB+ GenFormat atom order or coordinates.")

    def field(name: str, shape: str) -> list[float]:
        matches = re.findall(
            r"(?m)^"
            + name
            + r"[ \t]*:real:"
            + shape
            + r"[ \t]*\n((?:[ \t]*[-+0-9.][^\n]*\n?)+)",
            tag,
        )
        if len(matches) != 1:
            raise ValueError(f"Missing or duplicate DFTB+ field {name}.")
        return [number(x) for x in str(matches[0]).split()]

    # Release 26 drops total_energy. At 0 K the Mermin energy is the same quantity,
    # and the comparison with the detailed total below still has to pass.
    renamed = "total_energy" not in tag and "mermin_energy" in tag
    energies = field("mermin_energy" if renamed else "total_energy", "0:")
    check = re.findall(r"Total energy:\s+(\S+) H", detail)
    if (
        len(energies) != 1
        or len(check) != 1
        or abs(energies[0] - number(check[0])) > 1e-8
        or field("number_of_electrons", "1:1") != [study.active_electrons]
    ):
        raise ValueError("DFTB+ energy or electron count mismatch.")
    n = len(study.centers)
    forces = field("forces", f"2:3,{n}")
    gradient = vectors([-f for f in forces], n)
    block = detail.partition("Total Forces")[2].strip().splitlines()[:n]
    if len(block) != n:
        raise ValueError("Missing DFTB+ force rows.")
    for i, (line, row) in enumerate(zip(block, gradient, strict=True), 1):
        values = line.split()
        if (
            len(values) != 4
            or int(values[0]) != i
            or any(abs(number(v) + g) > 1e-9 for v, g in zip(values[1:], row, strict=True))
        ):
            raise ValueError("DFTB+ forces disagree with detailed output.")
    moments = re.findall(r"(?m)^[ \t]*Dipole moment:[ \t]+(.+?)[ \t]+au[ \t]*$", detail)
    if len(moments) > 1:
        raise ValueError("Duplicate DFTB+ dipole.")
    return ElectronicOutput(
        version[1].strip(),
        energies[0],
        gradient,
        vectors([number(x) for x in moments[0].split()], 1)[0] if moments else None,
    )
