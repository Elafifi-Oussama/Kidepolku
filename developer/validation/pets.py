"""Compare the reference values with the PeTS equation of state. Needs: pip install feos si-units

    python developer/validation/pets.py CAMPAIGN

PeTS (Heier et al. 2018, https://doi.org/10.1080/00268976.2018.1447153) describes the same
truncated and shifted fluid for an infinite system. It was fitted by another group, so it
checks the Monte Carlo code. Its own error is about one percent, so it is only reported.
"""

import json
import statistics as st
import sys
from pathlib import Path

import feos
import si_units as si

NA = 6.02214076e23
# State: sigma in angstrom, epsilon/k in K, molar mass, T in K, density in g/cm3 or P in MPa.
STATES = {
    "argon-liquid-NVT": (3.405, 119.8, 39.948, 85.0, 1.35, None),
    "krypton-supercritical-NVT": (3.6233, 191.52, 83.798, 287.28, 1.4625, None),
    "xenon-dilute-gas-NVT": (3.9450, 265.78, 131.293, 398.67, 0.071, None),
    "methane-liquid-NPT": (3.7241, 175.06, 16.043, 140.0, 0.38, 10.0),
}


def main() -> None:
    """Print Monte Carlo beside the equation of state."""
    print("| State | Quantity | Monte Carlo, 216 atoms | PeTS | Difference |")
    print("| --- | --- | --- | --- | --- |")
    for state, (sigma, eps, mass, t, density, pressure) in STATES.items():
        record = feos.PureRecord(feos.Identifier(), mass, sigma=sigma, epsilon_k=eps)
        eos = feos.EquationOfState.pets(feos.Parameters.new_pure(record))
        rho = density / mass * 1e6 * si.MOL / si.METER**3
        if pressure:
            s = feos.State(
                eos,
                t * si.KELVIN,
                pressure=pressure * 1e6 * si.PASCAL,
                density_initialization=rho,
            )
        else:
            s = feos.State(eos, t * si.KELVIN, density=rho)
        ours = [json.loads(p.read_text()) for p in Path(sys.argv[1]).glob(f"mc/{state}-*")]
        energy = s.molar_internal_energy(feos.Contributions.Residual) / (
            1000 * si.JOULE / si.MOL
        )
        rows = {"potential energy per mole": energy}
        if pressure:
            rows["density"] = s.density / (si.MOL / si.METER**3) * mass / 1e6
        else:
            rows["pressure"] = s.pressure() / (1e6 * si.PASCAL)
        for name, value in rows.items():
            mc = st.fmean(x[name] for x in ours)
            gap = 100 * (mc - value) / abs(value)
            print(f"| {state} | {name} | {mc:.5g} | {value:.5g} | {gap:+.2f}% |")


if __name__ == "__main__":
    main()
