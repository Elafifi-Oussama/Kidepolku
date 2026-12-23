"""Compare compatible engines, then explicitly choose PySCF for gas-phase water."""

from kidepolku import PySCF, Substance

study = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
for choice in study.engines_for("infrared"):
    print(choice.engine, choice.workload, choice.reason or "detected")

spectrum = study.optimize(backend=PySCF()).infrared_spectrum()
for position, intensity in zip(spectrum.wavenumbers, spectrum.intensities, strict=True):
    print(position, intensity)
print("Spectrum saved to", spectrum.plot())
