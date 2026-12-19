"""Review integration settings for the small argon model."""

from kidepolku import NVT, Atom, Box, K, Simulation, System, e, fs, nm

atom = Atom("Ar", charge=0 * e)
system = System.from_atoms([atom] * 8, box=Box.cubic(2 * nm)).on_grid((2, 2, 2))
report = Simulation(system, NVT(85 * K), 100 * fs, seed=42).check()
print(report)
raise SystemExit(0 if report.status == "ok" else 1)
