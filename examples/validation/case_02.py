"""Review placement of two sites in a periodic cell."""

from kidepolku import NVT, Atom, Box, K, Simulation, System, e, fs, nm

sites = [Atom("Ar", (x * nm, 1 * nm, 1 * nm), 0 * e) for x in (0.01, 2.19)]
system = System.from_atoms(sites, box=Box.cubic(2.2 * nm))
report = Simulation(system, NVT(85 * K), 2 * fs, seed=42).check()
print(report)
raise SystemExit(0 if report.status == "ok" else 1)
