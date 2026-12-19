"""Review an evidence link between two separate setup records."""

from dataclasses import replace

from kidepolku import NVT, Atom, Box, Experiment, K, Result, Simulation, System, e, fs, nm

atom = Atom("Ar", charge=0 * e)
system = System.from_atoms([atom] * 8, box=Box.cubic(2 * nm)).on_grid((2, 2, 2))
simulation = Simulation(system, NVT(85 * K), 2 * fs, seed=42)
study = Experiment("What density is specified?", "The box sets N/V.", simulation)
other = Experiment(
    "What density is specified?", "The box sets N/V.", replace(simulation, seed=43)
)
density = system.inspect().density
study.add_result(Result("N/V", density, 0 * density.unit, "Fixed inputs."))
other.add_result(Result("N/V", density, 0 * density.unit, "Fixed inputs."))
study.add_claim(f"The specified density is {density}.", evidence=[other.results[0]])
report = study.check()
print(report)
raise SystemExit(0 if report.status == "ok" else 1)
