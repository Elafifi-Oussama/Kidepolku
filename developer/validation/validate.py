"""Compare Kidepolku fluid studies with exact results and an independent Monte Carlo.

    python developer/validation/validate.py run OUT [--seeds 16] [--workers 2]
    python developer/validation/validate.py report OUT

Rules fixed before the first run
  1. Temperature is compared with its exact target. Potential energy, pressure and
     density are compared with Monte Carlo at the same N, cutoff and cell or pressure.
  2. Errors come from the scatter of independent seeds, never from one run.
  3. All p values from Student's t form one family with Holm correction at 0.01.
  4. The dilute gas is also compared with the exact second virial coefficient.
"""

import argparse
import json
import math
import shutil
import statistics as st
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from kidepolku import Study
from kidepolku._discovery import engines
from kidepolku._portable import R

HERE = Path(__file__).parent
_MPA = 1e27 * 1e3 / 6.02214076e23 / 1e6
ENGINES = ("LAMMPS", "OpenMM", "GROMACS")
STATES = {
    "argon liquid NVT": dict(
        substance="argon", temperature="85 K", density="1.35 g/cm3", time="100 ps"
    ),
    "krypton supercritical NVT": dict(
        substance="krypton", temperature="287.28 K", density="1.4625 g/cm3", time="100 ps"
    ),
    "xenon dilute gas NVT": dict(
        substance="xenon", temperature="398.67 K", density="0.071 g/cm3", time="400 ps"
    ),
    "methane liquid NPT": dict(
        substance="methane",
        temperature="140 K",
        density="0.38 g/cm3",
        ensemble="NPT",
        pressure="10 MPa",
        time="200 ps",
    ),
}


def study(state: str, engine: str, seed: int) -> Study:
    """Build the exact study a researcher would write."""
    return Study(study="fluid", engine=engine, seed=seed, atoms=216, **STATES[state])


def simulate(job: tuple[str, str, int, str]) -> None:
    """Run one seed once. Finished seeds are kept, so an interrupted campaign resumes."""
    state, engine, seed, out = job
    target = Path(out) / "md" / f"{state.replace(' ', '-')}-{engine}-{seed}.json"
    if target.exists():
        return
    scratch = Path(out) / "scratch" / target.stem
    if scratch.exists():
        shutil.rmtree(scratch)
    run = study(state, engine, seed).run(output=scratch)
    values = {n: [v.value, u.value if u is not None else None] for n, v, u in run[0].values}
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(dict(values=values, notes=run[0].notes)))
    shutil.rmtree(scratch)


def monte_carlo(job: tuple[str, int, int, str]) -> None:
    """Run the C reference in reduced units for the same request."""
    state, seed, sweeps, out = job
    target = Path(out) / "mc" / f"{state.replace(' ', '-')}-{seed}.json"
    if target.exists():
        return
    f = study(state, "LAMMPS", 1).request()
    t = R * f.temperature / f.epsilon
    args = [str(Path(out) / "ljts_mc"), "216", repr(216 / f.side**3 * f.sigma**3), repr(t)]
    args += [repr(f.cutoff / f.sigma), str(sweeps), str(seed)]
    if f.pressure is not None:
        args.append(repr(f.pressure / _MPA * f.sigma**3 / f.epsilon))
    text = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    rows = [[float(v) for v in line.split()] for line in text.splitlines()]
    u, w, d = (st.fmean(c) for c in zip(*rows, strict=True))
    volume = 216 * f.sigma**3 / d
    values = {
        "potential energy per mole": u * f.epsilon,
        # Dynamics conserves momentum, so its kinetic pressure carries N-1 atoms.
        "pressure": (w * f.epsilon / f.sigma**3 + 215 * R * f.temperature / volume) * _MPA,
        "density": f.density(volume),
    }
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(values))


def virial_pressure(state: str) -> float:
    """Return the exact pressure through second order in density, in MPa."""
    f = study(state, "LAMMPS", 1).request()
    q = (f.sigma / f.cutoff) ** 6
    shift = 4 * f.epsilon * q * (q - 1)
    beta = 1 / (R * f.temperature)
    n, h = 200_000, f.cutoff / 200_000
    total = 0.0
    for i in range(1, n + 1):  # Simpson's rule, exact to far below the statistics
        r = i * h
        q = (f.sigma / r) ** 6
        value = (math.exp(-beta * (4 * f.epsilon * q * (q - 1) - shift)) - 1) * r * r
        total += value * (1 if i == n else 4 if i % 2 else 2)
    b2 = -2 * math.pi * total * h / 3
    volume, pairs = f.side**3, 216 * 215 / 2
    ideal = 215 * R * f.temperature / volume
    return (ideal + pairs * 2 * b2 / volume**2 * R * f.temperature) * _MPA


def p_value(t: float, degrees: float) -> float:
    """Two-sided Student t probability."""
    from scipy import stats

    return float(2 * stats.t.sf(abs(t), degrees))


def report(out: Path) -> int:
    """Print the table and store every number used in it."""
    rows, tests = [], []
    for state in STATES:
        key = state.replace(" ", "-")
        mc = [json.loads(p.read_text()) for p in sorted((out / "mc").glob(f"{key}-*.json"))]
        target = float(STATES[state]["temperature"].split()[0])
        for engine in ENGINES:
            files = sorted((out / "md").glob(f"{key}-{engine}-*.json"))
            runs = [json.loads(p.read_text())["values"] for p in files]
            for name in runs[0] if runs else ():
                x = [r[name][0] for r in runs]
                mean, error = st.fmean(x), st.stdev(x) / math.sqrt(len(x))
                quoted = [r[name][1] for r in runs if r[name][1]]
                if name == "temperature":
                    ref, ref_error, source, degrees = target, 0.0, "exact", len(x) - 1.0
                elif name == "pressure" and "NPT" in state:
                    continue  # The barostat sets it. Density carries the information.
                else:
                    y = [r[name] for r in mc]
                    ref, ref_error = st.fmean(y), st.stdev(y) / math.sqrt(len(y))
                    source = "Monte Carlo"
                    a, b = error**2, ref_error**2
                    degrees = (a + b) ** 2 / (a**2 / (len(x) - 1) + b**2 / (len(y) - 1))
                t = (mean - ref) / math.hypot(error, ref_error)
                rows.append(
                    dict(
                        state=state,
                        engine=engine,
                        observable=name,
                        seeds=len(x),
                        mean=mean,
                        error=error,
                        reference=ref,
                        reference_error=ref_error,
                        source=source,
                        t=t,
                        p=p_value(t, degrees),
                        scatter=st.stdev(x),
                        quoted_error=st.fmean(quoted) if quoted else None,
                        quoted=len(quoted),
                    )
                )
                tests.append(rows[-1])
    order = sorted(tests, key=lambda r: r["p"])
    worst = 0.0
    for i, row in enumerate(order):
        worst = max(worst, min(1.0, row["p"] * (len(order) - i)))
        row["holm"] = worst
        row["passed"] = worst > 0.01
    gas = "xenon dilute gas NVT"
    exact = virial_pressure(gas)
    print(
        "| State | Engine | Observable | Kidepolku | Reference | Difference | t | Holm p |"
    )
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for r in rows:
        d = 100 * (r["mean"] - r["reference"]) / abs(r["reference"])
        print(
            f"| {r['state']} | {r['engine']} | {r['observable']} | {r['mean']:.5g} ± "
            f"{r['error']:.2g} | {r['reference']:.5g} ± {r['reference_error']:.2g} | "
            f"{d:+.2f}% | {r['t']:+.2f} | {r['holm']:.2f} |"
        )
    print(f"\nSecond virial pressure of the gas (exact to order rho^2): {exact:.5f} MPa")
    data = dict(rows=rows, second_virial_MPa=exact, family=len(order), level=0.01)
    (out / "results.json").write_text(json.dumps(data, indent=1) + "\n")
    failed = [r for r in rows if not r["passed"]]
    print(f"{len(rows) - len(failed)} of {len(rows)} comparisons passed.")
    return 1 if failed else 0


def main() -> int:
    """Run or summarise the campaign."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "report"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--seeds", type=int, default=16)
    parser.add_argument("--sweeps", type=int, default=200_000)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.action == "report":
        return report(args.out)
    missing = [e.name for e in engines() if e.name in ENGINES and not e.detected]
    if missing:
        print("Missing engines: " + ", ".join(missing), file=sys.stderr)
        return 2
    args.out.mkdir(parents=True, exist_ok=True)
    source = HERE / "ljts_mc.c"
    subprocess.run(
        [
            "gcc",
            "-O3",
            "-march=native",
            "-ffast-math",
            "-o",
            str(args.out / "ljts_mc"),
            str(source),
            "-lm",
        ],
        check=True,
    )
    out = str(args.out.resolve())
    md = [
        (state, engine, seed, out)
        for seed in range(2001, 2001 + args.seeds)
        for state in STATES
        for engine in ENGINES
    ]
    mc = [(state, seed, args.sweeps, out) for state in STATES for seed in range(1, 9)]
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(monte_carlo, mc))
        for i, _ in enumerate(pool.map(simulate, md), 1):
            if i % 12 == 0:
                print(f"{i} of {len(md)} runs", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
