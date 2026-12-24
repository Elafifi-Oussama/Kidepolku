# OpenMM monatomic trajectories

Run from the checkout with the OpenMM and MDAnalysis extras.

```python
from examples.compare_engines import argon
from kidepolku import OpenMM

run = argon().run(steps=20, backend=OpenMM())
trace = run.read_trajectory().unwrap()
sites = trace.select(element="Ar")
print(len(sites.atoms), trace.frame_indices, trace.frames[-1].time)
```

The 216-site control saves steps 0 through 20, ending at 0.02 ps.
The fixed-cell integrator provides continuous positions. The writer divides
each coordinate by the corresponding cell edge, records the signed integer
image and writes the remainder to DCD. If float32 storage rounds a point to
the upper face, the writer advances its image and writes zero. No crossings
are inferred from consecutive wrapped coordinates. The original XML states
retain the continuous coordinates. The labelled PDB is for identity only.
The writer map records the DCD digest, ordered labels, absolute images and
clock. The run inventory hashes all three files. Keep the original inventory
from a trusted run. File hashes alone do not authenticate an unknown writer.

This path covers new monatomic OpenMM LJ runs. It cannot retroactively
recover missing labels or images from an arbitrary DCD. Existing no-jump
checks reject displacements reaching half a cell. Call unwrap explicitly
before fitting. No protein, TRR or generic DCD import is implied here.

## Fit precision

The planar nine-site fit on the five-frame backbone fixture measures the
other three oxygen sites. An external MDTraj 1.11.2 single-precision
superposition missed the 1e-6 nm comparison target (5.72e-6 nm RMSD,
2.46e-6 nm RMSF). Preserve that limitation. The independent regression
reads the DCD with MDTraj and performs QCP rotations with MDAnalysis in
double precision, testing both profiles against the original 1e-6 nm
threshold. Kidepolku retains its double-precision Kabsch fit. No tolerance
was relaxed and this does not change MDTraj's own superposition.

## Argon at fixed temperature

Install with `python -m pip install ".[openmm,mdanalysis]"` from the repository root.
Run `python examples/openmm_argon_nvt.py` or use the following in a notebook
at the repository root.

```python
from examples.openmm_argon_nvt import argon_bath
from kidepolku import OpenMM, ps

study = argon_bath()
backend = OpenMM.langevin_middle(every=25)
print(study.check(backend))
run = study.run(duration=64 * ps, backend=backend)
review = run.diagnose("temperature", discard=161)
print(review.mean, review.uncertainty, review.warnings)
print(run.directory)
```

The opt-in route uses neutral Ar (39.948 g/mol), one shifted LJ model, a
fixed periodic cell and an explicit positive NVT thermostat coupling time.
The 216-site example uses a 2 fs step, 85 K target, 100 fs coupling time
and velocity seed 42. The noise seed is the velocity seed plus 10,000.
Friction is the reciprocal coupling time, here 10/ps. The CPU platform
uses one thread and deterministic forces. Different OpenMM builds can
generate different random streams. Plain `OpenMM()` retains the synchronized
NVE protocol for monatomic LJ.

Choose a positive sampling interval in whole steps that divides the run.
The raw NPY velocities in nm/ps, DCD, writer map and thermo CSV include
step zero and the last step. Load `velocities_nm_ps.npy` with
`numpy.load(path, allow_pickle=False)`. The DCD clock labels positions.
After initialization the [Langevin middle integrator](https://docs.openmm.org/8.6.0/api-python/generated/openmm.openmm.LangevinMiddleIntegrator.html)
reports half-step velocities. Only the measurement removes centre-of-mass
motion. Temperature uses twice the internal kinetic energy divided by
(3N − 3)R. Pressure combines this projected kinetic term with the position
virial. Pressure and total energy mix staggered quantities. Avoid using
them as synchronized instantaneous observables or for NVE drift tests.

The normal run summary drops the first 20% by step and uses groups of
ten samples for a provisional block error. For the [M27 extension](../developer/benchmarks/M27.md#openmm-langevin-middle-extension)
use the explicit diagnostic above. It removes 161 observations through
8 ps inclusive at 50 fs intervals. Keep both the original 32 ps warning
and the 64 ps result. A quiet temperature trace cannot certify equilibration.
