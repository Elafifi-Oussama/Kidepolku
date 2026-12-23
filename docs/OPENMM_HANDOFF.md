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
