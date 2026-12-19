# Why consider OpenMM next?

OpenMM has a Python interface, explicit physical units and a mature molecular force-field ecosystem. A future adapter could compare a matched pair potential against the local LAMMPS reference before attempting a bonded water system. No OpenMM dependency or implementation is included.

Resolve these questions with researchers first.

- Which topology source supplies residue identities, bonds, atom order, periodic images and missing sites? Plain XYZ cannot carry that information.
- How are masses, partial charges, virtual sites, constraints, exclusions, mixing rules and 1–4 scaling assigned and checked?
- Which force-field files and versions are authoritative? Record hashes, parameter overrides and licensing requirements.
- How will cutoffs, shifting, switching, dispersion corrections, electrostatics, thermostat conventions and degrees of freedom be matched across engines?
- Which observables can be compared directly? Establish energy and force tolerances on frozen configurations before comparing statistical summaries from independent trajectories.

Keep the first comparison small and local. Preserve the existing setup checks and evidence rules.
