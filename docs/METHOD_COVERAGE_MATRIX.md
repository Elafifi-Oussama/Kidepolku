# Kidepolku method coverage

Baseline `418b111` · [80 method definitions, native routes and sources](METHOD_CATALOGUE.md). This is a **Kidepolku integration** matrix. Read each cell as the intersection of one row's method and one provider's role. For example, an Amber XML in OpenMM is not an AmberTools adapter.

- **W** with a linked evidence code means works today within the scope in the evidence key. For a method embedded in a fixed workflow this means the workflow actually exercises that method. It does not imply a separately selectable API, independent validation of physical accuracy or arbitrary combinations.
- **P** planned candidate. Requires a new acceptance test. Some are conditional after v1, with no release commitment. This is a recommendation, not an engine feature claim.
- **U** unsupported. No safe Kidepolku route selected in that role. The native tool might support a related algorithm. Until implemented, both P and U must reject before execution.
- **—** not applicable in the proposed division of work. For example database fetching belongs in Core, and a trajectory reader does not propagate an ensemble. Use the actual workflow to select the provider, never the number of W cells.

**Core** is shared or engine-independent work. A dash there can mean the method is accounted for in an adapter. **RD/FF** groups RDKit and OpenFF, with separate responsibilities in M64–67. **MDT** is MDTraj, an optional reference reader and protein analysis provider alongside MDAnalysis. LMP is LAMMPS, GMX GROMACS and OMM OpenMM. AmberTools excludes pmemd. The scope of each P is the subset named in the catalogue or an integration with its upstream or downstream output.

[Candidate snapshot](../src/kidepolku/data/candidate.json) · V32 links each in-scope profile to its tested revision and test-file hashes. M70 stays experimental pending owner-run MPI evidence. M69 renders a template only. [V34 holds release](RELEASE_DECISION.md) pending independent validation.

The [named workflow checks](NAMED_STUDIES.md) extend the working tree after
the historical candidate snapshot. They do not change its pinned evidence,
release decision or method count.

## Structure preparation

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M01 · Record identity | [W·db](#ev-db) | — | — | — | — | — | — | — | — | — | — |
| M02 · XYZ coordinates | [W·xyz](#ev-xyz) | — | — | — | — | P | — | — | — | — | — |
| M03 · Assembly and altloc | [W·alt](#ev-alt) | — | U | P | U | — | [W·alt-ref](#ev-alt-ref) | — | — | — | — |
| M04 · Protein repair | — | — | P | [W·ub](#ev-ub) | P | — | — | — | — | — | — |
| M05 · Hydrogen assignment | — | — | P | [W·ub](#ev-ub) | P | — | — | U | — | — | — |

## System building

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M06 · Box and packing | [W·grid](#ev-grid) | P | — | — | — | P | — | — | — | U | — |
| M07 · Periodic overlap check | [W·grid](#ev-grid) | — | — | — | — | — | P | — | — | — | — |
| M08 · Neon density start | [W·pack](#ev-pack) | [W·pack](#ev-pack) | U | U | — | — | — | — | — | — | — |
| M09 · Solvent box | — | U | P | [W·ub](#ev-ub) | P | — | — | — | — | — | — |
| M10 · Counterions and salt | — | — | P | [W·ub](#ev-ub) | P | — | — | — | — | — | — |
| M78 · Materials cell | P | P | U | U | — | P | — | — | — | — | — |
| M79 · Coarse-grained scales | P | P | U | U | — | — | — | — | — | P | — |

## Topology and force fields

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M11 · Topology import | [W·linear4](#ev-linear4) [W·V09b](#ev-v09b) | U | P | P | P | — | [W·V09b](#ev-v09b) | — | P | — | — |
| M12 · Protein force field | — | — | P | [W·ub](#ev-ub) | P | — | — | — | U | — | — |
| M13 · Bonded terms | [W·V10](#ev-v10) | P | P | [W·V10](#ev-v10) | P | — | — | — | P | U | — |
| M14 · Nonbonded exceptions | [W·V11](#ev-v11) | P | P | [W·V11](#ev-v11) | P | — | — | — | P | U | — |
| M15 · Rigid bonds | — | P | P | [W·ub](#ev-ub) | P | — | — | — | P | U | — |

## Interactions

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M16 · Shifted 12–6 LJ | [W·lj](#ev-lj) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | U | P | — | — | U | P | — |
| M17 · Dispersion policy | [W·V12](#ev-v12) | [W·V12](#ev-v12) | P | P | U | — | — | — | U | P | — |
| M18 · Periodic electrostatics | — | U | P | [W·ub](#ev-ub) | P | — | — | — | P | U | — |
| M19 · FH2 argon | [W·fh](#ev-fh) | [W·fh](#ev-fh) | U | U | U | U | — | — | U | U | — |
| M20 · Neon M1 | [W·m1](#ev-m1) | [W·m1](#ev-m1) | U | U | U | U | — | — | U | U | — |
| M21 · Neon M3 | — | [W·m3](#ev-m3) | U | U | U | U | — | — | U | U | — |

## Minimisation and equilibration

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M22 · Energy minimisation | — | P | P | [W·ub](#ev-ub) [W·V13](#ev-v13) | P | P | — | — | P | U | — |
| M23 · Initial velocities | [W·vel](#ev-vel) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | U | — | — | — | U | P | — |
| M24 · Staged relaxation | — | P | P | [W·ub](#ev-ub) | P | — | — | — | P | — | — |
| M25 · Stationarity review | [W·acf](#ev-acf) | — | — | — | — | — | U | — | — | — | — |

## Production ensembles and continuation

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M26 · NVE propagation | — | [W·tri](#ev-tri) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | P | P | — | — | P | P | — |
| M27 · NVT propagation | — | [W·nvt](#ev-nvt) | [W·V14a](#ev-v14a) [W·V14b](#ev-v14b) | [W·ub](#ev-ub) [W·ArL](#ev-arl) | P | P | — | — | P | P | — |
| M28 · Isotropic NPT | — | U | [W·V15a](#ev-v15a) [W·V15b](#ev-v15b) | [W·ub](#ev-ub) | U | U | — | — | U | U | — |
| M29 · Restart continuity | P | P | [W·V16a](#ev-v16a) [W·V16b](#ev-v16b) | [W·restart](#ev-restart) | U | — | — | — | U | U | — |
| M30 · Independent replicas | [W·rep](#ev-rep) | [W·rep](#ev-rep) | P | P | U | U | — | — | U | U | — |

## Thermostats and barostats

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M31 · Nosé–Hoover | — | [W·nvt](#ev-nvt) | P | U | U | U | — | — | U | U | — |
| M32 · Langevin middle | — | U | U | [W·ub](#ev-ub) [W·ArL](#ev-arl) | U | U | — | — | U | U | — |
| M33 · Stochastic rescaling | — | U | [W·V14a](#ev-v14a) [W·V14b](#ev-v14b) | U | U | U | — | — | U | U | — |
| M34 · Volume controller | — | U | U | [W·ub](#ev-ub) | P | U | — | — | U | U | — |

## Restraints

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M35 · Cartesian restraints | — | P | P | [W·V17](#ev-v17) | P | — | — | — | P | U | — |
| M36 · Distance bias | — | P | [W·V18](#ev-v18) | U | P | — | — | — | P | U | — |
| M37 · Steered dynamics | — | U | P | U | U | — | — | — | P | — | — |

## Measurements

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M38 · Energy and forces | — | [W·pair](#ev-pair) | [W·V19](#ev-v19) | [W·pair](#ev-pair) | U | P | — | — | U | P | — |
| M39 · Thermal observables | — | [W·tri](#ev-tri) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | P | U | — | — | P | U | — |
| M40 · Mass density | — | [W·pack](#ev-pack) | P | [W·ub](#ev-ub) | U | U | — | — | U | U | — |
| M41 · Pressure tensor | — | [W·tensor](#ev-tensor) | P | U | U | U | — | — | U | U | — |
| M42 · Windowed neon pressure | — | [W·pack](#ev-pack) | U | U | U | U | — | — | U | U | — |
| M43 · Block estimate | [W·se](#ev-se) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | [W·tri](#ev-tri) | — | — | — | — | — | — | — |

## Trajectory analysis

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M44 · Verified trajectory input | [W·DCD2](#ev-dcd2) | [W·dump](#ev-dump) | P | [W·writer](#ev-writer) | P | U | [W·DCD2](#ev-dcd2) | — | U | P | [W·ref](#ev-mdt-ref) |
| M45 · Imaging and unwrapping | [W·jump](#ev-jump) | U | P | — | P | — | P | — | — | — | P |
| M46 · Selection and fit | [W·fit](#ev-fit) | — | P | — | P | — | P | — | — | — | [W·fit-ref](#ev-fit-ref) |
| M47 · RMSD | [W·rmsd](#ev-rmsd) | — | P | — | P | — | [W·QCP](#ev-rmsd-ref) | — | — | — | [W·reader](#ev-rmsd-ref) |
| M48 · RMSF | [W·V20](#ev-v20) [W·NPT chain](#ev-npt-chain) | — | P | — | P | — | P | — | — | — | [W·NPT chain](#ev-npt-chain) |
| M49 · Radius of gyration | [W·V21](#ev-v21) [W·NPT chain](#ev-npt-chain) | — | P | — | P | — | P | — | — | — | P |
| M50 · Distance and contacts | [W·V22](#ev-v22) | — | P | — | P | — | P | — | — | — | [W·V22](#ev-v22) |
| M51 · Hydrogen bonds | [W·V23](#ev-v23) [W·chain](#ev-chain) [W·NPT chain](#ev-npt-chain) | — | P | — | P | — | [W·V23](#ev-v23) [W·chain](#ev-chain) | — | — | — | P |
| M52 · Radial distribution | [W·V24](#ev-v24) | P | P | — | P | — | P | — | — | — | — |
| M53 · MSD and diffusion | [W·V25](#ev-v25) | P | P | — | P | — | P | — | — | — | — |
| M54 · Solvent exposure | [W·chain](#ev-chain) | — | P | — | — | — | [W·chain](#ev-chain) | — | — | — | [W·chain](#ev-chain) |
| M55 · Secondary structure | [W·chain](#ev-chain) [W·NPT chain](#ev-npt-chain) | — | P | — | U | — | [W·chain](#ev-chain) | — | — | — | [W·chain](#ev-chain) |
| M56 · Green–Kubo shear | P | P | U | U | U | U | — | — | U | U | — |
| M75 · Dihedral distributions | P | — | P | — | P | — | P | — | — | — | P |
| M76 · Principal components | — | — | P | — | P | — | P | — | — | — | — |
| M77 · Conformation clusters | — | — | P | — | P | — | U | — | — | — | — |

## Free energy

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M57 · Alchemical windows | — | P | P | P | P | — | — | — | P | U | — |
| M58 · Thermodynamic integration | P | P | P | — | P | — | — | — | P | — | — |
| M59 · FEP and BAR | P | U | P | U | U | — | — | — | U | — | — |
| M60 · MBAR | P | U | U | U | U | — | — | — | U | — | — |

## Enhanced sampling

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M61 · Umbrellas and WHAM | P | P | P | U | P | — | — | — | P | — | — |
| M62 · Well-tempered metadynamics | — | P | P | P | — | — | — | — | P | — | — |
| M63 · Replica exchange | — | P | P | U | P | — | — | — | U | U | — |

## Ligands and docking

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M64 · Ligand identity | [W·V26](#ev-v26) | — | — | — | P | — | U | [W·V26](#ev-v26) | — | — | — |
| M65 · Conformer generation | — | — | — | — | — | — | — | [W·V27](#ev-v27) | — | — | — |
| M66 · Partial charge assignment | — | — | U | U | P | — | — | [W·V28](#ev-v28) | — | — | — |
| M67 · Small-molecule parameters | [W·names](#ev-names) | [W·names](#ev-names) | [W·names](#ev-names) | [W·V29b](#ev-v29b) [W·names](#ev-names) | P | — | — | [W·V29a](#ev-v29a) | — | — | — |
| M68 · Docking screen | [W·Vina](DOCKING.md) | — | — | — | — | — | — | U | — | — | — |

M68 is a post-snapshot, experimental known-site workflow with the separate
optional Vina engine. RDKit handles the ligand graph and checks RMSD independently.
[Tests](../tests/test_docking.py) cover BRD4–JQ1 redocking, an
alternate prepared ligand, receptor mismatch and PDBQT failures. The
historical release candidate and its exclusions are unchanged.

## HPC and Slurm

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M69 · Batch planning | [W·plan](#ev-plan) [W·V32](#ev-v32) | — | — | — | — | — | — | — | — | — | — |
| M70 · MPI benchmark | P | P | U | U | U | U | — | — | U | U | — |

## Academic and provenance

| Method | Core | LMP | GMX | OMM | AmberTools | ASE | MDAnalysis | RD/FF | NAMD | HOOMD-blue | MDT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M71 · Preflight agreement | [W·V32](#ev-v32) | [W·V32](#ev-v32) | P | P | U | U | U | U | U | U | — |
| M72 · Parameter history | [W·pr](#ev-pr) | [W·pr](#ev-pr) | P | P | — | — | — | — | — | — | — |
| M73 · Evidence record | [W·ac](#ev-ac) [W·V30](#ev-v30) | [W·ac](#ev-ac) [W·V30](#ev-v30) | P | P | — | — | — | — | — | — | — |
| M74 · Reproducible artifact bundle | [W·plan](#ev-plan) [W·V31](#ev-v31) | [W·raw](#ev-raw) [W·V31](#ev-v31) | [W·export](#ev-export) [W·V31](#ev-v31) | [W·ub](#ev-ub) [W·V31](#ev-v31) | — | — | — | — | — | — | — |
| M80 · Unit and observable checks | [W·unit](#ev-unit) | — | — | — | — | — | — | — | — | — | — |

## Evidence key

Every W links here, then to the relevant test functions. Source paths and line numbers refer to the baseline. A skip in an installation without the optional tool is not a fresh verification.

| Code | Executable evidence | Exact limit |
|---|---|---|
| <a id="ev-chain"></a>**chain** | [Single-chain tests](../tests/test_studio_protein.py) | [Post-candidate profile](STUDIO_ANALYSIS.md#protein-tools). MDA reads mapped DCD. MDTraj 1.11.2 supplies Shrake–Rupley SASA and simplified DSSP. Core scans explicit backbone N–H···O only. No full chemistry perception or uncertainty claim. |
| <a id="ev-v09b"></a>**V09b** | [test_topology_graph.py](../tests/test_topology_graph.py) | MDAnalysis 2.11.0 PSFParser on a separately authored four-site reference. Ordered IDs, names, residue, masses, charges and six graph paths only. |
| <a id="ev-v10"></a>**V10** | [test_bonded_audit.py](../tests/test_bonded_audit.py) | One harmonic bond, angle and periodic proper. Independent OpenMM Reference energy at 0.2 nm, π/2 and π/2 (10⁻¹⁰ kJ/mol). Scalar gradient via two finite differences, absolute 10⁻⁸. No integration. |
| <a id="ev-v11"></a>**V11** | [test_pair_ledger.py](../tests/test_pair_ledger.py) | Explicit exclusions and mixed 1–4 (0.375 nm, 0.25 kJ/mol, 0.25 e²). OpenMM createExceptionsFromBonds reference only. No propagation. |
| <a id="ev-v12"></a>**V12** | [test_cutoff.py](../tests/test_cutoff.py) | Shifted Ar, no tails. LAMMPS step zero at rc and rc ± 10⁻⁵ nm, absolute energy and radial force tolerance 10⁻¹⁰ in kJ/mol and kJ/mol/nm. |
| <a id="ev-v13"></a>**V13** | [test_minimum.py](../tests/test_minimum.py) | Physical component RMS and observed passes. Capped and converged unconstrained Reference traps. Constrained protein status remains unverified, see [OpenMM](OPENMM.md). |
| <a id="ev-v14a"></a>**V14a** | [test_gmx_bath.py](../tests/test_gmx_bath.py) | Deck and grompp only. Ar at 85 K, System v-rescale, 645 DOF. Refuse algorithm or group changes. |
| <a id="ev-v14b"></a>**V14b** | [test_gmx_bath.py](../tests/test_gmx_bath.py) | One CPU thread, 21 samples of five observables against a separate [MDP](../tests/fixtures/gromacs/bath.mdp) and topology with shared GRO. Execution only. |
| <a id="ev-v15a"></a>**V15a** | [test_gmx_bath.py](../tests/test_gmx_bath.py) | Isotropic C-rescale proposal. Native processed MDP checks 1 bar, 2 ps, interval 5 and 0.0001/bar from inverse Pa. No integration in this test. |
| <a id="ev-v15b"></a>**V15b** | [test_gmx_bath.py](../tests/test_gmx_bath.py) | Short C-rescale Ar smoke, 21 changing-cell trajectory records checked via MDAnalysis TRR volumes and independent mass density. No ensemble equivalence. |
| <a id="ev-v16a"></a>**V16a** | [test_checkpoint.py](../tests/test_checkpoint.py) | One fixed NVE restart. Native checkpoint step, time, part, executable and manifest identity checks. Tampered copies rejected. |
| <a id="ev-v16b"></a>**V16b** | [test_checkpoint.py](../tests/test_checkpoint.py) | All five observables and independent TRR step, time, position, velocity and force checks at the step-20 seam and throughout. [Precision budget](GROMACS.md). |
| <a id="ev-restart"></a>**restart** | [test_protein_water.py](../tests/test_protein_water.py) | [Prepared-chain NPT on OpenMM CPU](OPENMM_TOOLS.md#continue-a-saved-run). Native checkpoint, exact state at load, short split versus continuous control, file and ancestry checks. Future steps can diverge numerically. |
| <a id="ev-npt-chain"></a>**NPT chain** | [Prepared-chain tests](../tests/test_protein_water.py) | [Post-candidate structural window](OPENMM_TOOLS.md#protein-stability). OpenMM writes one verified whole-chain NPT trajectory. MDTraj 1.11.2 reads coordinates, supplies simplified DSSP and checks Cα RMSF. Core fits once across the retained samples, uses native particle masses for Rg and counts explicit backbone N–H···O geometry. No equilibrium verdict. |
| <a id="ev-v17"></a>**V17** | [test_position_spring.py](../tests/test_position_spring.py) | Single periodic Cartesian anchor. Explicit half factor, two fixed boxes, crossing, signs and central derivatives on OpenMM Reference. [Protein warmup](../tests/test_protein_water.py) checks periodic Cα forces, summed NVT bias and zero strength in NPT. |
| <a id="ev-v18"></a>**V18** | [test_distance.py](../tests/test_distance.py) | Static two-site umbrella pull, compression, target and extension vs scalar differences. No sampling. [GROMACS pulling](https://manual.gromacs.org/2025.2/reference-manual/special/pulling.html). |
| <a id="ev-v19"></a>**V19** | [test_initial_forces.py](../tests/test_initial_forces.py) | Two-site TRR via MDAnalysis at step zero. Whole-cell energy and signed site forces at 0.35 and 0.4 nm against analytic LJ, LAMMPS and OpenMM. ID and order errors rejected. |
| <a id="ev-v20"></a>**V20** | [test_profiles.py](../tests/test_profiles.py) | Per-site population RMSF after explicit uniform Kabsch fit, independent block centering and known oxygen displacement. No residue aggregation. |
| <a id="ev-v21"></a>**V21** | [test_profiles.py](../tests/test_profiles.py) | Unequal masses keyed by PDB serial in reversed selection order, checked against the exact two-body radius. Requires whole-coordinate confirmation. |
| <a id="ev-v22"></a>**V22** | [test_periodic.py](../tests/test_periodic.py) | Strict orthorhombic nearest-image contacts. Five frames, three pairs vs 27 explicit images and MDTraj distances within 5e-7 nm. Pair counts only. |
| <a id="ev-v23"></a>**V23** | [test_hbonds.py](../tests/test_hbonds.py) | Explicit D–H bond in synthetic linear4, one periodic triple, distance and angle exclusions. Angles vs MDAnalysis. Descriptive only. |
| <a id="ev-v24"></a>**V24** | [test_rdf.py](../tests/test_rdf.py) | Unique periodic pairs, finite N self-exclusion and coordination. Explicit ordered shell counts in fixed and variable boxes. No bulk-fluid inference. |
| <a id="ev-v25"></a>**V25** | [test_diffusion.py](../tests/test_diffusion.py) | All-origin MSD and conditional slope/6 on 32 independent 512-frame synthetic walks. Reject duplicate or ballistic paths. No drift subtraction or transport claim. |
| <a id="ev-v26"></a>**V26** | [test_ligand_graph.py](../tests/test_ligand_graph.py) | [Original mapped (S)-butan-2-ol](LIGAND_CONTROL.md) SDF under RDKit 2025.9.6. Explicit hydrogen graph, all bonds, valence and stereo controls. No arbitrary ligand import. |
| <a id="ev-v27"></a>**V27** | [test_ligand_graph.py](../tests/test_ligand_graph.py) | Seeded ETKDGv3 on the reviewed graph. Repeated SDF hash, independent signed volume, mirrored-coordinate rejection and mocked embedding failure. |
| <a id="ev-v28"></a>**V28** | [test_ligand_graph.py](../tests/test_ligand_graph.py) | [Gasteiger protocol](LIGAND_CONTROL.md), 15 mapped sites, repeated bytes and reversed atom order, sum, symmetry and wrong-total rejection. No alternate charge backend. |
| <a id="ev-v29a"></a>**V29a** | [test_assignment.py](../tests/test_assignment.py) | [Pinned external Sage terms](LIGAND_CONTROL.md), explicit graph charge override, complete paths and scales on one graph. Untyped terms rejected. |
| <a id="ev-names"></a>**names** | [Name and engine checks](../tests/test_named_workflow.py) | Two pinned neutral graphs, ETKDGv3, unconstrained Sage and explicit Gasteiger override. Native single-point energy and force checks only. |
| <a id="ev-writer"></a>**writer** | [Writer checks](../tests/test_writer_handoff.py) | Monatomic OpenMM NVE to PDB, DCD, writer map, clock and image flags. Only new mapped runs. |
| <a id="ev-v29b"></a>**V29b** | [test_assignment.py](../tests/test_assignment.py) | One isolated seed-42 point on Reference. [Frozen independent scalar energy and force differences](LIGAND_CONTROL.md), explicit charge override. No protein or binding. |
| <a id="ev-v30"></a>**V30** | [test_lammps_run.py](../tests/test_lammps_run.py) | New-file binding of registered pressure to NVT run, log, dump and sampling. Two real runs of one simulation, byte changes and cross-run substitutions rejected. |
| <a id="ev-v31"></a>**V31** | [test_manifest.py](../tests/test_manifest.py) | Shared 100-step NVE inventory. Native records and artifacts rehashed offline. One-byte trajectory edits invalidate only the affected engine. External pin required. |
| <a id="ev-v32"></a>**V32** | [test_candidate.py](../tests/test_candidate.py) | [Candidate evidence](../src/kidepolku/data/candidate.json) and offline hash tests. M69 dry template, M71 [specific LAMMPS guards](../tests/test_lammps_preflight.py). M70 has only [mock controls](../tests/test_neon_roihu.py). |
| <a id="ev-v33"></a>**V33** | [test_candidate_report.py](../tests/test_candidate_report.py) | [Clean checks](CANDIDATE_VERIFICATION.md) cover the V32 test set. No deployment or release inferred. |
| <a id="ev-v34"></a>**V34** | [test_release_decision.py](../tests/test_release_decision.py) | [Local release hold](RELEASE_DECISION.md). No field records, live cluster evidence or approval to release. |
| <a id="ev-linear4"></a>**linear4** | M11 · [synthetic fixture](../tests/fixtures/topology/linear4.json), [order and sums](../tests/test_topology.py#L16), [term units](../tests/test_topology.py#L40), [round trip](../tests/test_topology.py#L60), [rejections](../tests/test_topology.py#L104) | Core reader/writer for kidepolku.linear4.v1 JSON only. IDs 31, 7, 92, 14 in file order, 47.5 g/mol, +1 e. Three harmonic bonds, two harmonic angles, one periodic proper torsion. Checks completeness against a declared chain and records source SHA-256. No provider comparison, energy calculation or general force-field import. |
| <a id="ev-alt"></a>**alt** | M03 · [sites and units](../tests/test_altloc.py#L25), [lossless selection](../tests/test_altloc.py#L54), [cached PDB](../tests/test_altloc.py#L95), [guards](../tests/test_altloc.py#L142), [map checks](../tests/test_altloc.py#L193), [partial occupancy](../tests/test_altloc.py#L209) | One user-supplied PDB asymmetric unit, one model. Explicit global or per-residue label, shared atoms, nm positions, B in nm². Selected bytes and JSON map restore original ATOM/HETATM records only. No assembly expansion, symmetry mates or repair. |
| <a id="ev-alt-ref"></a>**alt-ref** | M03 · [MDAnalysis reference](../tests/test_altloc.py#L105) | Test reader only. MDAnalysis 2.11.0 agreed on 17 original and 13 selected sites in the synthetic PDB. Maximum absolute coordinate difference was about 3.052 × 10⁻⁸ nm across 51 and 39 components respectively (limit 10⁻⁷ nm). |
| <a id="ev-db"></a>**db** | [`test_rcsb_inspection_and_cache`](../tests/test_protein.py#L56), [`test_alphafold_inspection_and_cache`](../tests/test_protein.py#L80), [`test_uniprot_metadata_and_offline_default_cache`](../tests/test_bio_records.py#L38), [`test_pubchem_name_and_cid`](../tests/test_bio_records.py#L102), [`test_reject_modified_cache`](../tests/test_bio_cache.py#L170) | Cached record identity and selective inspection, with fixture responses. No live-service uptime claim. |
| <a id="ev-xyz"></a>**xyz** | [`test_xyz`](../tests/test_system.py#L13), [`test_invalid_xyz`](../tests/test_system.py#L43) | Explicit XYZ reading and rejection. |
| <a id="ev-grid"></a>**grid** | [`test_water_grid`](../tests/test_system.py#L50), [`test_periodic_neighbors`](../tests/test_system.py#L63), [`test_neighbor_search_against_all_pairs`](../tests/test_system.py#L103) | Orthorhombic fixture and periodic neighbour search. |
| <a id="ev-pack"></a>**pack** | [`test_density`](../tests/test_neon_pressure.py#L32), [`test_packing_and_plan`](../tests/test_neon_pressure.py#L39), [`test_m1_density_window_and_distance`](../tests/test_neon_pressure.py#L138), [`test_1001_pressure_values`](../tests/test_neon_pressure.py#L74) | Four box lengths, plan, actual 1100-site M1 100 fs window test and separate synthetic inclusive estimator. No completed M3 replica. |
| <a id="ev-ub"></a>**ub** | [`test_real_ubiquitin_in_water`](../tests/test_openmm.py#L151), [`test_incompatible_protocol_stops_before_execution`](../tests/test_openmm.py#L84), [`test_incompatible_source_stops_before_writing`](../tests/test_protein_preparation.py#L69) | Additional [prepared-chain checks](../tests/test_protein_water.py) cover neutral solvent, explicit consent, NVT to NPT, absolute clock and density for [isolated chains](OPENMM_TOOLS.md). Original 1UBQ integration through the reviewed CPU [protocol](../src/kidepolku/openmm_backend.py), including its [preparation](../src/kidepolku/_prepare_protein.py). 25 NVT + 50 NPT steps. Not standalone support for each control, pKa or gap repair. |
| <a id="ev-lj"></a>**lj** | [`test_analytic_pair`](../tests/test_lj.py#L39), [`test_pair_gradient`](../tests/test_lj.py#L51), [`test_argon_matches_the_explicit_example`](../tests/test_presets.py#L40) | Analytical and preset LJ only. |
| <a id="ev-tri"></a>**tri** | [`test_three_engines`](../tests/test_shared_state.py#L89), [`test_not_portable`](../tests/test_shared_state.py#L62), [`test_velocity_units_and_momentum`](../tests/test_shared_state.py#L44) | Three real engines, shared argon state, all 101 records, reported uncertainty present. Does not compare ensembles other than this NVE case. |
| <a id="ev-fh"></a>**fh** | [`test_reference_and_gradient`](../tests/test_feynman_hibbs.py#L55), [`test_classical_limit`](../tests/test_feynman_hibbs.py#L86), [`test_real_fh2_pair`](../tests/test_fh_lammps.py#L147), [`test_unsupported_before_any_engine_call`](../tests/test_fh_lammps.py#L53) | Analytical FH2 and a real LAMMPS pair only. |
| <a id="ev-m1"></a>**m1** | [`test_pinned_input`](../tests/test_neon.py#L16), [`test_grid_and_raw_derivative`](../tests/test_neon.py#L35), [`test_real_pair`](../tests/test_neon_lammps.py#L123), [`test_halt_when_pair_crosses_guard`](../tests/test_neon_lammps.py#L150) | Owner table, real pair and guard. |
| <a id="ev-m3"></a>**m3** | [`test_reference_and_symmetry`](../tests/test_neon_m3.py#L199), [`test_trimer_derivative`](../tests/test_neon_m3.py#L228), [`test_switches`](../tests/test_neon_m3.py#L266), [`test_overlay_preserves_halt`](../tests/test_neon_m3.py#L300) | Real local trimer using the owner binary. No engine distribution or MPI claim. |
| <a id="ev-vel"></a>**vel** | [`test_velocity_units_and_momentum`](../tests/test_shared_state.py#L44) | Same field and COM removal, with engine-unit conversion. |
| <a id="ev-arl"></a>**ArL** | [CPU controls](../tests/test_openmm_nvt.py) · [M27 extension](../developer/benchmarks/M27.md#openmm-langevin-middle-extension) | Explicit argon NVT with half-step velocities and a mapped DCD. The original seed 42 window still flags drift. Only the kinetic marginal was screened. |
| <a id="ev-nvt"></a>**nvt** | [`test_integrators`](../tests/test_lammps_inputs.py#L56), [`test_real_evidence`](../tests/test_lammps_run.py#L134) | Native integration choice and short LJ NVT execution. |
| <a id="ev-pair"></a>**pair** | [`test_real_pair`](../tests/test_lammps_run.py#L105), [`test_openmm_lj_real_periodic_pair`](../tests/test_openmm_lj.py#L63) | LAMMPS dump or initial OpenMM XML for the LJ pair. The latter is not a general force reader. |
| <a id="ev-tensor"></a>**tensor** | [`test_free_neon`](../tests/test_neon_stress.py#L227), [`test_pair_virial`](../tests/test_neon_stress.py#L240), [`test_same_frame_difference`](../tests/test_neon_stress.py#L245), [`test_atomic_stress_sign`](../tests/test_neon_stress.py#L271), [`test_ne3_sector_dilation`](../tests/test_neon_stress.py#L301) | Local M1/M3 tensor arithmetic, sign and volume derivatives. |
| <a id="ev-se"></a>**se** | [`test_blocks`](../tests/test_lammps_analysis.py#L18), [`test_tail`](../tests/test_lammps_analysis.py#L40), [`test_too_short`](../tests/test_lammps_analysis.py#L48), [`test_degenerate_blocks`](../tests/test_lammps_analysis.py#L63), [`test_npt_estimator_discards_initial_fifth_and_short_tail`](../tests/test_openmm.py#L135) | Conditional means, tails and missing uncertainties. No independence test. |
| <a id="ev-acf"></a>**acf** | M25 · [independent noise](../tests/test_diagnostics.py#L36), [AR(1), 50 seeds](../tests/test_diagnostics.py#L73), [drift](../tests/test_diagnostics.py#L81), [transient](../tests/test_diagnostics.py#L92), [optional PyMBAR comparison](../tests/test_diagnostics.py#L128), [guards](../tests/test_diagnostics.py#L138) | Core `diagnose` for uniform scalar series with units. Finite-record autocorrelation sum, effective count, corrected SEM and half-window review. Median g = 9.023 for 100,000 samples at ρ = 0.8 (expected 9, tolerance 20%). Withhold uncertainty on warnings. [Drift calibration](../tests/test_diagnostics.py#L214) from one to two combined SEMs reduced false alarms from 30.1% to 4.6% for independent Gaussian noise and 31.1% to 4.9% for stationary AR(1), ρ = 0.8 (1,000 seeds × 4,096 samples per model). Linear drift still triggers. Smaller shifts can escape detection. Optional discard suggestions never change the sample window. No proof of equilibration. |
| <a id="ev-rep"></a>**rep** | M30 · [three local LJ runs](../tests/test_language_guides.py#L123), [manifest and five means](../tests/test_replicas.py#L96), [unequal counts](../tests/test_replicas.py#L129), [outlier review](../tests/test_replicas.py#L144), [duplicates, protocol and gaps](../tests/test_replicas.py#L167), [coverage](../tests/test_replicas.py#L223) | Completed seeded classical LJ LAMMPS thermo directories. Matched protocol and duration, optional explicit thinning. Equal-weight means, between-run SEM, median within-run corrected SEM, two-sided 95% Student interval. Coverage 9,530/10,000 for five independent Gaussian means (seed 707). Short NVT argon traces triggered V05 warnings. No proof of equilibration or independence. |
| <a id="ev-dump"></a>**dump** | [`test_real_dump`](../tests/test_lammps_parse.py#L28), [`test_positions_only_unsorted`](../tests/test_lammps_parse.py#L46), [`test_bad_dump`](../tests/test_lammps_parse.py#L85), [`test_real_evidence`](../tests/test_lammps_run.py#L134) | Specific real-unit custom dump, atom IDs and optional vectors. No arbitrary DCD/XTC importer. |
| <a id="ev-dcd2"></a>**DCD2** | V02a/b · [two frames and hashes](../tests/test_trajectory.py#L24), [atom correspondence](../tests/test_trajectory.py#L60), [changed DCD](../tests/test_trajectory.py#L81), [units and time](../tests/test_trajectory_units.py#L19), [missing origin](../tests/test_trajectory_units.py#L68), [version guard](../tests/test_trajectory_units.py#L112) | MDAnalysis 2.11.0 only. Three labelled sites, two frames, 10 Å = 1 nm exactly, times 0 and 0.01 ps. No cell validation. **Arbitrary researcher DCDs are not accepted.** Import needs a labelled PDB and a trusted [atom-mapping sidecar](../tests/fixtures/trajectory/two.dcd.atoms.json) binding ordered sites and clock to the DCD SHA-256. Identity-carrying topologies linked to coordinate order or an explicit signed mapping declaration are planned. |
| <a id="ev-mdt-ref"></a>**ref** | M44 · [MDTraj 1.11.2 independent reference](../tests/test_trajectory_units.py#L34) | Test only. MDTraj reads the same PDB and DCD, checking atom order and all 18 coordinates within 10⁻⁷ nm. Its DCD time array contains frame ordinals. The test reconstructs ps from the writer settings. No independent absolute clock or selectable MDTraj importer. |
| <a id="ev-jump"></a>**jump** | M45 · V03 · [independent path](../tests/test_no_jump.py#L23), [images](../tests/test_no_jump.py#L50), [half-box limits](../tests/test_no_jump.py#L95), [cells](../tests/test_no_jump.py#L142) | Core `Trajectory.open("sites.pdb", "crossing.dcd").unwrap()` on five MDAnalysis snapshots of three sites in a fixed 2 × 3 × 4 nm orthorhombic cell. The trusted [sidecar](../tests/fixtures/trajectory/crossing.dcd.atoms.json) supplies absolute integer image flags per frame and site. Each axis uses `x + image * L` for wrapped x in [0, L). Reject corrected displacements of half the corresponding side or more. No guessed images, whole-molecule reconstruction or diffusion estimate. |
| <a id="ev-fit"></a>**fit** | M46 · [selectors](../tests/test_alignment.py#L26), [identity](../tests/test_alignment.py#L70), [known transform](../tests/test_alignment.py#L88), [separate probe](../tests/test_alignment.py#L130), [mirror](../tests/test_alignment.py#L146), [degenerate fit](../tests/test_alignment.py#L163) | Core `select` and `align`. Exact labels and zero-based lists with AND/OR/NOT. Uniform Kabsch on at least three non-collinear sites, proper rotations only. Two synthetic frames, six sites, 10⁻¹² nm per Cartesian component against the known reference. Mass weighting remains planned. See M47 for RMSD. |
| <a id="ev-fit-ref"></a>**fit-ref** | M46 · [independent MDTraj superpose](../tests/test_alignment.py#L118) | Test only with MDTraj 1.11.2. Fit sites 0–3 to frame 0, compare all six sites in both frames within 10⁻⁶ nm per component. No selectable MDTraj fitting backend. |
| <a id="ev-rmsd"></a>**rmsd** | M47 · [known distances and mirror](../tests/test_rmsd.py#L45), [subset](../tests/test_rmsd.py#L87), [guards](../tests/test_rmsd.py#L105), [correlated series](../tests/test_rmsd.py#L134), [constant and drift](../tests/test_rmsd.py#L163) | Core `trace.rmsd(selection, reference=0, align=True)` fits and measures the same sites. Explicit False measures existing coordinates. Equal weights, nm, saved times, M25 review. Synthetic 12-site backbone, five frames plus in-memory controls. No mass weighting or inference from a short trace. |
| <a id="ev-rmsd-ref"></a>**QCP / reader** | M47 · [MDTraj DCD reader and MDAnalysis RMSD](../tests/test_rmsd.py#L73) | Test references only. MDTraj 1.11.2 supplies nm to MDAnalysis 2.11.0, using QCP for fitting. Maximum absolute differences in this run were 3.04 × 10⁻⁸ nm without fitting and 3.65 × 10⁻⁸ nm with fitting (limit 10⁻⁶ nm). A separate direct MDTraj fitted RMSD check returned 0.000141 nm on a duplicate frame. This larger near-zero residual is outside that tolerance. No selectable RMSD backend. |
| <a id="ev-plan"></a>**plan** | [`test_script`](../tests/test_backends.py#L36), [`test_wall_time`](../tests/test_backends.py#L68), [`test_provenance`](../tests/test_backends.py#L89) | Template and planning hashes only. |
| <a id="ev-pr"></a>**pr** | [`test_override_preserves_reference_and_other_values`](../tests/test_presets.py#L57), [`test_lammps_plan_records_original_and_changed_parameters`](../tests/test_presets.py#L86), [`test_default_plan_does_not_infer_attribution_from_numbers`](../tests/test_presets.py#L111) | Preset defaults and overrides in a LAMMPS plan, no execution implied. |
| <a id="ev-ac"></a>**ac** | [`test_evidence_identity_and_seed`](../tests/test_academic.py#L69), [`test_research_export`](../tests/test_academic.py#L109), [`test_real_evidence`](../tests/test_lammps_run.py#L134) | Registered results, draft and LAMMPS evidence export. |
| <a id="ev-export"></a>**export** | [`test_mocked_local_run`](../tests/test_gromacs.py#L110), [`test_three_engines`](../tests/test_shared_state.py#L89) | GROMACS digest export verified using a simulated subprocess. Separate real run verifies the workflow, without rehashing a live installation. |
| <a id="ev-raw"></a>**raw** | [`test_real_evidence`](../tests/test_lammps_run.py#L134) | Raw inputs, native outputs and digest recomputation for the local example only. |
| <a id="ev-unit"></a>**unit** | [`test_decimal_conversions`](../tests/test_units.py#L28), [`test_molar_is_distinct`](../tests/test_units.py#L76), [`test_single_frame`](../tests/test_observables.py#L4), [`test_mixed_errors`](../tests/test_observables.py#L21) | Unit and shape checks including negative controls. |

## Reconciling older plans with present evidence

- **Historical baseline.** At the baseline the local opt-in suite passed 438 tests. The base-only environment passed 380 and skipped 58. Optional tests need separate engine installs, cached 1UBQ and the hash-verified external plugin. [Engine notes](ENGINE_VERIFICATION.md), [GROMACS](GROMACS.md) and [protein notes](OPENMM.md) explain the environments. The [3A roadmap](research/INTEGRATION_ROADMAP.md) predates the narrow OpenMM protein and cross-engine argon work. Its broader goals remain open. For the subsequent MDAnalysis, MDTraj, RDKit and OpenFF fixture checks see the [candidate report](CANDIDATE_VERIFICATION.md). AmberTools, ASE, HOOMD-blue and NAMD remain outside the tested set.
- **Local observations only.** [Neon pressure pilots and Roihu preparation](NEON_PRESSURE.md) report four short M1 traces, periodic single-frame M3 comparisons, a matched transient, a one-step 4,000-site M3 probe and a local M1 timing. [Benchmark tests](../tests/test_neon_roihu.py) include artificial timers and a launcher stub. They do not prove an MPI run, scaling or production success. The M3 plugin remains [external](NEON_M3.md). [1UBQ temperatures and pressure](ENGINE_VERIFICATION.md) describe a transient.
- **Open.** No independent forty-run pressure verdict, Green–Kubo transport result, measured Roihu budget or [participant outcome](VALIDATION.md). M71 covers the four explicit LAMMPS guards fixed in V01. V31 verifies a common M74 manifest only for the matched three-engine Ar profile. For M04 the example passed inspection without missing heavy atoms, so the repair branch itself is unproven.
- **Re-run locally** with the prerequisite engines, cache, external plugin and the checkout installed. Use `KIDEPOLKU_TEST_1UBQ=1 KIDEPOLKU_NEON_PLUGIN=/path/to/plugin OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q -ra`. Review skip reasons and versions. Do not equate suite totals with claim coverage.
