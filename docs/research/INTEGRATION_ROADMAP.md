# From a public record to a defensible simulation

**Scope.** This historical review covers Milestone 3A. See the [current feature list](../../README.md). A structure download does not establish a biological assembly, chemical state, topology, force field or simulation protocol. External sources and example response sizes for the database review were checked **2026-12-19**. These are point-in-time observations. Recheck terms before redistributing data. The [Apache-2.0 licence](../../LICENSE) covers Kidepolku’s own code. [Source terms](../../NOTICE) apply to database records.

## Sequence and decision criteria

| Stage | Researcher benefit | What must be demonstrated before expanding |
| --- | --- | --- |
| 3A · available | Learn one small workflow in [English](../LANGUAGE_GUIDE.md) or [Arabic](../LANGUAGE_GUIDE_AR.md), inspect a [cited model](../PRESETS.md) and reopen reference data offline. | Run the [under-15-minute task](LANGUAGE_USABILITY.md) with researchers. Require correct interpretation as well as speed. The time target remains untested. |
| 3B · planned | Review an experimental structure, then test one explicit protein-in-water model with OpenMM and PDBFixer. | Resolve the legacy format limitation first. Test typed units, mapping, solvent and parameter choices on a reference system. |
| 3C · planned | Analyse an existing trajectory independently. Link compound identity, graph and parameter coverage before interpreting activity data. | Validate MDAnalysis first, then RDKit, OpenFF and ChEMBL. Keep assay data separate from simulated observables. |
| 3D · planned | Retain GROMACS workflows, with a second reader available for validation. | Verify native topology, units, initial energies, continuation and atom order. |
| 3E · conditional | Address repeated quantum input or materials interoperability work. | Require documented demand and rights to process test files before either Gaussian file exchange or ASE. |

The ordering addresses [silent scientific failures](RESEARCHER_PROBLEMS_AND_SOLUTIONS.md) before adding engines. The pilot has produced no adoption evidence yet. A request to reproduce an existing GROMACS calculation could change the order after validation.

## Database access in 3A

All four clients use the Python standard library. The calls below contact official HTTPS endpoints on a cache miss. Use public identifiers only. Local cache keys are hashes, but **the requests and metadata contain the identifiers**. Protect the cache accordingly.

```python
from kidepolku.bio import Ligand, Protein, UniProt

protein = Protein.from_rcsb("1UBQ")
print(protein.inspect())
predicted = Protein.from_alphafold("P0CG48")
print(predicted.confidence)
entry = UniProt.fetch("P0CG48")
print(entry.name, entry.pdb_ids[:3])
caffeine = Ligand.from_pubchem("caffeine")
print(caffeine.cid, caffeine.formula, caffeine.charge, caffeine.has_3d)
for asset in predicted.assets:
    print(
        asset.path, asset.sha256, asset.url, asset.fetched_at, asset.version, asset.citation
    )

assert Protein.from_rcsb("1UBQ", offline=True) == protein
```

- Pass `cache_dir=...` to any call for a study-specific snapshot. The default is `$XDG_CACHE_HOME/kidepolku/bio` for an absolute XDG path, otherwise `~/.cache/kidepolku/bio`. The client reuses snapshots until you explicitly select a fresh directory. Archive the whole entry including `metadata.json` if permitted. New requests are never made with `offline=True`.
- Each asset stores exact bytes, SHA-256, source, URL, UTC retrieval time, citation and a release or record version when available. `None` means unavailable. An entry revision is distinct from a database release. Preserve these files alongside a study. They are separate from simulation provenance because 3A does not turn a download into a system.
- Strict identifier grammars, fixed hosts and paths, no redirects, a 15-second socket timeout and a 12 MiB limit per response bound this small-record interface. Publication to the local cache follows parsing. Reads check metadata, hash and content again. A digest detects corruption but cannot authenticate a cache replaced together with its metadata. Use a directory you control. A `BioError` on corruption requires a new cache directory or recovery of an intact snapshot.
- The [transport](../../src/kidepolku/bio/_cache.py) identifies its version, serializes misses and spaces starts by at least one second per host in one process. It pauses on PubChem warnings and reports HTTP 429 or 503 without retry, observing Retry-After with at least a minute of backoff. The socket timeout is per operation. Independent processes do not share throttling. Avoid bulk or parallel use on shared networks. If a provider has no stated numeric cap in the linked documentation, that is not permission for unrestricted traffic.

Recorded example sizes below are response body bytes, excluding headers, measured on the review date. They are neither quotas nor estimates of installed size. The proposed metadata clients add no mandatory runtime packages.

### RCSB PDB · 3A

Inspect experimental coordinates with `Protein.from_rcsb("1UBQ")`. The [file service](https://www.rcsb.org/docs/programmatic-access/file-download-services) provides [the 78,570-byte legacy PDB](https://files.rcsb.org/download/1UBQ.pdb). For richer metadata, [the core entry API](https://data.rcsb.org/rest/v1/core/entry/1UBQ) exposes revision and method details. Only the file is requested by the current client.

[Usage terms](https://www.rcsb.org/pages/usage-policy) cover archive files and API data under CC0 1.0 and encourage credit to depositors. Website text and illustrations can differ. The [RCSB rate guidance](https://www.rcsb.org/docs/programmatic-access/web-apis-overview) exempts static downloads and advises starting with a handful of API calls per second and backing off on 429.

**Acceptance.** Read 1UBQ chain A, 1.8 Å, the correct HEADER ID and a REVDAT revision. Extract reported missing residues from [REMARK 465](https://www.wwpdb.org/documentation/file-format-content/format33/remarks2.html) in a separate fixture. A missing annotation leaves completeness unknown. ATOM chain labels alone do not identify a biological assembly. Four-character IDs and entries with legacy PDB files only. The [wwPDB transition notice](https://www.wwpdb.org/documentation/new-format-for-pdb-ids) schedules extended identifiers and new entries without legacy PDB files for 21 July 2027. Require a reviewed mmCIF reader before wider coverage.

### AlphaFold DB · 3A

Inspect one predicted canonical monomer with `Protein.from_alphafold("P0CG48")`. Check the [API response](https://alphafold.ebi.ac.uk/api/prediction/P0CG48) (2,994 bytes), then construct the versioned URL locally and compare it to the metadata before obtaining [the v6 PDB](https://alphafold.ebi.ac.uk/files/AF-P0CG48-F1-model_v6.pdb) (446,957 bytes). See the [API schema and terms](https://alphafold.ebi.ac.uk/api/openapi.json). General AFDB data use CC BY 4.0. Attribute, link the licence and identify modifications. The separate Kinome collection is CC BY-NC 4.0 and outside this client. Follow [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/). No numeric per-entry limit was identified in the schema.

**Acceptance.** Require the same accession, a single canonical model and one ordered Cα per residue. For this snapshot expect 685 scores within 0–100. The arithmetic mean of the Cα values in the [PDB B-factor field](https://github.com/google-deepmind/alphafold#alphafold-output) can differ from a provider's aggregate. Inspect individual scores. [Local pLDDT](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/plddt-understanding-local-confidence/) cannot verify relative domain placement. Reject ambiguous model lists, complexes, unsupported providers and noncanonical destinations.

### UniProtKB · 3A

Use `UniProt.fetch("P0CG48")` for the [canonical entry](https://rest.uniprot.org/uniprotkb/P0CG48.json) (177,887 bytes). Read its preferred name or entry ID, sequence and PDB links. The [API](https://www.uniprot.org/help/api) also documents annotations such as [function](https://rest.uniprot.org/help/function) and [variants](https://rest.uniprot.org/help/variant). Those annotations remain in the raw response. There is no variant interpretation or residue alignment. [Terms](https://www.uniprot.org/help/license) apply CC BY 4.0 to copyrightable parts. Cite the consortium and entry, link the licence and indicate changes. The [query guide](https://rest.uniprot.org/help/api_queries) describes 429 for stream congestion, without a numeric single-entry quota.

**Acceptance.** Check [accession syntax](https://rest.uniprot.org/help/accession_numbers), primary identifier, declared sequence length, deduplicated PDB links and X-UniProt-Release when sent. Reject an isoform suffix. A link to 1UBQ cannot imply complete coverage of the longer P0CG48 entry.

### PubChem · 3A

`Ligand.from_pubchem("caffeine")` or `Ligand.from_pubchem(2519)` requests a [PUG REST property table](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/caffeine/property/MolecularFormula,Charge,ConformerCount3D,SMILES/JSON) (234 bytes for the name). Use a simple ASCII name or a positive integer CID. Inspect the returned CID, formula, SMILES if present, formal charge and whether a conformer is reported. A name match alone cannot resolve stereochemistry. No coordinates or partial charges are inferred.

[NCBI terms](https://www.ncbi.nlm.nih.gov/home/about/policies/) warn about third-party contributions. Check the underlying depositor and restrictions before reuse. Cite the record and [PUG REST](https://doi.org/10.1093/nar/gky294). The [usage policy](https://pubchem.ncbi.nlm.nih.gov/pcfe/docs/markdown/programmatic-access.md) sets **at most five requests per second per user, application or organization**. [Dynamic throttling](https://pubchem.ncbi.nlm.nih.gov/pcfe/docs/markdown/dynamic-request-throttling.md) can lower this, send X-Throttling-Control warnings or return 503.

**Acceptance.** Expect CID 2519, C8H10N4O2, formal charge 0 e and positive ConformerCount3D for this snapshot. Reject multiple hits and mismatched CIDs. Missing conformer data means unknown, while a count of zero means none reported. A generated conformer is not evidence of a bound pose.

## Further data sources · planned only

### PDBe · before broad structural support in 3B

Cross-check experimental method and chain metadata against a separate presentation of the same archive. The [v2 specification](https://www.ebi.ac.uk/pdbe/api/v2/openapi.json) documents [summary](https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/summary/1ubq) (662 bytes), [experiment](https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/experiment/1ubq) and [molecules](https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/molecules/1ubq). JSON needs only the standard library. The same [wwPDB CC0 policy](https://www.wwpdb.org/about/usage-policies) covers archive data. [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/) expect attribution and preserve third-party rights. No specific numeric request cap was found for these routes. Cache conservatively and stop on throttling.

```text
# Planned 3B
report = PDBe.summary("1UBQ")
```

**Acceptance.** Compare 1UBQ revision, X-ray method and chain mapping with the archive. Report a disagreement or an absent resolution without choosing a winner. Different views of the same deposit are not independent experimental evidence.

### Chemical Component Dictionary · 3B review, 3C ligand identity

Use the [wwPDB dictionary](https://www.wwpdb.org/data/ccd) for modified residues and bound compounds. A [HEM component CIF](https://files.rcsb.org/ligands/download/HEM.cif) was 20,807 bytes. Reuse an optional validated CIF reader, with final package size depending on that choice. Follow [archive terms](https://www.wwpdb.org/about/usage-policies) and [RCSB terms](https://www.rcsb.org/pages/usage-policy) for the applicable CC0 archive data, credit the source and verify rights for external descriptors separately. The RCSB static-file exception applies. Cache by revision, as the dictionary is updated weekly.

```text
# Planned 3B/3C
component = CCD.lookup("HEM")
```

**Acceptance.** Compare component ID, atom labels, bond order and formal charge with an archived record. Flag obsolete entries. Keep ideal coordinates separate from observations and never infer force-field coverage.

### ChEMBL · 3C after compound identity

Retrieve [activities and assay references](https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services) with the standard library. Save [database status](https://www.ebi.ac.uk/chembl/api/data/status.json) and original values. A [single-row page](https://www.ebi.ac.uk/chembl/api/data/activity.json?limit=1) was 1,626 bytes. Use bounded pages, cache and back off under [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/). No numeric rate was identified in the cited service guide. [ChEMBL terms](https://chembl.gitbook.io/chembl-interface-documentation/about) require CC BY-SA 3.0 attribution and share-alike for adapted data. [Commercially calculated properties](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/general-questions) can have additional restrictions. Review those separately from code licensing.

```text
# Planned 3C
records = ChEMBL.activities(compound_id="CHEMBL25", limit=1)
```

**Acceptance.** Keep assay, endpoint, relation, units, source document and missing values. Reject pooling different assay types or treating a censored value as an exact measurement. Bioactivity does not establish a simulated affinity.

## Local engines, preparation and analysis

**Planned only.** Every example below is a design sketch. None of these
adapters ships in 3A. All linked sources in this section were consulted on
**2026-12-19**. These designs use local libraries, files or executables.
There is no remote request rate to budget for those operations. Any later
network access must use the corresponding provider's policy. Local compute
allocations and commercial licence restrictions still apply.

Sizes below are rounded **compressed artifact sizes**, calculated from the
linked registry metadata in bytes divided by 1,048,576. The wheel examples
target CPython 3.12 on Linux x86-64 or are platform independent. They exclude
transitive packages, model files, optional GPU runtimes and installed disk
usage. They are planning examples, not tested version pins. Keep each stack
optional. Check the actual release, bundled notices and data rights before
redistribution. None of these licences chooses a licence for Kidepolku.

### 3B · OpenMM and PDBFixer

**Why here.** Start by comparing the existing two-atom model on frozen
coordinates. The next question is whether a researcher can explain every
decision between a downloaded structure and a solvated system. Supporting
one reviewed protein case before adding ligands limits the number of
simultaneous sources of error.

**OpenMM.** The [application API](https://docs.openmm.org/latest/userguide/application/02_running_sims.html)
reads PDBx/mmCIF with `PDBxFile` and creates a system from XML force fields.
[Modeller](https://docs.openmm.org/latest/userguide/application/03_model_building_editing.html)
supports hydrogen placement, solvent and ions. Propose a local CPU extra
with NumPy and [OpenMM 8.6.1](https://pypi.org/pypi/OpenMM/8.6.1/json)
(13.75 MiB wheel). The [licence breakdown](https://docs.openmm.org/latest/userguide/library/01_introduction.html#license)
puts the API, application, reference and CPU implementations under MIT
(retain notices), and CUDA, HIP and OpenCL implementations under LGPL.
Review the force-field files and any plugin independently.

**PDBFixer.** Offer an optional *review* step before system creation.
The [manual](https://raw.githubusercontent.com/openmm/pdbfixer/master/Manual.html)
defines an ordered Python API. In particular `addMissingAtoms()` can also
insert missing **residues**. Show proposed changes first, including chain,
alternate-location and heterogen decisions. Preserve the original and a
mapping to the new atoms. [PDBFixer 1.12.0](https://pypi.org/pypi/pdbfixer/1.12.0/json)
is a 0.64 MiB source archive requiring NumPy and OpenMM ≥8.2, plus legacy-cgi
on Python ≥3.13. Its [MIT licence](https://raw.githubusercontent.com/openmm/pdbfixer/master/LICENSE)
requires retaining the notice.

```text
# Planned 3B
review = PDBFixer.review(local_structure)
system = OpenMM.in_water(approved_structure, force_field=xml, water=water_xml)
```

**Acceptance.** On a tiny fixture containing a gap and a heterogen, require
a review diff and no silent deletion or reconstruction. Reject incompatible
water and ion templates. Compare the energy and force of a matched shifted
LJ pair with the analytic reference at two distances away from the cutoff.
For a curated solvated case, compare atom mapping, net charge and initial
energy with a direct OpenMM reference, recording tolerances, XML digests,
constraints, seed and platform. Separate minimisation, equilibration and
production. A finite energy alone cannot establish equilibrium.

### 3C · MDAnalysis

**Benefit and access.** Read trajectories from researchers' existing tools.
Use [Universe](https://docs.mdanalysis.org/stable/documentation_pages/core/universe.html)
with explicit topology and trajectory, then iterate frames. Its default
[coordinates and times](https://docs.mdanalysis.org/stable/documentation_pages/units.html)
use Å and ps. Convert once and record the conversion. The
[RMSD documentation](https://docs.mdanalysis.org/stable/documentation_pages/analysis/rms.html)
requires whole molecules across periodic boundaries.

**Cost and terms.** [2.11.0 metadata](https://pypi.org/pypi/MDAnalysis/2.11.0/json)
lists a 13.12 MiB wheel plus NumPy, SciPy, Matplotlib and format readers.
The [release licence](https://raw.githubusercontent.com/MDAnalysis/mdanalysis/release-2.11.0/LICENSE)
specifies LGPL-3.0-or-later for the packaged library. Check component notices
and source obligations separately if bundling.

```text
# Planned 3C
trace = Trajectory.open(topology, path, reader="MDAnalysis")
rmsd = trace.rmsd(selection=atoms, reference=reference)
```

**Acceptance.** Use two labelled frames with a known distance of 10 Å.
Expect 1 nm, correct timestamps and near-zero fitted RMSD for a rigid
translation. Reject conflicting atom mappings. Require a periodic handling
decision and an explicit reference before interpreting RMSD. This separates
analysis validation from the choice of simulation engine.

### 3C · RDKit and OpenFF

**RDKit.** Help the researcher inspect a compound's chemical identity before
assigning a force field. Use [Chem readers and sanitisation](https://www.rdkit.org/docs/GettingStartedInPython.html)
on local SDF or SMILES. Keep the input alongside the parsed graph. Preserve
charge, fragments and stereochemistry. A failed parse must stop the workflow.
[RDKit 2026.9.3](https://pypi.org/pypi/rdkit/2026.9.3/json) has a 28.29 MiB
wheel plus NumPy and Pillow. Its [BSD-3-Clause licence](https://raw.githubusercontent.com/rdkit/rdkit/master/license.txt)
requires notices and disallows implied endorsement.

**OpenFF.** Only proceed after the chemical graph is reviewed. The
[Molecule guide](https://docs.openforcefield.org/projects/toolkit/en/stable/users/molecule_cookbook.html)
explains why coordinates alone are insufficient. Use
[ForceField.label_molecules and create_openmm_system](https://docs.openforcefield.org/projects/toolkit/en/stable/api/generated/openff.toolkit.typing.engines.smirnoff.ForceField.html)
to inspect assignments and compare with the 3B reference.
[Toolkit-base 0.19.1](https://api.anaconda.org/release/conda-forge/openff-toolkit-base/0.19.1)
is a 7.59 MiB noarch conda package. The [full environment](https://docs.openforcefield.org/projects/toolkit/en/stable/installation.html)
adds RDKit and AmberTools. Check dependencies for the chosen charge model.
The [toolkit is MIT](https://raw.githubusercontent.com/openforcefield/openff-toolkit/main/LICENSE).
The [force-field repository](https://raw.githubusercontent.com/openforcefield/openff-forcefields/main/LICENSE)
uses CC BY 4.0. Attribute, link the licence and indicate changes. Check the
[specific parameters](https://raw.githubusercontent.com/openforcefield/openff-forcefields/main/README.md)
and any model weights separately. No commercial toolkit is assumed.

```text
# Planned 3C
graph = RDKit.inspect(local_sdf)
terms = OpenFF.assign(approved_graph, parameters=offxml, charges=method)
```

**Acceptance.** Round-trip a simple labelled fixture through RDKit. Reject
undefined required stereochemistry. With OpenFF, compare mapped atoms, total
charge and assigned term IDs to a direct toolkit run. Fail on missing terms.
Record toolkit backend, charge method, model version, constraints and OFFXML
hash. Test mixing and exclusions before combining with any protein model.

### 3D · GROMACS

**Benefit and access.** Let a group keep its existing topology and local
installation. Use [gmx grompp](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)
on reviewed MDP, GRO and TOP inputs. Save the processed topology and generated
TPR. Run [gmx mdrun](https://manual.gromacs.org/current/onlinehelp/gmx-mdrun.html)
as a separate, explicit local action. Pin version and precision. This follows
3C so an independent reader can check output trajectories.

**Cost and terms.** Use an external executable. One [2026.3 Linux conda build](https://api.anaconda.org/release/conda-forge/gromacs/2026.3)
(`nompi_h26635d9_100`) is 33.61 MiB. FFT, MPI and GPU choices vary by
[build](https://manual.gromacs.org/current/install-guide/index.html).
[GROMACS is LGPL-2.1-or-later](https://www.gromacs.org/about.html).
Review distributed topology and force-field data separately.

```text
# Planned 3D
plan = GROMACS.prepare(mdp, gro, top)
continued = plan.resume(checkpoint=checkpoint)
```

**Acceptance.** On a small reference file set compare preprocessed atom counts
and initial energy with direct GROMACS. Keep warnings fatal. Verify includes
and atom order before trusting any conversion. Require a matching checkpoint
and validated output files before resuming. In particular, a missing
`-cpi` file can otherwise start a fresh run. Check step continuity and
reject altered continuation files. Never silently submit a scheduler job.

### 3E · Gaussian file exchange

**Gate and access.** Proceed only if interviews document repeated manual
transcription errors in quantum chemistry. Limit scope to a single-point
[Gaussian 16 text input](https://gaussian.com/input/) and reading results
from user-supplied [formatted checkpoint text](https://gaussian.com/formchk/).
The [field specification](https://gaussian.com/interfacing/) documents atomic
units and distinguishes total energy from SCF energy. Treat completion as
unverified without independent termination evidence.

**Cost and terms.** Design for zero extra runtime packages and no installed
Gaussian requirement. Gaussian is commercial, with [vendor licensing and pricing](https://gaussian.com/pricing/).
Site rights must be checked against the actual agreement. The separate
GauOpen interface-code licence on the field specification page grants no
general right to distribute the engine. Do not copy vendor code, bundle
binaries, invoke the program or assume permission to publish outputs.

```text
# Planned 3E, file exchange only
deck = Gaussian.input(geometry, method=method, basis=basis, charge=0, multiplicity=1)
energy = Gaussian.read_fchk(local_path, field="Total Energy")
```

**Acceptance.** Check a hand-authored neutral water deck against section
ordering. Reject external includes, injected directives and multiple jobs.
Read a synthetic text fixture with distinct SCF and total energies. Reject
truncation and ambiguous fields. Never infer convergence from a stored number.

### 3E · ASE

**Gate and access.** Add only if materials researchers need repeated exchange
of cell geometry and energies with existing calculators. Map
[Atoms, cell and periodic flags](https://docs.ase-lib.org/ase/atoms.html)
explicitly. [ASE units](https://docs.ase-lib.org/ase/units.html) use eV and Å.
Record whether energy is for a whole cell or per atom before converting to
a molar quantity. Require an explicit [calculator](https://docs.ase-lib.org/ase/calculators/calculators.html).

**Cost and terms.** [ASE 3.30.0](https://pypi.org/pypi/ase/3.30.0/json) is
a 2.93 MiB universal wheel plus NumPy, SciPy and Matplotlib.
[ASE declares LGPL-2.1-or-later](https://gitlab.com/ase/ase/-/raw/master/pyproject.toml).
Check separate licences, input data and resource needs for external calculators.
Keep command execution disabled during import.

```text
# Planned 3E
atoms = ASE.export(system, periodic=axes)
energy = ASE.energy(atoms, calculator=explicit_calculator)
```

**Acceptance.** Round-trip a cell with distinct lengths and mixed periodicity.
Preserve species and coordinates or reject unsupported geometry. Compare a
two-atom energy and force to the analytic LJ expression using the
[built-in calculator](https://docs.ase-lib.org/ase/calculators/others.html)
with matched shift, cutoff and units. No external quantum code is needed.
