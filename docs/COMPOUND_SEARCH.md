# Review a molecule before choosing its PubChem CID

A chemical name can lead to distinct structures. A word can occur in a
formulation, a salt or a synonym. A molecular formula alone cannot separate
positional isomers or stereoisomers. Kidepolku keeps each PubChem Compound
identifier (CID) separate. Searching never prepares a geometry or runs an
engine.

## Suggestions in the installed Studio

The [Compounds field](STUDIO.md#from-search-to-review) offers up to eight
spelling hints while you type. The packaged words contain no compound
records, coordinates or identifiers. They include teaching examples and
short names and formulas derived from the identifier tables of
[chemicals 1.5.2](https://pypi.org/project/chemicals/1.5.2/). See
[the MIT notice](../src/kidepolku/studio/THIRD_PARTY.txt). Regenerate
them with `python developer/build_suggestions.py PATH_TO_WHEEL` in an
installed checkout. The script checks the source wheel SHA-256.

Optional live completion uses the PubChem compound autocomplete endpoint
only for public name prefixes, such as
[`caf`](https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/caf/json?limit=10).
It is off by default and unavailable in offline sessions. Local hints
remain available if the service is busy. No hint is evidence of identity.
Choosing one submits a regular search. The complete-name option is on by
default in Studio. The Python and CLI defaults remain word searches.

## Search by molecular structure

With the `rdkit` extra, choose **SMILES** in [Studio](STUDIO.md) or use

```bash
kidepolku search --smiles 'CCO' --html ethanol.html
```

```python
from kidepolku import Ligand

hits = Ligand.search(smiles="c1ccccc1")
print(hits)
```

This uses the PubChem PUG REST SMILES identity route. A new search sends
the SMILES to PubChem as a URL query. Do not send confidential inputs.
Only bounded conventional SMILES (up to 256 characters) are supported.
Omit names, atom maps, query atoms and extended SMILES annotations.
RDKit compares the sanitised canonical isomeric SMILES of each returned
record with the query. A different structure, including altered stereo,
is rejected. Standardisation at the provider may therefore prevent some
lookups. The search does not expand tautomers or perform similarity or
substructure matching. In the live check, `CCO` returned ethanol (702)
and `c1ccccc1` benzene (241). Name and formula lookup still work without
RDKit.

## Search by elemental composition

Run `python -m pip install '.[rdkit]'` in the checkout to enable drawings.
A search sends its query and a batch of public identifiers to PubChem on
a cache miss. Keep confidential structures offline.

```bash
kidepolku search --formula C8H10 --html isomers.html
kidepolku search --formula C8H10N4O2 --page 2 --page-size 10 --html next.html
```

```python
from kidepolku import Ligand

hits = Ligand.search(formula="C8H10")
print(hits)
hits.save_html("review.html")
```

PubChem PUG REST [fastformula](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastformula/C8H10/cids/JSON)
returns a CID list. Kidepolku checks each displayed record's elemental
composition. The query accepts case-sensitive symbols and positive integer
counts up to 99,999 per element, each symbol once, up to 100 characters.
It accepts subscript digits and normalises to Hill order. `CO` and `Co`
are distinct. Use `C2H6O` for composition instead of condensed `CH3CH2OH`.
Charge suffixes, isotope labels, dots, parentheses and wildcard queries
are unsupported as input. Specify either a name or a formula. The
`--exact` option applies only to names.

The results can include ions, isotope labels and disconnected structures.
For example, the H2O page included ordinary water (962), heavy water
(24602) and an ion (171528). A zero net charge can include charged sites.
Filters operate on this page only. The isotope badge checks bracketed
mass numbers in the reported SMILES. Missing annotations cannot certify
an isotopic or stereochemical assignment.

| Formula | Public CIDs in our snapshot | Examples from the first ten |
| --- | ---: | --- |
| C8H10 | 1,044 | ortho-, meta-, para-xylene and ethylbenzene |
| C8H10N4O2 | 2,241 | caffeine (2519), enprofylline (1676), isocaffeine (1326) |
| C2H6O | 77 | ethanol (702) and dimethyl ether (8254) |
| H2O | 23 | water and isotope-labelled records |

These counts describe public records at retrieval. They can change and
do not count unique isomers or guarantee a viable simulation.

## Choose a drawing and reuse the exact record

1. Open the saved file in a browser. Choose **Choose structure** on the
   intended card. Use **Clear** to undo. Filtering a selection out clears it.
2. Select **Save selection**. Move the JSON into the working directory.
   Retain the original local search cache.
3. Select **Python** to review code for that CID. The menu shows examples
   for xTB, CP2K, PySCF, NWChem, OpenMM, GROMACS,
   [Psi4, DFTB+ and Quantum ESPRESSO](NATIVE_SINGLE_POINTS.md) and the
   [tblite, MOPAC and experimental ORCA profiles](MOLECULAR_ENGINES.md)
   on neutral, connected
   records without a detected isotope label. Other cards offer identity
   review. Check the charge, spin, geometry, model and installed tools
   separately. Example run lines are commented out.
4. For the meta isomer, the reading step is

```python
from kidepolku import Ligand

compound = Ligand.from_selection("kidepolku-7929.json")
print(compound.cid, compound.formula, compound.smiles)
```

The reader is offline. If you specified `--cache-dir cache`, pass
`cache_dir="cache"` here too. The JSON is data, never a program.
The reader compares the mode, query, page, CID, names, charge, formula,
SMILES, InChIKey and SHA-256 values with both cached responses. This
checks consistency with a trusted local cache. It does not authenticate
the person who saved the selection. Keep the explicit CID confirmation
when preparing any run.

```bash
python examples/solute_in_water.py --selection kidepolku-2519.json
python examples/solute_in_water.py --selection kidepolku-2519.json --confirm-cid 2519 --engine OpenMM
```

The second command starts a calculation and needs the [solution dependencies](SOLUTION.md).
A new search also accepts `python examples/solute_in_water.py --formula C8H10`.

## Inspect a page by name

From a checkout, install the core with `python -m pip install .`. For
local 2D structure drawings install `python -m pip install '.[rdkit]'`.

```bash
kidepolku search caffeine --details --html caffeine.html
kidepolku search caffeine --page 2
kidepolku search caffeine --exact
kidepolku search xylene --html xylene.html
kidepolku search xylene --offline --details
```

Open the saved HTML locally. Type `C8H10` in the xylene sheet to narrow
the current page. The filter searches names, identifiers and structure
text by substring. Use the separate formula command above for a database query. A checkbox
can hide entries without a SMILES or with a dot in the SMILES. A dot
signals disconnected components. It does not specify their chemical role.
Links to PubChem open only when followed. The file embeds the depictions
when RDKit can draw them, makes no automatic network calls and refuses
to overwrite an existing file. Missing fields are labelled unavailable.
The 2D layout does not supply a 3D conformer.

Default word search uses PubChem PUG REST `name_type=word`. Complete name
or synonym search uses `--exact` or `exact=True` (`name_type=complete`).
It can return no record even when related compounds exist. Both modes
accept a short ASCII name including spaces, hyphens, commas, parentheses,
brackets or plus signs. Use `Ligand.from_pubchem(2519)` for a known CID.
The older single-record lookup has a separate cache and still refuses
multiple records. The water example offers `--single-record` for that route.

Every cache miss sends the query or selected batch of CIDs to PubChem.
Do not send confidential compound names. One search uses the list of CIDs
and a batch of properties. Pages start at 1, default to 10 records and
allow up to 25 (`--page-size`). PubChem defines page membership. Exact
title matches move to the front of that page. This is a display order,
never a suggested identity. Totals refer to the search snapshot, including
mixtures and records unsuitable for simulation. They can change over time.
After a successful CID lookup, a short service pause of up to five seconds
is honoured before requesting properties. Studio can count down longer
pauses of up to a minute and continue an unsent request. Changing the
query or choosing **Examples** cancels the pending continuation. HTTP
429 and 503 require an explicit retry after the indicated wait. The
valid CID list stays cached. Use the same query, case, mode, page, page size and cache directory
with `offline=True` or `--offline`. A new cache directory starts a fresh
search.

## Carry one decision into a calculation

```python
from kidepolku import Ligand, XTB

hits = Ligand.search("xylene")
print(hits)
for hit in hits.matches:
    print(hit.cid, hit.iupac_name, hit.formula, hit.charge, hit.inchikey, hit.url)

# Only after inspecting this page and deciding on the para isomer.
compound = hits.choose(cid=7809)
study = compound.quantum(
    confirm_cid=7809, method="GFN2-xTB", charge=0, multiplicity=1, seed=42
)
result = study.optimize(backend=XTB())
print(result.energy)
```

The last step needs [xTB](XTB.md). Use the same selected ligand for
[`dissolve`](SOLUTION.md). The choice must be a CID displayed on this
page. Kidepolku rechecks both response hashes, their URLs, ordered
membership and the chosen identity before embedding. The preparation
record contains the property page SHA-256 and the nested `search_choice`
with query, mode, page, total, index SHA-256, retrieval time, title, IUPAC
name and InChIKey. The explicit CID is checked again. RDKit compares
formula, charge and, when supplied, the structure's standard InChIKey.
The simulation profiles still reject disconnected molecules, unresolved
stereochemistry and unsupported elements. Review protonation, tautomers,
stereochemistry and intended solution conditions yourself. Standard InChI
can group some tautomers. No protein binding or pH prediction is made.

## Local verification

In one snapshot, the word caffeine returned 239 CIDs. The first provider
record was a combination product. Complete name search returned only
[CID 2519](https://pubchem.ncbi.nlm.nih.gov/compound/2519),
1,3,7-trimethylpurine-2,6-dione, C8H10N4O2.
The word xylene returned 1,087 records. Three distinct C8H10 records were
on the first page. These are the IUPAC field values reported by PubChem.

| CID | Title | IUPAC name | InChIKey | Optimised energy (kJ/mol) |
| ---: | --- | --- | --- | ---: |
| [7237](https://pubchem.ncbi.nlm.nih.gov/compound/7237) | O-Xylene | 1,2-xylene | CTQNGGLPUBDAKN-UHFFFAOYSA-N | −58340.730 |
| [7929](https://pubchem.ncbi.nlm.nih.gov/compound/7929) | M-Xylene | 1,3-xylene | IVSZLXZYQVIEFR-UHFFFAOYSA-N | −58341.406 |
| [7809](https://pubchem.ncbi.nlm.nih.gov/compound/7809) | P-Xylene | 1,4-xylene | URLKBWYHVLBVBO-UHFFFAOYSA-N | −58341.093 |

Each run used a separate seeded 18-atom geometry, neutral singlet,
RDKit ETKDGv3 seed 42, GFN2-xTB 6.7.1 and a fresh energy and gradient at
the optimised isolated geometry. These small differences illustrate that
the graphs reached the engine separately. They do not establish an
experimental stability ranking, a global minimum or a free energy.

[PubChem PUG REST reference](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) ·
[Kim et al., 2018](https://doi.org/10.1093/nar/gky294) ·
[PubChem data sources](https://pubchem.ncbi.nlm.nih.gov/sources/)
