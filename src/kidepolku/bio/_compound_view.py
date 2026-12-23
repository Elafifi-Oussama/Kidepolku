"""A self-contained PubChem review sheet with optional local structure depictions."""

from __future__ import annotations

import json
import re
from base64 import b64encode
from hashlib import sha256
from html import escape
from importlib import import_module
from typing import TYPE_CHECKING

from .search import _receipt

if TYPE_CHECKING:
    from .search import CompoundMatch, CompoundSearch

_CSS = """
*{box-sizing:border-box}
[hidden]{display:none!important}
body{margin:0;background:#f2f6f7;color:#102f40;font:16px/1.5 system-ui,sans-serif;overflow-wrap:anywhere}
main{width:min(1200px,93%);margin:auto;padding-bottom:2rem}
header{padding:1.55rem 0 0}
nav,.row,aside,form{display:flex;align-items:center;gap:.8rem;flex-wrap:wrap}
nav,.row{justify-content:space-between}
nav{border-bottom:1px solid #cddce0;padding-bottom:1.15rem;font-size:.95rem;color:#425969}
nav b{display:flex;align-items:center;gap:.6rem;font-size:1.2rem;color:#102f40;letter-spacing:-.04em}
nav svg{width:32px}
.row svg{width:.82rem;height:.82rem;margin-left:.16rem;vertical-align:baseline}
h1{font-size:clamp(2rem,4vw,2.85rem);line-height:1.2;margin:.2rem 0;letter-spacing:-.035em}
p{margin:.5rem 0;color:#3b5363}
form{margin:1.25rem 0;gap:1.2rem}
input[type=search]{width:min(100%,24rem);padding:.65rem .85rem;border:1px solid #94acb6;border-radius:.55rem;font:inherit}
input[type=checkbox]{accent-color:#08786d;width:1rem;height:1rem;vertical-align:-2px}
output{margin-left:auto;font-weight:600}
aside{position:sticky;top:0;z-index:1;background:#103546;color:#fff;padding:.85rem 1.15rem;border-radius:.7rem;box-shadow:0 6px 12px #163c4d12}
#choice{min-width:0;flex:1 1 12rem;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
dialog{width:min(92vw,43rem);border:0;border-radius:1rem;padding:1.5rem;color:#103546}
dialog::backdrop{background:#0b283cb3}
dialog select{width:100%;margin:.5rem 0;padding:.6rem;font:inherit;background:white;color:#103546;border-radius:.45rem}
pre{font: .85rem/1.6 monospace;white-space:pre-wrap;overflow-wrap:anywhere;user-select:all;color:#f1faf9;background:#103546;border-radius:.6rem;padding:1rem}
#code{background:#255366}
#clear{background:none;border:none;text-decoration:underline;color:white}
button{color:#fff;background:#006860;font:inherit;font-weight:650;cursor:pointer;border:none;padding:.68rem .9rem;border-radius:.5rem}
button:hover{background:#00514b}
#save{background:#a5edde;color:#103546}
#save:hover{background:#c9fff5}
section{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,325px),1fr));gap:1rem;margin-top:1.2rem}
article{min-width:0;background:white;border-radius:.9rem;border:1px solid #cddce0;padding:1.2rem;display:flex;flex-direction:column;box-shadow:0 3px 6px #163c4d05}
article.active{outline:2px solid #008b7b;outline-offset:-2px}
article.active button{background:#d6f5ef;color:#11463e}
article button{margin-top:1rem}
h2{font-size:1.22rem;line-height:1.3;margin:.85rem 0 .25rem;letter-spacing:-.02em}
a,summary{color:#006860;font-weight:650;cursor:pointer}
a{text-underline-offset:.2em}
.row span{background:#edf4f6;padding:.25rem .55rem;border-radius:.4rem;font-size:.85rem}
:focus-visible{outline:3px solid #5071ef;outline-offset:3px}
img{display:block;width:100%;height:160px;object-fit:contain}
strong{display:block;color:#894907;margin:.5rem 0}
dl{margin:.2rem 0 1rem;border-top:1px solid #dfe9eb}
dt,small{display:block;font-size:.73rem;letter-spacing:.1em;font-weight:700;color:#09675e;text-transform:uppercase;margin-top:.85rem}
small{margin-top:1.5rem}
dd{margin:0}code{font-size:.87rem}
details{margin-top:auto;font-size:.92rem}
footer{padding-top:2rem;font-size:.85rem;color:#3b5363}
@media(max-width:620px){form,aside{gap:.5rem}#choice{flex-basis:100%}aside{padding:.75rem;gap:.45rem}button{font-size:.9rem}aside button{padding:.61rem .45rem}nav{gap:.4rem}}
@media print{form,aside,button{display:none}article{break-inside:avoid}}
"""
_JS = """
const filter = document.querySelector('input[type=search]');
const single = document.getElementById('single');
const neutral = document.getElementById('neutral');
const cards = Array.from(document.querySelectorAll('article'));
const choice = document.getElementById('choice');
const save = document.getElementById('save');
const clear = document.getElementById('clear');
const dialog = document.querySelector('dialog');
const mode = document.querySelector('select');
let selected = null;
function preview() {
  if (!selected) return;
  const source = mode.selectedOptions[0].dataset.example;
  document.querySelector('pre').textContent = source.replaceAll('CID_NUMBER',String(selected.cid));
}
mode.addEventListener('change', preview);
document.getElementById('code').addEventListener('click', () => {
  mode.selectedIndex = 0;
  mode.disabled = !cards.some(c => c.classList.contains('active') && c.dataset.example === 'yes');
  document.getElementById('scope').hidden = !mode.disabled;
  document.getElementById('identity').textContent = choice.textContent;
  preview();
  dialog.showModal();
});
document.getElementById('close').addEventListener('click', () => dialog.close());
function choose(card) {
  selected = card ? JSON.parse(card.dataset.record) : null;
  for (const item of cards) {
    const active = item === card;
    item.classList.toggle('active', active);
    const button = item.querySelector('button');
    button.setAttribute('aria-pressed',String(active));
    button.textContent = active ? '✓ Selected' : 'Choose structure';
  }
  document.getElementById('code').hidden = save.hidden = clear.hidden = !selected;
  choice.textContent = selected ?
    'CID ' + selected.cid + '  ·  ' + (selected.title || selected.iupac || selected.formula) :
    'Choose a structure to save its identity for Kidepolku.';
  choice.title = choice.textContent;
  document.getElementById('use').textContent = selected ?
    'compound = Ligand.from_selection("kidepolku-' + selected.cid + '.json")' :
    'compound = Ligand.from_selection("kidepolku-CID.json")';
}
for (const card of cards) {
  card.querySelector('button').addEventListener('click', () => choose(card));
}
clear.addEventListener('click', () => choose(null));
save.addEventListener('click', () => {
  if (!selected) return;
  const file = new Blob([JSON.stringify(selected,null,2)], {type:'application/json'});
  const link = document.createElement('a');
  link.href = URL.createObjectURL(file);
  link.download = 'kidepolku-' + selected.cid + '.json';
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 30000);
});
function update() {
  const words = filter.value.trim().toLowerCase().split(/\\s+/);
  let count = 0;
  for (const card of cards) {
    const text = card.textContent.toLowerCase();
    card.hidden = (neutral.checked && card.dataset.neutral !== 'yes') ||
                  (single.checked && card.dataset.single !== 'yes') ||
                  !words.every(term => text.includes(term));
    if (!card.hidden) count++;
  }
  if (cards.some(card => card.hidden && card.classList.contains('active'))) choose(null);
  document.getElementById('empty').hidden = count !== 0;
  document.querySelector('output').textContent = count + ' of ' + cards.length + ' shown';
}
document.querySelector('form').addEventListener('submit', event => event.preventDefault());
filter.addEventListener('input',update);
single.addEventListener('change',update);
neutral.addEventListener('change',update);
update();
"""


def _structure(hit: CompoundMatch, *, thumbnail: bool = False) -> str:
    """Embed a drawing as an image, keeping untrusted record text outside SVG markup."""
    if not hit.smiles or len(hit.smiles) > 1024:
        return ""
    try:
        chem = import_module("rdkit.Chem")
        draw = import_module("rdkit.Chem.Draw.rdMolDraw2D")
        params = chem.SmilesParserParams()
        params.parseName = False
        params.allowCXSMILES = False
        mol = chem.MolFromSmiles(hit.smiles, params)
        if mol is None or mol.GetNumAtoms() > 128:
            return ""
        canvas = draw.MolDraw2DSVG(220, 180) if thumbnail else draw.MolDraw2DSVG(500, 250)
        if thumbnail:
            canvas.drawOptions().bondLineWidth = 3.5
        draw.PrepareAndDrawMolecule(canvas, mol)
        canvas.FinishDrawing()
        svg = b64encode(canvas.GetDrawingText().encode()).decode("ascii")
    except (ImportError, ValueError, RuntimeError):
        return ""
    return (
        f'<img alt="2D structure of CID {hit.cid}" src="data:image/svg+xml;base64,{svg}">'
    )


def _card(page: CompoundSearch, hit: CompoundMatch) -> str:
    multi = bool(hit.smiles and "." in hit.smiles)
    single = "yes" if hit.smiles and not multi else "no"
    depiction = _structure(hit) or "<p>Drawing unavailable. Review the PubChem record.</p>"
    warning = "<strong>Multiple components</strong>" if multi else ""
    isotope = re.search(r"\[[0-9]+[A-Za-z]", hit.smiles or "")
    if isotope:
        warning += "<strong>Isotope label in SMILES</strong>"
    neutral = "yes" if hit.charge.value == 0 else "no"
    example = "yes" if single == neutral == "yes" and not isotope else "no"
    record = escape(json.dumps(_receipt(page, hit), allow_nan=False))
    return f"""<article data-single="{single}" data-example="{example}" data-neutral="{neutral}" data-record="{record}">
<div class="row"><a href="{hit.url}" rel="noreferrer" target="_blank">CID {hit.cid} <svg viewBox="0 0 16 16" aria-hidden="true">
<path d="M3 13 13 3M5 3H13V11" stroke="currentColor" fill="none" stroke-width="2"/></svg></a>
<span>{escape(hit.formula)} · {hit.charge}</span></div>
<h2>{escape(hit.title or "Title unavailable")}</h2>{warning}
{depiction}
<dl><dt>IUPAC name</dt><dd>{escape(hit.iupac_name or "Unavailable")}</dd>
<dt>InChIKey</dt><dd><code>{escape(hit.inchikey or "Unavailable")}</code></dd></dl>
<details><summary>SMILES and selection</summary>
<code>{escape(hit.smiles or "Unavailable")}</code>
<p><code>hits.choose(cid={hit.cid})</code></p></details>
<button aria-pressed="false" aria-label="Choose structure CID {hit.cid}">Choose structure</button></article>"""


def _examples() -> str:
    """Fixed preview templates. The only substitution is the checked integer CID."""
    identity = (
        "from kidepolku import Ligand\n"
        'compound = Ligand.from_selection("kidepolku-CID_NUMBER.json")\n'
    )
    examples = {"Review identity": "print(compound.cid, compound.formula, compound.smiles)"}
    for engine, method, basis in (
        ("XTB", "GFN2-xTB", None),
        ("TBLite", "GFN1-xTB", None),
        ("TBLite", "GFN2-xTB", None),
        ("MOPAC", "PM7", None),
        ("ORCA", "RHF", "STO-3G"),
        ("Psi4", "RHF", "STO-3G"),
        ("DFTBPlus", "SCC-DFTB", None),
        ("QuantumEspresso", "PBE", "PW-PAW-50RY"),
        ("CP2K", "PBE", "DZVP-MOLOPT-GTH"),
        ("PySCF", "RHF", "STO-3G"),
        ("NWChem", "RHF", "STO-3G"),
    ):
        model = f'method="{method}"'
        if basis:
            model += f', basis="{basis}"'
        label = (
            "heat of formation and forces"
            if engine == "MOPAC"
            else "isolated energy and forces"
        )
        status = " (experimental)" if engine == "ORCA" else ""
        examples[f"{engine}{status} · {method} · {label}"] = (
            f"from kidepolku import {engine}\n"
            "study = compound.quantum(\n"
            "    confirm_cid=CID_NUMBER, seed=42,\n"
            f"    {model},\n"
            "    charge=0, multiplicity=1,\n"
            ")\n"
            f"engine = {engine}()\n"
            "print(study.translate(backend=engine))\n"
            "# result = study.run(backend=engine)\n"
            "# print(result.energy_kind, result.energy)"
        )
    for engine in ("OpenMM", "GROMACS"):
        examples[f"{engine} · one solute in water"] = (
            f"from kidepolku import {engine}, K, fs, g_per_cm3, mol_per_liter, ps\n"
            "solution = compound.dissolve(\n"
            '    confirm_cid=CID_NUMBER, solvent="water", seed=42,\n'
            '    charges="Gasteiger", density=1 * g_per_cm3,\n'
            "    concentration=0.1 * mol_per_liter,\n"
            ")\n"
            "print(solution.side)\n"
            "# run = solution.simulate(\n"
            "#     temperature=300 * K, duration=5 * ps,\n"
            f"#     sample_every=50 * fs, backend={engine}(),\n"
            "# )"
        )
    return "".join(
        f'<option data-example="{escape(identity + snippet)}">{title}</option>'
        for title, snippet in examples.items()
    )


def render(page: CompoundSearch) -> str:
    """Review candidates without contacting a server or executing a simulation."""
    digest = b64encode(sha256(_JS.encode()).digest()).decode("ascii")
    title = escape(page.query)
    mode = page.mode.capitalize()
    heading = (
        title.translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))
        if page.by_formula
        else title
    )
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; script-src 'sha256-{digest}'; form-action 'none'">
<title>{title} · Kidepolku</title><style>{_CSS}</style></head>
<body><main><header><nav><b><svg viewBox="0 0 32 36" aria-hidden="true">
<path fill="#00756d" d="M16 0 32 9 32 27 16 36 0 27 0 9Z"/>
<path fill="none" stroke="#dcfff8" stroke-width="2.4" d="M10 8V28M10 19 23 10M15 16 23 26"/></svg>
Kidepolku</b>PubChem · Compound explorer</nav>
<small>{mode} search</small>
<div class="row"><h1>{heading}</h1><p>{page.total:,} PubChem CIDs · Page {page.page} of {page.pages}</p></div>
<p>Check the structure, charge and stereochemistry. A formula can also match isotopes and ions.</p></header>
<form><input aria-label="Filter this page" placeholder="Filter by name, formula, CID or key" type="search">
<label><input id="single" type="checkbox"> Single component only</label>
<label><input id="neutral" type="checkbox"> Net charge zero</label>
<output aria-live="polite"></output></form>
<aside><span id="choice" role="status">Choose a structure to save its identity for Kidepolku.</span>
<button id="clear" hidden>Clear</button><button id="code" hidden>Python</button>
<button id="save" hidden>Save selection ↓</button></aside>
<dialog aria-labelledby="identity">
<div class="row"><small>Use in Python</small><button id="close">Close</button></div>
<h2 id="identity"></h2>
<p>Save the selection first. Read the JSON with the original cache.
If you chose a cache folder, add the same <code>cache_dir=...</code> to the call.</p>
<label>Example to review<select>{_examples()}</select></label>
<p id="scope" hidden>Only identity review is shown for ions, multiple components, labelled isotopes or missing SMILES.</p>
<pre></pre>
<p>Examples assume a neutral closed-shell molecule. Check the chemistry, model and installed tools.
A preview does not validate engine compatibility. Run lines are commented out.</p>
</dialog>
<p id="empty" hidden>No matches on this page. Change the filter or request another page.</p>
<section>{"".join(_card(page, hit) for hit in page.matches)}</section>
<details><summary>How to use a saved selection</summary>
<p>Save the JSON file next to your script. Use the same local cache that created this page.</p>
<code>from kidepolku import Ligand<br><span id="use">compound = Ligand.from_selection("kidepolku-CID.json")</span></code>
<p>Replace CID with your chosen number. Review your model before starting any calculation.</p></details>
<footer>Source · {escape(page.records.citation)}<br>
Index retrieved {escape(page.index.fetched_at)} · Properties retrieved {escape(page.records.fetched_at)}
<br>Local 2D depictions from SMILES when RDKit is available. Review the linked CID before use.
<br>Index SHA-256 <code>{page.index.sha256}</code>
<br>Page SHA-256 <code>{page.records.sha256}</code></footer>
</main><script>{_JS}</script></body></html>"""
