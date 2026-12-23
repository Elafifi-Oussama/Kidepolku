"""A self-contained PubChem review sheet with optional local structure depictions."""

from __future__ import annotations

from base64 import b64encode
from hashlib import sha256
from html import escape
from importlib import import_module
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .search import CompoundMatch, CompoundSearch

_CSS = """
*{box-sizing:border-box}
body{margin:0;background:#f2f6f7;color:#132e40;font:16px/1.5 system-ui,sans-serif}
main{width:min(1200px,93%);margin:auto;padding:2rem 0}
header{border-top:4px solid #08786d;padding:1.2rem 0 .4rem}
small,dt,header b{font-size:.77rem;letter-spacing:.09em;font-weight:700;color:#09675e;text-transform:uppercase}
h1{font-size:clamp(2rem,4vw,3rem);line-height:1.2;margin:.6rem 0}
p{margin:.5rem 0;color:#3b5363}
form{display:flex;flex-wrap:wrap;gap:1rem;align-items:center;margin:1.3rem 0}
input[type=search]{width:min(100%,26rem);padding:.7rem;border:1px solid #70919b;border-radius:.5rem;font:inherit}
input[type=checkbox]{accent-color:#08786d;width:1rem;height:1rem}
output{margin-left:auto;font-weight:600}
section{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,325px),1fr));gap:1rem}
article{min-width:0;background:white;border-radius:1rem;border:1px solid #cddce0;padding:1.25rem}
h1,article,footer{overflow-wrap:anywhere}
h2{font-size:1.18rem;line-height:1.3;margin:.5rem 0}
a,summary{color:#006860;font-weight:650;cursor:pointer}
a:focus-visible,summary:focus-visible,input:focus-visible{outline:3px solid #265ac5;outline-offset:3px}
img{display:block;width:100%;height:174px;object-fit:contain}
strong{display:block;color:#894907;margin:.5rem 0}
dt{margin-top:.8rem}dd{margin:0}code{font-size:.88rem}
footer{padding-top:2rem;font-size:.85rem;color:#3b5363}
@media print{form{display:none}article{break-inside:avoid}}
"""
_JS = """
const filter = document.querySelector('input[type=search]');
const single = document.querySelector('input[type=checkbox]');
const cards = Array.from(document.querySelectorAll('article'));
function update() {
  const words = filter.value.trim().toLowerCase().split(/\\s+/);
  let count = 0;
  for (const card of cards) {
    const text = card.textContent.toLowerCase();
    card.hidden = (single.checked && card.dataset.single !== 'yes') ||
                  !words.every(term => text.includes(term));
    if (!card.hidden) count++;
  }
  document.querySelector('output').textContent = count + ' of ' + cards.length + ' shown';
}
document.querySelector('form').addEventListener('submit', event => event.preventDefault());
filter.addEventListener('input',update);
single.addEventListener('change',update);
update();
"""


def _structure(hit: CompoundMatch) -> str:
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
        canvas = draw.MolDraw2DSVG(500, 250)
        draw.PrepareAndDrawMolecule(canvas, mol)
        canvas.FinishDrawing()
        svg = b64encode(canvas.GetDrawingText().encode()).decode("ascii")
    except (ImportError, ValueError, RuntimeError):
        return ""
    return (
        f'<img alt="2D structure of CID {hit.cid}" src="data:image/svg+xml;base64,{svg}">'
    )


def _card(hit: CompoundMatch) -> str:
    multi = bool(hit.smiles and "." in hit.smiles)
    single = "yes" if hit.smiles and not multi else "no"
    depiction = _structure(hit) or "<p>Drawing unavailable. Review the PubChem record.</p>"
    warning = "<strong>Multiple components</strong>" if multi else ""
    return f"""<article data-single="{single}">
<a href="{hit.url}" rel="noreferrer">CID {hit.cid}</a>
<h2>{escape(hit.title or "Title unavailable")}</h2>
<p>{escape(hit.formula)} · Formal charge {hit.charge}</p>{warning}
{depiction}
<dl><dt>IUPAC name</dt><dd>{escape(hit.iupac_name or "Unavailable")}</dd>
<dt>InChIKey</dt><dd><code>{escape(hit.inchikey or "Unavailable")}</code></dd></dl>
<details><summary>SMILES and selection</summary>
<code>{escape(hit.smiles or "Unavailable")}</code>
<p><code>hits.choose(cid={hit.cid})</code></p></details></article>"""


def render(page: CompoundSearch) -> str:
    """Review candidates without contacting a server or executing a simulation."""
    digest = b64encode(sha256(_JS.encode()).digest()).decode("ascii")
    title = escape(page.query)
    mode = "Complete name" if page.exact else "Word"
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; script-src 'sha256-{digest}'; form-action 'none'">
<title>{title} · Kidepolku</title><style>{_CSS}</style></head>
<body><main><header><b>Kidepolku · Compound review</b>
<h1>{title}</h1><p>{mode} search · {page.total:,} PubChem CIDs · Page {page.page} of {page.pages}</p>
<p>Check the structure, charge and stereochemistry before choosing a CID.
A shared formula can describe different molecules.</p></header>
<form><input aria-label="Filter this page" placeholder="Filter by name, formula, CID or key" type="search">
<label><input type="checkbox"> Single component only</label>
<output aria-live="polite"></output></form>
<section>{"".join(_card(hit) for hit in page.matches)}</section>
<footer>Source · {escape(page.records.citation)}<br>
Index retrieved {escape(page.index.fetched_at)} · Properties retrieved {escape(page.records.fetched_at)}
<br>Local 2D depictions from SMILES when RDKit is available. Review the linked CID before use.
<br>Index SHA-256 <code>{page.index.sha256}</code>
<br>Page SHA-256 <code>{page.records.sha256}</code></footer>
</main><script>{_JS}</script></body></html>"""
