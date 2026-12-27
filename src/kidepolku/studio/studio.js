"use strict";
const $ = (id) => document.getElementById(id);
const paths = {
  layers: "M12 2 2 7l10 5 10-5zM2 12l10 5 10-5M2 17l10 5 10-5",
  down: "m6 9 6 6 6-6",
  protein: "M3 15c2-13 9 3 12-9 2-7 11 2 3 5C5 15 11 22 17 20 24 18 2 5 3 15Z",
  chain:
    "M6 17 10 8l5 8 4-10M6 17a2 2 0 1 1-4 0 2 2 0 1 1 4 0M12 6a2 2 0 1 1-4 0 2 2 0 1 1 4 0M17 18a2 2 0 1 1-4 0 2 2 0 1 1 4 0M22 4a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
  atom: "M12 12h.01M19 5C10-4-4 10 5 19S28 14 19 5ZM5 5c-5 5 9 19 14 14S10 0 5 5ZM5 19C0 14 14 0 19 5S10 24 5 19Z",
  pulse: "M2 12h4l3-8 5 16 3-8h5",
  folder: "M3 6a2 2 0 0 1 2-2h5l2 3h7a2 2 0 0 1 2 2v9a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2ZM3 10h18",
  school: "M2 9l10-5 10 5-10 5-10-5Zm4 2v6q6 5 12 0v-6m4-2v7",
  book: "M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5q-5-2-10 1v14",
  cube: "M12 2 3 7v10l9 5 9-5V7ZM3 7l9 5 9-5M12 12v10",
  chart: "M3 3v18h18M8 16v-5m5 5V6m5 10V9",
  help: "M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M9 9a3 3 0 1 1 5 2c-2 1-2 2-2 3m0 3h.01",
  info: "M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M12 11v6m0-10h.01",
  hex: "M12 2 3 7v10l9 5 9-5V7ZM7 9v6m5 3 5-3m0-6-5-3",
  search: "M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0m-2 5 6 6",
  arrow: "M4 12h16m-7-7 7 7-7 7",
  left: "M15 5l-7 7 7 7",
  right: "M9 5l7 7-7 7",
  db: "M3 6c0-5 18-5 18 0S3 11 3 6v12c0 5 18 5 18 0V6M3 12c0 5 18 5 18 0",
  plus: "M12 5v14M5 12h14",
  minus: "M5 12h14",
  fit: "M9 4H4v5m11-5h5v5M4 15v5h5m6 0h5v-5",
  tag: "M3 3h9l10 10-9 9L3 12ZM8 8h.01",
  move: "M12 2v20M2 12h20M9 5l3-3 3 3m-6 14 3 3 3-3M5 9l-3 3 3 3m14-6 3 3-3 3",
  target: "M20 12a8 8 0 1 1-16 0 8 8 0 1 1 16 0M12 2v5m0 10v5M2 12h5m10 0h5M12 12h.01",
  list: "M4 5h.01M4 12h.01M4 19h.01M9 5h12M9 12h12M9 19h12",
  sliders: "M3 6h4m4 0h10M3 12h10m4 0h4M3 18h4m4 0h10M7 4h4v4H7ZM13 10h4v4h-4ZM7 16h4v4H7Z",
  monitor: "M2 4h20v13H2ZM12 17v4M8 21h8",
  code: "M8 6 2 12l6 6m8-12 6 6-6 6M14 4l-4 16",
  close: "M6 6l12 12M6 18 18 6",
  check: "M4 12l5 5L20 6",
};
function icon(node) {
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  const path = document.createElementNS(svg.namespaceURI, "path");
  for (const [key, value] of Object.entries({
    viewBox: "0 0 24 24",
    stroke: "currentColor",
    fill: "none",
    "stroke-width": 1.8,
    "stroke-linecap": "round",
    "stroke-linejoin": "round",
    "aria-hidden": "true",
  }))
    svg.setAttribute(key, value);
  path.setAttribute("d", paths[node.dataset.i]);
  svg.append(path);
  node.replaceChildren(svg);
}
document.querySelectorAll("i[data-i]").forEach(icon);
function node(tag, text = "", cls = "") {
  const n = document.createElement(tag);
  n.textContent = text;
  n.className = cls;
  return n;
}
function btn(text, fn, cls = "light") {
  const b = node("button", text, cls);
  b.type = "button";
  b.onclick = fn;
  return b;
}
function facts(rows) {
  const box = node("dl");
  for (const [k, v] of rows) {
    const row = node("div");
    row.append(node("dt", k), node("dd", v ?? "Unavailable"));
    box.append(row);
  }
  return box;
}
function fold(title, content) {
  const section = node("details");
  section.append(node("summary", title), node("pre", content));
  return section;
}
function download(name, data) {
  const blob = new Blob([typeof data === "string" ? data : JSON.stringify(data, null, 2)], {
    type: /\.(gro|mdp|top|lammps|data|study)$/.test(name) ? "text/plain;charset=utf-8" : name.endsWith(".html")
      ? "text/html;charset=utf-8"
      : name.endsWith(".sdf")
        ? "chemical/x-mdl-sdfile"
        : name.endsWith(".xyz") || name.endsWith(".fasta")
          ? "text/plain"
          : name.endsWith(".pdb")
            ? "chemical/x-pdb"
            : name.endsWith(".json")
              ? "application/json"
              : "text/csv",
  });
  const link = node("a");
  link.href = URL.createObjectURL(blob);
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 20000);
}
const token = location.hash.slice(1);
const demo = window.studioPreview;
let catalog,
  rows = [],
  active,
  geometry,
  searchMode = "name",
  lastQuery,
  viewSequence = 0,
  searchSequence = 0,
  busy = false;
let jobs = [],
  visibleJob;
const names = {
  XTB: "xTB",
  Psi4: "Psi4",
  QuantumEspresso: "Quantum ESPRESSO",
  DFTBPlus: "DFTB+",
  TBLite: "tblite",
  MOPAC: "MOPAC",
  ORCA: "ORCA 6 · experimental",
  PySCF: "PySCF",
  CP2K: "CP2K",
  NWChem: "NWChem",
  OpenMM: "OpenMM",
  GROMACS: "GROMACS",
};
const kinds = {
  point: "Single-point energy",
  optimize: "Geometry optimization",
  frequencies: "Optimize + frequencies",
  infrared: "Optimize + IR spectrum",
  water: "Dynamics in water",
};
const fmt = (x) => Number(x).toLocaleString("en-US", { maximumFractionDigits: 6 });
const formula = (x) => x.replace(/[0-9]/g, (s) => "₀₁₂₃₄₅₆₇₈₉"[s]);
async function api(action, payload = {}) {
  if (demo) {
    if (action === "init") return demo.init;
    if (action === "view" && payload.seed === 42) return demo.views[payload.key];
    if (action === "search") {
      const query = payload.query.toLowerCase();
      const found = catalog.samples.filter((x) =>
        payload.mode === "formula"
          ? x.formula === payload.query
          : payload.mode === "smiles"
            ? x.smiles === payload.query
            : payload.mode === "exact"
              ? x.title.toLowerCase() === query
              : (x.title + " " + x.iupac).toLowerCase().includes(query),
      );
      return { rows: found, total: found.length, page: 1, pages: 1 };
    }
    throw Error("Run kidepolku studio locally to prepare new calculations.");
  }
  const r = await fetch("/api/" + action, {
    method: "POST",
    headers: { "Content-Type": "application/json", "X-Studio-Token": token },
    body: JSON.stringify(payload),
  });
  const data = await r.json();
  if (!r.ok) throw Error(data.error || "Studio connection failed. Check the terminal.");
  return data;
}
function pane(which) {
  document.querySelector("main").dataset.pane = which;
  for (const b of document.querySelectorAll(".mobile button"))
    b.classList.toggle("current", b.dataset.pane === which);
  view.draw();
}
let disposeMotion = null;
function modal(title, ...items) {
  disposeMotion?.();
  disposeMotion = null;
  visibleJob = null;
  $("modalTitle").textContent = title;
  $("body").replaceChildren(...items);
  $("modal").showModal();
  $("modal").scrollTop = 0;
}
function failure(e) {
  return node("div", e.message, "error");
}
$("close").onclick = () => $("modal").close();
$("modal").onclose = () => {
  disposeMotion?.();
  disposeMotion = null;
  visibleJob = null;
};
$("analyze").onclick = StudioAnalysis.open;
$("projects").onclick = () => ProjectsUI.open();
$("learn").onclick = Learning.open;
$("classroom").onclick = ClassroomUI.open;
$("work").onclick = () => pane("view");
document
  .querySelectorAll(".mobile button")
  .forEach((b) => (b.onclick = () => pane(b.dataset.pane)));
// The short way first. The older text about the workspace is folded below it.
function guide() {
  const steps = node("ol", "", "guide-steps");
  for (const [title, text] of [
    ["Find", "Type a name, a formula, a SMILES, a PDB ID or a UniProt number in the search field. You can also open your own file."],
    ["Press Simulate", "The button stands beside every compound, protein and structure."],
    ["Review", "You see what was removed, added or chosen, and why. Solve the red points first. Change what you do not agree with."],
    ["Choose the surroundings", "Water, salt, temperature, time and engine. The values on the page are a usual start."],
    ["Run", "The page shows the time it will take, then the progress and the result. Every result stays in Results."],
  ]) {
    const item = node("li");
    item.append(node("strong", title), node("p", text));
    steps.append(item);
  }
  const older = node("details");
  older.append(node("summary", "The workspace: structures, energies and spectra"),
    node("h3", "Practice without code"),
    node("p", "Open Learn for five hands-on tasks with worked solutions. Choose AI disclosure on a completed result to describe help you used."),
    node("h3", "1   Find a structure"),
    node("p", "In Compounds, start typing a name, formula or SMILES. Click a suggestion, use the arrows and Enter, or submit your own text. Clear Match complete name to search related names. Choose a record and check the CID, IUPAC name and stereochemistry. You can also import XYZ, MOL, SDF or PDB files."),
    node("h3", "2   Inspect the conformer"),
    node("p", "Drag or use arrow keys to rotate. Select two atoms to measure a distance or three to measure an angle at the second atom. The 3D view shows connectivity. Use 2D for bond orders."),
    node("h3", "3   Review before running"),
    node("p", "Choose an installed engine and check charge, singlet assumption, method and conditions. Studio supports small, neutral H/C/N/O/F molecules. A seeded conformer is a starting guess."),
    node("p", "Projects groups molecules, notes and results in your output folder. Results reopens saved calculations. Rotation only changes your view. Edit atom creates a separate coordinate copy. Save XYZ uses nm."));
  modal("Guide", node("p", "From a molecule to a result in five steps."), steps,
    btn("Find a molecule or a protein", () => { $("modal").close(); StudioDatabases.page(); }, "primary"),
    node("p", "You know exactly what you want? Build a mixture on the first page, or write it in the Language editor under More.", "guide-note"),
    older);
}
$("help").onclick = guide;
// This tab remembers session handles only. No local structures go to PubChem.
const recentCompounds = new Map();
function rememberCompound(hit) {
  if (demo || catalog.samples.some((x) => x.key === hit.key)) return;
  recentCompounds.delete(hit.key);
  recentCompounds.set(hit.key, hit);
  if (recentCompounds.size > 48) recentCompounds.delete(recentCompounds.keys().next().value);
}
function sameRecord(a, b) {
  return a.key === b.key || (a.cid && a.cid === b.cid && a.inchikey &&
    a.inchikey === b.inchikey && a.smiles === b.smiles && a.formula === b.formula &&
    a.charge === b.charge);
}
function localMatches(req) {
  if (demo || req.page !== 1) return [];
  const found = [];
  const q = req.query.trim();
  if (!q) return found;
  for (const hit of [...recentCompounds.values()].reverse().concat(catalog.samples)) {
    const matches = req.mode === "formula" ? hit.formula === q :
      req.mode === "smiles" ? hit.smiles === q :
      [hit.title, hit.parent_title, hit.iupac].some((s) => s && (req.mode === "exact"
        ? s.toLowerCase() === q.toLowerCase() : s.toLowerCase().includes(q.toLowerCase())));
    if (matches && !found.some((x) => sameRecord(x, hit)))
      found.push({ ...hit, originLabel: hit.prepared ? "Prepared here" :
        hit.local ? "Local geometry" : recentCompounds.has(hit.key) ? "Recent" : "Example" });
  }
  return found;
}
function combinedPage(req, reply) {
  if (demo || reply.combined) return reply;
  const local = localMatches(req);
  const remote = reply.rows.map((hit) => {
    const match = local.find((x) => sameRecord(hit, x));
    const provider = catalog.offline ? "Cached" : "PubChem";
    return { ...hit, originLabel: match ? match.originLabel + " + " + provider : provider };
  });
  const extra = local.filter((x) => !remote.some((hit) => sameRecord(x, hit)));
  return { ...reply, combined: true, rows: [...extra, ...remote], extra: extra.length };
}
const recordNumber = (hit) => hit.cid ? "CID " + hit.cid : hit.parent_cid ? "From CID " + hit.parent_cid : "";
function recordSummary(hit) {
  return [formula(hit.formula), recordNumber(hit)].filter(Boolean).join(" · ");
}
function renderRows() {
  $("list").replaceChildren();
  if (lastQuery && rows.length)
    $("list").append(
      node("p", "Choose a structure. Check its source and stereochemistry.", "search-note"),
    );
  for (const hit of rows) {
    const isActive = hit.key === active?.key;
    const c = btn("", () => choose(hit), "row" + (isActive ? " selected" : ""));
    c.title = hit.iupac || hit.title;
    c.setAttribute("aria-pressed", String(isActive));
    const thumbnail = node("span", "", "thumb");
    if (hit.image) {
      const img = node("img");
      img.src = hit.thumb || hit.image;
      img.alt = "";
      thumbnail.append(img);
    }
    const desc = node("span", "", "text");
    desc.append(node("strong", hit.title), node("small", formula(hit.formula)));
    if (hit.originLabel) desc.append(node("small", hit.originLabel, "hit-source"));
    if (lastQuery && hit.iupac && hit.iupac.toLowerCase() !== hit.title.toLowerCase())
      desc.append(node("small", hit.iupac, "systematic"));
    // The last line leaves room for the button.
    desc.append(node("small", recordNumber(hit) || "\u00a0", "row-id"));
    c.append(thumbnail, desc);
    if (isActive) {
      const tick = node("i");
      tick.dataset.i = "check";
      icon(tick);
      c.append(tick);
    }
    const line = node("div", "", "row-line");
    line.append(c);
    // Files and edited copies have no record. They start from Open a file.
    if (!demo && !hit.local) {
      const go = btn("Simulate", () => StudioSimulate.start({ database: "PubChem", key: hit.key }, hit.title), "row-go");
      go.setAttribute("aria-label", StudioText.t("Simulate {0}", hit.title));
      line.append(go);
    }
    $("list").append(line);
  }
  if (!rows.length && lastQuery) {
    $("list").append(
      node("p", "Try another name, check formula capitalization or use SMILES."),
      currentStructure(),
    );
    if (lastQuery.mode === "exact" && !demo && !catalog.offline && !$("localOnly").checked)
      $("list").append(btn("Search related names", () => {
        $("exact").checked = false;
        search({ ...lastQuery, mode: "name", page: 1 });
      }));
  }
}
function currentStructure() {
  return node("p", active ? "Still displaying " + active.title + "." : "", "search-note");
}
// Hints complete a query. Only an explicit search can return a compound record.
const queryBox = $("query"), suggestions = $("suggestions");
let hintTimer, hintSequence = 0, highlighted = -1;
function closeSuggestions() {
  clearTimeout(hintTimer);
  hintSequence++;
  highlighted = -1;
  suggestions.hidden = true;
  suggestions.replaceChildren();
  queryBox.setAttribute("aria-expanded", "false");
  queryBox.removeAttribute("aria-activedescendant");
}
function useSuggestion(word) {
  queryBox.value = word;
  $("lookup").requestSubmit();
}
function suggest() {
  closeSuggestions();
  const prefix = queryBox.value.trim();
  if (!prefix || !catalog || demo) return;
  const byName = searchMode === "name";
  const normalize = (s) => byName ? s.toLowerCase() : s;
  const needle = normalize(prefix);
  const local = [];
  const words = [...recentCompounds.values(), ...catalog.samples]
    .filter((x) => !x.local || $("localOnly").checked)
    .map((x) => byName ? x.parent_title || x.title : x[searchMode]).filter(Boolean);
  for (const word of new Set($("localOnly").checked ? words : [...catalog.hints[searchMode], ...words])) {
    if (normalize(word).startsWith(needle)) local.push(word);
    if (local.length === 8) break;
  }
  const seq = hintSequence;
  function show(live) {
    if (seq !== hintSequence || highlighted !== -1) return;
    const seen = new Set();
    suggestions.replaceChildren();
    function addOption(word, label, source) {
      const option = node("div");
      option.id = "hint-" + suggestions.childElementCount;
      option.setAttribute("role", "option");
      option.setAttribute("aria-selected", "false");
      option.append(label);
      if (source) option.append(node("small", source));
      option.onmousedown = (e) => e.preventDefault();
      option.onclick = () => useSuggestion(word);
      suggestions.append(option);
    }
    for (const word of [...live, ...local]) {
      if (seen.has(normalize(word))) continue;
      seen.add(normalize(word));
      const label = node("span");
      label.append(node("strong", word.slice(0, prefix.length)), word.slice(prefix.length));
      addOption(word, label, live.includes(word) ? "PubChem" : "Local");
      if (seen.size === 8) break;
    }
    if (!seen.size) addOption(prefix, "Search for “" + prefix + "”");
    suggestions.hidden = false;
    queryBox.setAttribute("aria-expanded", "true");
  }
  show([]);
  if (
    byName && !catalog.offline && !$("localOnly").checked && $("liveNames").checked &&
    /^[a-z][a-z0-9-]{2,39}$/.test(needle)
  ) {
    hintTimer = setTimeout(async () => {
      try {
        const { names } = await api("suggest", { prefix: needle });
        show(names);
      } catch {
        // Keep local hints usable when the public service is busy.
      }
    }, 350);
  }
}
queryBox.addEventListener("input", (event) => {
  if (!$("samples").hidden) examples(false);
  if (!event.isComposing) suggest();
});
queryBox.addEventListener("keydown", (event) => {
  if (event.isComposing) return;
  if (event.key === "Escape" && !suggestions.hidden) {
    event.preventDefault();
    closeSuggestions();
  } else if (event.key === "Enter" && highlighted >= 0) {
    event.preventDefault();
    suggestions.children[highlighted].click();
  } else if (["ArrowDown", "ArrowUp"].includes(event.key)) {
    if (suggestions.hidden) suggest();
    const items = suggestions.children;
    if (!items.length) return;
    event.preventDefault();
    if (highlighted >= 0) items[highlighted].setAttribute("aria-selected", "false");
    highlighted = event.key === "ArrowDown"
      ? (highlighted + 1) % items.length
      : highlighted <= 0 ? items.length - 1 : highlighted - 1;
    const chosen = items[highlighted];
    chosen.setAttribute("aria-selected", "true");
    chosen.scrollIntoView({ block: "nearest" });
    queryBox.setAttribute("aria-activedescendant", chosen.id);
  }
});
document.addEventListener("pointerdown", (e) => {
  if (e.target !== queryBox && !suggestions.contains(e.target)) closeSuggestions();
});
document.addEventListener("focusin", (e) => {
  if (e.target !== queryBox) closeSuggestions();
});
$("liveNames").onchange = () => {
  queryBox.focus();
  suggest();
};
$("localOnly").onchange = () => {
  const local = $("localOnly").checked;
  $("liveNames").checked = false;
  $("liveNames").disabled = local;
  $("source").textContent = local ? "Examples and this tab" :
    catalog.offline ? "Local + cached pages" : "Local + public PubChem";
  examples(false);
  queryBox.focus();
};
function examples(clear = true) {
  closeSuggestions();
  searchSequence++;
  lastQuery = null;
  rows = catalog.samples;
  $("listing").textContent = "Example library";
  $("pages").hidden = $("samples").hidden = true;
  if (clear) $("query").value = "";
  renderRows();
  $("list").scrollTop = 0;
}
$("samples").onclick = () => examples();

for (const b of document.querySelectorAll("#modes button"))
  b.onclick = () => {
    if (b.dataset.mode !== searchMode && !$("samples").hidden) examples(false);
    searchMode = b.dataset.mode;
    for (const item of b.parentNode.children) item.classList.toggle("on", item === b);
    $("query").placeholder = {
      name: demo ? "Search six examples" : "e.g. methane",
      formula: demo ? "e.g. C8H10N4O2" : "e.g. CH4",
      smiles: "e.g. CCO",
    }[searchMode];
    $("exactRow").hidden = searchMode !== "name";
    $("liveRow").hidden = searchMode !== "name" || !!demo || catalog.offline;
    closeSuggestions();
    $("query").focus();
  };
function showSearchResults(req, reply) {
  reply = combinedPage(req, reply);
  lastQuery = req;
  rows = reply.rows;
  $("listing").textContent =
    reply.localOnly ? rows.length + " local" :
    (reply.extra ? reply.extra + " local + " : "") +
    (demo ? "" : catalog.offline ? "Cached · " : "PubChem · ") +
    fmt(reply.total) + (reply.total === 1 ? " record" : " records");
  $("pages").hidden = reply.pages <= 1;
  $("page").textContent = reply.page + " / " + reply.pages;
  $("prev").disabled = reply.page <= 1;
  $("next").disabled = reply.page >= reply.pages;
  renderRows();
  $("list").scrollTop = 0;
}
async function search(req, continuations = 0) {
  closeSuggestions();
  const seq = ++searchSequence;
  lastQuery = null;
  rows = [];
  $("listing").textContent = "Searching…";
  $("samples").hidden = false;
  $("pages").hidden = true;
  const status = node("p", "", "search-note");
  if (!demo && !catalog.offline)
    status.textContent = "Looking up PubChem records. Busy periods can take longer.";
  const localPage = { rows: [], total: 0, page: 1, pages: 1, localOnly: true };
  if (!demo && ($("localOnly").checked || localMatches(req).length)) {
    showSearchResults(req, localPage);
    if ($("localOnly").checked) return;
    $("list").prepend(status);
  } else $("list").replaceChildren(status, currentStructure());
  try {
    const reply = await api("search", req);
    if (seq !== searchSequence) return;
    if (reply.wait) {
      // Continue only unsent requests, once per lookup leg. Never retry an HTTP failure.
      const resume = reply.deferred && reply.wait <= 60 && continuations < 2;
      $("listing").textContent = "PubChem busy";
      const retry = btn("Try again", () => search(req));
      retry.disabled = true;
      if (!resume) $("list").append(retry);
      const deadline = Date.now() + reply.wait * 1000;
      while (seq === searchSequence) {
        const left = Math.ceil((deadline - Date.now()) / 1000);
        if (left <= 0) break;
        status.textContent = resume
          ? "Continuing in " + left + " s. Choose Examples to cancel."
          : "PubChem paused requests. Try again in " + left + " s.";
        await new Promise((resolve) => setTimeout(resolve, 1000));
      }
      if (seq !== searchSequence) return;
      if (resume) return search(req, continuations + 1);
      retry.disabled = false;
      status.textContent = "You can try the same search again now.";
      return;
    }
    showSearchResults(req, reply);
  } catch (e) {
    if (seq === searchSequence) {
      $("listing").textContent = rows.length ? rows.length + " local · lookup incomplete" : "Search incomplete";
      if (rows.length) $("list").prepend(failure(e));
      else $("list").replaceChildren(failure(e), currentStructure());
      status.remove();
      if (!catalog.offline && !demo)
        $("list").append(btn("Try again", () => search(req)));
    }
  }
}
$("lookup").onsubmit = (e) => {
  e.preventDefault();
  search({
    mode: searchMode === "name" && $("exact").checked ? "exact" : searchMode,
    query: $("query").value.trim(),
    page: 1,
  });
};
$("prev").onclick = () => search({ ...lastQuery, page: lastQuery.page - 1 });
$("next").onclick = () => search({ ...lastQuery, page: lastQuery.page + 1 });

const view = new MoleculeView($("model"), selection);
function selection() {
  const target = $("measure");
  $("picked").textContent = view.picks.length;
  $("clear").hidden = !view.picks.length;
  $("hydrogen").setAttribute("aria-pressed", view.hydrogen);
  target.replaceChildren();
  for (const id of view.picks)
    target.append(btn(view.data.symbols[id - 1] + id + " ×", () => view.select(id), "sel"));
  const value = view.measurement();
  if (value !== "")
    target.append(node("strong", typeof value === "number" ? value.toFixed(2) + "°" : value));
  else
    target.append(
      node(
        "span",
        !view.data
          ? "Choose a supported 3D structure."
          : view.picks.length
            ? "Select another atom for distance."
            : "Select two atoms for distance or three for an angle.",
      ),
    );
}
$("clear").onclick = () => {
  view.picks = [];
  view.draw();
  selection();
};
$("atomList").onclick = () => {
  const keys = node("div");
  keys.id = "atomgrid";
  const update = () => {
    keys.replaceChildren();
    view.data.symbols.forEach((s, i) => {
      const b = btn(s + (i + 1), () => {
        view.select(i + 1);
        update();
      });
      b.classList.toggle("on", view.picks.includes(i + 1));
      b.setAttribute("aria-pressed", view.picks.includes(i + 1));
      keys.append(b);
    });
  };
  update();
  modal(
    "Select atoms",
    node("p", "Choose up to three atoms in order. A fourth starts a new measurement."),
    keys,
    btn("Show measurement", () => $("modal").close(), "primary"),
  );
};
function inputField(label, input) {
  const box = node("label", label);
  box.append(input);
  return box;
}
function asXYZ(g) {
  return [
    g.symbols.length,
    "Kidepolku Studio | unit=nm",
    ...g.points.map((p, i) => g.symbols[i] + " " + p.join(" ")),
    "",
  ].join("\n");
}
$("export").onclick = () => download("geometry-nm.xyz", asXYZ(geometry));
$("undo").onclick = () => {
  if (active.previous) choose(active.previous);
};
$("import").onclick = () => {
  if (demo)
    return modal(
      "Import a structure",
      node(
        "p",
        "Start the installed Studio to read XYZ, MOL, SDF or PDB. This preview can edit the six samples and save XYZ files.",
      ),
      node("pre", "kidepolku studio"),
    );
  const file = node("input"),
    unit = node("select"),
    record = node("select"),
    fields = node("div", "", "editor"),
    error = node("div"),
    advice = node("p");
  file.type = "file";
  file.accept = ".xyz,.mol,.sdf,.pdb";
  file.id = "xyz";
  unit.id = "unit";
  record.id = "record";
  unit.add(new Option("Choose a length unit", ""));
  unit.add(new Option("Ångström (Å)", "angstrom"));
  unit.add(new Option("Nanometre (nm)", "nm"));
  const units = inputField("File coordinates", unit),
    records = inputField("SDF record", record);
  units.hidden = records.hidden = true;
  fields.append(inputField("XYZ · MOL · SDF · PDB   /   16 KiB maximum", file), units, records);
  const open = btn(
    "Open structure",
    async () => {
      open.disabled = true;
      try {
        const data = { content, format };
        if (format === "xyz") {
          if (!unit.value) throw Error("Choose the length unit declared by the XYZ source.");
          data.unit = unit.value;
        }
        if (format === "sdf") {
          if (!record.value) throw Error("Choose the SDF record to review.");
          data.record = Number(record.value);
        }
        const card = await api("import", data);
        if (!open.isConnected || !$("modal").open) return;
        $("modal").close();
        await choose(card);
      } catch (e) {
        error.replaceChildren(failure(e));
      } finally {
        open.disabled = false;
      }
    },
    "primary",
  );
  let content, format;
  open.disabled = true;
  file.onchange = async () => {
    const item = file.files[0];
    error.replaceChildren();
    advice.textContent = "";
    units.hidden = records.hidden = true;
    record.replaceChildren();
    unit.value = "";
    open.disabled = true;
    if (!item) return;
    try {
      if (item.size > 16384 && /\.(pdb|sdf|mol)$/i.test(item.name)) {
        // This window reads small molecules for energies. A protein belongs to Simulate.
        error.replaceChildren(
          node("p", "This file is too large for the workspace. Simulate can prepare it."),
          btn("Simulate this file", () => { $("modal").close(); StudioSimulate.take(item); }, "primary"),
        );
        return;
      }
      if (!item.size || item.size > 16384)
        throw Error("Choose a non-empty file of at most 16 KiB.");
      format = item.name.split(".").pop().toLowerCase();
      if (!["xyz", "mol", "sdf", "pdb"].includes(format))
        throw Error("Use a .xyz, .mol, .sdf or .pdb extension.");
      const bytes = new Uint8Array(await item.arrayBuffer());
      if (file.files[0] !== item) return;
      content = btoa(String.fromCharCode(...bytes));
      units.hidden = format !== "xyz";
      advice.textContent = {
        xyz: "One frame. Display lines are distance estimates. Studio XYZ exports use nm.",
        pdb: "One residue in Å with element columns and full occupancy. Resolve alternate sites first. Check for missing hydrogens.",
        mol: "One 3D V2000 structure in Å. All hydrogens must have coordinates.",
        sdf: "3D V2000 records in Å. Inspect your chosen record before running. Properties are ignored.",
      }[format];
      if (format === "sdf") {
        const lines = new TextDecoder().decode(bytes).split(/\r\n?|\n/);
        const titles = [];
        let start = 0;
        lines.forEach((v, i) => {
          if (v.trim() === "$$$$") {
            titles.push(lines[start].trim().slice(0, 70));
            start = i + 1;
          }
        });
        if (!titles.length) throw Error("Each SDF record must end with $$$$.");
        if (titles.length > 1)
          record.add(new Option("Choose one of " + titles.length + " records", ""));
        titles.forEach((title, i) =>
          record.add(new Option(i + 1 + " · " + (title || "Untitled"), i + 1)),
        );
        records.hidden = false;
      }
      open.disabled = false;
    } catch (e) {
      error.replaceChildren(failure(e));
    }
  };
  modal(
    "Import a structure",
    node(
      "p",
      "Open a local structure with 2–64 atoms (H, C, N, O, F). Include every hydrogen. Confirm a neutral singlet is appropriate. No database lookup.",
    ),
    fields,
    advice,
    error,
    open,
  );
};

$("edit").onclick = () => {
  const base = geometry,
    parent = active;
  const draft = { ...base, points: base.points.map((p) => p.slice()) };
  const stage = node("div", "", "compare"),
    canvas = node("canvas"),
    chooseAtom = node("select"),
    fields = node("div", "", "editor"),
    axes = node("div", "", "axes"),
    delta = node("p"),
    message = node("div");
  stage.append(canvas);
  canvas.tabIndex = 0;
  canvas.setAttribute(
    "aria-label",
    "Drag the highlighted atom to move it. Drag elsewhere to rotate.",
  );
  const viewer = new MoleculeView(canvas, () => {});
  viewer.load(draft);
  chooseAtom.id = "editAtom";
  base.symbols.forEach((s, i) => chooseAtom.add(new Option(s + (i + 1), i + 1)));
  chooseAtom.value = view.picks.at(-1) || 1;
  const inputs = ["X", "Y", "Z"].map((axis) => {
    const f = node("input");
    f.type = "number";
    f.step = "any";
    f.min = -10;
    f.max = 10;
    f.id = "edit" + axis;
    f.required = true;
    axes.append(inputField(axis + " (nm)", f));
    return f;
  });
  const point = () => inputs.map((f) => f.valueAsNumber);
  const old = () => base.points[viewer.editId - 1];
  function update() {
    const valid = inputs.every((f) => f.checkValidity());
    const diff = Math.hypot(...point().map((v, j) => v - old()[j]));
    if (valid) viewer.moveAtom(point());
    delta.textContent = valid
      ? "Displacement  " + fmt(diff) + " nm"
      : "Use three values from −10 to 10 nm.";
    save.disabled = !valid || !diff;
    message.replaceChildren();
  }
  viewer.onMove = (p) => {
    if (!p.every((v) => Number.isFinite(v) && Math.abs(v) <= 10)) return;
    inputs.forEach((f, j) => (f.value = p[j]));
    update();
  };
  const reset = () => {
    viewer.editId = Number(chooseAtom.value);
    viewer.picks = [viewer.editId];
    viewer.onMove(old());
  };
  chooseAtom.onchange = () => {
    viewer.moveAtom(old());
    reset();
  };
  inputs.forEach((f) => (f.oninput = update));
  const save = btn(
    "Apply to copy",
    async () => {
      const id = viewer.editId;
      const position = point();
      save.disabled = true;
      try {
        let card;
        if (demo) {
          if (
            base.points.some(
              (p, i) => i !== id - 1 && Math.hypot(...p.map((v, k) => v - position[k])) < 0.01,
            )
          )
            throw Error("Nuclei must be at least 0.01 nm apart.");
          card = {
            local: true,
            cid: null,
            key: "preview-copy",
            title: "Preview copy",
            formula: parent.formula,
            charge: 0,
            preview: {
              ...draft,
              sha256: null,
              receipt: { status: "Preview only. Original drawing lines retained." },
            },
          };
        } else {
          card = await api("edit", {
            key: parent.key,
            geometry: base.sha256,
            seed: base.seed,
            pre_optimize: base.pre_optimize,
            atom: id,
            point_nm: position,
          });
        }
        if (!save.isConnected || !$("modal").open) return;
        card.previous = parent;
        $("modal").close();
        await choose(card);
        if (geometry && active === card) view.select(id);
      } catch (e) {
        message.replaceChildren(failure(e));
        save.disabled = false;
      }
    },
    "primary",
  );
  reset();
  const actions = node("div", "", "line");
  actions.append(btn("Reset", reset), save);
  fields.append(inputField("Atom", chooseAtom), axes);
  modal(
    "Edit atom",
    node(
      "p",
      "Drag the highlighted atom or type coordinates. Drag the background to rotate. Change one atom per copy.",
    ),
    stage,
    delta,
    fields,
    node(
      "p",
      demo
        ? "Preview only. The original drawing lines stay in place. Save the copy as XYZ."
        : "The copy has no verified CID. Check geometry, spin and stereochemistry before choosing a molecular calculation.",
    ),
    message,
    actions,
  );
};

function format(three) {
  $("model").hidden = $("controls").hidden = $("hint").hidden = !three || !geometry;
  $("diagram").hidden = three || !active.image;
  $("three").classList.toggle("on", three);
  $("two").classList.toggle("on", !three);
  $("explore").disabled = !geometry;
  $("atomList").disabled = !geometry || !three;
  $("export").disabled = !geometry;
  $("edit").disabled = !geometry || !three;
  $("undo").hidden = !active.previous;
  view.draw();
}
$("explore").onclick = () => Explorer.molecule(geometry, active.title);
$("three").onclick = () => format(true);
$("two").onclick = () => format(false);
$("plus").onclick = () => view.zoom(1.18);
$("minus").onclick = () => view.zoom(1 / 1.18);
$("home").onclick = () => view.reset();
$("labels").onclick = () => {
  view.labels = !view.labels;
  $("labels").setAttribute("aria-pressed", view.labels);
  view.draw();
};
$("hydrogen").onclick = () => {
  view.hydrogen = !view.hydrogen;
  if (!view.hydrogen) view.picks = view.picks.filter((n) => view.data.symbols[n - 1] !== "H");
  selection();
  view.draw();
};
function preparedDetails(hit, g) {
  const r = g.receipt, mm = r.mechanics;
  const rows = [
    ["Parent", "PubChem CID " + r.parent.cid + " · " + formula(hit.formula)],
    ["Local model", r.stereo + " · " + g.symbols.length + " atoms · neutral"],
    ["Geometry", "RDKit ETKDGv3 · seed " + r.seed],
  ];
  if (mm.method) {
    rows.push(["MMFF94 energy", fmt(mm.initial_kj_mol) + " kJ/mol"]);
    if (mm.minimized) rows.push(["After minimization", fmt(mm.final_kj_mol) + " kJ/mol"]);
  }
  rows.push(["Isomeric SMILES", r.smiles]);
  const actions = node("div", "", "analysis-actions");
  const file = "model-from-" + r.parent.cid + "-" + g.sha256.slice(0, 8);
  actions.append(
    btn("Save SDF", () => download(file + ".sdf", r.sdf)),
    btn("Save preparation JSON", () => download(file + ".json", g)),
    btn("Open projects", () => ProjectsUI.open()),
  );
  const parent = [...rows, ...catalog.samples, ...recentCompounds.values()].find((x) => x.cid === hit.parent_cid &&
    x.smiles === r.parent.smiles && x.inchikey === r.parent.inchikey);
  if (parent) actions.append(btn("Prepare another", () => prepare3D(parent, r.seed)));
  const large = g.symbols.length > 64;
  modal(
    "Local 3D model",
    facts(rows),
    node("p", "One starting conformation. A local assignment has no verified isomer CID. Check protonation and spin before use."),
    ...(mm.method ? [node("p", "MMFF94 is a molecular mechanics estimate for this geometry. It cannot rank stereoisomers or establish binding affinity.")] : []),
    node("h3", "Next calculations"),
    node("p", large ? "65–96 atoms · xTB energy or optimization in vacuum or implicit solvent. " +
      (catalog.providers.XTB.reason || "xTB detected.") :
      "Use Simulation setup to choose an environment. Explicit water dynamics requires an eligible original record."),
    node("p", "Add this model to a project to reopen it in Studio. SDF coordinates use Å. JSON coordinates use nm."),
    actions, fold("Coordinates and source history", JSON.stringify(g, null, 2)),
  );
}
async function prepare3D(hit, seed) {
  const panel = node("div", "Checking the selected PubChem record…", "prepare-panel");
  modal("Prepare 3D · " + hit.title, panel);
  const target = { key: hit.key, cid: hit.cid, seed };
  const stillHere = () => panel.isConnected && $("modal").open;
  try {
    const { variants, atoms } = await api("conformers", target);
    if (!stillHere()) return;
    const multi = variants.length > 1;
    const grid = node("div", "", "stereo-choices");
    const action = node("select");
    const field = node("label", "Starting geometry");
    field.append(action);
    action.append(
      new Option("3D only · no pre-optimization", "embed"),
      new Option("MMFF94 energy only · fixed atoms", "energy"),
      new Option("Pre-optimize · MMFF94 in vacuum", "minimize"),
    );
    let choice = multi ? null : variants[0];
    const message = node("div");
    message.setAttribute("role", "status");
    const build = btn("Build 3D model", async () => {
      if (!choice) return;
      build.disabled = action.disabled = true;
      grid.inert = true;
      message.textContent = "Building and checking the local model…";
      try {
        const local = await api("build-3d", { ...target, smiles: choice.smiles, action: action.value });
        if (!stillHere()) return;
        $("modal").close();
        rows = [{ ...local, originLabel: "Prepared here" }, ...rows];
        $("listing").textContent = rows.length + " shown · local model added";
        if (document.body.dataset.profile === "water") StudioModes.activate("general", false);
        await choose(local);
        $("list").scrollTop = 0;
      } catch (e) {
        message.replaceChildren(failure(e));
        grid.inert = false;
        build.disabled = action.disabled = false;
      }
    }, "primary");
    build.disabled = multi;
    for (const variant of variants) {
      const pick = btn("", () => {
        for (const item of grid.children) item.setAttribute("aria-pressed", String(item === pick));
        choice = variant;
        build.disabled = false;
      }, "stereo-choice");
      pick.setAttribute("aria-pressed", String(!multi));
      const image = node("img");
      image.alt = "";
      image.src = variant.image;
      pick.append(image, node("strong", variant.label === "As specified" ? "As specified" : "Site " + variant.label),
        node("small", variant.smiles));
      grid.append(pick);
    }
    panel.replaceChildren(
      node("strong", "CID " + hit.cid + " · " + formula(hit.formula) + " · " + atoms + " atoms · seed " + seed),
      node("p", multi ? "This record leaves stereochemistry open. Choose one model explicitly. Numbers refer to sites in the new 3D model." :
        "Check the structure before preparing a local copy."),
      grid, field,
      node("small", "RDKit adds H without changing protonation. MMFF94 here uses no solvent. Choose the study solvent separately in Simulation setup. Local copies cannot start explicit water dynamics."),
      message, build,
    );
  } catch (e) {
    panel.replaceChildren(failure(e));
  }
}
$("prepare3d").onclick = () => {
  if (active.prepared) preparedDetails(active, geometry);
  else if ($("seed").reportValidity()) prepare3D(active, $("seed").valueAsNumber);
};
function largeModel() {
  return geometry && geometry.symbols.length > 64;
}
async function choose(hit, move = true, preopt = hit.pre_optimize) {
  const seq = ++viewSequence;
  const previousLarge = largeModel();
  active = preopt === hit.pre_optimize ? hit : { ...hit, pre_optimize: preopt };
  $("preoptRow").hidden = !!demo || !!hit.local;
  $("preopt").value = hit.local ? "" : preopt || "";
  $("preoptNote").textContent = "";
  rememberCompound(hit);
  $("prepare3d").hidden = !!demo || !!hit.local;
  $("prepare3d").textContent = "Prepare 3D";
  $("prepare3d").classList.remove("needed");
  $("seed").disabled = !!demo || !!hit.local;
  $("seed").closest("label").hidden = !!hit.local;
  $("kind").querySelector('[value="water"]').disabled = !!hit.local;
  if (hit.local && $("kind").value === "water") {
    $("kind").value = "point";
    setEngines();
  }
  $("scope").textContent = hit.local
    ? demo
      ? "Preview copy · original lines retained. Export in nm."
      : (hit.source_lines ? "Source connectivity" : "Estimated lines only") +
        " · check neutral singlet and geometry."
    : "Measurements use the displayed conformer. Runs use the whole molecule.";
  geometry = null;
  if (previousLarge) setEngines();
  else setupEnvironment($("kind").value);
  view.load(null);
  if (move) pane("view");
  renderRows();
  $("name").textContent = $("name").title = hit.title;
  $("metadata").replaceChildren(
    node("b", formula(hit.formula)),
    node(
      "span",
      hit.prepared ? "From CID " + hit.parent_cid :
        hit.local ? (hit.record ? "Record " + hit.record : "Local") : "CID " + hit.cid,
    ),
  );
  $("charge").textContent = hit.charge + " e";
  $("diagram").removeAttribute("src");
  if (hit.image) $("diagram").src = hit.image;
  $("three").disabled = true;
  $("two").disabled = !hit.image;
  $("message").hidden = false;
  $("message").textContent = "Preparing conformer…";
  $("elements").replaceChildren();
  format(true);
  updateRun();
  try {
    const g =
      hit.preview ||
      (await api("view", {
        key: hit.key,
        seed: hit.local ? undefined : $("seed").valueAsNumber,
        pre_optimize: active.pre_optimize,
      }));
    if (seq !== viewSequence) return;
    geometry = g;
    if (!demo) $("preoptNote").textContent = hit.local ?
      (g.receipt?.mechanics?.minimized && hit.prepared ?
        "Local geometry · pre-optimized with MMFF94 in vacuum." : "Local geometry · use coordinates as shown.") :
      g.pre_optimize ? "Showing the MMFF94 starting geometry. Select None to restore the seed geometry." :
        "Showing the seeded 3D model. No minimization applied.";
    if (largeModel()) setEngines();
    if (hit.prepared) {
      const mm = g.receipt.mechanics;
      $("prepare3d").hidden = false;
      $("prepare3d").textContent = "Model & SDF";
      $("scope").textContent = (mm.method ? "MMFF94" + (mm.minimized ? " minimized" : "") +
        " · " + fmt(mm.final_kj_mol) + " kJ/mol" : "ETKDGv3") +
        " · Local model. Check protonation and spin.";
    }
    view.load(g);
    $("three").disabled = false;
    $("message").hidden = true;
    $("metadata").append(node("span", g.symbols.length + " atoms"));
    for (const sym of ["C", "H", "N", "O", "F"]) {
      const count = g.symbols.filter((x) => x === sym).length;
      if (!count) continue;
      const el = node("span");
      el.append(node("b", "", sym), sym + " " + count);
      $("elements").append(el);
    }
    format(true);
  } catch (e) {
    if (seq !== viewSequence) return;
    $("message").hidden = !!hit.image;
    $("message").textContent = e.message;
    const stereo = e.message.includes("Unresolved or unsupported stereochemistry");
    if (stereo || e.message.includes("2 to 64 atoms")) {
      $("preoptRow").hidden = true;
      $("preoptNote").textContent = "Choose the starting geometry in Prepare 3D.";
    }
    $("elements").textContent = stereo ? "Choose a stereoisomer to build 3D." : e.message;
    $("prepare3d").classList.add("needed");
    format(!hit.image);
  }
  updateRun();
}
$("details").onclick = () => {
  if (!active) return;
  if (active.prepared && geometry) return preparedDetails(active, geometry);
  if (active.local) {
    modal(
      active.title,
      node(
        "p",
        "No verified database identity. Check charge, multiplicity and stereochemistry.",
      ),
      fold("Geometry and source history", JSON.stringify(geometry, null, 2)),
    );
    return;
  }
  const link = node("a", "View CID " + active.cid + " on PubChem ↗");
  link.href = active.url;
  link.target = "_blank";
  link.rel = "noreferrer";
  const fields = [
    ["Formula", active.formula],
    ["IUPAC name", active.iupac],
    ["Charge", active.charge + " e"],
    ["InChIKey", active.inchikey],
    ["SMILES", active.smiles],
  ];
  if (geometry)
    fields.push(
      ["Conformer", geometry.source + " · seed " + geometry.seed],
      ["Record SHA-256", geometry.receipt.records_sha256],
    );
  const details = [link, facts(fields)];
  if (active.cid !== 962 && !document.body.dataset.profile)
    details.push(btn("Prepare ligand", () => StudioAnalysis.open(active.key), "primary"));
  modal(active.title, ...details);
};
function setOptions(id, keys, titles = {}, preferred) {
  $(id).replaceChildren(...keys.map((k) => new Option(titles[k] || k, k)));
  if (keys.includes(preferred)) $(id).value = preferred;
}
$("advice").onclick = async () => {
  const task = $("kind").value,
    snapshot = geometry,
    panel = node("div", "Checking the selected geometry…");
  modal(
    "Compare engines",
    node("p", active.title + " · " + kinds[task] + " · " + environmentName(settings()) + " · " + snapshot.points.length + " atoms"),
    panel,
  );
  try {
    let choices;
    if (demo) {
      choices = demo.options?.[active.key]?.[task];
      if (!choices) throw Error("Use installed Studio to check this local copy.");
    } else {
      const response = await api("options", {
        task,
        key: active.key,
        geometry: snapshot.sha256,
        seed: active.local ? undefined : $("seed").valueAsNumber,
        pre_optimize: snapshot.pre_optimize,
        solvent: implicitSolvent() || undefined,
      });
      choices = response.options;
    }
    if (!panel.isConnected || snapshot !== geometry) return;
    panel.replaceChildren(
      node(
        "p",
        demo
          ? "Example profiles only. Install Studio to check your own computer."
          : "Local checks only. Select a model to review it. No calculation will start.",
      ),
    );
    panel.append(
      node(
        "p",
        "Work estimates count model evaluations. Runtime depends on hardware and convergence. Changing method or basis can change the result.",
        "advisory",
      ),
    );
    for (const choice of choices) {
      const title = [names[choice.engine], choice.method, choice.basis]
        .filter(Boolean)
        .join(" · ");
      const row = btn(
        "",
        () => {
          $("engine").value = choice.engine;
          setMethods();
          $("method").value = choice.method;
          setBasis();
          if (choice.basis) $("basis").value = choice.basis;
          $("modal").close();
          $("engine").focus();
        },
        "engine-option",
      );
      row.disabled = !choice.available;
      row.append(
        node("strong", title + (choice.experimental ? " · experimental" : "")),
        node("span", choice.workload),
        node(
          "small",
          choice.available ? (demo ? "Preview settings" : "Use these settings") : choice.reason,
        ),
      );
      panel.append(row);
    }
  } catch (e) {
    panel.replaceChildren(failure(e));
  }
};

function implicitSolvent() {
  return ["point", "optimize"].includes($("kind").value) ? $("solvent").value : "";
}
function environmentName(s) {
  if (s.kind === "water") return "Explicit water · TIP3P";
  return s.solvent ? (catalog.solvents?.[s.solvent] || s.solvent) + " · implicit ALPB" : "No solvent · gas phase";
}
function preparationName(s, identity) {
  if (s.pre_optimize === "MMFF94" || (identity?.mechanics?.minimized && !identity.edits?.length))
    return "MMFF94 in vacuum";
  if (identity?.edits?.length) return "Edited coordinates as shown";
  return s.seed ? "None · seeded 3D geometry" : "Local coordinates as shown";
}
function setupEnvironment(kind) {
  const electronic = ["point", "optimize"].includes(kind);
  $("solventRow").hidden = !!demo || !electronic;
  $("solvent").disabled = !!demo || !electronic;
  const panel = $("environment");
  panel.hidden = !!demo;
  const solvent = implicitSolvent();
  const detail = kind === "water" ?
    "The engine adds water molecules and minimizes the packed box even if you skip pre-optimization." :
    solvent ? "xTB models the surrounding liquid at 298.15 K. No solvent atoms or trajectories. Select None for other engines or spectra." :
    electronic ? "Select an implicit solvent for xTB. For a water box, choose Dynamics in water." :
      "Spectra require a separate geometry optimization in vacuum.";
  panel.replaceChildren(node("strong", environmentName({ kind, solvent })), node("span", detail));
  if (!solvent && electronic && (active?.local || document.body.dataset.profile === "quantum"))
    panel.lastChild.textContent = "Select an implicit solvent for xTB. Explicit water requires an eligible database record in General.";
}

function setEngines() {
  for (const opt of $("kind").options) {
    opt.disabled = (opt.value === "water" && !!active?.local) ||
      (!!$("solvent").value && ["frequencies", "infrared"].includes(opt.value)) ||
      (!!largeModel() && !["point", "optimize"].includes(opt.value));
  }
  if ($("kind").selectedOptions[0]?.disabled) $("kind").value = "point";
  const kind = $("kind").value,
    water = kind === "water";
  setupEnvironment(kind);
  const keys = largeModel() || implicitSolvent() ? ["XTB"] : water
    ? ["OpenMM", "GROMACS"]
    : kind === "point"
      ? [
          "XTB",
          "TBLite",
          "MOPAC",
          "PySCF",
          "NWChem",
          "Psi4",
          "CP2K",
          "QuantumEspresso",
          "DFTBPlus",
          "ORCA",
        ]
      : [
          ...(kind === "optimize" ? ["XTB"] : []),
          ...Object.keys(catalog.providers).filter(
            (k) => catalog.providers[k].relaxation.length,
          ),
        ];
  $("advice").hidden = water;
  $("quantum").hidden = water;
  $("water").hidden = !water;
  for (const field of $("water").querySelectorAll("input,select")) field.disabled = !water;
  $("pressure").disabled = !water || $("ensemble").value === "NVT";
  setOptions("engine", keys, names, keys.find((k) => !catalog.providers[k].reason));
  setMethods();
}
function setMethods() {
  const info = catalog.providers[$("engine").value];
  const relax = ["optimize", "frequencies", "infrared"].includes($("kind").value);
  const profiles = $("kind").value === "infrared" ? info.infrared : info.relaxation;
  setOptions("method", relax && profiles.length ? profiles : Object.keys(info.models));
  refreshEngineLabels();
  setBasis();
}
function refreshEngineLabels() {
  const info = catalog.providers[$("engine").value];
  if (!info) return;
  for (const opt of $("engine").options)
    opt.textContent = names[opt.value] + (!demo && catalog.providers[opt.value].reason ? " · unavailable" : "");
  $("availability").textContent = demo ? "" : largeModel() ?
    "65–96 atoms · xTB energy or optimization. " + (info.reason ?
      info.reason + " Local MMFF94 is available in Prepare 3D." : "xTB detected.") : info.reason;
  $("availability").classList.toggle("detected", !!largeModel() && !info.reason);
}
function setBasis() {
  const info = catalog.providers[$("engine").value];
  const options = info.models[$("method").value]?.filter((x) => x) || [];
  $("basisRow").hidden = !options.length;
  setOptions("basis", options);
  const water = $("kind").value === "water",
    opt = $("kind").value === "optimize",
    modes = $("kind").value === "frequencies",
    ir = $("kind").value === "infrared";
  const notes = {
    MOPAC: "PM7 heat of formation and forces. Do not compare with total electronic energies.",
    ORCA: "Experimental RHF. Requires a separate licensed ORCA 6 installation. Native execution has not been validated here.",
    CP2K: "Isolated PBE with GTH pseudopotentials. Grid 400 Ry. Check cell and basis convergence.",
    QuantumEspresso:
      "Isolated PBE/PAW for small H/C/N/O molecules within ±4.5 bohr of the origin on each axis. Check cell and cutoff convergence. A run can take minutes.",
    DFTBPlus:
      "SCC-DFTB with mio-1-1 for H/C/N/O. No dispersion correction. Check the parameter set and cite it.",
    Psi4: "Isolated RHF with a small basis. Check basis convergence before interpretation.",
  };
  const text = water
    ? "Sage · rigid TIP3P · 1 g/cm³. Timestep 1 fs, sampled every 50 fs. Exploratory short run."
    : ir
      ? "Optimize 2–12 atoms, then compute intensities from dipole changes at six displacements per atom."
      : modes
        ? "Optimize a neutral molecule with 2–12 atoms, then evaluate six gradients per atom. Unscaled harmonic wavenumbers in cm⁻¹."
        : opt
          ? ($("engine").value === "XTB"
              ? "Native tight optimization. "
              : "Cartesian BFGS for 2–12 atoms. ") +
            "Recheck the final forces. A local minimum is not guaranteed."
          : notes[$("engine").value] ||
            "Compute energy and atomic forces at the displayed geometry. No relaxation.";
  $("modelNote").replaceChildren(
    node(
      "strong",
      water
        ? "One solute in water"
        : ir
          ? "Infrared spectrum"
          : modes
            ? "Harmonic vibrations"
            : opt
              ? "Geometry optimization"
              : implicitSolvent() ? "Energy in implicit solvent" : "Isolated molecule",
    ),
    text,
  );
  updateRun();
}
function updateRun() {
  const reason = busy
    ? "A calculation is running. Follow it in Results."
    : !geometry
      ? $("prepare3d").classList.contains("needed") ? "Use Prepare 3D to check the available structures." :
        "A supported 3D structure is required."
      : !active.local && geometry.seed !== $("seed").valueAsNumber
        ? "Apply the new seed by leaving the field."
        : "";
  $("note").textContent = reason;
  $("review").disabled = !!reason;
  $("advice").disabled = !!reason || !!(demo && active?.local);
}
$("kind").onchange = setEngines;
$("solvent").onchange = setEngines;
$("preopt").onchange = () => {
  if (!active || active.local || demo) return;
  const hit = { ...active, pre_optimize: $("preopt").value || undefined };
  choose(hit, false);
};
$("engine").onchange = setMethods;
$("method").onchange = setBasis;
$("ensemble").onchange = () => {
  $("pressure").disabled = $("ensemble").value === "NVT";
};
$("seed").oninput = updateRun;
$("seed").onchange = () => {
  if (active && $("seed").checkValidity()) choose(active, false);
};
function settings() {
  const s = {
    engine: $("engine").value,
    kind: $("kind").value,
    ...(!active.local ? { seed: $("seed").valueAsNumber } : {}),
    ...(geometry?.pre_optimize ? { pre_optimize: geometry.pre_optimize } : {}),
    ...(implicitSolvent() ? { solvent: implicitSolvent() } : {}),
  };
  if (s.kind === "water")
    Object.assign(s, {
      temperature: $("temp").valueAsNumber,
      duration: $("duration").valueAsNumber,
      pressure: $("pressure").disabled ? null : $("pressure").valueAsNumber,
      concentration: $("molarity").valueAsNumber,
      charges: $("charges").value,
      salt: $("salt").valueAsNumber,
    });
  else Object.assign(s, { method: $("method").value, basis: $("basis").value || null });
  return s;
}
function summary(s, who, cid, identity) {
  const rows = [
    ["Compound", who + (cid ? " · CID " + cid : " · local")],
    ["Study", kinds[s.kind]],
    ["Starting geometry", preparationName(s, identity)],
    ["Environment", environmentName(s)],
    ["Engine", names[s.engine]],
    ...(cid ? [["Seed", s.seed]] : [["Coordinates", "Local copy · nm"]]),
  ];
  if (s.kind === "water")
    rows.push(
      [
        "Conditions",
        s.temperature +
          " K · " +
          s.duration +
          " ps · " +
          (s.pressure ? s.pressure + " bar (NPT)" : "NVT"),
      ],
      ["Model", "Sage / TIP3P · " + s.charges],
      ["Composition", s.concentration + " mol/L · " + s.salt + " NaCl pairs"],
    );
  else
    rows.push(
      ["Electronic model", [s.method, s.basis].filter(Boolean).join(" / ")],
      ["State", "Neutral singlet"],
    );
  return facts(rows);
}
$("config").onsubmit = (e) => {
  e.preventDefault();
  if (!geometry || busy) return;
  const s = settings(),
    cid = active.cid;
  reviewRun(active.title, cid, s, "review", {
    key: active.key,
    cid,
    settings: s,
    geometry: geometry.sha256,
  });
};
function reviewWater(basis) {
  const s = { kind: "frequencies", engine: "PySCF", method: "RHF", basis };
  reviewRun("Water · Classroom", null, s, "review-water", { basis });
}
async function reviewRun(title, cid, s, action, payload) {
  modal("Review calculation", summary(s, title, cid, action === "review" ? geometry?.receipt : null));
  if (action === "review-water") {
    $("body").append(btn("Back to Classroom", ClassroomUI.open));
    if (busy) {
      $("body").append(node("p", "A calculation is running. Follow it in Results."));
      return;
    }
  }
  const box = node("div");
  $("body").append(box);
  if (demo) {
    box.append(
      node(
        "p",
        "This portable preview shows recorded examples only. Start the installed app to run new calculations.",
      ),
      node("pre", "kidepolku studio"),
      btn("View recorded results", historyList),
    );
    return;
  }
  box.textContent = "Checking structure and settings…";
  try {
    const plan = await api(action, payload);
    if (!box.isConnected || !$("modal").open) return;
    box.replaceChildren(fold("Python request", plan.code));
    if (plan.study_file)
      box.append(
        fold("Study file for Linux", plan.study_file),
        btn("Save study file", () => download("kidepolku.study", plan.study_file)),
        node("p", "Run the same request on Linux with: kidepolku run kidepolku.study"),
      );
    if (plan.solvation)
      box.append(
        node("p", "ALPB adds a continuum solvent term to the model energy. This calculation does not measure solubility or a solvation free energy."),
        fold("xTB arguments and solvent grid", JSON.stringify(plan.solvation, null, 2)),
      );
    if (s.kind === "water")
      box.append(node("p", "Packed-box minimization remains part of the dynamics protocol. Inspect its status in Results."));
    if (!cid)
      box.append(
        fold(
          "Reviewed coordinates and history",
          JSON.stringify({ geometry: plan.geometry, source: plan.identity }, null, 2),
        ),
      );
    if (s.engine === "MOPAC") box.append(node("p", "PM7 reports heat of formation in kJ/mol."));
    if (["frequencies", "infrared"].includes(s.kind)) {
      const n = plan.geometry.points.length;
      box.append(
        node(
          "p",
          "After optimization, this runs " +
            6 * n +
            " additional gradient calculations with the same model. Uses principal isotope masses and ±0.001 bohr displacements. Check for imaginary modes.",
        ),
      );
    }
    if (plan.input)
      box.append(
        fold(s.kind === "point" ? "Engine input" : "Initial gradient input", plan.input),
      );
    offerRun(box, plan, cid, title, s);
  } catch (err) {
    box.replaceChildren(failure(err));
  }
}
function offerRun(box, plan, cid, title, s) {
  if (plan.reason) {
    box.append(node("p", plan.reason, "error"));
    return;
  }
  const run = btn(
    "Run calculation",
    async () => {
      run.disabled = true;
      try {
        const reply = await api("run", {
          ...(cid ? { cid } : { geometry: plan.geometry.sha256 }),
          ticket: plan.ticket,
        });
        const job = { id: reply.id, settings: s, cid, title };
        ++syncNumber;
        jobs.unshift(job);
        busy = true;
        updateRun();
        countJobs();
        showResult(job);
        poll(job);
      } catch (err) {
        box.append(failure(err));
      }
    },
    "primary",
  );
  box.append(
    node(
      "p",
      "This starts a real local calculation on the whole molecule. Confirm the identity and model. Keep the terminal open.",
    ),
    run,
  );
}
// The number beside Results counts what is still running.
let simulating = false;
function countJobs() {
  const live = jobs.filter((job) => !job.results && !job.error && !job.state).length + (simulating ? 1 : 0);
  $("runs").textContent = live;
  $("runs").hidden = !live;
}
function announce(text, open) {
  $("alert").replaceChildren(btn(text, () => { $("alert").hidden = true; open(); }, "link"));
  $("alert").hidden = false;
}
async function poll(job) {
  try {
    while (true) {
      await new Promise((resolve) => setTimeout(resolve, 950));
      const data = await api("result", { id: job.id });
      if (!data.running) {
        Object.assign(job, data);
        break;
      }
    }
  } catch (err) {
    job.error = err.message;
  }
  busy = false;
  updateRun();
  countJobs();
  if ($("modal").open && visibleJob === job) showResult(job);
  else if (StudioPages.now() === "results-page") StudioResults.open();
  else announce(job.title + " · " + (job.error ? "Run failed" : "Results ready") + " — Open", () => showResult(job));
}
function chart(xs, ys, bar, modes = false, ticks = 9, axis = "", fit = null) {
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("class", "chart");
  svg.setAttribute("viewBox", "0 0 530 222");
  svg.setAttribute("role", "img");
  svg.setAttribute(
    "aria-label",
    modes
      ? "Signed harmonic wavenumber by mode in inverse centimetres"
      : bar
        ? "Atomic force magnitudes by atom"
        : "Sampled values over time",
  );
  const add = (tag, attrs, text = "") => {
    const child = document.createElementNS(svg.namespaceURI, tag);
    for (const [k, v] of Object.entries(attrs)) child.setAttribute(k, v);
    child.textContent = text;
    svg.append(child);
    return child;
  };
  const extents = fit ? ys.concat(fit.map((point) => point.y)) : ys;
  const low = bar ? Math.min(0, ...ys) : Math.min(...extents),
    high = bar ? Math.max(0, ...ys) : Math.max(...extents);
  const range = high - low || 1;
  const y = (v) => 183 - (165 * (v - low)) / range;
  const x = (i) => 84 + 423 * (bar ? (i + 0.5) / xs.length : i / Math.max(1, xs.length - 1));
  for (let i = 0; i < 5; i++) {
    const v = low + (range * i) / 4;
    add("line", { x1: 80, x2: 518, y1: y(v), y2: y(v), stroke: "#dbe4eb" });
    add("text", { x: 74, y: y(v) + 4, "text-anchor": "end" }, Number(v.toPrecision(5)));
  }
  if (fit) {
    add("rect", {
      x: x(fit[0].i),
      y: 13,
      width: x(fit[1].i) - x(fit[0].i),
      height: 170,
      fill: "#415ca4",
      opacity: 0.07,
    });
  }
  if (modes) add("line", { x1: 80, x2: 518, y1: y(0), y2: y(0), stroke: "#536a7b" });
  if (!bar)
    add("polyline", {
      points: ys.map((v, i) => x(i) + "," + y(v)).join(" "),
      fill: "none",
      stroke: "#00796e",
      "stroke-width": 2.5,
    });
  ys.forEach((v, i) => {
    const width = Math.min(32, 292 / xs.length);
    const el = bar
      ? add("rect", {
          x: x(i) - width / 2,
          y: Math.min(y(v), y(0)),
          width,
          height: Math.abs(y(0) - y(v)),
          rx: 2,
          fill: v < 0 ? "#b83226" : "#008779",
        })
      : add("circle", { cx: x(i), cy: y(v), r: ys.length > 70 ? 1.8 : 3.5, fill: "#00796e" });
    const title = document.createElementNS(svg.namespaceURI, "title");
    title.textContent = xs[i] + " · " + fmt(v);
    el.append(title);
    if (i % Math.ceil(xs.length / ticks) === 0)
      add("text", { x: x(i), y: 202, "text-anchor": "middle" }, bar ? xs[i] : fmt(xs[i]));
  });
  if (fit) {
    add("line", {
      x1: x(fit[0].i),
      x2: x(fit[1].i),
      y1: y(fit[0].y),
      y2: y(fit[1].y),
      stroke: "#354b9b",
      "stroke-width": 2.5,
      "stroke-dasharray": "7 5",
    });
  }
  add(
    "text",
    { x: 295, y: 221, "text-anchor": "middle" },
    axis || (modes ? "Mode" : bar ? "Atom ID" : "Time (ps)"),
  );
  return svg;
}
function infraredChart(result, select) {
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("class", "chart spectrum");
  svg.setAttribute("viewBox", "0 0 530 188");
  svg.setAttribute("role", "img");
  svg.setAttribute("aria-label", "Integrated IR intensity in km/mol by decreasing wavenumber");
  function add(tag, attrs, text = "") {
    const child = document.createElementNS(svg.namespaceURI, tag);
    for (const [key, value] of Object.entries(attrs)) child.setAttribute(key, value);
    child.textContent = text;
    svg.append(child);
    return child;
  }
  const left = Math.ceil(Math.max(...result.wavenumbers) / 500) * 500,
    top = Math.max(...result.intensities) || 1;
  for (let i = 0; i <= 4; i++) {
    const y = 138 - i * 31;
    add("path", { d: "M70 " + y + "H512", stroke: "#dbe4eb" });
    add(
      "text",
      { x: 62, y: y + 4, "text-anchor": "end" },
      Number(((top * i) / 4).toPrecision(4)),
    );
    add("text", { x: 70 + i * 110.5, y: 156, "text-anchor": "middle" }, (left * (4 - i)) / 4);
  }
  add("text", { x: 291, y: 182, "text-anchor": "middle" }, "Wavenumber (cm⁻¹)");
  result.intensities.forEach((value, i) => {
    const x = 512 - (result.wavenumbers[i] * 442) / left,
      y = 138 - (124 * value) / top;
    const line = add("line", { x1: x, x2: x, y1: 138, y2: y, "data-mode-id": i });
    const area = add("rect", {
      x: x - 6,
      y: 6,
      width: 12,
      height: 134,
      fill: "transparent",
      cursor: "pointer",
    });
    area.onclick = () => select(i);
    const title = document.createElementNS(svg.namespaceURI, "title");
    title.textContent = "Mode " + (i + 1) + " · " + fmt(value) + " km/mol";
    area.append(title);
  });
  return svg;
}

function exploreModes(job) {
  const r = job.results,
    box = node("section", "", "mode-panel"),
    stage = node("div", "", "compare"),
    canvas = node("canvas");
  const controls = node("div", "", "mode-controls"),
    phase = node("input"),
    list = node("div", "", "mode-list");
  let index = 0,
    frame = null,
    angle = 0,
    last = 0;
  canvas.tabIndex = 0;
  canvas.setAttribute(
    "aria-label",
    "Normal mode at the optimized geometry. Drag or use arrow keys to rotate.",
  );
  stage.append(canvas);
  const viewer = new MoleculeView(canvas, () => {});
  viewer.load(r.optimized);
  viewer.scale = 0.88;
  viewer.draw();
  phase.type = "range";
  phase.min = "-100";
  phase.max = "100";
  phase.value = "0";
  phase.setAttribute("aria-label", "Displacement from optimized geometry");
  const play = btn("Play mode", toggle, "primary");
  play.id = "play-mode";
  const reset = btn("Reset", () => {
    stop();
    setPose(0);
  });
  controls.append(play, phase, reset);
  const ir = !!r.intensities;
  const graph = ir
    ? infraredChart(r, chooseMode)
    : chart(
        r.wavenumbers.map((_, i) => i + 1),
        r.wavenumbers,
        true,
        true,
      );
  box.append(
    node(
      "h3",
      ir ? "Integrated IR intensity · km/mol" : "Harmonic wavenumbers · cm⁻¹",
      "forceLabel",
    ),
    ...r.warnings.map((x) => node("p", x, "error")),
    graph,
  );
  const activeMode = node("strong", "", "mode-label");
  activeMode.setAttribute("aria-live", "polite");
  box.append(
    activeMode,
    stage,
    controls,
    node(
      "p",
      "Select a mode and drag to rotate. Motion is magnified and slowed for inspection. Use the slider to inspect a displacement.",
      "advisory",
    ),
    list,
  );
  r.wavenumbers.forEach((v, i) => {
    const row = btn("", () => chooseMode(i), "mode-row");
    row.append(
      node("span", "Mode " + (i + 1)),
      node("strong", Math.abs(v).toFixed(2) + (v < 0 ? "i" : "") + " cm⁻¹"),
    );
    if (ir) row.append(node("span", r.intensities[i].toFixed(3) + " km/mol"));
    list.append(row);
  });
  box.append(
    node(
      "p",
      ir
        ? "Unscaled harmonic sticks. Lines show integrated intensity without broadening."
        : "Bar height shows wavenumber. This calculation did not request IR intensities.",
      "advisory",
    ),
  );
  function stop() {
    if (frame !== null) cancelAnimationFrame(frame);
    frame = null;
    last = 0;
    play.textContent = "Play mode";
    play.setAttribute("aria-pressed", "false");
  }
  function setPose(value) {
    const vector = r.mode_vectors[index];
    const peak = Math.max(...vector.map((v) => Math.hypot(...v)));
    viewer.displace(vector, (0.012 * value) / peak);
    phase.value = String(Math.round(value * 100));
  }
  function tick(time) {
    if (!box.isConnected || !$("modal").open || document.hidden) {
      stop();
      return;
    }
    if (!last || time - last >= 40) {
      if (last) angle += (Math.min(100, time - last) * Math.PI) / 1000;
      last = time;
      setPose(Math.sin(angle));
    }
    frame = requestAnimationFrame(tick);
  }
  function toggle() {
    if (frame !== null) {
      stop();
      return;
    }
    if (r.wavenumbers[index] <= 0) return;
    play.textContent = "Pause";
    play.setAttribute("aria-pressed", "true");
    angle = Math.asin(phase.valueAsNumber / 100);
    frame = requestAnimationFrame(tick);
  }
  phase.oninput = () => {
    stop();
    setPose(phase.valueAsNumber / 100);
  };
  function chooseMode(i) {
    stop();
    index = i;
    const v = r.wavenumbers[i];
    play.disabled = v <= 0;
    activeMode.textContent =
      "Mode " +
      (i + 1) +
      " · " +
      Math.abs(v).toFixed(2) +
      (v < 0 ? "i" : "") +
      " cm⁻¹" +
      (ir ? " · " + r.intensities[i].toFixed(3) + " km/mol" : "");
    for (const [j, row] of Array.from(list.children).entries())
      row.setAttribute("aria-pressed", j === i ? "true" : "false");
    graph
      .querySelectorAll("[data-mode-id]")
      .forEach((line) => line.classList.toggle("chosen", Number(line.dataset.modeId) === i));
    setPose(0);
  }
  chooseMode(0);
  disposeMotion = stop;
  return box;
}

function compareGeometry(job) {
  const box = node("div"),
    stage = node("div", "", "compare"),
    canvas = node("canvas"),
    status = node("p");
  const tabs = node("div", "", "segments");
  canvas.tabIndex = 0;
  canvas.setAttribute("aria-label", "Rotate and inspect the initial or optimized geometry");
  const structures = [job.request.geometry, job.results.optimized];
  stage.append(canvas);
  box.append(tabs, stage, status);
  const viewer = new MoleculeView(canvas, () => {
    const names = viewer.picks.map((i) => viewer.data.symbols[i - 1] + i).join(" – ");
    const value = viewer.measurement();
    status.textContent = names
      ? names + "   " + (typeof value === "number" ? value.toFixed(2) + "°" : value)
      : "Drag to rotate. Select atoms to measure this geometry.";
  });
  const switchTo = (i) => {
    const chosen = viewer.picks.slice();
    viewer.load(structures[i]);
    chosen.forEach((n) => viewer.select(n));
    Array.from(tabs.children).forEach((tab, k) => tab.classList.toggle("on", k === i));
  };
  tabs.append(
    btn("Initial geometry", () => switchTo(0), ""),
    btn("Optimized geometry", () => switchTo(1), ""),
  );
  switchTo(1);
  return box;
}
function showResult(job) {
  $("alert").hidden = true;
  const s = job.settings,
    r = job.results;
  modal(
    job.title + " · " + names[s.engine],
    node(
      "p",
      kinds[s.kind] +
        (job.cid ? " · CID " + job.cid : " · local") +
        " · " +
        (demo ? "Recorded example" : "Run " + job.id),
    ),
  );
  visibleJob = job;
  const box = $("body");
  if (job.error) {
    box.append(node("p", job.error, "error"));
    return;
  }
  if (!r) {
    box.append(
      node("h2", "Running locally…"),
      node(
        "p",
        "Leave the terminal open. You can close this dialog and return through Results.",
      ),
    );
    return;
  }
  if (!demo) {
    box.append(
      node(
        "small",
        job.completed_at
          ? "Completed " + new Date(job.completed_at).toLocaleString()
          : "Older result · No saved file checksums. Inspect the original evidence before reuse.",
      ),
    );
  }
  box.append(facts([
    ["Starting geometry", preparationName(s, job.request?.identity)],
    ["Environment", environmentName(s)],
  ]));
  if (job.request?.identity?.origin === "Water preparation")
    WaterSetup.evidence(box, job.request.identity);
  if (r.series) {
    box.append(
      facts([
        ["Atoms", r.atoms],
        ["Water molecules", r.waters],
        ["Minimization", r.minimization],
        ["Samples", r.times.length],
      ]),
    );
    if (r.minimization === "constrained_cap_observed")
      box.append(node("p", "A constrained minimization pass reached the iteration cap. Convergence of the packed box is unverified.", "error"));
    const metric = node("select");
    metric.id = "metric";
    metric.setAttribute("aria-label", "Plotted observable");
    const graph = node("div");
    box.append(metric, graph);
    for (const title of Object.keys(r.series)) metric.add(new Option(title, title));
    metric.onchange = () =>
      graph.replaceChildren(chart(r.times, r.series[metric.value], false));
    metric.onchange();
    box.append(
      node(
        "p",
        "Includes startup. These short traces cannot establish equilibration or solubility.",
      ),
    );
  } else {
    const fields = [
      [
        r.energy_kind === "heat_of_formation" ? "Heat of formation" :
          r.energy_kind === "alpb_total_energy" ? "ALPB total energy" : "Energy",
        fmt(r.energy) + " kJ/mol",
      ],
    ];
    if (r.optimized)
      fields.push(["Initial energy", fmt(r.initial) + " kJ/mol"], ["Iterations", r.iterations]);
    box.append(facts(fields));
    if (job.request.identity?.origin === "Classroom water") {
      const expected = Classroom.waterBands[s.basis];
      if (expected && r.wavenumbers?.length === expected.length) {
        box.append(
          node("h3", "Classroom comparison · cm⁻¹"),
          node(
            "p",
            "Computed minus the rounded exercise value, ordered by wavenumber. Ranking alone cannot confirm mode identity.",
          ),
          facts(
            expected.map((value, i) => [
              "Rank " + (i + 1),
              fmt(r.wavenumbers[i]) +
                " − " +
                value.toFixed(3) +
                " = " +
                fmt(r.wavenumbers[i] - value),
            ]),
          ),
          btn("Back to Classroom", ClassroomUI.open),
        );
      }
    }
    if (r.mode_vectors) box.append(exploreModes(job));
    else if (r.wavenumbers) {
      box.append(
        node("h3", "Harmonic wavenumbers · cm⁻¹", "forceLabel"),
        ...r.warnings.map((message) => node("p", message, "error")),
        chart(
          r.wavenumbers.map((_, i) => i + 1),
          r.wavenumbers,
          true,
          true,
        ),
        facts(
          r.wavenumbers.map((value, i) => [
            "Mode " + (i + 1),
            Math.abs(value).toFixed(2) + (value < 0 ? "i cm⁻¹ · imaginary" : " cm⁻¹"),
          ]),
        ),
        node(
          "p",
          "Unscaled harmonic values at the optimized geometry. Bar height shows wavenumber, not IR intensity. CSV contains the signed modes. Forces are in the result JSON.",
        ),
      );
    } else
      box.append(
        node("h3", "Force magnitude · kJ/mol/nm", "forceLabel"),
        chart(
          r.forces.map((_, i) => job.request.geometry.symbols[i] + (i + 1)),
          r.forces.map((v) => Math.hypot(...v)),
          true,
        ),
        node(
          "p",
          s.engine === "MOPAC"
            ? "PM7 heat of formation uses a different reference from total electronic energy."
            : "Compare total energies only for compatible models, charges and geometries.",
        ),
      );
    if (r.optimized)
      box.append(
        compareGeometry(job),
        btn("Save optimized XYZ", () => download("optimized-nm.xyz", asXYZ(r.optimized))),
        fold("Optimized geometry (nm)", JSON.stringify(r.optimized, null, 2)),
      );
  }
  const actions = node("div", "", "line");
  actions.append(
    btn("Export CSV", () => download("kidepolku-" + job.id + ".csv", job.csv)),
    btn("Result + provenance", () => download("kidepolku-" + job.id + ".json", job)),
  );
  actions.append(btn("AI disclosure", () => Learning.forResult(job)));
  actions.append(btn("Add to project", () => ProjectsUI.open(job.id)));
  if (!demo) actions.append(btn("Back to results", () => { $("modal").close(); StudioResults.open(); }));
  box.append(actions, fold("Calculation settings", JSON.stringify(s, null, 2)));
}
let syncNumber = 0;
// Find the calculations of this session that still run, also after a reload.
async function syncHistory() {
  const request = ++syncNumber;
  const { rows } = await api("history");
  if (request !== syncNumber) return;
  const previous = jobs;
  jobs = rows.map((row) => {
    if (row.state !== "running") return row;
    const current = previous.find((item) => item.id === row.id);
    if (current) return current;
    const job = { id: row.id, settings: row.settings, cid: row.cid, title: row.title };
    busy = true;
    updateRun();
    poll(job);
    return job;
  });
  countJobs();
}
async function openSaved(item, row) {
  if (demo || (!item.state && !item.results)) return showResult(item);
  if (row) row.disabled = true;
  try {
    showResult(await api(item.state === "failed" ? "result" : "reopen", { id: item.id }));
  } catch (e) {
    modal("Run " + item.id, failure(e));
  } finally {
    if (row) row.disabled = false;
  }
}
// The portable preview has recorded examples and no folder of results.
function historyList() {
  modal("Recorded examples");
  for (const job of jobs) {
    const row = btn("", () => showResult(job), "result-row");
    row.append(node("span", job.title + " · " + names[job.settings.engine]), node("small", kinds[job.settings.kind]));
    $("body").append(row);
  }
}
$("history").onclick = () => StudioResults.open();
async function init() {
  catalog = await api("init");
  $("open-engines").hidden = !!demo;
  $("engine-help").hidden = !!demo;
  $("open-engines").disabled = !!demo;
  $("open-engines").onclick = () => StudioEngines.open();
  $("engine-help").onclick = () => StudioEngines.open($("engine").value);
  for (const [value, name] of Object.entries(catalog.solvents || {}))
    $("implicitSolvents").append(new Option(name + " · ALPB", value));
  $("open-water-protocol").hidden = !!demo;
  $("open-water-protocol").onclick = () => WaterSetup.open();
  $("solvent").value = "";
  $("online-search").hidden = !!demo || catalog.offline;
  $("online-search").onclick = () => StudioDatabases.open("all");
  $("exact").checked = !demo;
  $("liveNames").checked = false;
  $("localOnlyRow").hidden = !!demo;
  $("localOnly").checked = false;
  $("liveRow").hidden = !!demo || catalog.offline;
  $("status").textContent = demo
    ? "Offline preview"
    : catalog.offline
      ? "Offline session"
      : "Local session";
  $("source").textContent = demo
    ? "Preview · six saved PubChem records"
    : catalog.offline
      ? "Local + cached pages"
      : "Local + public PubChem";
  if (demo) {
    jobs = demo.jobs;
    countJobs();
    $("seed").disabled = true;
    $("help").onclick = () =>
      modal(
        "Portable preview",
        node(
          "p",
          "Inspect the six saved compounds, rotate them and select atoms. The Results tab contains actual recorded local calculations. Install Studio to search PubChem or run your own.",
        ),
        node("pre", "kidepolku studio"),
      );
    $("review").firstChild.textContent = "Preview settings";
    $("local").textContent = "Install Studio to run locally";
    $("query").placeholder = "Search six examples";
  }
  if (!demo) await syncHistory().catch(() => {});
  setEngines();
  examples();
  await choose(rows[0]);
  StudioModes.init();
  if (!demo) StudioLanguage.init();
  StudioHome.init();
}
if (typeof StudioText !== "undefined") StudioText.init();
// The menu opens at once. Its parts wake up when the session has answered.
StudioPages.init();
init().catch((err) => {
  $("message").textContent = err.message;
  $("status").textContent = "Disconnected";
});
