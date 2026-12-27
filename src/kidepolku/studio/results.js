"use strict";

// One list of all results: simulations, simple fluids and single calculations.
const StudioResults = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);
  const say = (tag, text, ...values) => node(tag, t(text, ...values));
  const raw = (tag, text, cls = "") => {
    const item = node(tag, text, ("raw " + cls).trim());
    item.dir = "ltr";
    return item;
  };
  const types = {
    simulation: "Simulation", fluid: "Simple fluid", solution: "Molecule in water", protein: "Protein in water",
    water: "Molecule in water", point: "Energy", energy: "Energy", optimize: "Geometry", frequencies: "Vibrations",
    infrared: "Infrared spectrum",
  };
  let asked = 0, filter = "", kept = null;

  const day = (text) => new Date(text).toLocaleString(StudioText.lang() === "ar" ? "ar-u-nu-latn" : undefined,
    { dateStyle: "medium", timeStyle: "short" });

  async function load() {
    return demo ? { rows: [], skipped: 0 } : api("results");
  }

  // Open one row where it belongs. Nothing is calculated again.
  async function show(row) {
    if (row.route === "run") return openSaved({ id: row.id, state: row.state, title: row.title, settings: {} });
    if (row.route === "fluid") return StudioFluids.open(row.id);
    StudioPages.show("results-page");
    const root = $("results-page"), out = node("div", "", "lang-panel result-view");
    const back = btn("All results", () => page(), "link result-back");
    root.replaceChildren(back, out);
    root.scrollTop = 0;
    kept = row;
    out.append(say("p", "Opening…"));
    try { StudioLanguage.results(out, await api("language-open", { id: row.id }), row.title); }
    catch (e) { out.replaceChildren(failure(e)); }
    back.focus();
  }

  function line(row) {
    const b = node("button", "", "result-line");
    b.type = "button";
    const what = node("span", "", "result-what");
    what.append(raw("strong", row.title), say("small", types[row.kind] || row.kind || "Study"));
    const more = node("span", "", "result-more");
    more.append(raw("span", row.engines.join(", ") || "–"), node("small", day(row.date)));
    const open = say("span", "Open");
    open.className = "db-open";
    b.append(what, more, open);
    b.onclick = () => show(row);
    return b;
  }

  // The last few, for the first page.
  async function recent(out) {
    const mine = {};
    out.asking = mine;
    let found;
    try { found = await load(); } catch (e) { out.append(failure(e)); return; }
    if (out.asking !== mine) return;
    if (!found.rows.length) out.append(say("p", "None yet. Your finished simulations appear here."));
    for (const row of found.rows.slice(0, 5)) out.append(line(row));
    if (found.rows.length > 5) out.append(btn("All results", () => page(), "link"));
  }

  // Calculations of this session that are not finished, or that failed.
  function unfinished() {
    return jobs.filter((job) => !job.results && !["saved", "legacy"].includes(job.state)).map((job) => {
      const b = node("button", "", "result-line");
      b.type = "button";
      const what = node("span", "", "result-what");
      what.append(raw("strong", job.title), say("small", job.error || job.state === "failed" ? "Failed" : "Running"));
      b.append(what);
      b.onclick = () => openSaved(job, b);
      return b;
    });
  }

  async function page() {
    if (demo) return historyList();
    if ($("modal").open) $("modal").close();
    StudioPages.show("results-page");
    kept = null;
    const mine = ++asked, root = $("results-page");
    const head = node("section", "", "result-head"), list = node("section", "", "result-list");
    const search = node("input");
    Object.assign(search, { type: "search", value: filter, placeholder: t("Name, engine or type"), autocomplete: "off" });
    search.setAttribute("aria-label", t("Find a result"));
    head.append(say("h1", "Results"), search);
    root.replaceChildren(head, list);
    list.append(say("p", "Loading…"));
    let found;
    try { [found] = await Promise.all([load(), syncHistory()]); }
    catch (e) { if (mine === asked) list.replaceChildren(failure(e)); return; }
    if (mine !== asked || kept) return;
    const draw = () => {
      filter = search.value;
      const words = filter.trim().toLowerCase();
      const fits = (row) => [row.title, row.id, t(types[row.kind] || ""), types[row.kind] || "", ...row.engines]
        .join(" ").toLowerCase().includes(words);
      const rows = found.rows.filter(fits);
      list.replaceChildren(...(words ? [] : unfinished()), ...rows.map(line));
      if (!found.rows.length && !list.childElementCount)
        list.append(say("p", "None yet. Your finished simulations appear here."),
          btn("Find a molecule or a protein", () => StudioDatabases.page(), "light"));
      else if (!rows.length && words) list.append(say("p", "No matching results."));
      if (found.skipped)
        list.append(node("p", t("{0} folders could not be read. Their files are still there.", found.skipped), "result-note"));
    };
    search.oninput = draw;
    draw();
  }

  function redraw() {
    if ($("results-page").hidden) return;
    if (kept) show(kept);
    else page();
  }
  return { open: page, recent, show, redraw };
})();
