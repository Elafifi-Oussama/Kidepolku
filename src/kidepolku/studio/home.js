"use strict";

// One place that decides which page is shown. The four pages of the header and the
// parts of the More menu share it, so there is always one way to each of them.
const StudioPages = (() => {
  const pages = { "first-page": "go-home", "search-page": "go-search", "simulate-page": "go-simulate",
    "results-page": "history", language: "language-tab", toolbox: "toolbox-tab", work: "work" };
  let now = "work", before = "first-page";

  function show(name, remember = true) {
    for (const [page, tab] of Object.entries(pages)) {
      if (page !== "work") $(page).hidden = page !== name;
      $(tab).classList.toggle("current", page === name);
      if (page === name) $(tab).setAttribute("aria-current", "page");
      else $(tab).removeAttribute("aria-current");
    }
    document.body.classList.toggle("writing", name !== "work");
    if (name === now) return;
    before = now;
    now = name;
    // The Back button of the browser goes to the page before, not out of Studio.
    if (remember) try { window.history.pushState({ page: name }, ""); } catch { /* A preview file. */ }
  }

  function menu(open) {
    $("more-menu").hidden = !open;
    $("more").setAttribute("aria-expanded", String(open));
  }

  function init() {
    const box = $("more-menu"), more = $("more");
    const rows = () => [...box.querySelectorAll("button")].filter((b) => !b.disabled && b.checkVisibility());
    more.onclick = () => {
      menu(box.hidden);
      if (!box.hidden) rows()[0]?.focus();
    };
    // Every choice closes the menu first, so a dialog gets the focus after it.
    box.addEventListener("click", (e) => { if (e.target.closest("button")) menu(false); }, true);
    box.addEventListener("keydown", (e) => {
      const step = { ArrowDown: 1, ArrowUp: -1 }[e.key];
      if (!step) return;
      e.preventDefault();
      const all = rows(), at = all.indexOf(document.activeElement);
      all[(at + step + all.length) % all.length]?.focus();
    });
    document.addEventListener("keydown", (e) => {
      if (e.key !== "Escape" || box.hidden) return;
      e.stopPropagation();
      menu(false);
      more.focus();
    }, true);
    document.addEventListener("pointerdown", (e) => {
      if (!box.hidden && !box.contains(e.target) && !more.contains(e.target)) menu(false);
    });
    $("work").addEventListener("click", () => show("work"));
    try { window.history.replaceState({ page: now }, ""); } catch { /* A preview file. */ }
    window.addEventListener("popstate", (e) => {
      if ($("modal").open) $("modal").close();
      if (Object.hasOwn(pages, e.state?.page)) show(e.state.page, false);
    });
  }
  return { init, show, back: () => show(before), now: () => now };
})();

const StudioHome = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);
  const say = (tag, text, ...values) => node(tag, t(text, ...values));
  const raw = (tag, text, cls = "") => {
    const item = node(tag, text, ("raw " + cls).trim());
    item.dir = "ltr";
    return item;
  };
  // Densities in g/cm3 near 300 K. The barostat finds the right one in an NPT run.
  const known = {
    water: { label: "Water (SPC/E)", lines: ["model: SPC/E"], mass: 18.015, density: 0.997 },
    methanol: { label: "Methanol", smiles: "CO", mass: 32.04, density: 0.787 },
    ethanol: { label: "Ethanol", smiles: "CCO", mass: 46.07, density: 0.785 },
    acetone: { label: "Acetone", smiles: "CC(C)=O", mass: 58.08, density: 0.784 },
    benzene: { label: "Benzene", smiles: "c1ccccc1", mass: 78.11, density: 0.874 },
    own: { label: "Your own molecule (SMILES)", smiles: "", mass: 0, density: 0.9 },
  };
  let info, rows, form = {}, fill, extras;

  function study() {
    const out = ["study: simulation", ""];
    let volume = 0, weight = 0;
    for (const r of rows) {
      const kind = known[r.kind];
      const name = r.kind === "own" ? (r.name || "mine") : r.kind;
      out.push(`molecule ${name}: ${r.count}`);
      if (kind.lines) out.push(...kind.lines.map((x) => "  " + x));
      else out.push("  smiles: " + (r.smiles || kind.smiles || "CCO"), "  forcefield: openff-2.2.1", "  charges: Gasteiger");
      out.push("");
      const mass = (kind.mass || 80) * r.count;
      weight += mass;
      volume += mass / kind.density;
    }
    // A little space at the start. The first stage or the barostat closes it.
    out.push(`density: ${(0.95 * weight / volume).toFixed(3)} g/cm3`, `cutoff: ${form.cutoff.value} nm`,
      `temperature: ${form.temperature.value} K`, "", "stage warm: 5 ps", "  ensemble: NVT");
    out.push(`stage run: ${form.time.value} ps`, "  ensemble: " + form.ensemble.value);
    if (form.ensemble.value === "NPT") out.push(`  pressure: ${form.pressure.value} bar`);
    out.push("");
    const first = rows[0].kind === "own" ? (rows[0].name || "mine") : rows[0].kind;
    if (first === "water") out.push("rdf: water.O water.O");
    if (form.msd?.checked) out.push(`tool msd: -sel ${first}${first === "water" ? "_O" : ""}`);
    if (form.hbond?.checked) out.push(`tool hbond: -r ${first} -t ${first}`);
    out.push("engine: " + form.engine.value);
    return out.join("\n") + "\n";
  }

  function builder() {
    rows = [{ kind: "water", count: 300 }];
    const box = node("section", "", "home-build");
    const list = node("div", "", "home-molecules");
    const text = raw("pre", "");
    const input = (type, value, more = {}) => {
      const x = node("input");
      Object.assign(x, { type, value, ...more });
      x.oninput = refresh;
      return x;
    };
    const pickOne = (pairs, value) => {
      const x = node("select");
      for (const [v, label] of pairs) x.add(new Option(label, v));
      x.value = value;
      x.onchange = refresh;
      return x;
    };
    const label = (title, control, id) => {
      const item = node("label");
      control.id = "build-" + id;
      item.append(say("span", title), control);
      form[id] = control;
      return item;
    };
    const ready = (name) => info?.engines.find((e) => e.engine === name)?.installed;
    form = {};
    const grid = node("div", "", "home-form");
    grid.append(
      label("Temperature (K)", input("number", 300, { min: 1, step: 1 }), "temperature"),
      label("Conditions", pickOne([["NVT", t("Fixed volume (NVT)")], ["NPT", t("Fixed pressure (NPT)")]], "NPT"), "ensemble"),
      label("Pressure (bar)", input("number", 1, { min: 0.1, step: 0.1 }), "pressure"),
      label("Time after warming (ps)", input("number", 20, { min: 1, step: 1 }), "time"),
      label("Cutoff (nm)", input("number", 0.8, { min: 0.5, max: 1.4, step: 0.1 }), "cutoff"),
      label("Engine", pickOne([["all", t("All installed engines")], ["LAMMPS", "LAMMPS"], ["OpenMM", "OpenMM"], ["GROMACS", "GROMACS"]], "all"), "engine"));
    const extra = node("div", "", "home-extra");
    // Two tools of GROMACS, once it is known that GROMACS is here.
    extras = () => {
      if (!ready("GROMACS") || extra.childElementCount) return;
      for (const [id, title] of [["msd", "Diffusion"], ["hbond", "Hydrogen bonds"]]) {
        const item = node("label", "", "check");
        const x = input("checkbox", "");
        x.onchange = refresh;
        x.id = "build-" + id;
        form[id] = x;
        item.append(x, say("span", title));
        extra.append(item);
      }
    };
    extras();
    function molecules() {
      list.replaceChildren(...rows.map((r, i) => {
        const line = node("div", "", "home-molecule");
        const kind = pickOne(Object.entries(known).map(([k, v]) => [k, t(v.label)]), r.kind);
        kind.setAttribute("aria-label", t("Molecule"));
        kind.onchange = () => { r.kind = kind.value; molecules(); refresh(); };
        const count = input("number", r.count, { min: 1, max: 20000, step: 1 });
        count.setAttribute("aria-label", t("Number of molecules"));
        count.oninput = () => { r.count = Number(count.value) || 1; refresh(); };
        line.append(count, raw("span", "×"), kind);
        if (r.kind === "own") {
          const smiles = input("text", r.smiles || "", { placeholder: "SMILES: CCO", dir: "ltr", maxLength: 200 });
          smiles.setAttribute("aria-label", "SMILES");
          smiles.oninput = () => { r.smiles = smiles.value.trim(); refresh(); };
          const name = input("text", r.name || "mine", { dir: "ltr", maxLength: 20, pattern: "[A-Za-z][A-Za-z0-9_-]*" });
          name.setAttribute("aria-label", t("Name of the molecule"));
          name.oninput = () => { r.name = name.value.trim(); refresh(); };
          line.append(name, smiles);
        }
        if (rows.length > 1) line.append(btn("Remove", () => { rows.splice(i, 1); molecules(); refresh(); }));
        return line;
      }));
    }
    function refresh() {
      form.pressure.closest("label").hidden = form.ensemble.value !== "NPT";
      text.textContent = study();
    }
    const add = btn("Add a molecule", () => {
      const free = Object.keys(known).find((k) => k !== "own" && !rows.some((r) => r.kind === k)) || "own";
      rows.push({ kind: free, count: 10 });
      molecules();
      refresh();
    });
    const same = node("details", "", "home-text");
    const go = btn("Check and open", () => StudioLanguage.open(study(), true), "primary");
    go.id = "build-go";
    same.append(say("summary", "The same study as text"), text);
    box.append(say("h2", "Build a simulation"), list, add, grid, extra, go, same);
    molecules();
    refresh();
    fill = (kept, typed) => {
      rows = kept;
      for (const [k, v] of Object.entries(typed))
        if (form[k]) form[k][form[k].type === "checkbox" ? "checked" : "value"] = v;
      molecules();
      refresh();
    };
    return box;
  }

  function engines() {
    const box = node("section", "", "home-engines");
    box.append(say("h3", "Engines on this computer"));
    const table = node("table");
    for (const e of info.engines) {
      const row = node("tr", "", e.installed ? "here" : "away");
      const b = raw("button", e.engine, "link");
      b.type = "button";
      b.onclick = () => StudioToolbox.open({ engine: e.engine, text: "", topic: "" });
      const name = node("td");
      name.append(b);
      row.append(name, node("td", t(e.installed ? "Installed" : "Not installed")), node("td", t("{0} tools", e.count.toLocaleString("en-US"))));
      table.append(row);
    }
    box.append(table);
    return box;
  }

  function topics() {
    const box = node("section", "", "home-topics");
    const chips = node("div", "", "tool-chips");
    for (const x of info.topics) {
      const b = node("button", x[StudioText.lang()], "tool-chip");
      b.type = "button";
      b.onclick = () => StudioToolbox.open({ topic: x.id, text: "", engine: "" });
      chips.append(b);
    }
    box.append(say("h3", "What do you want to calculate?"), chips,
      btn("All tools of the engines", () => StudioToolbox.open({ topic: "", text: "", engine: "" }), "link"));
    return box;
  }

  function build() {
    const root = $("first-page");
    const find = node("section", "", "home-find");
    find.append(say("h1", "Find a molecule or a protein"), StudioDatabases.box());
    const last = node("section", "", "home-last");
    last.append(say("h2", "Recent results"));
    StudioResults.recent(last);
    const work = node("div", "", "home-work");
    work.append(builder(), last);
    root.replaceChildren(find, work);
    if (info) more();
  }

  function more() {
    document.querySelector(".home-more")?.remove();
    const box = node("details", "", "home-more");
    const both = node("div", "", "home-low");
    both.append(topics(), engines());
    box.append(say("summary", "Engines and topics"), both);
    $("first-page").append(box);
  }

  async function open() {
    if ($("modal").open) $("modal").close();
    StudioPages.show("first-page");
    // A half-filled form is kept. Only the results may have changed.
    if ($("first-page").childElementCount) {
      const last = document.querySelector(".home-last");
      last.replaceChildren(say("h2", "Recent results"));
      StudioResults.recent(last);
    } else build();
    StudioDatabases.focus($("first-page"));
    if (demo || info) return;
    try { info = await api("tools-shelves"); } catch { return; /* The page works without the list. */ }
    extras();
    more();
  }

  const values = () => Object.fromEntries(Object.entries(form)
    .map(([k, x]) => [k, x.type === "checkbox" ? x.checked : x.value]));

  function init() {
    for (const id of ["go-home", "go-search", "go-simulate", "history", "toolbox-tab"]) $(id).disabled = false;
    $("toolbox-tab").onclick = () => StudioToolbox.open();
    $("go-home").onclick = open;
    $("go-search").onclick = () => StudioDatabases.page();
    $("go-simulate").onclick = () => StudioSimulate.open();
    const brand = document.querySelector(".brand");
    brand.title = t("Home");
    brand.tabIndex = 0;
    brand.setAttribute("role", "button");
    brand.onclick = open;
    brand.onkeydown = (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); open(); } };
    if (location.pathname === "/home") open();
  }
  // The form keeps what was typed when the language changes.
  function redraw() {
    if (!$("first-page").childElementCount) return;
    const kept = rows, typed = values();
    build();
    fill(kept, typed);
  }
  return { init, open, redraw };
})();
