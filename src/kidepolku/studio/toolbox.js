"use strict";

// Every tool of every engine in one list. The engines describe themselves. GROMACS tools
// run here on any finished study. The others go into a study as native lines.
const StudioToolbox = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);
  const routes = {
    word: ["Checked", "Kidepolku writes this itself and checks it."],
    written: ["Written", "Kidepolku writes this itself. It was never compared with an independent result."],
    program: ["Runs here", "Kidepolku starts it and keeps its files. It does not check the result."],
    native: ["Native line", "Write it in a study. The line reaches the engine unchanged, and a general check measures its effect."],
    script: ["Python", "Use it in your own Python script."],
    input: ["Input file", "Write it in the engine's own input file, then start the engine with: kidepolku tool"],
  };
  const starts = { CP2K: "cp2k -- -i mine.inp", Psi4: "psi4 -- mine.dat", NWChem: "nwchem -- mine.nw",
    DFTBPlus: "dftb+", MOPAC: "mopac -- mine.mop", ORCA: "orca -- mine.inp" };
  let shelves, state = { text: "", engine: "", topic: "", start: 0 }, rows = [], total = 0, asked = 0, chosen;
  const parts = {};

  const raw = (tag, text, cls = "") => {
    const item = node(tag, text, ("raw " + cls).trim());
    item.dir = "ltr";
    return item;
  };
  const say = (tag, text, ...values) => node(tag, t(text, ...values));

  function snippet(tool) {
    const line = {
      fix: `fix mine all ${tool.name} `, compute: `compute mine all ${tool.name}`,
      dump: `dump mine all ${tool.name} 100 mine.out`, region: `region mine ${tool.name} `,
      "mdp option": `${tool.name} = `, command: `${tool.name} `,
      force: `force = mm.${tool.name}()\n  system.addForce(force)`,
    }[tool.kind] || `${tool.kind} ${tool.name} `;
    return `native ${tool.engine}:\n  ${line}`;
  }

  function chip(text, on, fn, cls = "") {
    const b = node("button", text, ("tool-chip " + cls).trim());
    b.type = "button";
    b.setAttribute("aria-pressed", on);
    b.onclick = fn;
    return b;
  }

  function filters() {
    const all = shelves.engines.reduce((n, e) => n + e.count, 0);
    parts.engines.replaceChildren(chip(t("All") + " " + all.toLocaleString("en-US"), !state.engine,
      () => pick({ engine: "" })), ...shelves.engines.map((e) => {
      const b = chip(e.engine + " " + e.count, state.engine === e.engine,
        () => pick({ engine: state.engine === e.engine ? "" : e.engine }), e.installed ? "here" : "away");
      b.title = e.installed ? t("Installed") + " " + e.version : t("Not installed on this computer");
      return b;
    }));
    parts.topics.replaceChildren(...shelves.topics.map((x) => chip(x[StudioText.lang()],
      state.topic === x.id, () => pick({ topic: state.topic === x.id ? "" : x.id, text: "" }))));
  }

  function pick(change) {
    state = { ...state, start: 0, ...change };
    if (change.text !== undefined) parts.search.value = change.text;
    filters();
    find();
  }

  async function find(more = false) {
    const mine = ++asked;
    if (!more) parts.list.replaceChildren(say("p", "Searching…"));
    let found;
    try { found = await api("tools-search", state); }
    catch (e) { if (mine === asked) parts.list.replaceChildren(node("div", e.message, "error raw")); return; }
    if (mine !== asked) return;
    rows = more ? rows.concat(found.rows) : found.rows;
    total = found.total;
    list();
  }

  function list() {
    parts.count.textContent = t("{0} tools", total.toLocaleString("en-US"));
    parts.list.replaceChildren(...rows.map((tool) => {
      const b = node("button", "", "tool-row");
      b.type = "button";
      b.setAttribute("aria-pressed", chosen === tool);
      const head = node("span", "", "tool-head");
      head.append(raw("b", tool.name), raw("small", tool.engine + " · " + tool.kind),
        node("em", t(routes[tool.route][0]), tool.route));
      b.append(head);
      if (tool.summary) b.append(raw("span", tool.summary, "tool-about"));
      b.onclick = () => { chosen = tool; list(); about(tool); };
      return b;
    }));
    if (!rows.length) parts.list.append(say("p", "Nothing matches. Try another word, in English or Arabic, or choose a topic."));
    if (rows.length < total)
      parts.list.append(btn("Show more", () => { state.start = rows.length; find(true); }));
  }

  async function about(tool) {
    const out = parts.about;
    const facts = node("p", "", "tool-facts");
    facts.append(raw("span", tool.engine + " · " + tool.kind), document.createTextNode(" "),
      node("em", t(routes[tool.route][0]), tool.route));
    const link = node("a", t("Manual of the engine"));
    Object.assign(link, { href: tool.manual, target: "_blank", rel: "noreferrer noopener" });
    out.replaceChildren(raw("h2", tool.name), facts);
    if (tool.summary) out.append(raw("p", tool.summary));
    out.append(say("p", routes[tool.route][1]));
    if (tool.words) {
      const line = node("p");
      line.append(say("span", "Word of the study"), document.createTextNode(": "), raw("code", tool.words));
      out.append(line);
    }
    if (!tool.installed)
      out.append(node("div", t("{0} is not installed on this computer.", tool.engine) + " " +
        t("The list comes from another computer, so you can read it here and use it where the engine is installed."), "lang-note"));
    const body = node("div");
    out.append(body, link);
    parts.about.scrollIntoView({ block: "nearest" });
    if (tool.route === "native") {
      const text = snippet(tool);
      body.append(raw("pre", text), btn("Put it into my study", () => StudioLanguage.insert(text)),
        say("p", "Complete the line with the manual. Press Check before you run."));
      return;
    }
    if (tool.route === "script") {
      body.append(raw("pre", tool.engine === "PySCF" ? `from pyscf import ${tool.name}` : `from openmm.app import ${tool.name}`));
      return;
    }
    if (tool.engine !== "GROMACS" || tool.kind !== "command") {
      const start = tool.engine === "QuantumEspresso" ? `${tool.name} -- -i mine.in`
        : tool.engine === "XTB" ? `xtb -- mine.xyz ${tool.name}` : starts[tool.engine];
      if (start && !tool.words) body.append(raw("pre", "kidepolku tool " + start));
      return;
    }
    let more;
    try { more = await api("tools-about", { engine: tool.engine, kind: tool.kind, name: tool.name }); }
    catch (e) { body.append(node("div", e.message, "error raw")); return; }
    if (chosen !== tool) return;
    if (more.runs) form(body, tool, more);
    if (more.text) {
      const item = node("details");
      item.append(say("summary", "Description by GROMACS"), raw("div", more.text, "tool-text"));
      const options = node("details");
      const table = node("table");
      for (const o of more.options) {
        const row = node("tr");
        row.append(raw("td", o.flag), raw("td", o.default), raw("td", o.about));
        table.append(row);
      }
      const scroll = node("div", "", "lang-table");
      scroll.append(table);
      options.append(say("summary", "Options"), scroll);
      body.append(item, options);
    }
  }

  function form(body, tool, more) {
    if (!shelves.studies.length) {
      const box = node("div", "", "lang-note");
      box.append(say("p", "This tool reads a finished simulation. Run one first, then come back."),
        btn("Open the simulation page", () => StudioLanguage.open()));
      body.append(box);
      return;
    }
    const study = node("select"), engine = node("select");
    study.id = "tool-study";
    engine.id = "tool-engine";
    for (const s of shelves.studies) study.add(new Option(s.id + " · " + s.title, s.id));
    const options = node("input"), groups = node("input");
    options.id = "tool-options";
    groups.id = "tool-groups";
    for (const x of [options, groups]) Object.assign(x, { type: "text", dir: "ltr", spellcheck: false, maxLength: 500, autocomplete: "off" });
    const has = (flag) => more.options.some((o) => o.flag === flag);
    const names = node("p", "", "tool-groups");
    const current = () => shelves.studies.find((s) => s.id === study.value);
    let into = has("-sel") || has("-surface") || has("-r") ? options : groups;
    const fill = () => {
      const s = current();
      const kept = engine.value;
      engine.replaceChildren(...s.engines.map((e) => new Option(e, e)));
      if (s.engines.includes(kept)) engine.value = kept;
      names.replaceChildren(say("span", "Groups of this study"), document.createTextNode(": "),
        ...s.groups.slice(0, 40).map((g) => {
          const b = raw("button", g, "tool-chip");
          b.type = "button";
          b.onclick = () => { into.value = (into.value + " " + g).trim(); into.focus(); };
          return b;
        }));
      const heavy = s.groups.find((g) => /_O/.test(g)) || s.groups[1] || "System";
      const second = s.groups[1] || "System";
      options.value = tool.name === "hbond" ? `-r ${second} -t ${second}`
        : tool.name === "rdf" ? `-ref ${heavy} -sel ${heavy}`
        : has("-surface") ? `-surface ${second}`
        : has("-sel") ? `-sel ${heavy}` : "";
      groups.value = !has("-sel") && !has("-surface") && !has("-r") ? `${second} ${second}` : "";
    };
    options.onfocus = () => { into = options; };
    groups.onfocus = () => { into = groups; };
    study.onchange = fill;
    const label = (text, control) => {
      const box = node("label");
      box.append(say("span", text), control);
      return box;
    };
    const grid = node("div", "", "tool-form");
    grid.append(label("Finished study", study), label("Engine that ran it", engine),
      label("Options", options), label("Groups, in the order the tool asks", groups), names);
    const out = node("div", "", "tool-out");
    out.setAttribute("aria-live", "polite");
    const go = btn("Run tool", async () => {
      go.disabled = true;
      out.replaceChildren(say("p", "Running…"));
      try {
        show(out, await api("tools-run", { study: study.value, engine: engine.value, name: tool.name,
          options: options.value.trim(), groups: groups.value.trim() }));
      } catch (e) { out.replaceChildren(node("div", e.message, "error raw")); }
      go.disabled = false;
    }, "primary");
    go.id = "tool-run";
    const put = btn("Put it into my study", () => {
      const lines = [`tool ${tool.name}: ${options.value.trim()}`.trim()];
      if (groups.value.trim()) lines.push("  groups: " + groups.value.trim());
      StudioLanguage.insert(lines.join("\n"));
    });
    const actions = node("div", "", "lang-actions");
    actions.append(put, go);
    body.append(grid, actions, out);
    fill();
  }

  function draw(out, plots) {
    const colors = ["#00896f", "#c4560a", "#4a5fc1", "#8a3fa0", "#5f6b2d", "#a33a3a", "#28748c", "#6b5b4a"];
    const dash = ["", "7 4", "2 4", "9 3 2 3", "", "7 4", "2 4", "9 3 2 3"];
    for (const p of plots) {
      const box = node("div");
      box.dir = "ltr";
      const [xs, ...ys] = p.columns;
      if (xs.length < 2) continue;
      const title = (p.title || p.file) + (p.y ? " · " + p.y : "");
      box.append(StudioFluids.lines(ys.map((c, i) => ({ name: p.names[i] || p.file.replace(".xvg", ""),
        color: colors[i], dash: dash[i], xs, ys: c })), p.x || " ", title));
      out.append(box);
    }
  }

  function show(out, run) {
    out.replaceChildren(node("h3", t("Result of {0}", run.name)));
    if (run.lines.length) out.append(raw("pre", run.lines.join("\n"), "tool-lines"));
    draw(out, run.plots);
    out.append(say("p", "Calculated by GROMACS. Kidepolku passed the files and did not check the result."));
    const item = node("details");
    item.append(say("summary", "Command, files and messages"), raw("pre", run.command + "\n\n" + run.files.join("\n") + "\n\n" + run.screen));
    const where = node("p");
    where.append(say("span", "Saved in"), document.createTextNode(" "), raw("code", run.folder));
    out.append(item, where);
  }

  function build() {
    const root = $("toolbox");
    const side = node("section", "", "tool-side");
    side.setAttribute("aria-label", t("All tools of the engines"));
    parts.about = node("section", "", "tool-detail");
    parts.about.setAttribute("aria-label", t("Chosen tool"));
    parts.search = node("input");
    Object.assign(parts.search, { type: "search", id: "tool-search", maxLength: 80, value: state.text,
      placeholder: t("Search, for example viscosity or msd"), autocomplete: "off" });
    parts.search.setAttribute("aria-label", t("Search the tools"));
    let wait;
    parts.search.oninput = () => {
      clearTimeout(wait);
      wait = setTimeout(() => pick({ text: parts.search.value.trim(), topic: "" }), 180);
    };
    parts.engines = node("div", "", "tool-chips");
    parts.topics = node("div", "", "tool-chips");
    parts.count = node("b", "", "tool-count");
    parts.count.setAttribute("role", "status");
    parts.list = node("div", "", "toolbox-list");
    const topics = node("details");
    topics.open = !state.text;
    topics.append(say("summary", "What do you want to calculate?"), parts.topics);
    side.append(say("h1", "All tools of the engines"), parts.search, parts.engines, topics, parts.count, parts.list);
    parts.about.replaceChildren(say("h2", "Choose a tool"),
      say("p", "Each engine describes its own tools. Choose one to read what it does and how to use it here."));
    const key = node("dl", "", "tool-key");
    for (const [name, [label, text]] of Object.entries(routes)) {
      const dt = node("dt");
      dt.append(node("em", t(label), name));
      key.append(dt, say("dd", text));
    }
    parts.about.append(key);
    root.replaceChildren(side, parts.about);
  }

  async function open(change = {}) {
    if ($("modal").open) $("modal").close();
    StudioPages.show("toolbox");
    if (demo) {
      $("toolbox").replaceChildren(node("p", "Start the installed app to use the tools."), raw("pre", "kidepolku studio"));
      return;
    }
    const back = parts.list && !Object.keys(change).length;
    if (!back) $("toolbox").replaceChildren(node("p", t("Asking the engines for their tools…")));
    try { shelves = await api("tools-shelves"); }
    catch (e) { $("toolbox").replaceChildren(failure(e)); parts.list = null; return; }
    // Coming back keeps the search, and a study that finished since then can be chosen.
    if (back) { if (chosen) about(chosen); return; }
    if (Object.keys(change).length) state = { text: "", engine: "", topic: "", start: 0, ...change };
    build();
    filters();
    find();
  }

  function redraw() {
    if (!shelves || !parts.list) return;
    build();
    filters();
    list();
    if (chosen) about(chosen);
  }
  return { open, redraw, draw, shelves: () => shelves };
})();
