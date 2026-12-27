"use strict";

// The text on the left is the study. Every button sends that text to the local server,
// which checks it with the same parser as the command line.
const StudioLanguage = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);
  const metrics = {
    temperature_K: "Temperature (K)",
    pressure_MPa: "Pressure (MPa)",
    potential_kJ_mol: "Potential energy of the box (kJ/mol)",
    kinetic_kJ_mol: "Kinetic energy of the box (kJ/mol)",
    density_g_cm3: "Density (g/cm³)",
  };
  const titles = {
    simulation: "Any mixture of molecules",
    fluid: "Simple fluid",
    energy: "Energy and forces of a molecule",
    infrared: "Geometry and infrared spectrum",
    solution: "One molecule in water",
    protein: "Protein in water",
  };
  let startView, options, ticket, running, last, built = false, engine = "";
  const parts = {};

  const raw = (tag, text, cls = "") => {
    const item = node(tag, text, ("raw " + cls).trim());
    item.dir = "ltr";
    return item;
  };
  const say = (tag, text, ...values) => {
    const item = node(tag, t(text, ...values));
    return item;
  };

  function tab(name) {
    for (const b of parts.tabs.children)
      b.setAttribute("aria-selected", b.dataset.tab === name);
    for (const p of parts.panels.children) p.hidden = p.dataset.tab !== name;
    return [...parts.panels.children].find((p) => p.dataset.tab === name);
  }

  function changed() {
    ticket = null;
    parts.run.disabled = true;
    const count = parts.text.value.split("\n").length;
    parts.lines.textContent = Array.from({ length: count }, (_, i) => i + 1).join("\n");
    parts.lines.scrollTop = parts.text.scrollTop;
    try { sessionStorage.setItem("kidepolku.studio.study", parts.text.value); } catch { /* Kept in the page only. */ }
    hint();
  }

  function hint() {
    const before = parts.text.value.slice(0, parts.text.selectionStart);
    const line = parts.text.value.split("\n")[before.split("\n").length - 1] || "";
    const word = (line.match(/^\s*([A-Za-z0-9]+)/) || [])[1]?.toLowerCase();
    const found = options.words[word];
    parts.hint.replaceChildren();
    if (!found) {
      parts.hint.append(say("span", "Put the cursor on a line to read what its word means."));
      return;
    }
    parts.hint.append(raw("b", word), node("span", found[StudioText.lang()]),
      raw("code", found.example));
  }

  function explain(out, error) {
    const box = node("div", "", "error");
    box.append(raw("span", error.message));
    const line = Number((error.message.match(/Line (\d+)/) || [])[1]);
    out.replaceChildren(say("h3", "Change the study first"), box);
    if (line)
      out.append(btn(t("Go to line {0}", line), () => {
        const rows = parts.text.value.split("\n");
        const start = rows.slice(0, line - 1).join("\n").length + (line > 1 ? 1 : 0);
        parts.text.focus();
        parts.text.setSelectionRange(start, start + (rows[line - 1] || "").length);
      }));
  }

  function findings(items) {
    const list = node("ul", "", "fluid-findings");
    for (const item of items) {
      const row = node("li", "", item.severity);
      row.append(say("b", { ok: "OK", warning: "Note", error: "Problem" }[item.severity] || item.severity),
        raw("span", item.message + (item.severity === "ok" ? "" : " " + (item.fix || ""))));
      list.append(row);
    }
    return list;
  }

  async function check() {
    const out = tab("check");
    out.replaceChildren(say("p", "Checking…"));
    try {
      const sent = parts.text.value;
      const review = await api("language-check", { text: sent });
      if (parts.text.value !== sent) return;
      ticket = review.ticket;
      parts.run.disabled = !ticket || !!running;
      out.replaceChildren(say("h3", ticket ? "Ready to run" : "Change the study first"), findings(review.findings));
      if (review.engines.length) {
        const line = node("p");
        line.append(say("span", "Engines"), document.createTextNode(": "), raw("b", review.engines.join(", ")));
        out.append(line);
      }
      if (review.missing.length) {
        const line = node("p", "", "error");
        line.append(say("span", "Not installed"), document.createTextNode(": "), raw("b", review.missing.join(", ")));
        out.append(line);
      }
      if (review.native && review.engines.length && !review.missing.length) {
        const box = node("div");
        const test = btn("Test the native lines", async () => {
          test.disabled = true;
          box.replaceChildren(say("p", "Calculating the starting structure…"));
          try { box.replaceChildren(effects((await api("language-effects", { text: sent })).effects)); }
          catch (e) { explain(box, e); }
          test.disabled = false;
        });
        out.append(test, box);
      }
      const full = node("details");
      full.append(say("summary", "The study with every default written out"), raw("pre", review.text),
        btn("Use this text", () => { parts.text.value = review.text; changed(); }));
      out.append(full);
    } catch (e) { explain(out, e); }
  }

  // What native lines do to the starting structure. The numbers come first, then their meaning.
  const meanings = {
    nothing: "They change neither the energy nor the forces of the starting structure.",
    agree: "The forces follow from the energy.",
    "no energy": "They add forces but no energy. This is right for friction, random forces and a constant push, and wrong for anything else.",
    disagree: "The forces do not follow from the energy. Common reasons are a wrong table, one wrong unit, or a potential that is cut where it is not zero. Find the reason before you use these results.",
    unclear: "The effect is too small to compare the forces with the energy."
  };
  const units = { LAMMPS: "kcal/mol, Å, fs, atm", OpenMM: "kJ/mol, nm, ps", GROMACS: "kJ/mol, nm, ps, bar" };
  // Marks that keep a minus sign before its number in Arabic text.
  const number = (v) => "\u2066" + Number(v.toPrecision(3)) + "\u2069";
  function effects(rows) {
    const out = node("div");
    out.append(say("h3", "General check of the native lines"));
    for (const e of rows) {
      const box = node("div", "", e.ok ? "lang-note" : "error");
      const head = node("p");
      head.append(raw("b", e.engine + (e.stage ? " · " + (e.stage === "prepare" ? t("preparing") : e.stage) : "")));
      const table = node("table");
      const row = (name, ...cells) => {
        const line = node("tr");
        line.append(say("th", name), ...cells.map((c) => raw("td", c)));
        table.append(line);
      };
      const top = node("tr");
      top.append(say("th", "Starting structure"), say("th", "without them"), say("th", "with them"));
      table.append(top);
      row("Potential energy (kJ/mol)", ...[e.before, e.after].map((v) => "\u2066" + v.toFixed(3) + "\u2069"));
      const scroll = node("div", "", "fluid-table");
      scroll.append(table);
      box.append(head, scroll);
      if (e.verdict !== "nothing")
        box.append(node("p", t("The force changes on {0} of {1} atoms, by {2} kJ/mol/nm at most.",
          e.changed, e.atoms, number(e.force))));
      if (e.strong) box.append(node("p", t("This is very strong. Check the units. {0} reads {1} here.", e.engine, units[e.engine])));
      if (e.verdict === "disagree")
        box.append(node("p", t("A small displacement changes the energy by {0} kJ/mol. The forces say {1}.",
          number(e.found), number(e.expected))));
      box.append(say("p", meanings[e.verdict]));
      if (e.verdict === "no energy" && e.engine === "LAMMPS")
        box.append(node("p", t("If a fix has an energy, this line adds it to the potential energy: {0}", "fix_modify NAME energy yes")));
      out.append(box);
    }
    out.append(say("p", "This finds common mistakes. It is not a comparison with an independent result."));
    return out;
  }

  function engines() {
    const wide = /^\s*study\s*:\s*(simulation|fluid)\s*$/im.test(parts.text.value);
    const names = wide ? ["LAMMPS", "OpenMM", "GROMACS"]
      : Object.keys(options.engines).filter((n) => !["LAMMPS", "OpenMM", "GROMACS"].includes(n));
    const written = (parts.text.value.match(/^\s*engine\s*:\s*(\S+)/im) || [])[1]?.toLowerCase();
    if (!names.includes(engine))
      engine = names.find((n) => n.toLowerCase() === written) || (wide ? "LAMMPS" : "PySCF");
    return names;
  }

  async function native() {
    const out = tab("native");
    const row = node("div", "", "lang-engines");
    for (const name of engines()) {
      const b = raw("button", name, "light");
      b.type = "button";
      b.setAttribute("aria-pressed", name === engine);
      b.onclick = () => { engine = name; native(); };
      row.append(b);
    }
    const body = node("div");
    out.replaceChildren(say("h3", "Native files of one engine"), row, body);
    body.append(say("p", "Translating…"));
    let found;
    try { found = await api("language-translate", { text: parts.text.value, engine }); }
    catch (e) {
      const box = node("div", "", "error");
      box.append(raw("span", e.message));
      body.replaceChildren(box, say("p", "Nothing is replaced silently. Change the study or choose another engine."));
      return;
    }
    const table = node("table");
    const head = node("tr");
    head.append(...["Word", "Value", "File", "Native line"].map((h) => say("th", h)));
    table.append(head);
    for (const e of found.ledger) {
      const line = node("tr");
      line.append(raw("td", e.word), raw("td", e.value), raw("td", e.file), raw("td", e.native));
      table.append(line);
    }
    const scroll = node("div", "", "lang-table");
    scroll.append(table);
    const files = node("div", "", "lang-files");
    for (const f of found.files) {
      const item = node("details");
      const head = node("summary");
      head.append(raw("b", f.name), say("span", "{0} characters", f.size.toLocaleString("en-US")));
      item.append(head, raw("pre", f.text));
      if (f.text.length < f.size) item.append(say("p", "Only the start is shown. The run folder holds the whole file."));
      else item.append(btn("Save this file", () => download(f.name, f.text)));
      files.append(item);
    }
    body.replaceChildren(say("p", "Each word of the study and the native line that carries it."), scroll,
      say("h4", "Files"), files, say("h4", "Commands"), raw("pre", found.commands.join("\n")));
  }

  // How far a protein or another large molecule moved away from its start, and its size.
  function motion(data) {
    const found = Object.entries(data.solutes || {}).filter(([, s]) => s.columns.rmsd_nm?.length > 1);
    if (!found.length) return null;
    const box = node("div", "", "lang-motion"), pick = node("select"), graph = node("div");
    pick.add(new Option(t("RMSD from the start (nm)"), "rmsd_nm"));
    pick.add(new Option(t("Radius of gyration (nm)"), "gyration_nm"));
    pick.setAttribute("aria-label", t("Measured motion"));
    graph.dir = "ltr";
    pick.onchange = () => graph.replaceChildren(StudioFluids.lines(found.map(([name, s]) => ({ name,
      color: StudioFluids.colors[name], dash: StudioFluids.dashes[name], xs: s.columns.time_ps,
      ys: s.columns[pick.value] })), t("Time (ps)"), pick.selectedOptions[0].text, false));
    box.append(say("h3", "Motion of the molecule"), pick, graph,
      say("p", "RMSD after the best superposition: Cα atoms of a protein, heavy atoms of another molecule. A curve that still rises needs a longer run."));
    pick.onchange();
    return box;
  }

  function results(out, data, title = "") {
    if (built && parts.panels.contains(out)) last = data;
    const names = data.results.map((r) => r.engine);
    out.replaceChildren(title ? raw("h1", title) : say("h3", "Results"));
    const rows = [...new Set(data.results.flatMap((r) => r.values.map((v) => v.name)))];
    if (rows.length) {
      const table = node("table");
      const head = node("tr");
      head.append(say("th", "Quantity"), ...names.map((n) => raw("th", n)), say("th", "Unit"));
      table.append(head);
      for (const name of rows) {
        const row = node("tr");
        let unit = "";
        row.append(node("th", name[0].toUpperCase() + name.slice(1)));
        for (const r of data.results) {
          const v = r.values.find((x) => x.name === name);
          unit = v?.unit || unit;
          row.append(raw("td", v ? StudioFluids.plain(v.value, v.uncertainty) : "–"));
        }
        row.append(raw("td", unit === "1" ? "" : unit));
        table.append(row);
      }
      const scroll = node("div", "", "fluid-table");
      scroll.append(table);
      out.append(scroll);
      if (data.results.some((r) => data.plots[r.engine] && r.values.some((v) => v.uncertainty === null)))
        out.append(say("p", "A value without ± drifted or has too few independent samples. Run longer."));
    }
    for (const f of data.failures) {
      const box = node("div", "", "error");
      box.append(raw("b", f.engine), document.createTextNode(" "), say("span", "did not finish."), raw("p", f.message));
      out.append(box);
    }
    for (const f of data.left_out || []) {
      const box = node("div", "", "lang-note");
      box.append(raw("b", f.engine), document.createTextNode(" "), say("span", "was left out."), raw("p", f.reason));
      out.append(box);
    }
    for (const r of data.results)
      for (const text of r.notes.filter((n) => n.startsWith("WARNING: "))) {
        const box = node("div", "", "error");
        box.append(raw("b", r.engine), raw("p", text.slice(9)));
        out.append(box);
      }
    if (data.effects?.length) out.append(effects(data.effects));
    const compared = data.comparison || [];
    if (compared.length) {
      const worst = compared.reduce((a, b) => Math.abs(b.combined_errors) > Math.abs(a.combined_errors) ? b : a);
      const z = Math.abs(worst.combined_errors);
      out.append(node("p", t("Largest difference between engines: {0} combined standard errors.", z.toFixed(1)) +
        (z > 4 ? " " + t("This is more than chance allows. Do not pool these results.") : ""), z > 4 ? "error" : ""));
    }
    const energies = data.results.map((r) => r.values.find((v) => v.name === "total energy")).filter(Boolean);
    if (energies.length > 1) {
      const all = energies.map((v) => v.value);
      const gap = Math.max(...all) - Math.min(...all);
      out.append(node("p", t("Total energies of the engines differ by at most {0} kJ/mol.", gap.toPrecision(2)),
        gap > 0.05 ? "error" : ""));
    }
    // One sentence says whether the engines were given the right forces. The numbers are folded.
    const checked = Object.entries(data.checks);
    if (checked.length) {
      const good = checked.every(([, rows]) => rows.every((c) => c.ok));
      const both = checked.every(([, rows]) => rows.some((c) => c.term === "last frame"));
      out.append(say("p", !good ? "Energy check failed: an energy does not agree with the independent calculation. Do not use these results."
        : both ? "Energy check passed: at the start and in the last frame the energy of each engine agrees with an independent calculation."
          : "Energy check passed: the starting energy of each engine agrees with an independent calculation."));
      if (!good) out.lastChild.className = "error";
    }
    const item = node("details");
    item.append(say("summary", "The energy check in numbers (kJ/mol)"));
    if (checked.length) out.append(item);
    for (const [name, checks] of checked) {
      const table = node("table");
      const top = node("tr");
      top.append(...["Term", "Engine", "Reference", "Allowed difference"].map((h) => say("th", h)));
      table.append(top);
      for (const c of checks) {
        const row = node("tr");
        row.append(node("th", t(c.term)), raw("td", c.engine.toFixed(4)), raw("td", (c.reference + (c.expected || 0)).toFixed(4)), raw("td", c.tolerance.toFixed(4)));
        table.append(row);
      }
      const scroll = node("div", "", "fluid-table");
      scroll.append(table);
      item.append(raw("h4", name), scroll);
    }
    const pair = node("div", "", "lang-pair"), moved = motion(data);
    if (moved || data.start) out.append(pair);
    if (moved) pair.append(moved);
    if (data.start) {
      const glass = node("div"), part = node("div");
      part.append(say("h3", "Starting structure"), glass);
      pair.append(part);
      startView?.end();
      startView = StudioBox.still(glass, t("Starting structure without water"));
      startView.show({ format: "pdb", text: data.start.text });
    }
    const drawn = names.filter((n) => data.plots[n]);
    if (drawn.length) {
      const known = Object.keys(data.plots[drawn[0]].series.columns);
      const metric = node("select");
      for (const [key, label] of Object.entries(metrics))
        if (known.includes(key)) metric.add(new Option(t(label), key));
      metric.setAttribute("aria-label", t("Plotted quantity"));
      const graph = node("div");
      graph.dir = "ltr";
      metric.onchange = () => graph.replaceChildren(StudioFluids.lines(drawn.map((n) => {
        const c = data.plots[n].series.columns;
        return { name: n, color: StudioFluids.colors[n], dash: StudioFluids.dashes[n], xs: c.time_ps, ys: c[metric.value] };
      }), t("Time (ps)"), t(metrics[metric.value]), false));
      out.append(metric, graph);
      metric.onchange();
      const stages = data.plots[drawn[0]].series.stages;
      if (stages.length > 1) {
        const line = node("p");
        line.append(say("span", "Stages"), document.createTextNode(": "),
          raw("span", stages.map((s) => s.name + " " + t("from {0} ps", Number(s.start.toPrecision(6)))).join(" · ")));
        out.append(line);
      }
      const pairs = drawn.filter((n) => data.plots[n].rdf?.r.length);
      if (pairs.length) {
        const box = node("div");
        box.dir = "ltr";
        box.append(StudioFluids.lines(pairs.map((n) => ({ name: n, color: StudioFluids.colors[n],
          dash: StudioFluids.dashes[n], xs: data.plots[n].rdf.r, ys: data.plots[n].rdf.g })),
          t("Distance (nm)"), t("Radial distribution g(r)")));
        out.append(box);
      }
    }
    const moving = drawn.filter((n) => data.plots[n].series.columns.potential_kJ_mol && data.id);
    if (moving.length && /^study: simulation$/m.test(data.text)) {
      const row = node("div", "", "lang-engines"), glass = node("div");
      for (const name of moving) {
        const b = raw("button", name, "light");
        b.type = "button";
        b.onclick = () => {
          for (const x of row.children) x.setAttribute("aria-pressed", x === b);
          StudioBox.mount(glass, data.id, name);
        };
        row.append(b);
      }
      out.append(say("h3", "The box in 3D"), say("p", "Choose an engine to see its saved structures move."), row, glass);
    }
    const asked = Math.max(0, ...data.results.map((r) => (r.tools || []).length));
    for (let i = 0; i < asked; i++) {
      const made = data.results.filter((r) => r.tools?.[i]).map((r) => ({ engine: r.engine, ...r.tools[i] }));
      const same = made.filter((m) => m.name === made[0].name);
      const part = node("div");
      part.append(node("h3", t("{0}, by GROMACS, not checked", made[0].name)));
      const told = same.filter((m) => m.reported.length);
      if (told.length)
        part.append(raw("pre", told.map((m) => m.engine + "\n  " + m.reported.join("\n  ")).join("\n")));
      // One curve from each engine shares a graph. Several curves get a graph for each engine.
      if (same.every((m) => (m.plots || []).every((p) => p.names.length === 1))) {
        for (let k = 0; k < (same[0].plots || []).length; k++) {
          const p = same[0].plots[k];
          const rows = same.filter((m) => m.plots[k]?.columns[0].length > 1);
          if (!rows.length) continue;
          const box = node("div");
          box.dir = "ltr";
          box.append(StudioFluids.lines(rows.map((m) => ({ name: m.engine, color: StudioFluids.colors[m.engine],
            dash: StudioFluids.dashes[m.engine], xs: m.plots[k].columns[0], ys: m.plots[k].columns[1] })),
            p.x || " ", (p.title || p.file) + (p.y ? " · " + p.y : "")));
          part.append(box);
        }
      } else
        for (const m of same) {
          part.append(raw("h4", m.engine));
          StudioToolbox.draw(part, m.plots || []);
        }
      out.append(part);
    }
    for (const r of data.results) {
      const item = node("details");
      const head = node("summary");
      head.append(raw("b", r.engine), document.createTextNode(" "), say("span", "methods and notes"));
      item.append(head, raw("pre", r.notes.join("\n")));
      out.append(item);
    }
    const actions = node("div", "", "fluid-actions");
    actions.append(
      btn("Open its text in the editor", () => open(data.text)),
      btn("Save results JSON", () => download("study-" + data.id + ".json", { results: data.results,
        failures: data.failures, left_out: data.left_out, comparison: data.comparison, checks: data.checks })));
    const where = node("p");
    where.append(say("span", "All samples, structures and engine files are in"), document.createTextNode(" "), raw("code", data.folder));
    out.append(actions, where);
  }

  // Watch one run in any part of the page. Only the newest watcher of a place writes there.
  async function follow(job, out, done = () => {}) {
    const me = {};
    running = job;
    out.watcher = me;
    simulating = true;
    countJobs();
    if (built) parts.run.disabled = true;
    const box = node("div", "", "fluid-running");
    box.setAttribute("role", "status");
    const clock = node("p");
    const stop = btn("Stop", async () => {
      stop.disabled = true;
      stop.textContent = t("Stopping…");
      try { await api("language-stop", { job }); } catch (e) { out.append(failure(e)); }
    });
    const bar = node("progress"), now = raw("p", "", "lang-now");
    bar.max = 1;
    bar.value = 0;
    bar.setAttribute("aria-label", t("Progress of the run"));
    box.append(say("h3", "Running locally"), bar, now, clock, stop);
    out.replaceChildren(box);
    let answer = null;
    while (out.watcher === me) {
      try { answer = await api("language-result", { job }); }
      catch (e) { answer = { error: e.message }; }
      if (out.watcher !== me) return;
      if (!answer.running) break;
      clock.textContent = t("{0} s so far. The run continues while Studio is open.", answer.seconds);
      if (answer.progress) {
        const p = answer.progress;
        bar.value = p.fraction;
        now.textContent = `${p.engine} (${p.number}/${p.engines}) · ${p.stage === "prepare" ? t("preparing") : p.stage} · ${Math.round(100 * p.fraction)}%`;
      }
      await new Promise((r) => setTimeout(r, 800));
    }
    if (out.watcher !== me) return;
    running = out.watcher = null;
    simulating = false;
    countJobs();
    if (answer.error) {
      const error = node("div", "", "error");
      error.append(raw("span", answer.error));
      out.replaceChildren(say("h3", "The run did not finish"), error);
    } else if (answer.stopped) out.replaceChildren(say("h3", "Stopped"), raw("p", answer.message));
    else results(out, answer);
    if (built) {
      parts.run.disabled = !ticket;
      reload();
    }
    done(answer);
  }

  async function run() {
    if (!ticket || running) return;
    parts.run.disabled = true;
    const sent = ticket;
    ticket = null;
    try { follow((await api("language-run", { ticket: sent })).job, tab("results")); }
    catch (e) { explain(tab("check"), e); }
  }

  function reference() {
    const out = [...parts.panels.children].find((p) => p.dataset.tab === "words");
    const kind = (parts.text.value.match(/^\s*study\s*:\s*(\w+)/im) || [])[1]?.toLowerCase();
    const select = node("select");
    select.setAttribute("aria-label", t("Kind of study"));
    for (const k of options.kinds) select.add(new Option(k, k));
    select.value = options.kinds.includes(kind) ? kind : options.kinds[0];
    const list = node("dl", "", "lang-words");
    const fill = () => list.replaceChildren(...Object.entries(options.words)
      .filter(([, w]) => w.kinds[0] === "*" || w.kinds.includes(select.value))
      .flatMap(([word, w]) => {
        const head = node("dt");
        head.append(raw("b", word), raw("code", w.example));
        return [head, node("dd", w[StudioText.lang()])];
      }));
    select.onchange = fill;
    fill();
    out.replaceChildren(say("h3", "Words of the language"), select, list);
  }

  function saved() {
    const out = [...parts.panels.children].find((p) => p.dataset.tab === "saved");
    out.replaceChildren(say("h3", "Finished studies"));
    if (!options.saved.length) out.append(say("p", "Nothing has run yet."));
    for (const item of options.saved) {
      const b = raw("button", item.id + " · " + item.title, "link");
      b.type = "button";
      b.onclick = async () => {
        if (running) return;
        const target = tab("results");
        target.replaceChildren(say("p", "Opening…"));
        try { results(target, await api("language-open", { id: item.id })); }
        catch (e) { target.replaceChildren(failure(e)); }
      };
      out.append(b);
    }
    out.append(say("h3", "Input files"),
      say("p", "A study can name these files: XYZ, SDF, MOL, PDB, or a basis set in the NWChem format."),
      say("p", "Native LAMMPS lines can read parameter files, such as Si.tersoff, Si.sw or a table."));
    const list = node("ul", "", "lang-inputs");
    for (const name of options.files) list.append(raw("li", name));
    out.append(options.files.length ? list : say("p", "No files yet. Use Add file."));
  }

  async function reload() {
    try { options = await api("language-options"); } catch { return; }
    saved();
    reference();
  }

  function pickFile(accept, fn) {
    const input = node("input");
    Object.assign(input, { type: "file", accept });
    input.onchange = async () => {
      const file = input.files[0];
      if (!file) return;
      try { await fn(file.name, await file.text()); }
      catch (e) { explain(tab("check"), e); }
    };
    input.click();
  }

  function build() {
    const root = $("language");
    const side = node("section", "", "lang-side");
    const out = node("section", "", "lang-out");
    side.setAttribute("aria-label", t("Study"));
    out.setAttribute("aria-label", t("Answers"));
    const top = node("div", "", "lang-top");
    const start = node("select");
    start.id = "study-template";
    start.setAttribute("aria-label", t("Start from an example"));
    start.add(new Option(t("Start from an example"), ""));
    for (const name of Object.keys(options.templates))
      start.add(new Option(t(titles[name] || name), name));
    start.onchange = () => {
      if (start.value) { parts.text.value = options.templates[start.value]; changed(); reference(); }
      start.value = "";
    };
    top.append(start,
      btn("Open study", () => pickFile(".study,.txt", (_, text) => { parts.text.value = text; changed(); reference(); })),
      btn("Save study", () => download("mine.study", parts.text.value)),
      btn("Add file", () => pickFile(".xyz,.sdf,.mol,.pdb,.nw,.tersoff,.sw,.table,.eam,.alloy,.fs,.meam,.dat,.txt", async (name, text) => {
        options.files = (await api("language-file", { name, text })).files;
        saved();
        tab("saved");
      })));
    const editor = node("div", "", "lang-editor");
    editor.dir = "ltr";
    parts.lines = raw("pre", "1");
    parts.lines.setAttribute("aria-hidden", "true");
    parts.text = node("textarea", "", "raw");
    Object.assign(parts.text, { id: "study-text", spellcheck: false, wrap: "off", dir: "ltr", autocapitalize: "off" });
    parts.text.setAttribute("aria-label", t("Text of the study"));
    parts.text.setAttribute("aria-describedby", "study-hint");
    editor.append(parts.lines, parts.text);
    parts.hint = node("div", "", "lang-hint");
    parts.hint.id = "study-hint";
    const actions = node("div", "", "lang-actions");
    parts.run = btn("Run study", run, "primary");
    parts.run.id = "study-run";
    const checkButton = btn("Check", check);
    checkButton.id = "study-check";
    const nativeButton = btn("Show native files", native);
    nativeButton.id = "study-native";
    actions.append(checkButton, nativeButton, parts.run);
    side.append(say("h1", "Kidepolku language"),
      say("p", "Write the study once. It is translated for each engine and checked before it runs."),
      top, editor, parts.hint, actions);
    parts.tabs = node("div", "", "lang-tabs");
    parts.tabs.setAttribute("role", "tablist");
    parts.panels = node("div", "", "lang-panels");
    for (const [name, label] of [["check", "Check"], ["native", "Native files"], ["results", "Results"],
      ["words", "Words"], ["saved", "Saved"]]) {
      const b = btn(label, () => name === "native" ? native() : tab(name), "");
      b.setAttribute("role", "tab");
      b.dataset.tab = name;
      const p = node("div", "", "lang-panel");
      p.setAttribute("role", "tabpanel");
      p.dataset.tab = name;
      parts.tabs.append(b);
      parts.panels.append(p);
    }
    out.append(parts.tabs, parts.panels);
    root.replaceChildren(side, out);
    parts.panels.children[2].append(say("h3", "No results yet"), say("p", "Check the study, then run it."));
    parts.text.oninput = changed;
    parts.text.onscroll = () => { parts.lines.scrollTop = parts.text.scrollTop; };
    for (const name of ["click", "keyup", "focus"]) parts.text.addEventListener(name, hint);
    parts.text.addEventListener("keydown", (e) => {
      if (e.key !== "Enter" || e.ctrlKey || e.metaKey) {
        if (e.key === "Enter") { e.preventDefault(); check(); }
        return;
      }
      const at = parts.text.selectionStart;
      const line = parts.text.value.slice(0, at).split("\n").pop();
      const indent = line.match(/^\s*/)[0];
      if (!indent || !line.trim()) return;
      e.preventDefault();
      parts.text.setRangeText("\n" + indent, at, parts.text.selectionEnd, "end");
      changed();
    });
    built = true;
  }

  function first() {
    try {
      const kept = sessionStorage.getItem("kidepolku.studio.study");
      if (kept) return kept;
    } catch { /* Storage is off. Start from the example. */ }
    return options.templates.simulation;
  }

  // Put native lines or a tool into the text, before the line that names the engine.
  async function insert(block) {
    await open();
    if (!parts.text) return;
    const rows = parts.text.value.replace(/\s+$/, "").split("\n");
    const at = rows.findIndex((r) => /^\s*engine\s*:/i.test(r));
    const name = (block.match(/^native (\w+):/) || [])[1];
    const there = name ? rows.findIndex((r) => r.trim() === `native ${name}:`) : -1;
    let place = at < 0 ? rows.length : at;
    let lines = block.split("\n");
    if (there >= 0 && /^\S/.test(rows[there])) { place = there + 1; lines = lines.slice(1); }
    rows.splice(place, 0, ...lines);
    parts.text.value = rows.join("\n") + "\n";
    changed();
    const start = rows.slice(0, place).join("\n").length + (place ? 1 : 0);
    parts.text.focus();
    parts.text.setSelectionRange(start, start + lines.join("\n").length);
    hint();
  }

  async function load(id) {
    await open();
    try {
      const data = await api("language-open", { id });
      results(tab("results"), data);
    } catch (e) { explain(tab("check"), e); }
  }

  async function open(text, test = false) {
    if ($("modal").open) $("modal").close();
    StudioPages.show("language");
    if (!built) {
      if (demo) {
        $("language").replaceChildren(node("p", "Start the installed app to write a study."), raw("pre", "kidepolku studio"));
        return;
      }
      $("language").replaceChildren(node("p", "Loading…"));
      try { options = await api("language-options"); }
      catch (e) { $("language").replaceChildren(failure(e)); return; }
      build();
      parts.text.value = typeof text === "string" ? text : first();
      changed();
      reference();
      saved();
      tab("check").append(say("h3", "Start here"),
        say("p", "Change the example on the left, or write your own study. Then press Check."),
        say("p", "Any molecule can be written as a table, as SMILES or as an SDF file. A method that an engine does not have is refused, never replaced."));
    } else if (typeof text === "string") {
      parts.text.value = text;
      changed();
      reference();
    }
    if (test) check();
  }

  function redraw() {
    if (!built) return;
    // The labels hold translated text, so the page is built again in the new language.
    const text = parts.text.value;
    const shown = [...parts.tabs.children].find((b) => b.getAttribute("aria-selected") === "true").dataset.tab;
    const checked = !!parts.panels.children[0].querySelector(".fluid-findings, .error");
    const old = parts.panels.children[2], mine = old.watcher ? running : null;
    old.watcher = null;
    built = false;
    build();
    parts.text.value = text;
    changed();
    reference();
    saved();
    tab("check").append(say("p", "Change the example on the left, or write your own study. Then press Check."));
    if (last) results(parts.panels.children[2], last);
    const next = () => { if (shown === "native") native(); else tab(shown); };
    if (checked) check().then(next);
    else next();
    if (mine) follow(mine, parts.panels.children[2]);
  }

  function init() {
    $("language-tab").disabled = false;
    $("language-tab").onclick = () => open();
  }
  return { init, open, redraw, insert, load, results, findings, follow };
})();
