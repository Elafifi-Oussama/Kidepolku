"use strict";

// The form writes the same words as a .study file. The server checks every one.
const StudioFluids = (() => {
  const colors = { LAMMPS: "#00896f", OpenMM: "#c4560a", GROMACS: "#4a5fc1" };
  const dashes = { LAMMPS: "", OpenMM: "7 4", GROMACS: "2 4" };
  const labels = {
    temperature_K: "Temperature (K)",
    pressure_MPa: "Pressure (MPa)",
    potential_kJ_mol: "Potential energy of the box (kJ/mol)",
    density_g_cm3: "Density (g/cm³)",
  };
  const starts = {
    argon: ["1.35", "85"],
    krypton: ["2.30", "125"],
    xenon: ["2.80", "170"],
    methane: ["0.42", "112"],
  };
  let options, running, shown, fill;

  function field(form, id, label, control, hint = "") {
    const box = node("label");
    box.append(node("span", label), control);
    if (hint) box.append(node("small", hint));
    control.id = "fluid-" + id;
    form.append(box);
    return control;
  }
  function number(value, step, min) {
    const input = node("input");
    Object.assign(input, { type: "number", value, step, min, required: true });
    return input;
  }
  function choice(pairs) {
    const select = node("select");
    for (const [value, text, disabled] of pairs) {
      const option = new Option(text, value);
      option.disabled = !!disabled;
      select.add(option);
    }
    return select;
  }

  function lines(series, xLabel, yLabel, heading = true) {
    const space = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(space, "svg");
    const add = (tag, attrs, text = "") => {
      const child = document.createElementNS(space, tag);
      for (const [k, v] of Object.entries(attrs)) child.setAttribute(k, v);
      child.textContent = text;
      svg.append(child);
      return child;
    };
    const box = node("figure", "", "fluid-chart");
    for (const [k, v] of Object.entries({
      viewBox: "0 0 640 268", role: "img", tabindex: "0",
      "aria-label": yLabel + " against " + xLabel + " for " + series.map((s) => s.name).join(", ") +
        ". Use the arrow keys to read values.",
    })) svg.setAttribute(k, v);
    const xs = series.flatMap((s) => s.xs), ys = series.flatMap((s) => s.ys);
    const x0 = Math.min(0, ...xs), x1 = Math.max(...xs);
    let y0 = Math.min(...ys), y1 = Math.max(...ys);
    const pad = (y1 - y0 || Math.abs(y1) || 1) * 0.05;
    y0 -= pad;
    y1 += pad;
    const x = (v) => 72 + (552 * (v - x0)) / (x1 - x0 || 1);
    const y = (v) => 218 - (204 * (v - y0)) / (y1 - y0);
    const tick = (low, high) => {
      const raw = (high - low) / 5, size = 10 ** Math.floor(Math.log10(raw));
      const step = [1, 2, 5, 10].find((m) => m * size >= raw) * size;
      const list = [];
      for (let v = Math.ceil(low / step) * step; v <= high + step * 1e-9; v += step)
        list.push(Number(v.toPrecision(10)));
      return list;
    };
    for (const v of tick(y0, y1)) {
      add("line", { x1: 72, x2: 624, y1: y(v), y2: y(v), stroke: "#e3eaef" });
      add("text", { x: 65, y: y(v) + 4, "text-anchor": "end" }, String(v));
    }
    for (const v of tick(x0, x1))
      add("text", { x: x(v), y: 236, "text-anchor": "middle" }, String(v));
    add("text", { x: 348, y: 259, "text-anchor": "middle" }, xLabel);
    for (const s of series)
      add("polyline", {
        points: s.xs.map((v, i) => x(v).toFixed(1) + "," + y(s.ys[i]).toFixed(1)).join(" "),
        fill: "none", stroke: s.color, "stroke-width": 2, "stroke-dasharray": s.dash,
        "stroke-linejoin": "round",
      });
    const cursor = add("line", { y1: 14, y2: 218, stroke: "#586b7c", visibility: "hidden" });
    const legend = node("figcaption");
    const readouts = series.map((s) => {
      const item = node("span", "", "fluid-key");
      const swatch = document.createElementNS(space, "svg");
      swatch.setAttribute("viewBox", "0 0 26 8");
      swatch.setAttribute("aria-hidden", "true");
      const mark = document.createElementNS(space, "line");
      for (const [k, v] of Object.entries({ x1: 0, x2: 26, y1: 4, y2: 4, stroke: s.color,
        "stroke-width": 3, "stroke-dasharray": s.dash })) mark.setAttribute(k, v);
      swatch.append(mark);
      const value = node("b");
      item.append(swatch, node("span", s.name), value);
      legend.append(item);
      return value;
    });
    const at = node("span", "", "fluid-at");
    legend.append(at);
    let index = -1;
    const show = (i) => {
      const main = series[0];
      index = Math.max(0, Math.min(main.xs.length - 1, i));
      const target = main.xs[index];
      cursor.setAttribute("x1", x(target));
      cursor.setAttribute("x2", x(target));
      cursor.setAttribute("visibility", "visible");
      series.forEach((s, k) => {
        let best = 0;
        s.xs.forEach((v, j) => { if (Math.abs(v - target) < Math.abs(s.xs[best] - target)) best = j; });
        readouts[k].textContent = Number(s.ys[best].toPrecision(5));
      });
      at.textContent = "at " + Number(target.toPrecision(4)) + " " + xLabel.replace(/^.*\((.*)\)$/, "$1");
    };
    svg.addEventListener("pointermove", (e) => {
      const area = svg.getBoundingClientRect();
      const value = x0 + ((((e.clientX - area.left) / area.width) * 640 - 72) / 552) * (x1 - x0);
      const list = series[0].xs;
      let best = 0;
      list.forEach((v, j) => { if (Math.abs(v - value) < Math.abs(list[best] - value)) best = j; });
      show(best);
    });
    svg.addEventListener("keydown", (e) => {
      const move = { ArrowLeft: -1, ArrowRight: 1, PageUp: 10, PageDown: -10 }[e.key];
      if (!move) return;
      e.preventDefault();
      show(index < 0 ? 0 : index + move);
    });
    if (heading) box.append(node("h4", yLabel));
    box.append(svg, legend);
    return box;
  }

  const plain = (v, u) => {
    if (u === null) return Number(v.toPrecision(5)) + "";
    const digits = Math.max(0, Math.min(8, 1 - Math.floor(Math.log10(u))));
    return v.toFixed(digits) + " ± " + u.toFixed(digits);
  };

  function results(out, data) {
    shown = data.id;
    fill(data.words);
    const engines = data.results.map((r) => r.engine);
    const names = [...new Set(data.results.flatMap((r) => r.values.map((v) => v.name)))];
    const table = node("table");
    const head = node("tr");
    head.append(node("th", "Average"), ...engines.map((e) => node("th", e)), node("th", "Unit"));
    table.append(head);
    let withheld = false;
    for (const name of names) {
      const row = node("tr");
      row.append(node("th", name[0].toUpperCase() + name.slice(1)));
      let unit = "";
      for (const r of data.results) {
        const v = r.values.find((x) => x.name === name);
        unit = v?.unit || unit;
        withheld ||= v?.uncertainty === null;
        row.append(node("td", v ? plain(v.value, v.uncertainty) : "–"));
      }
      row.append(node("td", unit));
      table.append(row);
    }
    const scroll = node("div", "", "fluid-table");
    scroll.append(table);
    const w = data.words;
    out.replaceChildren(
      node("h3", w.substance[0].toUpperCase() + w.substance.slice(1) + " · " + w.ensemble + " · " +
        w.temperature + " · " + w.time),
      scroll,
    );
    for (const f of data.failures)
      out.append(node("p", f.engine + " did not finish. " + f.message, "error"));
    if (withheld)
      out.append(node("p", "A value without ± drifted or has too few independent samples. Run longer."));
    if (data.comparison.length) {
      const worst = data.comparison.reduce((a, b) =>
        Math.abs(b.combined_errors) > Math.abs(a.combined_errors) ? b : a);
      const z = Math.abs(worst.combined_errors);
      out.append(node("p", "Largest difference between engines: " + z.toFixed(1) +
        " combined standard errors (" + worst.name + ", " + worst.engines.join(" and ") + ")." +
        (z > 4 ? " This is more than chance allows. Do not pool these results." : ""), z > 4 ? "error" : ""));
    }
    const metric = choice(Object.entries(labels)
      .filter(([k]) => k !== "density_g_cm3" || w.ensemble === "NPT").map(([k, v]) => [k, v]));
    metric.setAttribute("aria-label", "Plotted quantity");
    const graph = node("div");
    metric.onchange = () => graph.replaceChildren(lines(engines.map((e) => {
      const c = data.plots[e].series.columns;
      return { name: e, color: colors[e], dash: dashes[e], xs: c.time_ps, ys: c[metric.value] };
    }), "Time (ps)", labels[metric.value], false));
    out.append(metric, graph);
    metric.onchange();
    const block = data.plots[engines[0]]?.series.samples_per_point;
    if (block > 1)
      out.append(node("small", "Each point averages " + block + " samples. The start of the run is included."));
    const structure = engines.filter((e) => data.plots[e].rdf?.r.length);
    if (structure.length)
      out.append(lines(structure.map((e) => ({ name: e, color: colors[e], dash: dashes[e],
        xs: data.plots[e].rdf.r, ys: data.plots[e].rdf.g })), "Distance (nm)", "Radial distribution g(r)"));
    const actions = node("div", "", "fluid-actions");
    actions.append(
      btn("Save study file", () => download("fluid.study", data.text)),
      btn("Save results JSON", () => download("fluid-" + data.id + ".json",
        { words: data.words, results: data.results, failures: data.failures, comparison: data.comparison })),
    );
    out.append(actions, node("small", "All samples, trajectories and engine files are in " + data.folder),
      ...data.results.map((r) => fold(r.engine + " notes", r.notes.join("\n"))));
  }

  async function follow(job, out) {
    running = job;
    while (running === job) {
      let data;
      try { data = await api("fluid-result", { job }); }
      catch (e) {
        running = null;
        if (out.isConnected) out.replaceChildren(failure(e));
        return;
      }
      if (!data.running) {
        running = null;
        if (!out.isConnected) return;
        if (data.stopped) out.replaceChildren(node("h3", "Stopped"), node("p", data.message));
        else results(out, data);
        return;
      }
      if (!out.isConnected) return;
      const stop = btn("Stop", async () => {
        stop.disabled = true;
        stop.textContent = "Stopping…";
        try { await api("fluid-stop", { job }); } catch (e) { out.append(failure(e)); }
      });
      if (!out.querySelector(".fluid-running")) {
        const box = node("div", "", "fluid-running");
        box.setAttribute("role", "status");
        box.append(node("h3", "Running locally"), node("p", ""), stop);
        out.replaceChildren(box);
      }
      out.querySelector(".fluid-running p").textContent =
        data.seconds + " s so far. You can close this window. The run continues while Studio is open.";
      await new Promise((r) => setTimeout(r, 800));
    }
  }

  function form(root, out) {
    const f = node("form", "", "fluid-form");
    const substances = [...new Set(options.models.map((m) => m.substance))];
    const substance = field(f, "substance", "Substance", choice(substances.map((s) => [s, s[0].toUpperCase() + s.slice(1)])));
    const model = field(f, "model", "Model", choice([]));
    const source = node("small", "", "fluid-source");
    f.append(source);
    const pair = node("div", "", "fluid-pair");
    f.append(pair);
    const atoms = field(pair, "atoms", "Atoms", number("216", "1", "2"));
    const density = field(pair, "density", "Density (g/cm³)", number("1.35", "any", "0"));
    const temperature = field(pair, "temperature", "Temperature (K)", number("85", "any", "0"));
    const ensemble = field(pair, "ensemble", "Hold fixed", choice([
      ["NVT", "Volume (NVT)"], ["NPT", "Pressure (NPT)"], ["NVE", "Energy (NVE)"]]));
    const pressure = field(pair, "pressure", "Pressure (MPa)", number("10", "any", "0"));
    const time = field(pair, "time", "Time (ps)", number("100", "any", "0"));
    const timestep = field(pair, "timestep", "Timestep (fs)", number("2", "any", "0"));
    const seed = field(pair, "seed", "Seed", number("42", "1", "1"));
    const cores = field(pair, "cores", "Cores", number("1", "1", "1"));
    cores.max = options.cores;
    const ready = Object.entries(options.engines);
    const engine = field(f, "engine", "Engine", choice([
      ...ready.map(([k, on]) => [k, k + (on ? "" : " · not installed"), !on]),
      ["all", "All installed engines", !ready.some(([, on]) => on)]]));
    engine.value = ready.find(([, on]) => on)?.[0] || "";
    const check = node("button", "Check study", "primary");
    check.type = "submit";
    f.append(check);
    if (!ready.some(([, on]) => on)) {
      check.disabled = true;
      f.append(node("p", "Install OpenMM, LAMMPS or GROMACS first. See Engines for setup.", "error"));
    }
    const describe = () => {
      source.textContent = options.models.find((m) => m.substance === substance.value && m.model === model.value)?.source || "";
    };
    const pick = () => {
      model.replaceChildren(...options.models.filter((m) => m.substance === substance.value)
        .map((m) => new Option(m.model, m.model)));
      [density.value, temperature.value] = starts[substance.value] || [density.value, temperature.value];
      describe();
    };
    substance.onchange = pick;
    model.onchange = describe;
    pick();
    const fixed = () => {
      pressure.disabled = ensemble.value !== "NPT";
    };
    ensemble.onchange = fixed;
    fixed();
    // Show the settings behind the result on screen, so the next run starts from them.
    fill = (words) => {
      substance.value = words.substance;
      pick();
      model.value = words.model;
      describe();
      ensemble.value = words.ensemble;
      for (const [input, key] of [[atoms, "atoms"], [density, "density"], [temperature, "temperature"],
        [pressure, "pressure"], [time, "time"], [timestep, "timestep"], [seed, "seed"], [cores, "cores"]])
        if (words[key]) input.value = parseFloat(words[key]);
      engine.value = words.engine;
      fixed();
    };
    f.onsubmit = async (e) => {
      e.preventDefault();
      if (running) return;
      const words = {
        substance: substance.value, model: model.value, atoms: atoms.value,
        density: density.value + " g/cm3", ensemble: ensemble.value,
        temperature: temperature.value + " K", timestep: timestep.value + " fs",
        time: time.value + " ps", seed: seed.value, engine: engine.value, cores: cores.value,
      };
      if (!pressure.disabled) words.pressure = pressure.value + " MPa";
      out.replaceChildren(node("p", "Checking…"));
      try {
        const review = await api("fluid-review", { words });
        out.replaceChildren(node("h3", review.ticket ? "Ready to run" : "Change these settings first"));
        const list = node("ul", "", "fluid-findings");
        for (const item of review.findings) {
          const row = node("li", "", item.severity);
          row.append(node("b", { ok: "OK", warning: "Note", error: "Problem" }[item.severity] || item.severity),
            node("span", item.message + (item.severity === "ok" ? "" : " " + (item.fix || ""))));
          list.append(row);
        }
        out.append(list, facts([["Box side", review.side_nm.toFixed(3) + " nm"],
          ["Steps", review.steps.toLocaleString("en-US")], ["Engines", review.engines.join(", ")]]));
        if (review.missing.length)
          out.append(node("p", "Not installed: " + review.missing.join(", "), "error"));
        out.append(fold("Study file", review.text));
        const actions = node("div", "", "fluid-actions");
        if (review.ticket) {
          const run = btn("Run study", async () => {
            run.disabled = true;
            try {
              const { job } = await api("fluid-run", { ticket: review.ticket });
              follow(job, out);
            } catch (err) { out.append(failure(err)); }
          }, "primary");
          actions.append(run);
        }
        actions.append(btn("Save study file", () => download("fluid.study", review.text)),
          btn("Edit as text", () => StudioLanguage.open(review.text)));
        out.append(actions, node("small", "On Linux: kidepolku run fluid.study"));
      } catch (err) { out.replaceChildren(failure(err)); }
    };
    root.append(f);
  }

  async function open(saved) {
    if (typeof saved === "string") shown = saved;
    const root = node("div", "", "fluid-work");
    modal("Simple fluids", root);
    root.append(node("p", "Loading…"));
    if (demo) {
      root.replaceChildren(node("p", "Start the installed app to run a fluid simulation."), node("pre", "kidepolku studio"));
      return;
    }
    try { options = await api("fluid-options"); }
    catch (e) { root.replaceChildren(failure(e)); return; }
    if (!root.isConnected) return;
    const side = node("div", "", "fluid-side");
    const out = node("section", "", "fluid-out");
    out.setAttribute("aria-label", "Study and results");
    root.replaceChildren(side, out);
    form(side, out);
    if (options.saved.length) {
      const saved = node("details", "", "fluid-saved");
      saved.append(node("summary", "Saved studies (" + options.saved.length + ")"));
      for (const item of options.saved)
        saved.append(btn(item.id + " · " + item.title, async () => {
          if (running) return;
          out.replaceChildren(node("p", "Opening…"));
          try { results(out, await api("fluid-open", { id: item.id })); }
          catch (e) { out.replaceChildren(failure(e)); }
        }, "link"));
      side.append(saved);
    }
    if (running) follow(running, out);
    else if (shown) {
      try { results(out, await api("fluid-open", { id: shown })); } catch { shown = null; }
    }
    if (!running && !shown)
      out.append(node("h3", "One liquid or gas, three engines"),
        node("p", "Choose the state on the left and check it. The same study then runs on LAMMPS, OpenMM or GROMACS, and you can compare them."),
        node("p", "The model is a Lennard-Jones fluid, cut off and shifted at 2.5 σ. It suits noble gases and methane."));
  }
  return { open, lines, plain, colors, dashes };
})();
