"use strict";

// The server computes every observable. The portable page only displays recorded outputs.
const StudioAnalysis = (() => {
  const traces = {
    rmsd: "RMSD · deviation from a frame",
    rmsf: "RMSF · fluctuation per atom",
    distance: "Pair distance and contacts",
  };
  const thermal = {
    temperature: "Temperature",
    pressure: "Pressure",
    total_energy: "Total energy",
    potential_energy: "Potential energy",
    kinetic_energy: "Kinetic energy",
  };
  const field = (label, control) => {
    const box = node("label", label, "analysis-field");
    control.setAttribute("aria-label", label);
    box.append(control);
    return box;
  };
  function choice(options) {
    const select = node("select");
    for (const [key, name] of Object.entries(options)) select.add(new Option(name, key));
    return select;
  }
  function input(type, value = "") {
    const el = node("input");
    el.type = type;
    el.value = value;
    if (type === "number") el.step = "any";
    el.required = true;
    return el;
  }
  function check(text, el) {
    const label = node("label", "", "analysis-check");
    label.append(el, node("span", text));
    return label;
  }
  function csv(r) {
    const profile = r.metric === "rmsf";
    const column = r.metric + "_" + r.unit.replaceAll("/", "_per_");
    const rows = [profile ? "atom_id," + column : "frame,step,time_ps," + column];
    r.values.forEach((value, i) =>
      rows.push(
        (profile ? [r.atom_ids[i], value] : [i, r.steps[i], r.times_ps[i], value]).join(","),
      ),
    );
    return rows.join("\r\n") + "\r\n";
  }
  function number(x) {
    return x !== 0 && Math.abs(x) < 0.00001 ? x.toExponential(3) : fmt(x);
  }
  function stat(name, value) {
    const el = node("div");
    el.append(node("small", name), node("strong", value));
    return el;
  }
  function plot(r, profile) {
    const wrap = node("div", "", "analysis-plot");
    const xs = profile ? r.atom_ids : r.times_ps;
    const graph = chart(xs, r.values, profile, false, 5);
    graph.setAttribute(
      "aria-label",
      r.title + " in " + r.unit + (profile ? " by atom ID" : " over time in ps"),
    );
    const mark = document.createElementNS(graph.namespaceURI, "line");
    for (const [key, value] of Object.entries({
      y1: 13,
      y2: 183,
      stroke: "#224863",
      "stroke-dasharray": "4 3",
    }))
      mark.setAttribute(key, value);
    graph.append(mark);
    const slider = input("range");
    slider.min = 0;
    slider.max = xs.length - 1;
    slider.value = 0;
    slider.setAttribute("aria-label", profile ? "Inspect atom" : "Inspect frame");
    const reading = node("output");
    const move = () => {
      const i = slider.valueAsNumber;
      const x = 84 + 423 * (profile ? (i + 0.5) / xs.length : i / (xs.length - 1));
      mark.setAttribute("x1", x);
      mark.setAttribute("x2", x);
      reading.textContent =
        (profile
          ? "Atom " + xs[i]
          : "Frame " + i + " · step " + r.steps[i] + " · " + number(xs[i]) + " ps") +
        "   ·   " +
        number(r.values[i]) +
        " " +
        r.unit;
      slider.setAttribute("aria-valuetext", reading.textContent);
    };
    slider.oninput = move;
    graph.onclick = (e) => {
      const matrix = graph.getScreenCTM();
      if (!matrix) return;
      const x = new DOMPoint(e.clientX, e.clientY).matrixTransform(matrix.inverse()).x;
      const fraction = (x - 84) / 423;
      slider.value = profile
        ? Math.floor(fraction * xs.length)
        : Math.round(fraction * (xs.length - 1));
      move();
    };
    move();
    wrap.append(graph, slider, reading);
    return wrap;
  }
  function show(panel, r) {
    const profile = r.metric === "rmsf";
    const diag = r.diagnostics;
    const stats = node("div", "", "analysis-stats");
    const peak = Math.max(...r.values);
    const title = node("div", "", "analysis-heading");
    title.append(
      node("h2", r.title + " · " + r.unit),
      node("span", r.example ? "Recorded example" : "Local files"),
    );
    const count = r.frames ?? r.values.length;
    const duration = profile
      ? r.last_time_ps - r.first_time_ps
      : r.times_ps.at(-1) - r.times_ps[0];
    const info = [
      r.atoms ? r.atoms + " atoms" : null,
      count + " samples",
      number(duration) + " ps span",
    ];
    if (r.reference !== undefined) info.push("Reference frame " + r.reference);
    if (r.metric === "distance") info.push("IDs " + r.atom_ids.join(" and "));
    panel.replaceChildren(title, node("small", info.filter(Boolean).join(" · ")));
    if (profile) {
      stats.append(
        stat("Largest RMSF", number(peak)),
        stat("Atom ID", r.atom_ids[r.values.indexOf(peak)]),
        stat("Selected sites", r.values.length),
      );
    } else {
      stats.append(
        stat("Mean", number(r.mean)),
        stat("Corrected SEM", r.sem === null ? "Withheld" : number(r.sem)),
        stat(
          "Effective samples",
          diag ? fmt(+diag.window.effective_sample_size.toFixed(2)) : "Unresolved",
        ),
      );
    }
    panel.append(stats, plot(r, profile));
    if (r.metric === "distance")
      panel.append(
        node(
          "p",
          r.contacts +
            " of " +
            count +
            " frames below " +
            number(r.cutoff_nm) +
            " nm · " +
            fmt(+(100 * r.occupancy).toFixed(2)) +
            "% contact occupancy.",
          "analysis-method",
        ),
      );
    if (diag) {
      panel.append(
        node(
          "strong",
          diag.drift ? "Possible drift between halves" : "Half-window check",
          "analysis-diagnostic",
        ),
        node(
          "small",
          "First mean " +
            number(diag.first_half.mean) +
            " · second mean " +
            number(diag.second_half.mean) +
            " " +
            r.unit +
            " · g = " +
            number(diag.window.g),
        ),
      );
    }
    if (r.warnings.length) panel.append(node("div", r.warnings.join(" "), "error"));
    panel.append(
      node(
        "small",
        r.method +
          ". " +
          (profile ? "" : "All samples included. Diagnostics cannot prove equilibration."),
      ),
    );
    const controls = node("div", "", "analysis-actions");
    const stem = "kidepolku-" + r.metric;
    controls.append(
      btn("Export CSV", () => download(stem + ".csv", csv(r))),
      btn("Analysis JSON", () => download(stem + ".json", r)),
    );
    const { values, times_ps, steps, ...details } = r;
    panel.append(
      controls,
      fold("Settings, diagnostics and file hashes", JSON.stringify(details, null, 2)),
    );
  }
  function encoded(file) {
    return new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => resolve(reader.result.split(",")[1]);
      reader.onerror = () => reject(Error("Could not read the selected file."));
      reader.readAsDataURL(file);
    });
  }
  async function open() {
    const root = node("div", "", "analysis-layout");
    const form = node("form", "", "analysis-form");
    const panel = node("section", "", "analysis-panel");
    const source = choice({
      example: "Argon · recorded example",
      dump: "LAMMPS · custom dump",
      log: "LAMMPS · thermo log",
      dcd: "PDB + DCD + atom map",
    });
    const inputs = node("div");
    const fields = node("div");
    const issue = node("div");
    issue.setAttribute("role", "alert");
    const submit = btn("Analyze files", null, "primary");
    submit.type = "submit";
    const note = node("small");
    form.append(field("Data source", source), inputs, fields, note, issue, submit);
    root.append(form, panel);
    modal("Analyze", root);
    let metric,
      files,
      clock,
      units,
      trusted,
      request,
      examples,
      revision = 0;
    function clear() {
      revision++;
      issue.replaceChildren();
      panel.replaceChildren(
        node("h2", "Ready to analyze"),
        node(
          "p",
          "Choose your files and settings, then click Analyze files. Calculations stay in this local session.",
        ),
      );
    }
    function controls() {
      clear();
      const m = metric.value;
      fields.replaceChildren();
      const example = source.value === "example";
      submit.hidden = example || !!demo;
      if (example) {
        note.textContent =
          "216 argon atoms · NVT at 85 K · 2 fs timestep. Saved every 10 steps for 4 ps. These short LAMMPS results include startup.";
        show(panel, examples[m]);
        return;
      }
      if (demo) {
        note.textContent =
          "The portable preview includes the argon example. Install Studio to analyze your own files.";
        panel.replaceChildren(
          node("h2", "Open installed Studio"),
          node(
            "p",
            "Start Studio on your own computer, then select Analyze to load local files.",
          ),
          node("pre", "kidepolku studio --offline"),
        );
        return;
      }
      note.textContent =
        "4 MiB total · 2–2,000 regular samples · up to 4,000 atoms and 50,000 positions. Use trusted files only.";
      request = () => ({});
      if (m in thermal) return;
      const pair = m === "distance",
        dcd = source.value === "dcd";
      const sites = input("text", pair ? "" : "all");
      sites.placeholder = pair ? "e.g. 1,2" : "all or 1,3-6";
      fields.append(field((pair ? "Two " : "") + (dcd ? "PDB serials" : "Atom IDs"), sites));
      if (pair) {
        const cutoff = input("number", "0.4");
        fields.append(
          field("Contact cutoff (nm)", cutoff),
          node(
            "small",
            "Closest periodic image, strictly below the cutoff. Requires an orthorhombic cell.",
          ),
        );
        request = () => ({ sites: sites.value.trim(), cutoff_nm: cutoff.valueAsNumber });
      } else {
        const reference = input("number", "0"),
          fit = input("text", "all"),
          whole = input("checkbox");
        reference.min = 0;
        reference.step = 1;
        const align = choice({
          "": "Choose a fit",
          yes: "Kabsch on selected sites",
          no: "No fit · direct displacement",
        });
        align.required = true;
        fields.append(
          field("Reference frame (from 0)", reference),
          m === "rmsf" ? field("Kabsch fit IDs", fit) : field("Alignment", align),
          node(
            "small",
            dcd
              ? "The original map must carry image flags for paths longer than two frames."
              : "Requires id x y z ix iy iz. Image flags restore continuous positions.",
          ),
          check(
            "I confirm a whole starting selection and reliable images or continuous DCD coordinates.",
            whole,
          ),
        );
        request = () => ({
          sites: sites.value.trim(),
          reference: reference.valueAsNumber,
          whole: whole.checked,
          ...(m === "rmsf" ? { fit: fit.value.trim() } : { align: align.value === "yes" }),
        });
      }
    }
    function configure() {
      inputs.replaceChildren();
      const kind = source.value;
      metric = choice(
        kind === "example" ? { ...traces, ...thermal } : kind === "log" ? thermal : traces,
      );
      metric.onchange = controls;
      inputs.append(field("Observable", metric));
      files = [];
      if (kind !== "example" && !demo) {
        const labels =
          kind === "dcd"
            ? ["PDB topology", "DCD trajectory", "Writer map (.atoms.json)"]
            : [kind === "log" ? "Log file" : "Dump file"];
        for (const label of labels) {
          const file = input("file");
          inputs.append(field(label, file));
          files.push(file);
        }
        if (kind === "dump") {
          clock = input("number");
          clock.placeholder = "From the LAMMPS input";
          units = input("checkbox");
          inputs.append(
            field("Timestep (fs)", clock),
            check("I confirm units real and stable atom IDs.", units),
          );
        } else if (kind === "dcd") {
          trusted = input("checkbox");
          inputs.append(check("These files and the original writer map are trusted.", trusted));
        } else
          inputs.append(
            node(
              "small",
              "Requires one units real log with an explicit timestep and thermo_modify norm no.",
            ),
          );
      }
      controls();
    }
    form.oninput = (e) => {
      if (e.target !== source && e.target !== metric) clear();
    };
    form.onsubmit = async (e) => {
      e.preventDefault();
      if (demo || source.value === "example") return;
      clear();
      const active = revision;
      const selected = files.map((el) => el.files[0]);
      const payload = { source: source.value, metric: metric.value, ...request() };
      if (source.value === "dump")
        Object.assign(payload, {
          units: units.checked ? "real" : "",
          timestep_fs: clock.valueAsNumber,
        });
      if (source.value === "dcd") payload.trusted = trusted.checked;
      try {
        if (selected.reduce((n, f) => n + f.size, 0) > 4 * 1024 * 1024)
          throw Error("Select files up to 4 MiB combined.");
        panel.textContent = "Reading and checking local data…";
        submit.disabled = true;
        payload.files = await Promise.all(selected.map(encoded));
        if (active !== revision || !root.isConnected || !$("modal").open) return;
        const report = await api("analyze", payload);
        if (active !== revision || !root.isConnected || !$("modal").open) return;
        show(panel, report);
        panel.scrollIntoView({ block: "nearest" });
      } catch (err) {
        if (active === revision) {
          panel.replaceChildren();
          issue.replaceChildren(failure(err));
          issue.scrollIntoView({ block: "nearest" });
        }
      } finally {
        submit.disabled = false;
      }
    };
    source.disabled = true;
    submit.hidden = true;
    panel.textContent = "Opening analysis tools…";
    try {
      examples = demo ? demo.analysis : await api("analysis-example");
      source.disabled = false;
      source.onchange = configure;
      configure();
    } catch (err) {
      panel.replaceChildren(failure(err));
    }
  }
  return { open };
})();
