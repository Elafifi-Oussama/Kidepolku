"use strict";

// An active selection changes the drawing, never the fit or measurement.
const StudioPocketDynamics = (() => {
  const format = (v, unit) => {
    if (v == null) return "—";
    if (unit === "fraction") return (100 * v).toFixed(1) + "%";
    if (unit === "frames") return +v.toFixed(2) + " frames";
    if (unit === "deg") return v.toFixed(2) + "°";
    if (unit === "correlation") return v.toFixed(3);
    return v.toFixed(4) + " nm";
  };
  const labels = (r) => r.sites.join(" · ") || "Whole selection";

  function csv(data, phase) {
    const rows = [
      [
        "phase",
        "startup_seed",
        "metric",
        "residue_1",
        "residue_2",
        "unit",
        "phase_value",
        "frame",
        "step",
        "time_ps",
        "frame_value",
        "note",
      ],
    ];
    for (const run of data.runs) {
      const stage = run.stages[phase];
      for (const [k, records] of Object.entries(stage.metrics)) {
        for (const r of records) {
          const base = [
            stage.ensemble,
            run.seed,
            k,
            r.sites[0],
            r.sites[1],
            run.tools[k].unit,
            r.value,
          ];
          if (!r.series.length) rows.push([...base, null, null, null, null, r.note]);
          else
            r.series.forEach((v, i) => {
              const f = stage.frames[i];
              rows.push([...base, i, f.step, f.time_ps, v, r.note]);
            });
        }
      }
    }
    const escape = (v) => (typeof v === "string" ? '"' + v.replaceAll('"', '""') + '"' : v);
    return rows.map((row) => row.map(escape).join(",")).join("\r\n") + "\r\n";
  }

  function render(area, data) {
    const { runs, comparisons } = data;
    const first = runs[0],
      tools = first.tools;
    const { scene, chart, colors } = StudioLigandStability;
    let j = first.stages.length - 1,
      active = 0,
      index = 0,
      timer = null,
      move = () => {};
    const stage = () => runs[active].stages[j];
    const record = () => stage().metrics[tool.value][index];
    const head = node("div", "", "pocket-choices");
    function choose(name) {
      const label = node("label", name);
      const select = node("select");
      select.setAttribute("aria-label", name);
      label.append(select);
      head.append(label);
      return select;
    }
    const tool = choose("Pocket measurement"),
      site = choose("Pocket sites"),
      phase = choose("Pocket ensemble");
    for (const [id, desc] of Object.entries(tools)) tool.add(new Option(desc.title, id));
    first.stages.forEach((s, i) =>
      phase.add(new Option(s.ensemble + " · " + s.frames.length + " frames", i)),
    );
    phase.selectedIndex = j;
    const caption = node("p", "", "map-rule");
    const grid = node("div", "", "ligand-grid pocket-grid"),
      left = node("div"),
      right = node("div");
    const panel = node("div", "", "explorer-stage");
    const reset = btn("Reset view");
    const controls = node("div", "", "explorer-play");
    const slider = node("input"),
      stamp = node("output");
    Object.assign(slider, { type: "range", min: "0", step: "1" });
    slider.setAttribute("aria-label", "Pocket frame");
    slider.oninput = () => seek(+slider.value);
    const play = btn(
      "Play",
      () => {
        if (timer) return stop();
        if (slider.value === slider.max) draw(0);
        play.textContent = "Pause";
        timer = setInterval(() => {
          draw(+slider.value + 1);
          if (slider.value === slider.max) stop();
        }, 200);
      },
      "primary",
    );
    controls.append(play, slider, stamp, reset);
    const layers = node("div", "", "ligand-layers");
    function toggle(label, state) {
      const b = btn(label, () => {
        b.setAttribute("aria-pressed", b.getAttribute("aria-pressed") !== "true");
        draw(+slider.value);
      });
      b.setAttribute("aria-pressed", state);
      layers.append(b);
      return b;
    }
    const overlay = toggle("Step zero", true),
      context = toggle("Neighbours", true);
    const note = node("small", "Drag to rotate or pick an atom.");
    layers.append(note);
    left.append(panel, controls, layers);
    const cards = node("div", "", "ligand-cards");
    const reading = node("strong"),
      summary = node("strong");
    for (const [label, output] of [
      ["Current frame", reading],
      ["Phase summary", summary],
    ]) {
      const card = node("div", "", "ligand-stat");
      card.append(node("span", label), output);
      cards.append(card);
    }
    const plot = node("div", "", "ligand-plot");
    const seeds = node("div", "", "ligand-seeds"),
      average = node("div", "", "ligand-average");
    const method = node("p", "", "map-rule");
    right.append(cards, method, plot, seeds, average);
    grid.append(left, right);
    const table = node("div", "", "pocket-table");
    const save = btn("", () => download(stage().ensemble + "-pocket.csv", csv(data, j)));
    const actions = node("div", "", "analysis-actions");
    actions.append(
      save,
      btn("Pocket JSON", () => download("pocket-dynamics.json", data)),
    );
    const details = node("div");
    const warning =
      first.limits +
      (runs.some((r) => r.minimization === "constrained_cap_observed")
        ? " A minimization pass reached its iteration limit."
        : "");
    area.replaceChildren(
      head,
      caption,
      grid,
      table,
      actions,
      node("p", warning, "complex-limit"),
      details,
    );
    const viewer = scene(panel, note, reset, true);
    function stop() {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    }
    disposeMotion = () => {
      stop();
      viewer.dispose();
    };
    function draw(i, fit = false) {
      const f = stage().frames[i],
        row = record();
      slider.value = i;
      stamp.textContent = "Frame " + i + " · " + f.time_ps + " ps";
      slider.setAttribute("aria-valuetext", stamp.textContent);
      reading.textContent = format(row.series[i], tools[tool.value].unit);
      move(i);
      viewer.draw(
        runs[active].view,
        f,
        overlay.getAttribute("aria-pressed") === "true",
        context.getAttribute("aria-pressed") === "true",
        fit,
        row.sites.length ? row.sites : first.view.residues,
      );
    }
    function seek(i) {
      stop();
      draw(i);
    }
    function showTable() {
      table.replaceChildren();
      const key = tool.value;
      const title = node("h3", tools[key].title + " · " + stage().ensemble + " summaries");
      const matrix = node("table"),
        heading = matrix.createTHead().insertRow();
      const headers = ["Sites", ...runs.map((r) => "Seed " + r.seed)];
      if (comparisons.length) headers.push("Mean ± SEM");
      for (const h of headers) heading.append(node("th", h));
      const body = matrix.createTBody();
      stage().metrics[key].forEach((row, n) => {
        const tr = body.insertRow(),
          label = node("th");
        const select = btn(labels(row), () => {
          site.selectedIndex = n;
          site.onchange();
        });
        select.setAttribute("aria-pressed", index === n);
        label.append(select);
        tr.append(label);
        for (const [k, r] of runs.entries()) {
          const cell = tr.insertCell();
          cell.textContent = format(r.stages[j].metrics[key][n].value, tools[key].unit);
          if (k === active) cell.className = "pocket-active";
        }
        if (comparisons.length) {
          const result = comparisons[j].metrics[key][n];
          tr.insertCell().textContent =
            result.mean == null
              ? "Unavailable"
              : format(result.mean, tools[key].unit) +
                (result.interval95
                  ? " ± " + format(result.sem, tools[key].unit)
                  : " · no spread");
        }
      });
      table.append(title, matrix);
    }
    function refresh(frame, fit = false) {
      stop();
      const key = tool.value,
        definition = tools[key],
        row = record();
      const unit = definition.unit,
        result = comparisons[j]?.metrics[key][index];
      const fmt = (v) => format(v, unit);
      caption.textContent =
        first.view.residues.length +
        " fixed residues · selected at step zero of seed " +
        first.selection_seed +
        " · " +
        first.ca_serials.length +
        " Cα fit sites · " +
        first.reference;
      slider.max = stage().frames.length - 1;
      summary.textContent = fmt(row.value);
      method.textContent = definition.method;
      plot.replaceChildren();
      note.textContent = "Drag to rotate or pick an atom.";
      move = () => {};
      const series = runs.map((run) => run.stages[j].metrics[key][index].series);
      const visible = series
        .map((s, k) => (s.length && s.every(Number.isFinite) ? k : -1))
        .filter((k) => k >= 0);
      if (visible.includes(active)) {
        const lines = visible.map((k) => ({
          frames: runs[k].stages[j].frames.map((f, i) => ({
            time_ps: f.time_ps,
            values: { [key]: series[k][i] },
          })),
        }));
        move = chart(
          plot,
          lines,
          visible.indexOf(active),
          key,
          seek,
          definition.title,
          visible,
        );
        if (visible.length < runs.length)
          plot.append(
            node(
              "small",
              "Only runs with a complete series are plotted. See all summaries below.",
            ),
          );
      } else {
        plot.append(
          node(
            "p",
            row.note ||
              "One value per phase. Select a pair below or move the frame slider to inspect the two residues.",
            "map-empty",
          ),
        );
      }
      seeds.replaceChildren();
      runs.forEach((r, k) => {
        const b = btn("", () => {
          active = k;
          refresh(+slider.value, true);
        });
        const dot = node("i");
        dot.style.backgroundColor = colors[k % colors.length];
        b.append(dot, "Seed " + r.seed);
        b.setAttribute("aria-pressed", k === active);
        seeds.append(b);
      });
      average.replaceChildren(node("strong", labels(row) + " · seed " + runs[active].seed));
      if (!result) average.append(node("small", "One run. No between-run uncertainty."));
      else {
        if (result.mean != null)
          average.append(
            node(
              "span",
              "Across runs · " +
                fmt(result.mean) +
                (result.interval95 ? " ± " + fmt(result.sem) + " SEM" : ""),
            ),
          );
        if (result.interval95)
          average.append(
            node(
              "small",
              "95% t interval · " +
                result.interval95.map(fmt).join(" to ") +
                " · " +
                runs.length +
                " runs",
            ),
          );
        else average.append(node("small", result.note));
      }
      details.replaceChildren(
        fold("Selected sites and measurement details", JSON.stringify(row, null, 2)),
        fold(
          "Reference, protocol and file hashes",
          JSON.stringify(
            {
              method: first.method,
              comparison: data.method,
              selection: first.view.residues,
              selection_seed: first.selection_seed,
              protocol: data.protocol,
              protocol_sha256: data.protocol_sha256,
              runs: runs.map(({ view, tools, stages, ...evidence }) => evidence),
            },
            null,
            2,
          ),
        ),
      );
      save.textContent = stage().ensemble + " pocket CSV";
      showTable();
      draw(frame, fit);
    }
    function choices(reset) {
      const rows = stage().metrics[tool.value];
      const current = site.value;
      site.replaceChildren(...rows.map((r) => new Option(labels(r), labels(r))));
      const match = rows.findIndex((r) => labels(r) === current);
      site.selectedIndex = index = match < 0 ? 0 : match;
      refresh(reset ? stage().frames.length - 1 : +slider.value, reset);
    }
    site.onchange = () => {
      index = site.selectedIndex;
      refresh(+slider.value);
    };
    tool.onchange = () => choices(false);
    phase.onchange = () => {
      j = phase.selectedIndex;
      choices(true);
    };
    choices(true);
  }
  return { render };
})();
