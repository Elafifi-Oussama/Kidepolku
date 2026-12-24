"use strict";

// The server computes every observable. The portable page only displays recorded outputs.
const StudioAnalysis = (() => {
  const structure = {
    ...StudioProtein.options,
    viewer: "3D trajectory viewer",
    contact_map: "Cα contact map",
    gyration: "Radius of gyration",
    hbonds: "Hydrogen bond · assigned triple",
  };
  const traces = {
    rmsd: "RMSD · deviation from a frame",
    rmsf: "RMSF · fluctuation per atom",
    distance: "Pair distance and contacts",
    rdf: "RDF · radial distribution",
    msd: "MSD · mean square displacement",
  };
  const transport = { diffusion: "Self-diffusion · 3D" };
  const thermal = {
    temperature: "Temperature",
    pressure: "Pressure",
    total_energy: "Total energy",
    potential_energy: "Potential energy",
    kinetic_energy: "Kinetic energy",
  };
  const reporter = {
    temperature: thermal.temperature,
    total_energy: thermal.total_energy,
    potential_energy: thermal.potential_energy,
    kinetic_energy: thermal.kinetic_energy,
    volume: "Box volume",
    density: "Density",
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
  function fitted(r, i) {
    const e = r.estimate;
    if (!e || i < e.fit_lags[0] || i > e.fit_lags[1]) return "";
    return e.intercept_nm2 + 6 * e.mean * r.lag_ps[i];
  }
  function csv(r) {
    if (r.metric in StudioProtein.options) return StudioProtein.csv(r);
    if (["viewer", "contact_map", "hbonds"].includes(r.metric))
      return StudioStructure.csv(r);
    if (r.centers_nm) {
      return (
        [
          "lower_nm,upper_nm,center_nm,pairs,ideal_pairs,g_r,coordination",
          ...r.values.map((g, i) =>
            [
              r.edges_nm[i],
              r.edges_nm[i + 1],
              r.centers_nm[i],
              r.counts[i],
              r.ideal[i],
              g,
              r.coordination[i],
            ].join(","),
          ),
        ].join("\r\n") + "\r\n"
      );
    }
    if (r.lag_ps) {
      const header =
        "lag_frames,lag_ps,origins_per_path,msd_nm2" +
        (r.estimate ? ",fitted_msd_nm2" : "");
      return (
        [
          header,
          ...r.values.map((v, i) =>
            [i, r.lag_ps[i], r.origins[i], v, ...(r.estimate ? [fitted(r, i)] : [])].join(
              ",",
            ),
          ),
        ].join("\r\n") + "\r\n"
      );
    }
    const profile = r.metric === "rmsf";
    const column = r.metric + "_" + r.unit.replaceAll("/", "_per_");
    const rows = [profile ? "atom_id," + column : "frame,step,time_ps," + column];
    r.values.forEach((value, i) =>
      rows.push(
        (profile ? [r.atom_ids[i], value] : [i, r.steps[i], r.times_ps[i], value]).join(
          ",",
        ),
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
    const xs = profile ? r.atom_ids : r.centers_nm || r.lag_ps || r.times_ps;
    const axis = r.residue_labels
      ? "Residue number"
      : r.centers_nm
        ? "Radius (nm)"
        : r.lag_ps
          ? "Lag (ps)"
          : "";
    const fit = r.estimate?.fit_lags.map((i) => ({ i, y: fitted(r, i) }));
    const graph = chart(xs, r.values, profile, false, 5, axis, fit);
    graph.setAttribute(
      "aria-label",
      r.centers_nm
        ? "Dimensionless g(r) by radius in nm"
        : r.lag_ps
          ? "Mean square displacement in square nm by lag in ps"
          : r.title +
            " in " +
            r.unit +
            (r.residue_labels
              ? " by residue"
              : profile
                ? " by atom ID"
                : " over time in ps"),
    );
    if (r.present) {
      graph.querySelectorAll("circle").forEach((el, i) => {
        if (!r.present[i]) {
          el.setAttribute("fill", "#bd4b0d");
          el.setAttribute("r", 4.5);
        }
      });
    }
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
    slider.value = r.centers_nm
      ? r.values.indexOf(Math.max(...r.values))
      : r.lag_ps
        ? xs.length - 1
        : 0;
    slider.setAttribute(
      "aria-label",
      r.centers_nm
        ? "Inspect shell"
        : r.lag_ps
          ? "Inspect lag"
          : profile
            ? r.residue_labels
              ? "Inspect Cα residue"
              : "Inspect atom"
            : "Inspect frame",
    );
    const reading = node("output");
    const move = () => {
      const i = slider.valueAsNumber;
      const x = 84 + 423 * (profile ? (i + 0.5) / xs.length : i / (xs.length - 1));
      mark.setAttribute("x1", x);
      mark.setAttribute("x2", x);
      if (r.centers_nm) {
        reading.textContent =
          "[" +
          number(r.edges_nm[i]) +
          ", " +
          number(r.edges_nm[i + 1]) +
          ") nm · g(r) " +
          number(r.values[i]) +
          " · " +
          fmt(r.counts[i]) +
          " pairs · " +
          number(r.coordination[i]) +
          " cumulative neighbors per site";
      } else if (r.lag_ps) {
        reading.textContent =
          "Lag " +
          i +
          " · " +
          number(xs[i]) +
          " ps · MSD " +
          number(r.values[i]) +
          " nm² · " +
          r.origins[i] +
          " origins per path";
      } else
        reading.textContent =
          (profile
            ? (r.residue_labels?.[i] ?? "Atom " + xs[i])
            : "Frame " + i + " · step " + r.steps[i] + " · " + number(xs[i]) + " ps") +
          "   ·   " +
          number(r.values[i]) +
          " " +
          r.unit;
      if (r.present)
        reading.textContent +=
          " · " + number(r.angles_deg[i]) + "° · " + (r.present[i] ? "Present" : "Absent");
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
    const e = r.estimate;
    const stats = node("div", "", "analysis-stats");
    const peak = r.values ? Math.max(...r.values) : 0;
    const title = node("div", "", "analysis-heading");
    title.append(
      node("h2", r.title + " · " + (e ? e.unit : r.centers_nm ? "g(r)" : r.unit)),
      node("span", r.example ? "Recorded example" : "Local files"),
    );
    const count = r.frames ?? r.values.length;
    const duration = r.frames
      ? r.last_time_ps - r.first_time_ps
      : r.times_ps.at(-1) - r.times_ps[0];
    const info = [
      r.atoms ? r.atoms + " atoms" : null,
      e ? e.paths.length + " paths" : null,
      count + (e ? " frames each" : " samples"),
      number(duration) + " ps span",
    ];
    if (r.reference !== undefined) info.push("Reference frame " + r.reference);
    if (r.metric === "distance") info.push("IDs " + r.atom_ids.join(" and "));
    panel.replaceChildren(title, node("small", info.filter(Boolean).join(" · ")));
    if (r.metric in StudioProtein.options) {
      StudioProtein.show(panel, r, stat, stats, plot);
    } else if (r.metric === "viewer") {
      StudioStructure.movie(panel, r);
    } else if (r.metric === "contact_map") {
      stats.append(
        stat("Cα sites", r.atom_ids.length),
        stat("Pairs seen", r.pairs_seen),
        stat("In all frames", r.persistent_pairs),
      );
      panel.append(
        stats,
        node(
          "p",
          "Nearest Cα distance < " + number(r.cutoff_nm) + " nm",
          "analysis-method",
        ),
      );
      StudioStructure.contacts(panel, r);
    } else if (r.metric === "hbonds") {
      stats.append(
        stat("Present", r.present.filter(Boolean).length + " / " + count),
        stat("Occupancy", fmt(+(100 * r.occupancy).toFixed(2)) + "%"),
        stat("Min angle", fmt(+Math.min(...r.angles_deg).toFixed(2)) + "°"),
      );
      panel.append(
        node("p", r.labels.join(" → "), "analysis-method"),
        node(
          "small",
          "D–A < " +
            number(r.cutoff_nm) +
            " nm and D–H–A > " +
            number(r.angle_deg) +
            "°. Orange points fail at least one test.",
        ),
      );
    } else if (e) {
      stats.append(
        stat("Mean D", number(e.mean)),
        stat("Replica SEM", number(e.sem)),
        stat("Log slope", number(e.log_slope)),
      );
    } else if (r.centers_nm) {
      stats.append(
        stat("Largest g(r)", number(peak)),
        stat(
          "Shell center (nm)",
          peak ? number(r.centers_nm[r.values.indexOf(peak)]) : "No pairs",
        ),
        stat("Shells", r.values.length),
      );
    } else if (r.lag_ps) {
      stats.append(
        stat("Last MSD (nm²)", number(r.values.at(-1))),
        stat("Max lag (ps)", number(r.lag_ps.at(-1))),
        stat("Selected sites", r.atom_ids.length),
      );
    } else if (profile) {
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
    if (r.values) panel.append(stats);
    if (e) {
      const [a, b] = e.fit_lags;
      panel.append(
        node(
          "p",
          "95% Student interval " + e.interval95.map(number).join(" to ") + " " + e.unit,
          "analysis-method",
        ),
        node(
          "small",
          "Mean MSD (nm²) · dashed fit from " +
            number(r.lag_ps[a]) +
            " to " +
            number(r.lag_ps[b]) +
            " ps. D is the slope divided by six.",
        ),
      );
    }
    if (r.values) panel.append(plot(r, profile));
    if (e) {
      const details = node("details", "", "analysis-replicas");
      details.append(node("summary", "Estimates by seed · " + e.unit));
      for (const path of e.paths)
        details.append(
          node("div", "Seed " + path.seed + " · " + number(path.value) + " " + e.unit),
        );
      details.append(
        node("small", "Window and drift rationale · " + r.provenance.justification),
      );
      panel.append(details);
    }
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
          (profile || !r.values || r.present || r.lag_ps || r.centers_nm
            ? ""
            : (r.discarded_samples
                ? "Skipped " +
                  r.discarded_samples +
                  " of " +
                  r.input_samples +
                  " samples at your request. "
                : "All samples included. ") + "Diagnostics cannot prove equilibration."),
      ),
    );
    const controls = node("div", "", "analysis-actions");
    const stem = "kidepolku-" + r.metric;
    controls.append(
      btn("Export CSV", () => download(stem + ".csv", csv(r))),
      btn("Analysis JSON", () => download(stem + ".json", r)),
    );
    if (e)
      controls.append(
        btn("Estimates CSV", () =>
          download(
            "kidepolku-diffusion-estimates.csv",
            [
              "seed,D_nm2_per_ps,mean_nm2_per_ps,SEM_nm2_per_ps,low95_nm2_per_ps,high95_nm2_per_ps",
              ...e.paths.map((p) =>
                [p.seed, p.value, e.mean, e.sem, ...e.interval95].join(","),
              ),
            ].join("\r\n") + "\r\n",
          ),
        ),
      );
    const {
      values,
      times_ps,
      steps,
      positions_nm,
      counts,
      codes,
      phi_deg,
      psi_deg,
      area_nm2,
      pairs,
      ...details
    } = r;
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
  async function open(initialLigand, profile, initialSource) {
    const root = node("div", "", "analysis-layout");
    const form = node("form", "", "analysis-form");
    const panel = node("section", "", "analysis-panel");
    const source = choice({
      example: "Argon · recorded example",
      protein: "Ubiquitin · OpenMM example",
      preparation: "Prepare protein · PDB",
      "protein-water": "Protein in water · OpenMM",
      ligand: "Prepare ligand · 3D",
      docking: "Dock ligand · Vina",
      stability: "Equilibration & stability",
      interactions: "Protein–ligand interaction map",
      "water-bridges": "Protein–ligand water bridges",
      "interaction-replicas": "Protein–ligand interaction replicas",
      "ligand-stability": "Ligand stability",
      "pocket-dynamics": "Pocket dynamics",
      brd4: "BRD4 + JQ1 · 3MXF example",
      pdb: "Protein + ligand · PDB",
      dump: "LAMMPS · custom dump",
      replicas: "LAMMPS · diffusion replicas",
      log: "LAMMPS · thermo log",
      state: "OpenMM · state CSV",
      xvg: "GROMACS · energy XVG",
      dcd: "PDB + DCD + atom map",
    });
    const inputs = node("div");
    const fields = node("div");
    const issue = node("div");
    issue.setAttribute("role", "alert");
    const submit = btn("Analyze files", null, "primary");
    submit.type = "submit";
    const note = node("small");
    if (profile) {
      StudioModes.sidebar(form, source, profile);
    } else form.append(field("Data source", source));
    form.append(inputs, fields, note, issue, submit);
    root.append(form, panel);
    if (profile) $("specialty").replaceChildren(root);
    else modal("Analyze", root);
    const visible = () => root.isConnected && (profile || $("modal").open);
    let preparedProtein,
      preparedLigand,
      metric,
      files,
      clock,
      units,
      trusted,
      discard,
      request,
      examples,
      revision = 0;
    function clear() {
      disposeMotion?.();
      disposeMotion = null;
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
    async function controls() {
      clear();
      const m = metric.value;
      fields.replaceChildren();
      const example = ["example", "protein"].includes(source.value);
      submit.hidden = example || !!demo;
      if (example) {
        note.textContent =
          source.value === "protein"
            ? "PDB 1UBQ · chain A · OpenMM in water, 300 K. 31 frames including startup. Minimization reached its iteration cap. This 1.2 ps sample cannot establish stability."
            : m === "diffusion"
              ? "Separate NVT example · 125 argon atoms at 85 K · five seeds · 80 frames per path, every 0.4 ps after 40 ps of warmup. A short demonstration."
              : "216 argon atoms · NVT at 85 K · 2 fs timestep. Saved every 10 steps for 4 ps. These short LAMMPS results include startup.";
        if (m in StudioProtein.options && !examples[m]) {
          const active = revision;
          panel.textContent = "Loading the recorded protein…";
          try {
            Object.assign(
              examples,
              await api(m === "fold" ? "analysis-fold" : "analysis-protein-tools"),
            );
          } catch (error) {
            if (active === revision) panel.replaceChildren(failure(error));
            return;
          }
          if (active !== revision || !visible()) return;
        }
        show(panel, examples[m]);
        return;
      }
      if (demo) {
        note.textContent =
          "The portable preview includes recorded argon and protein examples. Install Studio to analyze your own files.";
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
      if (["log", "state", "xvg"].includes(source.value))
        note.textContent =
          "4 MiB · 2–2,000 regular samples. Keep at least two. The time axis retains the original clock.";
      if (source.value === "xvg") {
        const atoms = input("number");
        atoms.step = "1";
        atoms.min = "2";
        atoms.max = "4000";
        const dt = input("number");
        fields.append(
          field("Atom count", atoms),
          field("Timestep (fs)", dt),
          node(
            "small",
            "Use Kidepolku’s unconstrained GROMACS cell. Include every step from zero, with linear center-of-mass motion removed.",
          ),
        );
        request = () => ({ atoms: atoms.valueAsNumber, timestep_fs: dt.valueAsNumber });
        return;
      }
      if (source.value === "state" || m in thermal) return;
      if (m in StudioProtein.options) {
        const whole = input("checkbox");
        const probe = input("number", "0.14");
        const cutoff = input("number", "0.35");
        const angle = input("number", "150");
        if (m === "sasa") fields.append(field("Probe radius (nm)", probe));
        if (m === "backbone")
          fields.append(
            field("Maximum N–O (nm)", cutoff),
            field("Minimum N–H–O (degrees)", angle),
          );
        fields.append(
          node(
            "small",
            "One connected standard peptide chain, 3–200 residues. Needs the writer’s bonds, reliable images and the mdtraj extra. The backbone scan needs explicit N–H sites.",
          ),
          check("I confirm one whole protein chain in every frame.", whole),
        );
        request = () => ({
          whole: whole.checked,
          ...(m === "sasa"
            ? { probe_nm: probe.valueAsNumber }
            : m === "backbone"
              ? { cutoff_nm: cutoff.valueAsNumber, angle_deg: angle.valueAsNumber }
              : {}),
        });
        return;
      }
      if (m === "contact_map") {
        const cutoff = input("number", "0.8");
        fields.append(
          field("Cα cutoff (nm)", cutoff),
          node(
            "small",
            "All distinct pairs of carbon sites named CA, including sequence neighbors. Requires an orthorhombic cell.",
          ),
        );
        request = () => ({ cutoff_nm: cutoff.valueAsNumber });
        return;
      }
      if (m === "hbonds") {
        const ids = ["Donor", "Hydrogen", "Acceptor"].map((label) => {
          const el = input("number");
          el.min = 1;
          el.step = 1;
          fields.append(field(label + " serial", el));
          return el;
        });
        const cutoff = input("number", "0.35"),
          angle = input("number", "150");
        fields.append(
          field("Maximum D–A (nm)", cutoff),
          field("Minimum D–H–A (degrees)", angle),
          node(
            "small",
            "Assign a donor, its bonded H and an acceptor using PDB serials. The writer map must include bonds. Both limits are strict.",
          ),
        );
        request = () => ({
          sites: ids.map((el) => el.valueAsNumber).join(","),
          cutoff_nm: cutoff.valueAsNumber,
          angle_deg: angle.valueAsNumber,
        });
        return;
      }
      const pair = m === "distance",
        dcd = source.value === "dcd";
      const sites = input("text", pair ? "" : "all");
      sites.placeholder = pair ? "e.g. 1,2" : "all or 1,3-6";
      fields.append(
        field((pair ? "Two " : "") + (dcd ? "PDB serials" : "Atom IDs"), sites),
      );
      if (m === "viewer") {
        const mode = choice({
          "": "Choose coordinates",
          saved: "Saved · points only",
          continuous: "Continuous · use image flags",
        });
        mode.required = true;
        fields.append(
          field("Playback positions", mode),
          node(
            "small",
            dcd
              ? "Enter CA for a continuous Cα trace, all for every site or a serial list. Continuous playback requires reliable images and a whole starting structure."
              : "Use all or a list of IDs. Continuous playback requires ix iy iz. No atom types or bonds are inferred.",
          ),
        );
        request = () => ({ sites: sites.value.trim(), coordinates: mode.value });
      } else if (m === "gyration") {
        const whole = input("checkbox");
        fields.append(
          node(
            "small",
            "Use all, CA or a serial list. Requires masses in the writer map. Image flags restore continuity when available.",
          ),
          check(
            "I confirm that the selected structure is whole in each analyzed frame.",
            whole,
          ),
        );
        request = () => ({ sites: sites.value.trim(), whole: whole.checked });
      } else if (m === "rdf") {
        const radius = input("number", "1"),
          bins = input("number", "50"),
          confirmed = input("checkbox");
        bins.step = 1;
        bins.min = 2;
        bins.max = 500;
        fields.append(
          field("Outer radius (nm)", radius),
          field("Shell count", bins),
          node(
            "small",
            "Use at most half the shortest cell edge. Select at least two atoms of one element.",
          ),
        );
        if (!dcd)
          fields.append(check("All selected IDs belong to one element.", confirmed));
        request = () => ({
          sites: sites.value.trim(),
          radius_nm: radius.valueAsNumber,
          bins: bins.valueAsNumber,
          ...(dcd ? {} : { one_element: confirmed.checked }),
        });
      } else if (m === "msd") {
        const lag = input("number");
        lag.min = 1;
        lag.step = 1;
        lag.placeholder = "e.g. 50 for 201 frames";
        fields.append(
          field("Maximum lag (frames)", lag),
          node(
            "small",
            "Use fewer than the number of frames. Requires image flags. All origins, no fit, drift retained.",
          ),
        );
        request = () => ({ sites: sites.value.trim(), max_lag: lag.valueAsNumber });
      } else if (m === "diffusion") {
        const selected = Array.from(files[0].files);
        const first = input("number"),
          last = input("number"),
          confirmed = input("checkbox");
        for (const lag of [first, last]) {
          lag.step = 1;
          lag.min = 1;
          lag.max = 500;
        }
        const reason = node("textarea");
        reason.rows = 3;
        reason.maxLength = 1000;
        reason.required = true;
        const seeds = [];
        if (selected.length < 2 || selected.length > 32)
          fields.append(
            node("small", "Choose 2–32 dumps with ix iy iz in one file selection."),
          );
        else {
          const list = node("div", "", "analysis-seeds");
          selected.forEach((f, i) => {
            const seed = input("number");
            seed.step = 1;
            seed.min = 1;
            seed.max = 900000000;
            seeds.push(seed);
            list.append(field("Seed " + (i + 1) + " · " + f.name, seed));
          });
          fields.append(list);
        }
        fields.append(
          field("First lag (frames)", first),
          field("Last lag (frames)", last),
          node(
            "small",
            "Use at least three positive lag indices up to a quarter of the frames. No alignment or drift removal.",
          ),
          field("Why this lag range and negligible drift?", reason),
          check(
            "I confirm independent seeds, reliable image flags and the same protocol and sites.",
            confirmed,
          ),
        );
        request = () => ({
          sites: sites.value.trim(),
          seeds: seeds.map((s) => s.valueAsNumber),
          first_lag: first.valueAsNumber,
          last_lag: last.valueAsNumber,
          independent: confirmed.checked,
          justification: reason.value.trim(),
        });
      } else if (pair) {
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
    async function complexSource(kind) {
      clear();
      const active = revision;
      const current = () => active === revision && !!visible();
      fields.replaceChildren();
      submit.hidden = true;
      note.textContent =
        "One deposited protein chain and one selected ligand. Heavy-atom contacts with optional H geometry. No assembly expansion, docking or binding score.";
      if (kind === "brd4") {
        panel.textContent = "Reading BRD4 and JQ1…";
        try {
          const report = demo ? demo.pocket : await api("analysis-pocket");
          if (current()) StudioPocket.show(panel, report, true);
        } catch (e) {
          if (current()) panel.replaceChildren(failure(e));
        }
        return;
      }
      if (demo) {
        panel.textContent =
          "Install Studio to inspect your own PDB. Choose BRD4 + JQ1 for a recorded example.";
        return;
      }
      panel.textContent =
        "Open a single-model PDB with ATOM and HETATM records to list ligand candidates.";
      const file = input("file");
      files = [file];
      inputs.append(field("Complex PDB", file));
      file.onchange = async () => {
        clear();
        fields.replaceChildren();
        submit.hidden = true;
        const id = revision;
        const raw = file.files[0];
        if (!raw) return;
        try {
          if (raw.size > 4 * 1024 * 1024) throw Error("Select a PDB up to 4 MiB.");
          panel.textContent = "Checking structure…";
          const options = await api("analyze", {
            source: "pdb",
            metric: "ligands",
            files: [await encoded(raw)],
          });
          if (id !== revision || !visible()) return;
          const ligand = choice({ "": "Choose a residue" });
          for (const [key, name] of Object.entries(options.candidates))
            ligand.add(new Option(name + " · " + key, key));
          ligand.required = true;
          fields.append(
            field("Ligand residue", ligand),
            node(
              "small",
              "Candidates include buffers and additives. Confirm the ligand identity.",
            ),
          );
          const label = choice({ "": "Choose a label" });
          if (options.labels.length) {
            for (const l of options.labels) label.add(new Option(l, l));
            label.required = true;
            fields.append(field("Altloc across this model", label));
          }
          request = () => ({ ligand: ligand.value, altloc: label.value || null });
          submit.hidden = false;
          panel.textContent =
            "Confirm the ligand and any alternate locations, then select Analyze files.";
        } catch (err) {
          if (id === revision) panel.replaceChildren(failure(err));
        }
      };
    }
    const dedicated = new Set([
      "preparation",
      "protein-water",
      "ligand",
      "docking",
      "stability",
      "interactions",
      "water-bridges",
      "interaction-replicas",
      "ligand-stability",
      "pocket-dynamics",
    ]);
    function configure() {
      if (profile) StudioModes.highlight(form, source.value);
      inputs.replaceChildren();
      const kind = source.value;
      if (dedicated.has(kind)) {
        clear();
        fields.replaceChildren();
        submit.hidden = true;
        note.textContent = "";
        const active = revision;
        if (kind === "protein-water") {
          StudioProteinWater.open(
            inputs,
            panel,
            () => active === revision && !!visible(),
            field,
            choice,
            input,
            check,
            preparedProtein,
            () => {
              source.value = "preparation";
              configure();
            },
          );
          return;
        }
        if (
          ["interaction-replicas", "ligand-stability", "pocket-dynamics"].includes(kind)
        ) {
          StudioInteractionReplicas.open(
            panel,
            () => active === revision && !!visible(),
            kind,
          );
          return;
        }
        if (kind === "interactions" || kind === "water-bridges") {
          StudioInteractionMap.open(
            panel,
            () => active === revision && !!visible(),
            kind === "water-bridges",
          );
          return;
        }
        if (kind === "stability") {
          StudioStability.open(panel, () => active === revision && !!visible());
          return;
        }
        if (kind === "docking") {
          StudioDocking.open(
            inputs,
            panel,
            () => active === revision && !!visible(),
            field,
            choice,
            input,
            check,
            preparedLigand,
          );
          return;
        }
        if (kind === "ligand") {
          StudioLigand.open(
            inputs,
            panel,
            () => active === revision && !!visible(),
            field,
            choice,
            input,
            check,
            initialLigand,
            (data) => {
              preparedLigand = data;
              source.value = "docking";
              configure();
            },
          );
          return;
        }
        StudioPreparation.open(
          inputs,
          panel,
          () => active === revision && !!visible(),
          field,
          choice,
          input,
          check,
          encoded,
          (model) => {
            preparedProtein = model;
            source.value = "protein-water";
            configure();
          },
        );
        return;
      }
      if (["brd4", "pdb"].includes(kind)) {
        metric = { value: "pocket" };
        complexSource(kind);
        return;
      }
      const options =
        kind === "example"
          ? { ...traces, ...transport, ...thermal }
          : kind === "protein"
            ? structure
            : kind === "dcd"
              ? { ...traces, ...structure }
              : kind === "state"
                ? reporter
                : ["log", "xvg"].includes(kind)
                  ? thermal
                  : kind === "replicas"
                    ? transport
                    : { ...traces, viewer: structure.viewer };
      metric = choice(StudioModes.metrics(options, profile, kind));
      metric.onchange = controls;
      inputs.append(field("Observable", metric));
      files = [];
      if (!["example", "protein"].includes(kind) && !demo) {
        const labels =
          kind === "dcd"
            ? ["PDB topology", "DCD trajectory", "Writer map (.atoms.json)"]
            : [
                kind === "state"
                  ? "StateDataReporter CSV"
                  : kind === "xvg"
                    ? "energy.xvg"
                    : kind === "log"
                      ? "Log file"
                      : kind === "replicas"
                        ? "Replica dumps"
                        : "Dump file",
              ];
        for (const label of labels) {
          const file = input("file");
          if (kind === "replicas") {
            file.multiple = true;
            file.onchange = controls;
          }
          inputs.append(field(label, file));
          files.push(file);
        }
        if (["log", "state", "xvg"].includes(kind)) {
          discard = input("number", "0");
          discard.min = "0";
          discard.step = "1";
          discard.max = "1998";
          inputs.append(field("Leading samples to discard", discard));
        }
        if (kind === "dump" || kind === "replicas") {
          clock = input("number");
          clock.placeholder = "From the LAMMPS input";
          units = input("checkbox");
          inputs.append(
            field("Timestep (fs)", clock),
            check("I confirm units real and stable atom IDs.", units),
          );
        } else if (kind === "dcd") {
          trusted = input("checkbox");
          inputs.append(
            check("These files and the original writer map are trusted.", trusted),
          );
        } else if (kind === "state")
          inputs.append(
            node(
              "small",
              "Select a recorded quantity. Use a numeric, comma-separated report with Step, Time (ps) and labelled units. No pressure is inferred.",
            ),
          );
        else if (kind === "log")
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
      if (!dedicated.has(source.value) && e.target !== source && e.target !== metric)
        clear();
    };
    form.onsubmit = async (e) => {
      e.preventDefault();
      if (
        demo ||
        ["example", "protein", "brd4"].includes(source.value) ||
        dedicated.has(source.value)
      )
        return;
      clear();
      const active = revision;
      const selected = files.flatMap((el) => Array.from(el.files));
      const payload = { source: source.value, metric: metric.value, ...request() };
      if (source.value === "dump" || source.value === "replicas")
        Object.assign(payload, {
          units: units.checked ? "real" : "",
          timestep_fs: clock.valueAsNumber,
        });
      if (["log", "state", "xvg"].includes(source.value))
        payload.discard = discard.valueAsNumber;
      if (source.value === "dcd") payload.trusted = trusted.checked;
      try {
        if (source.value === "replicas" && (selected.length < 2 || selected.length > 32))
          throw Error("Select 2–32 independently seeded dumps.");
        if (selected.reduce((n, f) => n + f.size, 0) > 4 * 1024 * 1024)
          throw Error("Select files up to 4 MiB combined.");
        panel.textContent = "Reading and checking local data…";
        submit.disabled = true;
        payload.files = await Promise.all(selected.map(encoded));
        if (active !== revision || !visible()) return;
        const report = await api("analyze", payload);
        if (active !== revision || !visible()) return;
        if (source.value === "pdb") StudioPocket.show(panel, report, false);
        else show(panel, report);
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
      examples = demo
        ? demo.analysis
        : Object.assign(
            {},
            ...(await Promise.all([
              api("analysis-example"),
              api("analysis-transport"),
              api("analysis-protein"),
            ])),
          );
      if (!visible()) return;
      source.disabled = false;
      if (profile)
        form.querySelectorAll("[data-tool]").forEach((b) => (b.disabled = false));
      if (!profile && typeof initialLigand === "string") source.value = "ligand";
      if (!profile && initialSource && Array.from(source.options).some(o => o.value === initialSource))
        source.value = initialSource;
      source.onchange = configure;
      configure();
    } catch (err) {
      panel.replaceChildren(failure(err));
    }
  }
  return { open, plot, stat };
})();
