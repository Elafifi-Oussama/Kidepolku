"use strict";

// Only use serials and coordinates from the selected phase of the same checked run.
const StudioInteractionMap = (() => {
  const names = {
    contact: "Heavy contacts",
    hydrophobic: "Hydrophobic",
    hydrogen: "Hydrogen geometry",
    salt_bridge: "Salt bridges",
    parallel: "Parallel rings",
    edge_face: "Edge-to-face rings",
  };
  const percent = (row) => +(row.occupancy * 100).toFixed(1) + "%";
  function select(title, options) {
    const field = node("select");
    field.setAttribute("aria-label", title);
    for (const [key, text] of options) field.add(new Option(text, key));
    return field;
  }
  function csv(s) {
    const lines = [
      "ensemble,frame,step,time_ps,class,system_residue,system_serials,present,distance_nm,angle_deg,max_offset_nm,min_offset_nm",
    ];
    for (const [kind, rows] of Object.entries(s.pairs)) {
      for (const row of rows) {
        s.steps.forEach((step, i) =>
          lines.push(
            [
              s.ensemble,
              i,
              step,
              s.times_ps[i],
              kind,
              row.residue,
              row.serials.join(" "),
              Number(row.frames.includes(i)),
              row.distance_nm[i],
              row.angle_deg?.[i],
              row.max_offset_nm?.[i],
              row.min_offset_nm?.[i],
            ].join(","),
          ),
        );
      }
    }
    return lines.join("\r\n") + "\r\n";
  }
  function scene(stage, view, reset, note, hydration = false) {
    const glass = node("div", "", "explorer-webgl");
    glass.tabIndex = 0;
    glass.setAttribute(
      "aria-label",
      (hydration ? "Selected water, residue and ligand." : "Selected residue and ligand.") +
        " Drag or use arrow keys to rotate.",
    );
    const key = node("div", "", "explorer-key");
    for (const [title, color] of [
      ["Protein C", "#88cfff"],
      ["Ligand C", "#ffbf49"],
      ["Selected sites", "#5af1cb"],
      ...(hydration ? [["Water O", "#47c6ff"]] : []),
    ]) {
      const group = node("span"),
        dot = node("i");
      dot.style.backgroundColor = color;
      group.append(dot, title);
      key.append(group);
    }
    stage.append(glass, key);
    let viewer, initial;
    const scale = () =>
      Math.min(1, glass.clientWidth / Math.max(1, glass.clientHeight)) || 1;
    let zoom = scale();
    const observer = new ResizeObserver(() => {
      if (!viewer || !glass.clientWidth) return;
      viewer.resize();
      viewer.zoom(scale() / zoom);
      zoom = scale();
    });
    function dispose() {
      observer.disconnect();
      viewer?.destroy();
      viewer = null;
    }
    function unavailable() {
      dispose();
      stage.replaceChildren(
        node("div", "3D unavailable. Use the measured distances and timeline.", "error"),
      );
      reset.hidden = true;
    }
    try {
      viewer = (window.$3Dmol || window["3Dmol"]).createViewer(glass, {
        backgroundColor: 0x0d2135,
        antialias: true,
        disableFog: true,
        upscale: false,
      });
      initial = viewer.getView();
      observer.observe(glass);
    } catch {
      unavailable();
    }
    glass.onkeydown = (e) => {
      const cmd = {
        ArrowLeft: [-10, "y"],
        ArrowRight: [10, "y"],
        ArrowUp: [-10, "x"],
        ArrowDown: [10, "x"],
      }[e.key];
      if (cmd && viewer) {
        e.preventDefault();
        viewer.rotate(...cmd);
        viewer.render();
      }
    };
    reset.onclick = () => {
      if (!viewer) return;
      viewer.setView(initial.slice());
      viewer.zoomTo();
      viewer.rotate(hydration ? -42 : 18, "y");
      viewer.rotate(hydration ? -22 : -70, "x");
      if (hydration) viewer.rotate(5, "z");
      zoom = scale();
      viewer.zoom((hydration ? 1.1 : 1.18) * zoom);
      viewer.render();
    };
    function draw(row, i, fit) {
      if (!viewer) return;
      const serials = new Set([...row.serials, ...(row.extraHydrogens || [])]);
      const water = new Set(row.water ? [row.water.oxygen, ...row.water.hydrogens] : []);
      const points = [],
        indices = new Map();
      view.atoms.forEach((a, k) => {
        if (!water.has(a.serial)) {
          if (!a.ligand && a.residue !== row.residue) return;
          if (a.element === "H" && !serials.has(a.serial)) return;
        }
        const [x, y, z] = view.points_nm[i][k];
        indices.set(a.serial, points.length);
        points.push({
          index: points.length,
          serial: a.serial,
          atom: a.name,
          elem: a.element,
          hetflag: a.ligand,
          x: x * 10,
          y: y * 10,
          z: z * 10,
          bonds: [],
          bondOrder: [],
        });
      });
      for (const [a, b] of view.links) {
        const m = indices.get(a),
          n = indices.get(b);
        if (m == null || n == null) continue;
        points[m].bonds.push(n);
        points[n].bonds.push(m);
        points[m].bondOrder.push(1);
        points[n].bondOrder.push(1);
      }
      const colors = { O: 0xff605d, N: 0x658aff, H: 0xf0f6ff, Cl: 0x69da83, S: 0xffda49 };
      const colorfunc = (a) => colors[a.elem] ?? (a.hetflag ? 0xffbf49 : 0x88cfff);
      viewer.removeAllModels();
      viewer.removeAllShapes();
      const model = viewer.addModel();
      model.addAtoms(points);
      model.setStyle(
        {},
        { stick: { radius: 0.16, colorfunc }, sphere: { scale: 0.2, colorfunc } },
      );
      model.setStyle(
        { serial: row.serials },
        { stick: { radius: 0.18, colorfunc }, sphere: { scale: 0.32, color: 0x5af1cb } },
      );
      if (row.water) {
        model.setStyle(
          { serial: [row.water.oxygen] },
          {
            stick: { radius: 0.13, color: 0x47c6ff },
            sphere: { scale: 0.39, color: 0x47c6ff },
          },
        );
        model.setStyle(
          { serial: row.water.hydrogens },
          {
            stick: { radius: 0.13, color: 0xf0f6ff },
            sphere: { scale: 0.25, color: 0xf0f6ff },
          },
        );
      }
      model.setClickable({}, true, (a) => {
        note.textContent =
          (water.has(a.serial) ? row.water.sites[0] : a.hetflag ? "Ligand" : row.residue) +
          " · " +
          a.atom +
          " #" +
          a.serial;
      });
      // Show a measurement, never an inferred covalent bond. Ring endpoints are centroids.
      const centroid = (sites) =>
        Object.fromEntries(
          ["x", "y", "z"].map((k) => [
            k,
            sites.reduce((v, p) => v + p[k], 0) / sites.length,
          ]),
        );
      const ends = row.serials.map((id) => points[indices.get(id)]);
      const groups =
        ends.length > 3
          ? [ends.filter((a) => !a.hetflag), ends.filter((a) => a.hetflag)]
          : [[ends[0]], [ends.at(-1)]];
      const segments = row.water
        ? [
            [[ends[0]], [ends[1]]],
            [[ends[1]], [ends[2]]],
          ]
        : [groups];
      for (const [a, b] of segments)
        viewer.addCylinder({
          start: centroid(a),
          end: centroid(b),
          dashed: true,
          dashLength: 0.19,
          gapLength: 0.13,
          radius: 0.06,
          color: row.frames.includes(i) ? 0x5af1cb : 0xc2d0db,
        });
      if (fit) reset.onclick();
      else viewer.render();
    }
    return { draw, dispose };
  }
  function display(area, data, s) {
    disposeMotion?.();
    const controls = node("div", "", "map-kinds");
    const detail = node("div");
    const save = node("div", "", "analysis-actions");
    save.append(
      btn(s.ensemble + " interactions CSV", () =>
        download(s.ensemble + "-interactions.csv", csv(s)),
      ),
      btn("Interaction JSON", () => download("interactions.json", data)),
    );
    const methods = fold(
      "Rules and file hashes",
      JSON.stringify({ ...data, stages: undefined }, null, 2),
    );
    const limits =
      data.limits +
      (data.minimization === "constrained_cap_observed"
        ? " A minimization pass hit its iteration limit."
        : "");
    area.replaceChildren(
      controls,
      detail,
      save,
      node("p", limits, "complex-limit"),
      methods,
    );
    let sceneView, timer;
    function cleanup() {
      clearInterval(timer);
      timer = null;
      sceneView?.dispose();
      sceneView = null;
    }
    disposeMotion = cleanup;
    function inspect(kind) {
      cleanup();
      for (const b of controls.children)
        b.setAttribute("aria-pressed", b.dataset.kind === kind);
      const rows = s.pairs[kind],
        residues = s.residues[kind];
      const rule = node("p", data.rules[kind], "map-rule");
      detail.replaceChildren(rule);
      if (!rows.length) {
        const extra =
          kind === "salt_bridge"
            ? " Eligible charged sites · ligand " +
              data.ligand_ions.length +
              " · protein " +
              data.protein_ion_sites +
              "."
            : kind === "parallel" || kind === "edge_face"
              ? " Rings screened · ligand " +
                data.ligand_rings.length +
                " · protein " +
                data.protein_rings +
                "."
              : "";
        detail.append(
          node(
            "p",
            "No matches in these " +
              s.frames +
              " samples." +
              extra +
              " This does not rule out other geometries or interactions.",
            "map-empty",
          ),
        );
        return;
      }
      const grid = node("div", "", "map-grid"),
        left = node("div"),
        main = node("div");
      const list = node("div", "", "map-residues");
      const header = node("div", "", "map-line");
      header.append(
        node("strong", "Residues · " + residues.length),
        node("small", "Any match"),
      );
      left.append(
        header,
        list,
        node(
          "small",
          "One count per saved frame, even when several pairs match. System PDB numbering.",
        ),
      );
      const bar = node("div", "", "map-line");
      const pair = select("Interaction sites", []);
      const stamp = node("strong");
      bar.append(pair, stamp);
      const stage = node("div", "", "explorer-stage");
      const facts = node("div", "", "map-line");
      const status = node("strong"),
        measure = node("span");
      facts.append(status, measure);
      const timeline = node("div", "", "map-timeline");
      const slider = node("input");
      Object.assign(slider, {
        type: "range",
        min: "0",
        max: String(s.frames - 1),
        value: "0",
        step: "1",
      });
      slider.setAttribute("aria-label", "Interaction frame");
      const play = btn("Play", () => {
        if (timer) return stop();
        if (+slider.value === s.frames - 1) draw(0);
        play.textContent = "Pause";
        timer = setInterval(() => {
          draw(+slider.value + 1);
          if (+slider.value === s.frames - 1) stop();
        }, 240);
      });
      const reset = btn("Reset view");
      const playback = node("div", "", "explorer-play");
      const clock = node("output");
      const note = node("small");
      const identity = node("small", "", "map-identity");
      playback.append(play, slider, clock, reset);
      main.append(bar, stage, facts, timeline, playback, identity, note);
      grid.append(left, main);
      detail.append(grid);
      sceneView = scene(stage, s.view, reset, note);
      let row;
      function stop() {
        clearInterval(timer);
        timer = null;
        play.textContent = "Play";
      }
      function draw(i, fit = false) {
        slider.value = i;
        clock.textContent = "Frame " + i + " · " + s.times_ps[i] + " ps";
        slider.setAttribute("aria-valuetext", clock.textContent);
        const present = row.frames.includes(i);
        status.textContent = present ? "Match" : "Outside rule";
        status.classList.toggle("match", present);
        measure.textContent =
          row.distance_nm[i].toFixed(4) +
          " nm" +
          (row.angle_deg ? " · " + row.angle_deg[i].toFixed(1) + "°" : "") +
          (row.max_offset_nm
            ? " · offset " +
              (kind === "parallel" ? row.max_offset_nm : row.min_offset_nm)[i].toFixed(3) +
              " nm"
            : "");
        timeline.querySelector(".current")?.classList.remove("current");
        timeline.children[i].classList.add("current");
        sceneView.draw(row, i, fit);
      }
      slider.oninput = () => {
        stop();
        draw(+slider.value);
      };
      function focus() {
        stop();
        row = rows[+pair.value];
        stamp.textContent = row.frames.length + " / " + s.frames + " · " + percent(row);
        identity.textContent =
          row.sites.join(" → ") + " · longest run " + row.longest_samples + " samples";
        note.textContent =
          "Drag to rotate. Select an atom for its serial. Dashes show the measured separation.";
        timeline.replaceChildren();
        s.steps.forEach((step, i) => {
          const tick = node("span", "", row.frames.includes(i) ? "present" : "");
          tick.title = "Step " + step + " · " + s.times_ps[i] + " ps";
          tick.onclick = () => {
            stop();
            draw(i);
          };
          timeline.append(tick);
        });
        draw(row.frames[0], true);
      }
      pair.onchange = focus;
      function choose(res) {
        for (const b of list.children)
          b.setAttribute("aria-pressed", b.dataset.residue === res);
        pair.replaceChildren();
        rows.forEach((r, i) => {
          if (r.residue !== res) return;
          const short = r.sites.map((s) => s.split(" ")[1]);
          const label =
            short.length > 3
              ? "Rings · " + short[0] + " … " + short.at(-1)
              : short.join(" → ");
          pair.add(new Option(res + " · " + label, i));
        });
        focus();
      }
      for (const r of residues) {
        const b = btn("", () => choose(r.residue), "map-residue");
        b.dataset.residue = r.residue;
        const mini = node("div", "", "map-mini");
        for (let i = 0; i < s.frames; i++)
          mini.append(node("span", "", r.frames.includes(i) ? "present" : ""));
        b.append(node("strong", r.residue), node("span", percent(r)), mini);
        list.append(b);
      }
      choose(residues[0].residue);
    }
    for (const [kind, label] of Object.entries(names)) {
      const b = btn("", () => inspect(kind), "light");
      b.dataset.kind = kind;
      b.append(label, node("span", s.pairs[kind].length));
      controls.append(b);
    }
    inspect("contact");
  }
  async function open(panel, current, hydration = false) {
    const root = node("div", "", "stability interaction-map");
    const top = node("div", "", "stability-row"),
      body = node("div");
    const note = node("div", "Reading the interaction map…");
    note.setAttribute("role", "status");
    top.append(node("h2", hydration ? "Water bridges" : "Interaction map"));
    root.append(top, note, body);
    panel.replaceChildren(root);
    const live = () => root.isConnected && current();
    try {
      const history = demo ? [] : (await api("stability", { action: "list" })).runs;
      if (!live()) return;
      const source = select("Interaction run", [
        ...(hydration
          ? [
              ["water-example", "BRD4 · JQ1 · recorded NVT + NPT"],
              ["water-startup", "BRD4 · JQ1 · recorded startup"],
            ]
          : [["recorded", "BRD4 · JQ1 · recorded startup"]]),
        ...history.map((r) => [r.key, "Pose " + r.pose + " · " + r.folder]),
      ]);
      top.append(source);
      let revision = 0;
      async function load() {
        disposeMotion?.();
        disposeMotion = null;
        const id = ++revision,
          key = source.value;
        note.textContent = "Reading the interaction map…";
        body.replaceChildren();
        try {
          const recorded = ["recorded", "water-example", "water-startup"].includes(key);
          const data = recorded
            ? demo
              ? demo[key === "recorded" ? "interactions" : key]
              : await api("stability", {
                  action: key === "recorded" ? "interaction-example" : key,
                })
            : await api("stability", {
                action: hydration ? "water-bridges" : "interactions",
                key,
              });
          if (!live() || id !== revision) return;
          note.textContent = "";
          const phase = select(
            "Interaction ensemble",
            data.stages.map((s, i) => [i, s.ensemble + " · " + s.frames + " frames"]),
          );
          const subtitle = node("small"),
            header = node("div", "", "stability-row"),
            content = node("div");
          header.append(subtitle);
          if (data.stages.length > 1) header.append(phase);
          body.append(header, content);
          phase.onchange = () => {
            const s = data.stages[+phase.value];
            subtitle.textContent =
              "OpenMM · " +
              s.ensemble +
              " · " +
              s.frames +
              " frames · " +
              s.times_ps[0] +
              " – " +
              s.times_ps.at(-1) +
              " ps · " +
              (hydration
                ? data.water_count.toLocaleString("en-US") + " TIP3P waters screened"
                : "Counts show distinct atom pairs, hydrogen triples or ring pairs.");
            if (hydration) StudioWaterBridges.display(content, data, s, scene);
            else display(content, data, s);
          };
          if (hydration) phase.selectedIndex = data.stages.length - 1;
          phase.onchange();
        } catch (e) {
          if (live() && id === revision) note.replaceChildren(failure(e));
        }
      }
      source.onchange = load;
      await load();
    } catch (e) {
      if (live()) note.replaceChildren(failure(e));
    }
  }
  return { open, names };
})();
