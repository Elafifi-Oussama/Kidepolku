"use strict";

// Each replica has its own stationary reference and its own protein fit.
const StudioLigandStability = (() => {
  const metrics = {
    pose_rmsd: ["Pose RMSD", "Heavy-atom displacement after fitting the protein Cα sites."],
    centroid_shift: [
      "Centroid shift",
      "Distance from the starting heavy-atom centre. All ligand atoms have equal weight, excluding H.",
    ],
    rotation: [
      "Rotation",
      "Smallest angle of the best rigid rotation from the starting ligand. Internal changes can affect this angle.",
    ],
    shape_rmsd: [
      "Shape RMSD",
      "Residual heavy-atom displacement after also fitting the ligand to its starting shape.",
    ],
  };
  const colors = [
    "#007d70",
    "#c05b16",
    "#505bc4",
    "#ac3975",
    "#3b7498",
    "#776318",
    "#70479c",
    "#42772b",
  ];
  const format = (key, x) =>
    key === "rotation" ? x.toFixed(2) + "°" : x.toFixed(4) + " nm";
  const keys = Object.keys(metrics);
  function csv(data, j) {
    const lines = [
      "startup_seed,phase,frame,step,time_ps,pose_rmsd_nm,centroid_shift_nm,rotation_deg,shape_rmsd_nm",
    ];
    for (const run of data.runs) {
      const s = run.stages[j];
      s.frames.forEach((f, i) =>
        lines.push(
          [
            run.seed,
            s.ensemble,
            i,
            f.step,
            f.time_ps,
            ...keys.map((k) => f.values[k]),
          ].join(","),
        ),
      );
    }
    return lines.join("\r\n") + "\r\n";
  }

  function scene(stage, note, reset, highlight = false) {
    const glass = node("div", "", "explorer-webgl");
    glass.tabIndex = 0;
    glass.setAttribute(
      "aria-label",
      highlight
        ? "Selected pocket residues and ligand. Drag or use arrow keys to rotate."
        : "Current ligand and step-zero overlay. Drag or use arrow keys to rotate.",
    );
    const key = node("div", "", "explorer-key");
    const legend = [];
    for (const [label, color] of [
      [highlight ? "Ligand" : "Current", "#ffbf49"],
      ["Step zero", "#4aefd7"],
      [highlight ? "Selected" : "Pocket", highlight ? "#61b8ff" : "#94b4ce"],
    ]) {
      const group = node("span"),
        dot = node("i");
      dot.style.backgroundColor = color;
      group.append(dot, label);
      key.append(group);
      legend.push(group);
    }
    stage.append(glass, key);
    let viewer, initial;
    const size = () =>
      Math.min(1, glass.clientWidth / Math.max(1, glass.clientHeight)) || 1;
    let scale = size();
    const observer = new ResizeObserver(() => {
      if (!viewer || !glass.clientWidth) return;
      viewer.resize();
      viewer.zoom(size() / scale);
      scale = size();
    });
    function dispose() {
      observer.disconnect();
      viewer?.destroy();
      viewer = null;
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
      dispose();
      stage.replaceChildren(
        node("div", "3D unavailable. Use the measurements and timeline.", "error"),
      );
      reset.hidden = note.hidden = true;
    }
    reset.onclick = () => {
      if (!viewer) return;
      viewer.setView(initial.slice());
      viewer.zoomTo(highlight ? {} : { hetflag: true });
      viewer.rotate(-38, "y");
      viewer.rotate(-31, "x");
      scale = size();
      viewer.zoom(0.94 * scale);
      viewer.render();
    };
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
    function draw(view, frame, overlay, pocket, fit, selected = []) {
      if (!viewer) return;
      legend[1].hidden = !overlay;
      legend[2].hidden = !highlight && !pocket;
      viewer.removeAllModels();
      function add(points, ref) {
        const index = new Map(),
          atoms = [];
        view.atoms.forEach((a, i) => {
          if (highlight) {
            if (ref && (a.ligand || !selected.includes(a.residue))) return;
            if (!ref && !a.ligand && !pocket && !selected.includes(a.residue)) return;
          } else if (!a.ligand && (ref || !pocket)) return;
          const [x, y, z] = points[i];
          index.set(i, atoms.length);
          atoms.push({
            index: atoms.length,
            serial: a.serial,
            atom: a.name,
            elem: a.element,
            hetflag: a.ligand,
            x: 10 * x,
            y: 10 * y,
            z: 10 * z,
            bonds: [],
            bondOrder: [],
          });
        });
        for (const [a, b] of view.links) {
          if (!index.has(a) || !index.has(b)) continue;
          const i = index.get(a),
            j = index.get(b);
          atoms[i].bonds.push(j);
          atoms[j].bonds.push(i);
          atoms[i].bondOrder.push(1);
          atoms[j].bondOrder.push(1);
        }
        const model = viewer.addModel();
        model.addAtoms(atoms);
        if (ref) {
          model.setStyle(
            {},
            {
              stick: { radius: 0.083, color: 0x4aefd7 },
              sphere: { scale: 0.09, color: 0x4aefd7 },
            },
          );
          return;
        }
        const palette = { O: 0xff655c, N: 0x668dff, S: 0xffdb4d, Cl: 0x5eda96 };
        const colorfunc = (a) => palette[a.elem] ?? 0xffbf49;
        model.setStyle(
          { hetflag: false },
          { stick: { radius: 0.085, color: 0x94b4ce, opacity: 0.48 } },
        );
        if (highlight) {
          const serial = view.atoms
            .filter((a) => selected.includes(a.residue))
            .map((a) => a.serial);
          model.setStyle(
            { serial },
            {
              stick: { radius: 0.16, color: 0x61b8ff },
              sphere: { scale: 0.19, color: 0x61b8ff },
            },
          );
        }
        model.setStyle(
          { hetflag: true },
          { stick: { radius: 0.16, colorfunc }, sphere: { scale: 0.2, colorfunc } },
        );
        model.setClickable({}, true, (a) => {
          const site = view.atoms.find((s) => s.serial === a.serial);
          note.textContent = site.residue + " · " + a.atom + " #" + a.serial;
        });
      }
      add(frame.points_nm, false);
      if (overlay) add(view.reference_nm, true);
      if (fit) reset.onclick();
      else viewer.render();
    }
    return { draw, dispose };
  }

  function chart(
    container,
    all,
    selected,
    metric,
    seek,
    label = metrics[metric][0],
    colorIds = all.map((_, i) => i),
  ) {
    const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
    svg.setAttribute("viewBox", "0 0 335 143");
    svg.setAttribute(
      "aria-label",
      label + " for each seed over time. Use the frame slider to inspect each sample.",
    );
    svg.setAttribute("role", "img");
    container.replaceChildren(svg);
    const frames = all[0].frames;
    const top =
      Math.max(1e-6, ...all.flatMap((s) => s.frames.map((f) => f.values[metric]))) * 1.07;
    const x = (i) => 45 + (277 * i) / (frames.length - 1);
    const y = (v) => 118 - (106 * v) / top;
    function add(tag, attrs, label = "") {
      const el = document.createElementNS(svg.namespaceURI, tag);
      for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
      el.textContent = label;
      svg.append(el);
      return el;
    }
    for (const v of [0, top / 2, top]) {
      add("path", { d: "M45 " + y(v) + " H322", stroke: "#dce6eb" });
      add("text", { x: 39, y: y(v) + 4, "text-anchor": "end" }, +v.toPrecision(3));
    }
    add("text", { x: 45, y: 137 }, frames[0].time_ps + " ps");
    add("text", { x: 322, y: 137, "text-anchor": "end" }, frames.at(-1).time_ps + " ps");
    const order = all.map((_, i) => i).filter((i) => i !== selected);
    order.push(selected);
    for (const k of order)
      add("polyline", {
        points: all[k].frames.map((f, i) => x(i) + "," + y(f.values[metric])).join(" "),
        fill: "none",
        stroke: colors[colorIds[k] % colors.length],
        "stroke-linejoin": "round",
        "stroke-width": k === selected ? 2.6 : 1.55,
        opacity: k === selected ? 1 : 0.76,
      });
    const cursor = add("path", { stroke: "#355065", "stroke-dasharray": "3 2" });
    const marker = add("circle", {
      r: 4,
      stroke: "white",
      "stroke-width": 1.5,
      fill: colors[colorIds[selected] % colors.length],
    });
    svg.onclick = (e) => {
      const rect = svg.getBoundingClientRect();
      const f = (((e.clientX - rect.left) * 335) / rect.width - 45) / 277;
      seek(Math.round(Math.min(1, Math.max(0, f)) * (frames.length - 1)));
    };
    return (i) => {
      cursor.setAttribute("d", "M" + x(i) + " 7 V118");
      marker.setAttribute("cx", x(i));
      marker.setAttribute("cy", y(all[selected].frames[i].values[metric]));
    };
  }

  function render(area, data) {
    const runs = data.runs;
    let j = runs[0].stages.length - 1,
      active = 0,
      metric = "pose_rmsd",
      timer,
      move;
    const head = node("div", "", "stability-row");
    const title = node("small");
    const phase = node("select");
    phase.setAttribute("aria-label", "Ligand ensemble");
    runs[0].stages.forEach((s, i) =>
      phase.add(new Option(s.ensemble + " · " + s.frames.length + " frames", i)),
    );
    phase.selectedIndex = j;
    head.append(title, phase);
    const grid = node("div", "", "ligand-grid");
    const left = node("div"),
      right = node("div");
    const stage = node("div", "", "explorer-stage");
    const tools = node("div", "", "ligand-layers");
    const note = node("small", "Drag to rotate or pick an atom.");
    const reset = btn("Reset view");
    const controls = node("div", "", "explorer-play");
    const play = btn("Play", () => {
      if (timer) return stop();
      if (+slider.value === +slider.max) draw(0);
      play.textContent = "Pause";
      timer = setInterval(() => {
        draw(+slider.value + 1);
        if (+slider.value === +slider.max) stop();
      }, 200);
    });
    const slider = node("input");
    Object.assign(slider, { type: "range", min: "0", step: "1" });
    slider.setAttribute("aria-label", "Ligand frame");
    slider.oninput = () => seek(+slider.value);
    const stamp = node("output");
    controls.append(play, slider, stamp, reset);
    function layer(label) {
      const button = btn(label, () => {
        button.setAttribute("aria-pressed", button.getAttribute("aria-pressed") !== "true");
        draw(+slider.value);
      });
      button.setAttribute("aria-pressed", "true");
      tools.append(button);
      return button;
    }
    const overlay = layer("Step zero"),
      pocket = layer("Pocket");
    tools.append(note);
    left.append(stage, controls, tools);
    const cards = node("div", "", "ligand-cards");
    const description = node("p", "", "map-rule");
    const plot = node("div", "", "ligand-plot");
    const selector = node("div", "", "ligand-seeds");
    const measurements = {};
    for (const k of keys) {
      const b = btn(
        "",
        () => {
          metric = k;
          updatePlot();
        },
        "ligand-stat",
      );
      b.dataset.metric = k;
      const reading = node("strong");
      b.append(node("span", metrics[k][0]), reading);
      measurements[k] = reading;
      cards.append(b);
    }
    const average = node("div", "", "ligand-average");
    right.append(cards, description, plot, selector, average);
    grid.append(left, right);
    const actions = node("div", "", "analysis-actions");
    const save = btn("", () => download(phaseName() + "-ligand.csv", csv(data, j)));
    actions.append(
      save,
      btn("Ligand JSON", () => download("ligand-stability.json", data)),
    );
    const evidence = { ...data, runs: runs.map(({ view, stages, ...info }) => info) };
    area.replaceChildren(
      head,
      grid,
      actions,
      node(
        "p",
        runs[0].limits +
          (runs.some((r) => r.minimization === "constrained_cap_observed")
            ? " A minimization pass reached its iteration limit."
            : ""),
        "complex-limit",
      ),
      fold("Reference, protocol and file hashes", JSON.stringify(evidence, null, 2)),
    );
    const viewer = scene(stage, note, reset);
    function stop() {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    }
    disposeMotion = () => {
      stop();
      viewer.dispose();
    };
    function phaseName() {
      return runs[0].stages[j].ensemble;
    }
    function draw(i, fit = false) {
      const run = runs[active];
      const f = run.stages[j].frames[i];
      slider.value = i;
      stamp.textContent = "Frame " + i + " · " + f.time_ps + " ps";
      slider.setAttribute("aria-valuetext", stamp.textContent);
      for (const k of keys) measurements[k].textContent = format(k, f.values[k]);
      move(i);
      viewer.draw(
        run.view,
        f,
        overlay.getAttribute("aria-pressed") === "true",
        pocket.getAttribute("aria-pressed") === "true",
        fit,
      );
    }
    function seek(i) {
      stop();
      draw(i);
    }
    function updatePlot() {
      for (const b of cards.children)
        b.setAttribute("aria-pressed", b.dataset.metric === metric);
      description.textContent = metrics[metric][1];
      move = chart(
        plot,
        runs.map((r) => r.stages[j]),
        active,
        metric,
        seek,
      );
      selector.replaceChildren();
      for (const [k, r] of runs.entries()) {
        const pick = btn("", () => {
          stop();
          active = k;
          refresh(+slider.value);
        });
        const dot = node("i");
        dot.style.background = colors[k % colors.length];
        pick.append(dot, "Seed " + r.seed);
        pick.setAttribute("aria-pressed", active === k);
        selector.append(pick);
      }
      const result = data.comparisons[j]?.metrics[metric];
      average.replaceChildren(
        node(
          "strong",
          phaseName() +
            " mean · seed " +
            runs[active].seed +
            " · " +
            format(metric, runs[active].stages[j].means[metric]),
        ),
      );
      if (result) {
        average.append(
          node(
            "span",
            "Across runs · " +
              format(metric, result.mean) +
              (result.interval95
                ? " ± " + format(metric, result.sem) + " SEM"
                : " · spread unresolved"),
          ),
        );
        if (result.interval95)
          average.append(
            node(
              "small",
              "95% t interval · " +
                result.interval95.map((x) => format(metric, x)).join(" to ") +
                " · " +
                runs.length +
                " runs",
            ),
          );
      } else average.append(node("small", "One run. No between-run uncertainty."));
      move(+slider.value);
    }
    function refresh(i) {
      const run = runs[active];
      title.textContent =
        "Seed " +
        run.seed +
        " · " +
        run.reference +
        " · " +
        run.ca_serials.length +
        " Cα fit sites · " +
        run.ligand_serials.length +
        " ligand heavy atoms";
      slider.max = run.stages[j].frames.length - 1;
      slider.value = i;
      save.textContent = phaseName() + " ligand CSV";
      note.textContent = "Drag to rotate or pick an atom.";
      updatePlot();
      draw(i, true);
    }
    phase.onchange = () => {
      stop();
      j = phase.selectedIndex;
      refresh(runs[active].stages[j].frames.length - 1);
    };
    phase.onchange();
  }
  return { render, scene, chart, colors };
})();
