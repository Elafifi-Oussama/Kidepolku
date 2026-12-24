"use strict";

// Only a session-bound docking run can start a calculation. The offline path plays stored samples.
const StudioComplex = (() => {
  async function open(panel, key, pose, current, back, saved, seed = 42) {
    const root = node("div", "", "model-explorer expanded complex-work");
    const goBack = btn("Back to poses", () => {
      disposeMotion?.();
      disposeMotion = null;
      back();
      $("modal").scrollTop = 0;
    });
    const status = node("p", "Checking the selected pose…");
    status.setAttribute("role", "status");
    root.append(goBack, status);
    panel.replaceChildren(root);
    $("modal").scrollTop = 0;
    const valid = () => current() && root.isConnected;
    if (saved) {
      show(root, saved, goBack);
      return;
    }
    const request = { key, pose, seed };
    try {
      const review = await api("complex", { ...request, action: "review" });
      if (!valid()) return;
      const p = review.plan;
      const confirm = node("input");
      confirm.type = "checkbox";
      const label = node("label", "", "analysis-check");
      label.append(
        confirm,
        node("span", "I reviewed this pose, charge assignment and startup protocol."),
      );
      const run = btn(
        "Run OpenMM",
        async () => {
          if (!confirm.checked || run.disabled || !valid()) return;
          value.disabled = confirm.disabled = run.disabled = goBack.disabled = true;
          status.textContent =
            "Solvating, relaxing and sampling on one local CPU. This can take several minutes. Keep this panel open.";
          try {
            const result = await api("complex", {
              ...request,
              action: "run",
              reviewed: true,
              review_id: review.review_id,
            });
            if (valid()) show(root, result, goBack);
          } catch (e) {
            if (!valid()) return;
            status.replaceChildren(failure(e));
            value.disabled = confirm.checked = confirm.disabled = false;
          } finally {
            goBack.disabled = false;
          }
        },
        "primary",
      );
      run.disabled = true;
      confirm.onchange = () => (run.disabled = !confirm.checked);
      const field = node("label", "Startup seed", "analysis-field");
      const value = node("input");
      Object.assign(value, {
        type: "number",
        min: "1",
        max: "2147483645",
        step: "1",
        value: String(seed),
        required: true,
      });
      field.append(value);
      const refresh = btn("Review new seed", () => {
        if (value.reportValidity())
          open(panel, key, pose, current, back, saved, value.valueAsNumber);
      });
      refresh.hidden = true;
      value.oninput = () => {
        confirm.checked = false;
        const changed = value.valueAsNumber !== review.seed;
        confirm.disabled = changed;
        run.disabled = true;
        refresh.hidden = !changed;
      };
      status.textContent = p.limits;
      root.classList.add("complex-review");
      root.replaceChildren(
        goBack,
        node("h2", "Solvate BRD4 · pose " + pose),
        facts([
          ["Vina score", p.score_kcal_per_mol + " kcal/mol"],
          ["Ligand", p.ligand],
          ["Charge model", p.charges + " · " + p.ligand_charge_e + " e"],
          ["Receptor", "pH " + p.receptor_pH + " · " + p.receptor_charge_e + " e · mobile"],
          ["Protocol", p.protocol],
          [
            "Sampling",
            review.steps + " steps · every " + review.every + " fs · seed " + review.seed,
          ],
        ]),
        node(
          "small",
          "Docking H atoms are rebuilt. The complete complex is minimized first. Requires the OpenFF environment.",
        ),
        fold("Selected pose and checksums", JSON.stringify(p, null, 2)),
        field,
        node(
          "small",
          "Use a different seed for each startup on this pose, e.g. 42, 142, 242. The next two seeds drive the thermostat and velocities.",
        ),
        refresh,
        label,
        run,
        status,
      );
    } catch (e) {
      if (valid()) status.replaceChildren(failure(e));
    }
  }

  function chart(frames) {
    const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
    svg.setAttribute("viewBox", "0 0 300 114");
    svg.setAttribute("aria-label", "Protein and ligand RMSD in nm since minimization");
    svg.setAttribute("role", "img");
    const top = Math.max(
      0.01,
      Math.ceil(
        100 * Math.max(...frames.flatMap((f) => [f.ligand_rmsd_nm, f.protein_rmsd_nm])),
      ) / 100,
    );
    const x = (i) => 39 + (254 * i) / (frames.length - 1);
    const y = (v) => 91 - (80 * v) / top;
    function add(tag, attrs, label = "") {
      const el = document.createElementNS(svg.namespaceURI, tag);
      for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
      el.textContent = label;
      svg.append(el);
      return el;
    }
    for (const v of [0, top / 2, top]) {
      add("path", { d: "M39 " + y(v) + " H293", stroke: "#dce6eb" });
      add("text", { x: 1, y: y(v) + 4 }, String(+v.toFixed(3)));
    }
    add("text", { x: 39, y: 109 }, "0");
    add("text", { x: 293, y: 109, "text-anchor": "end" }, frames.at(-1).time_ps + " ps");
    for (const [key, color] of [
      ["protein_rmsd_nm", "#007a6d"],
      ["ligand_rmsd_nm", "#af5e00"],
    ]) {
      add("polyline", {
        points: frames.map((f, i) => x(i) + "," + y(f[key])).join(" "),
        stroke: color,
        "stroke-width": 2.4,
        fill: "none",
      });
    }
    const cursor = add("path", { stroke: "#355065", "stroke-dasharray": "3 2" });
    return { svg, move: (i) => cursor.setAttribute("d", "M" + x(i) + " 7 V93") };
  }

  function show(root, result, goBack) {
    const { motion, record } = result;
    const { atoms, links, frames } = motion;
    const s = record.system;
    root.classList.remove("complex-review");
    const bar = node("div", "", "complex-bar");
    bar.append(
      goBack,
      node("h2", "BRD4 · pose " + record.review.pose),
      node("span", (demo ? "Recorded · " : "") + "OpenMM · NVT target 300 K"),
    );
    const grid = node("div", "", "complex-grid");
    const main = node("div");
    const stage = node("div", "", "explorer-stage");
    const glass = node("div", "", "explorer-webgl");
    glass.tabIndex = 0;
    glass.setAttribute("aria-label", "Drag to rotate, use arrow keys or select an atom");
    const legend = node("div", "", "explorer-key");
    for (const [text, color] of [
      ["Ligand carbon", "#ffbf49"],
      ["Pocket carbon", "#86cbf1"],
    ]) {
      const group = node("span");
      const dot = node("i");
      dot.style.backgroundColor = color;
      group.append(dot, text);
      legend.append(group);
    }
    stage.append(glass, legend);
    const controls = node("div", "", "explorer-play");
    const stamp = node("output");
    const slider = node("input");
    Object.assign(slider, {
      type: "range",
      min: "0",
      max: String(frames.length - 1),
      value: "0",
      step: "1",
    });
    slider.setAttribute("aria-label", "Complex frame");
    const note = node(
      "small",
      "Drag to rotate · pick a heavy atom · solvent and hydrogens hidden",
    );
    const aside = node("aside");
    const plot = chart(frames);
    const metrics = [];
    function metric(label, cls = "") {
      const row = node("div", "", cls);
      const value = node("strong");
      metrics.push(value);
      row.append(node("span", label), value);
      return row;
    }
    aside.append(
      node("h3", "RMSD · nm"),
      plot.svg,
      metric("Ligand", "ligand-rms"),
      metric("Protein Cα", "protein-rms"),
      node("small", "Both use the same Cα fit to minimized frame 0."),
      node("h3", "At this frame"),
      metric("Pairs ≤ 0.40 nm"),
      metric("Closest pair"),
      metric("Temperature"),
      node("small", "All protein–ligand heavy atom pairs. No solvent contacts."),
    );
    main.append(stage, controls, note);
    grid.append(main, aside);
    const actions = node("div", "", "analysis-actions");
    const keys = Object.keys(frames[0]).filter((k) => k !== "points_nm");
    const rows = [keys.join(","), ...frames.map((f) => keys.map((k) => f[k]).join(","))];
    actions.append(
      btn(
        "Equilibration & stability",
        () => {
          disposeMotion?.();
          disposeMotion = null;
          const resume = () => show(root, result, goBack);
          StudioStability.open(
            root,
            () => root.isConnected,
            result.complex_key || "startup",
            resume,
          );
        },
        "primary",
      ),
      btn("Samples CSV", () => download("samples.csv", rows.join("\r\n") + "\r\n")),
      btn("Motion JSON", () => download("motion.json", motion)),
      btn("Run details", () => download("complex.json", record)),
    );
    const system = node(
      "small",
      s.sites.toLocaleString("en-US") +
        " sites · " +
        s.waters.toLocaleString("en-US") +
        " waters · " +
        s.ions.Na +
        " Na⁺ · " +
        s.ions.Cl +
        " Cl⁻ · " +
        record.timestep_fs +
        " fs step · " +
        record.review.charges,
    );
    const limits = node(
      "div",
      record.review.limits +
        " Measured temperature " +
        frames[0].temperature_K.toFixed(1) +
        " → " +
        frames.at(-1).temperature_K.toFixed(1) +
        " K." +
        (record.minimization.status === "constrained_cap_observed"
          ? " A minimization pass hit the iteration limit."
          : " Constrained minimization convergence unverified."),
      "complex-limit",
    );
    root.replaceChildren(
      bar,
      system,
      grid,
      limits,
      actions,
      fold("Protocol and file hashes", JSON.stringify(record, null, 2)),
    );
    if (!demo)
      root.append(node("small", "Saved in the Studio output folder · " + result.folder));
    $("modal").scrollTop = 0;

    let timer,
      viewer,
      initial,
      scale = 1;
    const fitScale = () => Math.min(1, glass.clientWidth / Math.max(1, glass.clientHeight));
    const observer = new ResizeObserver(() => {
      if (!viewer || !glass.clientWidth) return;
      viewer.resize();
      const f = fitScale();
      viewer.zoom(f / scale);
      scale = f;
    });
    const play = btn("Play", () => {
      if (timer) return stop();
      if (+slider.value === frames.length - 1) draw(0);
      play.textContent = "Pause";
      timer = setInterval(() => {
        const next = +slider.value + 1;
        draw(next);
        if (next === frames.length - 1) stop();
      }, 220);
    });
    function stop() {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    }
    function dispose() {
      stop();
      observer.disconnect();
      viewer?.destroy();
      viewer = null;
    }
    disposeMotion = dispose;
    function reset() {
      if (!viewer) return;
      viewer.setView(initial.slice());
      viewer.zoomTo({ hetflag: true });
      viewer.rotate(15, "y");
      viewer.rotate(-80, "x");
      scale = fitScale() || 1;
      viewer.zoom(0.77 * scale);
      viewer.render();
    }
    const resetButton = btn("Reset view", reset);
    controls.append(play, slider, stamp, resetButton);
    slider.oninput = () => {
      stop();
      draw(+slider.value);
    };
    glass.onkeydown = (e) => {
      const cmd = {
        ArrowLeft: [-10, "y"],
        ArrowRight: [10, "y"],
        ArrowUp: [-10, "x"],
        ArrowDown: [10, "x"],
      }[e.key];
      if (viewer && cmd) {
        e.preventDefault();
        viewer.rotate(...cmd);
        viewer.render();
      }
    };
    function draw(i) {
      slider.value = i;
      const f = frames[i];
      stamp.textContent = f.time_ps.toFixed(3) + " ps · " + (i + 1) + "/" + frames.length;
      plot.move(i);
      [
        f.ligand_rmsd_nm.toFixed(4),
        f.protein_rmsd_nm.toFixed(4),
        f.contacts,
        f.closest_nm.toFixed(4) + " nm",
        f.temperature_K.toFixed(1) + " K",
      ].forEach((value, k) => (metrics[k].textContent = value));
      if (!viewer) return;
      const points = atoms.map((a, j) => {
        const [x, y, z] = f.points_nm[j];
        return {
          index: j,
          serial: a.serial,
          atom: a.name,
          elem: a.element,
          resn: a.residue,
          resi: +a.number,
          chain: a.chain,
          hetflag: a.ligand,
          x: x * 10,
          y: y * 10,
          z: z * 10,
          bonds: [],
          bondOrder: [],
        };
      });
      for (const [a, b] of links) {
        points[a].bonds.push(b);
        points[b].bonds.push(a);
        points[a].bondOrder.push(1);
        points[b].bondOrder.push(1);
      }
      viewer.removeAllModels();
      const model = viewer.addModel();
      model.addAtoms(points);
      const colors = { O: 0xff655c, N: 0x5d89ff, S: 0xffdb4d, Cl: 0x5eda96 };
      const colorfunc = (a) => colors[a.elem] ?? (a.hetflag ? 0xffbe44 : 0x85c3e6);
      model.setStyle(
        { hetflag: false },
        { stick: { radius: 0.119, colorfunc }, sphere: { scale: 0.14, colorfunc } },
      );
      model.setStyle(
        { hetflag: true },
        { stick: { radius: 0.205, colorfunc }, sphere: { scale: 0.24, colorfunc } },
      );
      model.setClickable({}, true, (a) => {
        note.textContent =
          (a.hetflag ? "Ligand" : a.resn + " " + a.chain + ":" + a.resi) +
          " · " +
          a.atom +
          " · system serial " +
          a.serial;
      });
      viewer.render();
    }
    try {
      viewer = (window.$3Dmol || window["3Dmol"]).createViewer(glass, {
        backgroundColor: 0x0d2135,
        antialias: true,
        disableFog: true,
        upscale: false,
      });
      initial = viewer.getView();
      draw(0);
      reset();
      observer.observe(glass);
    } catch {
      dispose();
      stage.replaceChildren(
        node("div", "3D unavailable. Use the timeline and measured values.", "error"),
      );
      resetButton.hidden = note.hidden = true;
      draw(0);
    }
  }
  return { open };
})();
