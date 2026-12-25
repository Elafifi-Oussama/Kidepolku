"use strict";

// Geometry stays in nm. Only the local WebGL renderer consumes angstroms.
const Explorer = (() => {
  const tones = { H: 0xff746b, E: 0xffbf55, C: 0x5cdad2 };
  const names = { H: "Helix", E: "Extended", C: "Other" };
  const colors = {
    H: 0xf0f6ff,
    C: 0x728da7,
    N: 0x3886ff,
    O: 0xff514d,
    F: 0x4bddab,
    S: 0xffce44,
  };

  // Use the bundled synchronous generator. Offline pages disallow worker URLs.
  function surface(viewer, selection, style, note) {
    const library = window.$3Dmol || window["3Dmol"];
    const sites = viewer.selectedAtoms(selection);
    if (
      !sites.length ||
      sites.length > 4000 ||
      ["x", "y", "z"].some((axis) => {
        const values = sites.map((a) => a[axis]);
        return Math.max(...values) - Math.min(...values) > 120;
      })
    ) {
      note.textContent =
        "Surface unavailable. Use up to 4,000 visible atoms within 12 nm on each axis.";
      return;
    }
    const previous = library.syncSurface;
    const failed = () => {
      note.textContent =
        "Could not draw the solvent-excluded surface here. Try another view.";
    };
    try {
      library.setSyncSurface(true);
      viewer.addSurface("SES", style, selection, selection).catch(failed);
    } catch {
      failed();
    } finally {
      library.setSyncSurface(previous);
    }
  }
  function show(panel, r, protein = true, initialStyle) {
    const root = node("div", "", "model-explorer");
    const toolbar = node("div", "", "explorer-controls");
    const area = node("div", "", "explorer-stage");
    const glass = node("div", "", "explorer-webgl");
    glass.tabIndex = 0;
    glass.setAttribute("aria-label", "Rotate structure with arrow keys or drag");
    const note = node("small", "", "explorer-note");
    const legend = node("div", "", "explorer-key");
    const mode = node("div", "", "explorer-modes");
    const status = node("div", "", "explorer-readout");
    const playbar = node("div", "", "explorer-play");
    area.append(glass, legend);
    root.append(toolbar, area, playbar, status, note);
    panel.append(root);
    let viewer,
      timer,
      frame = 0,
      style = initialStyle || (protein ? "Ribbon" : "Space fill");
    let hydrogens = !protein,
      selected = null;
    const library = window.$3Dmol || window["3Dmol"];
    function fallback() {
      stop();
      observer.disconnect();
      viewer?.destroy();
      viewer = null;
      root.replaceChildren(
        node("small", "WebGL unavailable. Showing the local 3D fallback."),
      );
      if (protein) {
        const ids = r.names.flatMap((name, i) => (name === "CA" ? [i] : []));
        const keep = (a) => ids.map((i) => a[i]);
        StudioStructure.movie(root, {
          ...r,
          ca: true,
          atom_ids: keep(r.atom_ids),
          symbols: keep(r.symbols),
          positions_nm: r.positions_nm.map(keep),
          links: ids.slice(1).map((_, i) => [i + 1, i + 2]),
        });
      } else {
        const canvas = node("canvas");
        const stage = node("div", "", "trajectory-stage");
        stage.append(canvas);
        root.append(stage);
        const simple = new MoleculeView(canvas, () => {});
        simple.load(r);
        disposeMotion = () => simple.dispose();
      }
    }
    // Fit the shorter side on narrow screens without discarding a user's rotation.
    const fitScale = () =>
      Math.min(1, glass.clientWidth / (1.2 * Math.max(glass.clientHeight, 1)));
    let previousScale = 1;
    const observer = new ResizeObserver(() => {
      if (!viewer || !glass.clientWidth) return;
      viewer.resize();
      const next = fitScale();
      if (next !== previousScale) viewer.zoom(next / previousScale);
      previousScale = next;
    });
    const slider = node("input");
    const clock = node("output");
    const play = btn("Play", () => {
      if (timer) return stop();
      if (frame === r.frames - 1) move(0);
      play.textContent = "Pause";
      timer = setInterval(() => {
        if (
          !root.isConnected ||
          (!root.closest("#specialty") && !$("modal").open) ||
          document.hidden
        )
          return stop();
        move(frame + 1);
        if (frame === r.frames - 1) stop();
      }, 180);
    });
    function stop() {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    }
    function move(index) {
      frame = Math.max(0, Math.min(index, r.frames - 1));
      slider.value = frame;
      paint();
    }
    const neighbors = r.symbols.map(() => []);
    for (const [i, j] of protein ? r.links : r.bonds) {
      const offset = protein ? 0 : 1;
      neighbors[i - offset].push(j - offset);
      neighbors[j - offset].push(i - offset);
    }
    function badges() {
      legend.replaceChildren();
      function badge(label, color) {
        const item = node("span", label);
        const swatch = node("i");
        swatch.style.backgroundColor = "#" + color.toString(16).padStart(6, "0");
        item.prepend(swatch);
        legend.append(item);
      }
      if (style === "Ribbon") {
        for (const code of ["H", "E", "C"]) badge(names[code], tones[code]);
      } else {
        for (const symbol of new Set(r.symbols))
          if (symbol !== "H" || hydrogens) badge(symbol, colors[symbol]);
      }
    }
    function readout() {
      let label = protein ? r.labels.length + " residues" : r.symbols.length + " atoms";
      if (selected !== null) {
        const i = selected;
        const residue = protein ? r.residue_index[i] : null;
        label = protein
          ? r.labels[residue] +
            " · " +
            names[r.codes[frame][residue]] +
            (style === "Ribbon" ? "" : " · " + r.names[i] + " #" + r.atom_ids[i])
          : r.names?.[i] || r.symbols[i] + " · atom " + (i + 1);
      }
      status.textContent =
        label + "   ·   Drag to rotate · Scroll or pinch to zoom · Pick to identify";
    }
    function paint() {
      const points = protein ? r.positions_nm[frame] : r.points;
      const ribbon = style === "Ribbon";
      viewer.removeAllShapes();
      viewer.removeAllSurfaces();
      viewer.removeAllModels();
      const model = viewer.addModel();
      const atoms = points.map(([x, y, z], i) => {
        const elem = r.symbols[i];
        const residue = protein ? r.residue_index[i] : 0;
        const code = protein ? r.codes[frame][residue] : "C";
        return {
          x: x * 10,
          y: y * 10,
          z: z * 10,
          elem,
          serial: i + 1,
          index: i,
          atom: protein ? r.names[i] : elem,
          hetflag: !protein,
          chain: "A",
          resi: residue + 1,
          resn: protein ? r.labels[residue].split(" ")[1].slice(0, 3) : "MOL",
          ss: code === "E" ? "s" : code === "H" ? "h" : "c",
          bonds: neighbors[i],
          color: ribbon ? tones[code] : colors[elem],
        };
      });
      // Supply explicit connectivity and per-frame DSSP. Never let a viewer guess bonds.
      model.addAtoms(atoms);
      const visible = hydrogens ? {} : { elem: "H", invert: true };
      model.setStyle({}, {});
      if (ribbon)
        model.setStyle({}, { cartoon: { arrows: true, style: "oval", thickness: 0.46 } });
      else if (style === "Surface") {
        model.setStyle(visible, { sphere: { scale: 0.23 } });
        surface(viewer, visible, { opacity: 0.86 }, note);
      } else if (style === "Space fill") model.setStyle(visible, { sphere: { scale: 1 } });
      else
        model.setStyle(visible, {
          stick: { radius: protein ? 0.16 : 0.19 },
          sphere: { scale: protein ? 0.23 : 0.32 },
        });
      const highlight = r.protonSite ? [r.protonSite - 1] : r.rebuilt;
      if (style === "Ball & stick" && highlight?.length) {
        for (const i of highlight)
          viewer.addSphere({
            center: atoms[i],
            radius: 0.73,
            color: 0xffc247,
            opacity: 0.44,
          });
        const legend = r.protonSite
          ? "Gold marks protonation site #" + r.protonSite + ". "
          : "Gold halos mark rebuilt heavy atoms. ";
        note.textContent = legend + note.textContent;
      }
      model.setClickable(ribbon ? { atom: "CA" } : visible, true, (atom) => {
        selected = atom.index;
        readout();
      });
      if (protein) {
        clock.textContent =
          "Frame " +
          frame +
          " / " +
          (r.frames - 1) +
          " · " +
          fmt(r.times_ps[frame]) +
          " ps";
        slider.setAttribute("aria-valuetext", clock.textContent);
      }
      readout();
      viewer.render();
    }
    function reset() {
      viewer.setView(initial.slice());
      viewer.zoomTo();
      viewer.rotate(protein ? 18 : -20, "y");
      viewer.rotate(protein ? -14 : 15, "x");
      previousScale = fitScale() || 1;
      viewer.zoom(previousScale * (protein ? 1.19 : 1.04));
      viewer.render();
    }
    function choose(next) {
      if (next === "Surface") stop();
      play.disabled = slider.disabled = next === "Surface";
      style = next;
      selected = null;
      for (const b of mode.children)
        b.setAttribute("aria-pressed", b.dataset.style === style);
      hydrogen.hidden = style === "Ribbon" || !r.symbols.includes("H");
      hydrogen.setAttribute("aria-pressed", hydrogens);
      note.textContent =
        (style === "Ribbon"
          ? "Ribbon follows the backbone. Colors use this frame’s DSSP assignments."
          : style === "Surface"
            ? "Solvent-excluded surface of visible atoms. Visual mesh only." +
              (protein ? " Return to another view for playback." : "")
            : style === "Space fill"
              ? "Overlapping van der Waals spheres show atomic volume."
              : "Sticks indicate connectivity. Bond orders are not shown.") +
        (protein && style !== "Ribbon" && !hydrogens ? " Hydrogens hidden." : "") +
        " Local rendering by 3Dmol.js.";
      badges();
      paint();
    }
    const hydrogen = btn("H", () => {
      hydrogens = !hydrogens;
      choose(style);
    });
    hydrogen.setAttribute("aria-label", "Show hydrogen sites");
    for (const name of protein
      ? ["Ribbon", "Ball & stick", "Space fill", "Surface"]
      : ["Space fill", "Ball & stick", "Surface"]) {
      const b = btn(name, () => choose(name));
      b.dataset.style = name;
      mode.append(b);
    }
    const plus = btn("+", () => viewer.zoom(1.18));
    const minus = btn("−", () => viewer.zoom(1 / 1.18));
    plus.setAttribute("aria-label", "Enlarge structure");
    minus.setAttribute("aria-label", "Reduce structure");
    toolbar.append(mode, hydrogen, minus, plus, btn("Fit", reset));
    if (protein) {
      const expand = btn("Expand", () => {
        const active = root.classList.toggle("expanded");
        expand.textContent = active ? "Restore" : "Expand";
        $("modal").scrollTop = 0;
        requestAnimationFrame(() => viewer?.resize());
      });
      toolbar.append(expand);
      slider.type = "range";
      slider.min = 0;
      slider.max = r.frames - 1;
      slider.value = 0;
      slider.setAttribute("aria-label", "Protein frame");
      slider.oninput = () => {
        stop();
        move(slider.valueAsNumber);
      };
      playbar.append(play, slider, clock);
    }
    glass.onkeydown = (e) => {
      const cmd = {
        ArrowLeft: [-10, "y"],
        ArrowRight: [10, "y"],
        ArrowUp: [-10, "x"],
        ArrowDown: [10, "x"],
      }[e.key];
      if (cmd) {
        e.preventDefault();
        viewer.rotate(...cmd);
        viewer.render();
      }
    };
    let initial;
    try {
      if (!library?.createViewer) return fallback();
      viewer = library.createViewer(glass, {
        backgroundColor: 0x0d2135,
        antialias: true,
        upscale: false,
        backgroundAlpha: 1,
        disableFog: false,
      });
      initial = viewer.getView();
      choose(style);
      reset();
    } catch (error) {
      console.warn("Unable to create the WebGL scene", error.message);
      return fallback();
    }
    observer.observe(glass);
    disposeMotion = () => {
      stop();
      observer.disconnect();
      viewer.destroy();
    };
  }
  function molecule(geometry, name) {
    const panel = node("section", "", "molecule-explorer");
    modal(name + " · 3D explorer", panel);
    show(panel, geometry, false);
  }
  return { show, molecule, surface };
})();
