"use strict";

// Distances come from the checked PDB model. The display never recalculates contacts.
const StudioPocket = (() => {
  const residue = (a) => a.resname + " " + a.residue;
  const site = (a) => residue(a) + " · " + a.name + " #" + a.serial;
  function csv(pairs, sites) {
    const row = (a) => [a.residue, a.resname, a.name, a.serial];
    return (
      [
        "protein_residue,protein_name,protein_atom,protein_serial,ligand_residue,ligand_name,ligand_atom,ligand_serial,distance_nm,kind",
        ...pairs.map((c) =>
          [
            ...row(sites.get(c.protein)),
            ...row(sites.get(c.ligand)),
            c.distance_nm,
            c.kind,
          ].join(","),
        ),
      ].join("\r\n") + "\r\n"
    );
  }

  const pairKey = (c) => c.protein + "/" + c.ligand;
  function geometryCSV(tests, source) {
    return (
      [
        "protein_serial,ligand_serial,donor_serial,hydrogen_serial,hydrogen_name,acceptor_serial,donor_acceptor_nm,hydrogen_acceptor_nm,angle_degrees,passes_geometry,hydrogen_source",
        ...tests.map((t) =>
          [
            t.protein,
            t.ligand,
            t.donor,
            t.hydrogen.serial,
            t.hydrogen.name,
            t.acceptor,
            t.donor_acceptor_nm,
            t.hydrogen_acceptor_nm,
            t.angle_degrees,
            t.passes,
            source,
          ].join(","),
        ),
      ].join("\r\n") + "\r\n"
    );
  }

  function draw(panel, r, sites, expand, dock) {
    const toolbar = node("div", "", "explorer-controls");
    const modes = node("div", "", "explorer-modes");
    const area = node("div", "", "explorer-stage");
    const glass = node("div", "", "explorer-webgl");
    glass.tabIndex = 0;
    glass.setAttribute("aria-label", "Rotate the complex with arrow keys or drag");
    const key = node("div", "", "explorer-key");
    const caption = node("div", "", "explorer-readout");
    const note = node("small");
    area.append(glass, key);
    panel.append(toolbar, area, caption, note);
    const lib = window.$3Dmol || window["3Dmol"];
    let v,
      mode = dock?.mode || "Pocket",
      current,
      scale = 1;
    const fitScale = () =>
      Math.min(1, glass.clientWidth / Math.max(1, glass.clientHeight * 1.1));
    const observer = new ResizeObserver(() => {
      if (!v || !glass.clientWidth) return;
      v.resize();
      const f = fitScale();
      if (f !== scale) v.zoom(f / scale);
      scale = f;
    });
    function dispose() {
      if (dock && v) dock.view = v.getView();
      observer.disconnect();
      v?.destroy();
      v = null;
    }
    function fallback() {
      dispose();
      area.replaceChildren(
        node(
          "div",
          "3D view unavailable. Use the contact map and atom distances below.",
          "error",
        ),
      );
      toolbar.replaceChildren(expand);
      return () => {};
    }
    const coords = (a) => ({
      x: a.position_nm[0] * 10,
      y: a.position_nm[1] * 10,
      z: a.position_nm[2] * 10,
    });
    const ligand = { hetflag: true },
      protein = { hetflag: false };
    const atoms = [...r.protein, ...r.ligand].map((a, i) => ({
      ...coords(a),
      index: i,
      serial: a.serial,
      atom: a.name,
      elem: a.element,
      resn: a.resname,
      resi: parseInt(a.residue.split(":")[1]),
      chain: a.residue.split(":")[0],
      hetflag: i >= r.protein.length,
      bonds: [],
    }));
    const byId = new Map(atoms.map((a) => [a.serial, a]));
    function link(a, b) {
      a.bonds.push(b.index);
      b.bonds.push(a.index);
    }
    for (const [a, b] of r.links) link(byId.get(a), byId.get(b));
    // Visual guides only within a single residue. No links across a chain break.
    const groups = new Map();
    for (const a of r.protein) {
      if (!groups.has(a.residue)) groups.set(a.residue, []);
      const group = groups.get(a.residue);
      const atom = byId.get(a.serial);
      for (const b of group) {
        const d = Math.hypot(atom.x - b.x, atom.y - b.y, atom.z - b.z);
        if (d > 0.9 && d <= (atom.elem === "S" || b.elem === "S" ? 1.95 : 1.75))
          link(atom, b);
      }
      group.push(atom);
    }
    let initial, model;
    try {
      if (!lib?.createViewer) return fallback();
      v = lib.createViewer(glass, {
        backgroundColor: 0x0d2135,
        antialias: true,
        upscale: false,
        disableFog: true,
      });
      initial = v.getView();
      model = v.addModel();
      model.addAtoms(atoms);
      model.setClickable({}, true, (a) => {
        caption.textContent =
          site(sites.get(a.serial)) +
          " · " +
          a.elem +
          (dock
            ? " · predicted complex"
            : " · PDB occupancy " + sites.get(a.serial).occupancy);
      });
    } catch {
      return fallback();
    }
    observer.observe(glass);
    disposeMotion = dispose;
    function fit() {
      v.setView(initial.slice());
      const serial = [
        ...r.ligand.map((a) => a.serial),
        ...current[0].flatMap((k) => groups.get(k).map((a) => a.serial)),
      ];
      v.zoomTo(mode === "Protein" ? {} : mode === "Surface" ? ligand : { serial });
      v.rotate(15, "y");
      v.rotate(mode === "Protein" ? -124 : -80, "x");
      scale = fitScale() || 1;
      v.zoom(scale * (mode === "Protein" ? 0.94 : mode === "Surface" ? 0.69 : 0.97));
      v.render();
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
        v.rotate(...cmd);
        v.render();
      }
    };
    // A unit quaternion takes the ligand-to-protein vector onto the screen X axis.
    // Only the camera changes. The model stays in its original coordinate frame.
    const focus = btn("Focus pair", () => {
      const pair = current[1];
      if (!pair) return;
      const a = byId.get(pair.ligand),
        b = byId.get(pair.protein);
      const x = b.x - a.x,
        y = b.y - a.y,
        z = b.z - a.z;
      const w = Math.hypot(x, y, z) + x;
      const length = Math.hypot(y, z, w);
      const rotation =
        length < 1e-10 ? [0, 1, 0, 0] : [0, z / length, -y / length, w / length];
      v.zoomTo({ serial: [pair.protein, pair.ligand] });
      v.setView([...v.getView().slice(0, 4), ...rotation]);
      scale = fitScale() || 1;
      v.zoom(1.34 * scale);
      v.render();
    });
    function highlight(pair, test) {
      v.removeAllShapes();
      v.removeAllLabels();
      if (dock?.overlay) {
        const bySerial = new Map(dock.reference.atoms.map((a) => [a.serial, coords(a)]));
        for (const [a, b] of dock.reference.links)
          v.addCylinder({
            start: bySerial.get(a),
            end: bySerial.get(b),
            radius: 0.095,
            color: 0xff77c7,
            fromCap: 1,
            toCap: 1,
          });
      }
      caption.textContent =
        "Drag to rotate · Scroll or pinch to zoom · Pick a site to identify it";
      if (!pair) return;
      const a = byId.get(test?.donor ?? pair.protein);
      const b = byId.get(test?.acceptor ?? pair.ligand);
      const color = !test ? 0xffec94 : test.passes ? 0x7affdd : 0xff9269;
      for (const atom of [a, b])
        v.addSphere({ center: atom, radius: 0.47, color, opacity: 0.45 });
      const start = test ? coords(test.hydrogen) : a;
      if (test) {
        v.addCylinder({ start: a, end: start, color: 0xd9e8f3, radius: 0.095 });
        v.addSphere({ center: start, radius: 0.28, color: 0xffffff });
      }
      const at = (t) => ({
        x: start.x + (b.x - start.x) * t,
        y: start.y + (b.y - start.y) * t,
        z: start.z + (b.z - start.z) * t,
      });
      for (let i = 2; i < 9; i += 2)
        v.addCylinder({ start: at(i / 10), end: at((i + 1) / 10), color, radius: 0.065 });
      const label = test
        ? (test.passes ? "Pass" : "Outside") + " · " + test.angle_degrees.toFixed(1) + "°"
        : pair.distance_nm.toFixed(4) + " nm";
      v.addLabel(label, {
        position: at(0.5),
        fontSize: 12,
        fontColor: color,
        backgroundColor: 0x10243a,
        backgroundOpacity: 0.92,
        borderRadius: 6,
        padding: 5,
        alignment: "bottomCenter",
        screenOffset: { x: 0, y: -29 },
        inFront: true,
      });
      caption.textContent =
        site(sites.get(a.serial)) +
        (test ? " – " + test.hydrogen.name + " ··· " : " ↔ ") +
        site(sites.get(b.serial)) +
        "   ·   " +
        pair.distance_nm.toFixed(5) +
        " nm";
    }
    if (dock?.reference) {
      const overlay = btn(
        "Crystal overlay",
        () => {
          dock.overlay = !dock.overlay;
          overlay.setAttribute("aria-pressed", dock.overlay);
          update(...current);
        },
        "light dock-overlay",
      );
      overlay.setAttribute("aria-pressed", dock.overlay);
      dock.filters.append(overlay);
    }
    let previous;
    function update(residues, pair, test) {
      current = [residues, pair, test];
      if (dock) dock.mode = mode;
      const change = previous !== mode;
      const surface = mode !== "Pocket";
      if (change) {
        if (!surface) v.removeAllSurfaces();
        for (const b of modes.children)
          b.setAttribute("aria-pressed", b.dataset.mode === mode);
        key.replaceChildren();
        for (const [name, color] of [
          ["Protein", "#80cce8"],
          [r.ligand[0].resname, "#ffc24b"],
          ["Selected residue", "#52edc9"],
        ]) {
          const badge = node("span", name),
            dot = node("i");
          dot.style.backgroundColor = color;
          badge.prepend(dot);
          key.append(badge);
        }
        if (!surface || previous === "Pocket") {
          note.textContent = surface
            ? "Translucent solvent-excluded surface of the protein alone. The ligand remains visible through it."
            : "Protein sticks are within-residue distance guides. Dashes mark the selected contact or H···acceptor segment.";
          if (!r.links.length) note.textContent += " No ligand CONECT links supplied.";
        }
      }
      const style = (carbon, radius, scale) => {
        const colorscheme = {
          prop: "elem",
          map: { C: carbon, N: 0x548cff, O: 0xff675e, Cl: 0x60de7b, S: 0xffdb55 },
        };
        return { stick: { radius, colorscheme }, sphere: { scale, colorscheme } };
      };
      model.setStyle({}, {});
      model.setStyle(ligand, style(0xffaf24, 0.19, 0.265));
      if (!surface && residues.length)
        model.setStyle(
          { serial: residues.flatMap((id) => groups.get(id).map((a) => a.serial)) },
          style(0x84bcd7, 0.095, 0.12),
        );
      if (pair)
        model.setStyle(
          { serial: groups.get(sites.get(pair.protein).residue).map((a) => a.serial) },
          style(0x38e2bf, 0.16, 0.21),
        );
      focus.disabled = !pair;
      highlight(pair, test);
      if (change && surface && previous === "Pocket")
        Explorer.surface(v, protein, { color: 0x95e3ff, opacity: 0.73 }, note);
      if (change && !previous && dock?.view) {
        v.setView(dock.view);
        scale = fitScale() || 1;
      } else if (change) fit();
      previous = mode;
      v.render();
    }
    for (const name of ["Pocket", "Surface", "Protein"]) {
      const b = btn(name, () => {
        mode = name;
        update(...current);
      });
      b.dataset.mode = name;
      modes.append(b);
    }
    const minus = btn("−", () => v.zoom(1 / 1.2));
    const plus = btn("+", () => v.zoom(1.2));
    minus.setAttribute("aria-label", "Reduce structure");
    plus.setAttribute("aria-label", "Enlarge structure");
    toolbar.append(modes, minus, plus, focus, btn("Fit", fit), expand);
    return update;
  }
  function show(panel, r, example, dock) {
    const sites = new Map([...r.protein, ...r.ligand].map((a) => [a.serial, a]));
    const title = dock
      ? dock.title
      : example
        ? "BRD4  ·  JQ1"
        : residue(r.ligand[0]) + " · Protein contacts";
    const root = node("div", "", "model-explorer pocket-work");
    const header = node("div", "", "analysis-heading");
    const brief = node("small");
    brief.setAttribute("aria-live", "polite");
    header.append(node("h2", title), brief);
    const layout = node("div", "", "pocket-layout"),
      scene = node("div"),
      list = node("aside", "", "pocket-aside");
    const bar = node("div", "", "protein-pick");
    const radius = node("input");
    Object.assign(radius, {
      type: "range",
      min: "20",
      max: "60",
      step: "1",
      value: dock?.radius || "40",
    });
    radius.setAttribute("aria-label", "Contact cutoff in nm");
    const output = node("output");
    bar.append(node("strong", "Cutoff"), radius, output);
    const rows = node("div", "", "pocket-rows");
    const select = node("select");
    select.setAttribute("aria-label", "Atom pair in this residue");
    const pairLabel = node("label", "Inspect atom pair", "analysis-field");
    pairLabel.append(select);
    list.append(bar, node("small", "Residues by closest pair · nm"), rows, pairLabel);
    layout.append(scene, list);
    const details = node("details", "", "pocket-details");
    const info = node("div");
    const actions = node("div", "", "analysis-actions");
    const legend = node(
      "small",
      example
        ? "PDB 3MXF · BRD4 first bromodomain · X-ray, 0.16 nm resolution · JQ1 A:1 · altloc A."
        : "Input PDB · selected ligand and deposited protein ATOM sites.",
    );
    const caution = node(
      "small",
      "Screen · 0.20 ≤ D–A < 0.35 nm and D–H···A > 150°. N/O geometry alone cannot establish acceptor chemistry or binding affinity. Exports follow the filter.",
    );
    const options = node("div", "", "interaction-controls");
    const filters = node("div", "", "interaction-filters");
    filters.setAttribute("role", "group");
    filters.setAttribute("aria-label", "Contact types");
    const layer = node("select");
    layer.setAttribute("aria-label", "Hydrogen source");
    layer.add(new Option("Input PDB", "input"));
    if (r.recorded) layer.add(new Option("Modelled H · pH 7", "recorded"));
    const sourceLabel = node("label", "Hydrogen source", "interaction-source");
    sourceLabel.append(layer);
    sourceLabel.hidden = !r.recorded;
    options.append(filters, sourceLabel);
    if (dock?.simulate) options.append(dock.simulate);
    const evidence = node("small", "", "interaction-status");
    evidence.setAttribute("role", "status");
    const measurements = node("div", "", "interaction-measurements");

    if (dock) {
      legend.textContent = dock.legend;
      caution.textContent =
        "Predicted heavy-atom contacts. Scores are not binding affinities. Exports follow the pose and filter.";
    }
    root.append(header, legend);
    if (dock) {
      dock.filters = filters;
      root.append(dock.strip);
    }
    root.append(options, evidence, layout, details, actions, caution, info);
    if (dock?.expanded) root.classList.add("expanded");
    panel.replaceChildren(root);
    const expand = btn(dock?.expanded ? "Restore" : "Expand", () => {
      const active = root.classList.toggle("expanded");
      if (dock) dock.expanded = active;
      expand.textContent = active ? "Restore" : "Expand";
      $("modal").scrollTop = 0;
    });
    const display = draw(scene, r, sites, expand, dock);
    list.append(measurements);
    let active,
      pairs,
      byResidue,
      byCell,
      byPair,
      visibleTests,
      filter = dock?.filter || "all",
      data;
    const types = {
      all: "All contacts",
      polar: "N/O pairs",
      carbon: "C–C pairs",
      candidate: "H-bond candidates",
    };
    const controls = new Map();
    for (const [key, name] of Object.entries(types)) {
      const button = btn(
        name,
        () => {
          filter = key;
          refresh();
        },
        "interaction-filter",
      );
      if (dock && key === "candidate") button.hidden = true;
      controls.set(key, button);
      filters.append(button);
    }
    function inspect(pair) {
      const tests = pair ? byPair.get(pairKey(pair)) || [] : [];
      measurements.replaceChildren();
      const redraw = (test) => display([...byResidue.keys()], pair, test);
      if (!tests.length) {
        if (pair?.kind === "polar")
          measurements.append(
            node("small", "No eligible donor H for this pair. Angle unavailable."),
          );
        if (pair?.kind === "linked")
          measurements.append(
            node("small", "Direct CONECT link. Excluded from the H-bond screen."),
          );
        redraw(null);
        return;
      }
      const options = node("div", "", "interaction-triples");
      function choose(t) {
        for (const [i, b] of Array.from(options.children).entries())
          b.setAttribute("aria-pressed", tests[i] === t);
        redraw(t);
      }
      for (const test of tests) {
        const button = btn("", () => choose(test), "interaction-triple");
        button.dataset.passes = test.passes;
        button.append(
          node("strong", test.hydrogen.name + " #" + test.hydrogen.serial),
          node("span", test.angle_degrees.toFixed(2) + "°"),
          node("span", test.hydrogen_acceptor_nm.toFixed(4) + " nm"),
          node(
            "span",
            test.passes
              ? "Pass"
              : test.donor_acceptor_nm < 0.2 || test.donor_acceptor_nm >= 0.35
                ? "Distance outside"
                : "Angle outside",
          ),
        );
        options.append(button);
      }
      measurements.append(
        node("small", "Select H · D–H···A angle · H···A distance · geometry screen"),
        options,
      );
      choose(tests.find((t) => t.passes) || tests[0]);
    }
    const label = (c) =>
      sites.get(c.protein).name +
      " ↔ " +
      sites.get(c.ligand).name +
      " · " +
      c.distance_nm.toFixed(4);
    function pick(pair) {
      active = pair;
      const key = pair ? sites.get(pair.protein).residue : null;
      const local = byResidue.get(key) || [];
      select.replaceChildren(...local.map((p, i) => new Option(label(p), i)));
      select.disabled = !pair;
      if (pair) select.value = local.indexOf(pair);
      select.onchange = () => pick(local[+select.value]);
      for (const row of rows.children)
        row.setAttribute("aria-pressed", row.dataset.key === key);
      for (const cell of details.querySelectorAll("button"))
        cell.setAttribute(
          "aria-pressed",
          +cell.dataset.protein === pair?.protein && +cell.dataset.ligand === pair?.ligand,
        );
      inspect(pair);
    }
    function map() {
      const box = node("div", "", "pocket-scroll");
      const table = node("table"),
        head = node("tr");
      const columns = r.ligand.filter((a) => byCell.has(a.serial));
      head.append(node("th", "Residue"));
      for (const atom of columns) head.append(node("th", atom.name));
      table.append(head);
      for (const [key, contacts] of byResidue) {
        const row = node("tr");
        const name = residue(sites.get(contacts[0].protein));
        row.append(node("th", name));
        for (const atom of columns) {
          const td = node("td");
          const pair = byCell.get(atom.serial).get(key);
          if (pair) {
            const distance = pair.distance_nm.toFixed(3);
            const b = btn(distance, () => pick(pair), "");
            b.dataset.protein = pair.protein;
            b.dataset.ligand = atom.serial;
            b.setAttribute("aria-label", name + " " + label(pair) + " nm");
            b.style.backgroundColor =
              "hsl(173 57% " +
              Math.max(76, Math.min(96, 76 + (pair.distance_nm - 0.3) * 70)) +
              "%)";
            td.append(b);
          } else td.textContent = "·";
          row.append(td);
        }
        table.append(row);
      }
      box.append(table);
      details.replaceChildren(
        node("summary", "Contact map · residue × ligand atom"),
        node(
          "small",
          "Closest distance per cell in nm. Darker cells are closer. Only sites with contacts are shown. Select a value to inspect the pair.",
        ),
        box,
      );
    }
    function selected() {
      return {
        format: r.format,
        protein: r.protein,
        ligand: r.ligand,
        links: r.links,
        contacts: pairs,
        tests: visibleTests,
        provenance: { ...data.provenance, within_nm: +radius.value / 100, filter },
      };
    }
    function refresh() {
      if (dock) {
        dock.radius = radius.value;
        dock.filter = filter;
      }
      const cutoff = +radius.value / 100;
      output.textContent = cutoff.toFixed(2) + " nm";
      radius.setAttribute("aria-valuetext", output.textContent);
      data = layer.value === "recorded" ? r.recorded : r;
      const all = r.contacts.filter((c) => c.distance_nm <= cutoff);
      const tests = data.tests.filter((t) => t.donor_acceptor_nm <= cutoff);
      byPair = new Map();
      for (const t of tests) {
        const k = pairKey(t);
        if (!byPair.has(k)) byPair.set(k, []);
        byPair.get(k).push(t);
      }
      const candidate = new Set(tests.filter((t) => t.passes).map(pairKey));
      const subsets = {
        all,
        polar: all.filter((c) => c.kind === "polar"),
        carbon: all.filter((c) => c.kind === "carbon"),
        candidate: all.filter((c) => candidate.has(pairKey(c))),
      };
      for (const [key, b] of controls) {
        b.disabled = key === "candidate" && !tests.length;
        b.setAttribute("aria-pressed", key === filter);
        b.replaceChildren(
          node("span", types[key]),
          node("strong", b.disabled ? "—" : subsets[key].length),
        );
      }
      pairs = subsets[filter];
      visibleTests = pairs.flatMap((c) => byPair.get(pairKey(c)) || []);
      saveTests.disabled = !visibleTests.length;
      const h = data.provenance.hydrogens;
      const source =
        layer.value === "recorded"
          ? "Modelled protein H · pH 7 · ligand absent during H placement. "
          : !h.hydrogen_count
            ? "No H in the selected PDB sites. "
            : "Input H · unique CONECT links only. ";
      evidence.textContent =
        source +
        (tests.length
          ? tests.filter((t) => t.passes).length +
            " of " +
            tests.length +
            " triples pass at this cutoff."
          : "No eligible triples at this cutoff.") +
        (r.recorded && layer.value === "input" ? " Select Modelled H to test angles." : "");
      if (dock) evidence.textContent = dock.message;
      if (h.rejected_dh_length.length)
        evidence.textContent +=
          " Skipped " + h.rejected_dh_length.length + " invalid D–H lengths.";
      byResidue = new Map();
      byCell = new Map();
      for (const c of pairs) {
        const key = sites.get(c.protein).residue;
        if (!byResidue.has(key)) byResidue.set(key, []);
        byResidue.get(key).push(c);
        if (!byCell.has(c.ligand)) byCell.set(c.ligand, new Map());
        const cells = byCell.get(c.ligand);
        if (!cells.has(key)) cells.set(key, c);
      }
      brief.textContent =
        byResidue.size +
        (byResidue.size === 1 ? " residue" : " residues") +
        " · " +
        pairs.length +
        (pairs.length === 1 ? " pair" : " pairs");
      rows.replaceChildren();
      for (const [key, local] of byResidue) {
        const c = local[0];
        const b = btn("", () => pick(c), "pocket-row");
        b.dataset.key = key;
        b.append(
          node("strong", residue(sites.get(c.protein))),
          node("span", c.distance_nm.toFixed(4)),
        );
        rows.append(b);
      }
      if (!pairs.length)
        rows.textContent = "No matching pairs. Check the filter and cutoff.";
      details.hidden = !pairs.length;
      map();
      pick(pairs.includes(active) ? active : pairs[0]);
      info.replaceChildren(
        fold(
          "Source, selection and file hash",
          JSON.stringify(selected().provenance, null, 2),
        ),
      );
    }
    const saveTests = btn("Geometry CSV", () =>
      download(
        "hydrogen-geometry.csv",
        geometryCSV(visibleTests, data.provenance.hydrogens.source),
      ),
    );
    actions.append(
      btn("Export CSV", () => download("pocket.csv", csv(pairs, sites))),
      saveTests,
      btn("Analysis JSON", () => download("pocket.json", selected())),
    );
    if (dock) {
      saveTests.hidden = true;
      actions.append(...dock.exports);
    }
    layer.onchange = () => {
      if (filter === "candidate" && layer.value === "input") filter = "all";
      refresh();
    };
    radius.oninput = refresh;
    refresh();
  }
  return { show };
})();
