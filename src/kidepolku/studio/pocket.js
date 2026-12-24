"use strict";

// Distances come from the checked PDB model. The display never recalculates contacts.
const StudioPocket = (() => {
  const residue = (a) => a.resname + " " + a.residue;
  const site = (a) => residue(a) + " · " + a.name + " #" + a.serial;
  function csv(pairs, sites) {
    const row = (a) => [a.residue, a.resname, a.name, a.serial];
    return (
      [
        "protein_residue,protein_name,protein_atom,protein_serial,ligand_residue,ligand_name,ligand_atom,ligand_serial,distance_nm",
        ...pairs.map((c) =>
          [...row(sites.get(c.protein)), ...row(sites.get(c.ligand)), c.distance_nm].join(
            ",",
          ),
        ),
      ].join("\r\n") + "\r\n"
    );
  }

  function draw(panel, r, sites, expand) {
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
      mode = "Pocket",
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
          " · PDB occupancy " +
          sites.get(a.serial).occupancy;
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
    function highlight(pair) {
      v.removeAllShapes();
      v.removeAllLabels();
      caption.textContent =
        "Drag to rotate · Scroll or pinch to zoom · Pick a site to identify it";
      if (!pair) return;
      const a = byId.get(pair.protein),
        b = byId.get(pair.ligand);
      for (const atom of [a, b])
        v.addSphere({ center: atom, radius: 0.47, color: 0xfff1b1, opacity: 0.45 });
      for (let i = 2; i < 9; i += 2) {
        const at = (t) => ({
          x: a.x + (b.x - a.x) * t,
          y: a.y + (b.y - a.y) * t,
          z: a.z + (b.z - a.z) * t,
        });
        v.addCylinder({
          start: at(i / 10),
          end: at((i + 1) / 10),
          color: 0xffec94,
          radius: 0.065,
        });
      }
      caption.textContent =
        site(sites.get(a.serial)) +
        "  ↔  " +
        site(sites.get(b.serial)) +
        "   ·   " +
        pair.distance_nm.toFixed(5) +
        " nm";
    }
    let previous;
    function update(residues, pair) {
      current = [residues, pair];
      const change = previous !== mode;
      const surface = mode !== "Pocket";
      if (change) {
        if (!surface) v.removeAllSurfaces();
        for (const b of modes.children)
          b.setAttribute("aria-pressed", b.textContent === mode);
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
            : "Protein sticks are within-residue distance guides. The dashed segment marks the chosen distance.";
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
      highlight(pair);
      if (change && surface && previous === "Pocket")
        Explorer.surface(v, protein, { color: 0x95e3ff, opacity: 0.73 }, note);
      if (change) fit();
      previous = mode;
      v.render();
    }
    for (const name of ["Pocket", "Surface", "Protein"])
      modes.append(
        btn(name, () => {
          mode = name;
          update(...current);
        }),
      );
    const minus = btn("−", () => v.zoom(1 / 1.2));
    const plus = btn("+", () => v.zoom(1.2));
    minus.setAttribute("aria-label", "Reduce structure");
    plus.setAttribute("aria-label", "Enlarge structure");
    toolbar.append(modes, minus, plus, btn("Fit", fit), expand);
    return update;
  }
  function show(panel, r, example) {
    const sites = new Map([...r.protein, ...r.ligand].map((a) => [a.serial, a]));
    const title = example ? "BRD4  ·  JQ1" : residue(r.ligand[0]) + " · Protein contacts";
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
    Object.assign(radius, { type: "range", min: "20", max: "60", step: "1", value: "40" });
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
      "Geometric contacts only. Water and other hetero residues are excluded. Short distances alone cannot establish hydrogen bonds or affinity.",
    );
    root.append(header, legend, layout, details, actions, caution, info);
    panel.replaceChildren(root);
    const expand = btn("Expand", () => {
      const active = root.classList.toggle("expanded");
      expand.textContent = active ? "Restore" : "Expand";
      $("modal").scrollTop = 0;
    });
    const display = draw(scene, r, sites, expand);
    let active, pairs, byResidue, byCell;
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
      display([...byResidue.keys()], pair);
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
        ...r,
        contacts: pairs,
        provenance: { ...r.provenance, within_nm: +radius.value / 100 },
      };
    }
    function refresh() {
      const cutoff = +radius.value / 100;
      output.textContent = cutoff.toFixed(2) + " nm";
      radius.setAttribute("aria-valuetext", output.textContent);
      pairs = r.contacts.filter((c) => c.distance_nm <= cutoff);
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
      brief.textContent = byResidue.size + " residues · " + pairs.length + " pairs";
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
        rows.textContent = "No contacts at this cutoff. Increase it to inspect more sites.";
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
    actions.append(
      btn("Export CSV", () => download("pocket.csv", csv(pairs, sites))),
      btn("Analysis JSON", () => download("pocket.json", selected())),
    );
    radius.oninput = refresh;
    refresh();
  }
  return { show };
})();
