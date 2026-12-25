"use strict";

// Profiles route to existing readers and calculation forms. They never start a job.
const StudioModes = (() => {
  const profiles = {
    general: {
      label: "General",
      icon: "layers",
      summary: "All tools, projects, results and classroom.",
    },
    proteins: {
      label: "Proteins",
      icon: "protein",
      summary: "Explore a fold, prepare a chain and inspect binding sites.",
      tools: {
        protein: "Explore ubiquitin",
        preparation: "Prepare a protein",
        "protein-water": "Protein in water",
        dcd: "Analyze a trajectory",
        brd4: "Explore the BRD4 pocket",
        pdb: "Inspect a complex PDB",
      },
    },
    dynamics: {
      label: "Molecular dynamics",
      icon: "pulse",
      summary: "Inspect trajectories, thermodynamics and transport.",
      tools: {
        example: "Explore argon",
        stability: "Equilibration & stability",
        log: "LAMMPS log",
        state: "OpenMM state CSV",
        xvg: "GROMACS energy",
        dump: "LAMMPS trajectory",
        replicas: "Diffusion replicas",
        dcd: "PDB + DCD trajectory",
      },
    },
    peptides: {
      label: "Peptides",
      icon: "chain",
      summary: "Study backbone angles, secondary structure and hydrogen bonds.",
      tools: { protein: "Practice on ubiquitin", dcd: "Open a peptide trajectory" },
    },
    binding: {
      label: "Protein–ligand",
      icon: "target",
      summary: "Prepare a ligand, compare poses and follow motion in a pocket.",
      tools: {
        brd4: "Explore BRD4 + JQ1",
        pdb: "Open a complex PDB",
        ligand: "Prepare a ligand",
        docking: "Dock and simulate",
        "ligand-stability": "Ligand stability",
        "pocket-dynamics": "Pocket dynamics",
        interactions: "Interaction map",
        "water-bridges": "Water bridges",
        "interaction-replicas": "Compare replicas",
        stability: "Equilibration & stability",
      },
    },
    quantum: {
      label: "Quantum chemistry",
      icon: "atom",
      summary: "Calculate molecular energies, optimize geometry and inspect spectra.",
    },
  };
  const key = "kidepolku.studio.mode";
  const calculations = ["kind", "engine", "method", "basis", "solvent"];
  const choices = new Map();
  let selected = "general";
  function glyph(name) {
    const i = node("i");
    i.dataset.i = name;
    icon(i);
    return i;
  }
  function remember(id) {
    try {
      if ($("keep-mode").checked) localStorage.setItem(key, id);
      else localStorage.removeItem(key);
    } catch {
      $("keep-mode").checked = false;
      $("keep-mode").disabled = true;
      $("mode-storage").hidden = false;
    }
  }
  function configureMolecule(id) {
    const water = id === "water";
    const saved = choices.get(id);
    for (const opt of $("kind").options) {
      opt.hidden = id !== "general" && (opt.value === "water") !== water;
    }
    $("import").hidden = water;
    const fallback = water ? "water" : "point";
    const kind = saved?.kind || fallback;
    $("kind").value = kind === "water" && active?.local ? "point" : kind;
    $("solvent").value = saved?.solvent || "";
    setEngines();
    for (const field of ["engine", "method", "basis"]) {
      if (saved && Array.from($(field).options).some((o) => o.value === saved[field])) {
        $(field).value = saved[field];
        $(field).onchange?.();
      }
    }
    pane("view");
  }
  function activate(id, save = true) {
    if (!Object.hasOwn(profiles, id) && id !== "water") return;
    if (document.body.classList.contains("writing")) StudioLanguage.close();
    if (save) remember(id === "water" ? "dynamics" : id);
    $("workspace-picker").close();
    if (selected === id) return;
    const previous = selected;
    if (!profiles[previous]?.tools)
      choices.set(previous, Object.fromEntries(calculations.map((k) => [k, $(k).value])));
    disposeMotion?.();
    disposeMotion = null;
    const host = $("specialty");
    host.replaceChildren();
    host.scrollTop = 0;
    selected = id;
    const profile = profiles[id === "water" ? "dynamics" : id];
    const focused = !!profile.tools && id !== "water";
    document.body.dataset.profile = id === "general" ? "" : id;
    const mode = $("workspace-mode");
    mode.querySelector("span").textContent = profile.label;
    mode.querySelector("i").replaceWith(glyph(profile.icon));
    const all = $("all-tools");
    all.hidden = id === "general";
    all.textContent = id === "water" ? "Back to analysis" : "All tools";
    all.onclick = () => activate(id === "water" ? "dynamics" : "general");
    document.querySelector("main").hidden = focused;
    document.querySelector(".mobile").hidden = focused;
    document.querySelector("nav").hidden = focused;
    $("help").hidden = focused;
    for (const k of ["analyze", "learn", "classroom", "work"])
      $(k).hidden = id !== "general";
    host.hidden = !focused;
    if (focused) StudioAnalysis.open(undefined, profile);
    else configureMolecule(id);
  }

  function init() {
    const mode = $("workspace-mode");
    mode.disabled = false;
    const modal = $("workspace-picker");
    for (const [id, p] of Object.entries(profiles)) {
      const option = btn("", () => activate(id), "mode-card");
      option.dataset.profile = id;
      const body = node("span");
      body.append(node("strong", p.label), node("small", p.summary));
      option.append(glyph(p.icon), body, glyph("check"));
      $("mode-cards").append(option);
    }
    mode.onclick = () => {
      let current;
      for (const b of $("mode-cards").children) {
        const on = b.dataset.profile === (selected === "water" ? "dynamics" : selected);
        b.setAttribute("aria-pressed", on);
        if (on) current = b;
      }
      modal.showModal();
      current.focus();
    };
    $("cancel-mode").onclick = () => modal.close();
    $("keep-mode").onchange = () => remember(selected === "water" ? "dynamics" : selected);
    let id;
    try {
      id = localStorage.getItem(key);
    } catch {
      remember("general");
    }
    if (Object.hasOwn(profiles, id)) {
      $("keep-mode").checked = true;
      activate(id, false);
    }
  }

  function sidebar(form, source, profile) {
    const menu = node("div", "", "tool-list");
    menu.setAttribute("role", "group");
    menu.setAttribute("aria-label", profile.label + " tools");
    for (const [id, label] of Object.entries(profile.tools)) {
      const b = btn(
        label,
        () => {
          if (id === source.value) return;
          source.value = id;
          source.onchange();
          $("specialty").scrollTop = 0;
        },
        "specialty-tool",
      );
      b.disabled = true;
      b.dataset.tool = id;
      b.prepend(
        glyph(
          {
            protein: "protein",
            preparation: "sliders",
            "protein-water": "pulse",
            brd4: "target",
            pdb: "folder",
            docking: "cube",
            ligand: "hex",
            example: "pulse",
            stability: "chart",
            interactions: "target",
            "water-bridges": "pulse",
            "interaction-replicas": "chart",
            "ligand-stability": "pulse",
            "pocket-dynamics": "target",
            replicas: "chart",
            log: "list",
            state: "list",
            xvg: "list",
          }[id] || "folder",
        ),
      );
      menu.append(b);
    }
    source.value = Object.keys(profile.tools)[0];
    form.append(node("h1", profile.label), node("p", profile.summary), menu);
    if (!demo && !catalog.offline && [profiles.proteins, profiles.peptides, profiles.binding].includes(profile)) {
      const scope = profile === profiles.peptides ? "peptides" : profile === profiles.proteins ? "proteins" : "all";
      const online = btn("Search online", () => StudioDatabases.open(scope), "db-launch");
      online.prepend(glyph("db"));
      menu.prepend(online);
    }
    if (profile === profiles.dynamics) {
      form.append(btn("Simulate a simple fluid", () => StudioFluids.open(), "light start-fluid"));
      const water = btn("Simulate in water", () => activate("water"), "light start-water");
      water.disabled = !!active?.local;
      form.append(water);
      if (water.disabled)
        form.append(
          node("small", "Select a database compound in General before running in water."),
        );
    }
    form.append(node("div", "", "mode-divider"));
  }
  function highlight(form, source) {
    for (const b of form.querySelectorAll("[data-tool]"))
      b.setAttribute("aria-pressed", b.dataset.tool === source);
  }
  function metrics(options, profile, source) {
    if (!profile) return options;
    let keys;
    if (profile === profiles.peptides)
      keys = [
        "rama",
        "backbone",
        "secondary",
        "fold",
        "sasa",
        "gyration",
        "hbonds",
        "rmsd",
        "rmsf",
        "distance",
      ];
    if (profile === profiles.proteins)
      keys = [
        "fold",
        "secondary",
        "sasa",
        "contact_map",
        "gyration",
        "backbone",
        "rama",
        "rmsd",
        "rmsf",
        "hbonds",
        "viewer",
        "distance",
      ];
    if (profile === profiles.dynamics && source === "dcd")
      keys = ["viewer", "rmsd", "rmsf", "distance", "gyration", "msd", "rdf"];
    return keys
      ? Object.fromEntries(keys.filter((k) => k in options).map((k) => [k, options[k]]))
      : options;
  }
  return { init, sidebar, highlight, metrics, activate };
})();
