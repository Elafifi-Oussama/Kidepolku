"use strict";

// Tools stay discoverable even when the local provider is missing.
const StudioEngines = (() => {
  const groups = {
    "Molecular dynamics": ["OpenMM", "GROMACS", "LAMMPS"],
    "Docking": ["Vina"],
    "Quantum chemistry": ["XTB", "TBLite", "PySCF", "Psi4", "NWChem", "CP2K",
      "DFTBPlus", "QuantumEspresso", "MOPAC", "ORCA"],
  };
  const labels = {Vina: "AutoDock Vina", LAMMPS: "LAMMPS", ORCA: "ORCA 6"};
  const name = key => labels[key] || names[key];
  const guidance = {
    GROMACS: "Install GROMACS and put gmx on PATH. Check with gmx --version. A WSL installation needs Studio running in the same Linux environment.",
    LAMMPS: "Install LAMMPS with the lmp command on PATH. Check with lmp -h.",
    OpenMM: "For the argon check in a Python environment, install OpenMM 8.6.1 alongside Studio. Protein preparation also needs PDBFixer.",
    Vina: "Use the docking extra in a scientific environment. The supported target is the BRD4 example.",
    XTB: "Install the standalone xTB program. Check xtb --version on PATH. The Python bindings alone do not supply the executable.",
    PySCF: "Use the pyscf extra in a supported Python environment. On Windows run Studio and PySCF together in Linux via WSL.",
    TBLite: "Install the tblite extra in Studio’s Python environment.",
    DFTBPlus: "Set KIDEPOLKU_DFTB_SK to the reviewed mio-1-1 parameter directory.",
    QuantumEspresso: "Set KIDEPOLKU_QE_PSEUDO to the supported PBE/PAW files.",
    CP2K: "Set CP2K_DATA_DIR to the basis and GTH potential directory.",
    ORCA: "Experimental profile. Set KIDEPOLKU_ORCA to a separately licensed ORCA 6 executable. Native execution is unverified.",
    MOPAC: "Install OpenMOPAC with mopac on PATH. PM7 reports heat of formation.",
    Psi4: "Make the psi4 executable available on PATH in the environment launching Studio.",
    NWChem: "Install nwchem with its basis library and add the executable to PATH.",
  };
  const checks = new Map();
  let selected = "OpenMM";

  function setStudy(key, kind) {
    StudioModes.activate("general", false);
    const previous = $("kind").value;
    $("kind").value = kind;
    setEngines();
    if ($("kind").value !== kind || !Array.from($("engine").options).some(o => o.value === key)) {
      $("kind").value = previous;
      setEngines();
      $("modal").close();
      pane("settings");
      $("note").textContent = "Review the molecule size and solvent in General before choosing this engine.";
      return;
    }
    $("engine").value = key;
    setMethods();
    $("modal").close();
    pane("settings");
    $("engine").focus();
  }

  function tools(panel, key, info) {
    const data = info.engines[key];
    const provider = info.providers[key];
    const pkg = info.packages;
    const heading = node("div", "", "engine-heading");
    const state = data.detected ? "Detected" : "Not detected";
    heading.append(node("h2", name(key)), node("span", state, "engine-state" + (data.detected ? " present" : "")));
    const setup = node("details", "", "engine-setup");
    const jump = btn("Setup", () => {
      setup.open = true;
      setup.querySelector("summary").focus();
      setup.scrollIntoView({block:"nearest"});
    }, "link");
    heading.append(jump);
    panel.append(heading);
    const md = groups["Molecular dynamics"].includes(key);
    const task = (id, label, detail, action, disabled = false) => {
      const row = btn("", action, "engine-task");
      row.dataset.action = id;
      const text = node("span");
      text.append(node("strong", label), node("small", detail));
      const arrow = node("i");
      arrow.dataset.i = "right";
      icon(arrow);
      row.append(text, arrow);
      row.disabled = disabled;
      panel.append(row);
    };
    const analysis = (id, label, detail) =>
      task(id, label, detail, () => StudioAnalysis.open(undefined, undefined, id));

    if (md) {
      panel.append(node("h3", "Simulation"));
      task("fluid", "Simple fluid", "Argon, krypton, xenon or methane at your temperature, density or pressure. Compare engines.",
        () => StudioFluids.open());
      if (key !== "LAMMPS") {
        if (key === "GROMACS")
          task("peptide", "Peptide in water", "Build the topology, solvate, add ions and minimize. Review before short NVT.",
            () => StudioGromacs.open());
        task("water", "Molecular preparation · water dynamics",
          provider.reason ? "Prepare and review now. See Setup for the missing water requirements." :
          "Select a fixed form, ions, TIP3P, Sage and NVT or cubic NPT.",
          () => WaterSetup.open(key));
      }
      if (key === "OpenMM") {
        analysis("preparation", "Prepare a protein", "Inspect a PDB, choose a chain and review preparation.");
        analysis("protein-water", "Protein in water", "Explore a saved run. New runs require OpenMM and PDBFixer.");
      }
      const analysisTitle = node("h3", "Analyze data", "analysis-title");
      panel.append(analysisTitle);
      if (key === "OpenMM") analysis("state", "State CSV", "Read time, energy, temperature, density or volume.");
      if (key === "GROMACS") analysis("xvg", "Energy XVG", "Read a labelled Kidepolku GROMACS energy file.");
      if (key === "LAMMPS") {
        analysis("log", "Thermodynamic log", "Read a supported thermo table with explicit units.");
        analysis("dump", "Custom dump trajectory", "Explore positions, motion and radial distributions.");
        analysis("replicas", "Diffusion replicas", "Compare independent trajectory files.");
      }
      if (key !== "LAMMPS")
        analysis("dcd", "PDB + DCD trajectory", "Requires MDAnalysis and a trusted atom map. RMSD, RMSF and more.");
      analysis("stability", "Equilibration & stability", "Inspect windows, drift and uncertainty.");
    } else if (key === "Vina") {
      analysis("ligand", "Prepare a ligand", "Choose a form, build 3D and inspect charges.");
      analysis("docking", "Dock and inspect poses", "Review the BRD4 search box and settings before running Vina.");
    } else {
      panel.append(node("p", "Configure " + (active?.title || "the current molecule") + " in General. Review the model before running."));
      if (provider.reason) panel.append(node("small", provider.reason, "engine-reason"));
      const choices = {point:Object.keys(provider.models)};
      if (key === "XTB") choices.optimize = choices.point;
      if (provider.relaxation.length) {
        choices.optimize = choices.frequencies = provider.relaxation;
        if (provider.infrared.length) choices.infrared = provider.infrared;
      }
      for (const [kind, models] of Object.entries(choices)) {
        const conflict = $("solvent").value && key !== "XTB" ? "Select None for solvent first." :
          largeModel() && key !== "XTB" ? "Choose a smaller molecule first." : "";
        task(kind, kinds[kind], conflict || models.join(" · ") +
          (key === "XTB" ? " · gas phase or implicit solvent" : ""),
          () => setStudy(key, kind), !!conflict);
      }
    }
    setup.append(node("summary", "Setup & requirements"),
      node("strong", data.requirement),
      node("p", key === "OpenMM" && info.portable ?
        data.detected ? "OpenMM is present in this portable app. Run the argon check to test it. Water simulations need a separate environment." :
        "Close Studio, run Install OpenMM.cmd beside Start Studio.cmd, then reopen. This optional download enables the argon check. Water simulations need a separate environment." :
        guidance[key]));
    if (md && key !== "LAMMPS") {
      if (key === "GROMACS")
        setup.append(node("p","Peptide in water uses the native CPU tools. Use a thread-MPI build with amber99sb-ildn.ff and spc216.gro. The recorded example works without gmx."));
      if (provider.reason) setup.append(node("p", "Small-molecule water dynamics · " + provider.reason, "engine-reason"));
      setup.append(node("p", "For small molecules in water use Python 3.12 and the pinned OpenFF environment. From a Kidepolku source checkout, run"),
        node("pre",'python -m pip install ".[openff' + (key === "GROMACS" ? ",mdanalysis" : "") + ']"\nkidepolku studio'));
    } else if (["PySCF", "TBLite", "Vina"].includes(key)) {
      const extra = key === "Vina" ? "docking" : key.toLowerCase()+",rdkit,vibrations";
      setup.append(node("p","From a Kidepolku source checkout in a supported environment"),
        node("pre",'python -m pip install ".[' + extra + ']"\nkidepolku studio'));
    }
    if (provider?.relaxation.length)
      setup.append(node("p","Optimization and spectra use the vibrations extra. Check molecule size and basis before running."));
    setup.append(node("small","Restart Studio after changing PATH or Python packages. The portable Windows app uses its own Python environment."));
    setup.open = !data.detected || !!provider?.reason;
    panel.append(setup);
    if (md) {
      const verify = node("div","","engine-verify");
      const log = node("div", "", "engine-output");
      log.setAttribute("role","status");
      const test = btn("Run argon check", async () => {
        test.disabled = true;
        log.replaceChildren(node("small", "Running 100 local steps with " + name(key) + "…"));
        try {
          const result = await api("argon-check",{engine:key, confirmed:true});
          checks.set(key,result);
          show(result);
        } catch (e) {
          checks.delete(key);
          log.replaceChildren(failure(e));
        } finally { test.disabled = false; }
      },"light");
      test.dataset.action = "argon";
      test.disabled = !data.detected;
      function show(result) {
        log.replaceChildren(
          node("strong","Completed · " + result.engine + " · " + result.steps + " steps"),
          facts([["Engine version",result.version],["Initial → final",fmt(result.initial_K)+" → "+fmt(result.final_K)+" K"],
            ["Total energy change",fmt(result.change_kJ_mol)+" kJ/mol"],["Output folder",result.folder]]),
          btn("Save series CSV", () => download(key+"-argon.csv",result.csv)),
          btn("Save check JSON", () => download(key+"-check.json",result)));
      }
      verify.append(node("strong","Local engine check"),
        node("small","Separate 216-atom argon box · NVE · 85 K initially · 100 × 1 fs. Tests startup only. Your molecule stays unchanged."),
        test,log);
      if (key !== "OpenMM") {
        const inputFiles = node("div", "", "engine-inputs");
        const preview = btn("View input files", async () => {
          preview.disabled = true;
          try {
            const {files} = await api("argon-inputs", {engine:key});
            inputFiles.replaceChildren(node("small","Generated locally. No engine was started."));
            for (const [file, text] of Object.entries(files)) {
              const content = fold(file, text);
              content.querySelector("summary").after(btn("Save " + file, () => download(file, text), "link"));
              content.open = file === "run.mdp" || file === "in.lammps";
              inputFiles.append(content);
            }
          } catch (e) { inputFiles.replaceChildren(failure(e)); }
          finally { preview.disabled = false; }
        });
        preview.dataset.action = "inputs";
        verify.insertBefore(preview, log);
        verify.append(inputFiles);
      }
      if (checks.has(key)) show(checks.get(key));
      panel.insertBefore(verify, panel.querySelector(".analysis-title"));
    }
    const packages = fold("Python packages in this session",
      Object.entries(pkg).map(([k,v])=> k + "  " + (v || "not detected")).join("\n"));
    panel.append(packages);
  }
  async function open(preferred) {
    if (preferred) selected = preferred;
    const root = node("div","","engine-library");
    modal("Engines & tools",root);
    const top = node("div","","engine-intro");
    const refresh = btn("Check again", scan);
    top.append(node("span","Browse all supported tools. Detection checks local requirements without starting a calculation."),refresh);
    const sidebar = node("div","","engine-directory");
    const search = node("input");
    search.type = "search";
    search.placeholder = "Find an engine";
    search.setAttribute("aria-label", "Find an engine");
    const list = node("div","","engine-list");
    sidebar.append(search,list);
    const panel = node("section","","engine-panel");
    panel.setAttribute("aria-label","Engine tools");
    root.append(top,sidebar,panel);
    let info;
    function select(key) {
      selected=key;
      for (const b of list.querySelectorAll("button"))
        b.setAttribute("aria-pressed",String(key===b.dataset.engine));
      panel.replaceChildren();
      tools(panel,key,info);
      panel.scrollTop = 0;
    }
    function render() {
      if (!info) return;
      const query = search.value.toLowerCase().trim();
      list.replaceChildren();
      const shown = [];
      for (const [group,keys] of Object.entries(groups)) {
        const matches = keys.filter(k => (name(k)+" "+k+" "+group).toLowerCase().includes(query));
        if (!matches.length) continue;
        list.append(node("h3",group));
        for (const key of matches) {
          shown.push(key);
          const choice = btn(name(key),()=>select(key),"engine-item");
          choice.dataset.engine = key;
          const found = info.engines[key].detected;
          const marker = node("span","",found?"available":"");
          marker.setAttribute("aria-label",found?"Detected":"Not detected");
          choice.append(marker);
          list.append(choice);
        }
      }
      if (!shown.length) panel.replaceChildren(node("p","No matching engines. Clear the search to see all tools."));
      else select(shown.includes(selected) ? selected : shown[0]);
    }
    async function scan() {
      refresh.disabled = true;
      search.disabled = true;
      info = null;
      list.replaceChildren();
      panel.replaceChildren(node("p","Checking local engines…"));
      try {
        const result = await api("engine-inventory");
        if (!root.isConnected || !$("modal").open) return;
        info = result;
        catalog.providers = info.providers;
        refreshEngineLabels();
        render();
      } catch (e) { panel.replaceChildren(failure(e)); }
      finally { refresh.disabled = search.disabled = false; }
    }
    search.oninput=render;
    await scan();
    if (root.isConnected && $("modal").open) search.focus({preventScroll:true});
  }
  return {open};
})();
