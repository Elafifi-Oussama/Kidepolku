"use strict";

// Keep the reviewed inputs and the actual minimized files separate from the form.
const StudioGromacs = (() => {
  function open() {
    const root = node("div", "", "gp-tool");
    const toolbar = node("div", "", "gp-bar");
    const back = btn("‹ GROMACS tools", () => StudioEngines.open("GROMACS"), "link");
    const sample = btn("View recorded example", () =>
      request("example", {}, result, "Reading the saved Gly–Ala–Gly run…"), "link");
    toolbar.append(back, sample);
    const progress = node("ol", "", "gp-progress");
    for (const stage of ["Setup", "Review", "Minimum", "NVT startup"])
      progress.append(node("li", stage));
    const page = node("div", "", "gp-page");
    const message = node("div");
    message.setAttribute("role", "status");
    root.append(toolbar, progress, page, message);

    function show(stage, ...parts) {
      progress.hidden = stage === -1;
      Array.from(progress.children).forEach((item, index) => {
        item.setAttribute("aria-current", stage === index ? "step" : "false");
      });
      sample.hidden = stage !== 0;
      message.replaceChildren();
      page.replaceChildren(...parts);
      $("modal").scrollTop = 0;
      if (root.isConnected) {
        const heading = page.querySelector("h2");
        heading.tabIndex = -1;
        heading.focus({preventScroll:true});
      }
    }

    async function request(stage, payload, render, text) {
      const fields = [...root.querySelectorAll("button,input,select")].filter(x => !x.disabled);
      for (const field of fields) field.disabled = true;
      message.replaceChildren(node("p",text,"gp-info"));
      message.scrollIntoView({block:"nearest"});
      try {
        const data = await api("peptide-" + stage, payload);
        if (root.isConnected && $("modal").open) render(data);
      } catch (e) {
        message.replaceChildren(failure(e));
        if (stage === "minimize" || stage === "nvt") {
          page.querySelector(".primary").remove();
          message.append(btn("Return to setup", setup));
        }
        message.scrollIntoView({block:"nearest"});
      } finally {
        for (const field of fields) field.disabled = false;
      }
    }

    const source = node("select");
    for (const [id,label] of [["GAG","Gly–Ala–Gly · neutral"],["GKG","Gly–Lys–Gly · positive"],["upload","My local PDB"]])
      source.add(new Option(label, id));
    const upload = node("input");
    upload.type = "file";
    upload.accept = ".pdb";
    const file = inputField("Peptide PDB · up to 128 KiB", upload);
    source.onchange = () => {
      file.hidden = source.value !== "upload";
      upload.required = !file.hidden;
    };
    source.onchange();
    const settings = node("div", "", "gp-fields");
    const controls = {};
    for (const [key,label,value,min,max,step] of [
      ["padding_nm","Padding (nm)",1.1,1,1.5,0.01], ["nacl_pairs","Extra NaCl pairs",1,0,5,1],
      ["temperature_K","Target (K)",300,273,330,1], ["steps","Steps · 1 fs each",100,50,500,10],
      ["seed","Random seed",42,1,900000000,1],
    ]) {
      const input = node("input");
      Object.assign(input,{type:"number",required:true,name:key,value,min,max,step});
      controls[key] = input;
      settings.append(inputField(label,input));
    }

    function setup() {
      const form = node("form", "", "gp-card");
      const next = btn("Review setup", null, "primary");
      next.type = "submit";
      form.append(node("h2","Peptide in water"),inputField("Structure",source),file,settings,next);
      form.onsubmit = async event => {
        event.preventDefault();
        const payload = {source:source.value,pdb:null};
        for (const [key,input] of Object.entries(controls)) payload[key] = input.valueAsNumber;
        if (payload.source === "upload") {
          const chosen = upload.files[0];
          if (!chosen || chosen.size > 131072) {
            message.replaceChildren(failure(Error("Choose a PDB file up to 128 KiB.")));
            return;
          }
          try {
            const bytes = new Uint8Array(await chosen.arrayBuffer());
            if (bytes.some(b => b > 127)) throw Error("ASCII PDB required");
            payload.pdb = new TextDecoder().decode(bytes);
          }
          catch { message.replaceChildren(failure(Error("Choose a readable ASCII PDB file."))); return; }
          if (!page.contains(form)) return;
        }
        await request("review",payload,review,"Checking the local chain and settings…");
      };
      const tools = node("section");
      tools.append(node("h2","Native GROMACS workflow"),
        node("p","Review the files without an installation. Building and running need a local gmx command."));
      for (const [label,detail] of [
        ["pdb2gmx","Add hydrogens with Amber99SB-ILDN and charged termini."],
        ["editconf","Center the peptide in a cubic periodic box."],
        ["solvate","Fill with explicit TIP3P water."],
        ["genion","Replace waters with counterions and any extra salt pairs. Skip if no ions are needed."],
        ["grompp + mdrun","Minimize first. Review the maximum force before starting short NVT dynamics."],
        ["energy","Inspect temperature, pressure and energies over time."],
      ]) {
        const line = node("div","","gp-step");
        line.append(node("code",label),node("span",detail));
        tools.append(line);
      }
      tools.append(node("p","Use a complete, single heavy-atom chain with 3–60 residues and final OXT. No HIS, CYS, ligands or alternate sites. Keep private structures local.","gp-info"));
      show(0,form,tools);
    }

    function review(data) {
      const s = data.settings;
      const left = node("section","","gp-card");
      left.append(node("h2",s.sequence), facts([
        ["Heavy atoms",s.heavy_atoms],["Peptide charge",s.charge_e + " e"],
        ["Ions including salt",s.sodium+" Na⁺ · "+s.chloride+" Cl⁻"],
        ["Cubic padding",s.padding_nm+" nm"],["Target",s.temperature_K+" K"],
        ["Startup",s.steps+" × 1 fs"],["Seed",s.seed],
      ]),node("p",s.assumptions),btn("Edit setup",setup));
      const build = btn("Build & minimize", () =>
        request("minimize",{ticket:data.ticket,confirmed:true},minimum,
          "Building and minimizing locally. Keep this window open…"),"primary");
      build.disabled = !data.detected;
      const right = node("section");
      right.append(node("h2","Review inputs"),node("p","Amber99SB-ILDN · TIP3P · PME. Steepest descent stops below 500 kJ/mol/nm or at the 1,000-step limit."));
      if (!data.detected) right.append(node("p","Preview only. Install GROMACS with gmx on PATH and restart Studio. If using WSL, start Studio inside WSL.","gp-info"));
      const trace = [];
      for (const [name,args] of Object.entries(data.commands)) {
        if (name === "wet") trace.push("Copy peptide.top to wet.top");
        if (name === "ion" || (name === "minimize" && !data.commands.ion)) {
          trace.push("Copy wet.top to system.top");
          if (!data.commands.ion) trace.push("Copy wet.gro to system.gro");
        }
        trace.push("gmx " + args);
        if (data.stdin[name]) trace.push("Input → " + data.stdin[name].trim());
      }
      right.append(fold("Commands and selections",trace.join("\n\n")));
      for (const [name,text] of Object.entries(data.files)) {
        const file = fold(name,text);
        file.append(btn("Save "+name,() => download(name,text)));
        right.append(file);
      }
      right.append(fold("Source SHA-256",s.source_sha256),
        btn("Save plan",() => download("plan.json",{
          settings:s,commands:data.commands,stdin:data.stdin,copies:data.copies,files:data.files,
        })),build);
      show(1,left,right);
    }

    function summary(r, title) {
      const box = node("section","","gp-card");
      box.append(node("h2",title), node("p","GROMACS "+r.gromacs),
        facts([["Box edge",fmt(r.box_nm)+" nm"],["Peptide atoms",r.peptide_atoms+" · "+r.hydrogens+" H"],
          ["Water molecules",r.initial_waters+" → "+r.waters],
          ["Ions",r.settings.sodium+" Na⁺ · "+r.settings.chloride+" Cl⁻"],
          ["System",fmt(r.system_atoms)+" atoms · "+r.system_charge_e+" e"],
          ["Minimization",r.iterations+" steps"],["Potential",fmt(r.energy_kJ_mol)+" kJ/mol"],
          ["Maximum force",fmt(r.max_force_kJ_mol_nm)+" kJ/mol/nm"]]),
        btn("New setup",setup));
      return box;
    }

    function minimum(data) {
      const r = data.report;
      const right = node("section");
      right.append(node("h2","Review the minimum"),
        node("p","Maximum force is below 500 kJ/mol/nm. The processed topology agrees with the neutral cell and water replacements.","gp-info"),
        node("p","Next run "+r.settings.steps+" steps at 1 fs with V-rescale targeting "+r.settings.temperature_K+" K. The temperature can still change rapidly."),
        node("p","Local output · "+data.folder),fold("Report and file hashes",JSON.stringify(r,null,2)),
        btn("Save minimum",()=>download("minimized.json",r)),
        btn("Start NVT",()=>request("nvt",{ticket:data.ticket,confirmed:true},result,"Running short NVT locally and checking samples…"),"primary"));
      show(2,summary(r,r.settings.sequence),right);
    }

    function result(data) {
      const r = data.report;
      const right = node("section");
      const select = node("select");
      for (const [i,label] of ["Temperature (K)","Pressure (MPa)","Potential energy (kJ/mol)","Kinetic energy (kJ/mol)","Total energy (kJ/mol)"].entries())
        select.add(new Option(label,i+2));
      const plot = node("div");
      const rows = data.csv.trim().split(/\r?\n/).slice(1).map(line => line.split(",").map(Number));
      select.onchange = () => {
        const values = rows.map(row=>row[select.value]);
        const svg = chart(rows.map(row=>row[1]),values,false,false,5,"Time (ps)");
        svg.setAttribute("aria-label",select.selectedOptions[0].text+" over time in ps");
        plot.replaceChildren(svg,node("p","First → last · "+fmt(values[0])+" → "+fmt(values.at(-1))));
      };
      select.onchange();
      right.append(node("h2",data.recorded ? "Recorded example" : "Local NVT startup"),
        node("p",r.samples+" samples · "+fmt(r.duration_ps)+" ps · target "+r.settings.temperature_K+" K"),
        inputField("Observable",select),plot,node("p",r.settings.warning,"gp-info"),
        node("p", data.recorded ? "Saved Gly–Ala–Gly data. No calculation ran on this computer." : "Local output · "+data.folder),
        fold("Settings and file hashes",JSON.stringify(r,null,2)));
      const exports = node("div","","analysis-actions");
      exports.append(btn("Save CSV",()=>download("startup.csv",data.csv)),btn("Save report",()=>download("startup.json",r)));
      right.append(exports);
      show(data.recorded ? -1 : 3,summary(r,r.settings.sequence),right);
      right.classList.add("gp-result");
    }
    setup();
    modal("GROMACS · Peptide in water",root);
  }
  return {open};
})();
