"use strict";

// The portable file is a recipe. A fresh, source-bound review is always required.
const WaterSetup = (() => {
  const title = (s) => s[0].toUpperCase() + s.slice(1);
  const charge = (x) => (x > 0 ? "+" : "") + x + " e";
  function evidence(host, identity) {
    const p = identity.preparation;
    const s = p.protocol.settings;
    host.append(
      facts([
        ["Protocol", s.name],
        ["Fixed form", title(p.selected_form) + " · " + p.model.formula + " · " + charge(p.model.charge_e)],
        ["Parent", p.parent_review.source.cid ? "PubChem CID " + p.parent_review.source.cid : "Local SMILES"],
        ["Reference pH", s.reference_ph === null ? "Unspecified" : s.reference_ph + " · context only"],
        ["Force field", "Sage " + s.force_field + " · " + s.charges + " override · TIP3P"],
        ["Initial box", title(s.box_shape) + " · " + p.box_lengths_nm.map((v) => v.toFixed(4)).join(" × ") + " nm"],
        ["Solute / density", s.concentration_mol_L + " mol/L · target " + s.density_g_cm3 + " g/cm³"],
        ["Added salt", s.nacl_pairs + (s.nacl_pairs === 1 ? " NaCl pair" : " NaCl pairs") + " · initially " + fmt(p.initial_added_NaCl_mol_per_L) + " mol/L"],
        ["Counterion", p.counterion || "None"],
        ["All ions", p.sodium_count + " Na⁺ · " + p.chloride_count + " Cl⁻"],
      ]),
      btn("Save protocol", () => download("water-protocol.json", identity.protocol_text), "light"),
      fold("Preparation and hashes", JSON.stringify(p, null, 2)),
    );
  }

  function open(preferredEngine) {
    const parent = active?.cid && !active.local ? active : null;
    const root = node("div", "", "water-setup");
    const edit = node("form", "", "wp-edit");
    const grid = node("div", "", "wp-grid");
    const molecule = node("section"), liquid = node("section");
    const status = node("div", "", "wp-status");
    status.setAttribute("role", "status");
    const actions = node("div", "", "wp-actions");
    const lead = node("div", "", "wp-lead");
    lead.append(node("strong", "One solute in explicit water"),
      node("small", "Build a fixed form from a graph. No calculation starts until you review the system and click Run."));
    edit.append(lead, grid, status, actions);
    grid.append(molecule, liquid);
    root.append(edit);
    modal("Molecular preparation", root);

    let reviewed = null, selected = null, sequence = 0, formSequence = 0;
    const field = (name, label, input) => {
      input.id = "wp-" + name;
      return inputField(label, input);
    };
    function row(...children) {
      const pair = node("div", "", "wp-pair");
      pair.append(...children);
      return pair;
    }
    function select(options, initial) {
      const el = node("select");
      for (const [value, text] of options) el.add(new Option(text, value));
      if (initial !== undefined) el.value = initial;
      return el;
    }
    function number(value, min, max, step = "any") {
      const el = node("input");
      Object.assign(el, { type:"number", min, max, step, value, required:value !== "" });
      return el;
    }
    const source = select([
      ...(parent ? [["parent", parent.title + " · CID " + parent.cid]] : []),
      ["acid", "Acetic acid · example"], ["amine", "Methylamine · example"], ["smiles", "Local SMILES"],
    ]);
    if (!parent) {
      source.value = "smiles";
      lead.append(node("small", "Local coordinates are unchanged. Enter SMILES or choose an example to build a new solute."));
    }
    const smiles = node("input");
    smiles.maxLength = 256;
    smiles.placeholder = "e.g. CC(=O)O";
    const local = field("smiles", "SMILES · stays on this computer", smiles);
    const seed = number($("seed").value || 42, 1, 2147483645, 1);
    const ph = number("", 0, 14);
    ph.placeholder = "Optional";
    const forms = node("div", "", "wp-forms");
    forms.setAttribute("role", "group");
    forms.setAttribute("aria-label", "Choose protonation");
    const ion = select([["", "None"], ["Na+", "Na⁺ · sodium"], ["Cl-", "Cl⁻ · chloride"]]);
    const prep = select([["", "None"],["MMFF94","MMFF94 · vacuum"]], $("preopt").value);
    const check = btn("Show forms", inspect);
    const hint = node("small", "", "wp-hint");
    molecule.append(node("h3", "1 · Select a molecular form"), field("source","Source",source),local,
      row(field("seed","Seed",seed), field("ph","Reference pH",ph)),
      node("small","pH is recorded only. Choose the form yourself. No pKa or population prediction."),
      check,forms,hint, row(field("ion","Counterion",ion),field("prep","Pre-optimization",prep)));

    const name = node("input");
    name.value = "My water protocol";
    name.required = true;
    name.maxLength = 80;
    const ff = select([["2.2.1","Sage 2.2.1"],["2.3.0","Sage 2.3.0"]]);
    const charges = select([["Gasteiger","Gasteiger"],["AM1-BCC","AM1-BCC"]], $("charges").value);
    const shape = select([["cubic","Cubic"],["orthorhombic","Orthorhombic"]]);
    const density = number(1,0.95,1.05);
    const concentration = number($("molarity").value || 0.1,0.05,0.2);
    const salt = number($("salt").value || 0,0,5,1);
    const summary = node("div","","wp-detail");
    const engine = select(["OpenMM","GROMACS"].map((k) =>
      [k,k + (catalog.providers[k].reason ? " · unavailable" : "")]),
      preferredEngine || ($("kind").value === "water" ? $("engine").value : "OpenMM"));
    const temp = number($("temp").value || 300,273,330);
    const duration = number($("duration").value || 0.1,0.05,10,0.05);
    const ensemble = select([["NVT","NVT"],["NPT","NPT"]], $("ensemble").value);
    const pressure = number($("pressure").value || 1,0.1,100);
    const file = node("input");
    Object.assign(file, {type:"file", accept:".json,application/json", hidden:true, id:"wp-file"});
    const load = btn("Load protocol", () => file.click());
    liquid.append(node("h3","2 · Prepare the water box"),
      field("name","Protocol name",name),
      row(field("field","Force field",ff),field("charges","Charge override",charges)),
      row(field("shape","Periodic box",shape),field("density","Density (g/cm³)",density)),
      row(field("concentration","Solute (mol/L)",concentration),field("salt","NaCl pairs",salt)),
      summary, node("h3","3 · Set the dynamics"),
      field("engine","Engine",engine),
      row(field("temp","Temperature (K)",temp),field("duration","Duration (ps)",duration)),
      row(field("ensemble","Ensemble",ensemble),field("pressure","Pressure (bar)",pressure)),
      node("small","1 fs steps · samples every 50 fs · box minimization included. Orthorhombic runs require NVT."));
    const review = node("button","Review system","primary");
    review.type = "submit";
    const save = btn("Save protocol", async () => {
      if (![ph,name,density,concentration,salt].every(el => el.reportValidity())) return;
      const id = ++sequence;
      try {
        const reply = await api("water-protocol", {options:options()});
        if (!edit.isConnected || id !== sequence) return;
        download("water-protocol.json",reply.text);
        status.textContent = "Preparation saved. Choose the molecule, form, counterion, seed and dynamics separately each time.";
      } catch (e) { if (id === sequence) status.replaceChildren(failure(e)); }
    });
    actions.append(file,load,save,review);
    function options() {
      return {
        name:name.value.trim(), reference_ph:ph.value === "" ? null : ph.valueAsNumber,
        concentration_mol_L:concentration.valueAsNumber, density_g_cm3:density.valueAsNumber,
        nacl_pairs:salt.valueAsNumber, charges:charges.value, pre_optimize:prep.value || null,
        box_shape:shape.value,force_field:ff.value,
      };
    }
    function refresh() {
      pressure.disabled = ensemble.value === "NVT";
      const m = concentration.valueAsNumber, count = salt.valueAsNumber;
      const ratio = shape.value === "cubic" ? 1 : 1.2;
      if (Number.isFinite(m) && m >= 0.05 && m <= 0.2 && salt.checkValidity()) {
        const x = Math.cbrt(1/(0.602214076*m*ratio));
        summary.replaceChildren(
          node("strong",[x,x,x*ratio].map((v) => v.toFixed(3)).join(" × ") + " nm"),
          node("span","TIP3P · " + fmt(m*count) + " mol/L added NaCl initially. Counterion counted separately."),
        );
      } else summary.textContent = "Use 0.05–0.2 mol/L and 0–5 whole salt pairs.";
      const model = reviewed?.review.forms[selected];
      const counter = model?.charge_e === -1 ? "Na+" : model?.charge_e === 1 ? "Cl-" : "";
      hint.textContent = !model ? "Choose a form before review." :
        (counter ? "Select " + counter + " and Gasteiger for this ion." : "Neutral form · choose no counterion.");
      review.disabled = !model || busy;
    }
    function clearForms() {
      formSequence++;
      sequence++;
      local.hidden = source.value !== "smiles";
      smiles.disabled = local.hidden;
      smiles.required = !local.hidden;
      selected = reviewed = null;
      ion.value = "";
      forms.replaceChildren();
      refresh();
    }
    function input() {
      if (source.value === "parent") return {key:parent.key, cid:parent.cid, seed:seed.valueAsNumber};
      return {smiles:source.value === "smiles" ? smiles.value.trim() :
        source.value === "acid" ? "CC(=O)O" : "CN", seed:seed.valueAsNumber};
    }
    async function inspect() {
      clearForms();
      if (!seed.reportValidity() || (!smiles.disabled && !smiles.reportValidity())) return;
      const id = formSequence;
      forms.textContent = "Checking the graph…";
      try {
        const data = await api("prepare-ligand",{action:"review",...input()});
        if (formSequence !== id || !edit.isConnected) return;
        reviewed = data;
        forms.replaceChildren();
        for (const [key,model] of Object.entries(data.review.forms)) {
          const card = btn("", () => {
            sequence++;
            selected = key;
            ion.value = "";
            for (const button of forms.children) button.setAttribute("aria-pressed", String(button === card));
            status.replaceChildren();
            refresh();
          },"wp-form");
          const image = node("img");
          image.src = data.images[key];
          image.alt = model.smiles;
          const sign = model.delta_h > 0 ? "+" : "";
          card.append(image,node("strong",title(key)),
            node("span",formula(model.formula) + " · " + charge(model.charge_e)),
            node("small",model.supplied ? "As supplied" : sign + model.delta_h + " H · local form"));
          card.setAttribute("aria-pressed","false");
          forms.append(card);
        }
        refresh();
      } catch(e) { if (formSequence === id) forms.replaceChildren(failure(e)); }
    }
    edit.oninput = (e) => {
      if (e.target === file) return;
      sequence++;
      status.replaceChildren();
      if ([smiles,seed,source].includes(e.target)) clearForms();
      refresh();
    };
    source.onchange = () => {
      clearForms();
      if (smiles.disabled) inspect();
      else smiles.focus();
    };
    file.onchange = async () => {
      const chosen = file.files[0];
      if (!chosen) return;
      file.value = "";
      const id = ++sequence;
      try {
        if (chosen.size > 4096) throw Error("Choose a water protocol JSON under 4 KiB.");
        const reply = await api("water-protocol",{text:await chosen.text()});
        if (!edit.isConnected || id !== sequence) return;
        const v=reply.settings;
        name.value=v.name;
        ph.value=v.reference_ph ?? "";
        prep.value=v.pre_optimize || "";
        ff.value=v.force_field;
        charges.value=v.charges;
        shape.value=v.box_shape;
        density.value=v.density_g_cm3;
        concentration.value=v.concentration_mol_L;
        salt.value=v.nacl_pairs;
        clearForms();
        if (smiles.disabled || smiles.value.trim()) await inspect();
        if (edit.isConnected) status.textContent="Protocol loaded. Select a form and counterion again. Dynamics settings are unchanged.";
      } catch(e) { if (id === sequence) status.replaceChildren(failure(e)); }
    };
    edit.onsubmit = async (e) => {
      e.preventDefault();
      if (!reviewed || !selected || busy) return;
      const id = ++sequence;
      const request = {
        source:input(),review_id:reviewed.review_id,form:selected,counterion:ion.value || null,
        options:options(),engine:engine.value,temperature:temp.valueAsNumber,
        duration:duration.valueAsNumber,pressure:pressure.disabled ? null : pressure.valueAsNumber,
      };
      review.disabled = true;
      status.textContent = "Checking the selected form and box…";
      try {
        const plan = await api("review-solution",request);
        if (!edit.isConnected || id !== sequence) return;
        const s = plan.settings;
        const view = node("div","","wp-grid wp-review");
        const model = node("section","","prep-scene");
        const panel = node("section");
        const back = btn("Edit setup",() => {
          root.replaceChildren(edit);
          $("modalTitle").textContent="Molecular preparation";
          $("modal").scrollTop=0;
          review.focus({preventScroll:true});
        });
        model.append(node("h3","Starting solute · nm"),
          node("small","Solvent and ions are packed at run time."),btn("Save XYZ",()=>download("solute-nm.xyz",asXYZ(plan.geometry))));
        panel.append(node("h3",plan.identity.title));
        evidence(panel,plan.identity);
        panel.append(fold("Python request",plan.code),node("p",s.engine + " · " + s.temperature + " K · " + s.duration +
          " ps · " + (s.pressure ? "NPT at " + s.pressure + " bar" : "NVT") + " · seed " + s.seed + " · " +
          (s.pre_optimize || "No pre-optimization") + ". Check the packed-box minimization status in Results."));
        offerRun(panel,plan,null,plan.identity.title,s);
        view.append(model,panel);
        root.replaceChildren(back,view);
        $("modalTitle").textContent = "Review water system";
        $("modal").scrollTop=0;
        back.focus({preventScroll:true});
        Explorer.show(model,plan.geometry,false,"Ball & stick");
      } catch(err) { if (id === sequence) status.replaceChildren(failure(err)); }
      finally {
        if (id === sequence) {
          review.disabled = false;
          if (!edit.isConnected) status.replaceChildren();
        }
      }
    };
    if (parent) inspect();
    else clearForms();
  }
  return {open,evidence};
})();
