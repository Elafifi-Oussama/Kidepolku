"use strict";

// Keep the deposited, selected and modelled atom sets visually distinct.
const StudioPreparation = (() => {
  function resetViewer() {
    disposeMotion?.();
    disposeMotion = null;
  }
  function residueView(panel, model, choice) {
    const p = model.provenance;
    const tools = node("div", "", "protein-pick");
    const residue = choice(
      Object.fromEntries(Object.keys(model.groups).map((k) => [k, k])),
    );
    residue.setAttribute("aria-label", "Inspect residue");
    const rebuilt = p.added_heavy_atoms.map((k) => k.slice(0, k.lastIndexOf(":")));
    const featured = [...new Set([...rebuilt, ...Object.keys(p.variants)])];
    if (featured.length) residue.value = featured[0];
    const state = node("div", "", "explorer-modes");
    const scene = node("div", "", "prep-scene");
    const caption = node("small");
    let prepared = true;
    function draw() {
      resetViewer();
      scene.replaceChildren();
      const sites = model.groups[residue.value].filter((a) => prepared || a.deposited);
      const heavy = sites.filter((a) => a.element !== "H");
      const changes = heavy.filter((a) => !a.deposited);
      const index = new Map(sites.map((a, i) => [a.serial, i + 1]));
      const bonds = model.bonds
        .filter(([i, j]) => index.has(i) && index.has(j))
        .map(([i, j]) => [index.get(i), index.get(j)]);
      for (const b of state.children)
        b.setAttribute("aria-pressed", prepared === (b.dataset.state === "Prepared"));
      const variant = p.templates[residue.value];
      caption.textContent =
        sites.length +
        " atoms · " +
        heavy.length +
        " heavy · " +
        (sites.length - heavy.length) +
        " H" +
        (changes.length ? " · Modelled " + changes.map((a) => a.name).join(", ") : "") +
        (prepared ? " · Amber template " + variant : " · Original heavy sites");
      Explorer.show(
        scene,
        {
          points: sites.map((a) => a.xyz),
          symbols: sites.map((a) => a.element),
          rebuilt: sites.flatMap((a, i) => (changes.includes(a) ? [i] : [])),
          bonds,
          names: sites.map(
            (a) => a.name + " · " + (a.deposited ? "deposited" : "modelled"),
          ),
        },
        false,
        "Ball & stick",
      );
    }
    residue.onchange = draw;
    for (const text of ["Deposited", "Prepared"]) {
      const b = btn(text, () => {
        prepared = text === "Prepared";
        draw();
      });
      b.dataset.state = text;
      state.append(b);
    }
    tools.append(residue, state);
    panel.append(tools, caption, scene);
    draw();
  }

  function result(panel, model, choice, inWater) {
    const p = model.provenance;
    const header = node("div", "", "analysis-heading");
    header.append(
      node("h2", "Prepared protein"),
      node(
        "small",
        (demo ? "Recorded · " : "") + "pH " + p.pH + " · " + p.atoms + " atoms",
      ),
    );
    const stats = node("div", "", "prep-stats");
    for (const [name, value] of [
      ["Heavy sites added", p.added_heavy_atoms.length],
      ["Hydrogens added", p.hydrogens_added],
      ["Amber charge", (p.charge_e > 0 ? "+" : "") + p.charge_e + " e"],
    ]) {
      const cell = node("div");
      cell.append(node("small", name), node("strong", value));
      stats.append(cell);
    }
    panel.replaceChildren(header, stats);
    const variants = Object.entries(p.variants)
      .map(([id, v]) => id + " → " + v)
      .join(" · ");
    panel.append(node("small", variants || "No explicit variant returned by Modeller."));
    residueView(panel, model, choice);
    const controls = node("div", "", "analysis-actions");
    controls.append(
      btn("Save protein PDB", () => download("protein.pdb", model.pdb)),
      btn("Preparation JSON", () => download("preparation.json", p)),
    );
    if (model.model && !demo)
      controls.prepend(btn("Simulate in water", () => inWater(model), "primary"));
    panel.append(
      controls,
      node(
        "small",
        "Only the chosen residue is shown. The saved PDB contains the entire isolated chain. " +
          p.protonation,
      ),
      fold("Changes, model choices and hashes", JSON.stringify(p, null, 2)),
    );
  }

  function open(inputs, panel, current, field, choice, input, check, encoded, inWater) {
    const select = choice(
      demo ? { "3MXF": "BRD4 · 3MXF" } : { "3MXF": "BRD4 · 3MXF", pdb: "My PDB file" },
    );
    const file = input("file");
    const fileLabel = field("Protein PDB", file);
    const label = choice({});
    const alt = field("Altloc across this model", label);
    const ph = demo ? choice({ 6: "6", 7: "7", 8: "8" }) : input("number", "7");
    ph.value = "7";
    ph.min = "6";
    ph.max = "8";
    const seed = input("number", "42");
    seed.min = 1;
    seed.max = 2147483647;
    seed.step = 1;
    seed.disabled = !!demo;
    const approve = input("checkbox"),
      repair = input("checkbox");
    const repairLabel = check("Rebuild the listed missing heavy atoms.", repair);
    const button = btn(demo ? "View recorded model" : "Prepare protein", build, "primary");
    const inspect = btn("Review changes", review);
    const consent = node("div", "", "prep-consent");
    consent.append(
      check("I reviewed the chain, exclusions, occupancies and termini.", approve),
      repairLabel,
      button,
    );
    inputs.append(
      field("Structure", select),
      fileLabel,
      alt,
      field("Target pH", ph),
      field("Preparation seed", seed),
      inspect,
      consent,
      node(
        "small",
        demo
          ? "Recorded models at pH 6, 7 and 8. Install Studio with OpenMM to prepare your own file."
          : "Local OpenMM · Amber ff14SB. This makes an isolated protein and removes all heterogens.",
      ),
    );
    let id = 0,
      raw,
      plan;
    const valid = (n) => current() && n === id;
    const apiCall = (request) =>
      api("prepare-protein", {
        ...request,
        source: select.value,
        ...(select.value === "pdb" ? { file: raw } : {}),
      });
    function invalidate() {
      resetViewer();
      plan = null;
      consent.hidden = true;
      inspect.hidden = false;
      approve.checked = repair.checked = false;
      panel.replaceChildren(
        node("h2", "Review before building"),
        node("small", "Check the settings and select Review changes."),
      );
      return ++id;
    }
    // A settings edit invalidates consent, but cannot supersede a pending file read.
    let fileVersion = 0;
    async function configure() {
      invalidate();
      const loading = ++fileVersion;
      const sameFile = () => current() && loading === fileVersion;
      const local = select.value === "pdb";
      fileLabel.hidden = !local;
      inspect.disabled = true;
      alt.hidden = true;
      raw = null;
      label.replaceChildren();
      try {
        if (local) {
          const f = file.files[0];
          if (!f) {
            panel.textContent =
              "Open a single-chain PDB with heavy atoms and no existing protein hydrogens.";
            return;
          }
          if (f.size > 4194304) throw Error("Select a PDB up to 4 MiB.");
          const data = await encoded(f);
          if (!sameFile()) return;
          raw = data;
        }
        const labels = demo ? ["A"] : (await apiCall({ action: "options" })).labels;
        if (!sameFile()) return;
        if (labels.length) {
          if (local) label.add(new Option("Choose a label", ""));
          for (const l of labels) label.add(new Option(l, l));
          alt.hidden = false;
        }
        inspect.disabled = false;
        if (!local) await review();
      } catch (e) {
        if (sameFile()) panel.replaceChildren(failure(e));
      }
    }
    const settings = () => ({
      pH: +ph.value,
      seed: seed.valueAsNumber,
      altloc: label.value || null,
    });
    async function review() {
      const n = invalidate();
      panel.textContent = "Checking atoms and protein templates…";
      try {
        const r = demo
          ? demo.preparation[ph.value].plan
          : await apiCall({ action: "review", ...settings() });
        if (!valid(n)) return;
        plan = r;
        const p = plan.review;
        const missing = p.missing_atoms;
        const excluded = Object.entries(p.heterogen_atoms_excluded)
          .map(([name, count]) => name + " × " + count)
          .join(", ");
        const heading = node("div", "", "analysis-heading");
        heading.append(
          node("h2", "Review protein changes"),
          node("small", "pH " + plan.pH + " · seed " + plan.seed),
        );
        panel.replaceChildren(
          heading,
          node(
            "small",
            "Protein only · chain " +
              p.chain +
              " · " +
              p.residues +
              " residues · " +
              p.heavy_atoms +
              " heavy atoms",
          ),
        );
        const box = node("div", "", "prep-missing");
        box.append(
          node("strong", missing.length + " missing heavy atoms"),
          node("div", missing.join(" · ") || "No heavy atoms to rebuild."),
        );
        panel.append(
          box,
          facts([
            ["Termini", p.first_residue + " → " + p.last_residue + " · free termini"],
            [
              "Sequence",
              p.sequence_matches
                ? "Matches SEQRES"
                : "SEQRES absent. Check the sequence manually.",
            ],
            [
              "Alternate sites",
              p.altloc
                ? "Kept " + p.altloc + " · " + p.alternate_sites_discarded + " discarded"
                : "None",
            ],
            [
              "Partial occupancy",
              Object.keys(p.partial_occupancy).length + " sites treated as present",
            ],
            ["Excluded atoms", excluded || "None"],
            ["Provider", "PDBFixer " + p.pdbfixer + " · OpenMM " + p.openmm],
          ]),
          node(
            "div",
            "All ligand, water and ion records will be excluded. Added atoms are model coordinates. Review the isolated chain before reuse.",
            "error",
          ),
          fold("Site details and source hash", JSON.stringify(p, null, 2)),
        );
        repairLabel.hidden = !missing.length;
        consent.hidden = false;
        inspect.hidden = true;
        button.disabled = true;
      } catch (e) {
        if (valid(n)) panel.replaceChildren(failure(e));
      }
    }
    function ready() {
      button.disabled = !approve.checked || (!repairLabel.hidden && !repair.checked);
    }
    async function build() {
      if (!plan || button.disabled) return;
      const n = ++id;
      consent.hidden = true;
      panel.textContent = "Checking the prepared model…";
      try {
        const model = demo
          ? demo.preparation[ph.value].result
          : await apiCall({
              action: "build",
              ...settings(),
              review_id: plan.review_id,
              reviewed: approve.checked,
              rebuild_missing: repair.checked,
            });
        if (!valid(n)) return;
        result(panel, model, choice, inWater);
        inspect.hidden = false;
      } catch (e) {
        if (valid(n)) {
          panel.replaceChildren(failure(e));
          inspect.hidden = false;
        }
      }
    }
    approve.onchange = repair.onchange = ready;
    select.onchange = file.onchange = configure;
    label.onchange = invalidate;
    ph.oninput = seed.oninput = invalidate;
    configure();
  }
  return { open };
})();
