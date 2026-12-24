"use strict";

// Only a locally reviewed cell can launch a simulation. Recorded examples stay read-only.
const StudioProteinWater = (() => {
  const names = {
    temperature: "Temperature",
    pressure: "Pressure",
    density: "Density",
    ca_rmsd: "Protein Cα RMSD",
    volume: "Box volume",
    potential_energy: "Potential energy",
    kinetic_energy: "Kinetic energy",
    total_energy: "Total energy",
  };
  const decimal = (n, digits = 3) =>
    (Number(n.toFixed(digits)) || 0).toLocaleString("en-US", {
      maximumFractionDigits: digits,
    });
  function csv(m) {
    const keys = Object.keys(m.metrics);
    const rows = [
      ["step", "time_ps", ...keys.map((k) => k + "_" + m.metrics[k].unit)],
      ...m.steps.map((s, i) => [
        s,
        m.times_ps[i],
        ...keys.map((k) => m.metrics[k].values[i]),
      ]),
    ];
    return rows.map((row) => row.join(",")).join("\r\n") + "\r\n";
  }
  function heading(title, tag) {
    const row = node("div", "", "analysis-heading");
    row.append(node("h2", title), node("span", tag));
    return row;
  }
  function stats(list) {
    const cards = node("div", "", "stability-stats");
    for (const [name, value, note] of list) {
      const item = node("div");
      item.append(node("small", name), node("strong", value), node("small", note));
      cards.append(item);
    }
    return cards;
  }
  function inventory(r) {
    const content = node("div", "", "water-inventory");
    content.append(
      stats([
        ["Water molecules", decimal(r.waters), "TIP3P"],
        [
          "Ions",
          r.sodium_ions + " Na⁺ · " + r.chloride_ions + " Cl⁻",
          r.added_pairs === 1 ? "1 added pair" : r.added_pairs + " added pairs",
        ],
        ["Total atoms", decimal(r.total_atoms), decimal(r.side_nm) + " nm cube"],
      ]),
      facts([
        [
          "Protein",
          "Chain " +
            r.chain +
            " · " +
            r.residues +
            " residues · " +
            r.protein_atoms +
            " atoms · pH " +
            r.pH,
        ],
        [
          "Charge",
          r.protein_charge_e + " e protein → " + decimal(r.net_charge_e, 6) + " e cell",
        ],
        [
          "Solvent",
          r.padding_nm +
            " nm padding · " +
            r.target_salt_mol_per_L +
            " mol/L target NaCl + counterions",
        ],
        [
          "Controls",
          r.target_K +
            " K · " +
            r.target_bar +
            " bar · " +
            r.timestep_fs +
            " fs · seed " +
            r.seed,
        ],
        [
          "Warmup",
          r.nvt_steps +
            " NVT steps · " +
            (r.ca_spring_kJ_mol_nm2
              ? r.ca_spring_kJ_mol_nm2 + " kJ/mol/nm² on Cα during minimization and NVT"
              : "No restraints"),
        ],
        [
          "Sampling",
          r.npt_steps + " NPT steps · no restraints · " + r.npt_steps / 5 + " frames",
        ],
      ]),
      node("small", r.protocol),
    );
    return content;
  }

  function result(panel, data, recorded, choice, field) {
    const { measurements: m, review: r, record } = data;
    const displayed = node("section", "", "stability water-run");
    const top = heading(
      recorded ? "BRD4 in water" : "Protein in water",
      recorded ? "Recorded · 3MXF" : "Local · OpenMM",
    );
    const { temperature: t, density: d, ca_rmsd: ca } = m.metrics;
    const summary = stats([
      ["Mean temperature", decimal(t.mean, 2) + " K", "Target " + r.target_K + " K"],
      ["Mean density", decimal(d.mean, 2) + " kg/m³", "NPT observations"],
      ["Final Cα RMSD", decimal(ca.values.at(-1), 5) + " nm", "Minimized reference"],
    ]);
    const picker = choice(names);
    const selector = node("div", "", "stability-row");
    selector.append(
      field("NPT measurement", picker),
      node(
        "small",
        m.steps.length +
          " samples · " +
          decimal(m.times_ps[0]) +
          " – " +
          decimal(m.times_ps.at(-1)) +
          " ps",
      ),
    );
    const reading = node("div", "", "stability-reading");
    function refresh() {
      const key = picker.value;
      const item = m.metrics[key],
        unit = item.unit.replace("^3", "³");
      const graph = StudioAnalysis.plot(
        { ...item, unit, title: names[key], steps: m.steps, times_ps: m.times_ps },
        false,
      );
      const group = node("div", "", "stability-metric");
      const notes = node("div", "", "stability-notes");
      const numbers = node("div", "", "stability-summary");
      const show = (val) => decimal(val, 5) + " " + unit;
      numbers.append(
        node("strong", "Mean · " + show(item.mean)),
        node("span", "First half · " + show(item.first_mean)),
        node("span", "Second half · " + show(item.second_mean)),
        node(
          "strong",
          item.sem === null ? "Uncertainty withheld" : "Corrected SEM · " + show(item.sem),
        ),
      );
      if (item.target !== null)
        numbers.prepend(node("small", "Target · " + show(item.target)));
      notes.append(numbers);
      if (item.warnings.length) {
        const warning = item.warnings
          .join(" ")
          .replace(
            "Too short for g.",
            "Too few observations to estimate time correlation.",
          );
        notes.append(node("p", warning, "stability-flag"));
      }
      group.append(graph, notes);
      reading.replaceChildren(group);
      if (key === "ca_rmsd") reading.append(node("small", m.reference));
    }
    picker.onchange = refresh;
    refresh();
    const actions = node("div", "", "analysis-actions");
    actions.append(
      btn("Export NPT CSV", () => download("protein-npt.csv", csv(m))),
      btn("Run JSON", () => download("protein-water.json", data)),
    );
    const system = node("details");
    system.append(node("summary", "Water box and protocol"), inventory(r));
    const minimum =
      record.minimization.status === "constrained_cap_observed"
        ? "A minimization pass hit its iteration cap."
        : "Minimization convergence was not established.";
    displayed.append(
      top,
      node(
        "small",
        r.residues +
          " residues · " +
          decimal(r.total_atoms) +
          " atoms · " +
          r.nvt_steps +
          " NVT + " +
          r.npt_steps +
          " NPT steps · " +
          r.timestep_fs +
          " fs",
      ),
      summary,
      node("p", minimum + " " + r.limits, "stability-status"),
      selector,
      reading,
    );
    if (m.nvt_final_restraint_kJ_mol !== null)
      displayed.append(
        node(
          "small",
          "Final NVT restraint energy · " +
            decimal(m.nvt_final_restraint_kJ_mol, 5) +
            " kJ/mol. Spring switched off for NPT.",
        ),
      );
    if (!recorded)
      displayed.append(
        node("small", "Saved under the Studio output directory · " + data.folder),
      );
    displayed.append(
      actions,
      system,
      fold("Minimization, settings and file hashes", JSON.stringify(record, null, 2)),
    );
    panel.replaceChildren(displayed);
  }
  function open(inputs, panel, current, field, choice, input, check, model, prepare) {
    const source = choice(
      model
        ? { chain: "My prepared protein", recorded: "BRD4 · recorded run" }
        : { recorded: "BRD4 · recorded run" },
    );
    const ctl = node("div", "", "water-config");
    const prepareButton = btn(
      model ? "Prepare another chain" : "Prepare a protein",
      prepare,
    );
    inputs.append(field("Protein source", source), ctl);
    if (!demo) inputs.append(prepareButton);
    else
      inputs.append(
        node(
          "small",
          "Recorded measurements only. Install Studio with OpenMM to run a reviewed chain.",
        ),
      );
    let version = 0;
    async function configure() {
      ctl.replaceChildren();
      const page = ++version;
      const active = () => current() && version === page;
      if (source.value === "recorded") {
        ctl.append(
          node(
            "small",
            "Isolated chain A · ligand and crystallographic waters removed. Explore the saved temperature, pressure and motion.",
          ),
        );
        panel.textContent = "Opening recorded measurements…";
        try {
          const data = demo
            ? demo.proteinWater
            : await api("protein-water", { action: "example" });
          if (active()) result(panel, data, true, choice, field);
        } catch (e) {
          if (active()) panel.replaceChildren(failure(e));
        }
        return;
      }
      const fields = node("div", "", "water-fields");
      const definitions = [
        ["temperature", "Temperature (K)", 300],
        ["pressure", "Pressure (bar)", 1],
        ["padding", "Padding (nm)", 1],
        ["salt", "NaCl (mol/L)", 0.15],
        ["timestep", "Timestep (fs)", 2],
        ["seed", "Dynamics seed", 84],
        ["nvt_steps", "NVT steps", 25],
        ["npt_steps", "NPT steps", 50],
      ];
      const values = {};
      for (const [key, name, start] of definitions) {
        const el = input("number", start);
        values[key] = el;
        fields.append(field(name, el));
      }
      const restrain = input("checkbox");
      restrain.required = false;
      const spring = input("number", 500);
      const label = field("Cα spring (kJ/mol/nm²)", spring);
      const build = btn("Review water box", review, "primary");
      ctl.append(
        fields,
        check("Restrain Cα during warmup", restrain),
        label,
        build,
        node(
          "small",
          "1–1,000 NVT steps. Choose 25–1,000 NPT steps in multiples of five. Each run uses a new output folder.",
        ),
      );
      let revision = 0;
      function reset() {
        revision++;
        label.hidden = spring.disabled = !restrain.checked;
        build.disabled = false;
        const p = model.provenance;
        panel.replaceChildren(
          heading("Protein in water", "OpenMM · CPU"),
          node(
            "p",
            "Chain " +
              p.review.chain +
              " · " +
              p.review.residues +
              " residues · " +
              p.atoms +
              " protein atoms · pH " +
              p.pH,
          ),
          node(
            "small",
            "Amber ff14SB · TIP3P water · cubic box · sodium and chloride. All other molecules were excluded at preparation.",
          ),
          node(
            "p",
            "Review the actual water and ion counts before approving a local simulation.",
            "prep-missing",
          ),
          fold("Reviewed protein and source hash", JSON.stringify(p, null, 2)),
        );
      }
      ctl.oninput = reset;
      reset();
      async function review() {
        const id = ++revision;
        const valid = () => active() && id === revision;
        build.disabled = true;
        panel.textContent = "Packing TIP3P water and checking the charge…";
        try {
          const parameters = Object.fromEntries(
            Object.entries(values).map(([k, el]) => [k, el.valueAsNumber]),
          );
          if (restrain.checked && !(spring.valueAsNumber > 0))
            throw Error("Enter a positive Cα spring or disable the restraint.");
          const { review: r, review_id } = await api("protein-water", {
            action: "review",
            model: model.model,
            ...parameters,
            spring: restrain.checked ? spring.valueAsNumber : null,
          });
          if (!valid()) return;
          const ok = input("checkbox");
          const launch = btn(
            "Run OpenMM",
            async () => {
              if (!ok.checked || launch.disabled || !valid()) return;
              launch.disabled = true;
              const locked = [
                source,
                prepareButton,
                restrain,
                ...Object.values(values),
                spring,
              ];
              locked.forEach((el) => (el.disabled = true));
              panel.replaceChildren(
                heading("Running OpenMM", "CPU"),
                node(
                  "p",
                  "Minimizing the solvated protein, then running NVT and NPT. Keep this view open. This may take several minutes.",
                ),
                inventory(r),
              );
              try {
                const response = await api("protein-water", {
                  action: "run",
                  review_id,
                  reviewed: true,
                });
                if (valid()) result(panel, response, false, choice, field);
              } catch (e) {
                if (valid()) panel.replaceChildren(failure(e));
              } finally {
                locked.forEach((el) => (el.disabled = false));
                spring.disabled = !restrain.checked;
                build.disabled = false;
              }
            },
            "primary",
          );
          launch.disabled = true;
          ok.onchange = () => (launch.disabled = !ok.checked);
          panel.replaceChildren(
            heading("Review water box", "OpenMM · CPU"),
            inventory(r),
            node("p", r.limits, "complex-limit"),
            check("I reviewed the protein, solvent and dynamics settings.", ok),
            launch,
            fold("Exact inputs and hashes", JSON.stringify(r, null, 2)),
          );
        } catch (e) {
          if (valid()) {
            panel.replaceChildren(failure(e));
            build.disabled = false;
          }
        }
      }
    }
    source.onchange = configure;
    configure();
  }
  return { open };
})();
