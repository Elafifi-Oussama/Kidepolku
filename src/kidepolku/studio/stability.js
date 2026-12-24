"use strict";

// Keep the two ensembles separate in the plots, tables and exports.
const StudioStability = (() => {
  const names = {
    temperature: "Temperature",
    pressure: "Pressure",
    potential_energy: "Potential energy",
    protein_rmsd: "Protein Cα RMSD",
    ligand_rmsd: "Ligand RMSD",
  };
  const decimal = (x, d = 3) =>
    Number(x.toFixed(d)).toLocaleString("en-US", { maximumFractionDigits: d });
  function select(label, entries) {
    const s = node("select");
    s.setAttribute("aria-label", label);
    for (const [key, name] of entries) s.add(new Option(name, key));
    return s;
  }
  function csv(s) {
    const keys = Object.keys(s.metrics);
    return (
      [
        ["time_ps", ...keys.map((k) => k + "_" + s.metrics[k].unit)].join(","),
        ...s.times_ps.map((t, i) =>
          [t, ...keys.map((k) => s.metrics[k].values[i])].join(","),
        ),
      ].join("\r\n") + "\r\n"
    );
  }
  function pairs(list, h) {
    const area = node("div", "", "stability-pairs");
    area.append(
      node(
        "small",
        h
          ? "Explicit N/O–H to N/O · distance 0.20 to <0.35 nm · angle >150°. Check acceptor chemistry."
          : "Protein and ligand heavy atoms within 0.40 nm. Each row represents one pair.",
      ),
    );
    if (!list.length) area.append(node("p", "No matching sites in these frames."));
    for (const hit of list) {
      const row = node("div");
      const meter = node("meter");
      meter.value = hit.occupancy;
      meter.setAttribute("aria-label", "Fraction of saved samples");
      row.append(
        node("strong", hit.sites.join(" → ")),
        meter,
        node("span", decimal(hit.occupancy * 100, 1) + "%"),
        node("small", hit.frames.length + " samples · longest run " + hit.longest_samples),
      );
      area.append(row);
    }
    return area;
  }
  function render(area, result, recorded) {
    const { report, record } = result;
    const steps = report.stages;
    const buttons = node("div", "", "stability-tabs");
    const content = node("div");
    const notice = node("div", report.limits, "complex-limit");
    const caption = node(
      "small",
      (recorded ? "Recorded BRD4 · JQ1" : "Local · " + result.folder) +
        " · pose " +
        record.review.pose +
        " · " +
        record.system.sites.toLocaleString("en-US") +
        " sites · " +
        record.timestep_fs +
        " fs step",
    );
    const details = fold(
      "Methods and file hashes",
      JSON.stringify({ ...report, stages: undefined, record }, null, 2),
    );
    let selectedMetric = "temperature";
    function switchTo(s) {
      Array.from(buttons.children).forEach((el, i) =>
        el.setAttribute("aria-pressed", s === steps[i]),
      );
      const reading = node("div", "", "stability-reading");
      const picker = select("Stability measurement", [
        ...Object.keys(s.metrics).map((k) => [k, names[k]]),
        ["rmsf", "Cα fluctuations · RMSF"],
        ["contacts", "Contact persistence"],
        ["hydrogen", "Hydrogen bond geometry"],
      ]);
      picker.value = selectedMetric;
      const ctl = node("div", "", "stability-row");
      ctl.append(
        picker,
        node(
          "small",
          decimal(s.times_ps[0]) +
            " – " +
            decimal(s.times_ps.at(-1)) +
            " ps · " +
            s.frames +
            " samples",
        ),
      );
      const card = node("div", "", "stability-stats");
      for (const [key, title] of [
        ["temperature", "Mean temperature"],
        ["pressure", "Mean pressure"],
        ["ligand_rmsd", "Final ligand RMSD"],
      ]) {
        const m = s.metrics[key],
          cell = node("div");
        const val = m ? (key === "ligand_rmsd" ? m.values.at(-1) : m.mean) : null;
        cell.append(
          node("small", title),
          node(
            "strong",
            m ? decimal(val, key === "ligand_rmsd" ? 4 : 2) + " " + m.unit : "Not recorded",
          ),
        );
        if (m?.target != null)
          cell.append(node("small", "Target " + m.target + " " + m.unit));
        card.append(cell);
      }
      function change() {
        selectedMetric = picker.value;
        const k = selectedMetric;
        reading.replaceChildren();
        if (k === "hydrogen" || k === "contacts") {
          reading.append(
            pairs(k === "hydrogen" ? s.hydrogen_geometry : s.contacts, k === "hydrogen"),
            node(
              "small",
              "Fractions refer to the displayed samples only. Consecutive observations cannot establish lifetimes.",
            ),
          );
          return;
        }
        if (k === "rmsf") {
          const fig = StudioAnalysis.plot(
            {
              title: "Cα RMSF",
              unit: "nm",
              atom_ids: s.rmsf.map((a) => a.serial),
              values: s.rmsf.map((a) => a.nm),
            },
            true,
          );
          const range = fig.querySelector("input");
          const update = () => {
            const r = s.rmsf[+range.value];
            fig.querySelector("output").textContent =
              r.site + " · " + decimal(r.nm, 5) + " nm";
            range.setAttribute("aria-valuetext", fig.querySelector("output").textContent);
          };
          range.addEventListener("input", update);
          fig.addEventListener("click", update);
          update();
          reading.append(
            fig,
            node(
              "small",
              "System PDB numbering · all Cα sites fitted to the first frame of this phase. Fluctuations use the mean position.",
            ),
          );
          return;
        }
        const m = s.metrics[k];
        const chart = StudioAnalysis.plot(
          {
            ...m,
            title: names[k],
            times_ps: s.times_ps,
            steps: s.times_ps.map((t) => Math.round((t * 1000) / record.timestep_fs)),
          },
          false,
        );
        const summary = node("div", "", "stability-summary");
        const val = (x) => decimal(x, 5) + " " + m.unit;
        summary.append(
          node("span", "First half · " + val(m.first_mean)),
          node("span", "Second half · " + val(m.second_mean)),
          node(
            "strong",
            m.sem === null ? "Uncertainty withheld" : "Corrected SEM · " + val(m.sem),
          ),
        );
        const result = node("div", "", "stability-metric");
        const notes = node("div", "", "stability-notes");
        notes.append(node("strong", names[k] + " · " + m.unit), summary);
        result.append(chart, notes);
        reading.append(result);
        if (k.endsWith("rmsd")) reading.append(node("small", report.fit));
        if (m.warnings.length)
          notes.append(node("p", m.warnings.join(" "), "stability-flag"));
        else
          notes.append(
            node(
              "small",
              "No flag for this measurement. A quiet window cannot prove equilibration.",
            ),
          );
      }
      picker.onchange = change;
      const exports = node("div", "", "analysis-actions");
      exports.append(
        btn(s.ensemble + " CSV", () => download(s.ensemble + "-samples.csv", csv(s))),
        btn("Stability JSON", () => download("stability.json", result)),
      );
      const drifting = Object.keys(s.metrics).filter((k) => s.metrics[k].drift);
      const short = s.frames < 100;
      const status = node(
        "p",
        drifting.length
          ? "Possible drift in " +
              drifting.map((k) => names[k]).join(", ") +
              ". Compare the two halves before interpreting the means."
          : short
            ? "Fewer than 100 samples. This window is too short to estimate uncertainty."
            : "Review the warnings for each measurement. These checks cannot establish equilibrium.",
        "stability-status",
      );
      content.replaceChildren(card, status, ctl, reading, exports);
      change();
    }
    for (const s of steps)
      buttons.append(
        btn(
          s.ensemble + (s.ensemble === "NVT" ? " · fixed volume" : " · pressure control"),
          () => switchTo(s),
          "light",
        ),
      );
    const warning =
      record.minimization.status === "constrained_cap_observed"
        ? " A parent minimization pass hit the iteration limit."
        : " Parent minimization convergence is unverified.";
    notice.textContent += warning;
    area.replaceChildren(caption, buttons, content, notice, details);
    switchTo(steps.at(-1));
  }

  async function open(panel, current, selected = "", back = null) {
    const root = node("div", "", "stability");
    panel.replaceChildren(root);
    for (const scroll of [$("modal"), $("specialty")]) scroll.scrollTop = 0;
    const live = () => root.isConnected && current();
    const header = node("div", "", "stability-row");
    if (back) header.append(btn("Back to motion", back));
    header.append(node("h2", "Equilibration & stability"));
    const sources = node("div", "", "stability-row");
    const report = node("section");
    const message = node("div");
    message.setAttribute("role", "status");
    root.append(header, sources, message, report);
    message.textContent = "Opening the measurements…";
    try {
      const history = demo ? [] : (await api("stability", { action: "list" })).runs;
      if (!live()) return;
      const source = select("Complex run", [
        ["example", "BRD4 · recorded NVT + NPT"],
        ["startup", "BRD4 · recorded startup"],
        ...history.map((r) => [r.key, "Pose " + r.pose + " · " + r.folder]),
      ]);
      if (selected) source.value = selected;
      const prepare = btn("Review equilibration", review, "primary");
      sources.append(source, prepare);
      let revision = 0;
      async function display() {
        const id = ++revision,
          key = source.value;
        const recorded = key === "example" || key === "startup";
        prepare.hidden = true;
        report.replaceChildren();
        message.textContent = "Reading the trajectory and checking file hashes…";
        try {
          const data = recorded
            ? (demo ? demo.stability : await api("stability", { action: "example" }))[key]
            : await api("stability", { action: "analyze", key });
          if (!live() || id !== revision) return;
          message.textContent = "";
          render(report, data, recorded);
          prepare.hidden = recorded || !!data.record.equilibration;
        } catch (e) {
          if (live() && id === revision) message.replaceChildren(failure(e));
        }
      }
      async function review() {
        const key = source.value,
          id = ++revision;
        prepare.disabled = true;
        try {
          const { plan, review_id } = await api("stability", { action: "review", key });
          if (!live() || id !== revision) return;
          const ok = node("input");
          ok.type = "checkbox";
          const label = node("label", "", "analysis-check");
          label.append(
            ok,
            node("span", "I approve the additional simulation from this saved state."),
          );
          const launch = btn(
            "Run NVT + NPT",
            async () => {
              if (!ok.checked || launch.disabled || !live() || id !== revision) return;
              prepare.disabled = source.disabled = ok.disabled = launch.disabled = true;
              message.textContent =
                "Running locally on CPU. Keep this view open. This can take several minutes.";
              try {
                const next = await api("stability", {
                  action: "run",
                  key,
                  reviewed: true,
                  review_id,
                });
                if (!live()) return;
                source.add(new Option(next.folder, next.key));
                source.value = next.key;
                await display();
              } catch (e) {
                if (live()) message.replaceChildren(failure(e));
              } finally {
                source.disabled = prepare.disabled = false;
              }
            },
            "primary",
          );
          launch.disabled = true;
          ok.onchange = () => (launch.disabled = !ok.checked);
          message.replaceChildren(
            node(
              "p",
              "Keep the final positions and velocities. Run " +
                plan.nvt_steps +
                " NVT steps then " +
                plan.npt_steps +
                " NPT steps at " +
                plan.temperature_K +
                " K with a " +
                plan.pressure_bar +
                " bar target. Sample every " +
                plan.every +
                " fs. Seed " +
                plan.seed +
                ". This does not certify equilibrium.",
            ),
            label,
            launch,
          );
        } catch (e) {
          if (live() && id === revision) message.replaceChildren(failure(e));
        } finally {
          prepare.disabled = false;
        }
      }
      source.onchange = display;
      await display();
    } catch (e) {
      if (live()) message.replaceChildren(failure(e));
    }
  }
  return { open };
})();
