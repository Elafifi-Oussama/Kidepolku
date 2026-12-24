"use strict";

// One read-only structural view per saved protein block. Never infer stability from a score.
const ProteinStability = (() => {
  const number = (x, digits = 4) => Number(x.toFixed(digits)).toString();
  const csv = (rows) => rows.map((row) => row.join(",")).join("\r\n") + "\r\n";
  function exportsFor(r) {
    const buttons = node("div", "", "analysis-actions");
    buttons.append(
      btn("Residues CSV", () =>
        download(
          "protein-residues.csv",
          csv([
            [
              "residue",
              "ca_serial",
              "ca_rmsf_nm",
              "helix_frames",
              "extended_frames",
              "other_frames",
            ],
            ...r.labels.map((label, j) => [
              label,
              r.ca_ids[j],
              r.ca_rmsf_nm[j],
              ...["H", "E", "C"].map((c) => r.dssp.filter((row) => row[j] === c).length),
            ]),
          ]),
        ),
      ),
      btn("Frames CSV", () =>
        download(
          "protein-frames.csv",
          csv([
            [
              "step",
              "time_ps",
              "rg_nm",
              "backbone_hbonds",
              ...r.labels.map((v) => "dssp_" + v),
            ],
            ...r.steps.map((step, i) => [
              step,
              r.times_ps[i],
              r.gyration.values[i],
              r.backbone.counts[i],
              ...r.dssp[i],
            ]),
          ]),
        ),
      ),
      btn("Stability JSON", () => download("protein-stability.json", r)),
    );
    return buttons;
  }

  function profile(panel, r) {
    const max = r.ca_rmsf_nm.indexOf(Math.max(...r.ca_rmsf_nm));
    const graph = StudioAnalysis.plot(
      {
        title: "Cα RMSF",
        unit: "nm",
        values: r.ca_rmsf_nm,
        atom_ids: r.residue_numbers,
        residue_labels: r.labels,
      },
      true,
    );
    const slider = graph.querySelector("input");
    slider.value = max;
    slider.oninput();
    const jump = btn("Largest fluctuation", () => {
      slider.value = max;
      slider.oninput();
      slider.focus();
    });
    const details = node("div", "", "chain-inspect");
    details.append(node("strong", "Cα fluctuation · nm"), jump);
    panel.append(details, graph, node("small", r.provenance.rmsf));
  }

  function size(panel, r) {
    const g = r.gyration;
    panel.append(
      node("strong", "Radius of gyration · nm"),
      StudioAnalysis.plot(
        { ...r, title: "Radius of gyration", unit: "nm", values: g.values },
        false,
      ),
      node("small", r.provenance.gyration),
      facts([
        ["First half", number(g.first_mean, 5) + " nm"],
        ["Second half", number(g.second_mean, 5) + " nm"],
        ["Corrected SEM", g.sem === null ? "Withheld" : fmt(g.sem) + " nm"],
      ]),
    );
    if (g.warnings.length) panel.append(node("p", g.warnings.join(" "), "stability-flag"));
  }

  function backbone(panel, r, field, choice) {
    const { counts, pairs } = r.backbone;
    const graph = StudioAnalysis.plot(
      { ...r, title: "Backbone hydrogen bonds", unit: "triples", values: counts },
      false,
    );
    panel.append(
      node("strong", "Backbone hydrogen bonds per frame"),
      graph,
      node("small", "N–O < 0.35 nm · N–H–O > 150° · same and adjacent residues excluded."),
    );
    if (!pairs.length) {
      panel.append(node("p", "No backbone triples met both cutoffs in this window."));
      return;
    }
    const picker = choice(
      Object.fromEntries(pairs.map((p, i) => [i, p.names.join(" → ")])),
    );
    const detail = node("output");
    const cursor = graph.querySelector("input");
    const track = node("div", "", "chain-events");
    function refresh() {
      const p = pairs[picker.selectedIndex];
      const active = p.present_frames.includes(cursor.valueAsNumber);
      detail.textContent =
        (active ? "Present" : "Absent") +
        " at step " +
        r.steps[cursor.valueAsNumber] +
        " · " +
        p.present_frames.length +
        " / " +
        r.frames +
        " frames (" +
        number(p.occupancy * 100, 1) +
        "%)";
    }
    picker.onchange = () => {
      const active = new Set(pairs[picker.selectedIndex].present_frames);
      track.replaceChildren(
        ...r.steps.map((step, i) => {
          const bar = node("span", "", active.has(i) ? "present" : "");
          bar.title = "Step " + step + (active.has(i) ? " · present" : " · absent");
          return bar;
        }),
      );
      refresh();
    };
    cursor.addEventListener("input", refresh);
    graph.querySelector("svg").addEventListener("click", refresh);
    panel.append(
      field("Backbone triple", picker),
      track,
      detail,
      node(
        "small",
        "Teal marks sampled frames with this N–H···O geometry. Move the time slider to inspect a frame.",
      ),
    );
    picker.onchange();
  }

  function render(area, r, field, choice, stats, previous) {
    const g = r.gyration;
    const mean = r.backbone.counts.reduce((sum, n) => sum + n, 0) / r.frames;
    const bar = node("div", "", "stability-row");
    const picker = choice({
      rmsf: "Cα fluctuations · RMSF",
      size: "Radius of gyration",
      bonds: "Backbone hydrogen bonds",
      dssp: "Secondary structure · DSSP",
    });
    if (previous) picker.value = previous;
    bar.append(
      field("Structural measurement", picker),
      node(
        "small",
        r.frames +
          " samples · " +
          fmt(r.times_ps[0]) +
          " – " +
          fmt(r.times_ps.at(-1)) +
          " ps",
      ),
    );
    const panel = node("div", "", "chain-chart");
    area.replaceChildren(
      stats([
        [
          "Peak Cα RMSF",
          number(Math.max(...r.ca_rmsf_nm)) + " nm",
          r.labels[r.ca_rmsf_nm.indexOf(Math.max(...r.ca_rmsf_nm))],
        ],
        ["Mean radius", number(g.mean) + " nm", "Mass-weighted Rg"],
        ["Backbone H bonds", number(mean, 2), "Mean count per frame"],
      ]),
      node("p", r.limits, "stability-status"),
      bar,
      panel,
      exportsFor(r),
      fold("Structural methods and file hashes", JSON.stringify(r.provenance, null, 2)),
    );
    picker.onchange = () => {
      panel.replaceChildren();
      if (picker.value === "rmsf") profile(panel, r);
      if (picker.value === "size") size(panel, r);
      if (picker.value === "bonds") backbone(panel, r, field, choice);
      if (picker.value === "dssp") {
        panel.append(node("strong", "Secondary structure · simplified DSSP"));
        StudioProtein.show(
          panel,
          { ...r, metric: "secondary", codes: r.dssp },
          StudioAnalysis.stat,
          node("div", "", "analysis-stats"),
          StudioAnalysis.plot,
        );
      }
    };
    picker.onchange();
  }

  function mount(parent, data, { recorded, field, choice, stats, measurements, previous }) {
    const tabs = node("div", "", "stability-tabs");
    const structure = node("div", "", "chain-structure");
    const npt = btn("NPT measurements", () => show(false));
    const inspect = btn("Protein stability", () => show(true));
    tabs.append(npt, inspect);
    let loaded = false;
    async function show(active) {
      npt.setAttribute("aria-pressed", String(!active));
      inspect.setAttribute("aria-pressed", String(active));
      measurements.hidden = active;
      structure.hidden = !active;
      if (!active || loaded) return;
      loaded = true;
      structure.textContent = "Checking trajectory and computing protein measurements…";
      try {
        const report = recorded
          ? data.structure
          : await api("protein-water", { action: "protein-stability", key: data.key });
        if (!structure.isConnected) return;
        if (!report || report.provenance.dcd_sha256[0] !== data.record.sha256["npt.dcd"])
          throw new Error("Structural data unavailable for this trajectory.");
        render(structure, report, field, choice, stats, previous);
      } catch (error) {
        loaded = false;
        structure.replaceChildren(failure(error));
      }
    }
    parent.append(tabs, measurements, structure);
    show(Boolean(previous));
  }
  return { mount };
})();
