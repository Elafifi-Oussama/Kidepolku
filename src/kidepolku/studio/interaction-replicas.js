"use strict";

// Compare one saved-frame fraction per independent startup. Phases stay separate.
const StudioInteractionReplicas = (() => {
  const names = { water_bridge: "Water bridges", ...StudioInteractionMap.names };
  const pct = (x) => +(100 * x).toFixed(2) + "%";
  function chooser(title, rows) {
    const field = node("select");
    field.setAttribute("aria-label", title);
    for (const [id, title] of rows) field.add(new Option(title, id));
    return field;
  }
  function csv(s, replicas) {
    const lines = [
      "ensemble,class,level,residue,serials,seed,hits,frames,occupancy,mean,sem,low95,high95",
    ];
    for (const [kind, c] of Object.entries(s.classes)) {
      for (const [level, rows] of [
        ["overall", [c.overall]],
        ["residue", c.residues],
        ["site", c.sites],
      ]) {
        for (const row of rows)
          replicas.forEach(({ seed }, i) => {
            lines.push(
              [
                s.ensemble,
                kind,
                level,
                row.residue || "",
                row.serials?.join(" ") || "",
                seed,
                row.frames[i].length,
                s.frames,
                row.occupancies[i],
                row.mean,
                row.sem,
                ...(row.interval95 || ["", ""]),
              ].join(","),
            );
          });
      }
    }
    return lines.join("\r\n") + "\r\n";
  }
  function render(area, data) {
    const { replicas, protocol, stages } = data;
    const top = node("div", "", "stability-row");
    const phase = chooser(
      "Replica ensemble",
      stages.map((s, i) => [i, s.ensemble + " · " + s.frames + " frames"]),
    );
    phase.selectedIndex = stages.length - 1;
    const caption = node("small");
    top.append(caption, phase);
    const tabs = node("div", "", "map-kinds");
    const results = node("div");
    const save = node("div", "", "analysis-actions");
    const stage = () => stages[phase.selectedIndex];
    const csvButton = btn("", () =>
      download(stage().ensemble + "-replicas.csv", csv(stage(), replicas)),
    );
    save.append(
      csvButton,
      btn("Replica JSON", () => download("interaction-replicas.json", data)),
    );
    const note = node(
      "p",
      data.limits +
        (replicas.some((r) => r.minimization === "constrained_cap_observed")
          ? " A minimization pass reached its iteration limit."
          : ""),
      "complex-limit",
    );
    area.replaceChildren(
      top,
      tabs,
      results,
      save,
      note,
      fold(
        "Protocol, seeds and file hashes",
        JSON.stringify({ ...data, stages: undefined }, null, 2),
      ),
    );
    let selected = stage().classes.water_bridge.residues.length
      ? "water_bridge"
      : "contact";
    function show(kind) {
      selected = kind;
      for (const b of tabs.children)
        b.setAttribute("aria-pressed", b.dataset.kind === kind);
      const s = stage(),
        group = s.classes[kind];
      results.replaceChildren(node("p", protocol.rules[kind], "map-rule"));
      if (!group.residues.length) {
        results.append(
          node(
            "div",
            "No matches in any replica for this phase. Uncertainty remains unresolved.",
            "map-empty",
          ),
        );
        return;
      }
      const grid = node("div", "", "map-grid replica-grid");
      const side = node("div"),
        main = node("div");
      const header = node("div", "", "map-line");
      header.append(node("strong", "Residue"), node("small", "Mean"));
      const list = node("div", "", "map-residues");
      side.append(
        header,
        list,
        node("small", "Rows include every residue observed in at least one run."),
      );
      grid.append(side, main);
      results.append(grid);
      function choose(row, index) {
        Array.from(list.children).forEach((b, j) =>
          b.setAttribute("aria-pressed", index === j),
        );
        const sites = group.sites.filter((r) => r.residue === row.residue);
        const site = chooser("Replica sites", [
          ["all", index === 0 ? "All matched sites" : "All sites in residue"],
          ...sites.map((r, j) => [j, r.sites.join(" · ")]),
        ]);
        const heading = node("div", "", "map-line");
        heading.append(node("strong", row.residue || "Any residue"), site);
        const detail = node("div");
        main.replaceChildren(heading, detail);
        function update() {
          const r = site.value === "all" ? row : sites[+site.value];
          const numbers = node("div", "", "stability-stats");
          for (const [label, value] of [
            ["Mean occupancy", pct(r.mean)],
            [
              "Between-run SEM",
              r.interval95 ? +(100 * r.sem).toFixed(2) + " pp" : "No spread",
            ],
            [
              "95% t interval",
              r.interval95 ? r.interval95.map(pct).join(" to ") : "Unresolved",
            ],
          ]) {
            const tile = node("div");
            tile.append(node("small", label), node("strong", value));
            numbers.append(tile);
          }
          const summary = node("div", "", "stability-summary");
          summary.append(
            node(
              "strong",
              r.replicas_with_hits + " of " + replicas.length + " runs with hits",
            ),
            node(
              "span",
              "Saved frames · " + s.times_ps[0] + " – " + s.times_ps.at(-1) + " ps",
            ),
          );
          detail.replaceChildren(numbers, summary);
          const readout = node("small", "", "replica-readout");
          readout.setAttribute("aria-live", "polite");
          for (const [j, replica] of replicas.entries()) {
            const line = node("div", "", "replica-line");
            const track = node("div", "", "map-timeline");
            const hits = new Set(r.frames[j]);
            s.times_ps.forEach((time, i) => {
              const tick = node("span", "", hits.has(i) ? "present" : "");
              tick.title =
                "Seed " +
                replica.seed +
                " · frame " +
                i +
                " · " +
                time +
                " ps · " +
                (hits.has(i) ? "match" : "no match");
              tick.onpointerenter = tick.onclick = () => (readout.textContent = tick.title);
              track.append(tick);
            });
            line.append(
              node("strong", "Seed " + replica.seed),
              track,
              node("span", hits.size + " / " + s.frames + " · " + pct(r.occupancies[j])),
            );
            detail.append(line);
          }
          detail.append(
            readout,
            node(
              "p",
              "Teal marks a match. Each run has equal weight, including zero hits. " +
                (kind === "water_bridge"
                  ? "A different water may connect the same solute atoms. "
                  : "") +
                "SEM is in percentage points (pp). " +
                (r.interval95
                  ? "The approximate interval can extend beyond 0–100%."
                  : "Equal fractions cannot establish precision."),
              "map-rule",
            ),
          );
        }
        site.onchange = update;
        update();
      }
      [group.overall, ...group.residues].forEach((row, i) => {
        const b = btn("", () => choose(row, i), "map-residue");
        b.append(node("strong", row.residue || "Any residue"), node("span", pct(row.mean)));
        list.append(b);
      });
      choose(group.residues[0], 1);
    }
    phase.onchange = () => {
      const s = stage();
      csvButton.textContent = s.ensemble + " replica CSV";
      caption.textContent =
        replicas.length +
        " independent starts · pose " +
        protocol.startup.review.pose +
        " · " +
        s.frames +
        " frames per run · " +
        (s.steps[1] - s.steps[0]) * protocol.startup.timestep_fs +
        " fs interval";
      tabs.replaceChildren();
      for (const [kind, title] of Object.entries(names)) {
        const button = btn("", () => show(kind));
        button.dataset.kind = kind;
        button.append(title, node("span", s.classes[kind].residues.length));
        tabs.append(button);
      }
      show(selected);
    };
    phase.onchange();
  }
  async function open(panel, current, kind) {
    const config = {
      "interaction-replicas": {
        title: "Compare replicas",
        source: "Replica source",
        submit: "Compare selected runs",
        example: "replica-example",
        sample: "interactionReplicas",
        action: "compare-interactions",
        display: render,
      },
      "ligand-stability": {
        title: "Ligand stability",
        source: "Ligand motion source",
        submit: "Analyze ligand motion",
        example: "ligand-example",
        sample: "ligandStability",
        action: kind,
        display: StudioLigandStability.render,
      },
      "pocket-dynamics": {
        title: "Pocket dynamics",
        source: "Pocket source",
        submit: "Analyze pocket dynamics",
        example: "pocket-example",
        sample: "pocketDynamics",
        action: kind,
        display: StudioPocketDynamics.render,
      },
    }[kind];
    const minimum = kind === "interaction-replicas" ? 2 : 1;
    const display = config.display;
    function clearMotion() {
      if (minimum === 1) {
        disposeMotion?.();
        disposeMotion = null;
      }
    }
    const root = node("div", "", "stability interaction-map replica-report");
    const heading = node("div", "", "stability-row");
    const source = chooser(config.source, [
      ["example", "BRD4 · JQ1 · recorded replicas"],
      ...(!demo ? [["session", "My session runs"]] : []),
    ]);
    heading.append(node("h2", config.title), source);
    const controls = node("div");
    const body = node("div");
    root.append(heading, controls, body);
    panel.replaceChildren(root);
    let revision = 0;
    const valid = (id) => current() && root.isConnected && revision === id;
    async function load() {
      const id = ++revision;
      clearMotion();
      body.textContent = "Reading recorded measurements…";
      controls.replaceChildren();
      try {
        if (source.value === "example") {
          const sample = demo
            ? demo[config.sample]
            : await api("stability", {
                action: config.example,
              });
          if (valid(id)) display(body, sample);
          return;
        }
        body.textContent = "Checking available runs…";
        const history = await api("stability", { action: "list" });
        if (!valid(id)) return;
        const eligible = history.runs.filter((r) => r.kind !== "extension");
        body.replaceChildren();
        const choices = node("div", "", "replica-choices");
        const submit = btn(
          config.submit,
          async () => {
            clearMotion();
            submit.disabled = true;
            for (const box of choices.querySelectorAll("input")) box.disabled = true;
            const keys = Array.from(choices.querySelectorAll(":checked"), (b) => b.value);
            body.textContent = "Checking protocols and reading saved trajectories…";
            try {
              const data = await api("stability", {
                action: config.action,
                keys,
              });
              if (valid(id)) display(body, data);
            } catch (e) {
              if (valid(id)) body.replaceChildren(failure(e));
            } finally {
              submit.disabled = false;
              for (const box of choices.querySelectorAll("input")) box.disabled = false;
            }
          },
          "primary",
        );
        submit.disabled = true;
        controls.append(
          node(
            "p",
            minimum === 1
              ? "Choose a startup or its NVT + NPT run. Select several matching runs to compare independent seeds. Keep the parent startups for a comparison."
              : "Select at least two startups on the same pose, or their NVT + NPT runs. Use distinct seeds. Keep parent startups in this session. Extensions belong to the same trajectory.",
            "map-rule",
          ),
          choices,
        );
        for (const item of eligible) {
          const label = node("label", "", "analysis-check");
          const input = node("input");
          input.type = "checkbox";
          input.value = item.key;
          input.onchange = () => {
            clearMotion();
            body.replaceChildren();
            submit.disabled = choices.querySelectorAll(":checked").length < minimum;
          };
          label.append(
            input,
            node(
              "span",
              (item.kind === "startup" ? "Startup" : "NVT + NPT") +
                " · pose " +
                item.pose +
                " · seed " +
                item.seed +
                " · " +
                item.folder,
            ),
          );
          choices.append(label);
        }
        if (eligible.length >= minimum) controls.append(submit);
        else
          body.append(
            node(
              "div",
              "Open Dock and simulate. Use Simulate pose on the same pose with different startup seeds, for example 42, 142 and 242.",
              "map-empty",
            ),
          );
      } catch (e) {
        if (valid(id)) body.replaceChildren(failure(e));
      }
    }
    source.onchange = load;
    await load();
  }
  return { open };
})();
