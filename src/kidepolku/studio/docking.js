"use strict";

// Present a single local run. A saved preview never submits a search.
const StudioDocking = (() => {
  function show(panel, result, current, expanded = false) {
    const { record, reference } = result;
    const search = record.search;
    const control = !!reference;
    const strip = node("div", "", "dock-strip");
    const rows = [
      "rank,score_kcal_per_mol,crystal_rmsd_nm",
      ...record.poses.map((p) => [p.rank, p.score_kcal_per_mol, p.rmsd_nm ?? ""].join(",")),
    ];
    const state = {
      expanded,
      strip,
      reference,
      overlay: false,
      title: control
        ? "BRD4 · JQ1 redocking"
        : "BRD4 · " + record.review.ligand.model.formula,
      legend:
        (demo ? "Recorded · " : "") +
        "Vina " +
        record.versions.vina +
        " · seed " +
        search.seed +
        " · exhaustiveness " +
        search.exhaustiveness +
        " · " +
        (control
          ? "Heavy-atom RMSD to 3MXF, no ligand fit."
          : "No reference RMSD for this ligand."),
      message: control
        ? "Predicted pose in gold · crystal reference in pink when enabled · scores do not measure binding affinity."
        : "Predicted pose · rigid BRD4 · no water or ions.",
      exports: [
        btn("Scores CSV", () => download("scores.csv", rows.join("\r\n") + "\r\n")),
        btn("All poses · PDBQT", () => download("poses.pdbqt", result.pdbqt)),
        btn("Docking JSON", () => download("docking.json", record)),
      ],
    };
    function choose(index) {
      disposeMotion?.();
      disposeMotion = null;
      Array.from(strip.children).forEach((el, i) =>
        el.setAttribute("aria-pressed", i === index),
      );
      const pose = index + 1;
      const saved = demo?.complex;
      if ((!demo && result.key) || saved?.record.review.pose === pose) {
        state.simulate = btn(
          demo ? "View recorded dynamics" : "Simulate pose " + pose,
          () => {
            disposeMotion?.();
            disposeMotion = null;
            StudioComplex.open(
              panel,
              result.key,
              pose,
              current,
              () => choose(index),
              saved,
            );
          },
          "primary simulate-pose",
        );
      } else state.simulate = null;
      StudioPocket.show(panel, result.frames[index], false, state);
    }
    for (const [i, p] of record.poses.entries()) {
      const card = btn("", () => choose(i), "dock-pose");
      card.setAttribute(
        "aria-label",
        "Pose " +
          p.rank +
          " · " +
          p.score_kcal_per_mol.toFixed(3) +
          " kcal/mol" +
          (control ? " · RMSD " + p.rmsd_nm.toFixed(4) + " nm" : ""),
      );
      card.append(
        node("span", "Pose " + p.rank),
        node("strong", p.score_kcal_per_mol.toFixed(3)),
        node("span", "kcal/mol"),
      );
      if (control) card.append(node("span", p.rmsd_nm.toFixed(4) + " nm", "dock-rmsd"));
      strip.append(card);
    }
    choose(0);
  }
  function open(inputs, panel, current, field, choice, input, check, prepared) {
    const select = choice({ jq1: "JQ1 · CCD +1" });
    if (prepared) {
      select.add(
        new Option(prepared.provenance.model.formula + " · prepared", prepared.docking_key),
      );
      select.value = prepared.docking_key;
    }
    const seed = input("number", "42");
    seed.min = 1;
    seed.max = 2147483647;
    seed.step = 1;
    const effort = choice({ 1: "1 · quick check", 4: "4", 8: "8 · default", 16: "16" });
    effort.value = "8";
    const status = node("small");
    status.setAttribute("role", "status");
    const review = btn("Review docking", inspect);
    const settings = () => ({
      ligand: select.value,
      seed: +seed.value,
      exhaustiveness: +effort.value,
    });
    const controls = [seed, select, effort, review];
    inputs.append(
      field("Ligand", select),
      field("Search seed", seed),
      field("Exhaustiveness", effort),
      review,
      status,
      node(
        "small",
        demo
          ? "Recorded example only. Install Studio with the docking extra to run Vina."
          : "To try another compound, choose Prepare ligand · 3D, review a form and select Dock in BRD4.",
      ),
    );
    if (demo) {
      controls.forEach((el) => (el.disabled = true));
      review.hidden = true;
      if (demo.docking) show(panel, demo.docking, current, !panel.closest("#specialty"));
      else panel.textContent = "This preview has no recorded Vina run.";
      return;
    }
    let generation = 0;
    const valid = (id) => current() && generation === id;
    function invalidate() {
      generation++;
      disposeMotion?.();
      disposeMotion = null;
      review.disabled = false;
      review.hidden = false;
      status.textContent = "";
      panel.replaceChildren(
        node("h2", "Dock in the BRD4 pocket"),
        node("small", "Review the ligand, receptor and search settings before running."),
      );
    }
    for (const el of [seed, select, effort]) el.oninput = invalidate;
    async function inspect() {
      invalidate();
      const id = generation;
      review.disabled = true;
      panel.textContent = "Checking BRD4, ligand and Vina dependencies…";
      try {
        const data = await api("docking", { ...settings(), action: "review" });
        if (!valid(id)) return;
        const p = data.plan;
        const details = facts([
          ["Structure", "3MXF · BRD4 chain A · altloc A"],
          ["Receptor", "Rigid · pH 7 · rebuild Lys141 · remove JQ1, solvent and ions"],
          [
            "Ligand",
            p.control
              ? "JQ1 · CCD +1 · independent 3D conformer"
              : p.ligand.model.formula + " · " + p.ligand.form,
          ],
          ["Box centre", p.center_nm.join(", ") + " nm"],
          ["Cube side", p.side_nm + " nm · defined by the deposited site"],
          [
            "Search",
            "Seed " +
              data.seed +
              " · exhaustiveness " +
              data.exhaustiveness +
              " · up to 5 poses",
          ],
        ]);
        review.hidden = true;
        const ok = input("checkbox");
        const run = btn(
          "Run Vina",
          async () => {
            if (!ok.checked || !valid(id) || run.disabled) return;
            controls.forEach((el) => (el.disabled = true));
            run.disabled = ok.disabled = true;
            status.textContent = "Running locally on one CPU. Keep this panel open.";
            try {
              const result = await api("docking", {
                ...settings(),
                action: "run",
                review_id: data.review_id,
                reviewed: true,
              });
              if (!valid(id)) return;
              status.textContent = "Saved in the Studio output folder · " + result.folder;
              show(panel, result, () => valid(id));
              review.hidden = false;
            } catch (e) {
              if (!valid(id)) return;
              status.replaceChildren(failure(e));
              ok.disabled = false;
              ok.checked = false;
            } finally {
              if (valid(id)) controls.forEach((el) => (el.disabled = false));
            }
          },
          "primary",
        );
        run.disabled = true;
        ok.onchange = () => (run.disabled = !ok.checked);
        panel.replaceChildren(
          node("h2", p.control ? "Redock JQ1 in BRD4" : "Dock a prepared ligand in BRD4"),
          details,
          node("small", p.limits),
          fold("Preparation details", JSON.stringify(p, null, 2)),
          check(
            "I approve this ligand, the receptor changes and the known search site.",
            ok,
          ),
          run,
        );
      } catch (e) {
        if (!valid(id)) return;
        panel.replaceChildren(failure(e));
        review.disabled = false;
      }
    }
    inspect();
  }
  return { open };
})();
