"use strict";

// The server rechecks the graph and seed. Never infer a state from the name.
const StudioLigand = (() => {
  const title = (name) => name[0].toUpperCase() + name.slice(1);
  const composition = (state) =>
    formula(state.formula).replace(/-$/, "⁻").replace(/\+$/, "⁺");
  const charge = (x) => (x > 0 ? "+" : "") + x + " e";
  function heading(text, badge) {
    const header = node("div", "", "analysis-heading");
    header.append(node("h2", text), node("span", badge));
    return header;
  }
  function show(panel, result, back, dock) {
    const p = result.provenance,
      state = p.model,
      r = p.review;
    const scene = node("div", "", "prep-scene");
    const stats = node("div", "", "prep-stats");
    for (const [label, value] of [
      ["Formula", composition(state)],
      ["Formal charge", charge(state.charge_e)],
      ["Atoms", p.atoms + " · " + state.hydrogens + " H"],
    ]) {
      const cell = node("div");
      cell.append(node("small", label), node("strong", value));
      stats.append(cell);
    }
    const actions = node("div", "", "analysis-actions");
    actions.append(
      btn("Save ligand SDF", () => download("ligand.sdf", result.sdf), "primary"),
      btn("Preparation JSON", () => download("preparation.json", p)),
      btn("Review forms", back),
    );
    if (result.docking_key) actions.prepend(btn("Dock in BRD4", () => dock(result)));
    panel.replaceChildren(
      heading(title(p.form), (demo ? "Recorded · " : "") + "ETKDGv3 + MMFF94s"),
      stats,
      scene,
      actions,
      node("small", "One isolated conformer · SDF in Å · no binding prediction."),
      fold("Form, methods and hashes", JSON.stringify(p, null, 2)),
    );
    const geo = result.geometry;
    Explorer.show(
      scene,
      {
        ...geo,
        names: geo.symbols.map(
          (s, i) =>
            s + " #" + (i + 1) + " · formal charge " + charge(p.formal_charges_e[i]),
        ),
        protonSite: r.site,
      },
      false,
      "Ball & stick",
    );
    panel.scrollIntoView({ block: "nearest" });
  }
  function open(inputs, panel, current, field, choice, input, check, initial, dock) {
    const entries = new Map(
      catalog.samples.filter((x) => x.cid !== 962).map((x) => [x.key, x]),
    );
    if (active?.cid && active.cid !== 962) entries.set(active.key, active);
    const select = choice({});
    for (const [key, item] of entries)
      select.add(new Option(item.title + " · CID " + item.cid, key));
    if (!demo) select.add(new Option("My SMILES", "custom"));
    select.value = entries.has(initial) ? initial : "2244";
    const text = input("text");
    text.placeholder = "e.g. CCN";
    text.maxLength = 256;
    text.spellcheck = false;
    const local = field("Isomeric SMILES", text);
    const seed = input("number", "42");
    seed.min = 1;
    seed.max = 2147483647;
    seed.step = 1;
    seed.disabled = !!demo;
    const inspect = btn("Review ligand", review);
    inputs.append(
      field("Ligand source", select),
      local,
      field("Conformer seed", seed),
      inspect,
      node(
        "small",
        demo
          ? "Recorded models · seed 42. Install Studio with RDKit to prepare another ligand."
          : "Uses the source graph. Local SMILES stay in this session. No workspace geometry is edited.",
      ),
      node(
        "small",
        "Choose the protonation state for your study. No pH or pKa prediction.",
      ),
    );
    let revision = 0;
    function invalidate() {
      disposeMotion?.();
      disposeMotion = null;
      local.hidden = select.value !== "custom";
      text.disabled = local.hidden;
      inspect.hidden = false;
      inspect.disabled = false;
      panel.replaceChildren(
        node("h2", "Review ligand"),
        node("small", "Check your inputs and select Review ligand."),
      );
      return ++revision;
    }
    const valid = (id) => current() && id === revision;
    const settings = () => ({
      ...(select.value === "custom"
        ? { smiles: text.value }
        : { key: select.value, cid: entries.get(select.value).cid }),
      seed: seed.valueAsNumber,
    });
    function display(plan, id) {
      const r = plan.review;
      const cards = node("div", "", "ligand-forms");
      const confirm = input("checkbox");
      const prepare = btn(
        demo ? "View recorded model" : "Prepare ligand",
        build,
        "primary",
      );
      const status = node("div");
      status.setAttribute("role", "status");
      const decision = node("div", "", "ligand-decision");
      decision.append(
        check("I reviewed the structure and formal charge.", confirm),
        prepare,
      );
      const identity = entries.get(select.value);
      panel.replaceChildren(
        heading(
          identity?.title || "Local SMILES",
          r.source.cid ? "Source CID " + r.source.cid : "Local input",
        ),
        node(
          "small",
          "Choose one form · " + r.heavy_atoms + " heavy atoms · seed " + r.seed,
        ),
        cards,
        decision,
        status,
        node(
          "small",
          r.site
            ? "The forms differ by one proton at site " +
                r.site +
                ". Other sites are unchanged."
            : "Only the supplied form is available. Other protonation states may exist.",
        ),
        fold("Input, structures and sources", JSON.stringify(r, null, 2)),
      );
      let chosen = null;
      prepare.disabled = confirm.disabled = true;
      const forms = Object.entries(r.forms).sort(
        (a, b) => Number(b[1].supplied) - Number(a[1].supplied),
      );
      for (const [name, state] of forms) {
        const card = btn(
          "",
          () => {
            chosen = name;
            for (const other of cards.children)
              other.setAttribute("aria-pressed", card === other);
            confirm.disabled = false;
            confirm.checked = false;
            prepare.disabled = true;
            status.replaceChildren();
          },
          "ligand-card",
        );
        card.setAttribute("aria-pressed", "false");
        const img = node("img");
        img.alt = state.smiles;
        img.src = plan.images[name];
        const diff = state.supplied
          ? "Supplied form"
          : state.delta_h === 1
            ? "One proton added"
            : "One proton removed";
        card.append(
          node("span", diff),
          img,
          node("strong", title(name)),
          node(
            "small",
            composition(state) +
              "  ·  " +
              charge(state.charge_e) +
              "  ·  " +
              state.hydrogens +
              " H",
          ),
        );
        cards.append(card);
      }
      confirm.onchange = () => (prepare.disabled = !chosen || !confirm.checked);
      async function build() {
        if (!valid(id) || !confirm.checked || !chosen) return;
        prepare.disabled = confirm.disabled = true;
        for (const c of cards.children) c.disabled = true;
        status.textContent = demo
          ? "Opening recorded model…"
          : "Embedding and checking the SDF…";
        try {
          const data = demo
            ? demo.ligand[select.value].models[chosen]
            : await api("prepare-ligand", {
                ...settings(),
                action: "build",
                review_id: plan.review_id,
                reviewed: true,
                form: chosen,
              });
          if (!valid(id)) return;
          if (
            data.provenance.form !== chosen ||
            data.provenance.review.input_sha256 !== r.input_sha256
          )
            throw Error("The returned model differs from this review.");
          show(
            panel,
            data,
            () => {
              const next = invalidate();
              inspect.hidden = true;
              display(plan, next);
            },
            dock,
          );
        } catch (e) {
          if (!valid(id)) return;
          status.replaceChildren(failure(e));
          confirm.disabled = prepare.disabled = false;
          for (const c of cards.children) c.disabled = false;
        }
      }
    }
    async function review() {
      const id = invalidate();
      if (!local.hidden && !text.value) return;
      inspect.disabled = true;
      panel.textContent = "Checking identity and available forms…";
      try {
        const plan = demo
          ? demo.ligand[select.value].plan
          : await api("prepare-ligand", { ...settings(), action: "review" });
        if (!valid(id)) return;
        inspect.hidden = true;
        display(plan, id);
      } catch (e) {
        if (!valid(id)) return;
        inspect.disabled = false;
        panel.replaceChildren(failure(e));
      }
    }
    text.oninput = seed.oninput = invalidate;
    select.onchange = review;
    review();
  }
  return { open };
})();
