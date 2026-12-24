"use strict";

// The installed app stores projects in the configured local output folder.
// The standalone preview deliberately has no filesystem or network access.
const ProjectsUI = (() => {
  let selected = null,
    pending = null;
  const previews = new Map(),
    drafts = new Map();

  // Embedded previews may lack secure-context-only APIs such as randomUUID.
  function previewId() {
    return Array.from(crypto.getRandomValues(new Uint8Array(12)), (x) =>
      x.toString(16).padStart(2, "0"),
    ).join("");
  }

  function preview(action, data) {
    if (action === "projects") return { items: [...previews.values()], skipped: 0 };
    const p = previews.get(data.id);
    if (action === "project-read") return p;
    if (action === "project-result") return jobs.find((j) => j.id === data.run);
    if (action === "project-view") {
      const row = p.structures.find((s) => s.id === data.item);
      return row.cid
        ? catalog.samples.find((c) => c.cid === row.cid)
        : {
            local: true,
            key: "preview-copy",
            title: row.title,
            formula: row.formula,
            preview: row.view,
            charge: 0,
          };
    }
    if (action === "project-create" || action === "project-edit") {
      const name = data.name.trim();
      if (
        !name ||
        [...previews.values()].some(
          (x) => x.id !== data.id && x.name.toLowerCase() === name.toLowerCase(),
        )
      )
        throw Error("Enter a distinct project name.");
      if (action === "project-create") {
        const id = previewId();
        const doc = {
          format: "kidepolku.project.preview",
          id,
          name,
          notes: "",
          structures: [],
          runs: [],
          updated: new Date().toISOString(),
          revision: 1,
        };
        previews.set(id, doc);
        return doc;
      }
      p.name = name;
      p.notes = data.notes;
    } else if (action === "project-add") {
      if (p.structures.length >= 100) throw Error("Up to 100 molecules per project.");
      if (
        p.structures.some(
          (x) =>
            x.cid === active.cid &&
            JSON.stringify(x.view.points) === JSON.stringify(geometry.points),
        )
      )
        throw Error("Already in this project.");
      p.structures.unshift({
        id: previewId(),
        title: active.title,
        formula: active.formula,
        cid: active.cid,
        unit: "nm",
        seed: data.seed,
        view: structuredClone(geometry),
      });
    } else if (action === "project-link") {
      const { id, title, settings, cid } = jobs.find((j) => j.id === data.run);
      if (p.runs.some((x) => x.id === id)) throw Error("Already linked.");
      p.runs.unshift({ id, title, settings, cid });
    } else if (action === "project-remove") {
      p[data.group] = p[data.group].filter((x) => x.id !== data.item);
    }
    p.revision++;
    p.updated = new Date().toISOString();
    return p;
  }
  const call = (action, data = {}) => (demo ? preview(action, data) : api(action, data));
  const revision = (p) => ({ id: p.id, revision: p.revision });
  const time = (p) => new Date(p.updated).toLocaleString();
  function line(...children) {
    const row = node("div", "", "project-line");
    row.append(...children);
    return row;
  }
  function field(text, el) {
    const label = node("label", text, "project-field");
    label.append(el);
    return label;
  }

  function runDetails(row) {
    const s = row.settings;
    return [kinds[s.kind], s.method, s.basis, environmentName(s), s.pre_optimize, s.protocol_name, row.id]
      .filter(Boolean)
      .join(" · ");
  }

  function runLabel(row) {
    return [row.title, names[row.settings.engine], runDetails(row)].join(" · ");
  }

  function table(title, rows, unit) {
    const table = node("table", "", "compare-table");
    table.append(node("caption", title + " · " + unit));
    const header = table.createTHead().insertRow();
    for (const text of ["Quantity", "A", "B", "B − A"]) header.append(node("th", text));
    const body = table.createTBody();
    const scale = Math.max(...rows.map((r) => Math.abs(r.difference)));
    for (const item of rows) {
      const tr = body.insertRow(),
        label = node("th", item.label);
      label.scope = "row";
      tr.append(label);
      for (const key of ["a", "b", "difference"]) {
        const x = item[key],
          cell = tr.insertCell();
        cell.textContent = x !== 0 && Math.abs(x) < 0.001 ? x.toExponential(4) : fmt(x);
        cell.title = String(x);
        if (key === "difference" && scale && rows.length > 1) {
          const bar = node("span", "", "compare-bar");
          bar.style.width = (Math.abs(x) / scale) * 100 + "%";
          cell.append(bar);
        }
      }
    }
    return table;
  }

  function practice(point) {
    const box = node("details", "", "comparison-practice");
    const feedback = node("div");
    feedback.setAttribute("role", "status");
    box.append(
      node("summary", "Practice interpreting this comparison"),
      node(
        "p",
        point
          ? "What does a small energy difference at this geometry tell you?"
          : "What can we infer from the rank of a vibration?",
      ),
    );
    const answers = point
      ? [
          [
            "All force components must match.",
            "Check the forces separately. They depend on energy derivatives.",
          ],
          [
            "The two energies are close for this input.",
            "Correct. This checks one geometry and model. Other inputs need separate evidence.",
          ],
        ]
      : [
          [
            "Rank tells us the order of the wavenumbers.",
            "Correct. To identify the motion you would also need to compare the displacement vectors.",
          ],
          [
            "Equal ranks guarantee the same motion.",
            "Modes can cross or mix. Inspect the motion before assigning a mode.",
          ],
        ];
    for (const [text, reason] of answers)
      box.append(
        btn(text, () => {
          feedback.textContent = reason;
        }),
      );
    box.append(feedback);
    return box;
  }

  function showComparison(a, b, links, back) {
    const report = StudioComparison.compare(a, b);
    const point = report.kind === "point";
    report.source = demo ? "Recorded examples" : "Reopened project results";
    const panel = node("section", "", "comparison");
    const controls = line(
      btn("Back to projects", back, "link"),
      btn("Swap A and B", () => showComparison(b, a, links, back)),
    );
    const cards = node("div", "", "compare-cards");
    for (const key of ["a", "b"]) {
      const side = report[key],
        card = node("div");
      const link = links.find((r) => r.id === side.id);
      if (link?.record_sha256) side.record_sha256 = link.record_sha256;
      card.append(
        node("span", key.toUpperCase()),
        node("strong", side.engine + " · " + side.method + " / " + side.basis),
        node("small", kinds[side.task] + " · " + side.id),
      );
      cards.append(card);
    }
    panel.append(
      controls,
      node("h2", a.title + " · " + (point ? "Single points" : "Harmonic vibrations")),
      node(
        "small",
        report.source +
          " · " +
          report.atoms +
          " atoms · Same starting coordinates and atom order",
      ),
      cards,
    );
    if (point) panel.append(table("Total energy", [report.energy], report.energy_unit));
    const description = point
      ? "Largest absolute force component difference"
      : "Largest absolute shift by rank";
    const peak = report.rows.find((r) => Math.abs(r.difference) === report.largest_absolute);
    const value = (n) => (n === 0 ? "0" : Math.abs(n) < 0.001 ? n.toExponential(4) : fmt(n));
    const stat = node("div", "", "comparison-stat");
    stat.append(
      node("strong", value(report.largest_absolute) + " " + report.unit),
      node("span", description + (report.largest_absolute ? " · " + peak.label : "")),
    );
    if (point)
      stat.append(
        node(
          "small",
          "RMS over all Cartesian components · " +
            value(report.rms_component) +
            " " +
            report.unit,
        ),
      );
    panel.append(
      stat,
      table(point ? "Force components" : "Wavenumbers", report.rows, report.unit),
      node(
        "small",
        "Differences use unrounded inputs. Bars scale to the largest absolute difference in the table.",
      ),
      node("p", report.interpretation),
      practice(point),
    );
    const prefix = "comparison-" + a.id + "-" + b.id;
    panel.append(
      line(
        btn("Download CSV", () => download(prefix + ".csv", StudioComparison.csv(report))),
        btn("Comparison JSON", () => download(prefix + ".json", report)),
      ),
      fold(
        "Run IDs, settings and evidence",
        JSON.stringify(
          {
            source: report.source,
            input_geometry_sha256: report.input_geometry_sha256,
            charge: report.charge,
            multiplicity: report.multiplicity,
            cid: report.cid,
            masses_g_per_mol: report.masses_g_per_mol,
            displacement_bohr: report.displacement_bohr,
            a: report.a,
            b: report.b,
          },
          null,
          2,
        ),
      ),
    );
    modal("Compare runs", panel);
    panel.tabIndex = -1;
    panel.focus({ preventScroll: true });
  }

  async function open(preferred = null) {
    pending = preferred;
    const root = node("div", "", "projects");
    const aside = node("section", "", "project-side"),
      pane = node("section", "", "project-pane");
    const error = node("div");
    error.setAttribute("role", "alert");
    const message = node("div", "", "project-status");
    message.setAttribute("role", "status");
    const grid = node("div", "", "project-grid");
    grid.append(aside, pane);
    root.append(
      node(
        "small",
        demo
          ? "Preview · Projects last until reload. Export a record to keep a readable copy."
          : "Local projects · Saved in your Studio output folder. Keep the whole folder together.",
      ),
      error,
      message,
      grid,
    );
    modal("Projects", root);
    let list = [],
      current = null,
      choices = [],
      skipped = 0;
    async function run(fn) {
      if (grid.inert) return;
      grid.inert = true;
      error.replaceChildren();
      message.textContent = "";
      try {
        await fn();
      } catch (e) {
        error.replaceChildren(failure(e));
        error.scrollIntoView({ block: "nearest" });
      } finally {
        grid.inert = false;
      }
    }
    function action(text, fn, cls = "light") {
      return btn(text, () => run(fn), cls);
    }
    function clean() {
      if (current && drafts.has(current.id))
        throw Error("Save or discard your project edits first.");
    }
    async function fetchProject(id) {
      current = id ? await call("project-read", { id }) : null;
      selected = id;
      draw();
    }
    async function saved(doc, note) {
      current = doc;
      selected = doc.id;
      const reply = await call("projects");
      list = reply.items;
      skipped = reply.skipped;
      draw();
      message.textContent = note;
      message.scrollIntoView({ block: "nearest" });
    }
    function back() {
      modal("Projects", root);
      const target = root.querySelector(".compare-picker") ?? pane;
      target.scrollIntoView({ block: "nearest" });
    }
    function drawSide() {
      const name = node("input");
      name.maxLength = 80;
      name.placeholder = "e.g. Water vibrations";
      name.autocomplete = "off";
      const create = action(
        "Create project",
        async () => {
          clean();
          await saved(
            await call("project-create", { name: name.value }),
            "Project created. Add the current molecule or link a completed run.",
          );
        },
        "primary",
      );
      name.onkeydown = (e) => {
        if (e.key === "Enter" && !e.isComposing) create.click();
      };
      aside.replaceChildren(field("New project", name), create);
      if (demo?.waterPair?.length === 2)
        aside.append(
          action(
            "Compare water example",
            () => {
              clean();
              showComparison(demo.waterPair[0], demo.waterPair[1], [], back);
            },
            "link water-compare",
          ),
        );
      if (skipped)
        aside.append(
          node(
            "small",
            skipped + " damaged project records omitted. Check your backup.",
            "error",
          ),
        );
      if (list.length) aside.append(node("h3", "Your projects"));
      for (const row of list) {
        const item = action(
          "",
          async () => {
            clean();
            await fetchProject(row.id);
          },
          "project-choice",
        );
        item.setAttribute("aria-pressed", String(row.id === current?.id));
        const molecules = demo ? row.structures.length : row.structures;
        const runs = demo ? row.runs.length : row.runs;
        item.append(
          node("strong", row.name),
          node(
            "small",
            molecules +
              (molecules === 1 ? " molecule · " : " molecules · ") +
              runs +
              (runs === 1 ? " run" : " runs"),
          ),
        );
        aside.append(item);
      }
    }
    function drawNotes(p) {
      const name = node("input"),
        notes = node("textarea");
      const draft = drafts.get(p.id);
      name.maxLength = 80;
      name.autocomplete = "off";
      name.value = draft?.name ?? p.name;
      notes.value = draft?.notes ?? p.notes;
      notes.placeholder = "Record your question, assumptions and next steps.";
      notes.maxLength = 4000;
      notes.rows = 3;
      notes.dir = "auto";
      const state = node("small");
      const save = action("Save changes", async () => {
        const local = drafts.get(p.id);
        const doc = await call("project-edit", { id: p.id, ...local });
        drafts.delete(p.id);
        await saved(doc, "Project details saved.");
      });
      const discard = action(
        "Discard changes",
        async () => {
          if (confirm("Discard your unsaved edits and reload this project?")) {
            drafts.delete(p.id);
            await fetchProject(p.id);
          }
        },
        "link",
      );
      const update = () => {
        const dirty = name.value !== p.name || notes.value !== p.notes;
        if (dirty)
          drafts.set(p.id, {
            revision: draft?.revision ?? p.revision,
            name: name.value,
            notes: notes.value,
          });
        else drafts.delete(p.id);
        save.disabled = !dirty;
        discard.hidden = !dirty;
        state.textContent = dirty ? "Unsaved · save before reloading" : "Updated " + time(p);
      };
      name.oninput = notes.oninput = () => {
        message.textContent = "";
        update();
      };
      update();
      pane.append(
        field("Project name", name),
        field("Research notes", notes),
        line(save, discard, state),
      );
    }
    function remove(p, group, row) {
      return action(
        "Remove",
        async () => {
          clean();
          if (!confirm("Remove this item from the project? Original files will stay in place."))
            return;
          const doc = await call("project-remove", { ...revision(p), group, item: row.id });
          await saved(doc, "Item removed from this project.");
        },
        "link",
      );
    }
    function item(title, detail, buttons) {
      const text = node("div", "", "project-text");
      text.append(node("strong", title), node("small", detail));
      const row = node("div", "", "project-entry");
      row.append(text, line(...buttons));
      return row;
    }
    function drawStructures(p) {
      const add = action("Add current molecule", async () => {
        clean();
        const doc = await call("project-add", {
          ...revision(p),
          key: active.key,
          geometry: geometry.sha256,
          seed: active.local ? null : geometry.seed,
          pre_optimize: geometry.pre_optimize,
        });
        await saved(doc, "Molecule saved with its coordinates in nm.");
      });
      add.disabled = !geometry || (!active.local && geometry.seed !== $("seed").valueAsNumber);
      pane.append(
        node("h2", "Molecules · " + p.structures.length),
        line(
          node(
            "span",
            geometry
              ? active.title + " · " + formula(active.formula)
              : "Select a structure in Workspace.",
          ),
          add,
        ),
      );
      for (const row of p.structures) {
        const view = action("Open molecule", async () => {
          clean();
          const hit = await call("project-view", { ...revision(p), item: row.id });
          if (!root.isConnected || !$("modal").open) return;
          if (row.cid) $("seed").value = row.seed;
          $("modal").close();
          await choose(hit, true, row.view.pre_optimize);
        });
        const xyz = action("Save XYZ", () =>
          download("project-" + row.id.slice(0, 10) + "-nm.xyz", asXYZ(row.view)),
        );
        const source = row.cid ? "CID " + row.cid + " · seed " + row.seed +
          (row.view.pre_optimize ? " · " + row.view.pre_optimize : "") : "Local coordinates";
        pane.append(
          item(
            row.title + " · " + formula(row.formula),
            source +
              " · " +
              row.view.symbols.length +
              " atoms · " +
              (row.view.sha256?.slice(0, 10) || "preview"),
            [view, xyz, remove(p, "structures", row)],
          ),
        );
      }
    }
    function drawComparison(p) {
      if (p.runs.length < 2) {
        pane.append(node("small", "Link two completed RHF calculations to compare runs."));
        return;
      }
      const block = node("div", "", "compare-picker");
      function picker(label, initial) {
        const select = node("select");
        for (const row of p.runs) select.add(new Option(runLabel(row), row.id));
        select.value = initial;
        const caption = node("label", label);
        caption.htmlFor = "compare-" + label.at(-1);
        select.id = caption.htmlFor;
        block.append(line(caption, select));
        return select;
      }
      block.append(
        node("h3", "Compare linked results"),
        node(
          "small",
          "Use the same starting structure. Compare matched RHF single points or rank harmonic wavenumbers across basis sets.",
        ),
      );
      const first = picker("Run A", p.runs[1].id),
        second = picker("Run B", p.runs[0].id);
      const compare = action("Compare runs", async () => {
        clean();
        if (first.value === second.value) throw Error("Choose two different runs.");
        const pair = await Promise.all(
          [first.value, second.value].map((run) =>
            call("project-result", { ...revision(p), run }),
          ),
        );
        if (root.isConnected && $("modal").open) showComparison(pair[0], pair[1], p.runs, back);
      });
      block.append(line(compare, node("small", "Signed differences use B minus A.")));
      pane.append(block);
    }
    function drawRuns(p) {
      pane.append(node("h2", "Calculations · " + p.runs.length));
      const available = choices.filter((job) => !p.runs.some((r) => r.id === job.id));
      if (available.length) {
        const select = node("select");
        select.setAttribute("aria-label", "Completed run");
        select.add(new Option("Choose a completed run", ""));
        for (const row of available) select.add(new Option(runLabel(row), row.id));
        if (available.some((x) => x.id === pending)) select.value = pending;
        const link = action("Link run", async () => {
          clean();
          if (!select.value) throw Error("Choose a completed run first.");
          const doc = await call("project-link", { ...revision(p), run: select.value });
          pending = null;
          await saved(
            doc,
            demo
              ? "Recorded example linked for this session."
              : "Run linked. Keep the original result folder.",
          );
        });
        pane.append(line(select, link));
      } else if (!p.runs.length)
        pane.append(node("small", "Complete a calculation in Studio to link it here."));
      if (pending && p.runs.some((r) => r.id === pending))
        pane.append(node("small", "Selected run already linked."));
      drawComparison(p);
      for (const row of p.runs) {
        const view = action("Open result", async () => {
          clean();
          const result = await call("project-result", { ...revision(p), run: row.id });
          if (root.isConnected && $("modal").open) showResult(result);
        });
        const s = row.settings;
        pane.append(
          item(
            row.title + " · " + names[s.engine],
            runDetails(row),
            [view, remove(p, "runs", row)],
          ),
        );
      }
    }
    function draw() {
      drawSide();
      pane.replaceChildren();
      if (!current) {
        pane.append(
          node("h2", "Start a research project"),
          node(
            "p",
            "Name a study, save the molecule in your workspace and link the runs you want to compare. Add notes as you work.",
          ),
          node(
            "small",
            pending
              ? "Your selected result will be available to link after creation."
              : "Calculations only start from a separate review.",
          ),
        );
        return;
      }
      const p = current;
      drawNotes(p);
      drawStructures(p);
      drawRuns(p);
      const exportButton = action("Export record", () => {
        clean();
        download("project-" + p.id.slice(0, 10) + ".json", p);
      });
      pane.append(
        line(
          exportButton,
          node(
            "small",
            "Includes private notes, structures and run links. Keep original results separately.",
          ),
        ),
      );
    }
    await run(async () => {
      pane.textContent = "Opening projects…";
      const reply = await call("projects");
      list = reply.items;
      skipped = reply.skipped;
      choices = demo
        ? jobs
        : (await api("history")).rows.filter((x) => ["saved", "legacy"].includes(x.state));
      await fetchProject(list.find((p) => p.id === selected)?.id ?? list[0]?.id ?? null);
    });
  }
  return { open };
})();
