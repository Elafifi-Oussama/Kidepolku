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
          await choose(hit);
        });
        const xyz = action("Save XYZ", () =>
          download("project-" + row.id.slice(0, 10) + "-nm.xyz", asXYZ(row.view)),
        );
        const source = row.cid ? "CID " + row.cid + " · seed " + row.seed : "Local coordinates";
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
    function drawRuns(p) {
      pane.append(node("h2", "Calculations · " + p.runs.length));
      const available = choices.filter((job) => !p.runs.some((r) => r.id === job.id));
      if (available.length) {
        const select = node("select");
        select.setAttribute("aria-label", "Completed run");
        select.add(new Option("Choose a completed run", ""));
        for (const row of available) {
          const s = row.settings;
          select.add(
            new Option(
              [row.title, names[s.engine], kinds[s.kind], s.method, s.basis, row.id]
                .filter(Boolean)
                .join(" · "),
              row.id,
            ),
          );
        }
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
            [kinds[s.kind], s.method, s.basis, row.id].filter(Boolean).join(" · "),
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
