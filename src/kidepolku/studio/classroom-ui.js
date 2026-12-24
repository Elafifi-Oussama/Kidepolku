"use strict";

// Classroom uses local, versioned data files. No session token is needed here.
const ClassroomUI = (() => {
  const { topics, alpha } = Classroom;
  const titles = ["Create", "Solve", "Review"];
  const paths = {
    protein: "M3 15C0 7 11 2 15 7s-4 14-8 9S16 0 21 9 9 24 6 19",
    spectrum: "M2 19h20M5 19v-7m4 7V3m5 16v-9m4 9v-4",
    motion: "M3 3h18v18H3zM3 13l5-3 5 5 8-7m-5 0h5v5",
    liquid: "M2 3c3 0 3 17 8 17s4-11 12-11M2 10h3m12 0h5",
  };
  let tab = 0,
    root;
  let draft = defaults("protein"),
    active = null,
    responses = new Map(),
    notes = new Map();
  let work = null,
    selected = null;

  function defaults(topic) {
    return {
      topic,
      setting: topics[topic].settings[0],
      size: 12,
      prompt: topics[topic].prompt,
      slot: 1,
    };
  }
  function section(...nodes) {
    const box = node("section", "", "cr-section");
    box.append(...nodes);
    return box;
  }
  function line(...nodes) {
    const box = node("div", "", "line cr-line");
    box.append(...nodes);
    return box;
  }
  function field(text, control) {
    const label = node("label", text, "cr-field");
    label.append(control);
    return label;
  }
  function select(options, value, update) {
    const s = node("select");
    for (const [k, v] of options) s.add(new Option(v, k));
    s.value = value;
    s.onchange = () => update(s.value);
    return s;
  }
  function series(size) {
    return Array.from({ length: size }, (_, i) => [i + 1, String(i + 1)]);
  }
  function written(value, max, update) {
    const t = node("textarea");
    t.rows = 3;
    t.autocomplete = "off";
    t.maxLength = max;
    t.value = value;
    t.oninput = () => update(t.value);
    return t;
  }
  function status() {
    const n = node("div");
    n.setAttribute("role", "alert");
    return n;
  }
  function issue(n, e) {
    n.replaceChildren(failure(e));
    n.scrollIntoView({ block: "nearest" });
  }
  function picker(label, multiple, accept, limit = 16384) {
    const holder = node("div", "", "cr-picker");
    const error = status();
    const files = node("input");
    files.type = "file";
    files.accept = ".json,application/json";
    files.multiple = multiple;
    files.hidden = true;
    const trigger = btn(label, () => files.click());
    files.onchange = async () => {
      const list = Array.from(files.files);
      files.value = "";
      if (!list.length) return;
      trigger.disabled = true;
      try {
        if (list.length > (multiple ? 30 : 1) || list.some((f) => !f.size || f.size > limit))
          throw Error(
            "Choose " +
              (multiple ? "up to 30 files" : "one file") +
              " of 1–" +
              limit.toLocaleString("en-US") +
              " bytes each.",
          );
        const data = await Promise.all(
          list.map(async (f) => {
            try {
              return JSON.parse(
                new TextDecoder("utf-8", { fatal: true }).decode(await f.arrayBuffer()),
              );
            } catch {
              throw Error("Choose a valid UTF-8 Classroom JSON file.");
            }
          }),
        );
        if (holder.isConnected) accept(data);
      } catch (e) {
        issue(error, e);
      } finally {
        trigger.disabled = false;
      }
    };
    holder.append(trigger, files, error);
    return holder;
  }

  function svgNode(tag, attrs) {
    const n = document.createElementNS("http://www.w3.org/2000/svg", tag);
    for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
    return n;
  }
  function diagram(box, label) {
    const svg = svgNode("svg", { viewBox: "0 0 360 204", role: "img", "aria-label": label });
    box.append(svg);
    return (tag, attrs, text = "") => {
      const n = svgNode(tag, attrs);
      n.textContent = text;
      svg.append(n);
      return n;
    };
  }
  function proteinPlot(box, pair) {
    const slider = node("input");
    slider.type = "range";
    slider.min = -180;
    slider.max = 180;
    slider.value = 25;
    slider.setAttribute("aria-label", "Rotate ubiquitin");
    const stage = node("div");
    const a = pair[0],
      b = pair[1];
    const label = (i) => alpha[i][0] + (i + 1);
    function draw() {
      stage.replaceChildren();
      const add = diagram(
        stage,
        "Ubiquitin Cα trace, " + label(a) + " and " + label(b) + " highlighted",
      );
      const angle = (Number(slider.value) * Math.PI) / 180;
      // A rigid orthographic view. Distances are always measured in 3D.
      const rotated = alpha.map(([, x, y, z]) => [
        x * Math.cos(angle) + z * Math.sin(angle),
        y,
        z * Math.cos(angle) - x * Math.sin(angle),
      ]);
      const limits = [0, 1, 2].map((k) => {
        const values = rotated.map((p) => p[k]);
        return [Math.min(...values), Math.max(...values)];
      });
      const center = limits.map(([lo, hi]) => (lo + hi) / 2);
      const scale = Math.min(
        304 / (limits[0][1] - limits[0][0]),
        165 / (limits[1][1] - limits[1][0]),
      );
      const points = rotated.map(([x, y, z]) => [
        180 + (x - center[0]) * scale,
        102 + (y - center[1]) * scale,
        z,
      ]);
      const segments = points.slice(1).map((p, i) => ({ p, q: points[i], i }));
      segments.sort((a, b) => a.p[2] + a.q[2] - (b.p[2] + b.q[2]));
      for (const { p, q, i } of segments) {
        const depth = ((p[2] + q[2]) / 2 - limits[2][0]) / (limits[2][1] - limits[2][0]);
        const line = { x1: p[0], x2: q[0], y1: p[1], y2: q[1], "stroke-linecap": "round" };
        add("line", { ...line, stroke: "#f5f9fb", "stroke-width": 9 });
        add("line", {
          ...line,
          stroke: "hsl(" + (167 + i * 0.59) + ",65%," + (79 - depth * 47) + "%)",
          "stroke-width": 4 + depth * 2,
        });
      }
      add("line", {
        x1: points[a][0],
        y1: points[a][1],
        x2: points[b][0],
        y2: points[b][1],
        stroke: "#933a18",
        "stroke-width": 2.5,
        "stroke-dasharray": "4 3",
      });
      for (const [k, i] of pair.entries()) {
        const [x, y] = points[i],
          tx = k ? 312 : 48,
          ty = k ? 160 : 38;
        add("line", { x1: x, y1: y, x2: tx, y2: ty, stroke: "#963a15" });
        add("circle", {
          cx: x,
          cy: y,
          r: 6,
          fill: "#d35421",
          stroke: "#fff",
          "stroke-width": 2,
        });
        add("rect", { x: tx - 30, y: ty - 12, width: 60, height: 24, rx: 6, fill: "#fff2e4" });
        add(
          "text",
          { x: tx, y: ty + 4, fill: "#85360e", "text-anchor": "middle", "font-weight": 700 },
          label(i),
        );
      }
    }
    slider.oninput = draw;
    draw();
    box.append(stage, line(node("small", "Rotate"), slider));
  }
  function plot(q) {
    const box = node("div", "", "cr-figure");
    const p = q.plot;
    if (p.pair) proteinPlot(box, p.pair);
    else if (p.first) {
      const add = diagram(box, "Harmonic wavenumbers in inverse centimetres by rank");
      add("text", { x: 14, y: 20 }, "Wavenumber (cm⁻¹)");
      for (let i = 0; i < 3; i++) {
        const x = 35 + i * 108;
        if (i === p.rank)
          add("rect", { x: x - 10, y: 30, width: 98, height: 145, rx: 6, fill: "#dceeea" });
        [p.first, p.second].forEach((bands, j) => {
          const height = bands[i] / 38;
          add("rect", {
            x: x + 40 * j,
            y: 170 - height,
            width: 34,
            height,
            rx: 3,
            fill: j ? "#007b6e" : "#506a91",
          });
        });
        add("text", { x: x + 37, y: 191, "text-anchor": "middle" }, "Rank " + (i + 1));
      }
      box.append(node("small", "Blue · first basis     /     Green · second basis"));
    } else {
      const stage = node("div");
      const control = node("div");
      function draw(unwrapped) {
        stage.replaceChildren();
        const add = diagram(
          stage,
          p.frames ? "x coordinate in nm by sample" : "Shifted pair energy by separation",
        );
        const series = p.frames
          ? p.frames.map((f, i) => [i, f.x + (unwrapped ? 4 * f.flag : 0)])
          : p.curve;
        const lo = p.frames ? -2 : -1,
          hi = p.frames ? 6 : 0.75;
        const x = (t) => 42 + (290 * (t - series[0][0])) / (series.at(-1)[0] - series[0][0]),
          y = (v) => 164 - (126 * (v - lo)) / (hi - lo);
        add("text", { x: 18, y: 19 }, p.frames ? "x (nm)" : "Shifted energy (kJ/mol)");
        for (const v of [lo, 0, hi]) {
          add("line", {
            x1: 40,
            x2: 335,
            y1: y(v),
            y2: y(v),
            stroke: v ? "#ccdce3" : "#7f98a6",
          });
          add("text", { x: 34, y: y(v) + 4, "text-anchor": "end" }, v);
        }
        add("polyline", {
          points: series.map(([t, v]) => [x(t), y(v)].join(",")).join(" "),
          stroke: "#00796e",
          "stroke-width": 2.8,
          fill: "none",
        });
        if (p.frames) {
          series.forEach(([i, v]) => {
            add("circle", { cx: x(i), cy: y(v), r: 4, fill: "#00796e" });
            add("text", { x: x(i), y: 184, "text-anchor": "middle" }, i + 1);
          });
          add("text", { x: 160, y: 201 }, "Sample");
        } else {
          add("line", {
            x1: x(p.ratio),
            x2: x(p.ratio),
            y1: 34,
            y2: 166,
            stroke: "#b74719",
            "stroke-width": 2,
            "stroke-dasharray": "4 2",
          });
          add("text", { x: 41, y: 187 }, "0.98");
          add("text", { x: 300, y: 187 }, p.cut);
          add("text", { x: 160, y: 190 }, "r / σ");
          control.append(node("small", "Orange line · assigned distance"));
        }
      }
      if (p.frames) {
        const toggle = select(
          [
            ["wrap", "Wrapped"],
            ["free", "Continuous"],
          ],
          "wrap",
          (v) => draw(v === "free"),
        );
        control.append(field("Coordinate view", toggle));
      }
      draw(false);
      box.append(stage, control);
    }
    return box;
  }

  function scenario(a, slot) {
    const q = Classroom.exercise(a, slot);
    const panel = section(
      node("span", topics[a.topic].title + "  /  Variant " + slot, "cr-kicker"),
      node("h2", q.heading),
      plot(q),
      node("small", q.source),
      node("p", q.context),
    );
    const data = node("div", "", "cr-data");
    for (const value of q.data) data.append(node("div", value));
    panel.append(data);
    return panel;
  }

  function render(next = tab) {
    tab = next;
    root = node("div", "", "classroom");
    const bar = node("div", "", "cr-tabs");
    titles.forEach((title, i) => {
      const b = btn(title, () => render(i), "");
      b.setAttribute("aria-pressed", String(i === tab));
      bar.append(b);
    });
    root.append(bar);
    [creator, solve, review][tab]();
    root.append(
      node(
        "small",
        "Local classroom · Use variant numbers only. Export before reloading. No files are sent automatically.",
        "cr-foot",
      ),
    );
    modal("Classroom", root);
    bar.children[tab].focus({ preventScroll: true });
  }
  function split(a, b) {
    const row = node("div", "", "cr-split");
    row.append(a, b);
    root.append(row);
  }
  function description(a) {
    return (
      topics[a.topic].title +
      " · " +
      a.setting +
      " · " +
      a.size +
      (a.size === 1 ? " variant · " : " variants · ") +
      a.id.slice(0, 8)
    );
  }
  function classFile(a) {
    download("class-" + a.id.slice(0, 8) + ".json", a);
  }
  function setClass(a) {
    Classroom.validate(a);
    if (active && JSON.stringify(active) !== JSON.stringify(a)) {
      if (
        !confirm(
          "Replace the open class? Export feedback first. This clears the current review list and instructor notes.",
        )
      )
        return;
      responses = new Map();
      notes = new Map();
      selected = null;
    }
    active = a;
    render(2);
  }

  function creator() {
    const t = topics[draft.topic];
    const tiles = node("div", "", "cr-tiles");
    for (const [id, item] of Object.entries(topics)) {
      const tile = btn(
        "",
        () => {
          if (id === draft.topic) return;
          if (
            draft.prompt !== t.prompt &&
            !confirm("Change subject and replace your custom prompt?")
          )
            return;
          draft = { ...defaults(id), size: draft.size, slot: draft.slot };
          render(0);
          root.querySelector(".cr-tiles [aria-pressed=true]").focus({ preventScroll: true });
        },
        "cr-tile",
      );
      const svg = svgNode("svg", { viewBox: "0 0 24 24", "aria-hidden": true });
      svg.append(
        svgNode("path", {
          d: paths[id],
          stroke: "currentColor",
          fill: "none",
          "stroke-width": 1.8,
          "stroke-linecap": "round",
          "stroke-linejoin": "round",
        }),
      );
      tile.setAttribute("aria-pressed", String(draft.topic === id));
      tile.append(svg, node("strong", item.title), node("small", item.tag));
      tiles.append(tile);
    }
    const error = status();
    const size = select(series(30), draft.size, (v) => {
      draft.size = Number(v);
      draft.slot = Math.min(draft.slot, draft.size);
      refresh();
    });
    const settings = select(
      t.settings.map((s) => [s, s]),
      draft.setting,
      (v) => {
        draft.setting = v;
        refresh();
      },
    );
    const prompt = written(draft.prompt, 500, (v) => (draft.prompt = v));
    const create = btn(
      "Create assignment",
      () => {
        try {
          setClass(
            Classroom.create(draft.topic, draft.setting, draft.size, draft.prompt.trim()),
          );
        } catch (e) {
          issue(error, e);
        }
      },
      "primary",
    );
    const panel = section(
      node("h2", "Design a lab"),
      node("p", "Choose a field and give each learner a different case."),
      tiles,
      line(field(t.setting, settings), field("Class size", size)),
      field("Written question", prompt),
      error,
      create,
    );
    const preview = node("div");
    function refresh() {
      const a = Classroom.create(draft.topic, draft.setting, draft.size, t.prompt);
      const variant = select(series(a.size), draft.slot, (v) => {
        draft.slot = Number(v);
        refresh();
      });
      preview.replaceChildren(
        line(node("strong", "Student preview"), field("Variant", variant)),
        scenario(a, draft.slot),
      );
    }
    refresh();
    preview.className = "cr-preview";
    split(panel, preview);
  }

  function resumeDraft() {
    return picker("Open draft", false, ([file]) => {
      const restored = Classroom.readDraft(file);
      if (work && !confirm("Replace the current answers? Save your draft first.")) return;
      work = restored;
      render(1);
    });
  }
  function resumeReview() {
    return picker(
      "Open review",
      false,
      ([file]) => {
        const restored = Classroom.readReview(file);
        if (
          active &&
          !confirm("Replace this class, responses and notes? Save your review first.")
        )
          return;
        active = restored.a;
        responses = restored.responses;
        notes = restored.notes;
        selected = restored.selected;
        render(2);
      },
      1048576,
    );
  }
  function start(a) {
    Classroom.validate(a);
    if (
      work &&
      !confirm("Replace your current answers? Download your response first if needed.")
    )
      return;
    work = { a, slot: 1, numbers: ["", ""], choice: "", reason: "", roles: [] };
    render(1);
  }
  function solve() {
    const load = picker("Open assignment", false, (files) => start(files[0]));
    if (!work) {
      root.append(
        section(
          node("h2", "Solve your assigned case"),
          node(
            "p",
            "Open the class JSON from your instructor, then select your assigned number. Keep your name and other personal details out of the response.",
          ),
          line(load, resumeDraft()),
        ),
      );
      if (active) root.append(btn("Try this class", () => start(active), "primary"));
      return;
    }
    const { a, slot } = work;
    const variant = select(series(a.size), slot, (v) => {
      if (
        (work.numbers.some(Boolean) || work.choice || work.reason || work.roles.length) &&
        !confirm("Switch variants and clear these answers?")
      ) {
        variant.value = slot;
        return;
      }
      work = { a, slot: Number(v), numbers: ["", ""], choice: "", reason: "", roles: [] };
      render(1);
    });
    root.append(line(node("strong", description(a)), load, field("Your variant", variant)));
    const q = Classroom.exercise(a, slot);
    const answers = section(
      node("h2", "Your reasoning"),
      node(
        "p",
        "Enter integers for counts. Round other values to three decimal places or keep more precision.",
        "advisory",
      ),
    );
    q.numeric.forEach(([prompt, unit], i) => {
      const input = node("input");
      input.type = "number";
      input.step = "any";
      input.autocomplete = "off";
      input.value = work.numbers[i];
      input.oninput = () => (work.numbers[i] = input.value);
      answers.append(field(prompt + " (" + unit + ")", input));
    });
    const options = node("fieldset", "", "cr-options");
    options.append(node("legend", q.question));
    q.options.forEach((text, i) => {
      const label = node("label");
      const radio = node("input");
      radio.type = "radio";
      radio.name = "interpretation";
      radio.value = String(i);
      radio.checked = radio.value === work.choice;
      radio.onchange = () => (work.choice = radio.value);
      label.append(radio, text);
      options.append(label);
    });
    const reason = written(work.reason, 1200, (v) => (work.reason = v));
    reason.placeholder = "Use the data above. Omit personal information.";
    answers.append(options, field(a.prompt, reason));
    const details = node("details");
    details.append(
      node("summary", "Optional AI disclosure"),
      Learning.disclosurePanel(Classroom.labels, work.roles, false),
    );
    const message = status();
    answers.append(
      details,
      line(
        btn("Save draft", () => {
          try {
            download(
              "draft-" + a.id.slice(0, 8) + "-" + slot + ".json",
              Classroom.draftFile(work),
            );
            message.replaceChildren(
              node(
                "p",
                "Private draft saved. Reopen it with Solve → Open draft.",
                "cr-success",
              ),
            );
          } catch (e) {
            issue(message, e);
          }
        }),
        resumeDraft(),
      ),
      message,
      btn(
        "Download response",
        () => {
          try {
            const r = Classroom.response(
              a,
              slot,
              work.numbers.map((v) => (v === "" ? null : Number(v))),
              work.choice === "" ? null : Number(work.choice),
              work.reason.trim(),
              Classroom.labels.map((_, i) => work.roles[i] ?? "Undeclared"),
            );
            Classroom.check(a, r);
            download("response-" + a.id.slice(0, 8) + "-" + slot + ".json", r);
            message.replaceChildren(
              node(
                "p",
                "Return this response file to your instructor through your course channel. No automatic upload.",
                "cr-success",
              ),
            );
          } catch (e) {
            issue(message, e);
          }
        },
        "primary",
      ),
    );
    const task = scenario(a, slot);
    if (a.topic === "spectrum") {
      const lab = node("div", "", "cr-lab");
      lab.append(node("strong", "Optional · Calculate water frequencies"));
      if (demo) {
        lab.append(
          node(
            "p",
            "Open installed Studio with PySCF and the vibrations extra to calculate these lines. This preview uses recorded data.",
          ),
        );
      } else {
        lab.append(
          node(
            "p",
            "Review one real PySCF RHF optimization and 18 displaced gradients per basis. Only the basis goes to local Studio for review. The exercise still uses the printed values.",
          ),
        );
        lab.append(
          line(
            ...a.setting
              .split(" → ")
              .map((basis) => btn("Review " + basis, () => reviewWater(basis))),
          ),
        );
      }
      task.append(lab);
    }
    split(task, answers);
  }

  function worked(a, r) {
    const q = Classroom.exercise(a, r.variant);
    const { checks, correct } = Classroom.check(a, r);
    const report = node("article", "", "cr-worked");
    report.append(
      node("h2", correct + " of 3 checks passed"),
      node(
        "p",
        "Written reasoning requires human review. AI declarations have no effect on the checks.",
        "advisory",
      ),
    );
    const row = (i, prompt, answer, solution, why) => {
      const item = node("section", "", checks[i] ? "cr-ok" : "cr-revisit");
      item.append(
        node("strong", (checks[i] ? "Correct" : "Review") + " · " + prompt),
        node("div", "Response · " + answer),
        node("div", "Reference · " + solution),
        node("small", why),
      );
      report.append(item);
    };
    q.numeric.forEach(([name, unit, value, why], i) =>
      row(i, name, r.numbers[i] + " " + unit, Number(value.toFixed(5)) + " " + unit, why),
    );
    row(2, q.question, q.options[r.choice], q.options[q.key], q.why);
    report.append(
      node("h3", "Written reasoning"),
      node("strong", a.prompt),
      node("p", r.reason, "cr-prose"),
    );
    return report;
  }

  function exportFeedback(a, r) {
    const body = node("body");
    const q = Classroom.exercise(a, r.variant);
    body.append(
      node("h1", "Kidepolku Classroom · Variant " + r.variant),
      node("p", description(a)),
      node("strong", q.source),
      node("p", q.context),
      node("p", q.data.join("  /  ")),
      worked(a, r),
      node("h2", "Instructor feedback"),
      node("p", notes.get(r.variant) || "No instructor comment yet.", "cr-prose"),
      node(
        "small",
        "Local learning exercise. Identity and independent work have not been verified.",
      ),
    );
    // Use text nodes for every student and instructor field. No active content.
    const html =
      '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">' +
      "<meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'\">" +
      "<title>Classroom feedback</title><style>body{font:15px/1.5 system-ui;color:#16293b;max-width:720px;margin:auto;padding:5%;overflow-wrap:anywhere}h1{font-size:21px}h2,h3{font-size:17px;color:#07695e}section{border-top:1px solid #b5c5ce;padding:9px 0;break-inside:avoid}small{color:#425866}.cr-ok strong{color:#006558}.cr-revisit strong{color:#873805}.cr-prose{white-space:pre-wrap}@media print{body{font:10pt/1.3 sans-serif;padding:0}}</style></head>" +
      body.outerHTML +
      "</html>";
    download("feedback-" + a.id.slice(0, 8) + "-" + r.variant + ".html", html);
  }

  function review() {
    const load = picker("Open original class", false, (files) => setClass(files[0]));
    if (!active) {
      root.append(
        section(
          node("h2", "Review responses"),
          node(
            "p",
            "Open your original assignment before importing response files. The checks are recalculated here.",
          ),
          line(load, resumeReview()),
        ),
      );
      return;
    }
    const a = active;
    const code = a.id.slice(0, 8);
    const sheet = btn("Download assignment", () => classFile(a), "light");
    const submit = picker("Import responses", true, (files) => {
      const next = Classroom.collect(a, responses, files);
      responses = next;
      selected = files[0].variant;
      render(2);
    });
    root.append(line(node("strong", description(a)), load, resumeReview()));
    if (!responses.size) {
      const save = btn("Download assignment", () => classFile(a), "primary");
      const panel = section(
        node("h2", "Assignment ready"),
        node(
          "p",
          "Share class-" +
            code +
            ".json with the group. Give each learner a different number from 1 to " +
            a.size +
            ".",
        ),
        node(
          "p",
          "Learners open Solve, select their number and return a response JSON. Keep the original class file to reopen this review.",
        ),
        node("strong", "Written question"),
        node("p", a.prompt, "cr-prose"),
        save,
        btn("Try as student", () => start(a), "link lab-return"),
        node("h3", "When responses arrive"),
        submit,
      );
      split(panel, scenario(a, 1));
      return;
    }
    const saveStatus = status();
    const saveReview = btn("Save review", () => {
      try {
        const file = Classroom.reviewFile(a, responses, notes, selected);
        download("private-review-" + code + ".json", file);
        saveStatus.replaceChildren(
          node("p", "Reopen with Review → Open review.", "cr-success"),
        );
      } catch (e) {
        issue(saveStatus, e);
      }
    });
    const list = section(
      node("h2", responses.size + " of " + a.size + " received"),
      submit,
      line(saveReview, sheet),
      node(
        "small",
        "Keep the review private. It contains all responses, disclosures and notes. Share only the assignment or individual feedback.",
      ),
      saveStatus,
      node(
        "p",
        "Choose a variant to review. Counts cover only the three objective checks.",
        "advisory",
      ),
    );
    for (const slot of [...responses.keys()].sort((x, y) => x - y)) {
      const r = responses.get(slot);
      const b = btn(
        "",
        () => {
          selected = slot;
          render(2);
        },
        "cr-response",
      );
      b.setAttribute("aria-pressed", String(slot === selected));
      b.append(
        node("span", "Variant " + slot),
        node(
          "span",
          (notes.get(slot) ? "Commented · " : "") + Classroom.check(a, r).correct + "/3",
        ),
      );
      list.append(b);
    }
    const r = responses.get(selected);
    const assessed = Classroom.check(a, r);
    const context = node("details");
    context.append(node("summary", "View assigned case"), scenario(a, selected));
    const help = node("details");
    help.append(
      node("summary", "Self-reported AI assistance"),
      node("p", Learning.disclosureText(assessed.ai)),
      node("p", assessed.ai.basis, "advisory"),
      ...assessed.ai.entries.map((e) => node("div", e.task + " · " + e.role)),
    );
    const cue = node("details");
    cue.append(node("summary", "Instructor discussion guide"), node("p", topics[a.topic].cue));
    const note = written(notes.get(selected) || "", 1200, (v) => {
      notes.set(r.variant, v);
      saveStatus.replaceChildren();
      list.querySelector("[aria-pressed=true] span:last-child").textContent =
        (v ? "Commented · " : "") + assessed.correct + "/3";
    });
    const pane = section(
      line(
        node("strong", "Variant " + selected),
        btn("Export feedback", () => exportFeedback(a, r)),
      ),
      context,
      worked(a, r),
      cue,
      help,
      field("Instructor feedback", note),
      node(
        "small",
        "Export a printable HTML for this learner before closing. The disclosure stays out of the feedback file.",
      ),
    );
    split(list, pane);
    list.parentNode.classList.add("cr-review");
  }

  return { open: () => render() };
})();
