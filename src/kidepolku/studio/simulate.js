"use strict";

// From one record to a result: review the preparation, choose the surroundings, run.
// The three steps share one page. No step ever clears the choices of another.
const StudioSimulate = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);
  const say = (tag, text, ...values) => node(tag, t(text, ...values));
  const raw = (tag, text, cls = "") => {
    const item = node(tag, text, ("raw " + cls).trim());
    item.dir = "ltr";
    return item;
  };
  const told = (tag, text, cls = "") => StudioText.told(tag, text, cls);
  const what = { chosen: "Chosen", assigned: "Assigned", predicted: "Predicted", removed: "Removed",
    added: "Added", kept: "Kept" };
  const origins = { experimental: "Experimental structure", predicted: "Predicted model, not an experiment",
    calculated: "Calculated shape", given: "Your file" };
  const whole = (n) => Number(n).toLocaleString("en-US", { maximumFractionDigits: 0 });
  const LIMIT = 4 * 1024 ** 2;

  // One preparation. It stays here until another record is chosen.
  let state = null, parts = {}, view = null, timer = 0;

  const fresh = (source, label) => ({ source, label, answer: null, choices: {}, good: {}, medium: null, study: null,
    working: "", failed: "", job: null, result: null, asked: 0, busy: false, again: false });

  function defaults(record) {
    const large = record.kind === "protein";
    // A protein in water takes minutes to hours. Start with one engine, the fastest first.
    const ready = ["GROMACS", "OpenMM"].find((e) => !demo && catalog?.providers[e] && !catalog.providers[e].reason);
    return { water: "TIP3P", neutralize: true, salt: large ? 0.15 : 0, padding: 1,
      temperature: 300, pressure: 1, time: 20, engine: (large && ready) || "all" };
  }

  // ---- requests

  async function start(source, label = "") {
    if (state && JSON.stringify(state.source) === JSON.stringify(source)) return open();
    const mine = state = fresh(source, label);
    open();
    try { mine.answer = await api("simulate-open", { source }); }
    catch (e) { mine.failed = e.message; }
    if (state !== mine) return;
    if (mine.answer) {
      mine.medium = defaults(mine.answer.record);
      setup();
      study();
    } else refused();
  }

  // One request at a time. A choice made meanwhile is sent with the next one.
  async function prepare(setting, value) {
    const mine = state;
    mine.choices[setting] = value;
    if (mine.busy) { mine.again = true; return; }
    mine.busy = true;
    mine.study = null;
    ++mine.asked;
    status(t("Preparing again…"));
    running();
    try {
      do {
        mine.again = false;
        const sent = { ...mine.choices };
        mine.answer = await api("simulate-review", { ticket: mine.answer.ticket, choices: sent });
        mine.good = sent;
      } while (mine.again && state === mine);
      mine.failed = "";
    } catch (e) {
      mine.choices = { ...mine.good };
      mine.failed = e.message;
    }
    mine.busy = false;
    if (state !== mine) return;
    review(setting);
    study();
  }

  function medium() {
    const m = { ...state.medium };
    // Ions have parameters for water only.
    if (!m.water) Object.assign(m, { neutralize: false, salt: 0 });
    return m;
  }

  async function study() {
    clearTimeout(timer);
    const mine = state, turn = ++mine.asked;
    mine.study = null;
    mine.trouble = "";
    if (!mine.answer.ok || mine.busy) { running(); return; }
    mine.working = t("Checking…");
    running();
    let found;
    try { found = await api("simulate-study", { ticket: mine.answer.ticket, medium: medium() }); }
    catch (e) { mine.trouble = e.message; }
    if (state !== mine || turn !== mine.asked) return;
    mine.working = "";
    mine.study = found || null;
    running();
  }

  async function run() {
    const mine = state, ticket = mine.study?.check.ticket;
    if (!ticket) return;
    parts.go.disabled = true;
    try { mine.job = (await api("language-run", { ticket })).job; }
    catch (e) {
      await study(); // The check is made again, so the button works once the reason is gone.
      mine.trouble = e.message;
      running();
      return;
    }
    watch(mine);
  }

  function watch(mine) {
    const out = outcome();
    StudioLanguage.follow(mine.job, out, (answer) => {
      mine.job = null;
      mine.result = answer.results ? answer : null;
      if (state === mine) {
        parts.seen.hidden = !parts.after.hidden || !answer.results;
        study(); // A ticket is good for one run.
      }
      if (StudioPages.now() !== "simulate-page" || state !== mine)
        announce(mine.answer.record.title + " · " + t(answer.results ? "Results ready" : answer.stopped ? "Stopped" : "Run failed"),
          () => (state === mine ? open() : StudioResults.open()));
    });
  }

  // ---- step 1

  // A long text shows its first sentence. The rest is one click away.
  function brief(tag, text) {
    const all = StudioText.say(text);
    if (all.length < 150) return [told(tag, text)];
    const at = all.search(/[.:;] /) + 1 || 120;
    const head = told(tag, text), more = node("details", "", "sim-rest"), rest = told("p", text);
    head.textContent = all.slice(0, at);
    rest.textContent = all.slice(at).trim();
    more.append(say("summary", "Details"), rest);
    return [head, more];
  }

  function control(option) {
    const { setting, type, values, value } = option;
    const change = (v) => prepare(setting, v);
    const id = "sim-" + setting.replace(/\W/g, "-");
    const label = node("label");
    if (type === "one") {
      const pick = node("select");
      values.forEach(([, text], i) => pick.add(new Option(StudioText.say(text), i)));
      pick.value = values.findIndex(([v]) => v === value);
      pick.id = id;
      pick.onchange = () => change(values[Number(pick.value)][0]);
      label.append(told("span", option.label), pick);
    } else if (type === "number") {
      const field = node("input");
      Object.assign(field, { type: "number", min: values[0], max: values[1], step: values[2], value, id });
      field.dir = "ltr";
      field.onchange = () => { if (field.reportValidity() && field.value !== "") change(field.valueAsNumber); };
      label.append(told("span", option.label), field);
    } else if (type === "yes") {
      const tick = node("input");
      Object.assign(tick, { type: "checkbox", checked: !!value, id });
      tick.onchange = () => change(tick.checked);
      label.className = "check";
      label.append(tick, told("span", option.label));
    } else {
      const group = node("fieldset");
      group.id = id;
      group.append(told("legend", option.label));
      for (const [v, text] of values) {
        const row = node("label", "", "check"), tick = node("input");
        Object.assign(tick, { type: "checkbox", checked: value.includes(v) });
        tick.onchange = () => change([...group.querySelectorAll("input")].flatMap((x, i) => x.checked ? [values[i][0]] : []));
        row.append(tick, told("span", text));
        group.append(row);
      }
      return group;
    }
    return label;
  }

  // One decision: what it is now and why on one side, its control on the other.
  function decision(option, change) {
    const row = node("li"), text = node("div", "", "sim-text"), box = node("div", "", "sim-control");
    if (change) text.append(told("strong", change.subject), ...brief("span", change.reason));
    if (Object.hasOwn(state.choices, option.setting)) text.append(say("em", "Your choice"));
    if (text.childElementCount) row.append(text);
    // With one possible value there is nothing to choose.
    if (["one", "many"].includes(option.type) && option.values.length < 2) {
      box.append(told("span", option.label), told("strong", option.values[0]?.[1] || ""));
      box.className = "sim-text";
    } else box.append(control(option));
    if (option.help) {
      const help = node("details", "", "sim-help");
      help.append(say("summary", "About this choice"), told("p", option.help));
      box.append(help);
    }
    row.append(box);
    return row;
  }

  function changes(record) {
    const order = Object.keys(what), used = new Set(), box = node("div");
    const part = (kind, title, rows) => {
      if (!rows.length) return;
      const section = node("section"), list = node("ul");
      section.dataset.what = kind;
      list.append(...rows.slice(0, 6));
      section.append(say("h3", title), list);
      if (rows.length > 6) {
        const more = node("details"), rest = node("ul");
        rest.append(...rows.slice(6));
        more.append(say("summary", "{0} more", rows.length - 6), rest);
        section.append(more);
      }
      box.append(section);
    };
    // The control stands beside the part that it decides, and all controls come first.
    part("decisions", "You can change", record.options.map((option) => {
      const own = record.changes.filter((c) => c.setting === option.setting && (c.what !== "kept" || option.type !== "many"))
        .sort((a, b) => order.indexOf(a.what) - order.indexOf(b.what))[0];
      if (own) used.add(own);
      return decision(option, own);
    }));
    for (const kind of order) {
      const rows = record.changes.filter((c) => c.what === kind && !used.has(c)).map((c) => {
        const row = node("li"), text = node("div", "", "sim-text");
        text.append(told("strong", c.subject), ...brief("span", c.reason));
        row.append(text);
        return row;
      });
      if (kind !== "kept") part(kind, what[kind], rows);
      else if (rows.length) {
        // What stayed as it was is there for those who look for it.
        const quiet = node("details", "", "sim-kept"), list = node("ul");
        list.append(...rows);
        quiet.append(say("summary", "Kept as it was: {0}", rows.length), list);
        box.append(quiet);
      }
    }
    return box;
  }

  function problems(record) {
    const box = node("div", "", "sim-problems");
    for (const severity of ["error", "warning"])
      for (const p of record.problems.filter((x) => x.severity === severity)) {
        const item = node("div", "", "sim-problem " + severity);
        item.append(say("b", severity === "error" ? "Solve this first" : "Check this"), told("p", p.message));
        const fix = node("p", "", "sim-fix");
        fix.append(say("span", "What to do"), told("span", p.fix));
        item.append(fix);
        box.append(item);
      }
    return box;
  }

  function status(text, bad = false) {
    if (!parts.status) return;
    parts.status.textContent = text;
    parts.status.className = "sim-status" + (bad ? " error" : "");
    parts.status.hidden = !text;
    parts.review.setAttribute("aria-busy", String(!!text && !bad));
  }

  function review(focus) {
    const { record, ok, view: shape } = state.answer;
    parts.problems.replaceChildren(...problems(record).children);
    parts.changes.replaceChildren(...changes(record).children);
    view.show(shape || { text: "" });
    parts.pair.classList.toggle("bare", !shape?.text);
    // Without anything to change here, water and time would only distract.
    parts.body.classList.toggle("refused", !ok && !record.options.length);
    status(state.failed ? t("That choice was not possible, so the former one is back.") + " " + state.failed : "", true);
    if (!ok) parts.problems.append(ways());
    note();
    if (focus) {
      const field = document.getElementById("sim-" + focus.replace(/\W/g, "-"));
      (field?.tagName === "FIELDSET" ? field.querySelector("input") : field)?.focus();
    }
  }

  // A refused record is never the end of the way.
  function ways() {
    const row = node("div", "", "sim-ways"), source = state.source;
    const hit = source.key && [...rows, ...catalog.samples, ...recentCompounds.values()].find((x) => x.key === source.key);
    // The workspace calculates neutral molecules of these elements only.
    if (hit && !hit.charge && /^([HCNOF][0-9]*)+$/.test(hit.formula)) row.append(btn("Energy and geometry in the workspace", () => {
      if (document.body.dataset.profile) StudioModes.activate("general", false);
      StudioPages.show("work");
      choose(hit);
    }));
    row.append(btn("Find another record", () => StudioDatabases.page()), btn("Open a file", file));
    return row;
  }

  // ---- step 2

  function surroundings() {
    const m = state.medium, form = node("form", "", "sim-form");
    form.onsubmit = (e) => e.preventDefault();
    const later = () => { clearTimeout(timer); ++state.asked; state.study = null; state.working = t("Checking…"); running(); timer = setTimeout(study, 450); };
    const field = (key, title, control, cls = "") => {
      const label = node("label", "", cls);
      control.id = "medium-" + key;
      if (cls === "check") label.append(control, say("span", title));
      else label.append(say("span", title), control);
      form.append(label);
      return control;
    };
    const number = (key, title, min, max, step) => {
      const x = node("input");
      Object.assign(x, { type: "number", min, max, step: "any", value: m[key] });
      x.dir = "ltr";
      x.oninput = () => {
        const good = x.value !== "" && x.checkValidity();
        x.setAttribute("aria-invalid", String(!good));
        if (!good) { clearTimeout(timer); ++state.asked; state.study = null; state.working = "";
          state.trouble = t("{0}: use a number from {1} to {2}.", t(title), min, max); running(); return; }
        m[key] = x.valueAsNumber;
        later();
      };
      return field(key, title, x);
    };
    const pick = (key, title, pairs) => {
      const x = node("select");
      for (const [v, text] of pairs) x.add(new Option(t(text), v));
      x.value = m[key] ?? "";
      x.onchange = () => { m[key] = x.value || null; note(); later(); };
      return field(key, title, x);
    };
    pick("water", "Water", [["TIP3P", "TIP3P water"], ["SPC/E", "SPC/E water"], ["SPC", "SPC water"], ["", "No water (vacuum)"]]);
    pick("engine", "Engine", [["all", "All installed engines"], ["LAMMPS", "LAMMPS"], ["OpenMM", "OpenMM"], ["GROMACS", "GROMACS"]]);
    number("temperature", "Temperature (K)", 1, 1000);
    number("pressure", "Pressure (bar)", 0.001, 10000);
    number("salt", "Salt, NaCl (mol/L)", 0, 5);
    number("padding", "Water around it (nm)", 0.5, 5);
    number("time", "Time (ps)", 0.1, 1000000);
    const tick = node("input");
    Object.assign(tick, { type: "checkbox", checked: m.neutralize });
    tick.onchange = () => { m.neutralize = tick.checked; note(); later(); };
    field("neutralize", "Balance the charge", tick, "check");
    parts.balance = node("small", "", "sim-balance");
    form.append(parts.balance);
    parts.form = form;
    return form;
  }

  // What the present record and the surroundings mean together.
  function note() {
    if (!parts.form) return;
    const m = state.medium, dry = !m.water;
    for (const key of ["pressure", "salt", "neutralize"]) {
      const x = parts.form.querySelector("#medium-" + key);
      x.disabled = dry;
      x.closest("label").classList.toggle("off", dry);
    }
    const net = state.answer.record.molecules.reduce((n, x) => n + x.charge * x.count, 0);
    parts.balance.textContent = dry ? t("Ions need water.") : !net ? t("The charge is 0. Nothing is added.")
      : m.neutralize ? t(net > 0 ? "The charge is {0}. {1} chloride ions are added." : "The charge is {0}. {1} sodium ions are added.", "\u2066" + (net > 0 ? "+" : "−") + Math.abs(net) + "\u2069", Math.abs(net))
        : t("The charge stays {0}. A box with a net charge gives a wrong pressure and energy.", "\u2066" + net + "\u2069");
  }

  // ---- step 3

  const time = (s) => s < 90 ? t("about {0} s", Math.max(1, Number(s.toPrecision(1)))) : s < 5400 ? t("about {0} min", Math.round(s / 60))
    : t("about {0} h", (s / 3600).toFixed(1));

  function running() {
    const out = parts.run;
    if (!out) return;
    const s = state, found = s.study;
    parts.go.disabled = !found?.check.ticket || !!s.job;
    if (!s.answer.ok) { out.replaceChildren(say("p", "Solve the red points of step 1 first.")); return; }
    const items = [];
    if (s.trouble) items.push(told("div", s.trouble, "error"));
    if (s.working || s.busy) items.push(say("p", s.busy ? "Preparing again…" : "Checking…"));
    if (found) {
      const { check } = found;
      const size = node("p", "", "sim-size");
      size.append(raw("b", whole(found.atoms)), say("span", "atoms"), raw("b", found.box_nm.map((x) => x.toFixed(1)).join(" × ") + " nm"));
      items.push(size);
      if (found.estimates.length) {
        const table = node("table", "", "sim-times");
        for (const e of found.estimates) {
          const row = node("tr");
          row.append(raw("th", e.engine), node("td", time(e.seconds)));
          table.append(row);
        }
        if (found.estimates.length > 1) {
          const row = node("tr", "", "sum");
          row.append(say("th", "One after the other"), node("td", time(found.estimates.reduce((n, e) => n + e.seconds, 0))));
          table.append(row);
        }
        items.push(table, say("small", "A rough guess for this computer."));
      }
      const loud = check.findings.filter((f) => f.severity !== "ok");
      for (const f of loud.sort((a, b) => (a.severity > b.severity ? 1 : -1))) {
        const box = node("div", "", "sim-problem " + f.severity);
        box.append(told("p", f.message));
        if (f.fix) box.append(told("p", f.fix, "sim-fix"));
        items.push(box);
      }
      if (check.missing.length) {
        const box = node("div", "", "sim-problem error");
        box.append(say("b", "Not installed"), raw("p", check.missing.join(", ")),
          btn("Engines", () => StudioEngines.open()));
        items.push(box);
      }
      const text = node("details");
      const quiet = check.findings.filter((f) => f.severity === "ok");
      text.append(say("summary", "Study as text, {0} checks passed", quiet.length), raw("pre", found.text));
      const row = node("div", "", "sim-ways");
      row.append(btn("Open in the editor", () => StudioLanguage.open(found.text)),
        btn("Save study", () => download(s.answer.record.name + ".study", found.text)));
      text.append(row);
      items.push(text);
    }
    out.replaceChildren(...items);
  }

  // ---- the page

  function leave() {
    if (parts.after && !parts.after.hidden) { result(false); return; }
    StudioPages.back();
  }

  function heading() {
    const { record } = state.answer || {}, head = node("header", "", "sim-head"), text = node("div");
    text.append(raw("h1", record?.title || state.label || ""));
    if (record) {
      const line = node("p");
      // "Your file" already says where a local file comes from.
      const { database, id } = record.source;
      line.append(raw("span", id && database !== "local file" ? database + " " + id : id || database),
        node("span", t(origins[record.source.origin]), "sim-origin " + record.source.origin));
      text.append(line);
    }
    const close = node("button", "", "icon");
    close.type = "button";
    close.title = t("Close");
    close.setAttribute("aria-label", t("Close"));
    const cross = node("i");
    cross.dataset.i = "close";
    icon(cross);
    close.append(cross);
    close.onclick = () => StudioPages.back();
    parts.seen = btn("Show the result", () => result(true));
    parts.seen.hidden = !state.result && !state.job;
    head.append(text, parts.seen, close);
    return head;
  }

  function step(number, title, ...items) {
    const box = node("section", "", "sim-step"), head = node("h2");
    head.append(node("span", String(number), "sim-number"), say("span", title));
    box.append(head, ...items);
    return box;
  }

  function setup() {
    const root = $("simulate-page");
    view?.end();
    parts = {};
    const glass = node("div", "", "sim-view");
    parts.status = node("p", "", "sim-status");
    parts.status.setAttribute("role", "status");
    parts.problems = node("div", "", "sim-problems");
    parts.changes = node("div", "", "sim-changes");
    parts.pair = node("div", "", "sim-pair");
    parts.pair.append(glass, parts.changes);
    parts.review = step(1, "Review", parts.status, parts.problems, parts.pair);
    parts.run = node("div", "", "sim-check");
    parts.run.setAttribute("aria-live", "polite");
    parts.go = btn("Run", run, "primary");
    parts.go.id = "sim-run";
    const side = node("div", "", "sim-side"), last = node("div", "", "sim-go");
    last.append(parts.go);
    side.append(step(2, "Surroundings", surroundings()), step(3, "Run", parts.run, last));
    parts.body = node("div", "", "sim-body");
    parts.body.append(parts.review, side);
    parts.after = node("div", "", "sim-after");
    parts.after.hidden = true;
    root.replaceChildren(heading(), parts.body, parts.after);
    view = StudioBox.still(glass, t("Structure of {0}", state.answer.record.title));
    review();
    running();
    root.scrollTop = 0;
  }

  function result(shown) {
    parts.after.hidden = !shown;
    parts.body.hidden = shown;
    parts.seen.hidden = shown || (!state.result && !state.job);
    $("simulate-page").scrollTop = 0;
    (shown ? parts.after.querySelector("button") : parts.go).focus();
  }

  function outcome() {
    const back = btn("Back to the setup", () => result(false), "link result-back");
    const out = node("div", "", "lang-panel result-view");
    parts.after.replaceChildren(back, out);
    result(true);
    return out;
  }

  function refused() {
    const root = $("simulate-page");
    parts = {};
    const box = node("div", "", "sim-problem error");
    box.append(say("b", "This record could not be opened"), told("p", state.failed));
    const row = ways(), { source, label } = state;
    if (source.database) row.prepend(btn("Try again", () => { state = null; start(source, label); }));
    root.replaceChildren(heading(), box, row);
  }

  function waiting() {
    parts = {};
    const box = node("div", "", "sim-wait");
    box.setAttribute("role", "status");
    box.append(node("progress"), say("p", "Reading the record and preparing it. This can take a minute."));
    $("simulate-page").replaceChildren(heading(), box);
  }

  function empty() {
    parts = {};
    const head = node("section", "", "find-head");
    head.append(say("h1", "What do you want to simulate?"), StudioDatabases.box());
    const mix = node("p", "", "find-note");
    mix.append(say("span", "A mixture of several liquids?"), btn("Build it on the first page", () => {
      StudioHome.open();
      document.querySelector(".home-build").scrollIntoView();
    }, "link"));
    $("simulate-page").replaceChildren(head, mix);
    StudioDatabases.focus($("simulate-page"));
  }

  function open() {
    if ($("modal").open) $("modal").close();
    StudioPages.show("simulate-page");
    if (demo) $("simulate-page").replaceChildren(say("p", "Start the installed app to search and simulate."), raw("pre", "kidepolku studio"));
    else if (!state) empty();
    else if (!state.answer && !state.failed) waiting();
    else if (!state.answer) refused();
    else if (!parts.body) setup();
  }

  function file() {
    const input = node("input");
    Object.assign(input, { type: "file", accept: ".pdb,.ent,.sdf,.mol,.smi" });
    input.onchange = () => { if (input.files[0]) take(input.files[0]); };
    input.click();
  }

  // Read one file of the researcher. The workspace sends proteins here as well.
  async function take(item) {
    if (!item.size || item.size > LIMIT) {
      state = fresh({}, item.name);
      state.failed = t("Choose a file of at most {0} MB.", 4);
      open();
      return;
    }
    start({ database: "local file", name: item.name, text: await item.text() }, item.name);
  }

  // The labels are written again in the other language. Every choice stays.
  function redraw() {
    const page = $("simulate-page");
    if (!page.childElementCount) return;
    if (!state) { empty(); return; }
    if (!state.answer) { if (state.failed) refused(); else waiting(); return; }
    const shown = parts.after && !parts.after.hidden;
    if (parts.after?.lastChild) parts.after.lastChild.watcher = null;
    const { job, result: last } = state;
    setup();
    if (job) watch(state);
    else if (last) StudioLanguage.results(outcome(), last);
    if ((job || last) && !shown) result(false);
  }

  document.addEventListener("keydown", (e) => {
    if (e.key !== "Escape" || e.defaultPrevented || StudioPages.now() !== "simulate-page") return;
    if (document.querySelector("dialog[open]")) return;
    leave();
  });
  return { open, start, file, take, redraw };
})();
