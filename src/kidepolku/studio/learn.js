"use strict";

// Local formative practice. The scorer receives answers only, never disclosures.
const Learning = (() => {
  // examples/water.pdb in nm. This is a fixed teaching example, independent of the workspace.
  const water = {
    symbols: ["O", "H", "H"],
    points: [
      [0, 0, 0],
      [0.0968, 0.0001, 0],
      [-0.0212, 0.0948, 0],
    ],
    bonds: [
      [1, 2],
      [1, 3],
    ],
  };

  function exercises(duration) {
    return [
      {
        topic: "Molecular geometry",
        prompt: "Select the three atoms in order to measure the H–O–H angle.",
        context: "Water · Drag to rotate. Pick the atoms on the model or use the buttons below.",
        kind: "angle",
        correct: (a) => a === "H2 → O1 → H3" || a === "H3 → O1 → H2",
        why: "O1 is the vertex, so select it second. Both directions give 102.55° for this example geometry. Other water structures can differ.",
        source: "examples/water.pdb",
      },
      {
        topic: "Length units",
        prompt: "What O–H distance should you enter in nanometres?",
        context:
          "An input file reports 0.968 Å. The simulation expects nm. Keep all three significant figures.",
        kind: "number",
        unit: "nm",
        value: 0.0968,
        why: "10 Å = 1 nm. Divide 0.968 by 10 to obtain 0.0968 nm. A factor-of-ten error changes the molecular geometry.",
        source: "Unit conversion exercise",
      },
      {
        topic: "Infrared spectrum",
        prompt: "Which vibration has the greatest integrated IR intensity?",
        context:
          "Calculated water spectrum · PySCF, RHF/STO-3G. Select the corresponding line or row.",
        kind: "spectrum",
        wavenumbers: [2170.05, 4140.01, 4391.07],
        intensities: [7.238, 44.287, 29.973],
        why: "The vertical axis gives integrated intensity. The strongest line is 44.287 km/mol at 4140.01 cm⁻¹. The horizontal axis gives wavenumber.",
        source: "docs/INFRARED.md · named water, rounded harmonic values",
      },
      {
        topic: "Simulation time",
        prompt: "How many integration steps preserve the duration?",
        context:
          "Run for " +
          duration +
          " ps. You halve the timestep from 2 fs to 1 fs. Count steps, excluding the initial frame.",
        kind: "number",
        unit: "steps",
        value: duration * 1000,
        why:
          "1 ps = 1000 fs. Divide " +
          duration * 1000 +
          " fs by the new timestep of 1 fs. Halving the timestep doubles the number of steps.",
        source: "Timestep exercise",
      },
      {
        topic: "Interpreting evidence",
        prompt: "What can you conclude about the temperature?",
        context:
          "Caffeine in water · One 20 ps simulation at a 300 K target. The two halves average 285.45 K and 299.68 K. There are 401 readings but about 10 effective samples.",
        kind: "choice",
        choices: [
          "The last half is near 300 K, so equilibrium is certain.",
          "Use all 401 readings as independent measurements.",
          "Check drift and collect more data before claiming a precise mean.",
        ],
        value: 2,
        why: "The two windows differ and nearby readings are correlated. The short run cannot establish equilibrium. Kidepolku withheld the standard error.",
        source: "docs/SOLUTION.md · caffeine in water, 20 ps",
      },
    ];
  }

  function assess(q, answer) {
    switch (q.kind) {
      case "angle":
        return q.correct(answer);
      case "number":
        return Number.isFinite(answer) && answer === q.value;
      case "spectrum":
        return q.intensities[answer] === Math.max(...q.intensities);
      case "choice":
        return answer === q.value;
    }
  }

  const roles = [
    "Undeclared",
    "No AI help",
    "AI · Explanation",
    "AI · Checking",
    "AI · Draft or suggestion",
    "AI · Other help",
  ];
  const stages = [
    "Study design",
    "Input preparation",
    "Running the calculation",
    "Analysis",
    "Reporting",
  ];
  const skipped = "Not applicable";
  const limits =
    "Voluntary self-report only. Counts tasks with reported help. It cannot verify external AI use, authorship, effort or misconduct.";

  function disclosure(tasks, values, allowSkip) {
    const entries = tasks.map((task, i) => {
      const role = values[i] ?? roles[0];
      if (!roles.includes(role) && !(allowSkip && role === skipped))
        throw Error("Unknown assistance category.");
      return { task, role };
    });
    const applicable = entries.filter((e) => e.role !== skipped);
    const total = applicable.length;
    const unknown = applicable.filter((e) => e.role === roles[0]).length;
    const assisted = applicable.filter((e) => roles.slice(2).includes(e.role)).length;
    return {
      basis: limits,
      entries,
      applicable: total,
      undeclared: unknown,
      reported_assisted: assisted,
      percent_of_applicable_tasks_reporting_help:
        total && !unknown ? Math.round((1000 * assisted) / total) / 10 : null,
    };
  }

  function disclosureText(d) {
    const share = d.percent_of_applicable_tasks_reporting_help;
    return !d.applicable
      ? "No applicable tasks. No percentage available."
      : share === null
        ? d.undeclared +
          " of " +
          d.applicable +
          " applicable tasks undeclared. Percentage withheld."
        : "AI help reported for " +
          d.reported_assisted +
          " of " +
          d.applicable +
          " applicable tasks (" +
          share +
          "%).";
  }

  function disclosurePanel(tasks, values, research) {
    const box = node("section", "", "disclosure");
    const count = node("div", "", "report-count");
    count.setAttribute("role", "status");
    function refresh() {
      const d = disclosure(tasks, values, research);
      count.textContent = disclosureText(d);
    }
    box.append(
      node("h2", "AI disclosure · Optional"),
      node("p", "Choose the main type of help for each task. " + limits),
    );
    tasks.forEach((task, i) => {
      const label = node("label", task);
      const select = node("select");
      select.autocomplete = "off";
      for (const role of research ? [...roles, skipped] : roles) select.add(new Option(role, role));
      select.value = values[i] ?? roles[0];
      select.onchange = () => {
        values[i] = select.value;
        refresh();
      };
      label.append(select);
      box.append(label);
    });
    refresh();
    box.append(
      count,
      node(
        "small",
        "Stored in this tab until reload. Only shared if you export and send the file.",
      ),
    );
    return box;
  }

  // Keep the result and all native receipts byte-for-byte unchanged.
  // A fresh disk read creates a new object for the same run. Keep choices in this tab only.
  const statements = new Map();
  async function resultReport(job, values, preview) {
    const ai = disclosure(stages, values, true);
    const bytes = new TextEncoder().encode(JSON.stringify(job, null, 2));
    const hash = new Uint8Array(await crypto.subtle.digest("SHA-256", bytes));
    return {
      format: "kidepolku-disclosure-v1",
      result_type: preview ? "Recorded teaching example" : "Studio calculation",
      result_file: "kidepolku-" + job.id + ".json",
      result_sha256: Array.from(hash, (x) => x.toString(16).padStart(2, "0")).join(""),
      ai_disclosure: ai,
    };
  }

  function forResult(job) {
    const key = job.id + ":" + (job.completed_at || "legacy");
    if (!statements.has(key)) statements.set(key, []);
    const values = statements.get(key);
    const status = node("div");
    const save = btn(
      "Export disclosure JSON",
      async () => {
        try {
          const report = await resultReport(job, values, !!demo);
          download("disclosure-" + job.id + ".json", report);
        } catch {
          status.replaceChildren(
            failure(
              Error(
                "Could not link the disclosure to the result. Open Studio in a secure local browser.",
              ),
            ),
          );
        }
      },
      "primary",
    );
    modal(
      "Research record",
      node("h2", job.title + " · " + names[job.settings.engine]),
      node(
        "p",
        demo
          ? "Recorded example. Practice describing your own use of AI with this example."
          : "Describe your use of AI in this study. You can revise the statement before sharing.",
      ),
      disclosurePanel(stages, values, true),
      node(
        "p",
        "The separate file includes a SHA-256 digest of Result + provenance. The digest identifies that file only. Your original calculation stays unchanged.",
        "advisory",
      ),
      status,
      save,
      btn("Back to result", () => showResult(job), "link lab-return"),
    );
  }

  function responseText(q, answer) {
    if (q.kind === "choice") return q.choices[answer];
    if (q.kind === "number") return answer + " " + q.unit;
    if (q.kind === "spectrum")
      return q.wavenumbers[answer] + " cm⁻¹ · " + q.intensities[answer] + " km/mol";
    return answer;
  }

  function practiceReport(questions, answers, declarations) {
    if (answers.length !== questions.length) throw Error("Finish the practice questions first.");
    const items = questions.map((q, i) => ({
      task: q.topic,
      prompt: q.prompt,
      context: q.context,
      answer: responseText(q, answers[i]),
      correct: assess(q, answers[i]),
      explanation: q.why,
      source: q.source,
    }));
    return {
      format: "kidepolku-practice-v1",
      purpose:
        "Local practice with feedback. Answers and identity are unverified. Disclosures never affect the score.",
      correct: items.filter((item) => item.correct).length,
      total: items.length,
      items,
      ai_disclosure: disclosure(
        questions.map((q) => q.topic),
        declarations,
        false,
      ),
    };
  }

  function angleTask(box, change) {
    const stage = node("div", "", "compare lab-water");
    const canvas = node("canvas");
    canvas.tabIndex = 0;
    canvas.setAttribute(
      "aria-label",
      "Water. Rotate with arrow keys. Use the buttons below to select atoms in order.",
    );
    stage.append(canvas);
    const group = node("div", "", "atom-choices");
    const readout = node("output", "", "lab-measure");
    const label = (id) => water.symbols[id - 1] + id;
    const viewer = new MoleculeView(canvas, () => {
      const ids = viewer.picks;
      const order = ids.map(label).join(" → ");
      const measurement = viewer.measurement();
      readout.textContent =
        ids.length === 0
          ? "Choose the first atom"
          : order +
            (ids.length === 3
              ? "  ·  " + measurement.toFixed(2) + "°"
              : ids.length === 2
                ? "  ·  " + measurement
                : "");
      controls.forEach((b, i) => b.setAttribute("aria-pressed", String(ids.includes(i + 1))));
      change(ids.length === 3 ? order : null);
    });
    const controls = water.symbols.map((_, i) => btn(label(i + 1), () => viewer.select(i + 1)));
    group.append(
      ...controls,
      btn("Clear", () => viewer.load(water), "link"),
    );
    box.append(stage, group, readout);
    viewer.labels = true;
    viewer.load(water);
  }

  function choiceTask(box, q, change) {
    const spectrum = q.kind === "spectrum";
    const choices = spectrum ? q.intensities : q.choices;
    const buttons = choices.map((_, i) => btn(responseText(q, i), () => choose(i), "lab-choice"));
    function choose(i) {
      buttons.forEach((b, j) => b.setAttribute("aria-pressed", String(i === j)));
      box
        .querySelectorAll("[data-mode-id]")
        .forEach((line) => line.classList.toggle("chosen", Number(line.dataset.modeId) === i));
      change(i);
    }
    if (spectrum) {
      box.append(node("strong", "Integrated intensity · km/mol"), infraredChart(q, choose));
    }
    box.append(...buttons);
  }

  const freshAttempt = (duration) => ({
    duration,
    questions: exercises(duration),
    answers: [],
    declarations: [],
  });
  let attempt;
  function open() {
    if (!attempt) attempt = freshAttempt(20);
    const { questions, answers, declarations } = attempt;
    if (answers.length === questions.length) {
      summary(questions, answers, declarations);
      return;
    }
    const index = answers.length;
    const q = questions[index];
    const box = node("section", "", "lab");
    const progress = node("div", "", "lab-progress");
    for (let i = 0; i < questions.length; i++)
      progress.append(node("span", "", i <= index ? "active" : ""));
    const title = node("h2", q.prompt);
    title.tabIndex = -1;
    const exercise = node("div");
    const footer = node("div");
    let answer = null;
    const check = btn(
      "Check answer",
      () => {
        if (answer === null || answers.length !== index) return;
        answers.push(answer);
        const ok = assess(q, answer);
        const feedback = node("div", "", ok ? "lab-feedback" : "lab-feedback revisit");
        feedback.append(
          node("strong", ok ? "Correct" : "Review this concept"),
          node("p", "Your answer · " + responseText(q, answer)),
          node("div", q.why),
        );
        exercise.replaceChildren(feedback);
        const next = btn(
          answers.length === questions.length ? "See practice report" : "Next question",
          open,
          "primary",
        );
        footer.replaceChildren(next);
        next.focus({ preventScroll: true });
        $("modal").scrollTop = 0;
      },
      "primary",
    );
    check.disabled = true;
    function change(value) {
      answer = value;
      check.disabled = answer === null;
    }
    footer.append(check);
    box.append(
      node(
        "div",
        "Question " + (index + 1) + " of " + questions.length + "  ·  " + q.topic,
        "lab-step",
      ),
      progress,
      title,
      node("p", q.context),
      exercise,
      footer,
      node("small", "Local practice · No code or engine required. Progress clears on reload."),
    );
    modal("Learn · Simulation basics", box);
    if (q.kind === "angle") angleTask(exercise, change);
    else if (q.kind === "number") {
      const label = node("label", "Your answer (" + q.unit + ")", "editor lab-number");
      const input = node("input");
      input.type = "number";
      input.step = "any";
      input.inputMode = "decimal";
      input.autocomplete = "off";
      input.oninput = () =>
        change(Number.isFinite(input.valueAsNumber) ? input.valueAsNumber : null);
      input.onkeydown = (e) => {
        if (e.key === "Enter") check.click();
      };
      label.append(input);
      exercise.append(label);
    } else choiceTask(exercise, q, change);
    title.focus({ preventScroll: true });
  }

  const discussion =
    "If you save readings twice as often over the same simulation time, will you have twice as many independent samples? Explain your reasoning.";

  // Serialize only the practice record. Never include a Studio URL, script or tab state.
  function printable(report) {
    const body = node("body");
    body.append(
      node("strong", "Kidepolku Studio  /  Learn"),
      node("h1", "Simulation basics · " + report.correct + " of " + report.total + " correct"),
      node("p", report.purpose),
    );
    report.items.forEach((item, i) => {
      const row = node("section");
      row.append(
        node("h2", i + 1 + ". " + item.task + (item.correct ? " · Correct" : " · Review")),
        node("div", item.context + " " + item.prompt),
        node("strong", "Response · " + item.answer),
        node("div", item.explanation),
      );
      body.append(row);
    });
    const ai = report.ai_disclosure;
    const statement = node("section");
    statement.append(
      node("h2", "Optional AI disclosure"),
      node("div", ai.basis),
      node("strong", disclosureText(ai)),
    );
    for (const entry of ai.entries) statement.append(node("div", entry.task + " · " + entry.role));
    body.append(statement, node("h2", "Discuss with your instructor"), node("div", discussion));
    return `<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Kidepolku · Practice report</title>
<style>
body{max-width:720px;margin:auto;padding:5%;font:15px/1.5 system-ui;color:#17283d}
h1{font-size:1.55em;margin:8px 0} h2{font-size:1.08em;margin:0 0 4px;color:#006558}
strong{display:block;color:#006558} section{border-top:1px solid #c5d2db;padding:12px 0;break-inside:avoid}
@page{margin:14mm} @media print{body{padding:0;font:10pt/1.3 sans-serif}section{padding:7px 0}}
</style></head>${body.outerHTML}</html>`;
  }

  function summary(questions, answers, declarations) {
    const report = () => practiceReport(questions, answers, declarations);
    const result = report();
    const box = node("section", "", "lab");
    const title = node("h2", result.correct + " of " + result.total + " correct", "lab-score");
    title.tabIndex = -1;
    box.append(title, node("p", result.purpose));
    for (const item of result.items) {
      const row = node("details", "", "lab-review");
      row.append(
        node("summary", (item.correct ? "Correct" : "Review") + " · " + item.task),
        node("p", item.prompt),
        node("p", "Your answer · " + item.answer),
        node("p", item.explanation),
        node("small", item.source),
      );
      box.append(row);
    }
    box.append(
      node("h3", "Discuss with your instructor"),
      node("p", discussion),
      disclosurePanel(
        questions.map((q) => q.topic),
        declarations,
        false,
      ),
      btn(
        "Save printable report",
        () => download("kidepolku-practice.html", printable(report())),
        "primary",
      ),
      btn(
        "Export practice report · JSON",
        () => download("kidepolku-practice.json", report()),
        "link lab-return",
      ),
      btn(
        "Start a new attempt",
        () => {
          attempt = freshAttempt(attempt.duration === 20 ? 10 : 20);
          open();
        },
        "link lab-return",
      ),
    );
    modal("Learn · Practice report", box);
    title.focus({ preventScroll: true });
  }

  return { open, forResult, exercises, practiceReport, resultReport, disclosure, disclosureText, disclosurePanel };
})();

if (typeof module !== "undefined") module.exports = Learning;
