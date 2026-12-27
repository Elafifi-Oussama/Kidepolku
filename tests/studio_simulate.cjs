// Optional browser test of the way from a search to a result, in English and Arabic.
// The answers of the simulate requests are recorded in tests/fixtures/simulate.
"use strict";
const { chromium } = require("playwright");
const { spawn } = require("node:child_process");
const assert = require("node:assert/strict");
const { mkdtempSync, readFileSync } = require("node:fs");
const { tmpdir } = require("node:os");
const { join } = require("node:path");
const { createInterface } = require("node:readline");

const read = (name) => JSON.parse(readFileSync(join(__dirname, "fixtures", "simulate", name + ".json"), "utf8"));
const cases = { "1UBQ": read("1ubq"), "1BHL": read("1bhl-gap"), Aspirin: read("aspirin"),
  Cisplatin: read("cisplatin"), Ibuprofen: read("ibuprofen"), "Sodium acetate": read("sodium-acetate") };
const result = read("result");
const words = {
  en: { solve: "Solve this first", back: "That choice was not possible", running: "Running locally", predicted: "Predicted model",
    offline: "Search", none: "Nothing found" },
  ar: { solve: "حُلّ هذا أولاً", back: "هذا الاختيار غير ممكن", running: "يعمل محلياً", predicted: "نموذج متوقَّع",
    offline: "بحث", none: "لا توجد نتائج" },
};

// In the page: Latin words that stand in Arabic text without their own direction.
const mixed = (allowed) => {
  const found = [];
  const walk = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  while (walk.nextNode()) {
    const e = walk.currentNode.parentElement;
    if (!e.checkVisibility() || e.closest("[dir=ltr], pre, script, style, svg, option, #list, #name, .raw")) continue;
    // Names and numbers between the marks for isolated text have their own direction.
    let text = walk.currentNode.data, before;
    do { before = text; text = text.replace(/[\u2066\u2067][^\u2066\u2067\u2069]*\u2069/g, ""); } while (text !== before);
    text = text.replace(new RegExp(allowed, "g"), "");
    if (/[A-Za-z]{3}/.test(text)) found.push(walk.currentNode.data.trim().slice(0, 70));
  }
  return found;
};
// The names of engines, databases, models, keys and formats are the same in every language.
const NAMES = "Kidepolku|LAMMPS|OpenMM|GROMACS|PubChem|UniProtKB|UniProt|PDBe|PDB|RCSB|AlphaFold|SMILES|InChIKey|NaCl|RMSD|TIP3P|SPC|NPT|NVT|mol|MPa|bar|English|Enter|CID|XYZ|MOL|SDF|IUPAC|JSON";
// In the page: parts of the header that lie on each other, or that do not fit.
const crowded = () => {
  const parts = [...document.querySelectorAll("header .brand, header nav button, #all-tools, #speech, #more")]
    .filter((e) => e.checkVisibility()).map((e) => [e.id || e.className, e.getBoundingClientRect(), e]);
  const found = [];
  for (const [name, box, e] of parts) {
    if (box.left < -1 || box.right > innerWidth + 1) found.push(name + " leaves the window");
    if (e.scrollWidth > e.clientWidth + 1) found.push(name + " is cut");
    for (const [other, b] of parts)
      if (name < other && box.left < b.right - 1 && b.left < box.right - 1 && box.top < b.bottom - 1 && b.top < box.bottom - 1)
        found.push(name + " lies on " + other);
  }
  return found;
};

(async () => {
  const root = mkdtempSync(join(tmpdir(), "studio-simulate-"));
  const server = spawn("kidepolku", ["studio", "--offline", "--output", root], { stdio: ["ignore", "pipe", "inherit"] });
  let browser, failed = 1;
  try {
    let url;
    for await (const line of createInterface({ input: server.stdout }))
      if (line.startsWith("http://127.0.0.1:")) { url = line.replace("/home#", "/#"); break; }
    browser = await chromium.launch({ executablePath: process.env.CHROMIUM,
      args: ["--use-gl=swiftshader", "--enable-webgl", "--ignore-gpu-blocklist"] });
    for (const lang of ["en", "ar"]) {
      const w = words[lang];
      const context = await browser.newContext({ reducedMotion: "reduce", viewport: { width: 1280, height: 720 } });
      const p = await context.newPage();
      p.setDefaultTimeout(15000);
      const errors = [], asked = [];
      p.on("pageerror", (e) => errors.push(e.message));
      p.on("console", (m) => { if (m.type() === "error" && !/400/.test(m.text())) errors.push(m.text()); });
      p.on("request", (r) => {
        if (/^https?:/.test(r.url()) && new URL(r.url()).origin !== new URL(url).origin) errors.push("External request " + r.url());
      });
      const snap = async (name) => {
        if (process.env.SHOTS) await p.screenshot({ path: join(process.env.SHOTS, `simulate-${name}-${lang}.png`) });
      };
      const plain = async (where) => {
        if (lang === "ar") assert.deepEqual(await p.evaluate(mixed, NAMES), [], "English in the Arabic page: " + where);
      };
      await p.addInitScript((l) => {
        if (!localStorage.getItem("kidepolku.studio.language")) localStorage.setItem("kidepolku.studio.language", l);
      }, lang);

      // The server stays offline. The recorded answers stand for the databases and the engines.
      const answer = (action, fn) => p.route("**/api/" + action, async (route) => {
        const data = route.request().postDataJSON();
        asked.push([action, data]);
        const found = await fn(data);
        return route.fulfill(found.error ? { status: 400, json: found } : { json: found });
      });
      await p.route("**/api/init", async (route) => {
        const session = await (await route.fetch()).json();
        await route.fulfill({ json: { ...session, offline: false } });
      });
      const hits = Object.keys(cases).filter((k) => !/^1/.test(k)).map((title, i) => ({ key: "k" + title, cid: 100 + i, title,
        iupac: title, formula: "C2H4", charge: 0, smiles: "C", inchikey: title, url: "" }));
      await answer("search", ({ query }) => {
        const rows = hits.filter((h) => h.title.toLowerCase().includes(query.toLowerCase()));
        return { rows, total: rows.length, page: 1, pages: 1 };
      });
      await answer("discover", ({ query, scope }) => {
        const rows = scope === "structures" && /^1/.test(query) ? [{ id: query, title: "ENTRY " + query, method: "X-ray diffraction" }]
          : scope === "proteins" && /ubiq|P0CG48/i.test(query) ? [{ id: "P0CG48", title: "Polyubiquitin-C", species: "Homo sapiens", length: 685, peptides: [], reviewed: true }] : [];
        return { rows, total: rows.length, next: null };
      });
      await answer("database-record", () => ({ id: "P0CG48", title: "Polyubiquitin-C", species: "Homo sapiens",
        sequence: "M".repeat(685), peptides: [], pdb: ["1UBQ", "1UBI"], evidence: [] }));
      await answer("identify", ({ query }) => ({ query: query.trim(), also: [],
        kind: /^[1-9]\w{3}$/.test(query) ? "pdb" : /^P0CG48$/.test(query) ? "uniprot" : query === "CCO" ? "smiles" : "name" }));
      let open, slow = false;
      await answer("simulate-open", ({ source }) => {
        if (source.name === "broken.pdb") return { error: "broken.pdb has no atoms. Choose another file." };
        open = cases[source.id] || cases[(source.key || "").slice(1)] || cases.Aspirin;
        return open.open;
      });
      await answer("simulate-review", async ({ choices }) => {
        if (slow) await new Promise((r) => setTimeout(r, 400));
        const found = open.reviews.find((r) => JSON.stringify(r.choices) === JSON.stringify(choices));
        return found ? found.answer : { error: "pH 9 is not recorded in this test." };
      });
      await answer("simulate-study", () => open.study);
      let polls = 0, stopped = false;
      await answer("language-run", () => { polls = 0; stopped = false; return { job: "recorded" }; });
      await answer("language-stop", () => { stopped = true; return {}; });
      await answer("language-result", () => stopped ? { stopped: true, message: "Stopped on request." } : ++polls < 3
        ? { running: true, seconds: polls, progress: { engine: "OpenMM", number: 2, engines: 3, stage: "run", fraction: 0.4 } } : result);
      // What the preparation says is told in Arabic too, not only the labels around it.
      const told = async (where) => {
        if (lang === "ar") assert.deepEqual((await p.locator(".sim-changes .raw, .sim-problems .raw").allTextContents())
          .filter((x) => x !== "pH" && !x.startsWith("openff-")), [], "not translated: " + where);
      };
      const last = (action) => asked.filter(([a]) => a === action).at(-1)?.[1];

      // The header is one calm row at every width, and every part is reachable.
      await p.goto(url.replace("/#", "/home#"));
      await p.waitForSelector(".home-more");
      for (const width of [360, 390, 768, 1000, 1024, 1280, 1366, 1536, 1600, 1707, 1920]) {
        await p.setViewportSize({ width, height: 800 });
        assert.deepEqual(await p.evaluate(crowded), [], "header at " + width);
        const over = await p.evaluate(() => document.documentElement.scrollWidth - innerWidth);
        assert.ok(over <= 1, "first page at " + width + " overflows by " + over);
      }
      await p.setViewportSize({ width: 1280, height: 720 });
      await p.click("#more");
      for (const id of ["work", "workspace-mode", "language-tab", "toolbox-tab", "open-engines", "projects", "analyze", "learn", "classroom", "help"])
        assert.ok(await p.isVisible("#" + id), id + " is missing in More");
      await plain("the menu and the first page");
      await p.keyboard.press("Escape");
      assert.ok(!(await p.isVisible("#more-menu")));
      assert.equal(await p.evaluate(() => document.activeElement.id), "more");
      await p.click("#more");
      await p.click("#help");
      assert.equal(await p.locator(".guide-steps li").count(), 5);
      await p.click("#body details summary");
      await plain("the guide");
      await p.click("#close");

      // Typing sends nothing. A protein name offers its structures and a prediction.
      const before = asked.length;
      await p.fill("#first-page .find-line input", "ubiquitin");
      await p.waitForTimeout(500);
      assert.equal(asked.length, before);
      await p.keyboard.press("Enter");
      await p.waitForSelector(".db-section[data-scope=proteins] .db-go");
      for (const width of [360, 768, 1280]) {
        await p.setViewportSize({ width, height: 720 });
        const over = await p.evaluate(() => document.documentElement.scrollWidth - innerWidth);
        assert.ok(over <= 1, "search at " + width + " overflows by " + over);
      }
      await p.click(".db-section[data-scope=proteins] .db-go");
      await p.waitForSelector(".db-structure");
      assert.match(await p.innerText(".db-structures"), new RegExp(w.predicted));
      assert.deepEqual(await p.locator(".db-structures option").allTextContents(), ["1UBQ", "1UBI"]);
      await plain("the search page");
      await snap("search");
      await p.click(".db-structure:last-child .db-go");
      await p.waitForSelector("#sim-run:not([disabled])");
      assert.deepEqual(last("simulate-open"), { source: { database: "AlphaFold DB", id: "P0CG48" } });

      // An identifier leads straight to the entry.
      await p.click("#go-search");
      await p.fill("#search-page .find-line input", "1UBQ");
      await p.keyboard.press("Enter");
      await p.click(".db-section[data-scope=structures] .db-go");
      await p.waitForSelector("#sim-run:not([disabled])");
      assert.deepEqual(last("simulate-open"), { source: { database: "RCSB PDB", id: "1UBQ" } });
      assert.match(await p.innerText(".sim-changes"), /58/);
      assert.ok(await p.isVisible(".sim-view canvas"));
      // Review, surroundings and the Run button share one laptop screen.
      const run = await p.locator("#sim-run").boundingBox();
      assert.ok(run.y + run.height <= 720, "Run is below the first screen");
      await plain("the setup");
      await told("ubiquitin");
      await snap("setup");

      // A choice in step 2 goes to the study, and a wrong number stops the run with a reason.
      await p.fill("#medium-temperature", "310");
      await p.waitForTimeout(700);
      assert.equal(last("simulate-study").medium.temperature, 310);
      await p.fill("#medium-temperature", "0");
      await p.waitForSelector(".sim-check .error");
      assert.ok(await p.isDisabled("#sim-run"));
      await p.fill("#medium-temperature", "310");
      await p.selectOption("#medium-water", "");
      await p.waitForTimeout(700);
      const dry = last("simulate-study").medium;
      assert.deepEqual([dry.water, dry.neutralize, dry.salt], [null, false, 0]);
      assert.ok(await p.isDisabled("#medium-salt"));
      await p.selectOption("#medium-water", "TIP3P");

      // A choice in step 1 keeps step 2. Two quick choices end with the last one.
      await p.fill("#sim-ph", "4");
      await p.keyboard.press("Tab");
      await p.waitForSelector(".sim-text em");
      assert.deepEqual(last("simulate-review").choices, { ph: 4 });
      assert.equal(await p.inputValue("#medium-temperature"), "310");
      assert.equal(last("simulate-study").medium.salt, 0.15);
      // A refused choice is explained, and the former one is back.
      await p.fill("#sim-ph", "9");
      await p.keyboard.press("Tab");
      await p.waitForSelector(".sim-status.error:not([hidden])");
      assert.match(await p.innerText(".sim-status"), new RegExp(w.back));
      assert.equal(await p.inputValue("#sim-ph"), "4");
      assert.equal(await p.inputValue("#medium-temperature"), "310");
      slow = true;
      await p.fill("#sim-ph", "9");
      await p.keyboard.press("Tab");
      await p.fill("#sim-ph", "4");
      await p.keyboard.press("Tab");
      await p.waitForSelector("#sim-run:not([disabled])");
      assert.equal(await p.inputValue("#sim-ph"), "4");
      slow = false;

      // Escape goes back, and nothing is lost on the way.
      await p.keyboard.press("Escape");
      assert.ok(await p.isVisible("#search-page"));
      await p.click("#go-simulate");
      assert.equal(await p.inputValue("#medium-temperature"), "310");
      assert.equal(await p.inputValue("#sim-ph"), "4");
      await p.click(".sim-head .icon");
      assert.ok(await p.isVisible("#search-page"));
      await p.goBack();
      assert.ok(await p.isVisible("#simulate-page"));

      // Run, stop, run again, and the result on the same page.
      await p.click("#sim-run");
      await p.waitForSelector(".fluid-running progress");
      assert.match(await p.innerText(".fluid-running"), new RegExp(w.running));
      assert.ok(await p.isVisible("#runs"));
      await p.click(".fluid-running button");
      await p.waitForSelector(".result-view .raw:has-text('Stopped on request.')");
      await p.keyboard.press("Escape");
      await p.waitForSelector("#sim-run:not([disabled])");
      await p.click("#sim-run");
      await p.waitForSelector(".result-view .fluid-table");
      assert.match(await p.innerText(".result-view"), /± 0\.94/);
      assert.ok(await p.isVisible(".lang-motion svg") && await p.isVisible(".lang-pair .box-glass canvas"));
      assert.ok(!(await p.isVisible("#runs")));
      await plain("the result");
      await snap("result");
      // The other language and back: the result, the setup and its choices are still here.
      await p.click("#speech");
      assert.ok(await p.isVisible(".result-view .fluid-table"));
      await p.click("#speech");
      await p.click(".result-back");
      assert.equal(await p.inputValue("#medium-temperature"), "310");
      assert.equal(await p.inputValue("#sim-ph"), "4");
      for (const width of [360, 390, 768, 1000, 1366, 1920]) {
        await p.setViewportSize({ width, height: 768 });
        for (const seen of [false, true]) {
          if (seen) await p.click(".sim-head .light");
          const over = await p.evaluate(() => [document.documentElement, document.querySelector("#simulate-page")]
            .map((e) => e.scrollWidth - e.clientWidth));
          assert.ok(over.every((v) => v <= 1), "simulate at " + width + " overflows by " + over);
          if (seen) await p.click(".result-back");
        }
      }
      await p.setViewportSize({ width: 1280, height: 720 });

      const pick = async (text) => {
        await p.click("#go-search");
        await p.fill("#search-page .find-line input", text);
        await p.keyboard.press("Enter");
        await p.click(".db-section .db-go");
        await p.waitForSelector(".sim-step");
      };
      // A refused record names the reason, the way out, and leads on.
      await pick("cisplatin");
      assert.match(await p.innerText(".sim-problem.error"), new RegExp(w.solve));
      assert.ok(!(await p.isVisible("#sim-run")));
      await told("cisplatin");
      await snap("refused");
      await p.click(".sim-ways button >> nth=0");
      assert.ok(await p.isVisible("#search-page"));
      await pick("1BHL");
      assert.equal(await p.locator(".sim-problem.error").count(), 2);
      await told("the entry with a gap");
      assert.ok(await p.isDisabled("#sim-run"));
      // An open choice blocks the run until it is made.
      await pick("ibuprofen");
      assert.ok(await p.isDisabled("#sim-run"));
      await told("ibuprofen");
      await p.selectOption("#sim-stereo", { index: 1 });
      await p.waitForSelector("#sim-run:not([disabled])");
      assert.equal(await p.locator(".sim-problem.error").count(), 0);
      await pick("sodium acetate");
      assert.equal(await p.locator("#sim-components input:checked").count(), 2);
      await pick("CCO");
      assert.deepEqual(last("simulate-open").source, { database: "SMILES", smiles: "CCO", name: "molecule" });

      // A file from the computer, first one that cannot be read.
      await p.click("#go-home");
      for (const [name, good] of [["broken.pdb", false], ["mine.pdb", true]]) {
        const chooser = p.waitForEvent("filechooser");
        await p.click("#first-page .find-file");
        await (await chooser).setFiles({ name, mimeType: "text/plain", buffer: Buffer.from("ATOM\n") });
        await p.waitForSelector(good ? ".sim-step" : "#simulate-page .sim-problem.error");
        await p.click("#go-home");
      }
      assert.deepEqual(last("simulate-open").source, { database: "local file", name: "mine.pdb", text: "ATOM\n" });
      // Nothing was found, and the list of results is empty: both say what to do.
      await p.fill("#first-page .find-line input", "zzzz");
      await p.keyboard.press("Enter");
      await p.waitForSelector(".db-section.none");
      assert.match(await p.innerText("#search-page"), new RegExp(w.none));
      await p.click("#history");
      await p.waitForSelector(".result-list button");
      await plain("the empty results");
      assert.deepEqual(errors, []);
      await context.close();
    }
    console.log("Simulate page passed in English and Arabic.");
    failed = 0;
  } catch (e) {
    console.error(e);
  } finally {
    await browser?.close();
    server.kill("SIGTERM");
    process.exit(failed);
  }
})();
