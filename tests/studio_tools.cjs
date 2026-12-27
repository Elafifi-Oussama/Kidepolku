// Optional browser test of the first page, the tools of the engines and the box in 3D.
"use strict";
const { chromium } = require("playwright");
const { spawn } = require("node:child_process");
const assert = require("node:assert/strict");
const { mkdtempSync } = require("node:fs");
const { tmpdir } = require("node:os");
const { join } = require("node:path");
const { createInterface } = require("node:readline");

// The lowest contrast of all visible text, so nothing is shown in the colour of its background.
const faint = () => {
  const luminance = (c) => c.slice(0, 3).map((v) => (v /= 255) <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4)
    .reduce((n, v, i) => n + v * [0.2126, 0.7152, 0.0722][i], 0);
  const parse = (text) => (text.match(/[\d.]+/g) || []).map(Number);
  const found = [];
  const walk = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  while (walk.nextNode()) {
    const e = walk.currentNode.parentElement;
    if (!walk.currentNode.data.trim() || !e.checkVisibility() || e.closest("svg, script, style, :disabled, option")) continue;
    let back = [255, 255, 255];
    for (let p = e; p; p = p.parentElement) {
      const c = parse(getComputedStyle(p).backgroundColor);
      if (c.length === 3 || c[3] > 0.9) { back = c; break; }
    }
    const [a, b] = [luminance(parse(getComputedStyle(e).color)), luminance(back)];
    const ratio = (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);
    if (ratio < 4.4) found.push(ratio.toFixed(2) + " " + e.tagName + "." + e.className + " " + walk.currentNode.data.trim().slice(0, 40));
  }
  return found;
};

(async () => {
  const root = mkdtempSync(join(tmpdir(), "studio-tools-"));
  const server = spawn("kidepolku", ["studio", "--offline", "--output", root], { stdio: ["ignore", "pipe", "inherit"] });
  let browser;
  let failed = 1;
  try {
    let url;
    for await (const line of createInterface({ input: server.stdout }))
      if (line.startsWith("http://127.0.0.1:")) { url = line.replace("/home#", "/#"); break; }
    browser = await chromium.launch({ executablePath: process.env.CHROMIUM,
      args: ["--use-gl=swiftshader", "--enable-webgl", "--ignore-gpu-blocklist"] });
    const p = await browser.newPage({ reducedMotion: "reduce", viewport: { width: 1440, height: 900 } });
    const errors = [];
    p.on("pageerror", (e) => errors.push(e.message));
    p.on("console", (m) => { if (m.type() === "error" && !/400/.test(m.text())) errors.push(m.text()); });
    const snap = async (name) => { if (process.env.SHOTS) await p.screenshot({ path: join(process.env.SHOTS, name + ".png") }); };
    const clear = async (where) => assert.deepEqual(await p.evaluate(faint), [], "faint text on " + where);
    // Everything but the four pages is in the More menu.
    const more = async (id) => { await p.click("#more"); await p.click(id); };
    // The Start menu opens the first page. The printed link still opens the workspace.
    await p.goto(url);
    await p.waitForSelector("#toolbox-tab:not([disabled])", { state: "attached" });
    assert.ok(await p.isVisible("main"));
    await p.goto(url.replace("/#", "/home#"));
    await p.waitForSelector(".home-more");
    assert.ok(!(await p.isVisible("main")));
    // The search field and the form come first. Engines and topics are folded below.
    assert.ok(await p.isVisible(".find-line input") && await p.isVisible("#build-go"));
    assert.ok(!(await p.isVisible(".home-engines")));
    assert.match(await p.textContent(".home-engines"), /GROMACS/);
    await clear("the first page");
    await snap("home");
    // The form writes the study and has it checked.
    await p.click("text=Add a molecule");
    await p.selectOption(".home-molecule >> nth=1 >> select", "own");
    await p.fill(".home-molecule >> nth=1 >> [aria-label='SMILES']", "CO");
    await p.fill(".home-molecule >> nth=1 >> [aria-label='Name of the molecule']", "methanol");
    await p.fill(".home-molecule >> nth=0 >> input", "150");
    await p.fill(".home-molecule >> nth=1 >> input", "4");
    await p.selectOption("#build-ensemble", "NVT");
    assert.ok(!(await p.isVisible("#build-pressure")));
    await p.fill("#build-time", "2");
    await p.fill("#build-cutoff", "0.7");
    const msd = await p.locator("#build-msd").count();
    if (msd) await p.check("#build-msd");
    const text = await p.textContent(".home-text pre");
    assert.match(text, /molecule methanol: 4\n {2}smiles: CO/);
    await p.click("#build-go");
    await p.waitForSelector(".fluid-findings", { timeout: 60000 });
    assert.equal(await p.inputValue("#study-text"), text);
    await p.click("#study-native");
    await p.waitForSelector(".lang-files");
    await p.click(".lang-files summary >> nth=1");
    await clear("the native files");
    // The run shows its progress and then the box and the tool.
    await p.click("#study-run");
    await p.waitForSelector(".lang-now:has-text('%')", { timeout: 60000 });
    await p.waitForSelector("h3:has-text('The box in 3D')", { timeout: 240000 });
    if (msd) assert.match(await p.textContent(".lang-panels"), /D\[ water_O\] = [\d.]+/);
    await p.click(".lang-panel[data-tab='results'] .lang-engines button >> nth=0");
    await p.waitForSelector(".box-glass canvas");
    await p.click(".box-bar button");
    await p.waitForFunction(() => document.querySelector(".box-bar input").value > 1);
    await p.click(".box-bar button");
    await clear("the results");
    await snap("results");
    // The list answers in both languages and says how each tool is used.
    await more("#toolbox-tab");
    await p.fill("#tool-search", "لزوجة");
    await p.waitForSelector(".tool-row:has-text('tcaf')");
    await p.click("#toolbox .tool-chip:has-text('Free energy')");
    await p.waitForSelector(".tool-row:has-text('wham')");
    await clear("the tools");
    await p.fill("#tool-search", "mie/cut");
    await p.click(".tool-row:has-text('mie/cut') >> nth=0");
    await p.waitForSelector(".tool-detail pre:has-text('native LAMMPS:')");
    await p.click("text=Put it into my study");
    await p.waitForSelector("#study-text:visible");
    assert.match(await p.inputValue("#study-text"), /native LAMMPS:\n {2}pair_style mie\/cut \nengine: all\n$/);
    if (msd) {
      await more("#toolbox-tab");
      await p.fill("#tool-search", "hbond");
      await p.click(".tool-row:has-text('GROMACS · command') >> nth=0");
      await p.waitForSelector("#tool-run");
      assert.equal(await p.inputValue("#tool-options"), "-r water -t water");
      await p.click("#tool-run");
      await p.waitForSelector(".tool-out .fluid-chart", { timeout: 60000 });
      assert.match(await p.textContent(".tool-out"), /150 acceptors and 150 donors/);
      await p.fill("#tool-options", "-o /tmp/x.ndx");
      await p.click("#tool-run");
      await p.waitForSelector(".tool-out .error:has-text('without a folder')");
      await clear("a tool");
      await snap("tool");
    }
    await p.click("#speech");
    await p.waitForSelector("h1:has-text('كل أدوات المحركات')");
    await clear("the tools in Arabic");
    await p.click(".brand");
    await p.waitForSelector("h1:has-text('ابحث عن جزيء أو بروتين')");
    await p.click(".home-last .result-line");
    await p.waitForSelector("h3:has-text('الصندوق بشكل ثلاثي الأبعاد')");
    for (const page of ["#toolbox-tab", ".brand"]) {
      if (page === "#toolbox-tab") await more(page);
      else await p.click(page);
      for (const width of [360, 768, 1024, 1280, 1440]) {
        await p.setViewportSize({ width, height: 850 });
        const over = await p.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
        assert.ok(over <= 1, page + " at " + width + " px overflows by " + over);
        if (width === 360) await snap("phone" + page.replace(/\W/g, ""));
      }
    }
    // A three-body term that is cut too early is found before the run and shown after it.
    const xenon = (reach) => "study: simulation\nmolecule xe: 108\n  atoms: element sigma[nm] epsilon[K]\n" +
      "    Xe 0.396 228\ndensity: 2.8 g/cm3\ncutoff: 0.95 nm\ntail: no\ntemperature: 170 K\ntimestep: 5 fs\n" +
      "ensemble: NVE\ntime: 1 ps\nengine: LAMMPS\nnative LAMMPS:\n  pair_style hybrid/overlay lj/cut 9.5 atm 9.5 " + reach +
      "\n  pair_coeff 1 1 lj/cut 0.45307 3.96\n  pair_coeff * * atm 1 80000\n";
    await more("#language-tab");
    for (const [reach, box, words] of [["9.5", ".lang-note", "القوى متوافقة مع الطاقة"], ["6.0", ".error", "القوى لا تتوافق مع الطاقة"]]) {
      await p.fill("#study-text", xenon(reach));
      await p.click("#study-check");
      await p.click("text=افحص الأسطر الأصلية");
      await p.waitForSelector(".lang-panel[data-tab='check'] " + box + ":has-text('" + words + "')", { timeout: 60000 });
      await clear("the general check");
      await snap("effect-" + reach);
    }
    await p.click("#study-run");
    await p.waitForSelector(".lang-panel[data-tab='results'] .error:has-text('" + "القوى لا تتوافق مع الطاقة" + "')", { timeout: 120000 });
    await snap("effect-results");
    await more("#work");
    assert.ok(await p.isVisible("main"));
    assert.deepEqual(errors, []);
    console.log("Tools page passed.");
    failed = 0;
  } catch (e) {
    console.error(e);
  } finally {
    await browser?.close();
    server.kill("SIGTERM");
    process.exit(failed);
  }
})();
