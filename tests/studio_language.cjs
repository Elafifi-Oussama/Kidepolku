// Optional browser test of the language page. Needs Node, Playwright and one engine.
"use strict";
const { chromium } = require("playwright");
const { spawn } = require("node:child_process");
const assert = require("node:assert/strict");
const { mkdtempSync, existsSync, readFileSync } = require("node:fs");
const { tmpdir } = require("node:os");
const { join } = require("node:path");
const { createInterface } = require("node:readline");
const ARGON = `study: simulation
box: 2.4 nm
cutoff: 0.9 nm
temperature: 120 K
molecule ar: 180
  atoms: element sigma[nm] epsilon[K]
    Ar 0.3405 119.8
stage warm: 1 ps
  ensemble: NVT
stage run: 4 ps
  ensemble: NVE
rdf: ar.Ar ar.Ar
engine: all
`;
(async () => {
  const root = mkdtempSync(join(tmpdir(), "studio-language-"));
  const server = spawn("kidepolku", ["studio", "--offline", "--output", root], { stdio: ["ignore", "pipe", "inherit"] });
  let browser;
  let failed = 1;
  try {
    let url;
    for await (const line of createInterface({ input: server.stdout }))
      if (line.startsWith("http://127.0.0.1:")) { url = line.replace("/home#", "/#"); break; }
    browser = await chromium.launch({ executablePath: process.env.CHROMIUM });
    const p = await browser.newPage({ reducedMotion: "reduce", viewport: { width: 1440, height: 900 },
      deviceScaleFactor: process.env.SHOTS ? 2 : 1 });
    const errors = [];
    p.on("pageerror", (e) => errors.push(e.message));
    p.on("console", (m) => { if (m.type() === "error" && !/400/.test(m.text())) errors.push(m.text()); });
    const snap = async (name) => { if (process.env.SHOTS) await p.screenshot({ path: join(process.env.SHOTS, name + ".png") }); };
    // Everything but the four pages is in the More menu.
    const more = async (id) => { await p.click("#more"); await p.click(id); };
    await p.goto(url);
    await more("#language-tab:not([disabled])");
    await p.waitForSelector("#study-text");
    assert.match(await p.inputValue("#study-text"), /study: simulation/);
    assert.ok(await p.isDisabled("#study-run"));
    // A mistake names its line, and the button selects it.
    await p.fill("#study-text", ARGON.replace("Ar 0.3405 119.8", "Ar 0.3405"));
    await p.click("#study-check");
    await p.waitForSelector(".lang-panel .error");
    await p.click("text=Go to line 7");
    const chosen = await p.evaluate(() => { const e = document.querySelector("#study-text");
      return e.value.slice(e.selectionStart, e.selectionEnd); });
    assert.equal(chosen, "    Ar 0.3405");
    // The word under the cursor is explained.
    await p.fill("#study-text", ARGON);
    await p.evaluate(() => { const e = document.querySelector("#study-text"); e.focus(); e.setSelectionRange(24, 24); });
    await p.keyboard.press("ArrowRight");
    assert.match(await p.textContent("#study-hint"), /box/);
    // Every word reaches a native line of each engine.
    await p.click("#study-native");
    await p.waitForSelector(".lang-table");
    assert.match(await p.textContent(".lang-files"), /in\.lammps/);
    await p.click(".lang-engines button:has-text('GROMACS')");
    await p.waitForSelector(".lang-files :text('system.top')");
    assert.match(await p.textContent(".lang-table"), /cutoff/);
    await snap("language-native");
    // Run on every installed engine.
    await p.click("#study-check");
    await p.waitForSelector(".fluid-findings");
    await snap("language-check");
    await p.click("#study-run");
    await p.waitForSelector(".lang-panel .fluid-table", { timeout: 240000 });
    assert.equal(await p.locator(".lang-panel .fluid-chart").count(), 2);
    assert.match(await p.textContent(".lang-panels"), /lennard-jones/);
    await snap("language-results");
    assert.ok(existsSync(join(root, "studies", "001", "results.json")));
    // The page turns to Arabic and keeps the study, the result and the native words.
    await p.click("#speech");
    assert.equal(await p.getAttribute("html", "dir"), "rtl");
    await p.waitForSelector("h1:has-text('لغة Kidepolku')");
    assert.equal(await p.inputValue("#study-text"), ARGON);
    assert.equal(await p.locator(".lang-panel .fluid-chart").count(), 2);
    await snap("language-results-ar");
    await p.click('.lang-tabs [data-tab="words"]');
    assert.match(await p.textContent(".lang-words"), /مسافة القطع|المسافة التي ينتهي عندها/);
    await snap("language-words-ar");
    for (const width of [360, 768, 1024, 1440]) {
      await p.setViewportSize({ width, height: 850 });
      const over = await p.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
      assert.ok(over <= 1, width + " px overflows by " + over);
      if (width === 360) await snap("language-phone-ar");
      assert.ok(await p.isVisible("#go-home") && await p.isVisible("#more"), "no way back at " + width);
      assert.ok(await p.isVisible("#speech"), "no language switch at " + width);
    }
    await p.setViewportSize({ width: 1440, height: 900 });
    await more("#work");
    await snap("workspace-ar");
    await p.reload();
    await p.waitForSelector("#language-tab:not([disabled])", { state: "attached" });
    assert.equal(await p.getAttribute("html", "lang"), "ar");
    await p.click("#speech");
    assert.equal(await p.getAttribute("html", "dir"), "ltr");
    assert.equal((await p.textContent("#language-tab")).trim(), "Language editor");
    await more("#language-tab");
    await p.click('.lang-tabs [data-tab="saved"]');
    await p.click(".lang-panel button:has-text('001')");
    await p.waitForSelector(".lang-panel .fluid-table");
    // A long run stops on request.
    await p.fill("#study-text", ARGON.replace("run: 4 ps", "run: 100000 ps"));
    await p.click("#study-check");
    await p.click("#study-run:not([disabled])");
    await p.click(".fluid-running button");
    await p.waitForSelector("h3:has-text('Stopped')", { timeout: 60000 });
    assert.deepEqual(errors, []);
    assert.match(readFileSync(join(root, "studies", "001", "request.study"), "utf8"), /molecule ar: 180/);
    console.log("Language page passed.");
    failed = 0;
  } catch (e) {
    console.error(e);
  } finally {
    await browser?.close();
    server.kill("SIGTERM");
    process.exit(failed);
  }
})();
