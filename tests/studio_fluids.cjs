// Optional browser test for the fluid panel. Needs Node, Playwright and one installed engine.
"use strict";
const { chromium } = require("playwright");
const { spawn } = require("node:child_process");
const assert = require("node:assert/strict");
const { mkdtempSync, readFileSync, existsSync } = require("node:fs");
const { tmpdir } = require("node:os");
const { join } = require("node:path");
const { createInterface } = require("node:readline");
(async () => {
  const root = mkdtempSync(join(tmpdir(), "studio-fluids-"));
  const server = spawn("kidepolku", ["studio", "--offline", "--output", root], { stdio: ["ignore", "pipe", "inherit"] });
  let browser;
  try {
    let url;
    for await (const line of createInterface({ input: server.stdout }))
      if (line.startsWith("http://127.0.0.1:")) { url = line.replace("/home#", "/#"); break; }
    browser = await chromium.launch({ executablePath: process.env.CHROMIUM });
    const p = await browser.newPage({ reducedMotion: "reduce", viewport: { width: 1440, height: 950 },
      deviceScaleFactor: process.env.SHOTS ? 2 : 1 });
    const errors = [];
    p.on("pageerror", (e) => errors.push(e.message));
    p.on("console", (m) => { if (m.type() === "error" && !/400/.test(m.text())) errors.push(m.text()); });
    const snap = async (name) => { if (process.env.SHOTS) await p.screenshot({ path: join(process.env.SHOTS, name + ".png") }); };
    await p.goto(url);
    await p.click("#more");
    await p.click("#open-engines:not([disabled])");
    await p.click('[data-action="fluid"]');
    await p.waitForSelector("#fluid-engine");
    assert.ok(await p.isDisabled("#fluid-pressure"));
    // A mistake is explained and nothing can run.
    await p.fill("#fluid-atoms", "20");
    await p.click("text=Check study");
    await p.waitForSelector(".fluid-out .error");
    assert.match(await p.textContent(".fluid-out .error"), /Use more atoms/);
    assert.equal(await p.locator("text=Run study").count(), 0);
    // A short comparison on every installed engine.
    await p.fill("#fluid-atoms", "216");
    await p.fill("#fluid-time", process.env.FLUID_PS || "10");
    await p.selectOption("#fluid-engine", "all");
    await p.click("text=Check study");
    await p.waitForSelector("text=Ready to run");
    await snap("fluid-check");
    await p.click("text=Run study");
    await p.waitForSelector(".fluid-running");
    // Closing the window keeps the run alive.
    await p.click("#close");
    await p.click("#more");
    await p.click("#open-engines");
    await p.click('[data-action="fluid"]');
    await p.waitForSelector(".fluid-table", { timeout: 240000 });
    const engines = await p.locator(".fluid-table tr:first-child th").allTextContents();
    assert.ok(engines.length >= 3);
    assert.equal(await p.locator(".fluid-chart").count(), 2);
    await p.locator(".fluid-chart svg").first().focus();
    await p.keyboard.press("ArrowRight");
    assert.match(await p.locator(".fluid-at").first().textContent(), /ps/);
    assert.equal(parseFloat(await p.inputValue("#fluid-time")), parseFloat(process.env.FLUID_PS || "10"));
    await snap("fluid-results");
    await p.locator(".fluid-chart").last().scrollIntoViewIfNeeded();
    await snap("fluid-structure");
    const [file] = await Promise.all([p.waitForEvent("download"), p.click("text=Save study file")]);
    assert.match(readFileSync(await file.path(), "utf8"), /substance: argon/);
    assert.ok(existsSync(join(root, "fluids", "001", "results.json")));
    // Pressure control, then Stop.
    await p.selectOption("#fluid-ensemble", "NPT");
    await p.fill("#fluid-time", "100000");
    await p.click("text=Check study");
    await p.click("text=Run study");
    await p.click("text=Stop");
    await p.waitForSelector("h3:has-text('Stopped')", { timeout: 30000 });
    for (const width of [360, 768, 1024, 1440]) {
      await p.setViewportSize({ width, height: 850 });
      const over = await p.evaluate(() => [document.documentElement, document.querySelector("#modal"), document.querySelector(".fluid-work")]
        .map((e) => e.scrollWidth - e.clientWidth));
      assert.ok(over.every((v) => v <= 1), width + " px overflows by " + over);
      if (width === 360) await snap("fluid-phone");
    }
    await p.setViewportSize({ width: 1440, height: 950 });
    // Saved studies reopen after a reload.
    await p.reload();
    await p.click("#more");
    await p.click("#open-engines:not([disabled])");
    await p.click('[data-action="fluid"]');
    await p.click(".fluid-saved summary");
    await p.click(".fluid-saved button");
    await p.waitForSelector(".fluid-table");
    assert.deepEqual(errors, []);
    console.log("fluid panel passed with " + engines.slice(1, -1).join(", "));
  } finally {
    await browser?.close();
    server.kill();
  }
})().catch((e) => { console.error(e); process.exit(1); });
