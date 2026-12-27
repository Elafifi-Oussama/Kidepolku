// Optional browser smoke test. Run with Node, Playwright and the installed Studio command.
"use strict";
const { chromium } = require("playwright");
const { spawn } = require("node:child_process");
const assert = require("node:assert/strict");
const { mkdtempSync } = require("node:fs");
const { tmpdir } = require("node:os");
const { join } = require("node:path");
const { createInterface } = require("node:readline");
(async () => {
  const server = spawn(
    "kidepolku",
    ["studio", "--offline", "--output", mkdtempSync(join(tmpdir(), "studio-setup-"))],
    { stdio: ["ignore", "pipe", "inherit"] },
  );
  let browser;
  try {
    let url;
    for await (const line of createInterface({ input: server.stdout })) {
      if (line.startsWith("http://127.0.0.1:")) {
        url = line.replace("/home#", "/#");
        break;
      }
    }
    assert.ok(url);
    browser = await chromium.launch({ executablePath: process.env.CHROMIUM });
    const p = await browser.newPage({ reducedMotion: "reduce", viewport: { width: 1440, height: 980 } });
    const errors = [];
    p.on("pageerror", (e) => errors.push(e.message));
    p.on("request", (r) => {
      if (/^https?:/.test(r.url()) && new URL(r.url()).origin !== new URL(url).origin)
        errors.push("External request");
    });
    await p.goto(url);
    await p.waitForSelector("#metadata :text('24 atoms')");
    const snap = async (label) => {
      if (process.env.SETUP_SCREENSHOTS)
        await p.screenshot({path:join(process.env.SETUP_SCREENSHOTS, label + ".png")});
    };
    let starts = 0;
    p.on("request", (r) => { if (r.url().endsWith("/api/run")) starts++; });
    await p.locator("#list .row:has-text('Ethanol')").click();
    await p.waitForSelector("#metadata :text('9 atoms')");
    assert.equal(await p.inputValue("#preopt"), "");
    assert.equal(await p.inputValue("#solvent"), "");
    const hash = () => p.evaluate(() => geometry?.sha256);
    const original = await hash();
    await p.focus("#preopt");
    await p.keyboard.press("ArrowDown");
    await p.waitForSelector("#preoptNote:text('Showing the MMFF94')");
    const minimized = await hash();
    assert.notEqual(minimized, original);
    await p.selectOption("#solvent", "water");
    assert.equal(await hash(), minimized);
    assert.equal(await p.locator("#engine option").count(), 1);
    assert.equal(await p.inputValue("#engine"), "XTB");
    assert(await p.locator("#kind option[value=infrared]").evaluate((opt) => opt.disabled));
    await snap("ethanol");
    await p.click("#review");
    await p.waitForSelector("#body summary:text('xTB arguments')");
    assert.match(await p.locator("#body").innerText(),/Water · implicit ALPB/);
    assert.match(await p.locator("#body").innerText(),/MMFF94 in vacuum/);
    assert((await p.locator("#body").textContent()).includes("study.in_solvent('water')"));
    assert.match(await p.locator("#body").textContent(),/grid=5810/);
    await snap("review");
    if (process.env.SETUP_NATIVE_TEST) {
      await p.getByRole("button", { name: "Run calculation" }).click();
      await p.waitForSelector("#body dt:text('ALPB total energy')");
      const value = await p.locator("#body dt:text('ALPB total energy') + dd").innerText();
      assert(Math.abs(Number(value.split(" ")[0].replaceAll(",", "")) + 29930.60065) < 0.01);
      await snap("result");
    }
    await p.click("#close");
    await p.selectOption("#kind", "water");
    assert(await p.locator("#solvent").isHidden());
    assert.match(await p.locator("#environment").innerText(), /Explicit water · TIP3P/);
    assert.deepEqual(await p.locator("#engine option").evaluateAll((opts) => opts.map((x) => x.value)), ["OpenMM", "GROMACS"]);
    await snap("explicit");
    const reviewed = p.waitForRequest("**/api/review");
    await p.click("#review");
    const request = (await reviewed).postDataJSON();
    assert.equal(request.settings.pre_optimize, "MMFF94");
    assert.equal(request.settings.solvent, undefined);
    assert.equal(request.geometry, minimized);
    await p.waitForSelector("#body summary:text('Python request')");
    await p.click("#close");
    await p.selectOption("#kind", "point");
    assert.equal(await p.inputValue("#solvent"), "water");
    await p.selectOption("#solvent", "");
    assert(!(await p.locator("#kind option[value=infrared]").evaluate((opt) => opt.disabled)));
    await p.selectOption("#preopt", "");
    await p.waitForSelector("#preoptNote:text('No minimization')");
    assert.equal(await hash(),original);
    await p.selectOption("#solvent", "dmso");
    for (const width of [320,390,768,1024,1440]) {
      await p.setViewportSize({width,height:840});
      const t = p.locator('.mobile [data-pane="settings"]');
      if(await t.isVisible()) await t.click();
      assert(await p.evaluate(() => ["#settings", "#config", ".options", "#environment"]
        .every((sel) => {
          const el = document.querySelector(sel);
          return el.offsetWidth > 0 && el.scrollWidth <= el.clientWidth + 1;
        })), "Overflow at " + width);
      if (width === 390) await snap("phone");
    }
    assert.equal(starts,process.env.SETUP_NATIVE_TEST ? 1 : 0);
    assert.deepEqual(errors,[]);
    console.log("Setup, solvent model, reversible pre-optimization, five widths and offline boundaries passed.");
  } finally {
    await browser?.close();
    server.kill();
  }
})();
