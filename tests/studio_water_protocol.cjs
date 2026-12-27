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
    p.setDefaultTimeout(7500);
    await p.click("#open-water-protocol");
    await p.waitForSelector(".wp-form");
    await p.selectOption("#wp-source", "acid");
    const carboxylate = p.getByRole("button",{name:/Carboxylate/});
    await carboxylate.waitFor();
    assert.equal(await p.locator(".wp-form[aria-pressed=true]").count(),0);
    await carboxylate.focus();
    await p.keyboard.press("Space");
    await p.fill("#wp-ph","7.4");
    await p.fill("#wp-salt","1");
    await p.selectOption("#wp-field","2.3.0");
    await p.selectOption("#wp-shape","orthorhombic");
    await p.selectOption("#wp-engine","OpenMM");
    assert.match(await p.locator(".wp-detail").innerText(),/2.401 × 2.401 × 2.881/);
    await p.click(".wp-actions .primary");
    await p.waitForSelector(".wp-status .error:text('counterion')");
    await p.selectOption("#wp-ion","Na+");
    const downloaded=p.waitForEvent("download");
    await p.getByRole("button",{name:"Save protocol"}).click();
    const path=await (await downloaded).path();
    await p.fill("#wp-ph","5");
    await p.setInputFiles("#wp-file",path);
    await p.waitForSelector(".wp-status:text('Protocol loaded')");
    assert.equal(await p.inputValue("#wp-ph"),"7.4");
    assert.equal(await p.inputValue("#wp-ion"),"");
    assert(await p.locator(".wp-actions .primary").isDisabled());
    await carboxylate.click();
    await p.selectOption("#wp-ion","Na+");
    await p.locator("#modal").evaluate((el) => { el.scrollTop = 0; });
    await snap("preparation");
    await p.click(".wp-actions .primary");
    await p.waitForSelector("#modalTitle:text('Review water system')");
    assert.match(await p.locator("#body").innerText(), /2 Na⁺ · 1 Cl⁻/);
    assert.match(await p.locator("#body").innerText(), /Sage 2.3.0/);
    await p.waitForSelector(".wp-review .model-explorer");
    await snap("system");
    assert.equal(starts,0);
    for(const width of [320,390,768,1024,1440]){
      await p.setViewportSize({width,height:920});
      assert(await p.evaluate(()=>document.querySelector("#modal").scrollWidth<=document.querySelector("#modal").clientWidth+1), "review overflow "+width);
    }
    await p.getByRole("button",{name:"Edit setup"}).click();
    for(const width of [320,390,768,1024,1440]){
      await p.setViewportSize({width,height:920});
      assert(await p.evaluate(()=>document.querySelector("#modal").scrollWidth<=document.querySelector("#modal").clientWidth+1), "setup overflow "+width);
      if (width===390) await snap("small");
    }
    await p.fill("#wp-seed","43");
    assert.equal(await p.locator(".wp-form").count(),0);
    assert(await p.locator(".wp-actions .primary").isDisabled());
    await p.fill("#wp-seed","42");
    await p.getByRole("button",{name:"Show forms"}).click();
    await carboxylate.click();
    await p.selectOption("#wp-ion","Na+");
    await p.click(".wp-actions .primary");
    await p.waitForSelector(".wp-review");
    if (process.env.SETUP_NATIVE_TEST) {
      await p.getByRole("button",{name:"Run calculation"}).click();
      await p.waitForSelector("#body dt:text('Water molecules')",{timeout:90000});
      assert.equal(await p.locator("#body dt:text('Water molecules') + dd").innerText(),"547");
      assert.match(await p.locator("#body").innerText(), /2 Na⁺ · 1 Cl⁻/);
      await snap("outcome");
    }
    assert.equal(starts,process.env.SETUP_NATIVE_TEST ? 1:0);
    assert.deepEqual(errors,[]);
    console.log("Explicit form, salt, protocol reload, refusal, five widths and offline boundaries passed.");
  } finally {
    await browser?.close();
    server.kill();
  }
})();
