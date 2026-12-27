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
    ["studio", "--offline", "--output", mkdtempSync(join(tmpdir(), "studio-gromacs-"))],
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
    let missing = true, runs = 0;
    p.on("request", r => {
      if (/\/api\/peptide-(minimize|nvt)$/.test(r.url())) runs++;
    });
    await p.route("**/api/peptide-review", async route => {
      const response = await route.fetch();
      const json = await response.json();
      if (missing) json.detected = false;
      await route.fulfill({response,json});
    });
    const check = async stage => {
      for (const width of [320,390,740,768,1024,1440]) {
        await p.setViewportSize({width,height:width < 700 ? 780 : 940});
        for (const [part, extra] of await p.evaluate(() =>
          Array.from(document.querySelectorAll("html,#modal,.gp-tool,.gp-page,.gp-card"))
            .map(el => [el.className || el.id || el.tagName,el.scrollWidth-el.clientWidth])
        )) assert(extra <= 1,stage+" overflow "+width+" "+part+" by "+extra);
        if (process.env.ENGINE_SCREENSHOTS && (width === 390 || width === 1440))
          await p.screenshot({path:join(process.env.ENGINE_SCREENSHOTS,stage+width+".png")});
      }
    };
    p.setDefaultTimeout(15000);
    await p.goto(url);
    await p.waitForSelector("#metadata :has-text('24 atoms')");
    await p.click("#more");
    await p.click("#open-engines");
    await p.click(".engine-item[data-engine=GROMACS]");
    await p.click(".engine-library [data-action=peptide]");
    const button = name => p.getByRole("button",{name,exact:true});
    await check("setup");
    await button("View recorded example").click();
    await p.waitForSelector(".gp-tool .chart");
    await p.selectOption(".gp-tool select","3");
    assert.match(await p.innerText(".gp-tool"),/309\.848/);
    await check("recording");
    await button("New setup").click();
    await p.selectOption(".gp-tool select","GKG");
    await button("Review setup").click();
    await p.waitForSelector(".gp-tool :text('Preview only')");
    assert.match(await p.innerText(".gp-tool"),/1 Na⁺ · 2 Cl⁻/);
    assert(await button("Build & minimize").isDisabled());
    await p.click(".gp-tool summary:text('nvt.mdp')");
    assert.match(await p.innerText(".gp-tool"),/tcoupl = V-rescale/);
    await check("preview");
    await button("Edit setup").click();
    await p.selectOption(".gp-tool select","upload");
    await p.setInputFiles(".gp-tool input[type=file]",join(__dirname,"../src/kidepolku/data/GAG.pdb"));
    await button("Review setup").click();
    await p.waitForSelector(".gp-tool :text('GLY–ALA–GLY')");
    assert.equal(runs,0);
    if (process.env.SETUP_NATIVE_TEST) {
      missing = false;
      await button("Edit setup").click();
      await button("Review setup").click();
      await button("Build & minimize").click();
      await button("Start NVT").waitFor({timeout:90000});
      assert.equal(runs,1);
      await check("minimum");
      await button("Start NVT").click();
      await p.waitForSelector(".gp-tool .chart",{timeout:90000});
      await check("startup");
      assert.match(await p.innerText(".gp-tool"),/101 samples/);
      assert.equal(runs,2);
      const downloaded = p.waitForEvent("download");
      await button("Save CSV").click();
      assert.equal((await downloaded).suggestedFilename(),"startup.csv");
    }
    assert.deepEqual(errors,[]);
    console.log("Peptide checks passed. Native actions:",runs);
  } finally {
    await browser?.close();
    server.kill();
  }
})();
