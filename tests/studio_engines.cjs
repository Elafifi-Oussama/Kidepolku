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
    ["studio", "--offline", "--output", mkdtempSync(join(tmpdir(), "studio-engines-"))],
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
    let missing = true, starts = 0;
    p.on("request", r => {
      if (/\/api\/(run|argon-check)$/.test(r.url())) starts++;
    });
    await p.route("**/api/engine-inventory", async route => {
      const response = await route.fetch();
      const json = await response.json();
      if (missing) {
        json.portable = true;
        for (const item of Object.values(json.engines)) item.detected = false;
        for (const item of Object.values(json.providers)) item.reason = "Missing provider.";
      }
      await route.fulfill({response, json});
    });
    const snap = async name => {
      if (process.env.ENGINE_SCREENSHOTS)
        await p.screenshot({path:join(process.env.ENGINE_SCREENSHOTS,name+".png")});
    };
    const close = async () => {
      await p.click("#close");
      await p.waitForSelector("#modal",{state:"hidden"});
    };
    const widths = async (label) => {
      for (const width of [320,360,390,480,640,768,851,940,1024,1131,1251,1440]) {
        await p.setViewportSize({width,height:width < 700 ? 780 : 940});
        for (const [part, extra] of await p.evaluate(() =>
          Array.from(document.querySelectorAll("html, header,#modal,.engine-panel,.engine-library,.engine-directory,.options"))
            .map(el => [el.className || el.id || el.tagName,el.scrollWidth-el.clientWidth])
        )) assert(extra <= 1, label + " overflow " + width + " " + part + " by " + extra);
        if (width === 390 || width === 1440) await snap(label+width);
      }
    };
    p.setDefaultTimeout(7500);
    await p.goto(url);
    await p.waitForSelector("#metadata :has-text('24 atoms')");
    await widths("workspace");
    const open = async () => {
      await p.click("#more");
      await p.click("#open-engines");
      await p.waitForSelector(".engine-heading");
    };
    const choose = async key => p.click(".engine-item[data-engine="+key+"]");
    const tool = async id => p.click(".engine-library [data-action="+id+"]");
    // The menu works with the keyboard alone.
    await p.focus("#more");
    await p.keyboard.press("Enter");
    assert.equal(await p.evaluate(() => document.activeElement.id), "work");
    for (let i = 0; i < 4; i++) await p.keyboard.press("ArrowDown");
    assert.equal(await p.evaluate(() => document.activeElement.id), "open-engines");
    await p.keyboard.press("Enter");
    await p.waitForSelector(".engine-heading");
    assert.equal(await p.locator(".engine-item").count(),14);
    await p.waitForSelector(".engine-setup:has-text('Install OpenMM.cmd')");
    assert(await p.locator("[data-action=argon]").isDisabled());
    await widths("missing");
    await p.fill(".engine-directory input","absent");
    assert(await p.locator(".engine-panel:has-text('No matching engines')").isVisible());
    await p.fill(".engine-directory input","grom");
    assert.equal(await p.locator(".engine-item").count(),1);
    await tool("inputs");
    await p.waitForSelector(".engine-inputs pre:has-text('integrator = md-vv')");
    await p.getByRole("button",{name:"Setup",exact:true}).click();
    assert(await p.locator(".engine-setup[open]").isVisible());
    await tool("xvg");
    await p.waitForSelector(".analysis-form input[type=file]");
    assert.equal(await p.getByLabel("Data source",{exact:true}).inputValue(),"xvg");
    await close();
    await open();
    await choose("GROMACS");
    await tool("water");
    assert.equal(await p.inputValue("#wp-engine"),"GROMACS");
    await close();
    await open();
    await choose("OpenMM");
    await tool("state");
    await p.waitForSelector(".analysis-form input[type=file]");
    assert.equal(await p.getByLabel("Data source",{exact:true}).inputValue(),"state");
    await close();
    await open();
    await choose("PySCF");
    await tool("frequencies");
    assert.equal(await p.inputValue("#engine"),"PySCF");
    assert.equal(await p.inputValue("#kind"),"frequencies");
    await p.click("#engine-help");
    await p.waitForSelector(".engine-heading:has-text('PySCF')");
    await choose("LAMMPS");
    await tool("log");
    await p.waitForSelector(".analysis-form input[type=file]");
    assert.equal(await p.getByLabel("Data source",{exact:true}).inputValue(),"log");
    await close();
    await open();
    await choose("OpenMM");
    missing = false;
    await p.getByRole("button",{name:"Check again"}).click();
    await p.waitForSelector(".engine-heading");
    assert.equal(starts,0);
    await snap("library");
    if (process.env.SETUP_NATIVE_TEST) {
      for (const engine of ["OpenMM","GROMACS","LAMMPS"]) {
        await choose(engine);
        assert(await p.locator(".engine-state.present").isVisible());
        await tool("argon");
        await p.waitForSelector(".engine-output strong",{timeout:35000});
        const label = await p.locator(".engine-output").innerText();
        assert(label.includes("Completed · "+engine));
        assert(label.includes("52.90"));
        const wait = p.waitForEvent("download");
        await p.getByRole("button",{name:"Save series CSV"}).click();
        const raw = require("node:fs").readFileSync(await (await wait).path(),"utf8").trim().split("\n");
        assert.equal(raw.length,102);
        assert(Math.abs(Number(raw[1].split(",")[2])-85) < 0.001);
        assert(label.includes(Number(raw[101].split(",")[2]).toLocaleString("en-US",{maximumFractionDigits:6})));
        if(engine==="GROMACS") await snap("gromacs");
      }
      assert.equal(starts,3);
    }
    await close();
    await p.click("#more");
    await p.click("#workspace-mode");
    await p.click(".mode-card[data-profile=dynamics]");
    await open();
    await widths("dynamics");
    await close();
    assert.deepEqual(errors,[]);
    console.log("Engine library passed, including unavailable routes, offline behavior, task routing and 12 widths.",starts,"native checks.");
  } finally {
    await browser?.close();
    server.kill();
  }
})();
