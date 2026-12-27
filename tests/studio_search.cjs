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
    ["studio", "--offline", "--output", mkdtempSync(join(tmpdir(), "studio-search-"))],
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
    const p = await browser.newPage();
    const errors = [];
    p.on("pageerror", (e) => errors.push(e.message));
    p.on("request", (r) => {
      if (/^https?:/.test(r.url()) && new URL(r.url()).origin !== new URL(url).origin)
        errors.push("External request");
    });
    await p.goto(url);
    await p.waitForSelector("#metadata :text('24 atoms')");
    const input = p.locator("#query");
    const options = p.locator("#suggestions [role=option]");
    assert(await p.locator("#liveNames").isHidden());
    const requests = [];
    await p.route("**/api/search", (route) => {
      requests.push(route.request().postDataJSON());
      return route.fulfill({ json: { rows: [], total: 0, page: 1, pages: 1 } });
    });
    for (const width of [320, 390, 768, 1024, 1440]) {
      await p.setViewportSize({ width, height: 820 });
      const tab = p.locator('.mobile [data-pane="library"]');
      if (await tab.isVisible()) await tab.click();
      await input.fill("m");
      assert(await options.count() >= 2);
      await input.press("e");
      assert.equal(await options.first().locator("span").textContent(), "methane");
      assert(await options.nth(1).locator("span").textContent() === "methanol");
      const box = await p.locator("#suggestions").boundingBox();
      assert(box && box.x >= 0 && box.x + box.width <= width);
      await input.press("Escape");
      assert.equal(await options.count(), 0);
    }
    assert.equal(requests.length, 0);
    await input.fill("ME");
    await input.press("ArrowDown");
    await input.press("Enter");
    await p.waitForFunction(() => document.getElementById("listing").textContent.includes("0 records"));
    assert.deepEqual(requests[0], { mode: "exact", query: "methane", page: 1 });
    assert.equal(await p.locator("#name").textContent(), "Caffeine");
    await p.click("#modes [data-mode=formula]");
    await input.fill("CH");
    await options.first().click();
    await p.waitForFunction(() => document.getElementById("listing").textContent.includes("0 records"));
    assert.deepEqual(requests[1], { mode: "formula", query: "CH4", page: 1 });
    await p.click("#modes [data-mode=smiles]");
    await input.fill("CC");
    assert.equal(await options.first().locator("span").textContent(), "CCO");
    await input.fill("CCOCCO");
    await input.press("Enter");
    await p.waitForFunction(() => document.getElementById("listing").textContent.includes("0 records"));
    assert.equal(requests[2].query, "CCOCCO");

    // Simulate delayed public hints while the actual server remains offline.
    await p.route("**/api/init", async (route) => {
      const session = await (await route.fetch()).json();
      await route.fulfill({ json: { ...session, offline: false } });
    });
    const hints = [];
    await p.route("**/api/suggest", async (route) => {
      hints.push(route.request().postDataJSON().prefix);
      await new Promise((resolve) => setTimeout(resolve, 300));
      await route.fulfill({ json: { names: ["caffeic acid"] } });
    });
    await p.reload();
    await p.waitForSelector("#liveNames");
    await input.fill("caf");
    await p.waitForTimeout(500);
    assert.deepEqual(hints, []);
    const pending = p.waitForRequest("**/api/suggest");
    await input.press("Escape");
    await p.check("#liveNames");
    await pending;
    await input.fill("me");
    await p.waitForTimeout(450);
    assert.equal(await options.first().locator("span").textContent(), "methane");
    await input.fill("c");
    await input.fill("ca");
    await input.fill("caf");
    await p.waitForSelector('#suggestions small:text("PubChem")');
    assert.deepEqual(hints, ["caf", "caf"]);
    await input.fill("");
    assert.equal(await options.count(), 0);

    // A public timeout must leave saved matches usable. A matching public
    // record shares a row only when both identifiers and the graph agree.
    await p.unroute("**/api/search");
    const caffeine = await p.evaluate(() => catalog.samples.find((r) => r.cid === 2519));
    let remote = 0;
    await p.route("**/api/search", (route) => {
      if (++remote === 1)
        return route.fulfill({ status: 400, json: { error: "Public service busy" } });
      return route.fulfill({ json: { rows: [{ ...caffeine, key: "public" }], total: 1, page: 1, pages: 1 } });
    });
    await p.uncheck("#liveNames");
    await input.fill("caffeine");
    await input.press("Enter");
    await p.waitForSelector("#list .error");
    assert.equal(await p.locator("#list .row").count(), 1);
    await input.press("Enter");
    await p.waitForSelector('#list .hit-source:text("Example + PubChem")');
    assert.equal(await p.locator("#list .row").count(), 1);
    await p.check("#localOnly");
    assert(await p.locator("#liveNames").isDisabled());
    await input.fill("ethanol");
    await input.press("Enter");
    await p.locator("#list .row").click();
    await p.waitForSelector("#metadata :text('9 atoms')");
    await p.click("#prepare3d");
    await p.waitForSelector(".stereo-choice");
    assert.equal(await p.locator(".stereo-choice").count(), 1);
    assert.equal(await p.inputValue(".prepare-panel select"), "embed");
    await p.selectOption(".prepare-panel select", "minimize");
    await p.click(".prepare-panel .primary");
    await p.waitForSelector('#scope:text("MMFF94 minimized")');
    await p.click("#prepare3d");
    await p.getByText("Save SDF", { exact: true }).waitFor();
    await p.click("#close");
    await p.click("#modes [data-mode=formula]");
    await input.fill("C2H6O");
    await input.press("Enter");
    assert.equal(await p.locator("#list .row").count(), 2);
    assert.equal(remote, 2);
    assert.deepEqual(errors, []);
    console.log("Studio typeahead passed at five widths, including offline and stale responses");
  } finally {
    await browser?.close();
    server.kill();
  }
})();
