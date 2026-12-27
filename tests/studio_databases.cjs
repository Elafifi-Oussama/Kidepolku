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
    ["studio", "--offline", "--output", mkdtempSync(join(tmpdir(), "studio-db-"))],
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
    assert(await p.locator("#online-search").isHidden());

    // Keep the actual server offline. Intercept every discovery operation in this tab.
    await p.route("**/api/init", async (route) => {
      const session = await (await route.fetch()).json();
      await route.fulfill({ json: { ...session, offline: false } });
    });
    const calls = [];
    const protein = {
      id: "P01308", title: "Test parent", species: "Test species", length: 8,
      peptides: [{ name: "Test fragment", start: 2, end: 5 }],
    };
    await p.route("**/api/discover", async (route) => {
      const req = route.request().postDataJSON();
      calls.push(req);
      if (req.scope === "structures")
        return route.fulfill({ status: 400, json: { error: "Structure service busy" } });
      if (req.query === "slow") await p.waitForTimeout(600);
      const hit = { ...protein, peptides: req.scope === "peptides" ? protein.peptides : [] };
      if (req.cursor) hit.title = "Second page";
      if (req.query === "slow") hit.title = "Old result";
      await route.fulfill({ json: { rows: [hit], total: 9, next: req.cursor ? null : "page2" } });
    });
    await p.route("**/api/database-record", (route) =>
      route.fulfill({ json: { ...protein, sequence: "ACDEFGHI", pdb: [], evidence: [] } }),
    );
    await p.route("**/api/search", (route) =>
      route.fulfill({ json: { rows: [], total: 0, page: 1, pages: 1 } }),
    );
    await p.route("**/api/suggest", (route) => route.fulfill({ json: { names: [] } }));
    await p.reload();
    await p.waitForSelector("#metadata :text('24 atoms')");
    await p.click("#online-search");
    assert.equal(calls.length, 0);
    const q = p.locator(".db-bar input");
    const submit = async (term) => {
      await q.fill(term);
      await q.press("Enter");
    };
    const widths = async () => {
      for (const width of [320, 390, 768, 1024, 1440]) {
        await p.setViewportSize({ width, height: 850 });
        assert(await p.evaluate(() =>
          Array.from(document.querySelectorAll(".db-dialog, .db-section, .db-detail, .db-bar"))
            .every((e) => !e.clientWidth || e.scrollWidth <= e.clientWidth + 1),
        ), "Overflow at " + width);
      }
    };
    const proteins = p.locator(".db-section[data-scope=proteins]");
    await q.fill("te");
    await p.waitForSelector(".db-hit");
    await p.waitForSelector(".db-section .error");
    assert.match(await proteins.innerText(), /Test parent/);
    await widths();
    await proteins.getByText("Next", { exact: true }).click();
    await proteins.getByText("Second page").waitFor();
    assert(calls.some((req) => req.cursor === "page2"));
    await p.click(".db-section[data-scope=peptides] .db-hit");
    await p.waitForSelector(".db-sequence");
    await widths();
    assert.equal(await p.locator(".db-sequence pre").first().innerText(), "CDEF");
    const saved = p.waitForEvent("download");
    await p.locator(".db-sequence button").first().click();
    const file = await saved;
    assert.equal(file.suggestedFilename(), "P01308-2-5.fasta");
    const fasta = require("node:fs").readFileSync(await file.path(), "utf8");
    assert.match(fasta, /^>P01308\/2-5 .*\nCDEF\n$/);
    await p.click(".db-detail .link");
    const old = p.waitForRequest((req) => req.url().endsWith("/api/discover") &&
        req.postDataJSON().query === "slow");
    await submit("slow");
    await old;
    await submit("fresh");
    await proteins.getByText("Test parent").waitFor();
    await p.waitForTimeout(800);
    assert.doesNotMatch(await proteins.innerText(), /Old result/);
    await p.click(".db-tab[data-scope=compounds]");
    await p.locator(".db-bar select").selectOption("smiles");
    const typed = [];
    p.on("request", (req) => {
      if (/api\/(search|suggest|discover)$/.test(req.url())) typed.push(req.url());
    });
    await q.fill("CCO");
    await p.waitForTimeout(700);
    assert.deepEqual(typed, []);
    await p.keyboard.press("Escape");
    await p.click("#more");
    await p.click("#workspace-mode");
    await p.click('.mode-card[data-profile="peptides"]');
    await p.click("#specialty .db-launch");
    assert.equal(await p.locator(".db-tab[aria-pressed=true]").innerText(), "Peptides");
    assert.deepEqual(errors, []);
    console.log("Database UI passed · live typing, partial failure, pages, FASTA and five widths");
  } finally {
    await browser?.close();
    server.kill();
  }
})();
