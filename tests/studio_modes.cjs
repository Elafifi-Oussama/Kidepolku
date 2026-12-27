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
    ["studio", "--offline", "--output", mkdtempSync(join(tmpdir(), "studio-modes-"))],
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
    // Everything but the four pages is in the More menu.
    const more = async (id) => { await p.click("#more"); await p.click(id); };
    const choose = async (id) => {
      await more("#workspace-mode");
      await p.click(".mode-card[data-profile=" + id + "]");
    };
    const widths = async () => {
      for (const width of [320, 390, 768, 1024, 1440]) {
        await p.setViewportSize({ width, height: 850 });
        assert(
          await p.evaluate(() =>
            Array.from(
              document.querySelectorAll(
                "html, header,#specialty, .analysis-panel, #workspace-picker, .analysis-form",
              ),
            ).every((el) => !el.clientWidth || el.scrollWidth <= el.clientWidth + 1),
          ),
          "Overflow at " + width,
        );
      }
    };
    await more("#workspace-mode");
    await widths();
    await p.check("#keep-mode");
    await p.click(".mode-card[data-profile=peptides]");
    await p.waitForSelector(".protein-plot");
    await p.reload();
    await p.waitForSelector(".protein-plot");
    assert.equal(await p.getByLabel("Observable", { exact: true }).inputValue(), "rama");
    assert.equal(await p.locator("[data-tool=docking]").count(), 0);
    await p.click("[data-tool=dcd]");
    assert.equal(await p.locator("#specialty input[type=file]").count(), 3);
    await widths();
    await choose("proteins");
    await p.waitForSelector(".explorer-stage");
    await widths();
    await p.click("[data-tool=protein-water]");
    await p.getByLabel("NPT measurement", { exact: true }).selectOption("ca_rmsd");
    assert.match(await p.locator(".water-run").innerText(), /Kabsch/);
    await p.getByLabel("Recorded NPT block", { exact: true }).selectOption("2");
    assert.ok((await p.locator(".water-run").innerText()).includes("3.01 – 5 ps"));
    assert.equal(
      await p.getByLabel("NPT measurement", { exact: true }).inputValue(),
      "ca_rmsd",
    );
    assert.equal(await p.getByRole("button", { name: "Resume OpenMM" }).count(), 0);
    assert.equal(await p.getByRole("button", { name: "Run OpenMM" }).count(), 0);
    await widths();
    await p.getByRole("button", { name: "Protein stability", exact: true }).click();
    const observable = p.getByLabel("Structural measurement", { exact: true });
    await p.getByLabel("Inspect Cα residue").waitFor();
    assert.equal(await p.locator(".chain-chart rect").count(), 127);
    await observable.selectOption("size");
    assert.match(await p.locator(".chain-chart").innerText(), /Corrected SEM/);
    await observable.selectOption("bonds");
    await p.getByLabel("Backbone triple", { exact: true }).selectOption({ index: 1 });
    assert.equal(await p.locator(".chain-events span").count(), 200);
    await widths();
    await observable.selectOption("dssp");
    await p.getByLabel("Recorded NPT block", { exact: true }).selectOption("0");
    assert.equal(await observable.inputValue(), "dssp");
    assert.equal(await p.getByLabel("Protein sample").getAttribute("max"), "99");
    await p.getByRole("button", { name: "NPT measurements", exact: true }).click();
    assert.equal(
      await p.getByLabel("NPT measurement", { exact: true }).inputValue(),
      "ca_rmsd",
    );
    await choose("dynamics");
    await p.click("[data-tool=log]");
    await p.waitForSelector("#specialty input[type=file]");
    await p.click("[data-tool=state]");
    assert.equal(await p.locator('#specialty option[value="pressure"]').count(), 0);
    await p.getByLabel("Observable", { exact: true }).selectOption("density");
    await p.getByLabel("StateDataReporter CSV", { exact: true }).waitFor();
    await p.click("[data-tool=xvg]");
    await p.getByLabel("Atom count", { exact: true }).waitFor();
    await p.getByLabel("Timestep (fs)", { exact: true }).waitFor();
    await widths();
    await p.click(".start-water");
    assert.equal(await p.inputValue("#kind"), "water");
    await choose("quantum");
    assert.equal(await p.inputValue("#kind"), "point");
    assert(await p.locator("#kind option[value=water]").evaluate((el) => el.hidden));
    await choose("binding");
    await p.waitForSelector(".pocket-work");
    await widths();
    await p.click("[data-tool=interactions]");
    const map = p.locator(".interaction-map");
    await map.locator(".map-grid").waitFor();
    assert.equal(await map.locator(".map-residue").count(), 10);
    await map.locator("[data-kind=hydrogen]").click();
    assert.match(await map.innerText(), /19 \/ 21/);
    const frame = p.getByLabel("Interaction frame", { exact: true });
    await frame.fill("8");
    assert.match(await map.innerText(), /Outside rule/);
    await p.getByLabel("Interaction sites", { exact: true }).selectOption({ index: 1 });
    assert.match(await map.innerText(), /14 \/ 21/);
    await widths();
    await map.locator("[data-kind=salt_bridge]").click();
    assert.match(await map.innerText(), /No matches/);
    assert.equal(await map.locator("canvas").count(), 0);
    await map.locator("[data-kind=hydrophobic]").click();
    assert.equal(await map.locator(".map-residue").count(), 9);
    await widths();
    await p.click("[data-tool=water-bridges]");
    const waterFrame = p.getByLabel("Water frame", { exact: true });
    await waterFrame.waitFor();
    assert.equal(await waterFrame.inputValue(), "14");
    assert.match(await map.innerText(), /22 \/ 100/);
    assert.match(await map.innerText(), /0\.3015 nm · 159\.4°.*0\.3127 nm · 154\.2°/);
    await waterFrame.fill("13");
    assert.match(await map.innerText(), /No bridge/);
    assert.match(await map.innerText(), /131\.7°/);
    await widths();
    await map.locator("[data-tab=waters]").click();
    const oxygens = map.locator(".hydration-grid .map-residue");
    assert.equal(await oxygens.count(), 13);
    await oxygens.filter({ hasText: "14744" }).click();
    assert.match(await map.innerText(), /79 \/ 100/);
    await widths();
    await p.getByLabel("Interaction ensemble", { exact: true }).selectOption("0");
    await map.locator("[data-tab=bridges]").click();
    assert.match(await map.innerText(), /No single-water bridge/);
    assert.equal(await map.locator("canvas").count(), 0);
    assert.ok(await map.getByRole("button", { name: "Bridge paths CSV" }).isDisabled());
    await p.click("[data-tool=ligand-stability]");
    const ligandPhase = p.getByLabel("Ligand ensemble", { exact: true });
    const ligandFrame = p.getByLabel("Ligand frame", { exact: true });
    await ligandFrame.waitFor();
    assert.equal(await ligandPhase.inputValue(), "1");
    assert.equal(await ligandFrame.inputValue(), "39");
    assert.equal(await p.locator(".ligand-seeds button").count(), 3);
    const mean = p.locator(".ligand-average");
    assert.match(await mean.innerText(), /0\.0635 nm ± 0\.0050 nm SEM/);
    await p.locator("[data-metric=rotation]").click();
    await p.getByRole("button", { name: "Seed 142", exact: true }).click();
    assert.match(await mean.innerText(), /seed 142 · 6\.79°/);
    await widths();
    await ligandPhase.selectOption("0");
    await ligandFrame.fill("0");
    assert.match(await p.locator("[data-metric=rotation]").innerText(), /0\.00°/);
    assert.match(await p.locator("[data-metric=pose_rmsd]").innerText(), /0\.0000 nm/);
    await p.click("[data-tool=pocket-dynamics]");
    const pocketTool = p.getByLabel("Pocket measurement", { exact: true });
    const pocketSites = p.getByLabel("Pocket sites", { exact: true });
    const pocketFrame = p.getByLabel("Pocket frame", { exact: true });
    await pocketFrame.waitFor();
    assert.equal(await pocketTool.locator("option").count(), 10);
    assert.equal(await pocketSites.locator("option").count(), 6);
    assert.equal(await pocketFrame.inputValue(), "39");
    assert.match(await mean.innerText(), /0\.0278 nm ± 0\.0052 nm SEM/);
    await pocketTool.selectOption("correlation");
    assert.equal(await pocketSites.locator("option").count(), 15);
    assert.equal(await p.locator(".pocket-table tbody tr").count(), 15);
    assert.equal(await p.locator(".pocket-grid .ligand-plot svg").count(), 0);
    await widths();
    await pocketTool.selectOption("backbone_rmsd");
    await p.getByLabel("Pocket ensemble", { exact: true }).selectOption("0");
    await pocketFrame.fill("0");
    assert.match(await p.locator(".pocket-grid .ligand-cards").innerText(), /0\.0000 nm/);
    await p.click("[data-tool=interaction-replicas]");
    const replicas = p.locator(".replica-report");
    const ensemble = p.getByLabel("Replica ensemble", { exact: true });
    await ensemble.waitFor();
    assert.equal(await ensemble.inputValue(), "1");
    assert.match(await replicas.innerText(), /1 of 3 runs with hits/);
    assert.match(await replicas.innerText(), /0\.83 pp/);
    assert.equal(await replicas.locator(".replica-line").count(), 3);
    await replicas.locator("[data-kind=hydrogen]").click();
    assert.match(await replicas.innerText(), /88\.33%/);
    assert.match(await replicas.innerText(), /6\.67 pp/);
    await p.getByLabel("Replica sites", { exact: true }).selectOption({ index: 1 });
    assert.match(await replicas.innerText(), /24 \/ 40/);
    await widths();
    await replicas.locator("[data-kind=contact]").click();
    assert.match(await replicas.innerText(), /Unresolved/);
    await replicas.locator("[data-kind=water_bridge]").click();
    await ensemble.selectOption("0");
    assert.match(await replicas.innerText(), /No matches in any replica/);
    await p.getByLabel("Replica source", { exact: true }).selectOption("session");
    await replicas.getByText(/Open Dock and simulate/).waitFor();
    await widths();
    await p.click("[data-tool=stability]");
    const metric = p.getByLabel("Stability measurement", { exact: true });
    await metric.selectOption("pressure");
    assert.match(await p.locator(".stability-flag").innerText(), /drift/);
    await widths();
    await metric.selectOption("rmsf");
    assert.match(await p.locator(".stability output").innerText(), /CA #/);
    await metric.selectOption("hydrogen");
    assert.equal(await p.locator(".stability meter").count(), 2);
    await p.getByRole("button", { name: /^NVT/ }).click();
    assert.match(await p.locator(".stability").innerText(), /21 samples/);
    assert.equal(await metric.inputValue(), "hydrogen");
    await p.getByLabel("Complex run", { exact: true }).selectOption("startup");
    await p.getByText("Not recorded", { exact: true }).waitFor();
    assert.equal(await metric.locator('option[value="pressure"]').count(), 0);
    await p.getByLabel("Complex run", { exact: true }).selectOption("block1");
    await p.getByText(/Saved state · new random streams/).waitFor();
    await p.getByLabel("Complex run", { exact: true }).selectOption("block2");
    await p.getByText(/Native checkpoint/).waitFor();
    assert.match(await p.locator(".stability").innerText(), /4.01 – 5 ps/);
    await metric.selectOption("volume");
    assert.match(await p.locator(".stability-notes").innerText(), /Box volume/);
    assert.equal(await p.locator(".stability-settings input").count(), 0);
    await widths();
    await p.click("#all-tools");
    assert.equal(await p.inputValue("#kind"), "point");
    await more("#analyze");
    await p.waitForSelector(".analysis-form [aria-label=Observable]");
    assert.equal(
      await p.getByLabel("Data source", { exact: true }).inputValue(),
      "example",
    );
    assert.deepEqual(errors, []);
    console.log("Studio modes passed");
  } finally {
    await browser?.close();
    server.kill();
  }
})();
