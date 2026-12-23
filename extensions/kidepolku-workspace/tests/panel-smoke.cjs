// Optional offline browser integration. Run with Node, Playwright and local Chromium.
// The isolated page has fake Chrome APIs. No real extension profile or network access.
const { test } = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { chromium } = require("playwright");

const root = path.join(__dirname, "..");
const host = "https://workspace.invalid";

function mocks() {
  let session = {},
    worker;
  const stats = (window.mock = { calls: 0, posts: 0, notices: 0, saves: 0, alarms: {}, skew: 0 });
  const time = Date.now;
  Date.now = () => time() + stats.skew;
  const views = [];
  const runtime = {
    id: "local",
    getURL: (name) => location.origin + "/" + name,
    onMessage: {
      addListener(fn) {
        if (!worker) worker = fn;
        else views.push(fn);
      },
    },
    sendMessage(msg) {
      if (msg.refresh) {
        views.forEach((fn) => fn(msg));
        return Promise.resolve();
      }
      return new Promise((resolve) => {
        worker(msg, { id: runtime.id, url: location.href }, resolve);
      });
    },
  };
  window.chrome = {
    runtime,
    storage: {
      session: {
        get: async () => ({ session: structuredClone(session) }),
        set: async (obj) => {
          session = structuredClone(obj.session);
        },
      },
    },
    alarms: {
      onAlarm: {
        addListener: (fn) => {
          stats.alarm = fn;
        },
      },
      create: async (name, options) => {
        stats.alarms[name] = options;
      },
      clearAll: async () => {
        stats.alarms = {};
      },
    },
    notifications: {
      create: async () => {
        stats.notices++;
      },
    },
    downloads: {
      download: async (opts) => {
        if (opts.saveAs && opts.conflictAction === "uniquify" && opts.url.startsWith("blob:"))
          stats.saves++;
      },
    },
    sidePanel: {
      setPanelBehavior: (opts) => {
        stats.configure = opts.openPanelOnActionClick;
      },
    },
  };
  stats.hasSecret = () => Boolean(session.token);
  stats.start = () => {
    document.getElementById("personal").value = crypto.randomUUID() + crypto.randomUUID();
    const issue = new Date(Date.now() - 10000);
    issue.setMinutes(issue.getMinutes() - issue.getTimezoneOffset());
    document.getElementById("issued").value = issue.toISOString().slice(0, 19);
    document.getElementById("confirmedTime").checked = true;
  };
  stats.copy = "";
  Object.defineProperty(navigator, "clipboard", {
    value: {
      writeText: async (text) => {
        stats.copy = text;
      },
    },
  });
  // No network fallback, including on an unrecognized request.
  window.fetch = async (url, options) => {
    stats.calls++;
    const route = new URL(url).pathname;
    if (stats.denied) return new Response(null, { status: 403 });
    if (options.method === "POST") {
      stats.posts++;
      return Response.json({ jobId: "123" });
    }
    if (route.endsWith("/metadata"))
      return Response.json({ jobs: [{ jobId: "123", standardOutput: "result.out" }] });
    if (route.endsWith("/download")) return new Response("mock result\n");
    if (route.endsWith("/checksum")) {
      const digest = new Uint8Array(
        await crypto.subtle.digest("SHA-256", new TextEncoder().encode("mock result\n"))
      );
      const checksum = Array.from(digest, (x) => x.toString(16).padStart(2, "0")).join("");
      return Response.json({ output: { checksum } });
    }
    if (route.endsWith("/ls"))
      return Response.json({ output: [{ name: "result.out", size: "12", type: "-" }] });
    return Response.json({
      jobs: [
        {
          jobId: "123",
          name: "Sample",
          status: { state: "COMPLETED" },
          workingDirectory: "/example",
        },
      ],
    });
  };
}

test("panel runs locally with simulated Chrome and FirecREST boundaries", async (t) => {
  const browser = await chromium.launch({
    executablePath: process.env.CHROMIUM || "/usr/bin/chromium",
    args: ["--disable-background-networking", "--host-resolver-rules=MAP * ~NOTFOUND"],
  });
  t.after(() => browser.close());
  const page = await browser.newPage({ serviceWorkers: "block" });
  page.setDefaultTimeout(4500);
  let errors = 0,
    external = 0;
  page.on("pageerror", () => errors++);
  page.on("console", (msg) => {
    if (msg.type() === "error") errors++;
  });
  const manifest = JSON.parse(await fs.readFile(path.join(root, "manifest.json")));
  await page.route("**/*", async (route) => {
    const url = new URL(route.request().url());
    if (url.origin !== host || !/^\/[\w.-]+$/.test(url.pathname)) {
      external++;
      return route.abort();
    }
    const name = path.basename(url.pathname);
    if (name === "panel.html") {
      const html = await fs.readFile(path.join(root, name), "utf8");
      return route.fulfill({
        contentType: "text/html; charset=utf-8",
        headers: { "Content-Security-Policy": manifest.content_security_policy.extension_pages },
        body: html.replace(
          '<script type="module"',
          '<script type="module" src="worker.mjs"></script><script type="module"'
        ),
      });
    }
    return route.fulfill({
      path: path.join(root, name),
      contentType: name.endsWith(".mjs") ? "application/javascript" : undefined,
    });
  });
  await page.addInitScript(mocks);
  await page.goto(host + "/panel.html");
  const click = (selector) => page.locator(selector).click();
  const go = (name) => click('[data-section="' + name + '"]');
  const read = (id) => page.locator("#" + id).textContent();
  const visible = (id) => page.locator("#" + id).waitFor({ state: "visible" });
  const connect = async () => {
    await click("#manage");
    assert.equal(await page.locator("#personal").getAttribute("type"), "password");
    await page.evaluate(() => window.mock.start());
    await click("#connect");
    await visible("clock");
  };
  assert.ok(await page.evaluate(() => window.mock.configure));
  for (const width of [320, 375, 500]) {
    await page.setViewportSize({ width, height: 780 });
    for (const name of ["prepare", "files", "jobs"]) {
      await go(name);
      assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    }
  }
  await go("prepare");
  await page.fill("#editor", "draft survives expiry");
  await click('[data-view="native"]');
  await click("#copy");
  assert.ok(await page.evaluate(() => window.mock.copy.includes("pair_style lj/cut")));
  await click('[data-view="slurm"]');
  await click("#reviewLink");
  assert.ok(await page.isDisabled("#review"));
  await go("files");
  await page.setInputFiles("#localFiles", {
    name: "demo.in",
    mimeType: "text/plain",
    buffer: Buffer.from("<b>plain text</b>"),
  });
  await visible("preview");
  assert.equal(await read("preview"), "<b>plain text</b>");
  assert.equal(await page.locator("#preview b").count(), 0);
  await page.evaluate(() => {
    const dt = new DataTransfer();
    dt.items.add(new File(["dropped"], "drop.log"));
    window.dispatchEvent(new DragEvent("drop", { dataTransfer: dt }));
  });
  await page.waitForFunction(() => document.querySelector("#preview").textContent === "dropped");
  assert.equal(await page.evaluate(() => window.mock.calls), 0);
  await page.selectOption("#system", "lumi");
  await connect();
  assert.ok(
    await page.evaluate(
      () => window.mock.hasSecret() && Object.keys(window.mock.alarms).length === 3
    )
  );
  assert.equal(await page.evaluate(() => window.mock.calls), 0);
  await go("jobs");
  await click("#list");
  await click("#queue button");
  await click("#watch");
  await visible("watchBox");
  await page.evaluate(() => window.mock.alarm({ name: "watch" }));
  await visible("completion");
  await click("#output");
  await page.waitForFunction(
    () => document.querySelector("#remoteFile").value === "/example/result.out"
  );
  await click("#fetchFile");
  await page.waitForFunction(() =>
    document.querySelector("#integrity").textContent.includes("verified")
  );
  assert.equal(await read("preview"), "mock result\n");
  await click("#save");
  assert.equal(await page.evaluate(() => window.mock.saves), 1);
  await go("jobs");
  await page.fill("#account", "TEST");
  await page.fill("#workdir", "/example");
  await click("#review");
  await visible("approval");
  assert.ok(await page.isDisabled("#submit"));
  assert.match(await read("target"), /LUMI.*TEST.*example/s);
  assert.match(await read("exact"), /SBATCH/);
  await click("#cancel");
  assert.equal(await page.evaluate(() => window.mock.posts), 0);
  await click("#review");
  await click("#agree");
  await click("#submit");
  await page.waitForFunction(() => window.mock.posts === 1);
  await page.evaluate(() => {
    window.mock.skew = 24 * 3600000;
    window.mock.alarm({ name: "expire" });
  });
  await page.waitForFunction(
    () => !window.mock.hasSecret() && document.querySelector("#review").disabled
  );
  assert.equal(await read("manage"), "Reconnect");
  await go("files");
  assert.equal(await read("fileCount"), "3");
  await go("prepare");
  await click('[data-view="python"]');
  assert.equal(await page.inputValue("#editor"), "draft survives expiry");
  await connect();
  await click("#manage");
  await click("#forget");
  await page.waitForFunction(() => !window.mock.hasSecret());
  await connect();
  await page.evaluate(() => {
    window.mock.denied = true;
  });
  await go("jobs");
  await click("#list");
  await page.waitForFunction(
    () => !window.mock.hasSecret() && document.querySelector("#list").disabled
  );
  assert.equal(external, 0);
  assert.equal(errors, 0);
});
