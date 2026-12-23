import test from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { createHash, randomUUID } from "node:crypto";
import { countdown, MINUTE, expiresAt } from "../sessions.mjs";
import {
  Problem,
  safeMessage,
  inspectLocal,
  readText,
  FILE_LIMIT,
  preview,
  PREVIEW_LIMIT,
  downloadOptions,
} from "../safety.mjs";
import { client, finished } from "../firecrest.mjs";
import { workspace } from "../workspace.mjs";

const HOUR = 60 * MINUTE;
const NOW = 1900000000000;
const encode = (value) => new TextEncoder().encode(value);
const json = (body) => Response.json(body);
const fake = () => randomUUID() + randomUUID();
const jwt = (exp) =>
  ["test", Buffer.from(JSON.stringify({ exp })).toString("base64url"), "fixture"].join(".");
const job = (state) => ({
  jobId: "123",
  name: "test",
  status: { state },
  workingDirectory: "/example",
});
const draft = { account: "TEST", directory: "/example", script: "#!/bin/bash\nexit 0" };

function harness(handler = () => json({ jobs: [] })) {
  let clock = NOW;
  let stored = {};
  const alarms = [];
  const notices = [];
  const requests = [];
  const token = fake();
  const app = workspace({
    store: {
      get: async () => structuredClone(stored),
      set: async (value) => {
        stored = structuredClone(value);
      },
    },
    now: () => clock,
    schedule: async (...args) => {
      alarms.push(args);
    },
    notify: async (text) => {
      notices.push(text);
    },
    fetcher: (url, options) => {
      requests.push([url, options.method]);
      return handler(url, options);
    },
  });
  const call = (action, data = {}) => app.respond({ system: "cpu", action, ...data });
  return {
    call,
    alarms,
    notices,
    requests,
    alarm: app.alarm,
    time: (t) => {
      clock = t;
    },
    stored: () => stored,
    connect: (data = {}) => call("connect", { token, issueTime: clock, ...data }),
  };
}

test("manifest limits and worker boundary", async () => {
  const manifest = JSON.parse(await readFile(new URL("../manifest.json", import.meta.url)));
  assert.equal(manifest.manifest_version, 3);
  assert.deepEqual(manifest.permissions.sort(), [
    "alarms",
    "downloads",
    "notifications",
    "sidePanel",
    "storage",
  ]);
  assert.deepEqual(manifest.host_permissions, [
    "https://api.roihu.csc.fi/*",
    "https://api.lumi.csc.fi/*",
  ]);
  assert.equal(manifest.side_panel.default_path, "panel.html");
  for (const name of [
    "content_scripts",
    "externally_connectable",
    "web_accessible_resources",
    "optional_permissions",
  ]) {
    assert.equal(name in manifest, false);
  }
  for (const file of [
    "worker.mjs",
    "workspace.mjs",
    "sessions.mjs",
    "panel.mjs",
    "safety.mjs",
    "firecrest.mjs",
  ]) {
    const src = await readFile(new URL("../" + file, import.meta.url), "utf8");
    assert.doesNotMatch(
      src,
      /chrome\.storage\.(local|sync)|localStorage|sessionStorage|console\.|innerHTML|eval\(/
    );
  }
});

test("JWT deadline, 24-hour cap, fallback requires confirmed past issue time", () => {
  assert.equal(expiresAt(jwt(NOW / 1000 + 123), null, NOW), NOW + 123000);
  assert.equal(expiresAt(jwt(NOW / 1000 + 90000), null, NOW), NOW + 24 * HOUR);
  assert.equal(expiresAt(fake(), NOW - HOUR, NOW), NOW + 23 * HOUR);
  for (const args of [
    [fake(), null],
    [fake(), NOW + 1],
    [fake(), NOW - 24 * HOUR],
    [jwt(NOW / 1000), NOW],
    [jwt("abc"), NOW],
    ["", NOW],
  ]) {
    assert.throws(() => expiresAt(...args, NOW), Problem);
  }
  assert.deepEqual([24 * HOUR, HOUR, 15 * MINUTE, 1, -1].map(countdown), [
    "24:00:00",
    "01:00:00",
    "00:15:00",
    "00:00:01",
    "00:00:00",
  ]);
});

test("alarms warn once at each threshold and erase the session at expiry", async () => {
  const h = harness();
  const { result } = await h.connect();
  assert.equal("token" in result, false);
  assert.equal(result.verified, false);
  await h.call("watch", { id: "123" });
  assert.deepEqual(h.alarms.at(-1), [result.end, true]);
  for (const n of [61, 60, 59, 15, 14, 0]) {
    h.time(result.end - n * MINUTE);
    await h.alarm("timer");
    await h.call("status");
  }
  assert.equal(h.notices.length, 3);
  assert.match(h.notices[0], /60/);
  assert.match(h.notices[1], /15/);
  assert.deepEqual(Object.keys(h.stored()).sort(), ["reason", "system"]);
  assert.equal(h.stored().reason, "expired");
  assert.deepEqual(h.alarms.at(-1), [undefined, false]);
  assert.match((await h.call("list")).error, /locked/);
  await h.alarm("watch");
  assert.equal(h.requests.length, 0);
});

test("session lock invalidates outstanding work and a mismatched target", async () => {
  let release;
  const h = harness(
    () =>
      new Promise((resolve) => {
        release = resolve;
      })
  );
  await h.connect();
  assert.match((await h.call("list", { system: "lumi" })).error, /locked/);
  const pending = h.call("list");
  await new Promise((resolve) => setImmediate(resolve));
  await h.call("forget");
  release(json({ jobs: [] }));
  assert.match((await pending).error, /locked/);
  assert.equal("token" in h.stored(), false);
});

for (const status of [401, 403]) {
  test("HTTP " + status + " locks the entire session on the first failure", async () => {
    const h = harness(() => new Response(null, { status }));
    await h.connect();
    await h.call("watch", { id: "123" });
    await assert.rejects(h.alarm("watch"), /401\/403/);
    await h.alarm("watch");
    assert.deepEqual(Object.keys(h.stored()).sort(), ["reason", "system"]);
    assert.equal(h.stored().reason, "auth");
    assert.equal(h.requests.length, 1);
    assert.equal(h.notices.length, 1);
  });
}

test("expiry mid-download prevents a second HTTP call", async () => {
  const h = harness(() => {
    h.time(NOW + 24 * HOUR);
    return new Response("ok");
  });
  await h.connect();
  assert.ok((await h.call("download", { path: "/test.txt" })).error);
  assert.equal(h.requests.length, 1);
  assert.equal(h.stored().reason, "expired");
});

test("no secrets in API errors, notices or echoed job data", async () => {
  const secret = fake();
  const h = harness(() => {
    throw Error(secret);
  });
  await h.connect({ token: secret });
  const response = await h.call("list");
  assert.ok(
    response.error &&
      !JSON.stringify([response, h.notices, safeMessage(Error(secret))]).includes(secret)
  );
  const other = harness(() => json({ jobs: [{ ...job("RUNNING"), name: secret }] }));
  await other.connect({ token: secret });
  assert.match((await other.call("list")).error, /credential/);
  assert.match(
    (await other.call("review", { ...draft, script: draft.script + "\n" + secret })).error,
    /credential/
  );
});

test("terminal watch notifies once and offers output, never fetches it automatically", async () => {
  const states = ["RUNNING", "COMPLETED"];
  const h = harness((url) =>
    url.endsWith("/metadata")
      ? json({ jobs: [{ jobId: "123", standardOutput: "job.out" }] })
      : json({ jobs: [job(states.shift())] })
  );
  await h.connect();
  await h.call("watch", { id: "123" });
  await h.alarm("watch");
  assert.equal(h.stored().watch.state, "RUNNING");
  await h.alarm("watch");
  await h.alarm("watch");
  assert.equal(h.notices.length, 1);
  assert.equal(h.requests.length, 2);
  assert.equal(h.stored().completed.state, "COMPLETED");
  assert.deepEqual(h.alarms.at(-1), [NOW + 24 * HOUR, false]);
  assert.equal((await h.call("output")).result, "/example/job.out");
  assert.equal(h.requests.at(-1)[0], "https://api.roihu.csc.fi/v1/compute/cpu/jobs/123/metadata");
  for (const s of ["FAILED", "TIMEOUT", "CANCELLED by scheduler", "OUT_OF_MEMORY", "NODE_FAIL"])
    assert.ok(finished(s));
  for (const s of ["PENDING", "COMPLETING", "RUNNING", "UNKNOWN"]) assert.ok(!finished(s));
});

test("stopped watches and invalid IDs cannot poll", async () => {
  const h = harness();
  await h.connect();
  assert.ok((await h.call("watch", { id: "../other" })).error);
  await h.call("watch", { id: "123" });
  await h.call("stop");
  await h.alarm("watch");
  assert.equal(h.requests.length, 0);
});

test("submission binds centre, account, directory and script to one expiring approval", async () => {
  let posted;
  const h = harness((url, options) => {
    posted = JSON.parse(options.body);
    return json({ jobId: "123" });
  });
  await h.connect();
  const { result } = await h.call("review", draft);
  const approval = { ...draft, ticket: result.ticket, confirmed: true };
  for (const changed of [
    { confirmed: false },
    { ticket: "bad" },
    { script: draft.script + "\n" },
    { directory: "/other" },
    { system: "lumi" },
    { account: "OTHER" },
  ])
    assert.ok((await h.call("submit", { ...approval, ...changed })).error);
  assert.equal(h.requests.length, 0);
  assert.equal((await h.call("submit", approval)).result, "123");
  assert.deepEqual(posted, {
    job: { script: draft.script, workingDirectory: draft.directory, account: draft.account },
  });
  assert.ok((await h.call("submit", approval)).error);
  const next = await h.call("review", draft);
  h.time(NOW + 2 * MINUTE);
  assert.ok((await h.call("submit", { ...approval, ticket: next.result.ticket })).error);
  assert.deepEqual(h.requests, [["https://api.roihu.csc.fi/v1/compute/cpu/jobs", "POST"]]);
});

test("ambiguous POST result never retries or reports success", async () => {
  const h = harness(() => json({ jobId: null }));
  await h.connect();
  const { result } = await h.call("review", draft);
  assert.match(
    (await h.call("submit", { ...draft, ticket: result.ticket, confirmed: true })).error,
    /unknown/
  );
  assert.equal(h.requests.length, 1);
});

for (const [system, site] of [
  ["cpu", "roihu"],
  ["gpu", "roihu"],
  ["lumi", "lumi"],
]) {
  test("mock v1 requests and response fields on " + system, async () => {
    const calls = [];
    const key = fake();
    const api = client(system, key, new AbortController().signal, (url, options) => {
      assert.ok(options.headers.Authorization === "Bearer " + key);
      assert.equal(options.credentials, "omit");
      assert.equal(options.redirect, "error");
      calls.push(url);
      return url.includes("/ls?")
        ? json({ output: [{ name: "job.out", type: "-", size: "10" }] })
        : json({ jobs: [job("RUNNING")] });
    });
    const base = "https://api." + site + ".csc.fi/v1/";
    assert.equal((await api.list())[0].id, "123");
    assert.equal((await api.status("123")).state, "RUNNING");
    assert.equal((await api.files("/a b&c"))[0].name, "job.out");
    assert.deepEqual(calls, [
      base + "compute/" + system + "/jobs",
      base + "compute/" + system + "/jobs/123",
      base + "filesystem/" + system + "/ops/ls?path=%2Fa+b%26c",
    ]);
    await assert.rejects(api.files("https://example.invalid"), /absolute/);
    await assert.rejects(api.status("123?redirect"), /numeric/);
  });
}

test("download validates SHA-256 over exact bytes and rejects corruption", async () => {
  const bytes = encode("\ufeffΔE\r\n");
  const checksum = createHash("sha256").update(bytes).digest("hex");
  const base = "https://api.lumi.csc.fi/v1/filesystem/lumi/ops/";
  const calls = [];
  let sum = checksum;
  const api = client("lumi", fake(), new AbortController().signal, (url) => {
    calls.push(url);
    if (url.includes("checksum"))
      return sum ? json({ output: { checksum: sum } }) : new Response(null, { status: 405 });
    return new Response(bytes);
  });
  const file = await api.download("/a.log");
  assert.equal(file.verified, true);
  assert.equal(file.sha256, checksum);
  assert.deepEqual(encode(file.text), bytes);
  assert.deepEqual(calls, [base + "download?path=%2Fa.log", base + "checksum?path=%2Fa.log"]);
  sum = "0".repeat(64);
  await assert.rejects(api.download("/a.log"), /Checksum/);
  sum = null;
  assert.equal((await api.download("/a.log")).verified, false);
});

test("download gate enforces cap on stream even without content-length", async () => {
  const api = client(
    "cpu",
    fake(),
    new AbortController().signal,
    () => new Response(new Uint8Array(FILE_LIMIT + 1))
  );
  await assert.rejects(api.download("/a.out"), /limit/);
});

test("local file gate preserves plain text, caps preview and prevents silent saves", async () => {
  const f = await inspectLocal(new File(["<script>\n" + "α".repeat(PREVIEW_LIMIT)], "in.lammps"));
  assert.equal(f.size, 9 + 2 * PREVIEW_LIMIT);
  assert.match(preview(f), /truncated/);
  assert.equal(preview(f).split("\n…")[0].length, PREVIEW_LIMIT);
  assert.deepEqual(downloadOptions("blob:test", "run.sh"), {
    url: "blob:test",
    filename: "review-run.sh.txt",
    saveAs: true,
    conflictAction: "uniquify",
  });
  assert.throws(() => readText("bad.dcd", encode("abc")), /Unsupported/);
  assert.throws(() => readText("bad.log", new Uint8Array([0xff])), /UTF-8/);
  assert.throws(() => readText("bad.txt", encode("abc\0")), /UTF-8/);
  assert.throws(() => readText("bad.txt", encode("Bearer " + fake())), /credential/);
  await assert.rejects(inspectLocal({ name: "x.txt", size: FILE_LIMIT + 1 }), /256/);
});

test("failed alarm scheduling drops the credential", async () => {
  let state = {};
  const app = workspace({
    store: {
      get: async () => state,
      set: async (next) => {
        state = next;
      },
    },
    notify: async () => {},
    schedule: async () => {
      throw new Error();
    },
    now: () => NOW,
    fetcher: () => {
      throw Error();
    },
  });
  const result = await app.respond({
    action: "connect",
    system: "cpu",
    token: fake(),
    issueTime: NOW,
  });
  assert.match(result.error, /locked/);
  assert.equal("token" in state, false);
});

test("reconnection requires forgetting the old session and invalidates review", async () => {
  const h = harness();
  await h.connect();
  const { result } = await h.call("review", draft);
  assert.ok((await h.connect({ system: "gpu" })).error);
  await h.call("forget");
  await h.connect({ token: fake() });
  assert.ok((await h.call("submit", { ...draft, ticket: result.ticket, confirmed: true })).error);
  assert.equal(h.requests.length, 0);
});

test("a late 403 cannot erase a newly connected session", async () => {
  let release;
  const h = harness(
    () =>
      new Promise((resolve) => {
        release = resolve;
      })
  );
  await h.connect();
  const old = h.call("list");
  await new Promise((resolve) => setImmediate(resolve));
  await h.call("forget");
  await h.connect({ token: fake(), system: "lumi" });
  release(new Response(null, { status: 403 }));
  assert.ok((await old).error);
  assert.equal(h.stored().system, "lumi");
  assert.ok(h.stored().end);
});

test("malformed checksum, corrupted header and binary output cannot reach preview", async () => {
  const api = (output, opts = {}) =>
    client("gpu", fake(), new AbortController().signal, (url) =>
      url.endsWith("checksum?path=%2Fa.txt")
        ? json({ output })
        : new Response(opts.data ?? "ok", { headers: opts.headers })
    );
  await assert.rejects(api(null).download("/a.txt"), /Checksum/);
  await assert.rejects(api(null, { data: "binary\0" }).download("/a.txt"), /UTF-8/);
  const checksum = createHash("sha256").update("ok").digest("hex");
  await assert.rejects(
    api({ checksum }, { headers: { "X-Checksum-SHA256": "mismatch" } }).download("/a.txt"),
    /Checksum/
  );
  const digest = createHash("sha256").update("ok").digest("base64");
  const file = await api(
    { checksum },
    { headers: { "Content-Digest": "sha-256=:" + digest + ":" } }
  ).download("/a.txt");
  assert.ok(file.verified);
});

test("submission rejects invalid input before any request", async () => {
  const h = harness();
  await h.connect();
  for (const change of [
    { script: "" },
    { script: "#!/bin/bash\n#SBATCH -A other\nexit 0" },
    { script: "#!/bin/bash\n#SBATCH --account=other\nexit 0" },
    { directory: "relative" },
    { account: "" },
  ]) {
    assert.ok((await h.call("review", { ...draft, ...change })).error);
  }
  assert.equal(h.requests.length, 0);
});

test("official sign-in stays top-level without portal permissions", async () => {
  const html = await readFile(new URL("../panel.html", import.meta.url), "utf8");
  const { SYSTEMS } = await import("../firecrest.mjs");
  const manifest = JSON.parse(await readFile(new URL("../manifest.json", import.meta.url)));
  assert.match(manifest.content_security_policy.extension_pages, /frame-src 'none'/);
  assert.doesNotMatch(html, /<iframe|<form|<script[^>]+https?:/i);
  const links = [...html.matchAll(/<a\b[^>]+>/g)].map((m) => m[0]);
  assert.equal(links.length, 5);
  for (const tag of links)
    assert.ok(tag.includes('target="_blank"') && tag.includes('rel="noreferrer"'));
  for (const site of ["www.roihu.csc.fi", "www.lumi.csc.fi", "my.csc.fi", "my-eurohpc.eu"]) {
    assert.ok(links.some((link) => link.includes('href="https://' + site + '/"')));
  }
  assert.equal(SYSTEMS.cpu.tokenPage, "https://my.csc.fi/firecrest-token");
  assert.equal(SYSTEMS.gpu.tokenPage, SYSTEMS.cpu.tokenPage);
  assert.equal(
    SYSTEMS.lumi.tokenPage,
    "https://www.lumi.csc.fi/pun/sys/dashboard/custom/firecrest_auth"
  );
});

test("dangerous script controls and expired approvals fail before any dispatch", async () => {
  const h = harness();
  await h.connect();
  const invalid = await h.call("review", { ...draft, script: draft.script + "\u202e" });
  assert.ok(invalid.error);
  const { result } = await h.call("review", draft);
  h.time(NOW + 24 * HOUR);
  const stale = await h.call("submit", { ...draft, ticket: result.ticket, confirmed: true });
  assert.ok(stale.error);
  assert.equal(h.requests.length, 0);
});
