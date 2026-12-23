import { countdown, MINUTE } from "./sessions.mjs";
import { examples, guidance } from "./examples.mjs";
import { centre } from "./firecrest.mjs";
import { downloadOptions, inspectLocal, preview, safeMessage } from "./safety.mjs";

const el = (id) => document.getElementById(id);
const all = (selector) => document.querySelectorAll(selector);
const on = (id, handler) => el(id).addEventListener("click", handler);
const system = () => el("system").value;
let session = {};
let pending;
let busy = false;

function tell(text, error = false) {
  el("notice").textContent = text;
  el("notice").classList.toggle("bad", error);
  el("notice").hidden = !text;
  if (text) el("notice").scrollIntoView({ block: "nearest" });
}

function section(name) {
  for (const button of all("[data-section]")) {
    const active = name === button.dataset.section;
    button.setAttribute("aria-pressed", active);
    el(button.dataset.section).hidden = !active;
  }
  tell("");
  window.scrollTo(0, 0);
}
for (const button of all("[data-section]")) {
  button.addEventListener("click", () => section(button.dataset.section));
}

let view;
function switchView(name) {
  view = name;
  for (const button of all("[data-view]")) {
    button.setAttribute("aria-pressed", name === button.dataset.view);
  }
  el("editor").value = examples[name].text;
  el("editor").readOnly = name === "native";
  el("editor").scrollTop = 0;
  el("filename").textContent = examples[name].title;
  el("explain").textContent = examples[name].hint;
  el("reviewLink").hidden = name !== "slurm";
  el("copy").textContent = "Copy";
}
for (const b of all("[data-view]")) b.addEventListener("click", () => switchView(b.dataset.view));
el("editor").oninput = () => {
  if (view !== "native") examples[view].text = el("editor").value;
};
switchView("python");
on("copy", async () => {
  try {
    await navigator.clipboard.writeText(el("editor").value);
    el("copy").textContent = "Copied";
    setTimeout(() => {
      el("copy").textContent = "Copy";
    }, 1600);
  } catch {
    el("editor").select();
    tell("Text selected. Copy with Ctrl+C or ⌘C.");
  }
});
on("reviewLink", () => {
  section("jobs");
  el("account").focus();
});
on("showScript", () => {
  section("prepare");
  switchView("slurm");
  el("editor").focus();
});
el("topic").onchange = () => {
  el("guidance").textContent = guidance[el("topic").value];
};
el("topic").onchange();

async function call(action, data = {}) {
  try {
    return await chrome.runtime.sendMessage({ action, system: system(), ...data });
  } catch {
    return {
      error: "Extension unavailable. Reopen this panel. Check the queue before resubmitting.",
    };
  }
}

function controls() {
  const locked = !session.end || session.end <= Date.now();
  for (const b of all("[data-remote]")) b.disabled = busy || locked;
  for (const p of all(".requires")) p.hidden = !locked;
  el("watch").disabled = busy || locked || Boolean(session.watch);
  el("system").disabled = busy || !locked;
  el("sessionBar").classList.toggle("active", !locked);
  el("manage").textContent = locked ? (session.reason ? "Reconnect" : "Connect") : "Session";
  el("clock").hidden = locked;
  el("sessionStatus").textContent = locked
    ? ({ expired: "Session expired", auth: "Access refused", locked: "Session locked" }[
        session.reason
      ] ?? "Local only")
    : session.verified
      ? "API reachable"
      : "Session ready · unverified";
  el("watchBox").hidden = !session.watch;
  el("completion").hidden = !session.completed;
  el("jobDot").textContent = session.completed ? "●" : session.watch ? "◷" : "";
  el("watched").textContent = session.watch
    ? "Watching " + session.watch.id + " · " + (session.watch.state || "First check pending")
    : "";
  el("finished").textContent = session.completed
    ? "Job " + session.completed.id + " · " + session.completed.state
    : "";
  tick();
}

function clearRemote() {
  for (const id of ["queue", "remoteList", "jobStatus", "exact", "target"])
    el(id).replaceChildren();
  for (const id of ["jobId", "directory", "remoteFile", "account", "workdir"]) el(id).value = "";
  pending = null;
  el("approval").close();
}

function tick() {
  const remaining = (session.end || 0) - Date.now();
  el("clock").textContent = countdown(remaining);
  el("warning").textContent =
    remaining > 0 && remaining <= 60 * MINUTE
      ? remaining <= 15 * MINUTE
        ? "15 minutes or less left"
        : "One hour or less left"
      : "";
  if (session.end && remaining <= 0) {
    session = { reason: "expired" };
    el("connection").close();
    clearRemote();
    controls();
    refresh();
  }
}

function render(next) {
  if (session.end && (session.end !== next.end || session.system !== next.system)) {
    clearRemote();
    el("connection").close();
  }
  session = next;
  if (session.end) el("system").value = session.system;
  controls();
}

async function refresh() {
  const reply = await call("status");
  if (reply.result) render(reply.result);
  else {
    render({ reason: "locked" });
    tell(reply.error, true);
  }
}
chrome.runtime.onMessage.addListener((message) => {
  if (message.refresh) refresh();
});
setInterval(tick, 1000);
setInterval(refresh, 30000);
window.addEventListener("focus", refresh);
el("system").onchange = clearRemote;

on("manage", async () => {
  await refresh();
  const active = Boolean(session.end);
  const target = centre(system());
  el("connectTitle").textContent = target.name + " · FirecREST";
  el("connectionHelp").textContent = active
    ? "Forget this local session to switch centres. This does not revoke the token on the server."
    : "Sign in only in the official portal. Return here for a session of up to 24 hours.";
  el("tokenLink").href = target.tokenPage;
  el("entry").hidden = el("connect").hidden = active;
  el("forget").hidden = !active;
  el("connectError").textContent = "";
  el("connection").showModal();
});
el("connection").oncancel = (event) => {
  if (el("connect").disabled) event.preventDefault();
};
el("connection").onclose = () => {
  el("personal").value = el("issued").value = "";
  el("confirmedTime").checked = el("fallback").open = false;
};
on("closeSession", () => el("connection").close());
on("connect", async () => {
  const token = el("personal").value.trim();
  el("personal").value = "";
  const issueTime = el("confirmedTime").checked ? Date.parse(el("issued").value) : null;
  el("connect").disabled = el("closeSession").disabled = true;
  const reply = await call("connect", { token, issueTime });
  el("connect").disabled = el("closeSession").disabled = false;
  if (reply.error) {
    el("connectError").textContent = reply.error;
    el("fallback").open = true;
    return;
  }
  el("connection").close();
  render(reply.result);
  tell("Session stored locally. Refresh Jobs to check access.");
});
on("forget", async () => {
  const reply = await call("forget");
  if (reply.error) {
    el("connectError").textContent = reply.error;
    return;
  }
  el("connection").close();
  render(reply.result);
  tell("Token forgotten. Local drafts and files remain in this panel.");
});

async function remote(action, data, show) {
  if (busy || !session.end) return;
  busy = true;
  controls();
  tell("Working…");
  try {
    const reply = await call(action, data);
    await refresh();
    if (reply.error) {
      tell(reply.error, true);
      return;
    }
    if (session.end) {
      tell("");
      show(reply.result);
    } else if (action === "submit")
      tell("Session ended. Check the official queue before submitting again.", true);
  } catch (error) {
    tell(safeMessage(error), true);
  } finally {
    busy = false;
    controls();
  }
}

function entry(parent, text, click) {
  const b = document.createElement("button");
  b.textContent = text;
  b.onclick = click;
  el(parent).append(b);
  return b;
}

const files = [];
let chosen;
function inspect(index) {
  chosen = files[index];
  el("inspect").hidden = !chosen;
  el("localList").replaceChildren();
  el("fileCount").textContent = files.length || "";
  files.forEach((f, i) =>
    entry("localList", f.name + " · " + f.size + " B", () => inspect(i)).setAttribute(
      "aria-pressed",
      i === index
    )
  );
  el("inspectedName").textContent = chosen?.name ?? "";
  el("preview").textContent = chosen ? preview(chosen) : "";
  el("integrity").textContent = chosen?.sha256
    ? (chosen.verified ? "SHA-256 verified" : "No remote checksum · local SHA-256 only") +
      "\n" +
      chosen.sha256
    : "Local file · no upload";
}
function add(file) {
  if (files.length >= 10) {
    tell("Ten files open. Remove a file first.", true);
    return;
  }
  inspect(files.push(file) - 1);
}
async function ingest(list) {
  const batch = Array.from(list);
  section("files");
  const errors = new Set();
  for (const file of batch) {
    if (files.length >= 10) {
      errors.add("Ten files open. Remove a file first.");
      break;
    }
    try {
      add(await inspectLocal(file));
    } catch (error) {
      errors.add(safeMessage(error));
    }
  }
  if (errors.size) tell([...errors].join(" "), true);
}
el("localFiles").onchange = (event) => {
  ingest(event.target.files);
  event.target.value = "";
};
window.addEventListener("dragover", (event) => {
  event.preventDefault();
  el("drop").classList.add("over");
});
window.addEventListener("dragleave", () => el("drop").classList.remove("over"));
window.addEventListener("drop", (event) => {
  event.preventDefault();
  el("drop").classList.remove("over");
  if (!el("connection").open && !el("approval").open && event.dataTransfer.files.length) {
    ingest(event.dataTransfer.files);
  }
});
on("remove", () => {
  files.splice(files.indexOf(chosen), 1);
  inspect(0);
  tell("");
});
on("save", async () => {
  const url = URL.createObjectURL(new Blob([chosen.text], { type: "text/plain;charset=utf-8" }));
  try {
    await chrome.downloads.download(downloadOptions(url, chosen.name));
    tell("Save requested. Check Chrome Downloads for the final status.");
  } catch {
    tell("Save cancelled or unavailable.", true);
  } finally {
    setTimeout(() => URL.revokeObjectURL(url), 60000);
  }
});

on("browse", () => {
  const path = el("directory").value;
  remote("files", { path }, (rows) => {
    el("remoteList").replaceChildren();
    tell("Showing " + rows.length + " entries (limit 100). Select a path to review.");
    for (const row of rows)
      entry("remoteList", row.name + " · " + row.type + " · " + row.size + " B", () => {
        const field = row.type === "d" ? "directory" : "remoteFile";
        el(field).value = path.replace(/\/$/, "") + "/" + row.name;
        el(field).focus();
      });
  });
});
on("fetchFile", () => {
  if (files.length >= 10) {
    tell("Remove a file first.", true);
    return;
  }
  remote("download", { path: el("remoteFile").value }, (file) => {
    add(file);
    el("inspect").scrollIntoView({ block: "start" });
  });
});
on("list", () =>
  remote("list", {}, (rows) => {
    el("queue").replaceChildren();
    if (!rows.length) tell("No jobs in this time window.");
    for (const job of rows)
      entry("queue", job.id + " · " + job.state + " · " + job.name, () => {
        el("jobId").value = job.id;
        el("directory").value = job.directory;
        el("jobId").focus();
      });
  })
);
on("status", () =>
  remote("job", { id: el("jobId").value }, (job) => {
    el("jobStatus").textContent = job.id + " · " + job.state + " · " + job.name;
    el("directory").value = job.directory;
  })
);
on("watch", () => remote("watch", { id: el("jobId").value }, render));
on("stop", () => remote("stop", {}, render));
on("output", () =>
  remote("output", {}, (path) => {
    section("files");
    el("remoteFile").value = path;
    el("remoteFile").focus();
  })
);

on("review", () => {
  const details = {
    account: el("account").value,
    directory: el("workdir").value,
    script: examples.slurm.text,
  };
  remote("review", details, (review) => {
    pending = { ...details, ticket: review.ticket };
    el("target").textContent = [
      centre(review.system).name,
      "Account · " + review.job.account,
      "Directory · " + review.job.workingDirectory,
    ].join("\n");
    el("exact").textContent = review.job.script;
    el("agree").checked = false;
    el("submit").disabled = true;
    el("approval").showModal();
  });
});
el("agree").onchange = () => {
  el("submit").disabled = !el("agree").checked;
};
el("approval").onclose = () => {
  pending = null;
};
on("cancel", () => el("approval").close());
on("submit", () => {
  if (!el("agree").checked || !pending) return;
  const approval = pending;
  pending = null;
  el("approval").close();
  remote("submit", { ...approval, confirmed: true }, (id) => {
    el("jobId").value = id;
    tell("Submitted job " + id + ". Select Watch to track it.");
  });
});
refresh();
