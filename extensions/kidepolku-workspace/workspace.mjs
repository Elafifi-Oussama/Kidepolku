import { centre, client, finished, jobId, submission } from "./firecrest.mjs";
import { dueWarning, expiresAt, MINUTE } from "./sessions.mjs";
import { Problem, requireSafeText, safeMessage } from "./safety.mjs";

function visible(state) {
  const { system, end, reason, watch, completed, verified } = state;
  return { system, end, reason, watch, completed, verified };
}

async function fingerprint(job) {
  const bytes = new TextEncoder().encode(JSON.stringify(job));
  return Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256", bytes))).join(".");
}

// All state transitions share one queue. Network waits stay outside it so a user
// can forget a session even while a remote request is pending.
export function workspace({ store, schedule, notify, fetcher, now = Date.now }) {
  let queue = Promise.resolve();
  let controller = new AbortController();
  let polling = false;
  function serial(task) {
    const next = queue.then(task);
    queue = next.catch(() => {});
    return next;
  }

  async function save(state) {
    await store.set(state);
    try {
      await schedule(state.end, Boolean(state.watch));
    } catch {
      // Do not retain a credential if its expiry cannot be scheduled.
      controller.abort();
      controller = new AbortController();
      await store.set({ reason: "locked", system: state.system });
      throw new Problem("locked");
    }
    return state;
  }

  async function lock(reason, system) {
    controller.abort();
    controller = new AbortController();
    return save({ reason, system });
  }

  async function current() {
    const state = await store.get();
    if (!state.end) return state;
    if (state.end <= now()) {
      const locked = await lock("expired", state.system);
      await notify("Session expired. Reconnect in the side panel.");
      return locked;
    }
    const warning = dueWarning(state, now());
    if (warning) {
      state.warned = warning;
      await store.set(state);
      await notify("Session has " + warning + " minutes or less remaining.");
    }
    return state;
  }

  function requireSession(state, system, version) {
    if (!state.end || state.system !== system || (version && state.version !== version)) {
      throw new Problem("locked");
    }
  }

  async function begin(message) {
    const state = await current();
    const { action, system } = message;
    if (action === "status") return { result: visible(state) };
    if (action === "forget") return { result: visible(await lock("locked", state.system)) };
    if (action === "connect") {
      if (state.end) throw new Problem("active");
      centre(system);
      const token = message.token;
      const end = expiresAt(token, message.issueTime, now());
      controller.abort();
      controller = new AbortController();
      await save({ system, token, end, version: crypto.randomUUID(), verified: false });
      return { result: visible(await current()) };
    }
    if (action === "poll" && !state.watch) return { result: null };
    requireSession(state, system);
    if (action === "watch") {
      if (state.watch) throw new Problem("watch");
      state.watch = { id: jobId(message.id) };
      delete state.completed;
      return { result: visible(await save(state)) };
    }
    if (action === "stop") {
      delete state.watch;
      return { result: visible(await save(state)) };
    }
    if (action === "review" || action === "submit") {
      const body = submission(message);
      requireSafeText(JSON.stringify(body), state.token);
      const digest = await fingerprint(body);
      if (action === "review") {
        state.review = { ticket: crypto.randomUUID(), digest, until: now() + 2 * MINUTE };
        await store.set(state);
        return { result: { ticket: state.review.ticket, job: body.job, system } };
      }
      const review = state.review;
      if (
        !review ||
        message.confirmed !== true ||
        review.ticket !== message.ticket ||
        now() >= review.until ||
        digest !== review.digest
      ) {
        throw new Problem("review");
      }
      // Consume before dispatch. A timeout is never a reason to submit again.
      delete state.review;
      await store.set(state);
      return { state, body, signal: controller.signal };
    }
    return { state, signal: controller.signal };
  }

  async function dispatch(message) {
    const work = await serial(() => begin(message));
    if ("result" in work) return work.result;
    const { state, signal } = work;
    const { action, id, path } = message;
    const api = client(state.system, state.token, signal, (url, options) => {
      if (signal.aborted || now() >= state.end) throw new Problem("locked");
      return (fetcher ?? fetch)(url, options);
    });
    let result;
    try {
      switch (action) {
        case "list":
          result = await api.list();
          break;
        case "job":
          result = await api.status(id);
          break;
        case "files":
          result = await api.files(path);
          break;
        case "download":
          result = await api.download(path);
          break;
        case "submit":
          result = await api.submit(work.body);
          break;
        case "poll":
          result = await api.status(state.watch.id);
          break;
        case "output":
          if (!state.completed) throw new Problem("job");
          result = await api.output(state.completed.id, state.completed.directory);
          break;
        default:
          throw new Problem("unknown");
      }
      requireSafeText(JSON.stringify(result), state.token);
    } catch (error) {
      await serial(async () => {
        const latest = await current();
        if (latest.version !== state.version) return;
        if (error instanceof Problem && error.code === "auth") {
          await lock("auth", latest.system);
          await notify("Access refused. Session locked. Reconnect on the official site.");
        } else if (action === "poll" && latest.watch?.id === state.watch.id) {
          delete latest.watch;
          await save(latest);
          await notify("Job watch stopped. Check job status manually.");
        }
      });
      throw error;
    }
    return serial(async () => {
      const latest = await current();
      if (action === "submit" && latest.version !== state.version) throw new Problem("uncertain");
      requireSession(latest, state.system, state.version);
      latest.verified = true;
      if (action === "poll" && latest.watch?.id === result.id) {
        if (finished(result.state)) {
          delete latest.watch;
          latest.completed = { id: result.id, state: result.state, directory: result.directory };
          await save(latest);
          await notify("Watched job finished. Review its output in the side panel.");
        } else {
          latest.watch.state = result.state;
          await store.set(latest);
        }
      } else {
        await store.set(latest);
      }
      return result;
    });
  }

  async function alarm(name) {
    const info = await dispatch({ action: "status" });
    if (name !== "watch" || !info.watch || polling) return;
    polling = true;
    try {
      await dispatch({ action: "poll", system: info.system });
    } finally {
      polling = false;
    }
  }

  async function respond(message) {
    try {
      if (message?.action === "poll") throw new Problem("unknown");
      return { result: await dispatch(message) };
    } catch (error) {
      return { error: safeMessage(error) };
    }
  }
  return { respond, alarm };
}
