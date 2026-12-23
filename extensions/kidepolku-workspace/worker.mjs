import { workspace } from "./workspace.mjs";
import { MINUTE, THRESHOLDS } from "./sessions.mjs";

const panel = chrome.runtime.getURL("panel.html");
const state = workspace({
  store: {
    async get() {
      return (await chrome.storage.session.get("session")).session ?? {};
    },
    async set(session) {
      await chrome.storage.session.set({ session });
    },
  },
  async schedule(end, watching) {
    await chrome.alarms.clearAll();
    if (!end) return;
    await chrome.alarms.create("expire", { when: end });
    for (const n of THRESHOLDS) {
      const when = end - n * MINUTE;
      if (when > Date.now()) await chrome.alarms.create("warn" + n, { when });
    }
    if (watching) await chrome.alarms.create("watch", { periodInMinutes: 1 });
  },
  async notify(message) {
    // OS notification settings must never interfere with a session lock.
    await chrome.notifications
      .create({
        type: "basic",
        title: "Kidepolku Workspace",
        message,
        iconUrl: chrome.runtime.getURL("mark.png"),
      })
      .catch(() => {});
  },
});

chrome.sidePanel.setPanelBehavior({ openPanelOnActionClick: true });
chrome.runtime.onMessage.addListener((message, sender, reply) => {
  if (sender.id !== chrome.runtime.id || sender.url !== panel) return false;
  state.respond(message).then(reply);
  return true;
});
chrome.alarms.onAlarm.addListener(({ name }) => {
  state
    .alarm(name)
    .catch(() => {})
    .finally(() => {
      chrome.runtime.sendMessage({ refresh: true }).catch(() => {});
    });
});
