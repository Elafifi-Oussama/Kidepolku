# Kidepolku Workspace · W01

A Chrome 120+ Manifest V3 side panel for local simulation drafts and optional
FirecREST access. No build, external scripts, tracking or Kidepolku server.
The Python package and the extension run separately.

**Verification boundary.** The panel, service worker logic and request shapes passed
offline tests with simulated Chrome and FirecREST interfaces. Public OpenAPI documents
were checked for both sites. There was no authenticated API call, real job submission
or live file transfer. The local Chromium installation refused unpacked loading
with “Loading of unpacked extensions is disabled by the administrator.” Native
side-panel opening, Chrome notifications, alarms during sleep, download prompts
and an authenticated session still need a user check on a permitted Chrome profile.

## Load and try locally

1. Use a checkout containing this directory. Open `chrome://extensions` in desktop
   Chrome. Enable **Developer mode** at the top right if permitted by your organisation.
2. Select **Load unpacked** and choose the directory containing this manifest,
   `extensions/kidepolku-workspace`. Do not select the repository root or a ZIP.
3. Open Chrome's **Extensions** menu, pin **Kidepolku Workspace** and click its
   icon. Use the portal links at the bottom to open the official site in its own tab.
4. In **Prepare**, edit the Kidepolku draft, inspect **LAMMPS** and **Slurm**, and
   try **Copy**. The assistant gives static guidance. No AI service runs here.
5. In **Files**, select or drop a small UTF-8 input or log. No login is needed
   for these steps. **Jobs** remains locked offline.

The Python example imports the repository's argon example. With Kidepolku installed,
save the draft in the repository root and run it there with a fresh `argon-plan`
directory. It prepares 216 argon sites at 85 K for 2,000 steps of 2 fs. The native
reference was compared byte for byte with the prepared `in.lammps`. The panel
does not execute Python or regenerate input as you type. The Slurm template is
editable. Check the partition, environment, launcher, account and time request
for the selected centre. Stage `system.data` and `in.lammps` separately in an
existing directory via the official portal. The extension has no file upload action.

## Local session and security

- Choose **Roihu CPU**, **Roihu GPU** or **LUMI**. **Connect → Open official token
  page** opens [MyCSC](https://my.csc.fi/firecrest-token) or the
  [LUMI tool](https://www.lumi.csc.fi/pun/sys/dashboard/custom/firecrest_auth)
  in a new top-level tab. All sign-in stays on the official site. There is no
  portal iframe, proxy, content script, password collection or portal DOM access.
- Personal tokens can access your files and jobs. Use only a trusted local installation.
  Only the masked FirecREST field accepts a session credential. Never put secrets
  into drafts, filenames, chats or logs. The panel clears the field on use or close.
  The service worker accepts messages only from this extension's panel URL.
- The only token store is `chrome.storage.session`, in browser memory. A single
  session is bound to the selected system. **Session → Forget token** clears it
  locally. To revoke access at the issuer, follow the [CSC instructions](https://docs.csc.fi/supercomputing/firecrest/connecting/).
  Closing the panel alone leaves the watch active. Restarting Chrome clears session storage.
- The countdown uses a locally decoded JWT `exp`, capped at 24 hours from entry.
  Decoding is a timing hint. The server validates access. If the expiry is absent
  or unreadable, confirm the actual issue time in local time for a 24-hour deadline.
  An invalid or expired claim fails closed. **Session ready · unverified** means no
  successful FirecREST request yet. **Refresh** in Jobs checks access.
- Warnings are due with 60 and 15 minutes left. Chrome may delay alarms while
  asleep. Expiry is rechecked on wake, before requests and before accepting results.
  Expiry, forgetting or a 401/403 clears credentials and the watch, aborts in-flight
  requests and locks actions. Reconnect manually with a fresh personal token.
  There is no renewal or automatic retry. Open drafts and files survive a lock
  in this panel. Closing or reloading the panel discards them.
- No access tokens are written to logs or returned in errors. The worker uses
  fixed error messages and discards remote error bodies. Credential pattern checks
  are partial safeguards. Never use the file gate to inspect secret material.
  Session memory is accessible to trusted extension code and local debugging tools.
- Requests go directly to the chosen API over HTTPS with a bearer header, no cookies,
  redirects, referrer or HTTP cache. Text is displayed as text, never evaluated as
  markup. Local previews, clipboard contents and assistant choices are never sent
  to a Kidepolku service. Chrome and the OS control local clipboard and download history.

## Files and jobs

**Files** accepts up to ten text files, each at most 256 KiB. Supported suffixes
include `.in`, `.lammps`, `.data`, `.pdb`, `.gro`, `.top`, `.mdp`, `.sbatch`,
`.log`, `.out`, `.csv` and `.txt`. See [the allowlist](safety.mjs). Unexpected
extensions, invalid UTF-8 and binary control characters are rejected. Only the first
8,192 UTF-16 code units are displayed. **Save text as…** uses the full accepted text
and suggests a unique, sanitised filename ending in `.txt`. Chrome asks where to save.

With an active session, list an absolute directory or enter a remote text path.
Remote lists show up to 100 entries with a 2 MiB response cap. **Download to file
gate** reads capped bytes into memory, checks SHA-256 against the checksum endpoint
and checks supported digest headers when present. A mismatch or malformed digest
blocks preview and saving. If the checksum route returns 404, 405 or 501 and there
is no supported digest, the panel explicitly marks the local hash as unverified.
A changing file may fail verification. Larger transfers and binary trajectories are
outside W01.

**Jobs → Refresh** shows up to 100 jobs in the API's default window. Choose a job
or enter a numeric ID, optionally with a numeric array index. **Status** is a
one-time query. **Watch** checks one job roughly once per minute, subject to Chrome
scheduling. **Stop watching** leaves the remote job untouched. A terminal state,
including failure, ends polling and requests a notification. **Find output** looks
up standard output. Review the path in **Files** and download explicitly. If metadata
is missing or still contains a Slurm substitution, enter the actual path manually.
A watch error stops automatic polling. Check the official queue before resuming.

**Review script and allocation** shows centre, account, working directory and
the complete Slurm script. A checkbox and a separate **Submit once** action
are required. The worker binds one approval to those settings and the active
session for two minutes. It consumes approval before sending a single POST.
This operation may spend allocation time. No local files accompany the script.
A timeout or missing job ID is ambiguous. Check the queue before any further attempt.
The template is a starting point, with no cluster compatibility guarantee.

## Implementation and permissions

`panel.html`, `panel.css` and `panel.mjs` provide the interface.
`worker.mjs` adapts Chrome APIs. `workspace.mjs` serializes session updates separately
from network waits. `sessions.mjs` computes deadlines. `safety.mjs` enforces text
limits and static errors. `firecrest.mjs` isolates the protocol. `examples.mjs`
contains local examples and guidance.

| Permission | Purpose |
| --- | --- |
| `sidePanel` | Open the workspace next to the active tab from the extension icon. |
| `storage` | Keep the credential, deadline, watch and approval state in session memory only. |
| `alarms` | Schedule expiry, warnings and one watched job. |
| `notifications` | Show generic session and watch notices without job data. OS settings may suppress them. |
| `downloads` | Save only on a user click with `saveAs` and `conflictAction: "uniquify"`. |
| Two host permissions | Only `https://api.roihu.csc.fi/*` and `https://api.lumi.csc.fi/*` for direct FirecREST requests. |

### API contract

Checked 2026-12-23 UTC against [CSC connection details](https://docs.csc.fi/supercomputing/firecrest/connecting/),
[LUMI documentation](https://docs.lumi-supercomputer.eu/development/api/firecrest/),
[Roihu OpenAPI](https://api.roihu.csc.fi/v1/openapi.json) and
[LUMI OpenAPI](https://api.lumi.csc.fi/v1/openapi.json). Both schemas reported
FirecREST 2.6.3 under generation `/v1/`. The system segment is `cpu` or `gpu`
on Roihu and `lumi` on LUMI. All seven operation definitions below matched between
the two downloaded specifications.

| Method and relative path | Fields used |
| --- | --- |
| GET `compute/{system}/jobs` | `jobs[]`, `jobId`, `name`, `status.state`, `workingDirectory` |
| GET `compute/{system}/jobs/{id}` | One matching ID in `jobs[]` |
| GET `compute/{system}/jobs/{id}/metadata` | `jobs[].standardOutput` |
| POST `compute/{system}/jobs` | JSON `job` with `script`, `workingDirectory`, `account`. Expect 201 and `jobId`. |
| GET `filesystem/{system}/ops/ls?path=…` | `output[]` with `name`, `size`, `type` |
| GET `filesystem/{system}/ops/download?path=…` | Direct bytes per small-file guidance. OpenAPI leaves the payload schema unspecified. |
| GET `filesystem/{system}/ops/checksum?path=…` | `output.checksum` and `output.algorithm` with SHA-256 default |

Actual response encodings, scheduler policies, job metadata paths, authenticated
browser access and end-to-end permissions remain unverified. W01 targets desktop
Chrome only. It offers no live AI, back-end storage or automatic transfer to a cluster.

## Verification

From this directory with Node 24, run the dependency-free unit suite. The optional
browser test also needs Playwright available to Node and a Chromium executable
(`CHROMIUM` defaults to `/usr/bin/chromium`). Neither is a runtime dependency.

```bash
node --test tests/*.test.mjs
node --test tests/panel-smoke.cjs
```

The smoke test serves the panel from intercepted local resources in an isolated
browser context. It replaces the Chrome boundary and remote transport. It tests
the actual worker and panel modules at 320, 375 and 500 px with no external requests.
Test-only session values are generated in memory.

### Manual checklist for an authorised desktop

- Load unpacked, check the extension error list, pin, open and close the side panel.
- Open each official link in a top-level tab. Confirm the panel never sees portal contents.
- Check all three previews, Copy, file selection, drag and drop, binary refusal,
  truncation, removal and the native Save As prompt. Cancel a save to test recovery.
- Confirm the locked Jobs view. With an authorised session, check countdown,
  warnings, Forget, expiry and reconnect. Verify that local drafts survive expiry.
- If read access is authorised, inspect an existing job, notification, output path
  and checksum on a small stable text file. Verify approval details and **Cancel**.
  No live submission is needed for this checklist.
