// Only static, local error descriptions may cross the worker boundary.
const messages = {
  active: "A session is already active. Forget it before switching.",
  locked: "Session locked. Reconnect with a new personal token.",
  auth: "Access refused (401/403). Session cleared. Reconnect or check your access.",
  expired: "Session expired. Your editor and files are still available.",
  issue: "For an opaque token, confirm its actual issue time within the past 24 hours.",
  invalid: "Check the personal token and its expiry. Paste just the token.",
  centre: "Select an available centre and system.",
  path: "Use an absolute remote path without dot segments or control characters.",
  job: "Enter a numeric Slurm ID, optionally with a numeric array index.",
  shape: "Unexpected FirecREST response. Check the job or file on the official portal.",
  network: "Request failed or timed out. Check the portal and your connection.",
  request: "FirecREST refused this request. Check the path, job and permissions.",
  limit: "Response exceeds the workspace limit. Use the official portal.",
  binary: "Only plain UTF-8 simulation text without binary control characters is accepted.",
  type: "Unsupported file name. Choose a text simulation input, script, log or output.",
  size: "File exceeds the 256 KiB local limit.",
  checksum: "Checksum missing, unsupported or mismatched. Output blocked.",
  review: "Review this submission again. Confirmation expired or details changed.",
  script:
    "Provide an account, absolute working directory and a Slurm script with a shebang. Set the account only in the account field.",
  uncertain: "Submission result unknown. Check the official queue before submitting again.",
  watch: "A watch is already active. Stop it before changing jobs.",
  secret: "Possible credential detected. Remove it before continuing.",
  unknown: "Operation unavailable. Check the extension and try again.",
};

export class Problem extends Error {
  constructor(code) {
    super(messages[code] ?? messages.unknown);
    this.code = code;
  }
}

export function safeMessage(error) {
  return error instanceof Problem ? (messages[error.code] ?? messages.unknown) : messages.unknown;
}

export function requireSafeText(text, secret) {
  if (
    (secret && text.includes(secret)) ||
    /\bbearer\s+\S+|\beyJ[\w-]+\.[\w-]+\.[\w-]+|\b(?:firecrest_token|access_token)\s*[:=]\s*\S+/i.test(
      text
    )
  ) {
    throw new Problem("secret");
  }
}

export const FILE_LIMIT = 256 * 1024;
export const PREVIEW_LIMIT = 8192;
const extensions =
  /\.(?:txt|log|out|err|in|inp|lmp|lammps|data|dump|lammpstrj|xyz|pdb|gro|top|itp|mdp|xvg|csv|tsv|json|yaml|yml|py|sh|sbatch|slurm|dat|ndx|cif|xml)$/i;
export const controls =
  /[\u0000-\u0008\u000b\u000c\u000e-\u001f\u007f-\u009f\u202a-\u202e\u2066-\u2069]/u;

export function checkFile(name, size) {
  if (
    typeof name !== "string" ||
    name.length > 200 ||
    /[\\/:\r\n\t]/.test(name) ||
    controls.test(name) ||
    !extensions.test(name)
  )
    throw new Problem("type");
  if (!Number.isSafeInteger(size) || size < 0 || size > FILE_LIMIT) throw new Problem("size");
}

export function readText(name, bytes) {
  checkFile(name, bytes.byteLength);
  let text;
  try {
    text = new TextDecoder("utf-8", { fatal: true, ignoreBOM: true }).decode(bytes);
  } catch {
    throw new Problem("binary");
  }
  if (controls.test(text)) throw new Problem("binary");
  requireSafeText(text);
  requireSafeText(name);
  return { name, size: bytes.byteLength, text };
}

export async function inspectLocal(file) {
  checkFile(file.name, file.size);
  return readText(file.name, new Uint8Array(await file.arrayBuffer()));
}

export function preview(file) {
  return (
    file.text.slice(0, PREVIEW_LIMIT) +
    (file.text.length > PREVIEW_LIMIT ? "\n… Preview truncated at 8,192 characters." : "")
  );
}

export function downloadOptions(url, name) {
  checkFile(name, 0);
  // Even shell scripts are saved as plain text, never opened automatically.
  return {
    url,
    filename: "review-" + name.replace(/[^a-zA-Z0-9._-]/g, "_") + ".txt",
    saveAs: true,
    conflictAction: "uniquify",
  };
}
