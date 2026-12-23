// FirecREST v2, CSC generation v1. Keep all remote shapes in this module.
import { controls, checkFile, FILE_LIMIT, Problem, readText, requireSafeText } from "./safety.mjs";

export const SYSTEMS = Object.freeze({
  cpu: {
    name: "Roihu CPU",
    api: "https://api.roihu.csc.fi/v1/",
    tokenPage: "https://my.csc.fi/firecrest-token",
  },
  gpu: {
    name: "Roihu GPU",
    api: "https://api.roihu.csc.fi/v1/",
    tokenPage: "https://my.csc.fi/firecrest-token",
  },
  lumi: {
    name: "LUMI",
    api: "https://api.lumi.csc.fi/v1/",
    tokenPage: "https://www.lumi.csc.fi/pun/sys/dashboard/custom/firecrest_auth",
  },
});

export function centre(key) {
  if (typeof key !== "string" || !Object.hasOwn(SYSTEMS, key)) throw new Problem("centre");
  return SYSTEMS[key];
}

export function jobId(id) {
  if (typeof id !== "string" || !/^\d{1,20}(?:_\d{1,10})?$/.test(id)) throw new Problem("job");
  return id;
}

export function remotePath(path) {
  if (
    typeof path !== "string" ||
    !path.startsWith("/") ||
    path.length > 4096 ||
    controls.test(path) ||
    /[\x00-\x1f\x7f\\]/.test(path) ||
    path.split("/").some((part) => part === "." || part === "..")
  ) {
    throw new Problem("path");
  }
  return path;
}

export function submission({ account, directory, script }) {
  if (
    typeof account !== "string" ||
    !/^[\w][\w.-]{0,99}$/.test(account) ||
    typeof script !== "string" ||
    !/^#![^\n]+\n/.test(script) ||
    script.length > 32768 ||
    controls.test(script) ||
    /\x00|^\s*#SBATCH\s+.*(?:--account\b|-A)/m.test(script)
  )
    throw new Problem("script");
  const job = { workingDirectory: remotePath(directory), account, script };
  requireSafeText(JSON.stringify(job));
  return { job };
}

const terminal = new Set([
  "COMPLETED",
  "CANCELLED",
  "FAILED",
  "TIMEOUT",
  "OUT_OF_MEMORY",
  "PREEMPTED",
  "NODE_FAIL",
  "BOOT_FAIL",
  "DEADLINE",
  "REVOKED",
  "SPECIAL_EXIT",
]);
export function finished(state) {
  return terminal.has(state.toUpperCase().split(/[ +]/)[0]);
}

function jobs(body) {
  if (body?.jobs === null) return [];
  if (!Array.isArray(body?.jobs)) throw new Problem("shape");
  return body.jobs.map((job) => {
    if (
      typeof job?.status?.state !== "string" ||
      !job.status.state ||
      typeof job.name !== "string" ||
      typeof job.workingDirectory !== "string"
    ) {
      throw new Problem("shape");
    }
    return {
      id: jobId(job.jobId),
      name: job.name,
      state: job.status.state,
      directory: job.workingDirectory,
    };
  });
}

// Never buffer an unrestricted response. Content-Length alone can be misleading.
async function bounded(response, max) {
  if (Number(response.headers.get("content-length")) > max) {
    await response.body?.cancel();
    throw new Problem("limit");
  }
  const reader = response.body?.getReader();
  if (!reader) throw new Problem("shape");
  const parts = [];
  let size = 0;
  while (true) {
    const { done, value } = await reader.read();
    if (done) break;
    size += value.byteLength;
    if (size > max) {
      await reader.cancel();
      throw new Problem("limit");
    }
    parts.push(value);
  }
  const bytes = new Uint8Array(size);
  let offset = 0;
  for (const part of parts) {
    bytes.set(part, offset);
    offset += part.length;
  }
  return bytes;
}

async function verify(bytes, headers, checksum) {
  const digest = new Uint8Array(await crypto.subtle.digest("SHA-256", bytes));
  const hex = Array.from(digest, (b) => b.toString(16).padStart(2, "0")).join("");
  const standard = headers.get("content-digest") ?? headers.get("digest");
  const direct = headers.get("x-checksum-sha256");
  if (standard !== null) {
    const value = /(?:^|,\s*)sha-256=:?([\w+/]+=*):?(?:,|$)/i.exec(standard)?.[1];
    if (value !== btoa(String.fromCharCode(...digest))) throw new Problem("checksum");
  }
  if (direct !== null && direct.toLowerCase() !== hex) throw new Problem("checksum");
  if (checksum !== null) {
    const { algorithm = "SHA-256", checksum: expected } = checksum?.output ?? {};
    if (algorithm !== "SHA-256" || typeof expected !== "string" || expected.toLowerCase() !== hex)
      throw new Problem("checksum");
  }
  return { sha256: hex, verified: checksum !== null || standard !== null || direct !== null };
}

export function client(system, token, signal, fetcher = fetch) {
  const base = centre(system).api;
  const compute = "compute/" + system + "/jobs";
  const ops = "filesystem/" + system + "/ops/";

  async function request(route, { path, body, raw, optional } = {}) {
    const url = new URL(route, base);
    if (path !== undefined) url.searchParams.set("path", remotePath(path));
    const payload = body ? JSON.stringify(body) : undefined;
    requireSafeText(path ?? "", token);
    requireSafeText(payload ?? "", token);
    const headers = { Authorization: "Bearer " + token };
    if (body) headers["Content-Type"] = "application/json";
    try {
      const response = await fetcher(url.href, {
        method: body ? "POST" : "GET",
        headers,
        body: payload,
        credentials: "omit",
        redirect: "error",
        cache: "no-store",
        referrerPolicy: "no-referrer",
        signal: AbortSignal.any([signal, AbortSignal.timeout(20000)]),
      });
      if (response.status === 401 || response.status === 403) throw new Problem("auth");
      if (optional && [404, 405, 501].includes(response.status)) return null;
      if (!response.ok) throw new Problem("request");
      const bytes = await bounded(response, raw ? FILE_LIMIT : 2 * 1024 * 1024);
      if (raw) return { bytes, headers: response.headers };
      const parsed = JSON.parse(new TextDecoder("utf-8", { fatal: true }).decode(bytes));
      if (parsed === null) throw new Problem("shape");
      requireSafeText(JSON.stringify(parsed), token);
      return parsed;
    } catch (error) {
      if (body && error?.code !== "auth") throw new Problem("uncertain");
      throw error instanceof Problem ? error : new Problem("network");
    }
  }

  return {
    async list() {
      return jobs(await request(compute)).slice(0, 100);
    },
    async status(id) {
      const matches = jobs(await request(compute + "/" + jobId(id))).filter((j) => j.id === id);
      if (matches.length !== 1) throw new Problem("shape");
      return matches[0];
    },
    async output(id, directory) {
      const body = await request(compute + "/" + jobId(id) + "/metadata");
      const name =
        Array.isArray(body?.jobs) && body.jobs.find((j) => j.jobId === id)?.standardOutput;
      if (typeof name !== "string" || !name || name.includes("%")) throw new Problem("shape");
      return remotePath(name.startsWith("/") ? name : remotePath(directory) + "/" + name);
    },
    async files(path) {
      const body = await request(ops + "ls", { path: remotePath(path) });
      if (body?.output === null) return [];
      if (!Array.isArray(body?.output)) throw new Problem("shape");
      return body.output.slice(0, 100).map((row) => {
        if (
          typeof row?.name !== "string" ||
          row.name.includes("/") ||
          typeof row.type !== "string" ||
          typeof row.size !== "string"
        )
          throw new Problem("shape");
        return { name: row.name, type: row.type, size: row.size };
      });
    },
    async download(path) {
      const name = remotePath(path).split("/").at(-1);
      checkFile(name, 0);
      const { bytes, headers } = await request(ops + "download", { path, raw: true });
      const file = readText(name, bytes);
      requireSafeText(file.text, token);
      const checksum = await request(ops + "checksum", { path, optional: true });
      return { ...file, ...(await verify(bytes, headers, checksum)) };
    },
    async submit(reviewed) {
      const body = await request(compute, { body: reviewed });
      try {
        return jobId(body?.jobId);
      } catch {
        throw new Problem("uncertain");
      }
    },
  };
}
