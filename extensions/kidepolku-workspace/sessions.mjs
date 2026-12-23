import { Problem } from "./safety.mjs";

export const MINUTE = 60000;
const DAY = 24 * 60 * MINUTE;
export const THRESHOLDS = [60, 15];

export function countdown(ms) {
  const s = Math.max(0, Math.ceil(ms / 1000));
  return [Math.floor(s / 3600), Math.floor(s / 60) % 60, s % 60]
    .map((n) => String(n).padStart(2, "0"))
    .join(":");
}

// Decode only to shorten local lifetime. The issuing service authenticates requests.
function expiryClaim(value) {
  const segments = value.split(".");
  if (segments.length !== 3) return undefined;
  try {
    const encoded = segments[1].replace(/-/g, "+").replace(/_/g, "/");
    const bytes = Uint8Array.from(atob(encoded), (c) => c.charCodeAt(0));
    const payload = JSON.parse(new TextDecoder("utf-8", { fatal: true }).decode(bytes));
    return payload?.exp;
  } catch {
    return undefined;
  }
}

export function expiresAt(value, issueTime, now) {
  if (
    typeof value !== "string" ||
    !value ||
    value.length > 16384 ||
    !/^[a-zA-Z0-9._~+/-]+=*$/.test(value)
  )
    throw new Problem("invalid");
  const exp = expiryClaim(value);
  let end;
  if (exp !== undefined) {
    if (!Number.isSafeInteger(exp) || !Number.isSafeInteger(exp * 1000))
      throw new Problem("invalid");
    end = Math.min(now + DAY, exp * 1000);
  } else {
    if (!Number.isSafeInteger(issueTime) || issueTime > now) throw new Problem("issue");
    end = issueTime + DAY;
  }
  if (end <= now) throw new Problem("expired");
  return end;
}

export function dueWarning(session, now) {
  const remaining = session.end - now;
  if (remaining <= 0) return null;
  const level = remaining <= 15 * MINUTE ? 15 : remaining <= 60 * MINUTE ? 60 : null;
  return level && (!session.warned || level < session.warned) ? level : null;
}
