"""Review a proposed expression for the effective cutoff."""

from kidepolku import UnitError, fs, nm

try:
    cutoff = 0.85 * nm + 2 * fs
except UnitError as problem:
    raise SystemExit(f"[ERROR] {problem}") from None
print(cutoff)
