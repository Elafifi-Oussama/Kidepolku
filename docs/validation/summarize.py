"""Summarize a private, coded copy of SESSION_DATA.csv using only the standard library."""

import argparse
import csv
from collections import Counter
from pathlib import Path
from statistics import median

Row = dict[str, str]
CASES = range(1, 8)
IDS = {f"P{i:02}" for i in range(1, 16)}
FIELDS = (
    (
        "session state route engine install_failed a_start_s ready_s a_end_s a_ok a_hints a_errors "
        "b_start_s b_end_s b_mode b_ok b_hints b_errors c_start_s c_end_s c_hints"
    ).split()
    + [f"{mode}_{i:02}" for mode in ("manual", "checked") for i in CASES]
    + (
        "control_false_alarm clarity trust time_saved reuse_intent would_try capability day14"
    ).split()
)
CHOICES = {
    "route": {"fresh", "prepared", "rescue"},
    "engine": {"installed", "present", "absent"},
    "b_mode": {"real", "dry", "failed"},
    "would_try": {"yes", "unsure", "no"},
    "capability": {"setup", "install", "cluster", "openmm", "analysis", "other", "none"},
    "day14": {"yes", "no"},
    **{key: set("12345") for key in ("clarity", "trust", "time_saved", "reuse_intent")},
}


def _validate(row: Row) -> None:
    for key in FIELDS[2:]:
        value = row[key]
        if not value:
            continue
        if key in CHOICES:
            valid = value in CHOICES[key]
        elif key.endswith(("_s", "_hints", "_errors")):
            valid = value.isascii() and value.isdigit() and len(value) <= 5
        else:
            valid = value in {"0", "1"}
        if not valid:
            raise ValueError(f"{row['session']} has an invalid code in {key}.")
    for key in ("route", "engine", "a_start_s", "a_end_s", "a_ok", "b_mode", "b_ok"):
        if not row[key]:
            raise ValueError(f"{row['session']} needs {key}.")
    times = []
    for task in "abc":
        start, end = row[f"{task}_start_s"], row[f"{task}_end_s"]
        if bool(start) != bool(end) or (start and not row[f"{task}_hints"]):
            raise ValueError(f"Check task {task.upper()} times and hints.")
        if start:
            times.append(int(start))
            if task == "a" and row["ready_s"]:
                times.append(int(row["ready_s"]))
            times.append(int(end))
    if times != sorted(times):
        raise ValueError("Check elapsed times. Use one continuous stopwatch.")
    if row["route"] != "prepared" and not row["install_failed"]:
        raise ValueError("Record whether the initial install failed.")
    if row["a_ok"] == "1" and not row["ready_s"]:
        raise ValueError("A successful water check requires a ready time.")
    if row["b_ok"] == "1" and (not row["b_end_s"] or row["b_mode"] == "failed"):
        raise ValueError("A successful B needs times and a real or dry output.")
    if row["b_mode"] == "real" and row["engine"] == "absent":
        raise ValueError("Real output requires a local engine.")
    if row["route"] == "rescue" and row["install_failed"] != "1":
        raise ValueError("A switch to a prepared environment counts as an install failure.")
    if row["route"] == "prepared" and row["install_failed"]:
        raise ValueError("Leave installation failure blank for a prepared start.")
    if not row["c_start_s"] and any(
        value
        for key, value in row.items()
        if key.startswith(("manual_", "checked_")) or key == "control_false_alarm"
    ):
        raise ValueError("Record task C timing before scoring any cases.")


def read_rows(path: Path) -> list[Row]:
    """Accept only the supplied columns and unique study codes. Ignore empty slots."""
    rows = []
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != FIELDS:
            raise ValueError("Use the original CSV header and comma delimiter.")
        for row in reader:
            if (
                None in row
                or None in row.values()
                or row["session"] not in IDS
                or row["session"] in seen
            ):
                raise ValueError("Check column counts and unique P01–P15 codes.")
            seen.add(row["session"])
            if not any(row[k] for k in FIELDS[1:]):
                continue
            if row["state"] != "closed":
                raise ValueError("Close the row or remove unfinished data before analysis.")
            _validate(row)
            rows.append(row)
    return rows


def _median(values: list[int]) -> str:
    return f"{median(values):g} (n={len(values)})" if values else "unavailable (n=0)"


def summarize(rows: list[Row]) -> str:
    """Calculate fixed-denominator gates and descriptive measures without individual data."""
    n = len(rows)
    if not n:
        return "No closed sessions. Decision pending."
    real = [r for r in rows if r["a_ok"] == r["b_ok"] == "1" and r["b_mode"] == "real"]
    fresh = [r for r in real if r["route"] == "fresh"]
    onboard = [int(r["b_end_s"]) - int(r["a_start_s"]) for r in fresh]
    core = sum(t < 3600 for t in onboard)
    post = [int(r["b_end_s"]) - int(r["ready_s"]) for r in fresh]
    attempts = [r for r in rows if r["route"] != "prepared"]
    checks = [sum(r[f"checked_{i:02}"] == "1" for r in rows) for i in CASES]
    found = sum(checks)
    yes = sum(r["would_try"] == "yes" for r in rows)
    capabilities = Counter(
        r["capability"] for r in rows if r["capability"] not in ("", "none")
    )
    reuse_replies = [r for r in rows if r["day14"]]
    controls = [r for r in rows if r["control_false_alarm"]]
    output = [
        f"Closed sessions {n}/15",
        f"Fresh core under 1 h {core}/{n} ({core / n:.1%} observed). Real A+B all routes {len(real)}/{n}.",
        f"Dry B successes {sum(r['b_ok'] == '1' and r['b_mode'] == 'dry' for r in rows)}/{n}",
        f"Fresh onboarding median seconds {_median(onboard)}",
        f"Fresh post-install median seconds {_median(post)}. Under 15 min {sum(t < 900 for t in post)}/{n}.",
        f"Install failures {sum(r['install_failed'] == '1' for r in attempts)}/{len(attempts)} attempts"
        if attempts
        else "No installation attempts.",
    ]
    for task in "abc":
        timed = [r for r in rows if r[f"{task}_start_s"]]
        durations = [int(r[f"{task}_end_s"]) - int(r[f"{task}_start_s"]) for r in timed]
        hints = [int(r[f"{task}_hints"]) for r in timed]
        output.append(
            f"{task.upper()} median seconds {_median(durations)}. Hints {sum(hints)}, median {_median(hints)}."
        )
    paired = [
        (r[f"manual_{i:02}"], r[f"checked_{i:02}"])
        for r in rows
        for i in range(1, 6)
        if r[f"manual_{i:02}"] and r[f"checked_{i:02}"]
    ]
    output.extend(
        [
            f"Checked detections {found}/{7 * n} ({found / (7 * n):.1%}). Cases 01–07 {checks}.",
            f"Paired setup reviews {len(paired)}. Recovered {paired.count(('0', '1'))}, lost {paired.count(('1', '0'))}.",
            f"Control false alarms {sum(r['control_false_alarm'] == '1' for r in controls)}/{len(controls)} observed."
            if controls
            else "No control observations.",
            f"Would try {yes}/{n}. Capability counts {capabilities.most_common()}.",
            f"Day 14 reuse {sum(r['day14'] == 'yes' for r in reuse_replies)}/{len(reuse_replies)} replies."
            if reuse_replies
            else "No day 14 replies.",
        ]
    )
    for key in ("clarity", "trust", "time_saved", "reuse_intent"):
        output.append(f"{key} median {_median([int(r[key]) for r in rows if r[key]])}")
    if n < 15:
        output.append("Decision pending. Complete 15 sessions.")
    elif core >= 10 and found >= 84 and yes >= 8:
        output.append(
            "Numeric gates met. Review safety and paired evidence before choosing the next pilot."
        )
    else:
        output.append("Hold expansion. Fix the main usability or trust problem first.")
    return "\n".join(output)


def main() -> None:
    """Print aggregate metrics from one coded study file."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    try:
        print(summarize(read_rows(args.csv)))
    except (ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
