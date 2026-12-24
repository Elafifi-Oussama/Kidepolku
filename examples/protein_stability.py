"""Inspect one saved protein run or consecutive continuation folders without rerunning MD."""

import argparse
import json
from pathlib import Path

from kidepolku import ProteinRun


def main() -> None:
    """Print a structural summary and optionally save all frames and file hashes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folders", type=Path, nargs="+", help="Trusted folders in time order"
    )
    parser.add_argument(
        "--discard", type=int, default=0, help="Initial NPT samples to omit"
    )
    parser.add_argument("--json", type=Path, help="New file for the full structural report")
    args = parser.parse_args()
    first, *following = [ProteinRun.open(path) for path in args.folders]
    report = first.protein_stability(*following, discard=args.discard)
    print(report["limits"])
    print("Retained samples", report["frames"])
    print("Time range (ps)", report["times_ps"][0], report["times_ps"][-1])
    values = report["ca_rmsf_nm"]
    peak = values.index(max(values))
    print("Largest Cα RMSF", report["labels"][peak], values[peak], "nm")
    rg = report["gyration"]
    print("Mean radius of gyration", rg["mean"], "nm")
    print("Corrected SEM", "withheld" if rg["sem"] is None else f"{rg['sem']} nm")
    for warning in rg["warnings"]:
        print(warning)
    counts = report["backbone"]["counts"]
    print("Mean backbone hydrogen bond count", sum(counts) / len(counts))
    print(
        "Residues with a DSSP class change",
        sum(len(set(column)) > 1 for column in zip(*report["dssp"], strict=True)),
    )
    if args.json:
        with args.json.open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")


if __name__ == "__main__":
    main()
