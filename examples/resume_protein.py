"""Continue one trusted Kidepolku prepared-chain run in a separate directory."""

import argparse
import json
from pathlib import Path

from kidepolku import ProteinRun


def main() -> None:
    """Inspect an NPT checkpoint, require approval and check continuity."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Trusted local run with restart.chk")
    parser.add_argument("--steps", type=int, required=True, help="Additional NPT steps")
    parser.add_argument("--output", type=Path, required=True, help="New or empty folder")
    args = parser.parse_args()
    prior = ProteinRun.open(args.run)
    print(json.dumps(prior.review_extension(steps=args.steps), indent=2))
    print("Use only native checkpoints you trust on the same OpenMM build and hardware.")
    if input("Resume this NPT block with unchanged settings? [yes/no] ") != "yes":
        return
    block = prior.extend_npt(steps=args.steps, reviewed=True, directory=args.output)
    print(block.directory)
    print("New block only")
    print(block.temperature, block.pressure, block.density, sep="\n")
    report = prior.npt_window(block)
    print("Consecutive NPT samples", report["frames"])
    print("Combined time range (ps)", report["times_ps"][0], report["times_ps"][-1])
    print(report["limits"])


if __name__ == "__main__":
    main()
