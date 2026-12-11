# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Reject missing members of the audited default configuration inventory.

Custom directories define an explicit custom selection; their nonempty check
remains the caller's responsibility. This check never launches simulations.
"""

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INVENTORY = ROOT / "validation/audits/v1.2/B1_CONFIGURATION_INVENTORY.csv"


def missing_configs(directory, pattern="*.json", *, root=ROOT, inventory=INVENTORY):
    directory = Path(directory).resolve()
    with Path(inventory).open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    expected = []
    for row in rows:
        if row["classification"] not in ("A", "B") or not row["path"].startswith("validation/configs/"):
            continue
        path = root / row["path"]
        if path.parent.resolve() == directory and path.match(pattern):
            expected.append(path)
    return [path for path in expected if not path.is_file()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--pattern", default="*.json")
    args = parser.parse_args()
    missing = missing_configs(args.directory, args.pattern)
    for path in missing:
        print(f"Missing required configuration: {path}")
    return int(bool(missing))


if __name__ == "__main__":
    raise SystemExit(main())
