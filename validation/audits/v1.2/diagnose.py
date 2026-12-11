# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Read-only bench inspection; all new artifacts stay beside this script."""
import csv
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent / "diagnostics"
OUT.mkdir(exist_ok=True)
sys.path[:0] = [str(ROOT), str(ROOT / "validation/scripts/fieldsolver")]
from schema.validator import IcarionConfigValidator
from run_p2_b_evidence import test_result_row

validator = IcarionConfigValidator(ROOT / "schema")
rows = []
for folder in ("validation/config", "validation/configs"):
    for path in sorted((ROOT / folder).rglob("*.json")):
        ok, errors = validator.validate_file(path)
        rows.append({"path": str(path.relative_to(ROOT)), "valid": ok, "errors": errors})
(OUT / "schema_results.json").write_text(json.dumps(rows, indent=2) + "\n")
counts = Counter((str(Path(row["path"]).parent), row["valid"]) for row in rows)
with (OUT / "schema_summary.csv").open("w") as f:
    writer = csv.writer(f)
    writer.writerow(["directory", "schema_valid", "count"])
    writer.writerows((*key, value) for key, value in sorted(counts.items()))

inventory = []
for directory in ("validation", "tests", ".github/workflows", "examples/fieldsolver/einzel_lens"):
    for path in sorted((ROOT / directory).rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or "audits" in path.parts:
            continue
        inventory.append({"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size})
(OUT / "inventory.json").write_text(json.dumps(inventory, indent=2) + "\n")
policy = json.loads((ROOT / "validation/fieldsolver/physical_validation_thresholds.json").read_text())
with (OUT / "physical_thresholds.csv").open("w") as f:
    writer = csv.writer(f)
    writer.writerow(["case", "metric", "limit", "comparator", "units", "normalization", "gated", "rationale"])
    for case, metrics in policy["cases"].items():
        for metric, spec in metrics.items():
            writer.writerow([case, metric, *[spec.get(k, "") for k in ("limit", "comparator", "units", "normalization", "gated", "rationale")]])

# Synthetic text only; no validation inputs/reference outputs are changed.
synthetic = OUT / "synthetic_failed_pytest.log"
synthetic.write_text("1 failed, 251 passed in 34.03s\n")
probe = test_result_row("audit.synthetic_failed_log", synthetic, "passed in")
(OUT / "log_marker_probe.json").write_text(json.dumps(probe, indent=2) + "\n")
source_files = subprocess.check_output(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], cwd=ROOT).decode().split("\0")
hashes = {}
for name in source_files:
    p = ROOT / name
    if name and p.is_file() and not name.startswith("validation/audits/"):
        hashes[name] = hashlib.sha256(p.read_bytes()).hexdigest()
(OUT / "source_snapshot.json").write_text(json.dumps({"commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), "files": hashes}, indent=2) + "\n")
print(f"Schema: {sum(r['valid'] for r in rows)}/{len(rows)} valid")
print("Synthetic failed pytest log classified:", probe["status"])
print("Inventory entries:", len(inventory))
