# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Summarize retained evidence without modifying it or running campaigns."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).parent / "diagnostics"
sys.path.insert(0, str(ROOT / "validation/scripts/fieldsolver"))
from run_p2_b_evidence import FUNCTIONAL_CASES, PV10_REQUIRED_CASES, classify

records = []
paths = subprocess.check_output(["rg", "--files", "-uuu", "build"], cwd=ROOT, text=True).splitlines()
for name in paths:
    if Path(name).name not in {"release_evidence.json", "summary.json", "provenance.json"}:
        continue
    p = ROOT / name
    try:
        data = json.loads(p.read_text())
    except (ValueError, OSError):
        continue
    if isinstance(data, dict):
        rec = {"path": name, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
        rec.update({k: v for k, v in data.items() if isinstance(v, (str, bool, int, float))})
        for k in ("source_start", "source_end"):
            if k in data:
                rec[k] = data[k]
        if "manifest" in data and isinstance(data["manifest"], dict):
            m = data["manifest"]
            rec["manifest"] = {k: m[k] for k in ("git_hash", "timestamp_utc", "executables", "tet_element_order") if k in m}
        for k in ("checks", "results", "p2_closure_results", "campaigns"):
            if isinstance(data.get(k), list):
                rec[k + "_count"] = len(data[k])
        records.append(rec)
(OUT / "historical_evidence.json").write_text(json.dumps(records, indent=2) + "\n")
rows = [{"case": case, "status": "PASS", "metrics": {"finite_metric": 0.0}, "limits": {"finite_metric": 1.0}}
        for case in (*FUNCTIONAL_CASES, *PV10_REQUIRED_CASES)]
rows.append({"case": "PV-02.rot_fd", "status": "NOT_RUN", "metrics": {}})
(OUT / "classifier_status_probe.json").write_text(json.dumps({
    "scope": "isolated classifier, not a complete campaign or forged release certificate",
    "input": rows, "decision": classify(rows)}, indent=2) + "\n")
print("Historical summaries inspected:", len(records))
print("Classifier with PV-02.rot_fd NOT_RUN:", classify(rows))
