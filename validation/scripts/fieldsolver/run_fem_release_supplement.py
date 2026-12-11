#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run mandatory extended static-FEM release checks; not full release acceptance."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_identity():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()
    return {"commit": git("rev-parse", "HEAD"),
            "status": git("status", "--porcelain", "--untracked-files=all")}


def campaigns(args, output):
    scripts = ROOT / "validation/scripts/fieldsolver"
    common = ["--fieldsolver", str(args.fieldsolver.resolve())]
    external = ["--elmergrid", str(args.elmergrid.resolve()),
                "--elmersolver", str(args.elmersolver.resolve())]
    if args.elmer_modules:
        external += ["--elmer-modules", str(args.elmer_modules.resolve())]
    for name, script, extra in (
        ("spherical", "run_spherical_capacitor.py", []),
        ("elmer_matching", "run_elmer_comparison.py", external),
        ("elmer_separate", "run_elmer_comparison.py",
         external + ["--external-mesh-scale", "0.9"]),
    ):
        yield name, [sys.executable, str(scripts / script), *common, *extra,
                     "--output-dir", str(output / name)]


def validate_summary(report):
    checks = report.get("checks", [])
    if report.get("status") != "PASS" or not checks or any(
        check.get("status") != "PASS" for check in checks
    ):
        raise ValueError("campaign missing successful nonempty checks")


def run(args):
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {"status": "FAIL", "scope": "static FEM release supplement only",
              "campaigns": []}
    def save():
        (output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    save()
    try:
        initial = source_identity()
        report["source_start"] = initial
        if initial["status"] and not args.allow_dirty:
            raise ValueError("clean checkout required; --allow-dirty is diagnostic only")
        binary_hash = sha256(args.fieldsolver)
        report["fieldsolver_sha256"] = binary_hash
        report["driver_sha256"] = sha256(__file__)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", PYTHONUNBUFFERED="1")
        for name, command in campaigns(args, output):
            row = {"name": name, "command": command, "status": "FAIL"}
            report["campaigns"].append(row)
            save()
            print(f"Starting {name}; log: {output / (name + '.log')}", flush=True)
            with (output / (name + ".log")).open("w") as log:
                result = subprocess.run(command, cwd=ROOT, env=env, stdout=log,
                                        stderr=subprocess.STDOUT, check=False)
            row["returncode"] = result.returncode
            if result.returncode:
                raise RuntimeError(f"{name} exited {result.returncode}")
            summary = output / name / "summary.json"
            data = json.loads(summary.read_text())
            validate_summary(data)
            row.update(status="PASS", checks=len(data["checks"]),
                       summary_sha256=sha256(summary))
            save()
        report["source_end"] = source_identity()
        if report["source_end"] != initial or sha256(args.fieldsolver) != binary_hash:
            raise RuntimeError("source identity or executable changed during campaign")
        # Dirty runs may test physics but never carry a release-supplement PASS.
        report["status"] = "DIAGNOSTIC_PASS" if args.allow_dirty else "PASS"
    except Exception as exc:
        report["error"] = str(exc)
        print(str(exc), file=sys.stderr)
    save()
    return 0 if report["status"] in ("PASS", "DIAGNOSTIC_PASS") else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fieldsolver", "elmergrid", "elmersolver", "output-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--elmer-modules", type=Path)
    parser.add_argument("--allow-dirty", action="store_true",
                        help="diagnostic run only; never emits release-supplement PASS")
    return run(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
