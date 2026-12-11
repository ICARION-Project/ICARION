#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Execute an isolated release run; never import an older build or campaign.

This command is expensive. Infrastructure tests must use synthetic fixtures,
not invoke this command to run physical validation.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

from release_acceptance import (
    FAIL,
    ROOT,
    VERSION,
    artifact_inventory,
    binaries,
    external_executable_identity,
    source_identity,
    verify_external_executables,
    verify_release,
)
from test_suite_evidence import run_suite


def save(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def execute(command, log):
    print(f"Running {' '.join(command)}; log: {log}", flush=True)
    with log.open("x", encoding="utf-8") as stream:
        result = subprocess.run(command, cwd=ROOT, stdout=stream,
                                stderr=subprocess.STDOUT, check=False,
                                env=dict(os.environ, OMP_NUM_THREADS="1",
                                         OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
    return result.returncode


def current_identity(root, original):
    external = external_executable_identity({name: entry["path"]
                                             for name, entry in original["external_executables"].items()})
    return dict(original, source=source_identity(), binaries=binaries(root / "compiled"),
                external_executables=external)


def stage(root, name, identity, command=None):
    before = current_identity(root, identity)
    if before != identity:
        raise ValueError(f"{name}: source/build changed before execution")
    code = 1
    error = None
    try:
        if name in ("cpp", "python"):
            code = run_suite(name, root / "compiled", root / name, identity)
        else:
            code = execute(command, root / f"{name}.log")
    except Exception as exc:
        error = str(exc)
    finally:
        after = current_identity(root, identity)
        save(root / f"{name}.receipt.json", {
            "schema_version": VERSION, "stage": name, "command": command,
            "identity_start": before, "identity_end": after, "returncode": code,
            "error": error, "artifacts": artifact_inventory(root / name),
        })
    if code != 0 or after != before or error:
        raise ValueError(f"{name} failed (exit {code}): {error or 'see retained logs'}")


def run(args):
    root = args.output_dir.resolve()
    # Existing runners emit repository-relative paths. Keep all generated output
    # under the already ignored run area, so it cannot change the source digest.
    root.relative_to(ROOT / "validation/runs")
    root.mkdir(parents=True, exist_ok=False)
    verdict = {"schema_version": VERSION, "release_verdict": FAIL}
    try:
        source = source_identity()
        run_id = str(uuid.uuid4())
        if source["dirty"] and not args.diagnostic:
            raise ValueError("clean approved checkout required; use --diagnostic for development")
        save(root / "source_before_build.json", source)
        # Explicit imports turn missing runtime dependencies into an early failure.
        execute_code = execute([sys.executable, "-c",
                                "import pytest, matplotlib, numpy, scipy, h5py, gmsh, "
                                "jsonschema, meshio, skfem"], root / "dependencies.log")
        if execute_code:
            raise ValueError("missing validation dependency; see dependencies.log")
        for name in ("elmergrid", "elmersolver"):
            value = getattr(args, name)
            resolved = shutil.which(value)
            if resolved is None:
                raise ValueError(f"required Elmer executable unavailable: {name}={value}")
            setattr(args, name, str(Path(resolved).resolve()))
        external = external_executable_identity({"ElmerGrid": args.elmergrid,
                                                 "ElmerSolver": args.elmersolver})
        save(root / "external_executables_start.json", external)
        verdict.update(run_id=run_id, external_executables=external)
        (root / "build").mkdir()
        build = root / "compiled"
        commands = (
            ["cmake", "-S", str(ROOT), "-B", str(build), "-DCMAKE_BUILD_TYPE=Release",
             "-DUSE_GPU_ACCEL=OFF", "-DICARION_BUILD_TESTS=ON"],
            ["cmake", "--build", str(build), "--parallel", str(args.jobs)],
        )
        codes = []
        for index, command in enumerate(commands):
            codes.append(execute(command, root / "build" / f"step_{index}.log"))
            save(root / "build" / f"step_{index}.json",
                 {"run_id": run_id, "command": command, "returncode": codes[-1]})
            if codes[-1]:
                raise ValueError(f"fresh build failed (exit {codes[-1]})")
        if source_identity() != source:
            raise ValueError("source changed while building")
        identity = {"schema_version": VERSION, "run_id": run_id,
                    "source": source, "binaries": binaries(build),
                    "external_executables": external,
                    "diagnostic": args.diagnostic}
        verify_external_executables(identity)
        save(root / "identity.json", identity)
        shutil.copy2(build / "CMakeCache.txt", root / "build/CMakeCache.txt")
        save(root / "build.receipt.json", {
            "schema_version": VERSION, "stage": "build", "commands": commands,
            "source_before_build": source, "identity_start": identity,
            "identity_end": identity, "returncode": 0, "process_returncodes": codes,
            "artifacts": artifact_inventory(root / "build"),
        })
        scripts = ROOT / "validation/scripts/fieldsolver"
        for suite in ("cpp", "python"):
            stage(root, suite, identity)
        common = [sys.executable, str(scripts / "run_fieldsolver_physical_validation.py"),
                  "--preset", "release", "--fieldsolver", str(build / "src/fieldsolver"),
                  "--icarion-main", str(build / "src/icarion_main"),
                  "--builder", str(ROOT / "tools/fieldsolver_geometry_build.py"),
                  "--reference-solver", "scikit-fem"]
        stage(root, "p1", identity, common + ["--cases", "PV-01,PV-05,PV-07",
                                             "--output-dir", str(root / "p1")])
        stage(root, "p2", identity, common + ["--tet-element-order", "2",
                                             "--fieldsolver-timeout-s", "600",
                                             "--output-dir", str(root / "p2")])
        supplement = [sys.executable, str(scripts / "run_fem_release_supplement.py"),
                      "--fieldsolver", str(build / "src/fieldsolver"),
                      "--elmergrid", args.elmergrid, "--elmersolver", args.elmersolver,
                      "--output-dir", str(root / "supplement")]
        if args.elmer_modules:
            supplement += ["--elmer-modules", str(args.elmer_modules.resolve())]
        if args.diagnostic:
            supplement += ["--allow-dirty"]
        stage(root, "supplement", identity, supplement)
        stage(root, "closure", identity,
              [sys.executable, str(scripts / "run_p2_b_evidence.py"),
               "--validation-run", str(root)])
        verdict["release_verdict"] = verify_release(root, require_clean=not args.diagnostic)
    except Exception as exc:
        verdict["error"] = str(exc)
        print(str(exc), file=sys.stderr)
    save(root / "release_evidence.json", verdict)
    print(verdict["release_verdict"])
    return 1 if verdict["release_verdict"] == FAIL else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="new directory below validation/runs; never reused")
    parser.add_argument("--elmergrid", default=os.environ.get("ELMERGRID", "ElmerGrid"))
    parser.add_argument("--elmersolver", default=os.environ.get("ELMERSOLVER", "ElmerSolver"))
    parser.add_argument("--elmer-modules", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--diagnostic", action="store_true",
                        help="permit dirty development source, never release PASS")
    return run(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
