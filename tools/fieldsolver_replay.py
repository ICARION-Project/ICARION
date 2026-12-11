#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Extract and verify a self-contained FieldSolver solve from an HDF5 artifact."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import h5py


def extract(source: Path, destination: Path) -> Path:
    # Never use source_path attributes as output filenames.
    filenames = {"resolved_config": "resolved-input.json", "source_config": "source-input.json",
                 "geometry": "geometry-manifest.json", "mesh": "mesh.msh",
                 "geometry_build_spec": "geometry-build.json"}
    verified = {}
    with h5py.File(source, "r") as handle:
        group = handle["fieldsolver_provenance"]
        version = group.attrs["format_version"]
        if isinstance(version, bytes):
            version = version.decode("utf-8")
        if version != "1.0.0":
            raise ValueError(f"Unsupported FieldSolver provenance version: {version}")
        for role, dataset in group.items():
            if role not in filenames:
                raise ValueError(f"Unsupported input role: {role}")
            data = dataset[:].tobytes()
            expected = dataset.attrs["sha256"]
            if isinstance(expected, bytes):
                expected = expected.decode("ascii")
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"SHA-256 mismatch: {role}")
            verified[role] = data
    config = json.loads(verified["resolved_config"])
    solver = config["fieldsolver"]
    if solver["geometry"]["type"] == "imported_mesh":
        if "mesh" not in verified:
            raise ValueError("Imported geometry has no embedded mesh")
        solver["geometry"]["mesh_file"] = "mesh.msh"
    solver["path_base"] = "config"
    for index, output in enumerate(solver["outputs"]):
        output["path"] = f"replayed-{index}.h5"
    destination = destination.resolve()
    destination.mkdir(parents=True, exist_ok=False)
    for role, data in verified.items():
        (destination / filenames[role]).write_bytes(data)
    path = destination / "fieldsolver.json"
    path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field_h5", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="New directory; existing directories are refused")
    args = parser.parse_args()
    print(extract(args.field_h5, args.output_dir))
