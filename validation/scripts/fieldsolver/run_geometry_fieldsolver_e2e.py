#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Release gate for generated FieldSolver geometry manifests used by real solves."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path
from typing import Any

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
TOLERANCES = {
    "phi_max_abs": 2.0e-2,
    "Ex_max_abs": 2.0e-2,
    "Ey_max_abs": 2.0e-2,
    "Ez_max_abs": 2.0e-2,
}


def run(cmd: list[str], cwd: Path = ROOT) -> None:
    subprocess.run(cmd, cwd=cwd, check=True)


def write_json(path: Path, value: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def create_rz_step(path: Path) -> None:
    try:
        import gmsh  # type: ignore
    except ImportError as exc:
        raise SystemExit("gmsh Python bindings are required for the RZ STEP E2E case") from exc

    gmsh.initialize()
    try:
        gmsh.model.add("rz_parallel_plate_step")
        gmsh.model.occ.addRectangle(0.0, 0.0, 0.0, 1.0, 1.0)
        gmsh.model.occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()


def field_errors(field_path: Path) -> dict[str, float]:
    with h5py.File(field_path, "r") as h5:
        xs = np.asarray(h5["x"])
        ys = np.asarray(h5["y"])
        zs = np.asarray(h5["z"])
        phi = np.asarray(h5["phi"])
        ex = np.asarray(h5["Ex"])
        ey = np.asarray(h5["Ey"])
        ez = np.asarray(h5["Ez"])
        mask = np.asarray(h5["valid_mask"])
    if not np.all(mask == 1):
        raise RuntimeError(f"{field_path} contains invalid sampled nodes")
    _, _, z_grid = np.meshgrid(xs, ys, zs, indexing="ij")
    return {
        "phi_max_abs": float(np.max(np.abs(phi - z_grid))),
        "Ex_max_abs": float(np.max(np.abs(ex))),
        "Ey_max_abs": float(np.max(np.abs(ey))),
        "Ez_max_abs": float(np.max(np.abs(ez + 1.0))),
    }


def gated_status(errors: dict[str, float]) -> tuple[str, str]:
    failures = [
        f"{metric}={value:.6e} > {TOLERANCES[metric]:.6e}"
        for metric, value in errors.items()
        if value > TOLERANCES[metric]
    ]
    return ("FAIL", "; ".join(failures)) if failures else ("PASS", "")


def run_case(case: str,
             builder: Path,
             fieldsolver: Path,
             spec: dict[str, Any],
             config: dict[str, Any],
             output_dir: Path) -> dict[str, Any]:
    spec_path = output_dir / f"{case}.geometry_build.json"
    mesh_path = output_dir / f"{case}.msh"
    geometry_path = output_dir / f"{case}.geometry.json"
    field_path = output_dir / f"{case}.h5"
    config_path = output_dir / f"{case}.fieldsolver.json"
    write_json(spec_path, spec)
    run([
        str(builder),
        str(spec_path),
        "--mesh-output",
        str(mesh_path),
        "--geometry-output",
        str(geometry_path),
    ])
    config["fieldsolver"]["geometry"] = {"source": "file", "path": geometry_path.name}
    config["fieldsolver"]["outputs"][0]["path"] = field_path.name
    write_json(config_path, config)
    run([str(fieldsolver), "--config", str(config_path)], cwd=output_dir)
    errors = field_errors(field_path)
    status, reason = gated_status(errors)
    return {
        "case": case,
        "status": status,
        "reason": reason,
        "mesh": str(mesh_path),
        "geometry": str(geometry_path),
        "output": str(field_path),
        **errors,
        **{f"{key}_limit": value for key, value in TOLERANCES.items()},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--builder", type=Path, default=ROOT / "tools" / "fieldsolver_geometry_build.py")
    parser.add_argument("--fieldsolver", type=Path, default=ROOT / "build" / "src" / "fieldsolver")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "validation" / "runs" / "geometry_fieldsolver_e2e")
    args = parser.parse_args()

    output_dir = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    builder = args.builder if args.builder.is_absolute() else ROOT / args.builder
    fieldsolver = args.fieldsolver if args.fieldsolver.is_absolute() else ROOT / args.fieldsolver

    rz_step = output_dir / "rz_parallel_plate.step"
    create_rz_step(rz_step)

    cube_grid = {
        "x_m": [0.25, 0.5, 0.75],
        "y_m": [0.25, 0.5, 0.75],
        "z_m": [0.25, 0.5, 0.75],
    }
    rz_grid = {
        "x_m": [0.0, 0.25, 0.5],
        "y_m": [0.0, 0.25, 0.5],
        "z_m": [0.25, 0.5, 0.75],
    }
    cases = [
        (
            "generated_cube_fem_tet",
            {
                "fieldsolver_geometry_build_version": "1.0.0",
                "mesh": {"size_m": 0.45, "selector_tolerance_m": 1e-8},
                "objects": [
                    {"id": "cube", "type": "box", "min_m": [0, 0, 0], "max_m": [1, 1, 1]},
                ],
                "physical_groups": [
                    {"id": "bottom_group", "object": "cube", "surface": "z_min", "physical_tag": 1},
                    {
                        "id": "electrode.top",
                        "object": "cube",
                        "surface": "z_max",
                        "physical_name": "Top Electrode Surface",
                        "physical_tag": 2,
                    },
                    {"id": "side_groups", "object": "cube", "surface": "side", "physical_tag": 3},
                    {"id": "gas_volume", "object": "cube", "dimension": 3, "physical_tag": 1},
                ],
                "electrodes": [
                    {"id": "bottom", "physical_group": "bottom_group"},
                    {"id": "top", "physical_group": "electrode.top"},
                    {"id": "sides", "physical_group": "side_groups"},
                ],
            },
            {
                "fieldsolver": {
                    "backend": "fem_tet",
                    "boundaries": [
                        {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                        {"target": "top", "type": "dirichlet", "potential_V": 1.0},
                        {"target": "sides", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                    ],
                    "outputs": [
                        {"id": "runtime", "kind": "cartesian_field_array", "path": "unused.h5", "grid": cube_grid},
                    ],
                },
            },
        ),
        (
            "generated_rz_rotational_fem",
            {
                "fieldsolver_geometry_build_version": "1.0.0",
                "mesh": {"dimension": 2, "size_m": 0.2, "selector_tolerance_m": 1e-8},
                "objects": [
                    {"id": "rz_domain", "type": "step", "file": rz_step.name},
                ],
                "physical_groups": [
                    {"id": "bottom_group", "object": "rz_domain", "surface": "z_min", "physical_tag": 1},
                    {
                        "id": "electrode.top",
                        "object": "rz_domain",
                        "surface": "z_max",
                        "physical_name": "Top Electrode Surface",
                        "physical_tag": 2,
                    },
                    {"id": "outer_group", "object": "rz_domain", "surface": "r_max", "physical_tag": 3},
                    {"id": "axis_group", "object": "rz_domain", "surface": "r_min", "physical_tag": 4},
                    {"id": "gas_domain", "object": "rz_domain", "dimension": 2, "physical_tag": 1},
                ],
                "electrodes": [
                    {"id": "bottom", "physical_group": "bottom_group"},
                    {"id": "top", "physical_group": "electrode.top"},
                    {"id": "outer", "physical_group": "outer_group"},
                    {"id": "axis", "physical_group": "axis_group"},
                ],
            },
            {
                "fieldsolver": {
                    "backend": "rotational_symmetric_fem",
                    "boundaries": [
                        {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                        {"target": "top", "type": "dirichlet", "potential_V": 1.0},
                        {"target": "outer", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                        {"target": "axis", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                    ],
                    "outputs": [
                        {"id": "runtime", "kind": "cartesian_field_array", "path": "unused.h5", "grid": rz_grid},
                    ],
                },
            },
        ),
    ]

    rows = [run_case(case, builder, fieldsolver, spec, config, output_dir)
            for case, spec, config in cases]
    summary = output_dir / "summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(
            f"{row['status']} {row['case']} "
            f"phi={row['phi_max_abs']:.3e} Ex={row['Ex_max_abs']:.3e} "
            f"Ey={row['Ey_max_abs']:.3e} Ez={row['Ez_max_abs']:.3e}"
        )
    print(f"Summary: {summary}")
    return 0 if all(row["status"] == "PASS" for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
