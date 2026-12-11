#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Smoke-test FieldSolver Gmsh/OCC geometry build specs."""

from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_CASES = (
    "examples/fieldsolver/geometry_build/unit_cube_occ.json",
    "examples/fieldsolver/geometry_build/cylindrical_ring_occ.json",
    "examples/fieldsolver/geometry_build/sphere_ellipsoid_union_occ.json",
    "examples/fieldsolver/geometry_build/quadrupole_rods_occ.json",
)


def expected_physical_names(spec_path: Path) -> list[str]:
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    return [group.get("physical_name", group["id"]) for group in spec.get("physical_groups", [])]


def read_physical_names(mesh_path: Path) -> set[str]:
    lines = mesh_path.read_text(encoding="utf-8").splitlines()
    names: set[str] = set()
    try:
        start = lines.index("$PhysicalNames")
    except ValueError as exc:
        raise RuntimeError(f"{mesh_path} has no $PhysicalNames block") from exc
    count = int(lines[start + 1].strip())
    for line in lines[start + 2:start + 2 + count]:
        parts = line.split(maxsplit=2)
        if len(parts) == 3:
            names.add(parts[2].strip().strip('"'))
    return names


def write_generated_step_3d_case(output_dir: Path) -> Path:
    try:
        import gmsh  # type: ignore
    except ImportError as exc:
        raise SystemExit("gmsh Python bindings are required for the STEP import smoke.") from exc

    step_path = output_dir / "generated_unit_box.step"
    gmsh.initialize()
    try:
        gmsh.model.add("generated_step_box")
        gmsh.model.occ.addBox(0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
        gmsh.model.occ.synchronize()
        gmsh.write(str(step_path))
    finally:
        gmsh.finalize()

    spec: dict[str, Any] = {
        "fieldsolver_geometry_build_version": "1.0.0",
        "name": "generated_step_import",
        "mesh": {"size_m": 0.5, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "step_box", "type": "step", "file": step_path.name},
        ],
        "physical_groups": [
            {"id": "step_z_min", "object": "step_box", "surface": "z_min"},
            {"id": "step_z_max", "object": "step_box", "surface": "z_max"},
            {"id": "step_sides", "object": "step_box", "surface": "side"},
            {"id": "step_volume", "dimension": 3, "object": "step_box"},
        ],
        "electrodes": [
            {"id": "bottom", "physical_group": "step_z_min"},
            {"id": "top", "physical_group": "step_z_max"},
            {"id": "side_walls", "physical_group": "step_sides"},
        ],
    }
    spec_path = output_dir / "generated_step_import.json"
    spec_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
    return spec_path


def write_generated_step_rz_case(output_dir: Path) -> Path:
    try:
        import gmsh  # type: ignore
    except ImportError as exc:
        raise SystemExit("gmsh Python bindings are required for the STEP import smoke.") from exc

    step_path = output_dir / "generated_rz_rectangle.step"
    gmsh.initialize()
    try:
        gmsh.model.add("generated_step_rz_rectangle")
        gmsh.model.occ.addRectangle(0.0, 0.0, 0.0, 1.0, 1.0)
        gmsh.model.occ.synchronize()
        gmsh.write(str(step_path))
    finally:
        gmsh.finalize()

    spec: dict[str, Any] = {
        "fieldsolver_geometry_build_version": "1.0.0",
        "name": "generated_step_rz_import",
        "mesh": {"dimension": 2, "size_m": 0.5, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "rz_domain", "type": "step", "file": step_path.name},
        ],
        "physical_groups": [
            {"id": "z_min_group", "dimension": 1, "object": "rz_domain", "surface": "z_min"},
            {"id": "z_max_group", "dimension": 1, "object": "rz_domain", "surface": "z_max"},
            {"id": "r_max_group", "dimension": 1, "object": "rz_domain", "surface": "r_max"},
            {"id": "rz_domain", "dimension": 2, "object": "rz_domain"},
        ],
        "electrodes": [
            {"id": "bottom", "physical_group": "z_min_group"},
            {"id": "top", "physical_group": "z_max_group"},
            {"id": "outer_wall", "physical_group": "r_max_group"},
        ],
    }
    spec_path = output_dir / "generated_step_rz_import.json"
    spec_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
    return spec_path


def run_case(spec_path: Path, output_dir: Path) -> None:
    stem = spec_path.stem
    mesh_path = output_dir / f"{stem}.msh"
    geometry_path = output_dir / f"{stem}.geometry.json"
    subprocess.run(
        [
            str(ROOT / "tools" / "fieldsolver_geometry_build.py"),
            str(spec_path),
            "--mesh-output",
            str(mesh_path),
            "--geometry-output",
            str(geometry_path),
        ],
        cwd=ROOT,
        check=True,
    )
    subprocess.run(
        [str(ROOT / "schema" / "validator.py"), str(geometry_path)],
        cwd=ROOT,
        check=True,
    )
    names = read_physical_names(mesh_path)
    missing = set(expected_physical_names(spec_path)) - names
    if missing:
        raise RuntimeError(f"{mesh_path} is missing PhysicalNames: {sorted(missing)}")
    print(f"PASS {spec_path.relative_to(ROOT)} -> {mesh_path.relative_to(ROOT)}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "tmp" / "fieldsolver_geometry_build_smoke")
    parser.add_argument("--skip-step", action="store_true", help="Skip generated STEP import smoke")
    parser.add_argument("specs", nargs="*", help="Optional geometry build specs")
    args = parser.parse_args()

    output_dir = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    specs = [ROOT / item for item in (args.specs or DEFAULT_CASES)]
    if not args.specs and not args.skip_step:
        specs.append(write_generated_step_3d_case(output_dir))
        specs.append(write_generated_step_rz_case(output_dir))
    for spec_path in specs:
        run_case(spec_path, output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
