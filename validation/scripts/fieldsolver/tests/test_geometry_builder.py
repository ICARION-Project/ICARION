# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[4]
BUILDER = ROOT / "tools" / "fieldsolver_geometry_build.py"


def run_builder(tmp_path: Path, spec: dict) -> subprocess.CompletedProcess[str]:
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    return subprocess.run(
        [
            sys.executable, str(BUILDER),
            str(spec_path),
            "--mesh-output",
            str(tmp_path / "mesh.msh"),
            "--geometry-output",
            str(tmp_path / "geometry.json"),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )


def unit_cube_spec() -> dict:
    return {
        "fieldsolver_geometry_build_version": "1.0.0",
        "mesh": {"size_m": 0.5, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "cube", "type": "box", "min_m": [0, 0, 0], "max_m": [1, 1, 1]},
        ],
        "physical_groups": [
            {"id": "bottom", "object": "cube", "surface": "z_min"},
            {"id": "volume", "object": "cube", "dimension": 3},
        ],
        "electrodes": [
            {"id": "bottom", "physical_group": "bottom"},
        ],
    }


def test_local_refinement_rejects_reversed_extents(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["mesh"]["refinement_boxes"] = [{"min_m": [1, 0, 0], "max_m": [0, 1, 1], "size_m": 0.1}]
    result = run_builder(tmp_path, spec)
    assert result.returncode != 0
    assert "extents must be positive" in result.stderr


@pytest.mark.parametrize("size,transition", [(0.6, 0.1), (0.1, -0.1), (float("nan"), 0.1)])
def test_local_refinement_rejects_invalid_sizes(tmp_path: Path, size, transition) -> None:
    spec = unit_cube_spec()
    spec["mesh"]["refinement_boxes"] = [{"min_m": [0, 0, 0], "max_m": [1, 1, 1],
                                         "size_m": size, "transition_m": transition}]
    assert run_builder(tmp_path, spec).returncode != 0


def test_local_refinement_requires_outside_size(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    del spec["mesh"]["size_m"]
    spec["mesh"]["refinement_boxes"] = [{"min_m": [0, 0, 0], "max_m": [1, 1, 1], "size_m": 0.1}]
    result = run_builder(tmp_path, spec)
    assert result.returncode != 0
    assert "require mesh.size_m" in result.stderr


def test_local_refinement_builds_more_nodes(tmp_path: Path) -> None:
    import meshio
    spec = unit_cube_spec()
    coarse = tmp_path / "coarse"
    fine = tmp_path / "fine"
    coarse.mkdir()
    fine.mkdir()
    result = run_builder(coarse, spec)
    assert result.returncode == 0, result.stderr
    spec["mesh"]["refinement_boxes"] = [{"min_m": [0, 0, 0], "max_m": [0.5, 0.5, 0.5],
                                         "size_m": 0.1, "transition_m": 0.1}]
    result = run_builder(fine, spec)
    assert result.returncode == 0, result.stderr
    a, b = meshio.read(coarse / "mesh.msh"), meshio.read(fine / "mesh.msh")
    assert len(b.points) > len(a.points)
    assert a.field_data.keys() == b.field_data.keys()


def test_geometry_builder_rejects_non_finite_numbers(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["objects"][0]["max_m"] = [1, float("nan"), 1]

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "must be finite" in result.stderr


def test_geometry_builder_rejects_consumed_boolean_operands(tmp_path: Path) -> None:
    spec = {
        "fieldsolver_geometry_build_version": "1.0.0",
        "mesh": {"size_m": 0.5, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "outer", "type": "box", "min_m": [0, 0, 0], "max_m": [1, 1, 1]},
            {"id": "tool", "type": "box", "min_m": [0.25, 0.25, 0], "max_m": [0.75, 0.75, 1]},
        ],
        "operations": [
            {"id": "cut", "type": "difference", "base": "outer", "tools": ["tool"]},
        ],
        "physical_groups": [
            {"id": "stale", "object": "outer", "surface": "z_min"},
            {"id": "volume", "object": "cut", "dimension": 3},
        ],
        "electrodes": [
            {"id": "stale", "physical_group": "stale"},
        ],
    }

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "consumed object" in result.stderr


def test_geometry_builder_rejects_volume_electrode_references(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["electrodes"] = [{"id": "volume", "physical_group": "volume"}]

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "boundary-dimensional" in result.stderr


def test_geometry_builder_selects_annular_3d_inner_and_outer_cylinders(tmp_path: Path) -> None:
    spec = {
        "fieldsolver_geometry_build_version": "1.0.0",
        "mesh": {"size_m": 0.01, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "outer", "type": "cylinder", "radius_m": 0.02, "z_min_m": 0.0, "z_max_m": 0.04},
            {"id": "bore", "type": "cylinder", "radius_m": 0.01, "z_min_m": 0.0, "z_max_m": 0.04},
        ],
        "operations": [
            {"id": "vacuum", "type": "difference", "base": "outer", "tools": ["bore"]},
        ],
        "physical_groups": [
            {"id": "inner_surface", "object": "vacuum", "surface": "r_min", "physical_tag": 1},
            {"id": "outer_surface", "object": "vacuum", "surface": "r_max", "physical_tag": 2},
            {"id": "z_min_surface", "object": "vacuum", "surface": "z_min", "physical_tag": 3},
            {"id": "z_max_surface", "object": "vacuum", "surface": "z_max", "physical_tag": 4},
            {"id": "vacuum_volume", "object": "vacuum", "dimension": 3, "physical_tag": 1},
        ],
        "electrodes": [
            {"id": "inner", "physical_group": "inner_surface"},
            {"id": "outer", "physical_group": "outer_surface"},
            {"id": "z_min", "physical_group": "z_min_surface"},
            {"id": "z_max", "physical_group": "z_max_surface"},
        ],
    }

    result = run_builder(tmp_path, spec)

    assert result.returncode == 0, result.stderr
    manifest = json.loads((tmp_path / "geometry.json").read_text(encoding="utf-8"))
    groups = {group["id"]: (group["dimension"], group["tag"], group["element_count"]) for group in manifest["physical_groups"]}
    assert groups["inner_surface"][0:2] == (2, 1)
    assert groups["outer_surface"][0:2] == (2, 2)
    assert groups["inner_surface"][2] > 0
    assert groups["outer_surface"][2] > 0


def test_geometry_builder_schema_rejects_unknown_root_property(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["unexpected"] = True

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr
    assert "Additional properties" in result.stderr


def test_geometry_builder_schema_rejects_unknown_object_property(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["objects"][0]["colour"] = "red"

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr


def test_geometry_builder_schema_rejects_misspelled_physical_tag(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["physical_groups"][0]["physical_tga"] = 1

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr


def test_geometry_builder_schema_rejects_misspelled_mesh_option(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["mesh"]["selector_tolernace_m"] = 1e-8

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr


def test_geometry_builder_schema_rejects_missing_required_members(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    del spec["physical_groups"]

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr


def test_geometry_builder_schema_rejects_invalid_cylinder_alternatives(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["objects"] = [
        {"id": "cyl", "type": "cylinder", "radius_m": 0.1},
    ]
    spec["physical_groups"] = [{"id": "side", "object": "cyl", "surface": "side"}]
    spec["electrodes"] = [{"id": "side", "physical_group": "side"}]

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr


def test_geometry_builder_schema_rejects_empty_boolean_tools(tmp_path: Path) -> None:
    spec = unit_cube_spec()
    spec["objects"].append({"id": "tool", "type": "box", "min_m": [0, 0, 0], "max_m": [0.5, 0.5, 0.5]})
    spec["operations"] = [{"id": "noop", "type": "difference", "base": "cube", "tools": []}]

    result = run_builder(tmp_path, spec)

    assert result.returncode != 0
    assert "schema validation failed" in result.stderr
