#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Build Gmsh/OCC meshes and FieldSolver geometry JSON files from primitive specs."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Any


def require_gmsh():
    try:
        import gmsh  # type: ignore
    except ImportError as exc:
        raise SystemExit(
            "gmsh Python bindings are required. Install the optional FieldSolver geometry dependency, "
            "for example with: python -m pip install gmsh"
        ) from exc
    return gmsh


def require_jsonschema():
    try:
        import jsonschema  # type: ignore
    except ImportError as exc:
        raise SystemExit(
            "jsonschema is required for FieldSolver geometry build validation. "
            "Install the optional geometry dependency, for example with: python -m pip install jsonschema"
        ) from exc
    return jsonschema


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_finite_number(value: Any, name: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


def require_positive_number(value: Any, name: str) -> float:
    result = require_finite_number(value, name)
    if result <= 0.0:
        raise ValueError(f"{name} must be positive")
    return result


def vec3(value: Any, name: str) -> tuple[float, float, float]:
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError(f"{name} must be a 3-number array")
    return (
        require_finite_number(value[0], f"{name}[0]"),
        require_finite_number(value[1], f"{name}[1]"),
        require_finite_number(value[2], f"{name}[2]"),
    )


def ensure_unique(ids: list[str], context: str) -> None:
    seen: set[str] = set()
    for item in ids:
        if not item:
            raise ValueError(f"{context} id must be non-empty")
        if item in seen:
            raise ValueError(f"Duplicate {context} id: {item}")
        seen.add(item)


def default_schema_path() -> Path:
    script_path = Path(__file__).resolve()
    candidates = [
        script_path.parents[1] / "share" / "icarion" / "schema" / "fieldsolver-geometry-build.schema.json",
        script_path.parents[1] / "schema" / "fieldsolver-geometry-build.schema.json",
        script_path.parents[0] / ".." / "schema" / "fieldsolver-geometry-build.schema.json",
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def normalize_build_spec_version(spec: dict[str, Any]) -> dict[str, Any]:
    if spec.get("fieldsolver_geometry_build_version") is None:
        print(
            "warning: legacy geometry build spec without fieldsolver_geometry_build_version; "
            "assuming 1.0.0 compatibility",
            file=sys.stderr,
        )
        normalized = dict(spec)
        normalized["fieldsolver_geometry_build_version"] = "1.0.0"
        return normalized
    return spec


def validate_build_spec_schema(spec: dict[str, Any], schema_path: Path) -> None:
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    jsonschema = require_jsonschema()
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    errors = sorted(validator.iter_errors(spec), key=lambda error: list(error.path))
    if errors:
        first = errors[0]
        location = ".".join(str(part) for part in first.absolute_path) or "<root>"
        raise ValueError(f"Geometry build schema validation failed at {location}: {first.message}")


def validate_build_spec(spec: dict[str, Any]) -> None:
    version = spec.get("fieldsolver_geometry_build_version")
    if version != "1.0.0":
        raise ValueError("Unsupported fieldsolver_geometry_build_version")

    objects = spec.get("objects", [])
    groups = spec.get("physical_groups", [])
    if not isinstance(objects, list) or not objects:
        raise ValueError("geometry build specs require a non-empty objects array")
    if not isinstance(groups, list) or not groups:
        raise ValueError("geometry build specs require a non-empty physical_groups array")

    ensure_unique([str(item.get("id", "")) for item in objects], "object")
    ensure_unique([str(item.get("id", "")) for item in spec.get("operations", [])], "operation")
    ensure_unique([str(item.get("id", "")) for item in groups], "physical_group")
    ensure_unique([str(item.get("id", "")) for item in spec.get("electrodes", [])], "electrode")
    ensure_unique([str(item.get("id", "")) for item in spec.get("boundary_groups", [])], "boundary_group")

    mesh = spec.get("mesh", {})
    mesh_dimension = int(mesh.get("dimension", 3))
    if mesh_dimension not in (2, 3):
        raise ValueError("mesh.dimension must be 2 or 3")
    if "size_m" in mesh:
        require_positive_number(mesh["size_m"], "mesh.size_m")
    if "selector_tolerance_m" in mesh:
        require_positive_number(mesh["selector_tolerance_m"], "mesh.selector_tolerance_m")
    if mesh.get("refinement_boxes") and "size_m" not in mesh:
        raise ValueError("refinement_boxes require mesh.size_m as the outside size")
    for box in mesh.get("refinement_boxes", []):
        lo, hi = vec3(box["min_m"], "refinement.min_m"), vec3(box["max_m"], "refinement.max_m")
        if any(a >= b for a, b in zip(lo, hi)):
            raise ValueError("refinement box extents must be positive")
        if require_positive_number(box["size_m"], "refinement.size_m") > float(mesh["size_m"]):
            raise ValueError("refinement size must not exceed mesh.size_m")
        if require_finite_number(box.get("transition_m", 0.0), "refinement.transition_m") < 0:
            raise ValueError("refinement transition must be nonnegative")

    available_objects = {str(item["id"]): mesh_dimension for item in objects}
    for obj in objects:
        kind = obj["type"]
        if kind == "box":
            mn = vec3(obj["min_m"], "box.min_m")
            mx = vec3(obj["max_m"], "box.max_m")
            if mx[0] <= mn[0] or mx[1] <= mn[1] or mx[2] <= mn[2]:
                raise ValueError("box dimensions must be positive")
        elif kind == "cylinder":
            require_positive_number(obj["radius_m"], "cylinder.radius_m")
            if "length_m" in obj and require_finite_number(obj["length_m"], "cylinder.length_m") > 0.0:
                vec3(obj.get("axis_m", [0.0, 0.0, 1.0]), "cylinder.axis_m")
            else:
                z_min = require_finite_number(obj["z_min_m"], "cylinder.z_min_m")
                z_max = require_finite_number(obj["z_max_m"], "cylinder.z_max_m")
                if z_max <= z_min:
                    raise ValueError("cylinder.z_max_m must be greater than z_min_m")
        elif kind == "sphere":
            require_positive_number(obj["radius_m"], "sphere.radius_m")
        elif kind == "ellipsoid":
            radii = vec3(obj["radii_m"], "ellipsoid.radii_m")
            if min(radii) <= 0.0:
                raise ValueError("ellipsoid.radii_m values must be positive")
        elif kind == "step":
            if not obj.get("file"):
                raise ValueError("step.file must be non-empty")
        else:
            raise ValueError(f"Unsupported primitive type: {kind}")

    for op in spec.get("operations", []):
        base_id = op["base"]
        if base_id not in available_objects:
            raise ValueError(f"Boolean operation references unknown or consumed base object: {base_id}")
        base_dim = available_objects[base_id]
        for tool_id in op.get("tools", []):
            if tool_id not in available_objects:
                raise ValueError(f"Boolean operation references unknown or consumed tool object: {tool_id}")
            if available_objects[tool_id] != base_dim:
                raise ValueError("Boolean operands must have compatible dimensions")
        available_objects[str(op["id"])] = base_dim
        del available_objects[base_id]
        for tool_id in op.get("tools", []):
            available_objects.pop(tool_id, None)

    group_dimensions: dict[str, int] = {}
    used_explicit_tags: set[tuple[int, int]] = set()
    for group in groups:
        object_id = group["object"]
        if object_id not in available_objects:
            raise ValueError(f"Physical group references unknown or consumed object: {object_id}")
        object_dim = available_objects[object_id]
        dim = int(group.get("dimension", object_dim - 1))
        if dim not in (object_dim, object_dim - 1):
            raise ValueError("Physical group dimension must match the object dimension or its boundary dimension")
        if "physical_tag" in group:
            tag = int(group["physical_tag"])
            if tag <= 0:
                raise ValueError("physical_tag must be positive")
            if (dim, tag) in used_explicit_tags:
                raise ValueError(f"Duplicate explicit physical_tag {tag} in dimension {dim}")
            used_explicit_tags.add((dim, tag))
        if "bbox_m" in group:
            bbox = group["bbox_m"]
            if not isinstance(bbox, list) or len(bbox) != 6:
                raise ValueError("physical_group.bbox_m must contain six finite numbers")
            for idx, value in enumerate(bbox):
                require_finite_number(value, f"physical_group.bbox_m[{idx}]")
        group_dimensions[str(group["id"])] = dim

    for electrode in spec.get("electrodes", []):
        group_id = electrode.get("physical_group")
        if group_id not in group_dimensions:
            raise ValueError(f"Electrode references unknown physical_group: {group_id}")
        if group_dimensions[group_id] != mesh_dimension - 1:
            raise ValueError(f"Electrode physical_group must be boundary-dimensional: {group_id}")

    electrode_ids = {str(item["id"]) for item in spec.get("electrodes", [])}
    for group in spec.get("boundary_groups", []):
        members = group.get("members", [])
        if not isinstance(members, list) or not members:
            raise ValueError("boundary_group.members must be a non-empty array")
        for member in members:
            if member not in electrode_ids:
                raise ValueError(f"Boundary group references unknown electrode: {member}")


def gmsh_element_dimension(element_type: int) -> int | None:
    return {
        1: 1, 2: 2, 3: 2, 4: 3, 5: 3, 6: 3, 7: 3,
        8: 1, 9: 2, 10: 2, 11: 3, 12: 3, 13: 3, 14: 3,
        15: 0,
    }.get(element_type)


def read_gmsh2_metadata(mesh_path: Path) -> dict[str, Any]:
    lines = mesh_path.read_text(encoding="utf-8").splitlines()
    metadata: dict[str, Any] = {
        "msh_version": "",
        "encoding": "",
        "dimension": 0,
        "physical_names": {},
        "element_counts": {},
    }
    try:
        start = lines.index("$MeshFormat")
        version, encoding, *_ = lines[start + 1].split()
        metadata["msh_version"] = version
        metadata["encoding"] = "ascii" if encoding == "0" else "binary"
    except (ValueError, IndexError) as exc:
        raise ValueError(f"{mesh_path} has no valid $MeshFormat block") from exc

    if "$PhysicalNames" in lines:
        start = lines.index("$PhysicalNames")
        count = int(lines[start + 1].strip())
        for line in lines[start + 2:start + 2 + count]:
            parts = line.split(maxsplit=2)
            if len(parts) == 3:
                dim = int(parts[0])
                tag = int(parts[1])
                metadata["physical_names"][(dim, tag)] = parts[2].strip().strip('"')

    if "$Elements" in lines:
        start = lines.index("$Elements")
        count = int(lines[start + 1].strip())
        for line in lines[start + 2:start + 2 + count]:
            parts = line.split()
            if len(parts) < 4:
                continue
            element_type = int(parts[1])
            num_tags = int(parts[2])
            dim = gmsh_element_dimension(element_type)
            if dim is None:
                continue
            metadata["dimension"] = max(metadata["dimension"], dim)
            if num_tags > 0 and len(parts) > 3:
                physical_tag = int(parts[3])
                if physical_tag > 0:
                    key = (dim, physical_tag)
                    metadata["element_counts"][key] = metadata["element_counts"].get(key, 0) + 1
    return metadata



def object_bbox(gmsh: Any, dimtags: list[tuple[int, int]]) -> tuple[float, float, float, float, float, float]:
    boxes = [gmsh.model.getBoundingBox(dim, tag) for dim, tag in dimtags]
    return (
        min(box[0] for box in boxes),
        min(box[1] for box in boxes),
        min(box[2] for box in boxes),
        max(box[3] for box in boxes),
        max(box[4] for box in boxes),
        max(box[5] for box in boxes),
    )


def create_primitive(gmsh: Any,
                     entry: dict[str, Any],
                     base_path: Path,
                     mesh_dimension: int) -> list[tuple[int, int]]:
    kind = entry["type"]
    if not entry.get("id"):
        raise ValueError("Every object requires a non-empty id")
    if kind != "step" and mesh_dimension != 3:
        raise ValueError(f"Primitive '{kind}' is only supported for 3D meshes; use STEP surfaces for 2D RZ meshes")
    if kind == "box":
        mn = vec3(entry["min_m"], "box.min_m")
        mx = vec3(entry["max_m"], "box.max_m")
        tag = gmsh.model.occ.addBox(mn[0], mn[1], mn[2], mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2])
        return [(3, tag)]
    if kind == "cylinder":
        center = vec3(entry.get("center_m", [0.0, 0.0, 0.0]), "cylinder.center_m")
        axis = vec3(entry.get("axis_m", [0.0, 0.0, 1.0]), "cylinder.axis_m")
        radius = require_positive_number(entry["radius_m"], "cylinder.radius_m")
        length = require_finite_number(entry.get("length_m", 0.0), "cylinder.length_m")
        if length <= 0.0:
            z_min = require_finite_number(entry["z_min_m"], "cylinder.z_min_m")
            z_max = require_finite_number(entry["z_max_m"], "cylinder.z_max_m")
            if z_max <= z_min:
                raise ValueError("cylinder.z_max_m must be greater than z_min_m")
            center = (center[0], center[1], z_min)
            axis = (0.0, 0.0, z_max - z_min)
        else:
            norm = math.sqrt(sum(component * component for component in axis))
            if norm <= 0.0:
                raise ValueError("cylinder.axis_m must be non-zero")
            axis = tuple(component * length / norm for component in axis)
        tag = gmsh.model.occ.addCylinder(center[0], center[1], center[2], axis[0], axis[1], axis[2], radius)
        return [(3, tag)]
    if kind == "sphere":
        center = vec3(entry.get("center_m", [0.0, 0.0, 0.0]), "sphere.center_m")
        radius = require_positive_number(entry["radius_m"], "sphere.radius_m")
        tag = gmsh.model.occ.addSphere(center[0], center[1], center[2], radius)
        return [(3, tag)]
    if kind == "ellipsoid":
        center = vec3(entry.get("center_m", [0.0, 0.0, 0.0]), "ellipsoid.center_m")
        radii = vec3(entry["radii_m"], "ellipsoid.radii_m")
        if min(radii) <= 0.0:
            raise ValueError("ellipsoid.radii_m values must be positive")
        tag = gmsh.model.occ.addSphere(center[0], center[1], center[2], 1.0)
        gmsh.model.occ.dilate([(3, tag)], center[0], center[1], center[2], radii[0], radii[1], radii[2])
        return [(3, tag)]
    if kind == "step":
        step_path = Path(entry["file"])
        if not step_path.is_absolute():
            step_path = base_path / step_path
        if not step_path.exists():
            raise ValueError(f"STEP file does not exist: {step_path}")
        imported = gmsh.model.occ.importShapes(str(step_path))
        selected = [(dim, tag) for dim, tag in imported if dim == mesh_dimension]
        if not selected:
            raise ValueError(f"STEP import produced no {mesh_dimension}D entities: {step_path}")
        return selected
    raise ValueError(f"Unsupported primitive type: {kind}")


def apply_operation(gmsh: Any, registry: dict[str, list[tuple[int, int]]], op: dict[str, Any]) -> list[tuple[int, int]]:
    if op["base"] not in registry:
        raise ValueError(f"Boolean operation references unknown base object: {op['base']}")
    for tool_id in op.get("tools", []):
        if tool_id not in registry:
            raise ValueError(f"Boolean operation references unknown tool object: {tool_id}")
    base = registry[op["base"]]
    object_dim = base[0][0]
    tools = [dimtag for tool_id in op.get("tools", []) for dimtag in registry[tool_id]]
    kind = op["type"]
    if kind == "union":
        result, _ = gmsh.model.occ.fuse(base, tools, removeObject=True, removeTool=True)
    elif kind == "difference":
        result, _ = gmsh.model.occ.cut(base, tools, removeObject=True, removeTool=True)
    elif kind == "intersection":
        result, _ = gmsh.model.occ.intersect(base, tools, removeObject=True, removeTool=True)
    else:
        raise ValueError(f"Unsupported boolean operation: {kind}")
    selected = [(dim, tag) for dim, tag in result if dim == object_dim]
    if not selected:
        raise ValueError(f"Boolean operation produced no {object_dim}D entities: {op['id']}")
    return selected


def assert_live_entities(gmsh: Any, dimtags: list[tuple[int, int]], context: str) -> None:
    live = set(gmsh.model.getEntities())
    for dimtag in dimtags:
        if dimtag not in live:
            raise ValueError(f"{context} references removed OCC entity {dimtag}")


def boundary_entities(gmsh: Any, entities: list[tuple[int, int]]) -> list[tuple[int, int]]:
    boundary_dim = entities[0][0] - 1
    return [
        (dim, tag)
        for dim, tag in gmsh.model.getBoundary(entities, oriented=False, recursive=False)
        if dim == boundary_dim
    ]


def extent_on_plane(lo: float, hi: float, plane: float, tol: float) -> bool:
    band = max(3.0 * tol, 1e-12)
    return lo >= plane - band and hi <= plane + band


def auto_tol(bbox: tuple[float, float, float, float, float, float], configured: float) -> float:
    span = max(bbox[3] - bbox[0], bbox[4] - bbox[1], bbox[5] - bbox[2], 1.0)
    return max(configured, 1e-7 * span)


def select_boundaries(gmsh: Any,
                      registry: dict[str, list[tuple[int, int]]],
                      group: dict[str, Any],
                      tol: float) -> list[int]:
    object_id = group["object"]
    entities = registry[object_id]
    object_dim = entities[0][0]
    boundaries = boundary_entities(gmsh, entities)
    if "bbox_m" in group:
        bbox = tuple(float(value) for value in group["bbox_m"])
        hits = gmsh.model.getEntitiesInBoundingBox(*bbox, dim=object_dim - 1)
        boundary = {tag for _, tag in boundaries}
        return [tag for _, tag in hits if tag in boundary]

    if group.get("surface", "all") == "all":
        return [tag for _, tag in boundaries]

    surface = group["surface"]
    bbox = object_bbox(gmsh, entities)
    tol = auto_tol(bbox, tol)
    x0, y0, z0, x1, y1, z1 = bbox
    if object_dim == 3 and surface in ("r_min", "r_max"):
        radial_candidates: list[tuple[float, int]] = []
        for dim, tag in boundaries:
            sx0, sy0, sz0, sx1, sy1, sz1 = gmsh.model.getBoundingBox(dim, tag)
            if extent_on_plane(sz0, sz1, z0, tol) or extent_on_plane(sz0, sz1, z1, tol):
                continue
            radius = max(abs(sx0), abs(sx1), abs(sy0), abs(sy1))
            if radius > tol:
                radial_candidates.append((radius, tag))
        if not radial_candidates:
            raise ValueError(f"Physical group '{group['id']}' selected no cylindrical {surface} boundary")
        target_radius = min(radius for radius, _tag in radial_candidates) if surface == "r_min" else max(radius for radius, _tag in radial_candidates)
        selected = [tag for radius, tag in radial_candidates if abs(radius - target_radius) <= tol]
        other_radii = sorted({round(radius, 12) for radius, _tag in radial_candidates if abs(radius - target_radius) > tol})
        if not selected:
            raise ValueError(f"Physical group '{group['id']}' selected no entities for {surface}")
        if len(other_radii) > 1 and surface == "r_min":
            # More than inner/outer cylindrical levels indicates an ambiguous v1 selector.
            raise ValueError(f"Physical group '{group['id']}' has ambiguous cylindrical radii for {surface}")
        return selected
    selected: list[int] = []
    for dim, tag in boundaries:
        sx0, sy0, sz0, sx1, sy1, sz1 = gmsh.model.getBoundingBox(dim, tag)
        cx = 0.5 * (sx0 + sx1)
        cy = 0.5 * (sy0 + sy1)
        cz = 0.5 * (sz0 + sz1)
        is_plane = {
            "x_min": extent_on_plane(sx0, sx1, x0, tol),
            "x_max": extent_on_plane(sx0, sx1, x1, tol),
            "y_min": extent_on_plane(sy0, sy1, y0, tol),
            "y_max": extent_on_plane(sy0, sy1, y1, tol),
            "z_min": extent_on_plane(sz0, sz1, z0, tol),
            "z_max": extent_on_plane(sz0, sz1, z1, tol),
        }
        if object_dim == 2:
            is_plane["r_min"] = is_plane["x_min"]
            is_plane["r_max"] = is_plane["x_max"]
            is_plane["z_min"] = is_plane["y_min"]
            is_plane["z_max"] = is_plane["y_max"]
        if surface == "side" and object_dim == 3:
            if not is_plane["z_min"] and not is_plane["z_max"]:
                selected.append(tag)
        elif is_plane.get(surface, False):
            selected.append(tag)
        else:
            valid = ["all", "side", "x_min", "x_max", "y_min", "y_max", "z_min", "z_max"]
            if object_dim == 3:
                valid.extend(["r_min", "r_max"])
            if object_dim == 2:
                valid = ["all", "r_min", "r_max", "z_min", "z_max", "x_min", "x_max", "y_min", "y_max"]
            if surface not in valid:
                raise ValueError(f"Unsupported surface selector '{surface}'")
    return selected


def add_physical_groups(gmsh: Any,
                        registry: dict[str, list[tuple[int, int]]],
                        groups: list[dict[str, Any]],
                        tol: float) -> list[dict[str, Any]]:
    used_ids: set[str] = set()
    used_names: set[str] = set()
    used_tags_by_dim: dict[int, set[int]] = {}
    selected_boundary_entities: dict[tuple[int, int], str] = {}
    next_tag_by_dim: dict[int, int] = {}
    manifest_groups: list[dict[str, Any]] = []
    for group in groups:
        group_id = group["id"]
        if group_id in used_ids:
            raise ValueError(f"Duplicate physical group id: {group_id}")
        used_ids.add(group_id)
        name = group.get("physical_name", group["id"])
        if name in used_names:
            raise ValueError(f"Duplicate generated physical name: {name}")
        used_names.add(name)
        if group["object"] not in registry:
            raise ValueError(f"Physical group references unknown object: {group['object']}")
        object_dim = registry[group["object"]][0][0]
        assert_live_entities(gmsh, registry[group["object"]], f"Physical group '{group_id}'")
        dim = int(group.get("dimension", object_dim - 1))
        if dim == object_dim:
            tags = [tag for _, tag in registry[group["object"]]]
        elif dim == object_dim - 1:
            tags = select_boundaries(gmsh, registry, group, tol)
        else:
            raise ValueError("Physical group dimension must match the object dimension or its boundary dimension")
        if not tags:
            raise ValueError(f"Physical group '{name}' selected no entities")
        used_tags = used_tags_by_dim.setdefault(dim, set())
        if "physical_tag" in group:
            phys_tag = int(group["physical_tag"])
        else:
            phys_tag = next_tag_by_dim.get(dim, 1)
            while phys_tag in used_tags:
                phys_tag += 1
        if phys_tag in used_tags:
            raise ValueError(f"Duplicate physical tag {phys_tag} in dimension {dim}")
        used_tags.add(phys_tag)
        next_tag_by_dim[dim] = phys_tag + 1
        if dim == object_dim - 1:
            for tag in tags:
                key = (dim, tag)
                if key in selected_boundary_entities:
                    raise ValueError(
                        f"Boundary physical groups overlap on entity {key}: {selected_boundary_entities[key]} and {group_id}"
                    )
                selected_boundary_entities[key] = group_id
        gmsh.model.addPhysicalGroup(dim, tags, phys_tag)
        gmsh.model.setPhysicalName(dim, phys_tag, name)
        manifest_groups.append({
            "id": group_id,
            "name": name,
            "dimension": dim,
            "tag": phys_tag,
            "entity_count": len(tags),
        })
    return manifest_groups


def attach_element_counts(physical_groups: list[dict[str, Any]], mesh_output: Path) -> None:
    metadata = read_gmsh2_metadata(mesh_output)
    counts: dict[tuple[int, int], int] = metadata["element_counts"]
    for group in physical_groups:
        key = (int(group["dimension"]), int(group["tag"]))
        group["element_count"] = int(counts.get(key, 0))
        if group["element_count"] <= 0:
            raise ValueError(
                f"Physical group {group['id']} dimension={key[0]} tag={key[1]} has no mesh elements"
            )


def relative_or_absolute(path: Path, base: Path) -> str:
    try:
        return os.path.relpath(path.resolve(), base.resolve())
    except ValueError:
        # Cross-drive Windows references retain their resolved resource identity.
        return str(path.resolve())


def write_geometry_json(spec: dict[str, Any],
                        spec_path: Path,
                        mesh_output: Path,
                        geometry_output: Path,
                        mesh_dimension: int,
                        physical_groups: list[dict[str, Any]]) -> None:
    geometry_output.parent.mkdir(parents=True, exist_ok=True)
    mesh_ref = relative_or_absolute(mesh_output, geometry_output.parent)
    geometry: dict[str, Any] = {
        "source": "inline",
        "type": "imported_mesh",
        "fieldsolver_geometry_format_version": "1.0.0",
        "mesh_file": mesh_ref,
        "mesh_manifest": {
            "format": "gmsh",
            "msh_version": "2.2",
            "encoding": "ascii",
            "dimension": mesh_dimension,
            "sha256": sha256_file(mesh_output),
            "source_spec": relative_or_absolute(spec_path, geometry_output.parent),
            "source_spec_sha256": sha256_file(spec_path),
            "builder": "icarion-fieldsolver-geometry-build",
        },
        "physical_groups": physical_groups,
    }
    if "electrodes" in spec:
        geometry["electrodes"] = spec["electrodes"]
    if "boundary_groups" in spec:
        geometry["boundary_groups"] = spec["boundary_groups"]
    geometry_output.write_text(json.dumps(geometry, indent=2) + "\n", encoding="utf-8")


def build(spec: dict[str, Any],
          spec_path: Path,
          mesh_output: Path,
          geometry_output: Path | None,
          schema_path: Path | None = None) -> None:
    spec = normalize_build_spec_version(spec)
    validate_build_spec_schema(spec, schema_path or default_schema_path())
    validate_build_spec(spec)
    gmsh = require_gmsh()
    gmsh.initialize()
    try:
        gmsh.model.add(spec.get("name", "fieldsolver_geometry"))
        mesh = spec.get("mesh", {})
        mesh_dimension = int(mesh.get("dimension", 3))
        if mesh_dimension not in (2, 3):
            raise ValueError("mesh.dimension must be 2 or 3")
        registry: dict[str, list[tuple[int, int]]] = {}
        for obj in spec.get("objects", []):
            if obj["id"] in registry:
                raise ValueError(f"Duplicate object id: {obj['id']}")
            registry[obj["id"]] = create_primitive(gmsh, obj, spec_path.parent, mesh_dimension)
        gmsh.model.occ.synchronize()

        for op in spec.get("operations", []):
            if op["id"] in registry:
                raise ValueError(f"Duplicate object id: {op['id']}")
            registry[op["id"]] = apply_operation(gmsh, registry, op)
            registry.pop(op["base"], None)
            for tool_id in op.get("tools", []):
                registry.pop(tool_id, None)
            gmsh.model.occ.synchronize()

        size_m = mesh.get("size_m")
        if size_m is not None:
            gmsh.model.mesh.setSize(gmsh.model.getEntities(0), float(size_m))
        local_fields = []
        for box in mesh.get("refinement_boxes", []):
            field = gmsh.model.mesh.field.add("Box")
            gmsh.model.mesh.field.setNumber(field, "VIn", float(box["size_m"]))
            gmsh.model.mesh.field.setNumber(field, "VOut", float(size_m))
            for axis, lo, hi in zip("XYZ", box["min_m"], box["max_m"]):
                gmsh.model.mesh.field.setNumber(field, axis + "Min", float(lo))
                gmsh.model.mesh.field.setNumber(field, axis + "Max", float(hi))
            gmsh.model.mesh.field.setNumber(field, "Thickness", float(box.get("transition_m", 0.0)))
            local_fields.append(field)
        if local_fields:
            combined = gmsh.model.mesh.field.add("Min")
            gmsh.model.mesh.field.setNumbers(combined, "FieldsList", local_fields)
            gmsh.model.mesh.field.setAsBackgroundMesh(combined)
        minimum_circle_points = mesh.get("minimum_circle_points")
        if minimum_circle_points is not None:
            gmsh.option.setNumber("Mesh.MinimumCirclePoints", int(minimum_circle_points))

        physical_groups = add_physical_groups(
            gmsh,
            registry,
            spec.get("physical_groups", []),
            float(mesh.get("selector_tolerance_m", 1e-9)),
        )
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.Binary", 0)
        mesh_output.parent.mkdir(parents=True, exist_ok=True)
        gmsh.model.mesh.generate(mesh_dimension)
        gmsh.write(str(mesh_output))
    finally:
        gmsh.finalize()

    attach_element_counts(physical_groups, mesh_output)
    if geometry_output is not None:
        write_geometry_json(spec, spec_path, mesh_output, geometry_output, mesh_dimension, physical_groups)
    for group in physical_groups:
        print(
            f"physical_group id={group['id']} name={group['name']} "
            f"dimension={group['dimension']} tag={group['tag']} entity_count={group['entity_count']}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path, help="Geometry build JSON")
    parser.add_argument("--mesh-output", required=True, type=Path, help="Output Gmsh .msh path")
    parser.add_argument("--geometry-output", type=Path, default=None, help="Optional FieldSolver geometry JSON output")
    parser.add_argument("--schema", type=Path, default=None, help=argparse.SUPPRESS)
    args = parser.parse_args()

    spec = json.loads(args.spec.read_text(encoding="utf-8"))
    build(spec, args.spec, args.mesh_output, args.geometry_output, args.schema)
    print(f"wrote mesh: {args.mesh_output}")
    if args.geometry_output is not None:
        print(f"wrote geometry: {args.geometry_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
