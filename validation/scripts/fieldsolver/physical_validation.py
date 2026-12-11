# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Shared helpers for FieldSolver physical release validation."""

from __future__ import annotations

import importlib.util
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import h5py
import numpy as np
from field_array_hdf5 import load_field_array_v1_strict

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_THRESHOLDS = ROOT / "validation" / "fieldsolver" / "physical_validation_thresholds.json"
EPSILON0 = 8.8541878128e-12


@dataclass(frozen=True)
class Threshold:
    case_id: str
    metric: str
    limit: float
    comparator: str
    units: str
    normalization: str
    gated: bool
    rationale: str


@dataclass(frozen=True)
class TrajectoryData:
    time: np.ndarray
    positions: np.ndarray
    velocities: np.ndarray
    ion_ids: np.ndarray
    active: np.ndarray
    death_time_s: np.ndarray
    domain_indices: np.ndarray | None = None
    ion_id_source: str = "positional_fallback"


def require_finite(name: str, value: np.ndarray | float) -> None:
    if not np.all(np.isfinite(value)):
        raise ValueError(f"{name} contains non-finite values")


def load_thresholds(path: Path = DEFAULT_THRESHOLDS) -> dict[str, dict[str, Threshold]]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    cases: dict[str, dict[str, Threshold]] = {}
    for case_id, metrics in raw["cases"].items():
        cases[case_id] = {}
        for metric, spec in metrics.items():
            limit = float(spec["limit"])
            if not math.isfinite(limit):
                raise ValueError(f"{case_id}.{metric} has non-finite limit")
            comparator = str(spec.get("comparator", "max"))
            if comparator not in ("max", "min", "equal"):
                raise ValueError(f"{case_id}.{metric} has unsupported comparator {comparator}")
            cases[case_id][metric] = Threshold(
                case_id=case_id,
                metric=metric,
                limit=limit,
                comparator=comparator,
                units=str(spec["units"]),
                normalization=str(spec["normalization"]),
                gated=bool(spec["gated"]),
                rationale=str(spec["rationale"]),
            )
    return cases


def parallel_plate_solution(z: np.ndarray, v0: float, v1: float, length_m: float) -> tuple[np.ndarray, np.ndarray]:
    z = np.asarray(z, dtype=float)
    if length_m <= 0.0:
        raise ValueError("length_m must be positive")
    phi = v0 + (v1 - v0) * z / length_m
    electric = np.zeros(z.shape + (3,), dtype=float)
    electric[..., 2] = -(v1 - v0) / length_m
    return phi, electric


def coaxial_solution(
    x: np.ndarray,
    y: np.ndarray,
    inner_radius_m: float,
    outer_radius_m: float,
    inner_potential_v: float,
    outer_potential_v: float,
) -> tuple[np.ndarray, np.ndarray]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if inner_radius_m <= 0.0 or outer_radius_m <= inner_radius_m:
        raise ValueError("coaxial radii must satisfy 0 < inner < outer")
    r = np.sqrt(x * x + y * y)
    if np.any(r <= 0.0):
        raise ValueError("coaxial solution is singular at r=0")
    log_ratio = math.log(outer_radius_m / inner_radius_m)
    phi = outer_potential_v + (inner_potential_v - outer_potential_v) * np.log(outer_radius_m / r) / log_ratio
    er = (inner_potential_v - outer_potential_v) / (r * log_ratio)
    electric = np.zeros(r.shape + (3,), dtype=float)
    electric[..., 0] = er * x / r
    electric[..., 1] = er * y / r
    return phi, electric


def spherical_capacitor_solution(
    points: np.ndarray,
    inner_radius_m: float,
    outer_radius_m: float,
    inner_potential_v: float,
    outer_potential_v: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact vacuum solution between concentric spheres centred at the origin."""
    points = np.asarray(points, dtype=float)
    require_finite("spherical capacitor parameters", np.asarray([
        inner_radius_m, outer_radius_m, inner_potential_v, outer_potential_v]))
    require_finite("spherical capacitor points", points)
    if points.ndim != 2 or points.shape[1] != 3 or not len(points):
        raise ValueError("points must have nonempty shape (N, 3)")
    if not 0 < inner_radius_m < outer_radius_m:
        raise ValueError("spherical radii must satisfy 0 < inner < outer")
    radii = np.linalg.norm(points, axis=1)
    if np.any(radii < inner_radius_m * (1 - 1e-14)) or np.any(radii > outer_radius_m * (1 + 1e-14)):
        raise ValueError("spherical capacitor solution requires a <= r <= b")
    coefficient = (inner_potential_v - outer_potential_v) / (1 / inner_radius_m - 1 / outer_radius_m)
    phi = outer_potential_v + coefficient * (1 / radii - 1 / outer_radius_m)
    electric = coefficient * points / radii[:, None] ** 3
    return phi, electric


def rz_vector_to_cartesian(er: np.ndarray, ez: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    er = np.asarray(er, dtype=float)
    ez = np.asarray(ez, dtype=float)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    r = np.sqrt(x * x + y * y)
    if np.any(r == 0.0):
        raise ValueError("cannot rotate radial vector at r=0")
    out = np.zeros(er.shape + (3,), dtype=float)
    out[..., 0] = er * x / r
    out[..., 1] = er * y / r
    out[..., 2] = ez
    return out


def scalar_error_metrics(observed: np.ndarray, reference: np.ndarray, floor: float = 1e-30) -> dict[str, float]:
    observed = np.asarray(observed, dtype=float)
    reference = np.asarray(reference, dtype=float)
    require_finite("observed scalar", observed)
    require_finite("reference scalar", reference)
    diff = observed - reference
    vchar = float(np.max(reference) - np.min(reference))
    ref_rms = float(np.sqrt(np.mean(reference * reference)))
    return {
        "abs_L2": float(np.sqrt(np.mean(diff * diff))),
        "abs_Linf": float(np.max(np.abs(diff))),
        "rel_L2": float(np.sqrt(np.mean(diff * diff)) / max(ref_rms, floor)),
        "phi_nLinf": float(np.max(np.abs(diff)) / max(vchar, floor)),
    }


def vector_error_metrics(observed: np.ndarray, reference: np.ndarray, floor: float = 1e-30) -> dict[str, float]:
    observed = np.asarray(observed, dtype=float)
    reference = np.asarray(reference, dtype=float)
    require_finite("observed vector", observed)
    require_finite("reference vector", reference)
    diff = observed - reference
    diff_norm = np.linalg.norm(diff, axis=-1)
    ref_norm = np.linalg.norm(reference, axis=-1)
    ref_rms = float(np.sqrt(np.mean(ref_norm * ref_norm)))
    metrics = {
        "E_rel_L2": float(np.sqrt(np.mean(diff_norm * diff_norm)) / max(ref_rms, floor)),
        "E_max_vector_error": float(np.max(diff_norm)),
    }
    for idx, component in enumerate(("Ex", "Ey", "Ez")):
        component_diff = diff[..., idx]
        metrics[f"{component}_abs_Linf"] = float(np.max(np.abs(component_diff)))
        metrics[f"{component}_abs_L2"] = float(np.sqrt(np.mean(component_diff * component_diff)))
    return metrics


def cylindrical_flux_charge(er_samples: np.ndarray, radius_m: float, length_m: float, epsilon0: float = EPSILON0) -> float:
    er_samples = np.asarray(er_samples, dtype=float)
    require_finite("Er samples", er_samples)
    if radius_m <= 0.0 or length_m <= 0.0:
        raise ValueError("radius_m and length_m must be positive")
    mean_er = float(np.mean(er_samples))
    return epsilon0 * 2.0 * math.pi * radius_m * length_m * mean_er


def observed_order(errors: Iterable[float], h_values: Iterable[float]) -> list[float]:
    errors = [float(item) for item in errors]
    h_values = [float(item) for item in h_values]
    if len(errors) != len(h_values) or len(errors) < 2:
        raise ValueError("errors and h_values must have equal length >= 2")
    orders: list[float] = []
    for e1, e2, h1, h2 in zip(errors, errors[1:], h_values, h_values[1:]):
        if e1 <= 0.0 or e2 <= 0.0 or h1 <= 0.0 or h2 <= 0.0 or h1 == h2:
            raise ValueError("errors and h values must be positive and h values must differ")
        orders.append(math.log(e1 / e2) / math.log(h1 / h2))
    return orders


def observed_order_fit(
    errors: Iterable[float], h_values: Iterable[float], finest_levels: int = 3
) -> tuple[float, float]:
    """Fit log(error) against log(h) over the finest requested levels."""
    errors_array = np.asarray(list(errors), dtype=float)
    h_array = np.asarray(list(h_values), dtype=float)
    if errors_array.shape != h_array.shape or errors_array.ndim != 1:
        raise ValueError("errors and h_values must be one-dimensional with equal length")
    if finest_levels < 3 or errors_array.size < finest_levels:
        raise ValueError("at least three usable refinement levels are required")
    if not np.all(np.isfinite(errors_array)) or not np.all(np.isfinite(h_array)):
        raise ValueError("errors and h values must be finite")
    if np.any(errors_array <= 0.0) or np.any(h_array <= 0.0):
        raise ValueError("errors and h values must be positive")

    indices = np.argsort(h_array)[:finest_levels]
    x = np.log(h_array[indices])
    y = np.log(errors_array[indices])
    if np.unique(x).size != finest_levels:
        raise ValueError("selected h values must be distinct")
    slope, intercept = np.polyfit(x, y, 1)
    fitted = slope * x + intercept
    residual_sum = float(np.sum((y - fitted) ** 2))
    total_sum = float(np.sum((y - np.mean(y)) ** 2))
    r_squared = 1.0 if total_sum <= np.finfo(float).eps else 1.0 - residual_sum / total_sum
    return float(slope), float(r_squared)


def evaluate_p1_on_tetrahedra(
    points_xyz: np.ndarray,
    node_xyz: np.ndarray,
    tets: np.ndarray,
    node_values: np.ndarray,
    tolerance: float = 1e-10,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate a P1 field using only the supplied tetrahedral connectivity."""
    points = np.asarray(points_xyz, dtype=float)
    nodes = np.asarray(node_xyz, dtype=float)
    connectivity = np.asarray(tets, dtype=np.int64)
    values = np.asarray(node_values, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError("points_xyz must have shape (N, 3)")
    if nodes.ndim != 2 or nodes.shape[1] != 3:
        raise ValueError("node_xyz must have shape (N, 3)")
    if connectivity.ndim != 2 or connectivity.shape[1] != 4:
        raise ValueError("tets must have shape (M, 4)")
    if values.shape != (nodes.shape[0],):
        raise ValueError("node_values must contain one value per node")
    if connectivity.size and (np.min(connectivity) < 0 or np.max(connectivity) >= nodes.shape[0]):
        raise ValueError("tetrahedral connectivity contains an invalid node index")
    require_finite("evaluation points", points)
    require_finite("mesh nodes", nodes)
    require_finite("nodal values", values)

    tet_coords = nodes[connectivity]
    bbox_min = np.min(tet_coords, axis=1) - tolerance
    bbox_max = np.max(tet_coords, axis=1) + tolerance
    phi = np.full(points.shape[0], np.nan, dtype=float)
    electric = np.full(points.shape, np.nan, dtype=float)
    tetrahedron_indices = np.full(points.shape[0], -1, dtype=np.int64)

    for point_index, point in enumerate(points):
        candidates = np.flatnonzero(np.all(point >= bbox_min, axis=1) & np.all(point <= bbox_max, axis=1))
        for tet_index in candidates:
            coords = tet_coords[tet_index]
            transform = (coords[1:] - coords[0]).T
            try:
                bary_tail = np.linalg.solve(transform, point - coords[0])
            except np.linalg.LinAlgError:
                continue
            barycentric = np.concatenate(([1.0 - float(np.sum(bary_tail))], bary_tail))
            if np.all(barycentric >= -tolerance) and np.all(barycentric <= 1.0 + tolerance):
                tet_values = values[connectivity[tet_index]]
                gradient = np.linalg.solve(transform.T, tet_values[1:] - tet_values[0])
                phi[point_index] = float(np.dot(barycentric, tet_values))
                electric[point_index] = -gradient
                tetrahedron_indices[point_index] = int(tet_index)
                break
    return phi, electric, tetrahedron_indices


def xy_symmetry_orbit(x: float, y: float, z: float) -> np.ndarray:
    values = {
        (sx * a, sy * b, z)
        for a, b in ((x, y), (y, x))
        for sx in (-1.0, 1.0)
        for sy in (-1.0, 1.0)
    }
    return np.asarray(sorted(values), dtype=float)


def assert_xy_symmetry_closed(points: np.ndarray) -> None:
    keys = {tuple(np.round(point, 15)) for point in np.asarray(points, dtype=float)}
    for x, y, z in points:
        required = ((-x, y, z), (x, -y, z), (y, x, z))
        if any(tuple(np.round(point, 15)) not in keys for point in required):
            raise ValueError("point cloud is not closed under the required xy symmetries")


def charge_metrics(
    observed: dict[str, np.ndarray],
    points: np.ndarray,
    vin: float,
) -> dict[str, float]:
    radius_values = np.round(np.hypot(points[:, 0], points[:, 1]), 12)
    z_values = np.round(points[:, 2], 12)
    charges: list[float] = []
    expected: list[float] = []
    for radius in (0.0133, 0.0169):
        radius_key = round(radius, 12)
        z_charge: list[float] = []
        unique_z = sorted(set(z_values[radius_values == radius_key].tolist()))
        for z_value in unique_z:
            mask = (radius_values == radius_key) & (z_values == z_value)
            radial = (
                observed["Ex"][mask] * points[mask, 0]
                + observed["Ey"][mask] * points[mask, 1]
            ) / radius
            z_charge.append(float(np.mean(radial)))
        z_axis = np.asarray(unique_z)
        charge = EPSILON0 * 2.0 * np.pi * radius * float(np.trapezoid(z_charge, z_axis))
        expected_er = vin / (radius * np.log(2.0))
        expected_charge = (
            EPSILON0 * 2.0 * np.pi * radius * (z_axis[-1] - z_axis[0]) * expected_er)
        charges.append(charge)
        expected.append(expected_charge)
    return {
        "charge_radius_1_C": charges[0],
        "charge_radius_2_C": charges[1],
        "charge_rel_error_radius_1": abs(charges[0] - expected[0]) / abs(expected[0]),
        "charge_rel_error_radius_2": abs(charges[1] - expected[1]) / abs(expected[1]),
        "charge_radius_consistency": abs(charges[0] - charges[1]) / abs(expected[0]),
    }


def quadrupole_coefficients(
    observed: dict[str, np.ndarray],
    points: np.ndarray,
) -> dict[str, float]:
    phi_design = np.column_stack([
        points[:, 0] ** 2 - points[:, 1] ** 2,
        points[:, 0],
        points[:, 1],
        np.ones(points.shape[0]),
    ])
    potential = np.linalg.lstsq(phi_design, observed["phi"], rcond=None)[0]
    field_design = np.column_stack([points[:, 0], points[:, 1], np.ones(points.shape[0])])
    field = np.linalg.lstsq(field_design, observed["Ex"], rcond=None)[0]
    ratio = abs(float(-field[2])) / max(abs(float(potential[1])), 1e-30)
    return {
        "potential_asymmetry_bx_V_per_m": float(potential[1]),
        "field_asymmetry_bx_V_per_m": float(-field[2]),
        "asymmetry_retention_ratio": ratio,
    }


def quadrupole_symmetry_metrics(
    observed: dict[str, np.ndarray],
    points: np.ndarray,
) -> dict[str, float]:
    keys = {tuple(np.round(point, 15)): index for index, point in enumerate(points)}
    electric = np.column_stack([observed[name] for name in ("Ex", "Ey", "Ez")])
    field_scale = max(float(np.max(np.linalg.norm(electric, axis=1))), 1e-30)
    phi_scale = max(float(np.max(np.abs(observed["phi"]))), 1e-30)
    phi_residuals: list[float] = []
    field_residuals: list[float] = []
    for index, (x, y, z) in enumerate(points):
        mx = keys[tuple(np.round((-x, y, z), 15))]
        my = keys[tuple(np.round((x, -y, z), 15))]
        swap = keys[tuple(np.round((y, x, z), 15))]
        phi_residuals.extend([
            float(observed["phi"][index] - observed["phi"][mx]),
            float(observed["phi"][index] - observed["phi"][my]),
            float(observed["phi"][index] + observed["phi"][swap]),
        ])
        field_residuals.extend([
            float(electric[index, 0] + electric[mx, 0]),
            float(electric[index, 1] - electric[mx, 1]),
            float(electric[index, 2] - electric[mx, 2]),
            float(electric[index, 0] - electric[my, 0]),
            float(electric[index, 1] + electric[my, 1]),
            float(electric[index, 2] - electric[my, 2]),
            float(electric[index, 0] + electric[swap, 1]),
            float(electric[index, 1] + electric[swap, 0]),
        ])
    return {
        "quadrupole_phi_symmetry_linf": max(abs(value) for value in phi_residuals) / phi_scale,
        "quadrupole_field_symmetry_linf": max(abs(value) for value in field_residuals) / field_scale,
    }


def require_module(module_name: str, purpose: str) -> Any:
    if importlib.util.find_spec(module_name) is None:
        raise RuntimeError(f"Missing validation dependency '{module_name}' required for {purpose}")
    return __import__(module_name)


def load_trajectory_hdf5(path: Path) -> TrajectoryData:
    with h5py.File(path, "r") as handle:
        time = np.asarray(handle["/trajectory/time"], dtype=float)
        positions = np.asarray(handle["/trajectory/positions"], dtype=float)
        velocities = np.asarray(handle["/trajectory/velocities"], dtype=float)
        if "/trajectory/ion_ids" in handle:
            ion_ids = np.asarray(handle["/trajectory/ion_ids"])
            ion_id_source = "stored_stable_ids"
        else:
            ion_ids = np.arange(positions.shape[1], dtype=np.int64)
            ion_id_source = "positional_fallback"
        if "/ions/death_time_s" in handle:
            death_time = np.asarray(handle["/ions/death_time_s"], dtype=float)
        else:
            death_time = np.full(positions.shape[1], -1.0, dtype=float)
        active = (death_time[None, :] < 0.0) | (time[:, None] < death_time[None, :])
        domain_indices = None
        if "/trajectory/domain_indices" in handle:
            domain_indices = np.asarray(handle["/trajectory/domain_indices"])
    for name, value in (("time", time), ("positions", positions), ("velocities", velocities)):
        require_finite(name, value)
    require_finite("death_time_s", death_time)
    return TrajectoryData(
        time=time,
        positions=positions,
        velocities=velocities,
        ion_ids=ion_ids,
        active=active,
        death_time_s=death_time,
        domain_indices=domain_indices,
        ion_id_source=ion_id_source,
    )


def checked_trilinear_sample(
    path: Path,
    points: np.ndarray,
    field_evaluation_method: str = "stored_field",
) -> dict[str, np.ndarray]:
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError("points must have shape (N, 3)")
    require_finite("sample points", points)
    field_array = load_field_array_v1_strict(path, require_phi=True)
    if field_evaluation_method not in ("stored_field", "trilinear_phi_gradient"):
        raise ValueError(f"unsupported field evaluation method: {field_evaluation_method}")
    axes = [field_array.x, field_array.y, field_array.z]
    if field_evaluation_method == "trilinear_phi_gradient":
        for axis, label in zip(axes, ("x", "y", "z")):
            validate_potential_gradient_axis(axis, label)
    valid_mask = field_array.valid_mask
    stored_fields = {
        "Ex": field_array.ex,
        "Ey": field_array.ey,
        "Ez": field_array.ez,
        "phi": field_array.phi,
    }
    expected_shape = tuple(axis.size for axis in axes)
    if valid_mask.shape != expected_shape:
        raise ValueError("valid_mask shape does not match axes")
    for name, values in stored_fields.items():
        if values.shape != expected_shape:
            raise ValueError(f"{name} shape does not match axes")
    out = {name: np.empty(points.shape[0], dtype=float) for name in stored_fields}
    for point_index, point in enumerate(points):
        lower: list[int] = []
        weights: list[float] = []
        for coord, axis, label in zip(point, axes, ("x", "y", "z")):
            if coord < axis[0] or coord > axis[-1]:
                raise ValueError(f"point {point_index} is outside {label} axis")
            upper = int(np.searchsorted(axis, coord, side="right"))
            if upper == 0:
                i0 = 0
                weight = 0.0
            elif upper >= axis.size:
                i0 = axis.size - 2
                weight = 1.0
            else:
                i0 = upper - 1
                weight = float((coord - axis[i0]) / (axis[i0 + 1] - axis[i0]))
            lower.append(i0)
            weights.append(weight)
        accum = {name: 0.0 for name in stored_fields}
        spacings = [axes[index][lower[index] + 1] - axes[index][lower[index]] for index in range(3)]
        if not all(math.isfinite(float(spacing)) and spacing > 0.0 for spacing in spacings):
            raise ValueError(f"point {point_index} uses an invalid axis interval")
        for dx in (0, 1):
            wx = (1.0 - weights[0]) if dx == 0 else weights[0]
            for dy in (0, 1):
                wy = (1.0 - weights[1]) if dy == 0 else weights[1]
                for dz in (0, 1):
                    wz = (1.0 - weights[2]) if dz == 0 else weights[2]
                    weight = wx * wy * wz
                    if field_evaluation_method == "stored_field" and weight == 0.0:
                        continue
                    idx = (lower[0] + dx, lower[1] + dy, lower[2] + dz)
                    if valid_mask[idx] != 1:
                        raise ValueError(f"point {point_index} uses invalid masked node {idx}")
                    if field_evaluation_method == "trilinear_phi_gradient":
                        value = float(field_array.phi[idx])
                        if not math.isfinite(value):
                            raise ValueError(f"point {point_index} uses non-finite phi at node {idx}")
                        dwx = (-1.0 if dx == 0 else 1.0) / spacings[0]
                        dwy = (-1.0 if dy == 0 else 1.0) / spacings[1]
                        dwz = (-1.0 if dz == 0 else 1.0) / spacings[2]
                        accum["Ex"] -= dwx * wy * wz * value
                        accum["Ey"] -= wx * dwy * wz * value
                        accum["Ez"] -= wx * wy * dwz * value
                        accum["phi"] += weight * value
                    else:
                        for name, values in stored_fields.items():
                            value = float(values[idx])
                            if not math.isfinite(value):
                                raise ValueError(f"point {point_index} uses non-finite {name} at node {idx}")
                            accum[name] += weight * value
        for name, value in accum.items():
            out[name][point_index] = value
    return out


POTENTIAL_GRADIENT_MIN_AXIS_INTERVAL_M = 1e-12
POTENTIAL_GRADIENT_MAX_AXIS_SPACING_RATIO = 1e9


def validate_potential_gradient_axis(
    axis: np.ndarray,
    label: str,
    *,
    maximum_spacing_ratio: float = POTENTIAL_GRADIENT_MAX_AXIS_SPACING_RATIO,
) -> dict[str, float]:
    """Reject axes whose finite-difference scale would amplify coordinate residue."""
    values = np.asarray(axis, dtype=float)
    if values.ndim != 1 or values.size < 2:
        raise ValueError(f"potential-gradient axis {label} requires at least two coordinates")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"potential-gradient axis {label} contains non-finite coordinates")
    intervals = np.diff(values)
    if not np.all(np.isfinite(intervals)) or np.any(intervals <= 0.0):
        raise ValueError(f"potential-gradient axis {label} is not strictly increasing")
    minimum = float(np.min(intervals))
    maximum = float(np.max(intervals))
    if minimum < POTENTIAL_GRADIENT_MIN_AXIS_INTERVAL_M:
        raise ValueError(
            f"potential-gradient axis {label} interval {minimum} m is below the documented "
            f"minimum {POTENTIAL_GRADIENT_MIN_AXIS_INTERVAL_M} m"
        )
    ratio = maximum / minimum
    if not math.isfinite(ratio) or ratio > maximum_spacing_ratio:
        raise ValueError(
            f"potential-gradient axis {label} spacing ratio {ratio} exceeds {maximum_spacing_ratio}"
        )
    return {
        "minimum_spacing_m": minimum,
        "maximum_spacing_m": maximum,
        "spacing_ratio": ratio,
    }


def compare_trajectories(reference: TrajectoryData, candidate: TrajectoryData) -> dict[str, float]:
    if reference.time.shape != candidate.time.shape or not np.array_equal(reference.time, candidate.time):
        raise ValueError("trajectory time axes differ")
    if reference.ion_ids.shape != candidate.ion_ids.shape or not np.array_equal(reference.ion_ids, candidate.ion_ids):
        raise ValueError("trajectory ion IDs/order differ")
    if reference.ion_id_source != candidate.ion_id_source:
        raise ValueError("trajectory ion ID source differs")
    if reference.active.shape != candidate.active.shape or not np.array_equal(reference.active, candidate.active):
        raise ValueError("trajectory active/eliminated status differs")
    if reference.death_time_s.shape != candidate.death_time_s.shape or not np.array_equal(reference.death_time_s, candidate.death_time_s):
        raise ValueError("trajectory death_time_s values differ")
    if (reference.domain_indices is None) != (candidate.domain_indices is None):
        raise ValueError("trajectory domain history availability differs")
    if reference.domain_indices is not None and candidate.domain_indices is not None:
        if reference.domain_indices.shape != candidate.domain_indices.shape or not np.array_equal(reference.domain_indices, candidate.domain_indices):
            raise ValueError("trajectory domain history differs")
    if reference.positions.shape != candidate.positions.shape:
        raise ValueError("trajectory position shapes differ")
    if reference.velocities.shape != candidate.velocities.shape:
        raise ValueError("trajectory velocity shapes differ")
    pos_diff = np.linalg.norm(candidate.positions - reference.positions, axis=-1)
    vel_diff = np.linalg.norm(candidate.velocities - reference.velocities, axis=-1)
    require_finite("position differences", pos_diff)
    require_finite("velocity differences", vel_diff)
    return {
        "max_position_difference_m": float(np.max(pos_diff)),
        "max_velocity_difference_m_s": float(np.max(vel_diff)),
        "rms_position_difference_m": float(np.sqrt(np.mean(pos_diff * pos_diff))),
        "rms_velocity_difference_m_s": float(np.sqrt(np.mean(vel_diff * vel_diff))),
        "final_position_difference_m": float(np.max(pos_diff[-1])),
        "final_velocity_difference_m_s": float(np.max(vel_diff[-1])),
        "snapshot_count": float(reference.time.shape[0]),
        "stored_ion_id_source": float(1 if reference.ion_id_source == "stored_stable_ids" else 0),
    }


def closed_form_trajectory(
    time: np.ndarray,
    initial_position: np.ndarray,
    initial_velocity: np.ndarray,
    electric_field_v_m: np.ndarray,
    charge_c: float,
    mass_kg: float,
) -> tuple[np.ndarray, np.ndarray]:
    time = np.asarray(time, dtype=float)
    initial_position = np.asarray(initial_position, dtype=float)
    initial_velocity = np.asarray(initial_velocity, dtype=float)
    electric_field_v_m = np.asarray(electric_field_v_m, dtype=float)
    for name, value in (
        ("time", time),
        ("initial_position", initial_position),
        ("initial_velocity", initial_velocity),
        ("electric_field_v_m", electric_field_v_m),
    ):
        require_finite(name, value)
    if mass_kg <= 0.0 or not math.isfinite(mass_kg):
        raise ValueError("mass_kg must be finite and positive")
    if not math.isfinite(charge_c):
        raise ValueError("charge_c must be finite")
    acceleration = charge_c * electric_field_v_m / mass_kg
    dt = time[:, None, None]
    positions = initial_position[None, :, :] + initial_velocity[None, :, :] * dt + 0.5 * acceleration[None, None, :] * dt * dt
    velocities = initial_velocity[None, :, :] + acceleration[None, None, :] * dt
    return positions, velocities


def compare_trajectory_to_closed_form(
    observed: TrajectoryData,
    initial_position: np.ndarray,
    initial_velocity: np.ndarray,
    electric_field_v_m: np.ndarray,
    charge_c: float,
    mass_kg: float,
    prefix: str,
) -> dict[str, float]:
    positions_ref, velocities_ref = closed_form_trajectory(
        observed.time,
        initial_position,
        initial_velocity,
        electric_field_v_m,
        charge_c,
        mass_kg,
    )
    if observed.positions.shape != positions_ref.shape or observed.velocities.shape != velocities_ref.shape:
        raise ValueError("trajectory shape differs from closed-form expectation")
    pos_diff = np.linalg.norm(observed.positions - positions_ref, axis=-1)
    vel_diff = np.linalg.norm(observed.velocities - velocities_ref, axis=-1)
    require_finite("closed-form position differences", pos_diff)
    require_finite("closed-form velocity differences", vel_diff)
    return {
        f"{prefix}_max_position": float(np.max(pos_diff)),
        f"{prefix}_max_velocity": float(np.max(vel_diff)),
    }
