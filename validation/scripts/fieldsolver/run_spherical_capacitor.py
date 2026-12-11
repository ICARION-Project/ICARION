#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Analytical spherical-capacitor P1/P2 campaign, separate from historical PV gates."""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from field_array_hdf5 import load_field_array_v1_strict
from fieldsolver_validation import MetricLimit, evaluate_limits
from physical_validation import (
    EPSILON0,
    observed_order_fit,
    require_finite,
    spherical_capacitor_solution,
)
from run_fieldsolver_physical_validation import (
    ROOT,
    PhysicalContext,
    artifact_hashes,
    mesh_stats,
    run_fieldsolver_config,
    run_geometry_builder,
    unique_sorted,
    write_json,
)

DEFAULT_POLICY = ROOT / "validation/fieldsolver/spherical_capacitor_policy.json"


def sphere_quadrature(n_mu: int, n_phi: int) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre in cos(theta), periodic trapezoid in phi; weights sum to 4pi."""
    if n_mu < 2 or n_mu % 2 or n_phi < 4:
        raise ValueError("angular quadrature needs even n_mu >= 2 and n_phi >= 4")
    mu, weights = np.polynomial.legendre.leggauss(n_mu)
    angles = np.arange(n_phi) * (2 * np.pi / n_phi)
    directions = np.asarray([[np.sqrt(1 - z*z) * np.cos(t),
                              np.sqrt(1 - z*z) * np.sin(t), z]
                             for z in mu for t in angles])
    return directions, np.repeat(weights, n_phi) * (2 * np.pi / n_phi)


def node_samples(path: Path, points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Gather FEM values at stored nodes; refuse interpolation or masked samples."""
    field = load_field_array_v1_strict(path, require_phi=True)
    indices = []
    for dim, axis in enumerate((field.x, field.y, field.z)):
        idx = np.abs(axis[:, None] - points[:, dim]).argmin(axis=0)
        if not np.allclose(axis[idx], points[:, dim], rtol=0, atol=2e-12):
            raise ValueError("sample points are not output-grid nodes")
        indices.append(idx)
    index = tuple(indices)
    if not np.all(field.valid_mask[index] == 1):
        raise ValueError("spherical samples include invalid FEM nodes")
    phi = field.phi[index]
    electric = np.column_stack([field.ex[index], field.ey[index], field.ez[index]])
    if not np.isfinite(phi).all() or not np.isfinite(electric).all():
        raise ValueError("non-finite spherical samples")
    return phi, electric


def sample_metrics(points, weights, phi, electric, a, b, vin, vout):
    weights, phi, electric = (np.asarray(item, dtype=float) for item in (weights, phi, electric))
    if weights.shape != (len(points),) or phi.shape != weights.shape or electric.shape != points.shape:
        raise ValueError("spherical sample shapes do not match")
    for name, values in (("weights", weights), ("phi", phi), ("electric", electric)):
        require_finite(name, values)
    if not np.all(weights > 0) or not np.isclose(np.sum(weights), 4*np.pi, rtol=1e-12, atol=0):
        raise ValueError("positive solid-angle weights summing to 4pi required")
    ref_phi, ref_e = spherical_capacitor_solution(points, a, b, vin, vout)
    voltage = abs(vin - vout)
    if voltage == 0:
        raise ValueError("validation requires nonzero voltage difference")
    radius = np.linalg.norm(points, axis=1)
    if not np.allclose(radius, radius[0], rtol=1e-12, atol=0):
        raise ValueError("flux samples must lie on one sphere")
    unit = points / radius[:, None]
    radial_e = np.sum(electric * unit, axis=1)
    transverse = electric - radial_e[:, None] * unit
    def average(values):
        return float(np.sum(weights * values) / np.sum(weights))
    scale2 = average(np.sum(ref_e**2, axis=1))
    capacitance = 4 * np.pi * EPSILON0 / (1/a - 1/b)
    reference_charge = capacitance * (vin - vout)
    charge = EPSILON0 * radius[0]**2 * float(np.sum(weights * radial_e))
    return {
        "phi_voltage_nLinf": float(np.max(np.abs(phi - ref_phi)) / voltage),
        "phi_voltage_L2": np.sqrt(average((phi - ref_phi)**2)) / voltage,
        "E_rel_L2": np.sqrt(average(np.sum((electric - ref_e)**2, axis=1)) / scale2),
        "transverse_rel_L2": np.sqrt(average(np.sum(transverse**2, axis=1)) / scale2),
        "charge_C": charge, "reference_charge_C": reference_charge,
        "capacitance_F": charge / (vin - vout), "reference_capacitance_F": capacitance,
        "charge_rel_error_max": abs(charge/reference_charge - 1),
    }


def verify_spherical_mesh(path: Path, a: float, b: float) -> dict[str, float]:
    """Verify physical-group assignment and quantify planar boundary faceting."""
    import meshio
    mesh = meshio.read(path)
    result = mesh_stats(path)
    for name, radius in (("inner_surface", a), ("outer_surface", b)):
        tag, dim = mesh.field_data[name]
        if dim != 2:
            raise ValueError(f"{name} is not a surface")
        triangles = [block.data[physical == tag] for block, physical in
                     zip(mesh.cells, mesh.cell_data["gmsh:physical"])
                     if block.type == "triangle"]
        triangles = np.concatenate(triangles)
        if not len(triangles):
            raise ValueError(f"{name} has no triangles")
        vertices = mesh.points[triangles]
        if not np.allclose(np.linalg.norm(vertices, axis=2), radius, rtol=1e-8, atol=1e-12):
            raise ValueError(f"{name} vertices are not on the specified sphere")
        result[name + "_centroid_radial_deficit_rel_max"] = float(
            np.max(1 - np.linalg.norm(vertices.mean(axis=1), axis=1) / radius))
    return result


def latitude_pairs(directions):
    """Pair +/- z rings to avoid a huge Cartesian product of unrelated latitudes."""
    heights = np.round(np.abs(directions[:, 2]), 14)
    return [np.flatnonzero(heights == height) for height in np.unique(heights)]


def make_config(manifest, directory, order, radii, directions, vin, vout):
    outputs = []
    for index, radius in enumerate(radii):
        for band, indices in enumerate(latitude_pairs(directions)):
            points = directions[indices] * radius
            outputs.append({"id": f"sphere_{index}_band_{band}", "kind": "cartesian_field_array",
                            "path": str(directory / f"sphere_{index}_band_{band}.h5"),
                            "grid": {name: unique_sorted(points[:, dim]) for dim, name in
                                     enumerate(("x_m", "y_m", "z_m"))}})
    return {"fieldsolver": {
        "backend": "fem_tet", "element_order": order,
        "geometry": {"source": "file", "path": str(manifest)},
        "numerics": {"tolerance": 1e-11, "max_iterations": 20000},
        "boundaries": [{"target": "inner", "type": "dirichlet", "potential_V": vin},
                       {"target": "outer", "type": "dirichlet", "potential_V": vout}],
        "outputs": outputs}}


def solve_level(ctx, manifest, directory, radii, directions, weights, a, b, vin, vout):
    config = make_config(manifest, directory, ctx.tet_element_order, radii, directions, vin, vout)
    process, error = run_fieldsolver_config(ctx, directory, config, "fieldsolver.json",
                                           Path(config["fieldsolver"]["outputs"][0]["path"]))
    if error:
        raise RuntimeError(f"{directory}: {error}")
    rows = []
    outputs = iter(config["fieldsolver"]["outputs"])
    for radius in radii:
        points = directions * radius
        phi, electric = np.empty(len(points)), np.empty_like(points)
        for indices in latitude_pairs(directions):
            output = next(outputs)
            phi[indices], electric[indices] = node_samples(Path(output["path"]), points[indices])
        rows.append(sample_metrics(points, weights, phi, electric, a, b, vin, vout))
    metrics = {key: max(row[key] for row in rows) for key in (
        "phi_voltage_nLinf", "phi_voltage_L2", "E_rel_L2", "transverse_rel_L2", "charge_rel_error_max")}
    return {"metrics": metrics, "spheres": rows, "seconds": process.seconds,
            "artifacts": artifact_hashes({"config": directory / "config/fieldsolver.json",
                "stdout": directory / "stdout.log", "stderr": directory / "stderr.log",
                **{output["id"]: Path(output["path"]) for output in config["fieldsolver"]["outputs"]}})}


def run(args):
    output = args.output_dir.resolve()
    # Do not overwrite retained evidence or interpret stale outputs as new success.
    output.mkdir(parents=True, exist_ok=False)
    report = {"status": "FAIL", "case": "spherical_capacitor", "levels": [], "checks": []}
    try:
        policy = json.loads(args.policy.read_text())
        for order in ("1", "2"):
            required = {"phi_voltage_nLinf", "E_rel_L2", "transverse_rel_L2", "charge_rel_error_max"}
            if set(policy["finest_limits"][order]) != required:
                raise ValueError("policy must declare all finest-level accuracy gates for P1 and P2")
        if set(policy["convergence_min_orders"]) != {"phi_voltage_L2", "E_rel_L2"}:
            raise ValueError("policy must declare potential and field convergence gates")
        if not 0 < policy["flux_quadrature_relative_change_max"] < 1:
            raise ValueError("invalid flux quadrature limit")
        spec_path = ROOT / policy["geometry_spec"]
        spec = json.loads(spec_path.read_text())
        objects = {obj["id"]: obj for obj in spec["objects"]}
        for obj in objects.values():
            if obj["type"] != "sphere" or obj.get("center_m", [0, 0, 0]) != [0, 0, 0]:
                raise ValueError("reference requires origin-centred spheres")
        a, b = objects["inner"]["radius_m"], objects["outer"]["radius_m"]
        vin, vout = policy["inner_potential_V"], policy["outer_potential_V"]
        sizes = np.asarray(policy["mesh_sizes_m"], dtype=float)
        if len(sizes) < 4 or not np.isfinite(sizes).all() or not np.all(sizes > 0) or not np.all(np.diff(sizes) < 0):
            raise ValueError("at least four positive decreasing mesh sizes required")
        radii = a + (b-a) * np.asarray(policy["sample_gap_fractions"])
        if not np.all((radii > a) & (radii < b)):
            raise ValueError("sampling spheres must be strictly inside vacuum")
        directions, weights = sphere_quadrature(policy["angular_mu_count"], policy["angular_phi_count"])
        write_json(output / "policy.json", policy)
        write_json(output / "samples.json", {"radii_m": radii.tolist(), "directions": directions.tolist(),
                                              "solid_angle_weights": weights.tolist()})
        report["inputs"] = artifact_hashes({"policy": args.policy, "geometry_spec": spec_path,
            "fieldsolver": args.fieldsolver, "builder": args.builder, "runner": Path(__file__),
            "reference": Path(__file__).with_name("physical_validation.py"),
            "campaign_helpers": Path(__file__).with_name("run_fieldsolver_physical_validation.py"),
            "fieldarray_reader": Path(__file__).with_name("field_array_hdf5.py"),
            "samples": output / "samples.json"})
        ctx = PhysicalContext(output, {}, args.fieldsolver.resolve(), None, args.builder.resolve(),
                              "analytic", "spherical", args.timeout_s, args.timeout_s, args.timeout_s)
        for level, h in enumerate(sizes):
            directory = output / f"mesh_{level}"
            mesh, manifest = directory / "sphere.msh", directory / "geometry.json"
            spec["mesh"]["size_m"] = float(h)
            _, error, generated_spec = run_geometry_builder(ctx, directory, spec, "geometry_build.json", mesh, manifest)
            if error:
                raise RuntimeError(error)
            geometry = verify_spherical_mesh(mesh, a, b)
            for order in (1, 2):
                row = solve_level(replace(ctx, tet_element_order=order), manifest, directory / f"p{order}",
                                  radii, directions, weights, a, b, vin, vout)
                row.update(element_order=order, mesh_size_m=float(h), mesh=geometry,
                           mesh_artifacts=artifact_hashes({"mesh": mesh, "manifest": manifest, "spec": generated_spec}))
                report["levels"].append(row)
                write_json(output / "summary.json", report)
                print(f"P{order} h={h:g}: {row['metrics']}", flush=True)
        for order in (1, 2):
            rows = [row for row in report["levels"] if row["element_order"] == order]
            limits = [MetricLimit(k, v) for k, v in policy["finest_limits"][str(order)].items()]
            check = evaluate_limits(f"P{order}.finest", output, 0, rows[-1]["metrics"], limits)
            report["checks"].append({"case": check.case, "status": check.status, "reason": check.reason})
            for metric, minimum in policy["convergence_min_orders"].items():
                errors = [row["metrics"][metric] for row in rows]
                slope, r_squared = observed_order_fit(errors, sizes)
                fit = {"order": slope, "r_squared": r_squared, "finest_levels": 3}
                passed = all(x > y for x, y in zip(errors, errors[1:])) and slope >= minimum
                report["checks"].append({"case": f"P{order}.{metric}.convergence", "status": "PASS" if passed else "FAIL", "fit": fit})
            fine_directions, fine_weights = sphere_quadrature(2*policy["angular_mu_count"], 2*policy["angular_phi_count"])
            fine = solve_level(replace(ctx, tet_element_order=order), manifest, output / f"quadrature_p{order}",
                               radii, fine_directions, fine_weights, a, b, vin, vout)
            change = max(abs(x["charge_C"] - y["charge_C"]) / abs(x["reference_charge_C"])
                         for x, y in zip(rows[-1]["spheres"], fine["spheres"]))
            report["checks"].append({"case": f"P{order}.flux_quadrature", "status": "PASS" if change <= policy["flux_quadrature_relative_change_max"] else "FAIL",
                                     "relative_change": change, "refined": fine})
        report["status"] = "PASS" if all(check["status"] == "PASS" for check in report["checks"]) else "FAIL"
    except Exception as exc:
        report["error"] = str(exc)
        print(str(exc), file=sys.stderr)
    write_json(output / "summary.json", report)
    return 0 if report["status"] == "PASS" else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fieldsolver", type=Path, required=True)
    parser.add_argument("--builder", type=Path, default=ROOT / "tools/fieldsolver_geometry_build.py")
    parser.add_argument("--policy", type=Path, default=DEFAULT_POLICY)
    parser.add_argument("--output-dir", type=Path, required=True, help="new directory; existing evidence is never overwritten")
    parser.add_argument("--timeout-s", type=float, default=600)
    return run(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
