#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Reproducible ICARION/Elmer/analytical comparison on matching P1/P2 meshes."""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from elmer_reference import solve_elmer
from fieldsolver_validation import MetricLimit, evaluate_limits
from p2_fem_reference import barycentric_coordinates, evaluate_solution
from physical_validation import (
    EPSILON0,
    coaxial_solution,
    observed_order_fit,
    parallel_plate_solution,
    spherical_capacitor_solution,
)
from run_fieldsolver_physical_validation import (
    ROOT,
    PhysicalContext,
    annular_cylinder_geometry_spec,
    artifact_hashes,
    generated_cube_geometry_spec,
    generated_tet_annular_config,
    generated_tet_plate_config,
    mesh_stats,
    run_fieldsolver_config,
    run_geometry_builder,
    unique_sorted,
    write_json,
)
from run_spherical_capacitor import (
    latitude_pairs,
    node_samples,
    sphere_quadrature,
    verify_spherical_mesh,
)


@dataclass
class Surface:
    points: np.ndarray
    normals: np.ndarray
    area_weights: np.ndarray
    potential: np.ndarray
    electric: np.ndarray
    charge: float


def case_data(kind, policy):
    if kind == "spherical":
        settings = json.loads((ROOT / policy["cases"][kind]["policy"]).read_text())
        spec = json.loads((ROOT / settings["geometry_spec"]).read_text())
        objects = {obj["id"]: obj for obj in spec["objects"]}
        a, b = objects["inner"]["radius_m"], objects["outer"]["radius_m"]
        directions, weights = sphere_quadrature(settings["angular_mu_count"], settings["angular_phi_count"])
        if settings["inner_potential_V"] != 1 or settings["outer_potential_V"] != 0:
            raise ValueError("external comparison currently requires the 1 V / 0 V fixture")
        surfaces = []
        for fraction in settings["sample_gap_fractions"]:
            r = a + fraction * (b-a)
            points = directions*r
            phi, electric = spherical_capacitor_solution(points, a, b, 1, 0)
            surfaces.append(Surface(points, directions, weights*r*r, phi, electric,
                                    4*np.pi*EPSILON0/(1/a-1/b)))
        return spec, settings["mesh_sizes_m"], surfaces, settings["finest_limits"]
    if kind == "plate":
        spec = generated_cube_geometry_spec()
        gauss, weights = np.polynomial.legendre.leggauss(8)
        xy = (gauss+1)/2
        surfaces = []
        for z in (.251, .503, .749):
            points = np.asarray([[x, y, z] for x in xy for y in xy])
            phi, electric = parallel_plate_solution(points[:, 2], 1, 0, 1)
            normals = np.tile([0., 0., 1.], (len(points), 1))
            surfaces.append(Surface(points, normals, np.outer(weights, weights).ravel()/4,
                                    phi, electric, EPSILON0))
        return spec, policy["cases"][kind]["mesh_sizes_m"], surfaces, policy["finest_limits"][kind]
    spec = annular_cylinder_geometry_spec()
    inner, outer = spec["objects"][1], spec["objects"][0]
    a, b, length = inner["radius_m"], outer["radius_m"], outer["z_max_m"]-outer["z_min_m"]
    gauss, weights = np.polynomial.legendre.leggauss(8)
    theta = np.arange(20)*2*np.pi/20 + .013
    surfaces = []
    for r in (a+.25*(b-a), a+.5*(b-a), a+.75*(b-a)):
        points = np.asarray([[r*np.cos(t), r*np.sin(t), (z+1)*length/2]
                             for z in gauss for t in theta])
        phi, electric = coaxial_solution(points[:, 0], points[:, 1], a, b, 1, 0)
        normals = points.copy()
        normals[:, 2] = 0
        normals /= r
        area = np.repeat(weights, len(theta))*length/2*r*2*np.pi/len(theta)
        surfaces.append(Surface(points, normals, area, phi, electric,
                                2*np.pi*EPSILON0*length/np.log(b/a)))
    return spec, policy["cases"][kind]["mesh_sizes_m"], surfaces, policy["finest_limits"][kind]


def sample_batches(kind, surface):
    if kind == "spherical":
        return latitude_pairs(surface.normals)
    return [np.arange(len(surface.points))]


def elmer_boundary_values(manifest, config):
    """Use the same electrode identities and voltages as the ICARION config."""
    geometry = json.loads(manifest.read_text())
    electrodes = {item["id"]: item["physical_group"] for item in geometry["electrodes"]}
    groups = {item["id"]: item for item in geometry["physical_groups"]}
    values = {}
    for boundary in config["fieldsolver"]["boundaries"]:
        group = groups[electrodes[boundary["target"]]]
        if group["dimension"] != 2:
            raise ValueError("Elmer boundary target must be a physical surface")
        if boundary["type"] == "dirichlet":
            values[group["tag"]] = boundary["potential_V"]
        elif boundary["type"] != "neumann" or boundary["normal_dphi_dn_V_per_m"] != 0:
            raise ValueError("comparison supports fixed potentials and homogeneous Neumann only")
    if {group["tag"] for group in groups.values() if group["dimension"] == 3} != {1}:
        raise ValueError("comparison requires the declared single vacuum body with tag 1")
    return values


def make_config(kind, manifest, directory, surfaces):
    if kind == "plate":
        config = generated_tet_plate_config(manifest, directory / "unused.h5", 1, 0)
    elif kind == "coaxial":
        config = generated_tet_annular_config(manifest, directory / "unused.h5", 1, 0)
    else:
        config = {"fieldsolver": {"backend": "fem_tet", "geometry": {"source": "file", "path": str(manifest)},
                  "boundaries": [{"target": name, "type": "dirichlet", "potential_V": v}
                                 for name, v in (("inner", 1), ("outer", 0))]}}
    outputs = []
    for index, surface in enumerate(surfaces):
        for band, indices in enumerate(sample_batches(kind, surface)):
            points = surface.points[indices]
            grid = {name: unique_sorted(points[:, dim]) for dim, name in enumerate(("x_m", "y_m", "z_m"))}
            # Planar Gaussian surfaces need a second z node for the FieldArray contract.
            if len(grid["z_m"]) == 1:
                grid["z_m"].append(grid["z_m"][0] + 1e-5)
            outputs.append({"id": f"surface_{index}_{band}", "kind": "cartesian_field_array",
                            "path": str(directory / f"surface_{index}_{band}.h5"), "grid": grid})
    config["fieldsolver"]["outputs"] = outputs
    config["fieldsolver"]["numerics"] = {"tolerance": 1e-11, "max_iterations": 20000}
    return config


def metrics(surface, phi, electric):
    weights = surface.area_weights
    scale = np.sum(weights*np.sum(surface.electric**2, axis=1))
    charge = EPSILON0*np.sum(weights*np.sum(electric*surface.normals, axis=1))
    transverse = electric-np.sum(electric*surface.normals, axis=1)[:, None]*surface.normals
    return {"phi_voltage_nLinf": float(np.max(abs(phi-surface.potential))),
            "phi_voltage_L2": float(np.sqrt(np.sum(weights*(phi-surface.potential)**2)/np.sum(weights))),
            "E_rel_L2": float(np.sqrt(np.sum(weights*np.sum((electric-surface.electric)**2, axis=1))/scale)),
            "transverse_rel_L2": float(np.sqrt(np.sum(weights*np.sum(transverse**2, axis=1))/scale)),
            "charge_rel_error_max": float(abs(charge/surface.charge-1)),
            "charge_C": float(charge), "capacitance_F": float(charge)}


def compare_surface(surface, phi, electric, solution, min_bary):
    elmer_phi, elmer_e, tet_ids = evaluate_solution(solution, surface.points)
    bary, _ = barycentric_coordinates(surface.points, solution.mesh.nodes, solution.mesh.tets, tet_ids)
    interior = np.min(bary, axis=1) >= min_bary
    if not np.any(interior):
        raise ValueError("no unambiguous interior samples for solver parity")
    difference = electric[interior]-elmer_e[interior]
    weights = surface.area_weights[interior]
    scale = np.sum(weights*np.sum(surface.electric[interior]**2, axis=1))
    # Flux parity also excludes ambiguous faces: compare the same partial integral,
    # normalized by full analytical charge. Analytical flux checks use all samples.
    partial_flux_difference = EPSILON0*np.sum(weights*np.sum(difference*surface.normals[interior], axis=1))
    parity = {"phi_voltage_nLinf": float(np.max(abs(phi[interior]-elmer_phi[interior]))),
              "E_rel_L2": float(np.sqrt(np.sum(weights*np.sum(difference**2, axis=1))/scale)),
              "charge_relative_difference": float(abs(partial_flux_difference/surface.charge)),
              "interior_sample_fraction": float(np.mean(interior))}
    return metrics(surface, phi, electric), metrics(surface, elmer_phi, elmer_e), parity


def aggregate(rows):
    return {key: max(row[key] for row in rows) for key in rows[0] if key not in ("charge_C", "capacitance_F")}


def add_check(report, case, values, limits):
    result = evaluate_limits(case, Path("summary.json"), 0, values,
                             [MetricLimit(key, value) for key, value in limits.items()])
    report["checks"].append({"case": case, "status": result.status, "reason": result.reason,
                             "metrics": values, "limits": limits})


def run(args):
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    same_mesh = args.external_mesh_scale == 1.0
    report = {"status": "FAIL", "scope": "same-mesh parity" if same_mesh else "separate-mesh analytical refinement",
              "external_mesh_scale": args.external_mesh_scale,
              "cases": args.cases, "levels": [], "checks": []}
    try:
        policy = json.loads(args.policy.read_text())
        if not np.isfinite(args.external_mesh_scale) or args.external_mesh_scale <= 0:
            raise ValueError("external mesh scale must be finite and positive")
        if not args.cases or len(set(args.cases)) != len(args.cases):
            raise ValueError("cases must be nonempty and unique")
        write_json(output / "policy.json", policy)
        report["inputs"] = artifact_hashes({"policy": args.policy, "runner": Path(__file__),
            "external_bridge": Path(__file__).with_name("elmer_reference.py"),
            "reference_evaluator": Path(__file__).with_name("p2_fem_reference.py"),
            "physical_reference": Path(__file__).with_name("physical_validation.py"),
            "fieldsolver": args.fieldsolver, "ElmerGrid": args.elmergrid, "ElmerSolver": args.elmersolver})
        ctx = PhysicalContext(output, {}, args.fieldsolver.resolve(), None, args.builder.resolve(),
                              "Elmer", "external", args.timeout_s, args.timeout_s, args.timeout_s)
        for kind in args.cases:
            spec, sizes, surfaces, finest_limits = case_data(kind, policy)
            if len(sizes) < 4 or not np.all(np.isfinite(sizes)) or min(sizes) <= 0 or not np.all(np.diff(sizes) < 0):
                raise ValueError("four or more decreasing mesh sizes required")
            write_json(output / kind / "samples.json", [
                {"points_m": s.points.tolist(), "normals": s.normals.tolist(),
                 "area_weights_m2": s.area_weights.tolist(), "reference_charge_C": s.charge}
                for s in surfaces])
            for level, size in enumerate(sizes):
                directory = output / kind / f"mesh_{level}"
                mesh, manifest = directory / "mesh.msh", directory / "geometry.json"
                spec["mesh"]["size_m"] = size
                _, error, spec_path = run_geometry_builder(ctx, directory, spec, "geometry_build.json", mesh, manifest)
                if error:
                    raise RuntimeError(error)
                external_mesh = mesh
                external_manifest = manifest
                external_spec = spec_path
                if not same_mesh:
                    external_dir = directory / "external_geometry"
                    external_mesh, external_manifest = external_dir / "mesh.msh", external_dir / "geometry.json"
                    external_geometry = json.loads(json.dumps(spec))
                    external_geometry["mesh"]["size_m"] = size * args.external_mesh_scale
                    _, error, external_spec = run_geometry_builder(ctx, external_dir, external_geometry,
                        "geometry_build.json", external_mesh, external_manifest)
                    if error:
                        raise RuntimeError(error)
                geometry = mesh_stats(mesh)
                if kind == "spherical":
                    radii = {obj["id"]: obj["radius_m"] for obj in spec["objects"]}
                    geometry.update(verify_spherical_mesh(mesh, radii["inner"], radii["outer"]))
                for order in (1, 2):
                    local = directory / f"p{order}"
                    config = make_config(kind, manifest, local / "icarion", surfaces)
                    _, error = run_fieldsolver_config(replace(ctx, tet_element_order=order), local / "icarion",
                        config, "fieldsolver.json", Path(config["fieldsolver"]["outputs"][0]["path"]))
                    if error:
                        raise RuntimeError(error)
                    boundary_values = elmer_boundary_values(external_manifest, config)
                    solution = solve_elmer(external_mesh, local / "elmer", order, boundary_values,
                                           args.elmergrid, args.elmersolver, args.timeout_s, args.elmer_modules)
                    outputs = iter(config["fieldsolver"]["outputs"])
                    samples = []
                    for surface in surfaces:
                        phi, electric = np.empty(len(surface.points)), np.empty_like(surface.points)
                        for indices in sample_batches(kind, surface):
                            phi[indices], electric[indices] = node_samples(Path(next(outputs)["path"]), surface.points[indices])
                        samples.append(compare_surface(surface, phi, electric, solution, policy["minimum_barycentric_coordinate"]))
                    row = {"case": kind, "order": order, "mesh_size_m": size, "mesh": geometry,
                           "external_mesh_size_m": size * args.external_mesh_scale,
                           "icarion": aggregate([s[0] for s in samples]), "elmer": aggregate([s[1] for s in samples]),
                           "parity": aggregate([s[2] for s in samples]), "surfaces": samples,
                           "external_metadata": solution.metadata,
                           "artifacts": artifact_hashes({"mesh": mesh, "manifest": manifest, "spec": spec_path,
                               "external_mesh": external_mesh, "external_manifest": external_manifest,
                               "external_spec": external_spec,
                               "config": local / "icarion/config/fieldsolver.json",
                               **{o["id"]: Path(o["path"]) for o in config["fieldsolver"]["outputs"]}})}
                    row["parity"]["interior_sample_fraction"] = min(s[2]["interior_sample_fraction"] for s in samples)
                    label = f"{kind}.P{order}.h{size:g}"
                    if same_mesh:
                        add_check(report, label + ".parity", row["parity"], policy["parity_limits"])
                    fraction = row["parity"]["interior_sample_fraction"]
                    report["checks"].append({"case": label + ".coverage", "status": "PASS" if fraction >= policy["minimum_interior_sample_fraction"] else "FAIL", "fraction": fraction})
                    report["levels"].append(row)
                    write_json(output / "summary.json", report)
                    print(label, "parity", row["parity"], flush=True)
                    del solution
            for order in (1, 2):
                rows = [r for r in report["levels"] if r["case"] == kind and r["order"] == order]
                for solver in ("icarion", "elmer"):
                    add_check(report, f"{kind}.P{order}.{solver}.analytical", rows[-1][solver], finest_limits[str(order)])
                    if kind != "plate":
                        for metric, minimum in policy["convergence_min_orders"].items():
                            errors = [r[solver][metric] for r in rows]
                            slope, fit = observed_order_fit(errors, sizes)
                            passed = slope >= minimum and all(x > y for x, y in zip(errors, errors[1:]))
                            report["checks"].append({"case": f"{kind}.P{order}.{solver}.{metric}.convergence",
                                "status": "PASS" if passed else "FAIL", "order": slope, "fit_r_squared": fit})
        report["status"] = "PASS" if report["checks"] and all(c["status"] == "PASS" for c in report["checks"]) else "FAIL"
    except Exception as exc:
        report["error"] = str(exc)
        print(str(exc), file=sys.stderr)
    write_json(output / "summary.json", report)
    return 0 if report["status"] == "PASS" else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fieldsolver", type=Path, required=True)
    parser.add_argument("--elmergrid", type=Path, required=True)
    parser.add_argument("--elmersolver", type=Path, required=True)
    parser.add_argument("--elmer-modules", type=Path)
    parser.add_argument("--builder", type=Path, default=ROOT / "tools/fieldsolver_geometry_build.py")
    parser.add_argument("--policy", type=Path, default=ROOT / "validation/fieldsolver/elmer_comparison_policy.json")
    parser.add_argument("--cases", nargs="+", choices=("plate", "coaxial", "spherical"), default=["plate", "coaxial", "spherical"])
    parser.add_argument("--timeout-s", type=float, default=600)
    parser.add_argument("--external-mesh-scale", type=float, default=1.0,
                        help="1: matching meshes and tight parity gates; otherwise independently regenerate Elmer meshes and gate analytical accuracy/convergence")
    parser.add_argument("--output-dir", type=Path, required=True)
    return run(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
