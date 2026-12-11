// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/config/FieldSolverConfigBridge.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace ICARION::fieldsolver {
namespace {

struct ResolvedBoundaryTarget {
    std::string region;
    std::string mesh_physical_group_stable_id;
    int mesh_physical_group_dimension = -1;
    int mesh_physical_group_tag = -1;
    std::string mesh_physical_group_name;
    std::optional<double> z_min_m;
    std::optional<double> z_max_m;
    std::optional<double> r_min_m;
    std::optional<double> r_max_m;
};

FieldSolverBackendKind convert_backend(PublicFieldSolverBackend backend) {
    switch (backend) {
        case PublicFieldSolverBackend::RotationalSymmetricFD:
            return FieldSolverBackendKind::RotationalSymmetricFD;
        case PublicFieldSolverBackend::FemTet:
            return FieldSolverBackendKind::FemTet;
        case PublicFieldSolverBackend::RotationalSymmetricFem:
            return FieldSolverBackendKind::RotationalSymmetricFem;
    }
    throw std::runtime_error("Unsupported public FieldSolver backend");
}

BoundaryConditionKind convert_boundary_kind(PublicBoundaryType type) {
    switch (type) {
        case PublicBoundaryType::Dirichlet:
            return BoundaryConditionKind::Dirichlet;
        case PublicBoundaryType::Neumann:
            return BoundaryConditionKind::Neumann;
        case PublicBoundaryType::FloatingPotential:
            return BoundaryConditionKind::FloatingPotential;
    }
    throw std::runtime_error("Unsupported public FieldSolver boundary type");
}

RotationalEmbeddedPrimitiveKind convert_embedded_kind(PublicRotationalPrimitiveKind kind) {
    switch (kind) {
        case PublicRotationalPrimitiveKind::Cylinder:
            return RotationalEmbeddedPrimitiveKind::Cylinder;
        case PublicRotationalPrimitiveKind::Ring:
            return RotationalEmbeddedPrimitiveKind::Ring;
        case PublicRotationalPrimitiveKind::Disk:
            return RotationalEmbeddedPrimitiveKind::Disk;
    }
    throw std::runtime_error("Unsupported public embedded electrode primitive");
}

std::vector<double> linspace(double min_value, double max_value, int count) {
    if (count < 2 || max_value <= min_value) {
        throw std::runtime_error("Invalid FieldSolver output grid bounds");
    }
    std::vector<double> values(static_cast<std::size_t>(count), min_value);
    for (int i = 0; i < count; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(count - 1);
        values[static_cast<std::size_t>(i)] = min_value * (1.0 - t) + max_value * t;
    }
    return values;
}

SolverGridSpec convert_output_grid(const PublicOutputGrid& public_grid) {
    SolverGridSpec grid;
    if (public_grid.has_explicit_axes()) {
        grid.x_m = public_grid.x_m;
        grid.y_m = public_grid.y_m;
        grid.z_m = public_grid.z_m;
    } else {
        grid.x_m = linspace(public_grid.x_min_m, public_grid.x_max_m, public_grid.nx);
        grid.y_m = linspace(public_grid.y_min_m, public_grid.y_max_m, public_grid.ny);
        grid.z_m = linspace(public_grid.z_min_m, public_grid.z_max_m, public_grid.nz);
    }
    if (!grid.is_valid()) {
        throw std::runtime_error("Invalid Cartesian FieldSolver output grid");
    }
    return grid;
}

const PublicFieldSolverOutput& select_cartesian_output(
    const PublicFieldSolverConfig& public_config,
    const std::string& cartesian_output_id) {
    // The internal runtime pipeline consumes exactly one Cartesian field array.
    for (const auto& output : public_config.outputs) {
        if (output.kind != PublicOutputKind::CartesianFieldArray) {
            continue;
        }
        if (cartesian_output_id.empty()) {
            return output;
        }
        if (output.id == cartesian_output_id) {
            return output;
        }
    }
    if (!cartesian_output_id.empty()) {
        throw std::runtime_error("Requested Cartesian FieldSolver output was not found: " + cartesian_output_id);
    }
    throw std::runtime_error("FieldSolver internal config requires a cartesian_field_array output");
}

GeometryDefinition convert_geometry(const PublicFieldSolverGeometry& public_geometry) {
    // Bridge public geometry into the compact GeometryDefinition used by existing backends.
    GeometryDefinition geometry;
    if (public_geometry.type == PublicGeometryType::RotationalSymmetric) {
        if (!public_geometry.rotational_domain.has_value()) {
            throw std::runtime_error("Rotational FieldSolver geometry requires a domain");
        }
        const auto& domain = *public_geometry.rotational_domain;
        geometry.kind = GeometryKind::RotationalSymmetric;
        geometry.origin_m = {domain.r_min_m, domain.z_min_m};
        geometry.size_m = {
            domain.r_max_m - domain.r_min_m,
            domain.z_max_m - domain.z_min_m,
        };
        return geometry;
    }

    geometry.kind = GeometryKind::ImportedMesh;
    geometry.mesh_file = public_geometry.mesh_file;
    return geometry;
}

std::string convert_rotational_surface(PublicRotationalBoundarySurface surface) {
    switch (surface) {
        case PublicRotationalBoundarySurface::RMin:
            return "r_min";
        case PublicRotationalBoundarySurface::RMax:
            return "r_max";
        case PublicRotationalBoundarySurface::ZMin:
            return "z_min";
        case PublicRotationalBoundarySurface::ZMax:
            return "z_max";
    }
    throw std::runtime_error("Unsupported rotational FieldSolver boundary surface");
}

std::vector<ResolvedBoundaryTarget> resolve_public_target(
    const PublicFieldSolverGeometry& geometry,
    const std::string& target) {
    // Resolve public electrode/group labels to backend-neutral boundary region names.
    if (target == "r_min" || target == "r_max" || target == "z_min"
        || target == "z_max" || target == "outer_box") {
        return {{target, {}, -1, -1, {}, std::nullopt, std::nullopt, std::nullopt, std::nullopt}};
    }

    for (const auto& electrode : geometry.electrodes) {
        if (electrode.id != target) {
            continue;
        }
        if (!electrode.region.empty()) {
            return {{
                electrode.region,
                {},
                -1,
                -1,
                {},
                std::nullopt,
                std::nullopt,
                std::nullopt,
                std::nullopt,
            }};
        }
        if (electrode.rotational_segment.has_value()) {
            const auto& segment = *electrode.rotational_segment;
            return {{
                convert_rotational_surface(segment.surface),
                {},
                -1,
                -1,
                {},
                segment.z_min_m,
                segment.z_max_m,
                segment.r_min_m,
                segment.r_max_m,
            }};
        }
        if (!electrode.physical_group.empty()) {
            return {{
                electrode.physical_group_name.empty() ? electrode.physical_group : electrode.physical_group_name,
                electrode.physical_group_stable_id,
                electrode.physical_group_dimension,
                electrode.physical_group_tag,
                electrode.physical_group_name,
                std::nullopt,
                std::nullopt,
                std::nullopt,
                std::nullopt,
            }};
        }
        throw std::runtime_error("FieldSolver electrode target has no region or physical_group: " + target);
    }

    for (const auto& electrode : geometry.embedded_electrodes) {
        if (electrode.id == target) {
            return {{"embedded:" + electrode.id, {}, -1, -1, {}, std::nullopt, std::nullopt, std::nullopt, std::nullopt}};
        }
    }

    for (const auto& group : geometry.boundary_groups) {
        if (group.id != target) {
            continue;
        }
        std::vector<ResolvedBoundaryTarget> resolved;
        for (const auto& member : group.members) {
            auto member_regions = resolve_public_target(geometry, member);
            resolved.insert(resolved.end(), member_regions.begin(), member_regions.end());
        }
        return resolved;
    }

    throw std::runtime_error("Unknown FieldSolver boundary target: " + target);
}

std::vector<BoundaryCondition> convert_boundary(
    const PublicFieldSolverGeometry& geometry,
    const PublicBoundaryCondition& public_boundary) {
    // A public group boundary may expand into several internal boundary entries.
    const auto targets = resolve_public_target(geometry, public_boundary.target);
    std::vector<BoundaryCondition> converted;
    converted.reserve(targets.size());
    for (const auto& target : targets) {
        BoundaryCondition boundary;
        boundary.target = target.region;
        boundary.kind = convert_boundary_kind(public_boundary.type);
        boundary.potential_V = public_boundary.potential_V;
        boundary.normal_dphi_dn_V_per_m = public_boundary.normal_dphi_dn_V_per_m;
        boundary.mesh_physical_group_stable_id = target.mesh_physical_group_stable_id;
        boundary.mesh_physical_group_dimension = target.mesh_physical_group_dimension;
        boundary.mesh_physical_group_tag = target.mesh_physical_group_tag;
        boundary.mesh_physical_group_name = target.mesh_physical_group_name;
        boundary.z_min_m = target.z_min_m;
        boundary.z_max_m = target.z_max_m;
        boundary.r_min_m = target.r_min_m;
        boundary.r_max_m = target.r_max_m;
        if (public_boundary.floating_constraint.has_value()) {
            boundary.floating_net_charge_C = public_boundary.floating_constraint->value;
        }
        converted.push_back(boundary);
    }
    return converted;
}

} // namespace

SolverGridSpec make_internal_solver_grid(const PublicOutputGrid& public_grid) {
    return convert_output_grid(public_grid);
}

FieldSolverConfig make_internal_fieldsolver_problem_config(
    const PublicFieldSolverConfig& public_config) {
    FieldSolverConfig config;
    config.backend = convert_backend(public_config.backend);
    config.geometry = convert_geometry(public_config.geometry);
    for (const auto& electrode : public_config.geometry.embedded_electrodes) {
        config.rotational_embedded_electrodes.push_back(RotationalEmbeddedElectrodeDefinition{
            electrode.id,
            convert_embedded_kind(electrode.kind),
            electrode.r_min_m,
            electrode.r_max_m,
            electrode.z_min_m,
            electrode.z_max_m,
        });
    }
    config.numerics.tolerance = public_config.numerics.tolerance;
    config.numerics.max_iterations = public_config.numerics.max_iterations;
    config.numerics.relaxation = public_config.numerics.relaxation;
    config.numerics.preconditioner = public_config.numerics.preconditioner;
    config.numerics.maximum_dofs = public_config.numerics.maximum_dofs;
    config.numerics.maximum_matrix_bytes = public_config.numerics.maximum_matrix_bytes;
    config.fem_element_order = public_config.element_order;
    if (public_config.numerics.r_nodes > 0) {
        config.numerics.r_nodes = public_config.numerics.r_nodes;
    }
    if (public_config.numerics.z_nodes > 0) {
        config.numerics.z_nodes = public_config.numerics.z_nodes;
    }

    for (const auto& public_boundary : public_config.boundaries) {
        auto converted = convert_boundary(public_config.geometry, public_boundary);
        config.boundary_conditions.conditions.insert(
            config.boundary_conditions.conditions.end(),
            converted.begin(),
            converted.end());
    }

    if (!config.is_valid()) {
        throw std::runtime_error("Public FieldSolver config did not produce a valid internal physical problem");
    }
    return config;
}

FieldSolverConfig make_internal_fieldsolver_config(
    const PublicFieldSolverConfig& public_config,
    const std::string& cartesian_output_id) {
    const auto& output = select_cartesian_output(public_config, cartesian_output_id);
    if (!output.grid.has_value()) {
        throw std::runtime_error("Cartesian FieldSolver output requires a grid");
    }

    FieldSolverConfig config = make_internal_fieldsolver_problem_config(public_config);
    config.output_path = output.path;
    config.output_grid = convert_output_grid(*output.grid);
    return config;
}

} // namespace ICARION::fieldsolver
