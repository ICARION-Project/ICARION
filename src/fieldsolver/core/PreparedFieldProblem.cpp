// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/core/PreparedFieldProblem.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ICARION::fieldsolver {
namespace {

BoundaryRegion parse_boundary_region(const std::string& target) {
    // Convert user-facing boundary names once, before any backend sees the problem.
    if (target.rfind("embedded:", 0) == 0) {
        return BoundaryRegion::Embedded;
    }
    if (target == "r_min") {
        return BoundaryRegion::RMin;
    }
    if (target == "r_max") {
        return BoundaryRegion::RMax;
    }
    if (target == "z_min") {
        return BoundaryRegion::ZMin;
    }
    if (target == "z_max") {
        return BoundaryRegion::ZMax;
    }
    if (target == "outer_box") {
        return BoundaryRegion::OuterBox;
    }
    return BoundaryRegion::MeshPhysicalGroup;
}

RotationalSymmetricDomain prepare_rotational_domain(const GeometryDefinition& geometry) {
    // Keep geometry interpretation in the shared preparation layer, not in each backend.
    if (geometry.size_m.empty() || geometry.size_m[0] <= 0.0) {
        throw std::invalid_argument("Rotationally symmetric geometry requires positive size_m[0] as r_max");
    }

    RotationalSymmetricDomain domain;
    domain.r_min_m = geometry.origin_m.size() >= 2 ? geometry.origin_m[0] : 0.0;
    domain.r_max_m = domain.r_min_m + geometry.size_m[0];

    // Interpret rotational geometry as an RZ domain: r comes from size[0], z from origin/size.
    if (geometry.origin_m.size() >= 2) {
        domain.z_min_m = geometry.origin_m[1];
    } else if (!geometry.origin_m.empty()) {
        domain.z_min_m = geometry.origin_m[0];
    }

    double z_extent_m = 0.0;
    if (geometry.size_m.size() >= 2) {
        z_extent_m = geometry.size_m[1];
    } else {
        z_extent_m = geometry.size_m[0];
    }
    if (z_extent_m <= 0.0) {
        throw std::invalid_argument("Rotationally symmetric geometry requires positive axial extent");
    }

    domain.z_max_m = domain.z_min_m + z_extent_m;
    return domain;
}

struct BoundaryInterval {
    double lower_m = 0.0;
    double upper_m = 0.0;
    bool full_surface = false;
};

bool close_to(double lhs, double rhs) {
    return std::abs(lhs - rhs) <= 1e-12 * std::max({1.0, std::abs(lhs), std::abs(rhs)});
}

BoundaryInterval boundary_interval(const PreparedBoundaryCondition& condition,
                                   const RotationalSymmetricDomain& domain) {
    switch (condition.region) {
        case BoundaryRegion::RMin:
        case BoundaryRegion::RMax:
            return {
                condition.z_min_m.value_or(domain.z_min_m),
                condition.z_max_m.value_or(domain.z_max_m),
                !condition.z_min_m.has_value() && !condition.z_max_m.has_value(),
            };
        case BoundaryRegion::ZMin:
        case BoundaryRegion::ZMax:
            return {
                condition.r_min_m.value_or(domain.r_min_m),
                condition.r_max_m.value_or(domain.r_max_m),
                !condition.r_min_m.has_value() && !condition.r_max_m.has_value(),
            };
        case BoundaryRegion::Embedded:
            break;
        case BoundaryRegion::MeshPhysicalGroup:
            break;
        case BoundaryRegion::OuterBox:
            break;
    }
    return {};
}

std::pair<double, double> surface_bounds(BoundaryRegion region,
                                         const RotationalSymmetricDomain& domain) {
    switch (region) {
        case BoundaryRegion::RMin:
        case BoundaryRegion::RMax:
            return {domain.z_min_m, domain.z_max_m};
        case BoundaryRegion::ZMin:
        case BoundaryRegion::ZMax:
            return {domain.r_min_m, domain.r_max_m};
        case BoundaryRegion::Embedded:
            break;
        case BoundaryRegion::MeshPhysicalGroup:
            break;
        case BoundaryRegion::OuterBox:
            break;
    }
    return {0.0, 0.0};
}

void validate_surface_partition(const std::vector<PreparedBoundaryCondition>& boundaries,
                                BoundaryRegion region,
                                const RotationalSymmetricDomain& domain) {
    // Segment consistency is shared policy: no backend may silently override another BC.
    std::vector<BoundaryInterval> intervals;
    bool has_whole_surface = false;
    for (const auto& boundary : boundaries) {
        if (boundary.region != region) {
            continue;
        }
        const auto interval = boundary_interval(boundary, domain);
        has_whole_surface = has_whole_surface || interval.full_surface;
        intervals.push_back(interval);
    }
    if (intervals.size() <= 1) {
        return;
    }
    if (has_whole_surface) {
        throw std::invalid_argument("FieldSolver boundary conditions mix whole-surface and segmented BCs");
    }

    std::sort(intervals.begin(), intervals.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.lower_m < rhs.lower_m;
    });

    const auto [surface_min, surface_max] = surface_bounds(region, domain);
    if (!close_to(intervals.front().lower_m, surface_min)
        || !close_to(intervals.back().upper_m, surface_max)) {
        throw std::invalid_argument("FieldSolver boundary segments do not cover the full surface");
    }

    for (std::size_t idx = 1; idx < intervals.size(); ++idx) {
        const auto& previous = intervals[idx - 1];
        const auto& current = intervals[idx];
        if (current.lower_m < previous.upper_m && !close_to(current.lower_m, previous.upper_m)) {
            throw std::invalid_argument("FieldSolver boundary segments overlap");
        }
        if (!close_to(current.lower_m, previous.upper_m)) {
            throw std::invalid_argument("FieldSolver boundary segments contain a gap");
        }
    }
}

std::string embedded_id_from_target(const std::string& target) {
    constexpr const char* prefix = "embedded:";
    if (target.rfind(prefix, 0) != 0 || target.size() <= std::string(prefix).size()) {
        throw std::invalid_argument("Invalid embedded FieldSolver boundary target: " + target);
    }
    return target.substr(std::string(prefix).size());
}

bool extents_overlap(const PreparedRotationalEmbeddedElectrode& lhs,
                     const PreparedRotationalEmbeddedElectrode& rhs) {
    return lhs.r_min_m < rhs.r_max_m && rhs.r_min_m < lhs.r_max_m
           && lhs.z_min_m < rhs.z_max_m && rhs.z_min_m < lhs.z_max_m;
}

void validate_embedded_electrodes(const PreparedFieldProblem& problem) {
    for (std::size_t idx = 0; idx < problem.rotational_embedded_electrodes.size(); ++idx) {
        const auto& electrode = problem.rotational_embedded_electrodes[idx];
        if (electrode.id.empty() || electrode.r_max_m <= electrode.r_min_m
            || electrode.z_max_m <= electrode.z_min_m) {
            throw std::invalid_argument("Invalid embedded FieldSolver electrode");
        }
        const bool radial_inside = electrode.r_min_m >= problem.rotational_domain.r_min_m
                                   && electrode.r_max_m < problem.rotational_domain.r_max_m;
        const bool axial_inside = electrode.z_min_m > problem.rotational_domain.z_min_m
                                  && electrode.z_max_m < problem.rotational_domain.z_max_m;
        if (!radial_inside || !axial_inside) {
            throw std::invalid_argument("Embedded FieldSolver electrode lies outside the rotational domain");
        }
        if (electrode.kind != RotationalEmbeddedPrimitiveKind::Cylinder
            && electrode.r_min_m <= problem.rotational_domain.r_min_m) {
            throw std::invalid_argument("Only cylinder embedded electrodes may touch the inner radial limit");
        }
        for (std::size_t other = idx + 1; other < problem.rotational_embedded_electrodes.size(); ++other) {
            if (extents_overlap(electrode, problem.rotational_embedded_electrodes[other])) {
                throw std::invalid_argument("Embedded FieldSolver electrodes overlap");
            }
        }
    }
}

bool has_embedded_electrode(const PreparedFieldProblem& problem, const std::string& id) {
    return std::any_of(problem.rotational_embedded_electrodes.begin(),
                       problem.rotational_embedded_electrodes.end(),
                       [&](const auto& electrode) { return electrode.id == id; });
}

void validate_boundary_partitions(const PreparedFieldProblem& problem) {
    constexpr std::array<BoundaryRegion, 4> segmented_regions{
        BoundaryRegion::RMin,
        BoundaryRegion::RMax,
        BoundaryRegion::ZMin,
        BoundaryRegion::ZMax,
    };
    for (const auto region : segmented_regions) {
        validate_surface_partition(problem.boundaries, region, problem.rotational_domain);
    }
}

} // namespace

bool PreparedFieldProblem::is_valid() const {
    if (!std::isfinite(numerics.tolerance) || numerics.tolerance <= 0.0
        || numerics.max_iterations <= 0 || !std::isfinite(numerics.relaxation)
        || numerics.relaxation <= 0.0 || numerics.relaxation >= 2.0)
        return false;
    if ((backend == FieldSolverBackendKind::FemTet
         || backend == FieldSolverBackendKind::RotationalSymmetricFem)
        && numerics.tolerance >= 1.0)
        return false;
    if (geometry == GeometryKind::RotationalSymmetric) {
        return rotational_domain.r_max_m > rotational_domain.r_min_m
               && rotational_domain.z_max_m > rotational_domain.z_min_m
               && rotational_domain.r_nodes >= 3
               && rotational_domain.z_nodes >= 3;
    }
    if (geometry == GeometryKind::ImportedMesh) {
        return !mesh_file.empty();
    }
    return true;
}

PreparedFieldProblem prepare_field_problem(const FieldSolverConfig& config) {
    if (!config.is_valid()) {
        throw std::invalid_argument("Invalid FieldSolverConfig");
    }

    PreparedFieldProblem problem;
    problem.backend = config.backend;
    problem.geometry = config.geometry.kind;
    problem.numerics = config.numerics;
    problem.fem_element_order = config.fem_element_order;

    // Backend-specific numerical domains are normalized here, before dispatch.
    if (config.geometry.kind == GeometryKind::RotationalSymmetric) {
        problem.rotational_domain = prepare_rotational_domain(config.geometry);
        problem.rotational_domain.r_nodes = config.numerics.r_nodes;
        problem.rotational_domain.z_nodes = config.numerics.z_nodes;
    }
    if (config.geometry.kind == GeometryKind::ImportedMesh) {
        problem.mesh_file = config.geometry.mesh_file.value_or("");
    }

    problem.rotational_embedded_electrodes.reserve(config.rotational_embedded_electrodes.size());
    for (const auto& electrode : config.rotational_embedded_electrodes) {
        problem.rotational_embedded_electrodes.push_back(PreparedRotationalEmbeddedElectrode{
            electrode.id,
            electrode.kind,
            electrode.r_min_m,
            electrode.r_max_m,
            electrode.z_min_m,
            electrode.z_max_m,
        });
    }
    validate_embedded_electrodes(problem);

    // Floating potential BCs are preserved in the prepared problem, but individual
    // backends may reject them until their numerical treatment is implemented.
    problem.boundaries.reserve(config.boundary_conditions.conditions.size());
    for (const auto& condition : config.boundary_conditions.conditions) {
        const auto region = parse_boundary_region(condition.target);
        const auto embedded_id = region == BoundaryRegion::Embedded
            ? embedded_id_from_target(condition.target)
            : std::string{};
        const auto mesh_physical_group = region == BoundaryRegion::MeshPhysicalGroup
            ? condition.target
            : std::string{};
        if (region == BoundaryRegion::Embedded) {
            if (!has_embedded_electrode(problem, embedded_id)) {
                throw std::invalid_argument("FieldSolver boundary references unknown embedded electrode");
            }
            if (condition.kind == BoundaryConditionKind::Neumann) {
                throw std::invalid_argument("Embedded FieldSolver electrodes do not support Neumann boundaries");
            }
        }
        if (region == BoundaryRegion::MeshPhysicalGroup
            && problem.geometry != GeometryKind::ImportedMesh) {
            throw std::invalid_argument("Unsupported fieldsolver boundary target: " + condition.target);
        }
        if (problem.geometry == GeometryKind::RotationalSymmetric
            && region == BoundaryRegion::RMin && problem.rotational_domain.r_min_m <= 0.0) {
            throw std::invalid_argument("The rotational symmetry axis cannot be used as an r_min boundary");
        }
        const bool z_segmented = condition.z_min_m.has_value() || condition.z_max_m.has_value();
        const bool r_segmented = condition.r_min_m.has_value() || condition.r_max_m.has_value();
        if (z_segmented && (!condition.z_min_m.has_value() || !condition.z_max_m.has_value())) {
            throw std::invalid_argument("FieldSolver axial segment requires both z_min_m and z_max_m");
        }
        if (r_segmented && (!condition.r_min_m.has_value() || !condition.r_max_m.has_value())) {
            throw std::invalid_argument("FieldSolver radial segment requires both r_min_m and r_max_m");
        }
        if (z_segmented && region != BoundaryRegion::RMin && region != BoundaryRegion::RMax) {
            throw std::invalid_argument("Only r_min/r_max boundaries support axial segmentation");
        }
        if (r_segmented && region != BoundaryRegion::ZMin && region != BoundaryRegion::ZMax) {
            throw std::invalid_argument("Only z_min/z_max boundaries support radial segmentation");
        }
        if (problem.geometry == GeometryKind::RotationalSymmetric && z_segmented
            && (*condition.z_min_m < problem.rotational_domain.z_min_m
                || *condition.z_max_m > problem.rotational_domain.z_max_m
                || *condition.z_max_m <= *condition.z_min_m)) {
            throw std::invalid_argument("FieldSolver axial segment lies outside the rotational domain");
        }
        if (problem.geometry == GeometryKind::RotationalSymmetric && r_segmented
            && (*condition.r_min_m < problem.rotational_domain.r_min_m
                || *condition.r_max_m > problem.rotational_domain.r_max_m
                || *condition.r_max_m <= *condition.r_min_m)) {
            throw std::invalid_argument("FieldSolver radial segment lies outside the rotational domain");
        }
        problem.boundaries.push_back(PreparedBoundaryCondition{
            region,
            condition.kind,
            condition.potential_V,
            condition.normal_dphi_dn_V_per_m,
            condition.floating_net_charge_C,
            condition.z_min_m,
            condition.z_max_m,
            condition.r_min_m,
            condition.r_max_m,
            embedded_id,
            mesh_physical_group,
            condition.mesh_physical_group_stable_id,
            condition.mesh_physical_group_dimension,
            condition.mesh_physical_group_tag,
            condition.mesh_physical_group_name,
        });
    }

    if (problem.geometry == GeometryKind::RotationalSymmetric) {
        validate_boundary_partitions(problem);
    }

    if (!problem.is_valid()) {
        throw std::invalid_argument("Prepared fieldsolver problem is invalid");
    }
    return problem;
}

PreparedFieldProblem prepare_space_charge_correction(const FieldSolverConfig& config) {
    // Validate the original problem before removing applied boundary amplitudes.
    // Reuse preparation as the single source of geometry and electrode identity.
    auto correction = prepare_field_problem(config);
    for (auto& boundary : correction.boundaries) {
        boundary.potential_V = 0.0;
        boundary.normal_dphi_dn_V_per_m = 0.0;
        boundary.floating_net_charge_C = 0.0;
    }
    return correction;
}

} // namespace ICARION::fieldsolver
