// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/io/fieldArrayLoader.h"
#include "fieldsolver/config/FieldSolverDefaults.h"

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace ICARION::fieldsolver {

enum class FieldSolverBackendKind { FemTet, RotationalSymmetricFD, RotationalSymmetricFem };

enum class GeometryKind { Box, Cylinder, RotationalSymmetric, ImportedMesh };

enum class BoundaryConditionKind { Dirichlet, Neumann, FloatingPotential };

struct SolverGridSpec {
    std::vector<double> x_m;
    std::vector<double> y_m;
    std::vector<double> z_m;

    bool is_valid() const {
        return x_m.size() >= 2 && y_m.size() >= 2 && z_m.size() >= 2;
    }
};

struct SolverNumerics {
    double tolerance = defaults::tolerance;
    int max_iterations = defaults::max_iterations;
    double relaxation = defaults::relaxation;
    int r_nodes = defaults::r_nodes;
    int z_nodes = defaults::z_nodes;
    std::string preconditioner = defaults::preconditioner;
    std::optional<std::size_t> maximum_dofs;
    std::optional<std::size_t> maximum_matrix_bytes;
};

struct GeometryDefinition {
    GeometryKind kind = GeometryKind::Box;
    std::optional<std::string> mesh_file;
    std::vector<double> origin_m;
    std::vector<double> size_m;

    bool is_valid() const {
        if (kind == GeometryKind::ImportedMesh) {
            return mesh_file.has_value() && !mesh_file->empty();
        }
        return !origin_m.empty() && !size_m.empty();
    }
};

struct BoundaryCondition {
    std::string target;
    BoundaryConditionKind kind = BoundaryConditionKind::Dirichlet;
    double potential_V = 0.0;
    double normal_dphi_dn_V_per_m = 0.0;
    double floating_net_charge_C = 0.0;
    std::string mesh_physical_group_stable_id;
    int mesh_physical_group_dimension = -1;
    int mesh_physical_group_tag = -1;
    std::string mesh_physical_group_name;
    std::optional<double> z_min_m;
    std::optional<double> z_max_m;
    std::optional<double> r_min_m;
    std::optional<double> r_max_m;

    BoundaryCondition() = default;
    BoundaryCondition(std::string target_value, BoundaryConditionKind kind_value,
                      double potential_value = 0.0, double normal_derivative_value = 0.0,
                      double floating_charge_value = 0.0,
                      std::optional<double> z_min_value = std::nullopt,
                      std::optional<double> z_max_value = std::nullopt,
                      std::optional<double> r_min_value = std::nullopt,
                      std::optional<double> r_max_value = std::nullopt)
        : target(std::move(target_value)), kind(kind_value), potential_V(potential_value),
          normal_dphi_dn_V_per_m(normal_derivative_value),
          floating_net_charge_C(floating_charge_value), z_min_m(z_min_value), z_max_m(z_max_value),
          r_min_m(r_min_value), r_max_m(r_max_value) {}
};

enum class RotationalEmbeddedPrimitiveKind { Cylinder, Ring, Disk };

struct RotationalEmbeddedElectrodeDefinition {
    std::string id;
    RotationalEmbeddedPrimitiveKind kind = RotationalEmbeddedPrimitiveKind::Ring;
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
};

struct BoundaryConditionSet {
    std::vector<BoundaryCondition> conditions;

    bool is_valid() const {
        for (const auto& condition : conditions) {
            if (condition.target.empty()) {
                return false;
            }
        }
        return true;
    }
};

struct FieldMapMetadata {
    std::string source_backend;
    std::string solver_algorithm;
    std::string solver_preconditioner;
    std::string solver_stopping_measure;
    std::optional<int> solver_converged;
    std::string units_coordinates = "m";
    std::string units_field = "V/m";
    std::string units_potential = "V";
    std::string geometry_kind;
    std::string source_mesh_file;
    std::optional<double> solver_tolerance;
    std::optional<int> solver_max_iterations;
    std::optional<double> solver_relaxation;
    std::optional<double> solver_mean_potential_update_V;
    std::optional<double> solver_maximum_pde_residual_V_per_m2;
    std::optional<int> fem_element_order;
    std::optional<int> geometric_element_order;
    std::string potential_basis;
    std::string field_source;
    std::optional<std::size_t> fem_vertex_dofs;
    std::optional<std::size_t> fem_edge_dofs;
    std::optional<std::size_t> fem_total_dofs;
    std::optional<std::size_t> fem_matrix_nonzeros;
    std::optional<int> solver_iterations;
    std::optional<double> solver_relative_residual;
    std::optional<double> solver_absolute_residual;
    std::optional<double> assembly_seconds;
    std::optional<double> solve_seconds;
    std::optional<double> peak_rss_mib;
    std::optional<double> estimated_matrix_storage_bytes;
};

struct RotationalSymmetricFieldMap {
    int nr = 0;
    int nz = 0;
    std::vector<double> r_m;
    std::vector<double> z_m;
    std::vector<double> potential_V;
    std::vector<double> electric_r_V_per_m;
    std::vector<double> electric_z_V_per_m;
    std::vector<std::uint8_t> valid_mask;

    bool is_valid() const {
        const auto expected_size = static_cast<std::size_t>(nr * nz);
        return nr >= 2 && nz >= 2 && r_m.size() == static_cast<std::size_t>(nr) &&
               z_m.size() == static_cast<std::size_t>(nz) && potential_V.size() == expected_size &&
               electric_r_V_per_m.size() == expected_size &&
               electric_z_V_per_m.size() == expected_size &&
               (valid_mask.empty() || valid_mask.size() == expected_size);
    }
};

struct FieldSolution {
    FieldArray field;
    FieldMapMetadata metadata;
    std::optional<RotationalSymmetricFieldMap> rotational_symmetric_field;

    bool is_valid() const {
        return field.is_valid();
    }
};

struct FieldSolverConfig {
    FieldSolverBackendKind backend = FieldSolverBackendKind::FemTet;
    GeometryDefinition geometry;
    std::vector<RotationalEmbeddedElectrodeDefinition> rotational_embedded_electrodes;
    BoundaryConditionSet boundary_conditions;
    SolverGridSpec output_grid;
    SolverNumerics numerics;
    int fem_element_order = 1;
    std::string output_path;

    bool is_valid() const {
        return geometry.is_valid() && boundary_conditions.is_valid() && numerics.tolerance > 0.0 &&
               numerics.max_iterations > 0 && numerics.relaxation > 0.0 && numerics.r_nodes >= 3 &&
               numerics.z_nodes >= 3 && (fem_element_order == 1 || fem_element_order == 2);
    }
};

} // namespace ICARION::fieldsolver
