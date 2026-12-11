// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/config/FieldSolverDefaults.h"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace ICARION::fieldsolver {

enum class PublicFieldSolverBackend { RotationalSymmetricFD, FemTet, RotationalSymmetricFem };

enum class PublicGeometrySource { Inline, File };

enum class PublicGeometryType { RotationalSymmetric, ImportedMesh };

enum class PublicBoundaryType { Dirichlet, Neumann, FloatingPotential };

enum class PublicOutputKind { CartesianFieldArray, RotationalSymmetricRZ, NativeTet };

enum class PublicFloatingConstraintKind { NetChargeC };

enum class PublicRotationalBoundarySurface { RMin, RMax, ZMin, ZMax };

enum class PublicRotationalPrimitiveKind { Cylinder, Ring, Disk };

struct PublicRotationalDomain {
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
};

struct PublicRotationalBoundarySegment {
    PublicRotationalBoundarySurface surface = PublicRotationalBoundarySurface::RMax;
    std::optional<double> z_min_m;
    std::optional<double> z_max_m;
    std::optional<double> r_min_m;
    std::optional<double> r_max_m;
};

struct PublicElectrode {
    std::string id;
    std::string region;
    std::optional<PublicRotationalBoundarySegment> rotational_segment;
    std::string kind;
    std::string file;
    std::string physical_group;
    std::string physical_group_stable_id;
    int physical_group_dimension = -1;
    int physical_group_tag = -1;
    std::string physical_group_name;
};

struct PublicRotationalEmbeddedElectrode {
    std::string id;
    PublicRotationalPrimitiveKind kind = PublicRotationalPrimitiveKind::Ring;
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
};

struct PublicBoundaryGroup {
    std::string id;
    std::vector<std::string> members;
};

struct PublicFieldSolverGeometry {
    PublicGeometrySource source = PublicGeometrySource::Inline;
    PublicGeometryType type = PublicGeometryType::RotationalSymmetric;
    std::string source_path;
    std::optional<PublicRotationalDomain> rotational_domain;
    std::string mesh_file;
    std::vector<PublicElectrode> electrodes;
    std::vector<PublicRotationalEmbeddedElectrode> embedded_electrodes;
    std::vector<PublicBoundaryGroup> boundary_groups;
};

struct PublicFloatingConstraint {
    PublicFloatingConstraintKind kind = PublicFloatingConstraintKind::NetChargeC;
    double value = 0.0;
};

struct PublicBoundaryCondition {
    std::string target;
    PublicBoundaryType type = PublicBoundaryType::Dirichlet;
    double potential_V = 0.0;
    double normal_dphi_dn_V_per_m = 0.0;
    std::optional<PublicFloatingConstraint> floating_constraint;
};

struct PublicOutputGrid {
    std::vector<double> x_m;
    std::vector<double> y_m;
    std::vector<double> z_m;

    double x_min_m = 0.0;
    double x_max_m = 0.0;
    int nx = 0;
    double y_min_m = 0.0;
    double y_max_m = 0.0;
    int ny = 0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
    int nz = 0;

    bool has_explicit_axes() const {
        return !x_m.empty() || !y_m.empty() || !z_m.empty();
    }
};

struct PublicFieldSolverOutput {
    std::string id;
    PublicOutputKind kind = PublicOutputKind::CartesianFieldArray;
    std::string path;
    std::optional<PublicOutputGrid> grid;
    std::string geometry_contract_json;
};

struct PublicFieldSolverNumerics {
    double tolerance = defaults::tolerance;
    int max_iterations = defaults::max_iterations;
    double relaxation = defaults::relaxation;
    int r_nodes = defaults::r_nodes;
    int z_nodes = defaults::z_nodes;
    std::string preconditioner = defaults::preconditioner;
    std::optional<std::size_t> maximum_dofs;
    std::optional<std::size_t> maximum_matrix_bytes;
};

struct PublicFieldSolverConfig {
    std::string source_config_path;
    std::string source_config_json;
    PublicFieldSolverBackend backend = PublicFieldSolverBackend::RotationalSymmetricFD;
    PublicFieldSolverGeometry geometry;
    std::vector<PublicBoundaryCondition> boundaries;
    std::vector<PublicFieldSolverOutput> outputs;
    PublicFieldSolverNumerics numerics;
    int element_order = 1;
};

} // namespace ICARION::fieldsolver
