// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/core/FieldSolverTypes.h"

#include <vector>

namespace ICARION::fieldsolver {

enum class BoundaryRegion {
    RMin,
    RMax,
    ZMin,
    ZMax,
    Embedded,
    MeshPhysicalGroup,
    OuterBox
};

struct PreparedBoundaryCondition {
    BoundaryRegion region = BoundaryRegion::OuterBox;
    BoundaryConditionKind kind = BoundaryConditionKind::Dirichlet;
    double potential_V = 0.0;
    double normal_dphi_dn_V_per_m = 0.0;
    double floating_net_charge_C = 0.0;
    std::optional<double> z_min_m;
    std::optional<double> z_max_m;
    std::optional<double> r_min_m;
    std::optional<double> r_max_m;
    std::string embedded_id;
    std::string mesh_physical_group;
    std::string mesh_physical_group_stable_id;
    int mesh_physical_group_dimension = -1;
    int mesh_physical_group_tag = -1;
    std::string mesh_physical_group_name;
};

struct RotationalSymmetricDomain {
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
    int r_nodes = defaults::r_nodes;
    int z_nodes = defaults::z_nodes;
};

struct PreparedRotationalEmbeddedElectrode {
    std::string id;
    RotationalEmbeddedPrimitiveKind kind = RotationalEmbeddedPrimitiveKind::Ring;
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
};

struct PreparedFieldProblem {
    FieldSolverBackendKind backend = FieldSolverBackendKind::FemTet;
    GeometryKind geometry = GeometryKind::Box;
    RotationalSymmetricDomain rotational_domain;
    std::string mesh_file;
    SolverNumerics numerics;
    int fem_element_order = 1;
    std::vector<PreparedBoundaryCondition> boundaries;
    std::vector<PreparedRotationalEmbeddedElectrode> rotational_embedded_electrodes;

    bool is_valid() const;
};

PreparedFieldProblem prepare_field_problem(const FieldSolverConfig& config);

// Linear electrostatic correction with unchanged externally imposed boundary data.
// Floating conductors retain their kind and have zero incremental net charge;
// they must not be converted to grounded conductors. Particle sources are supplied
// separately by the coupling layer. This does not enable Runtime mesh coupling.
PreparedFieldProblem prepare_space_charge_correction(const FieldSolverConfig& config);

} // namespace ICARION::fieldsolver
