// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "SpaceChargeModelFactory.h"
#include "SpaceChargeDirectModel.h"
#include "SpaceChargeGridModel.h"
#ifndef ICARION_BUILD_CORE_ONLY
#include "SpaceChargeFemReactionModel.h"
#include "fieldsolver/config/FieldSolverConfigLoader.h"
#include "fieldsolver/config/FieldSolverConfigBridge.h"
#include "fieldsolver/io/FieldSolverProvenance.h"
#endif
#include "core/config/types/CylindricalGeometry.h"
#include <stdexcept>

namespace ICARION::physics {
SpaceChargeModelPtr SpaceChargeModelFactory::create(const config::FullConfig& config,
                                                    const config::DomainConfig& domain,
                                                    std::size_t ion_count) {
    if (!config.physics.enable_space_charge || ion_count == 0)
        return nullptr;
    const auto type = config.physics.space_charge_model_type;
    if (type == config::SpaceChargeModel::GPU || config.physics.enable_space_charge_gpu)
        throw std::runtime_error(
            "GPU space charge is experimental and not validated for the Runtime electrostatic "
            "boundary contract; select an explicit CPU model");
    if (type == config::SpaceChargeModel::Auto && ion_count >= DIRECT_THRESHOLD)
        throw std::runtime_error(
            "Space-charge auto cannot switch physical boundary models at 1000 ions; select direct "
            "(free space) or grid (homogeneous Dirichlet transport-domain walls) explicitly");
    if (type == config::SpaceChargeModel::FemReaction) {
#ifdef ICARION_BUILD_CORE_ONLY
        throw std::runtime_error("fem_reaction requires a full build; unavailable in core-only");
#else
        if (config.domains.size() != 1 ||
            (config.simulation.integrator != "RK4" && config.simulation.integrator != "RK45") ||
            domain.fields.field_array_terms.empty() || !domain.fields.legacy_field_array_file.empty())
            throw std::runtime_error("fem_reaction requires one domain, RK4/RK45 and explicit FieldArray terms");
        const auto public_config = fieldsolver::FieldSolverConfigLoader::load(
            config.physics.space_charge_fieldsolver_config);
        const auto inputs = fieldsolver::snapshot_fieldsolver_inputs(public_config);
        for (const auto& term : domain.fields.field_array_terms)
            fieldsolver::verify_fieldsolver_coupling(term.file, inputs);
        auto problem = fieldsolver::prepare_space_charge_correction(
            fieldsolver::make_internal_fieldsolver_problem_config(public_config));
        problem.numerics.tolerance = config.physics.space_charge_relative_tolerance;
        problem.numerics.max_iterations = config.physics.space_charge_max_iterations;
        return std::make_shared<SpaceChargeFemReactionModel>(problem);
#endif
    }
    if (type == config::SpaceChargeModel::Direct || type == config::SpaceChargeModel::Auto)
        return std::make_shared<SpaceChargeDirectModel>(DIRECT_SOFTENING_M);
    if (type != config::SpaceChargeModel::Grid)
        throw std::runtime_error("Unsupported space-charge model");
    if (!domain.fields.field_array_terms.empty() || !domain.fields.legacy_field_array_file.empty())
        throw std::runtime_error(
            "Grid space charge does not yet share FieldSolver electrode geometry: coupling to "
            "FieldArray inputs is unsupported; direct is an explicit free-space approximation "
            "without electrode response");
    if (domain.instrument == config::Instrument::Orbitrap)
        throw std::runtime_error("Grid space charge requires a validated electrode mask; the "
                                 "curved Orbitrap mask is not implemented");
    return std::make_shared<SpaceChargeGridModel>(
        domain, std::make_unique<config::CylindricalGeometry>(domain), GRID_PADDING_M,
        config.physics.space_charge_grid_nodes, config.physics.space_charge_relative_tolerance,
        config.physics.space_charge_max_iterations);
}
} // namespace ICARION::physics
