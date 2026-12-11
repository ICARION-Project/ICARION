// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#ifndef ICARION_CONFIG_PHYSICS_CONFIG_H
#define ICARION_CONFIG_PHYSICS_CONFIG_H

#include "../validation/ValidationResult.h"
#include "PhysicsEnums.h"
#include "core/physics/collisions/GrHssVdwParameterSet.h"
#include "core/physics/spacecharge/SpaceChargeDefaults.h"
#include <cmath>
#include <stdexcept>
#include <string>

namespace ICARION::config {

/**
 * @brief Global physics settings
 * 
 * Physics options that apply across all domains.
 * Replaces GlobalParams (physics-related parts only).
 */
struct PhysicsConfig {
    // === Collision model ===
    CollisionModel collision_model = CollisionModel::NoCollisions;
    std::string collision_model_input_token;
    bool collision_model_used_legacy_alias = false;
    
    // === Feature flags ===
    bool enable_reactions = false;
    bool enable_space_charge = false;
    bool enable_space_charge_gpu = false;
    SpaceChargeModel space_charge_model_type = SpaceChargeModel::Auto; ///< Canonical. Parsed from JSON "space_charge_model".
    std::string space_charge_model = "auto"; ///< Compatibility mirror — do not dispatch on this.
    int space_charge_grid_nodes = physics::space_charge_defaults::grid_nodes;
    double space_charge_relative_tolerance = physics::space_charge_defaults::relative_tolerance;
    int space_charge_max_iterations = physics::space_charge_defaults::max_iterations;
    std::string space_charge_fieldsolver_config;

    // === Stochastic collision event handling ===
    bool collision_multi_event_mode = false;   ///< If true, enable multi-collision approximation via micro-subcycling inside each dt.
    int collision_max_events_per_step = 16;    ///< Legacy name: minimum micro-subcycles per dt when collision_multi_event_mode is enabled.
    int collision_subcycles_per_step = 1;      ///< If >1, split each collision application into equal micro-steps (recompute rates each micro-step)

    // === GR-HSS parameterization (resolved later with active geometries) ===
    physics::GrHssVdwParameterSetSpec gr_hss_vdw_parameter_set;
    std::string gr_hss_neutral_geometries_file;

    // === InteractionPotentialModel model controls ===
    // --- Orientation mode (SSOT: ipm_orientation_mode_type) ---
    IPMOrientationMode ipm_orientation_mode_type = IPMOrientationMode::Random; ///< Canonical. Parsed from JSON "ipm_orientation_mode".
    std::string ipm_orientation_mode = "random"; ///< Compatibility mirror — do not dispatch on this.
    int ipm_fixed_orientation_index = 0;           ///< Fixed orientation index used when mode=fixed (>=0)
    std::string ipm_vrel_log_prefix = "";          ///< If non-empty, enable InteractionPotentialModel v_rel histogram logging and write to this file/prefix
    std::string ipm_momentum_log_prefix = "";      ///< If non-empty, enable InteractionPotentialModel momentum diagnostic logging and write to this file/prefix
    
    // === Thermalization ===
    bool enable_ou_thermalization = false;
    bool force_ou_for_stochastic = false;
    
    /**
     * @brief Validate physics configuration
     */
    ValidationResult validate_space_charge() const {
        ValidationResult result;
        if (space_charge_grid_nodes < 8)
            result.add_error("space_charge_grid_nodes must be >= 8");
        if (!std::isfinite(space_charge_relative_tolerance) ||
            space_charge_relative_tolerance <= 0 || space_charge_relative_tolerance >= 1)
            result.add_error("space_charge_relative_tolerance must be in (0,1)");
        if (space_charge_max_iterations < 1)
            result.add_error("space_charge_max_iterations must be >= 1");
        if (enable_space_charge && space_charge_model_type == SpaceChargeModel::FemReaction &&
            space_charge_fieldsolver_config.empty())
            result.add_error("fem_reaction requires space_charge_fieldsolver_config");
        if (!space_charge_fieldsolver_config.empty() &&
            space_charge_model_type != SpaceChargeModel::FemReaction)
            result.add_error("space_charge_fieldsolver_config requires fem_reaction");
        if (enable_space_charge &&
            (enable_space_charge_gpu || space_charge_model_type == SpaceChargeModel::GPU))
            result.add_error("GPU space charge is experimental and unavailable in the validated "
                             "Runtime; select a CPU model");
        return result;
    }

    ValidationResult validate() const {
        ValidationResult result;
        result.merge(validate_space_charge());
        if (collision_model == CollisionModel::HSD || collision_model == CollisionModel::Langevin) {
            result.add_error("HSD/Langevin relaxation law and production damping are not established; "
                             "these collision models are unsupported, with or without OU.");
        }

        // OU thermalization with stochastic models is incompatible
        if (enable_ou_thermalization && 
            (collision_model == CollisionModel::HSS || 
             collision_model == CollisionModel::GRHSS || collision_model == CollisionModel::InteractionPotentialModel)) {
            result.add_error("enable_ou_thermalization cannot be true when using stochastic collision models (HSS, GR-HSS or InteractionPotentialModel). "
                           "Production OU is supported only with mobility-based Friction.");
        }
        if (enable_ou_thermalization && collision_model != CollisionModel::Friction &&
            collision_model != CollisionModel::HSS && collision_model != CollisionModel::GRHSS &&
            collision_model != CollisionModel::InteractionPotentialModel) {
            result.add_error("OU requires Friction; HSD/Langevin relaxation laws are unestablished "
                             "and NoCollisions does not define OU thermalization.");
        }
        
        if (force_ou_for_stochastic && 
            (collision_model == CollisionModel::HSS || 
             collision_model == CollisionModel::GRHSS || collision_model == CollisionModel::InteractionPotentialModel)) {
            result.add_error("force_ou_for_stochastic cannot be true when using stochastic collision models (HSS, GR-HSS or InteractionPotentialModel)");
        }

        if (collision_model == CollisionModel::InteractionPotentialModel) {
            if (ipm_orientation_mode_type == IPMOrientationMode::Fixed &&
                ipm_fixed_orientation_index < 0) {
                result.add_error("ipm_fixed_orientation_index must be >= 0");
            }
        }

        if (collision_max_events_per_step < 1) {
            result.add_error("collision_max_events_per_step must be >= 1");
        }

        if (collision_subcycles_per_step < 1) {
            result.add_error("collision_subcycles_per_step must be >= 1");
        }
        return result;
    }
};

} // namespace ICARION::config

#endif // ICARION_CONFIG_PHYSICS_CONFIG_H
