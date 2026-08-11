// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file HSSCollisionHandler.h
 * @brief Hard-Sphere Stochastic (HSS) collision handler
 * 
 * Implements isotropic hard-sphere scattering with random deflection angle.
 * Uses effective collision cross-section (single sphere approximation).
 * Faster than GR-HSS but does not resolve non-spherical geometry.
 * 
 * **Physics:**
 * - Isotropic scattering (random deflection angle in COM frame)
 * - Uses stored effective CCS (ion.CCS_m2)
 * - Conserves momentum and energy
 * 
 * **SSOT Design:**
 * - Reads gas properties directly from `EnvironmentConfig`
 * - No parameter copies or intermediate structs
 * 
 * @date 2025-11-21
 * @version 1.0
 */

#pragma once

#include "ICollisionHandler.h"
#include "core/config/types/SpeciesConfig.h"
#include <memory>
#include <mutex>
#include <unordered_map>
#include <unordered_set>

namespace ICARION::physics {

struct HSSCollisionStatsState;

/**
 * @brief HSS (Hard-Sphere Stochastic) collision handler
 * 
 * Implements simple isotropic hard-sphere scattering model.
 * Uses effective collision cross-section without molecular geometry.
 * 
 * Recommended when geometry is unavailable; geometry-resolved scattering requires GR-HSS.
 * 
 * **SSOT Pattern:**
 * ```cpp
 * // Correct: No parameters needed
 * HSSCollisionHandler handler;
 * 
 * // Handler reads from EnvironmentConfig directly
 * config::EnvironmentConfig env;
 * env.temperature_K = 300.0;
 * handler.handle_collision(ion, dt, rng, env);  // SSOT!
 * ```
 * 
 * @see GrHssCollisionHandler for structure-resolved model
 * @see DampingForce for deterministic collision models
 */
class HSSCollisionHandler : public ICollisionHandler {
public:
    /**
     * @brief Construct HSS handler
     * @param enable_logging Enable debug logging (CSV output)
     */
    explicit HSSCollisionHandler(bool enable_logging = false,
                                 const config::SpeciesDatabase* species_db = nullptr);
    
    /**
     * @brief Handle HSS collision for single timestep (SoA)
     * 
     * **Algorithm:**
     * 1. Compute collision probability from mean free path (using ion.CCS_m2)
     * 2. If collision occurs:
     *    - Sample neutral velocity from Maxwell-Boltzmann distribution
     *    - Transform to center-of-mass frame
     *    - Apply random isotropic deflection
     *    - Transform back to lab frame
     * 
     * **SSOT:** Reads gas properties directly from `env`:
     * - env.temperature_K → thermal velocity
     * - env.particle_density_m_3 → collision frequency
     * - env.neutral_mass_kg → reduced mass
     * - env.gas_velocity_m_s → bulk flow
     * 
     * @param[in,out] ion Ion state (velocity modified if collision occurs)
     * @param[in] dt Timestep [s]
     * @param[in,out] rng Random number generator
     * @param[in] env Environment configuration (SSOT!)
     * 
     * @return true if collision occurred, false otherwise
     */
    bool handle_collision(
        core::IonCollisionData& view,
        double dt,
        PhysicsRng& rng,
        const config::EnvironmentConfig& env,
        CollisionEventDiagnostics* diagnostics = nullptr
    ) override;
    
    std::string name() const override { return "HSS"; }
    
    CollisionStats get_stats() const override;
    void reset_stats() override;
    const std::unordered_map<std::string, size_t>& collisions_by_species() const;
    
private:
    /**
     * @brief Derive CCS for target gas from reference gas (HSS formula)
     * 
     * Same legacy gas-scaling algorithm as the historical CCS precompute tool.
     * 
     * @param sigma_ref_m2 Reference CCS [m²]
     * @param gas_ref Reference gas name (e.g., "He")
     * @param gas_target Target gas name (e.g., "N2")
     * @return Derived CCS [m²] or 0.0 if derivation not possible
     */
    double derive_ccs_for_target_gas(
        double sigma_ref_m2,
        const std::string& gas_ref,
        const std::string& gas_target
    ) const;
    void record_collision(const std::string* gas_species = nullptr) const;
    bool mark_warning_once(const std::string& key) const;

    bool enable_logging_;
    const config::SpeciesDatabase* species_db_;
    std::shared_ptr<HSSCollisionStatsState> stats_state_;
    mutable std::mutex warning_mutex_;
    mutable std::unordered_set<std::string> warned_missing_sigma_;
};

} // namespace ICARION::physics
