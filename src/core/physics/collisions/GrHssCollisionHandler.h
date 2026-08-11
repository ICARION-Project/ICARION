// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file GrHssCollisionHandler.h
 * @brief Geometry-resolved single-contact hard-sphere scattering handler
 * 
 * Implements structure-resolved hard-sphere scattering using atom-centered spheres.
 * The strict runtime requires resolved ion and neutral geometries and never
 * falls back to an effective CCS, Lennard-Jones radius, or HSS scattering.
 * 
 * **Physics:**
 * - Samples impact parameter and molecular orientation randomly
 * - Detects collision with first atom encountered along trajectory
 * - Applies elastic hard-sphere momentum transfer in center-of-mass frame
 * - Conserves momentum and energy
 * 
 * Ion and neutral site radii are resolved from one vdW parameter set before
 * construction. The older geometry-map constructor below is retained only for
 * source compatibility and tests of legacy v1.x input handling.
 * 
 * @date 2025-11-21
 * @version 1.0
 */

#pragma once

#include "ICollisionHandler.h"
#include "core/types/IonState.h"
#include "core/types/Vec3.h"
#include "core/config/types/SpeciesConfig.h"
#include "LegacyEhssSamples.h"
#include "LegacyEhssOfflineSampleSet.h"
#include "GrHssPrecompute.h"
#include "GrHssVdwParameterSet.h"
#include "RigidSiteGeometry.h"
#include <memory>
#include <vector>
#include <mutex>
#include <unordered_map>
#include <utility>
#include <unordered_set>

namespace ICARION::physics {

struct GrHssCollisionStatsState;

/**
 * @brief Geometry data: atom centers and radii for a molecular species
 * 
 * First element: atom positions [m] in molecule frame
 * Second element: atomic radii [m] for hard-sphere collision detection
 */
using GeometryData = std::pair<std::vector<Vec3>, std::vector<double>>;

/**
 * @brief Map of species ID to molecular geometry
 * 
 * Key: Species identifier (e.g., "H3O+", "N2")
 * Value: Geometry data (atom centers, radii)
 */
using GeometryMap = std::unordered_map<std::string, GeometryData>;

struct GrHssRuntimeData {
    GrHssVdwParameterSet vdw_parameters;
    RigidSiteGeometryMap ion_geometries;
    RigidSiteGeometryMap neutral_geometries;
    std::unordered_map<std::string, GrHssPrecompute> offline_precomputes;
    std::unordered_map<std::string, std::string> offline_precompute_filenames;
    std::unordered_set<std::string> precompute_required_species;
    bool cuda_requested = false;
};

/**
 * @brief Geometry-resolved single-contact hard-sphere scattering handler
 * 
 * Implements structure-resolved collision model using atom-centered hard spheres.
 * Provides accurate collision cross-sections for complex molecular geometries.
 * 
 * Recommended when geometry is available and accurate scattering is needed; slower than
 * HSS due to per-atom checks.
 * 
 * Strict version 2 GR-HSS precomputes are accepted only after full geometry,
 * vdW-set, contact-rule, and checksum validation. Legacy v1.x sample handling
 * exists solely behind the explicitly marked compatibility constructor.
 *
 * @see HSSCollisionHandler for faster isotropic model
 * @see DampingForce for deterministic collision models
 */
class GrHssCollisionHandler : public ICollisionHandler {
public:
    /**
     * @brief Construct the legacy v1.x compatibility handler
     * 
     * @param geometry_map Map of species → (atom_centers, atom_radii) [COPIED to handler]
     * @param enable_logging Enable debug logging (writes CSV file with collision details)
     * 
     * @throws std::invalid_argument if geometry_map is empty
     */
    explicit GrHssCollisionHandler(
        GeometryMap geometry_map,
        bool enable_logging = false,
        const config::SpeciesDatabase* species_db = nullptr
    );

    /** Construct the strict GR-HSS runtime handler. */
    explicit GrHssCollisionHandler(
        GrHssRuntimeData runtime_data,
        bool enable_logging = false
    );
    
    /**
     * @brief Handle GR-HSS collision for single timestep (SoA)
     */
    bool handle_collision(
        core::IonCollisionData& view,
        double dt,
        PhysicsRng& rng,
        const config::EnvironmentConfig& env,
        CollisionEventDiagnostics* diagnostics = nullptr
    ) override;
    
    std::string name() const override { return "GR-HSS"; }
    std::optional<CollisionProvenance> provenance() const override;
    
    CollisionStats get_stats() const override;
    void reset_stats() override;
    
private:
    const GeometryMap geometry_map_;  ///< Copy of geometry map (owned by handler)
    bool enable_logging_;
    const config::SpeciesDatabase* species_db_ = nullptr;
    std::shared_ptr<GrHssCollisionStatsState> stats_state_;
    mutable std::mutex warning_mutex_;
    mutable std::unordered_set<std::string> warned_missing_sigma_;
    std::unordered_map<std::string, LegacyEhssOrientationSamples> orientation_samples_;
    std::unordered_map<std::string, LegacyEhssOfflineSampleSet> offline_samples_;
    mutable std::unordered_set<std::string> warned_offline_gas_;
    mutable std::unordered_set<std::string> logged_offline_use_;
    std::unique_ptr<GrHssRuntimeData> gr_hss_runtime_;
    mutable std::unordered_map<std::string, double> gr_hss_ccs_cache_;
    mutable std::mutex gr_hss_ccs_mutex_;

    bool handle_strict_gr_hss_collision(
        core::IonCollisionData& view,
        double dt,
        PhysicsRng& rng,
        const config::EnvironmentConfig& env,
        CollisionEventDiagnostics* diagnostics
    );
    double compute_gr_hss_ccs(
        const RigidSiteGeometry& ion,
        const RigidSiteGeometry& neutral
    ) const;
    
    /**
     * @brief Compute effective collision cross-section from geometry
     * 
     * @param ion Ion state (contains species_id)
     * @param neutral_radius Neutral molecule radius [m] (from env.neutral_radius_m)
     * 
     * @return Effective CCS [m²]
     * 
     * Tries to find geometry for species. If found, computes CCS from atom-centered
     * spheres. Otherwise falls back to ion.CCS_m2 (stored effective cross-section).
     */
    double compute_effective_ccs(
        const IonState& ion,
        double neutral_radius,
        const std::string& gas_id = ""
    ) const;
    
    /**
     * @brief Derive CCS for target gas from reference gas (HSS formula)
     * 
     * Uses hard-sphere approximation to extrapolate CCS from a known reference:
     * 1. Extract ion radius from reference CCS: r_ion = sqrt(σ_ref/π) - r_ref
     * 2. Compute CCS for target gas: σ_target = π(r_ion + r_target)²
     * 
     * This is the same formula used by tools/ccs_precompute.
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

    void record_collision() const;
    bool mark_warning_once(std::unordered_set<std::string>& set, const std::string& key) const;
};

} // namespace ICARION::physics
