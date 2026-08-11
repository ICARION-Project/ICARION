// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file EHSSCollisionHandler.h
 * @brief GR-HSS collision handler (legacy EHSS class filename/API)
 * 
 * Implements structure-resolved hard-sphere scattering using atom-centered spheres.
 * Uses molecular geometry (atom positions and radii) for collision detection; falls back
 * to CCS if geometry is missing.
 * 
 * **Physics:**
 * - Samples impact parameter and molecular orientation randomly
 * - Detects collision with first atom encountered along trajectory
 * - Applies elastic hard-sphere momentum transfer in center-of-mass frame
 * - Conserves momentum and energy
 * 
 * **SSOT Design:**
 * - Reads gas properties directly from `EnvironmentConfig` (temperature, pressure, etc.)
 * - Stores reference to geometry map (no copies!)
 * - No intermediate parameter structs
 * 
 * @date 2025-11-21
 * @version 1.0
 */

#pragma once

#include "ICollisionHandler.h"
#include "core/types/IonState.h"
#include "core/types/Vec3.h"
#include "core/config/types/SpeciesConfig.h"
#include "EHSSSamples.h"
#include "EHSSOfflineSampleSet.h"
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

struct EHSSCollisionStatsState;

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
 * **SSOT Pattern:**
 * ```cpp
 * // Correct: Store reference to geometry map
 * GeometryMap geometry;
 * geometry["H3O+"] = load_geometry("h3o+.xyz");
 * EHSSCollisionHandler handler(geometry);
 * 
 * // Handler reads from EnvironmentConfig directly
 * config::EnvironmentConfig env;
 * env.temperature_K = 300.0;
 * handler.handle_collision(ion, dt, rng, env);  // SSOT!
 * ```
 * 
 * **Offline Collision Samples (single-gas mode only):**
 * When `SpeciesProperties::ehss_offline_samples_file` is configured, the handler loads
 * pre-computed orientation-averaged cross-sections (σ_eff) and scattering cosine samples
 * (μ) and uses them instead of the full atom-sphere ray-cast.  This path is **only active
 * in single-gas environments** (`EnvironmentConfig::gas_mixture` empty); gas-mixture
 * environments fall back to the geometry-based EHSS model automatically and emit a
 * one-time warning if the offline file is tagged for a different gas.
 *
 * @see HSSCollisionHandler for faster isotropic model
 * @see DampingForce for deterministic collision models
 */
class EHSSCollisionHandler : public ICollisionHandler {
public:
    /**
     * @brief Construct GR-HSS handler
     * 
     * @param geometry_map Map of species → (atom_centers, atom_radii) [COPIED to handler]
     * @param enable_logging Enable debug logging (writes CSV file with collision details)
     * 
     * @throws std::invalid_argument if geometry_map is empty
     */
    explicit EHSSCollisionHandler(
        GeometryMap geometry_map,
        bool enable_logging = false,
        const config::SpeciesDatabase* species_db = nullptr
    );

    explicit EHSSCollisionHandler(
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
    std::shared_ptr<EHSSCollisionStatsState> stats_state_;
    mutable std::mutex warning_mutex_;
    mutable std::unordered_set<std::string> warned_missing_sigma_;
    std::unordered_map<std::string, EHSSOrientationSamples> orientation_samples_;
    std::unordered_map<std::string, EHSSOfflineSampleSet> offline_samples_;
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
