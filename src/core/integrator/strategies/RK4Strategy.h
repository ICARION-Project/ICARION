// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include <optional>

#include "IIntegrationStrategy.h"
#include <functional>
#include <vector>

namespace ICARION {
namespace integrator {

/**
 * @brief 4th-order Runge-Kutta integration strategy
 * 
 * Standard RK4 method for solving ODEs: dy/dt = f(t, y)
 * 
 * **Use Cases:**
 * - General-purpose integration (most common choice)
 * - Smooth, deterministic forces
 * - Fixed timestep requirements
 * 
 * **Not Recommended For:**
 * - Stiff systems (use implicit methods)
 * - Highly oscillatory systems (use symplectic methods like Boris)
 * - Adaptive timestep requirements (use RK45Strategy)
 * 
 * **Performance:**
 * - 4 force evaluations per step
 * - ~2x slower than Euler, ~2x faster than RK45
 * - Memory: O(1) per ion (no state history)
 * 
 * **SSOT Compliance:**
 * - Uses ForceRegistry (not compute_accelerations())
 * - Uses DomainConfig (not GlobalParams)
 * - Zero-copy references
 */
class RK4Strategy : public IIntegrationStrategy {
public:
    using StageRefreshCallback = std::function<void(double stage_time_s)>;

    /**
     * @brief Constructor
     * 
     * No configuration needed for fixed-timestep RK4.
     */
    RK4Strategy() = default;
    
    /**
     * @brief RK4 integration using SoA layout
     * 
     * Direct array access for cache efficiency.
     * No IonState construction overhead.
     */
    void step(
        core::IonEnsemble& ensemble,
        size_t ion_idx,
        double t,
        double dt,
        const physics::ForceRegistry& force_registry
    ) override;

    // A rejected trial never samples a force outside the supplied support and
    // never changes the ensemble. Boundary policy remains with the caller.
    bool step_checked(core::IonEnsemble& ensemble, size_t ion_idx, double t, double dt,
                      const physics::ForceRegistry& registry,
                      const std::function<bool(const Vec3&)>& supported,
                      const std::function<bool(const Vec3&, const Vec3&)>& segment_supported = {},
                      std::optional<double> exact_interval_end = {},
                      const std::function<void(const Vec3&)>& validate_endpoint = {});

    bool supports_batch() const override { return true; }

    bool step_batch(
        core::IonEnsemble& ensemble,
        double t,
        double dt,
        const std::vector<std::shared_ptr<physics::ForceRegistry>>& registries,
        const std::vector<int>& domain_indices
    ) override;

    bool step_batch_with_stage_refresh(
        core::IonEnsemble& ensemble,
        double t,
        double dt,
        const std::vector<std::shared_ptr<physics::ForceRegistry>>& registries,
        const std::vector<int>& domain_indices,
        const StageRefreshCallback& stage_refresh
    );

    void set_parallel_enabled(bool enabled) override { parallel_enabled_ = enabled; }
    
    std::string name() const override { return "RK4"; }
    bool is_adaptive() const override { return false; }

private:
    void ensure_scratch_size(size_t n);

    bool parallel_enabled_ = false;

    // Persistent scratch buffers to avoid per-step large allocations.
    std::vector<double> base_px_;
    std::vector<double> base_py_;
    std::vector<double> base_pz_;
    std::vector<double> base_vx_;
    std::vector<double> base_vy_;
    std::vector<double> base_vz_;

    std::vector<Vec3> k1_v_;
    std::vector<Vec3> k2_v_;
    std::vector<Vec3> k3_v_;
    std::vector<Vec3> k4_v_;
    std::vector<Vec3> k1_a_;
    std::vector<Vec3> k2_a_;
    std::vector<Vec3> k3_a_;
    std::vector<Vec3> k4_a_;
};

} // namespace integrator
} // namespace ICARION
