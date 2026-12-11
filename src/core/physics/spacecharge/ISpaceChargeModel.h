// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <cstddef>
#include <memory>
#include <string>
#include <stdexcept>
#include "core/physics/spacecharge/SpaceChargeEnergy.h"

#include "core/types/IonEnsemble.h"
#include "core/types/Vec3.h"

namespace ICARION::physics {

/**
 * @brief Strategy interface for space-charge solvers/models.
 *
 * Implementations encapsulate how charge deposition / Poisson solve / GPU kernels are run.
 * SimulationEngine calls `update_fields()` for each synchronized RK stage and then
 * samples per-ion electric fields via `sample_electric_field()`.
 */
class ISpaceChargeModel {
public:
    virtual ~ISpaceChargeModel() = default;

    /**
     * @brief Update internal field state based on current ion ensemble.
     *
     * @param ions Whole SoA ensemble. Models retain indices; active/born sources only.
     * @param time_s Current simulation time in seconds (for adaptive tolerances etc.).
     */
    virtual void update_fields(const core::IonEnsemble& ions, double time_s) = 0;

    /**
     * @brief Sample electric field for ion @p ion_idx (SoA index).
     *
     * @param ion_idx Index inside the provided IonEnsemble.
     * @return Electric field vector [V/m].
     */
    virtual core::Vec3 sample_electric_field(std::size_t ion_idx) const = 0;

    /**
     * @brief Model identifier (for logging / diagnostics).
     */
    virtual std::string name() const = 0;
    virtual bool supports_energy_diagnostics() const { return false; }
    // Recompute from the supplied accepted state, never stale RK stage caches.
    virtual SpaceChargeEnergy evaluate_energy(const core::IonEnsemble&) {
        throw std::logic_error("Energy diagnostics unsupported by this SC model");
    }
};

using SpaceChargeModelPtr = std::shared_ptr<ISpaceChargeModel>;

} // namespace ICARION::physics
