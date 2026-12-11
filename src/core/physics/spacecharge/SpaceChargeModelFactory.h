// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <memory>
#include "core/config/types/FullConfig.h"
#include "core/physics/spacecharge/ISpaceChargeModel.h"

namespace ICARION::physics {

/**
 * @brief Factory for creating per-domain space-charge models (Direct/Grid/GPU).
 *
 * Direct: global free space. Grid: homogeneous Dirichlet transport-domain walls.
 * Auto only chooses direct below DIRECT_THRESHOLD; otherwise explicit physical
 * model selection is required. Unsupported electrode/GPU coupling is rejected.
 */
class SpaceChargeModelFactory {
public:
    static constexpr std::size_t DIRECT_THRESHOLD = 1000;
    static constexpr std::size_t GRID_THRESHOLD =
        DIRECT_THRESHOLD; // Compatibility alias, not an auto-selection rule.
    static constexpr int GRID_TARGET_RESOLUTION = space_charge_defaults::grid_nodes;
    static constexpr double GRID_PADDING_M = 0.0;
    static constexpr double DIRECT_SOFTENING_M = space_charge_defaults::direct_softening_m;

    /**
     * @param config Full configuration (for global flags).
     * @param domain Domain config owning the model.
     * @param ion_count Total ensemble size (including not-yet-born particles).
     * @return SpaceChargeModelPtr (nullptr only when space charge is disabled or model creation fails).
     */
    static SpaceChargeModelPtr create(const config::FullConfig& config,
                                      const config::DomainConfig& domain,
                                      std::size_t ion_count);
};

} // namespace ICARION::physics
