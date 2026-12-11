// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include <algorithm>

namespace ICARION::physics::space_charge_defaults {
inline constexpr int grid_nodes = 64;
inline constexpr double relative_tolerance = 1e-8;
inline constexpr int max_iterations = 5000;
// Fixed v1.2 regularized free-space pair model (SI); not Plummer softening.
inline constexpr double direct_softening_m = 1e-10;
inline constexpr double direct_exclusion_softening_squared_ratio = 1e-4;
inline constexpr double direct_exclusion_min_distance_squared_m2 = 1e-30;
inline double direct_exclusion_distance_squared(double softening_m) {
    return std::max(softening_m * softening_m * direct_exclusion_softening_squared_ratio,
                    direct_exclusion_min_distance_squared_m2);
}
} // namespace ICARION::physics::space_charge_defaults
