// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include <cstdint>

namespace ICARION::physics {
// Active/born particles only. Excludes applied fields, collisions and reactions;
// kinetic + these SC terms is a subtotal, not general total system energy.
struct SpaceChargeEnergy {
    double kinetic_J = 0;
    double pair_J = 0;
    double induced_J = 0;
    std::uint64_t active_particles = 0;
};
}
