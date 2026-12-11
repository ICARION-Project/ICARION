// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "ICollisionHandler.h"
#include <stdexcept>

namespace ICARION::config { struct SpeciesDatabase; }

namespace ICARION::physics {
// Production Friction OU: one local mobility-derived state owns both damping
// and thermal noise in the resolved gas frame. Do not add DampingForce as well.
// The fixed-rate constructor remains for standalone diagnostic/kernel tests;
// apply_damping=false is a legacy thermal-only operator, not the production path.
class OUCollisionHandler : public ICollisionHandler {
public:
    struct LocalMobility {};
    explicit OUCollisionHandler(LocalMobility, const config::SpeciesDatabase* species_db = nullptr)
        : gamma_(0.), apply_damping_(true), local_mobility_(true), species_db_(species_db) {}
    explicit OUCollisionHandler(double gamma_coefficient, bool apply_damping = true);
    
    bool handle_collision(
        core::IonCollisionData& view,
        double dt,
        PhysicsRng& rng,
        const config::EnvironmentConfig& env,
        CollisionEventDiagnostics* diagnostics = nullptr
    ) override;
    
    std::string name() const override { return "OU"; }
    
    double gamma() const {
        if (local_mobility_) throw std::logic_error("Local OU has no species-independent fixed gamma");
        return gamma_;
    }
    bool uses_local_mobility() const { return local_mobility_; }
    
private:
    double gamma_;          ///< Damping coefficient [1/s] - must match DampingForce!
    bool apply_damping_;    ///< If false, only thermal kicks (use with DampingForce)
    bool local_mobility_ = false;
    const config::SpeciesDatabase* species_db_ = nullptr; // Same lifetime as production force setup.
};

} // namespace ICARION::physics
