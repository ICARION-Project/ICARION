// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "OUCollisionHandler.h"
#include "core/physics/collisions/core/CollisionKernels.h"
#include "core/physics/forces/DampingForce.h"
#include <cmath>
#include <stdexcept>

namespace ICARION::physics {

OUCollisionHandler::OUCollisionHandler(double gamma_coefficient, bool apply_damping)
    : gamma_(gamma_coefficient)
    , apply_damping_(apply_damping)
{
    if (!std::isfinite(gamma_) || gamma_ <= 0.0) {
        throw std::invalid_argument("OUCollisionHandler: gamma_coefficient must be > 0!");
    }
}

bool OUCollisionHandler::handle_collision(
    core::IonCollisionData& view,
    double dt,
    PhysicsRng& rng,
    const config::EnvironmentConfig& env,
    CollisionEventDiagnostics* diagnostics
) {
    (void)diagnostics;
    IonState ion;
    ion.vel = view.kin.vel();
    ion.mass_kg = view.kin.get_mass();
    ion.ion_charge_C = view.kin.get_charge();
    ion.CCS_m2 = view.get_CCS();
    ion.pos = view.kin.pos();
    ion.species_id = view.species_id();
    double gamma = gamma_;
    double T_K = env.temperature_K;
    Vec3 gas_velocity = env.gas_velocity_m_s;
    if (local_mobility_) {
        ion.reduced_mobility_cm2_Vs = view.get_mobility();
        auto local_env = env;
        if (view.get_temperature() > 0. && view.get_gas_density() > 0. && view.get_neutral_mass() > 0.) {
            local_env.temperature_K = view.get_temperature();
            local_env.particle_density_m_3 = view.get_gas_density();
            local_env.gas_mass_kg = view.get_neutral_mass();
        }
        // CPU collision dispatch has already evaluated the domain/flow transform.
        local_env.flow_model = config::FlowModelKind::Constant;
        const DampingForce rates(local_env, DampingModel::Friction, species_db_);
        const auto relaxation = rates.relaxation_state(ion);
        gamma = relaxation.gamma_s_inv;
        T_K = relaxation.temperature_K;
        gas_velocity = relaxation.gas_velocity_m_s;
    }
    if (!(std::isfinite(gamma) && gamma > 0. && std::isfinite(T_K) && T_K > 0.
          && std::isfinite(ion.mass_kg) && ion.mass_kg > 0. && std::isfinite(dt) && dt > 0.
          && std::isfinite(gas_velocity.x) && std::isfinite(gas_velocity.y) && std::isfinite(gas_velocity.z)))
        throw std::invalid_argument("OU requires finite positive local rate, mass, temperature and timestep");

    collision_core::CollisionKernels::ou_velocity_update(
        ion, rng, dt, gamma, T_K, gas_velocity, apply_damping_
    );

    view.kin.set_vel(ion.vel);
    return true;  // Always "collides" (continuous process)
}

} // namespace ICARION::physics
