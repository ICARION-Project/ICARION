// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/physics/spacecharge/SpaceChargeFemReactionModel.h"
#include "utils/constants.h"

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace ICARION::physics {

SpaceChargeFemReactionModel::SpaceChargeFemReactionModel(
    const fieldsolver::PreparedFieldProblem& problem)
    : reaction_(problem) {}

void SpaceChargeFemReactionModel::update_fields(const core::IonEnsemble& ions, double time_s) {
    using Clock = std::chrono::steady_clock;
    const auto begin = Clock::now();
    timings_ = {};
    // Fail closed: an unsuccessful stage must never leave a previous field usable.
    fields_.clear();
    if (!std::isfinite(time_s))
        throw std::invalid_argument("Non-finite SC stage time");
    std::vector<fieldsolver::fem_tet::TetPointCharge> sources;
    std::vector<core::Vec3> points;
    std::vector<std::size_t> indices;
    for (std::size_t i = 0; i < ions.size(); ++i) {
        if (!ions.active_data()[i] || !ions.born_data()[i])
            continue;
        const core::Vec3 point{ions.pos_x_data()[i], ions.pos_y_data()[i], ions.pos_z_data()[i]};
        sources.push_back({point, ions.charge_data()[i]});
        points.push_back(point);
        indices.push_back(i);
    }
    timings_.packing_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    timings_.active_ions = points.size();
    auto fields = reaction_.energy_consistent_fields(sources);
    timings_.reaction = reaction_.last_timings();
    const auto pairs_begin = Clock::now();
    // Exclude only the free-space self term; retain each ion's own induced
    // conductor response. Coincident distinct particles have no finite point-
    // Coulomb force and are rejected, rather than silently dropping the pair.
    for (std::size_t i = 0; i < points.size(); ++i) {
        for (std::size_t j = i + 1; j < points.size(); ++j) {
            if (sources[i].charge_C == 0.0 && sources[j].charge_C == 0.0)
                continue;
            const auto delta = points[i] - points[j];
            const double r = std::hypot(delta.x, delta.y, delta.z);
            if (!(r > 0.0))
                throw std::invalid_argument("Coincident SC point particles");
            const auto direction = delta / r;
            fields[i] += direction * (COULOMB_CONST * sources[j].charge_C / r / r);
            fields[j] += direction * (-COULOMB_CONST * sources[i].charge_C / r / r);
        }
        if (!std::isfinite(fields[i].x) || !std::isfinite(fields[i].y) ||
            !std::isfinite(fields[i].z))
            throw std::runtime_error("Non-finite coupled SC field");
    }
    timings_.pairs_seconds = std::chrono::duration<double>(Clock::now() - pairs_begin).count();
    fields_.assign(ions.size(), core::Vec3{});
    for (std::size_t i = 0; i < indices.size(); ++i)
        fields_[indices[i]] = fields[i];
    ++updates_;
    timings_.total_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    timings_.completed = true;
}

core::Vec3 SpaceChargeFemReactionModel::sample_electric_field(std::size_t ion_idx) const {
    return fields_.at(ion_idx);
}

SpaceChargeEnergy SpaceChargeFemReactionModel::evaluate_energy(const core::IonEnsemble& ions) {
    SpaceChargeEnergy energy;
    std::vector<fieldsolver::fem_tet::TetPointCharge> sources;
    std::vector<core::Vec3> points;
    for (std::size_t i = 0; i < ions.size(); ++i) {
        if (!ions.active_data()[i] || !ions.born_data()[i]) continue;
        const double mass = ions.mass_data()[i];
        const double vx = ions.vel_x_data()[i], vy = ions.vel_y_data()[i], vz = ions.vel_z_data()[i];
        if (!std::isfinite(mass) || mass <= 0 || !std::isfinite(vx) || !std::isfinite(vy) || !std::isfinite(vz))
            throw std::invalid_argument("Invalid particle state for SC energy");
        energy.kinetic_J += 0.5 * mass * (vx*vx + vy*vy + vz*vz);
        points.push_back({ions.pos_x_data()[i], ions.pos_y_data()[i], ions.pos_z_data()[i]});
        sources.push_back({points.back(), ions.charge_data()[i]});
    }
    energy.active_particles = sources.size();
    const auto samples = reaction_.sample_response(sources, points);
    for (std::size_t i = 0; i < sources.size(); ++i) {
        energy.induced_J += 0.5 * sources[i].charge_C * samples[i].potential_V;
        for (std::size_t j = i+1; j < sources.size(); ++j) {
            if (sources[i].charge_C == 0 && sources[j].charge_C == 0) continue;
            const auto delta = points[i] - points[j];
            const double r = std::hypot(delta.x, delta.y, delta.z);
            if (!(r > 0)) throw std::invalid_argument("Coincident SC energy sources");
            energy.pair_J += COULOMB_CONST * sources[i].charge_C * sources[j].charge_C / r;
        }
    }
    if (!std::isfinite(energy.kinetic_J) || !std::isfinite(energy.pair_J) || !std::isfinite(energy.induced_J))
        throw std::runtime_error("Non-finite SC energy");
    return energy;
}

} // namespace ICARION::physics
