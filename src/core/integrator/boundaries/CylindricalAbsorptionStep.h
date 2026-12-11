// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/config/types/CylindricalGeometry.h"
#include "core/geometry/IConductorGeometry.h"
#include "core/integrator/DomainManager.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ICARION::integrator {

struct AbsorbingStepResult {
    double elapsed_s;
    bool absorbed;
};

// Single absorbing cylinder, no shared SC population. Rejected RK trials are
// refined, never interpreted as physical losses. All RHS evaluations remain
// inside the physical cylinder; unsupported field samples still throw normally.
namespace detail {
inline AbsorbingStepResult
step_absorbing_cylinder_impl(RK4Strategy& rk4, core::IonEnsemble& ensemble, size_t index, double t,
                             double dt, const physics::ForceRegistry& registry,
                             const config::DomainConfig& domain,
                             const geometry::IConductorGeometry* conductors = nullptr) {
    const config::CylindricalGeometry geometry(domain);
    const double radius = geometry.radius(), length = geometry.length();
    constexpr double surface_accuracy_m = DOMAIN_BOUNDARY_EPSILON;
    auto inside = [&](const Vec3& p) {
        const Vec3 q = geometry.global_to_local_pos(p);
        return (!conductors ||
                conductors->classify(p).kind == geometry::PhysicalPointKind::Vacuum) &&
               q.z >= 0. && q.z <= length && std::hypot(q.x, q.y) <= radius;
    };
    auto segment_inside = [&](const Vec3& a, const Vec3& b) {
        return !conductors || !conductors->first_contact(a, b);
    };
    if (conductors &&
        conductors->classify(ensemble.get_pos(index)).kind != geometry::PhysicalPointKind::Vacuum)
        throw std::runtime_error(
            "Native trajectory initial state is on/inside a physical conductor");
    double elapsed = 0., trial = dt;
    for (int iteration = 0; iteration < 4096; ++iteration) {
        const double remaining = dt - elapsed;
        if (remaining <= 0.) return {dt, false};
        const Vec3 position = ensemble.get_pos(index), velocity = ensemble.get_vel(index);
        const Vec3 p = geometry.global_to_local_pos(position);
        const Vec3 v = geometry.global_to_local_vel(velocity);
        if (!inside(position)) throw std::runtime_error("Absorbing RK4 starts outside cylinder");

        // First straight-ray intersection from the last accepted interior state.
        // It is used only after refinement to a picometre surface bracket and
        // when the local curvature displacement is negligible at that scale.
        double tau = std::numeric_limits<double>::infinity();
        int surface = -1;
        auto candidate = [&](double value, int id) {
            if (value >= 0. && value < tau) { tau = value; surface = id; }
        };
        if (v.z < 0.) candidate(-p.z / v.z, 0);
        if (v.z > 0.) candidate((length - p.z) / v.z, 1);
        const double pv = p.x * v.x + p.y * v.y;
        const double vv = v.x * v.x + v.y * v.y;
        const double gap = std::max(0., radius * radius - p.x * p.x - p.y * p.y);
        if (vv > 0. && pv >= 0.) {
            const double denominator = pv + std::sqrt(pv * pv + vv * gap);
            if (denominator > 0.) candidate(gap / denominator, 2);
        }
        std::optional<geometry::ConductorContact> conductor_hit;
        if (conductors) {
            conductor_hit = conductors->first_contact(position, position + velocity * remaining);
            if (conductor_hit)
                candidate(conductor_hit->fraction * remaining, 3);
        }
        const double speed = norm(velocity);
        if (surface >= 0 && tau <= remaining && tau * speed <= surface_accuracy_m) {
            physics::ForceContext context;
            context.domain = registry.domain();
            context.field_model = registry.field_model();
            context.ion_ensemble = &ensemble;
            context.ion_index = index;
            const Vec3 acceleration = registry.compute_total_force(ensemble, index, t + elapsed, context)
                                    / ensemble.mass_data()[index];
            if (norm(acceleration) * tau * tau <= surface_accuracy_m * .01) {
                Vec3 hit = p + v * tau;
                if (surface == 0) hit.z = 0.;
                if (surface == 1) hit.z = length;
                if (surface == 2) {
                    const double r = std::hypot(hit.x, hit.y);
                    hit.x *= radius / r;
                    hit.y *= radius / r;
                }
                const Vec3 contact =
                    surface == 3 ? conductor_hit->position_m : geometry.local_to_global_pos(hit);
                if (conductors && registry.field_model())
                    registry.field_model()->validate_contact_approach(position, contact);
                if (surface == 2 && conductors && conductors->radial_domain_is_numerical_limit())
                    throw std::runtime_error("Field coverage exhausted: radial limit is not a physical conductor");
                ensemble.set_pos(index, contact);
                ensemble.set_vel(index, velocity + acceleration * tau);
                return {elapsed + tau, true};
            }
        }
        trial = std::min(trial, remaining);
        if (!(trial > 0.) || elapsed + trial == elapsed)
            throw std::runtime_error("Absorbing RK4 cannot resolve boundary event");
        // A refined final trial owns the original interval endpoint. Preserve
        // that canonical time instead of re-associating t+elapsed+remaining.
        std::optional<double> exact_end;
        if(trial==remaining && registry.field_model()) {
            auto marker=registry.field_model()->integration_interval_end();
            if(marker && *marker==t+dt)exact_end=marker;
        }
        if (rk4.step_checked(ensemble, index, t + elapsed, trial, registry, inside,
                             segment_inside, exact_end)) {
            elapsed += trial;
            const Vec3 endpoint = geometry.global_to_local_pos(ensemble.get_pos(index));
            if (conductors && conductors->radial_domain_is_numerical_limit() &&
                std::hypot(endpoint.x, endpoint.y) == radius)
                throw std::runtime_error("Field coverage exhausted: radial limit is not a physical conductor");
            if (endpoint.z == 0. || endpoint.z == length || std::hypot(endpoint.x, endpoint.y) == radius)
                return {elapsed, true};
            trial = dt - elapsed;
        } else {
            trial *= .5;
        }
    }
    throw std::runtime_error("Absorbing RK4 boundary refinement exhausted");
}
} // namespace detail

inline AbsorbingStepResult
step_absorbing_cylinder(RK4Strategy& rk4, core::IonEnsemble& ensemble, size_t index, double t,
                        double dt, const physics::ForceRegistry& registry,
                        const config::DomainConfig& domain,
                        const geometry::IConductorGeometry* conductors = nullptr) {
    const Vec3 position = ensemble.get_pos(index), velocity = ensemble.get_vel(index);
    try {
        return detail::step_absorbing_cylinder_impl(rk4, ensemble, index, t, dt, registry, domain,
                                                    conductors);
    } catch (...) {
        // A later failed trial may follow accepted interior refinement steps.
        // The rejected macrostep must still restore its complete initial state.
        ensemble.set_pos(index, position);
        ensemble.set_vel(index, velocity);
        throw;
    }
}
} // namespace ICARION::integrator
