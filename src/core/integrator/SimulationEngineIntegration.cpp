// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "SimulationEngine.h"

#include "core/integrator/strategies/RK45Strategy.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/utils/Profiler.h"
#include "core/io/FieldSampleAbsorption.h"

#include <algorithm>

namespace ICARION {
namespace integrator {

double SimulationEngine::perform_integration(core::IonEnsemble& ensemble,
                                             double t,
                                             const std::vector<double>& dt_per_ion,
                                             const std::vector<int>& domain_indices,
                                             std::vector<double>& dt_used_per_ion,
                                             std::vector<double>& dt_next_per_ion) {
    double max_dt_used = 0.0;
    localized_absorption_.assign(ensemble.size(), 0);
    std::shared_ptr<const geometry::IConductorGeometry> native_geometry;
    for(const auto& registry:force_registries_){
        if(registry && registry->field_model()) {
            auto geometry=registry->field_model()->conductor_geometry();
            if(geometry){native_geometry=std::move(geometry);break;}
        }
    }
    if (native_geometry &&
        (config_.domains.size() != 1 || has_space_charge_model() || config_.simulation.enable_gpu ||
         config_.physics.enable_reactions || !dynamic_cast<RK4Strategy*>(integrator_.get()) ||
         config_.domains[0].boundary.type != config::BoundaryActionType::Absorption))
        throw std::runtime_error("Native FEM conductor handling requires single-domain CPU RK4 "
                                 "absorption without SC or reactions");
    // First event-aware production scope: one absorbing TWIMS cylinder, CPU
    // RK4, no shared charge population or reactions/domain handoff.
    if (auto* rk4 = dynamic_cast<RK4Strategy*>(integrator_.get());
        rk4 && config_.domains.size() == 1 && !has_space_charge_model() &&
        !config_.simulation.enable_gpu && !config_.physics.enable_reactions &&
        (config_.domains[0].instrument == config::Instrument::TWIMS || native_geometry) &&
        config_.domains[0].boundary.type == config::BoundaryActionType::Absorption) {
        std::vector<Vec3> positions(ensemble.size()), velocities(ensemble.size());
        for (size_t i = 0; i < ensemble.size(); ++i) {
            positions[i] = ensemble.get_pos(i);
            velocities[i] = ensemble.get_vel(i);
        }
        const auto saved_dt_used = dt_used_per_ion, saved_dt_next = dt_next_per_ion;
        try {
        for (size_t i = 0; i < ensemble.size(); ++i) {
            if (domain_indices[i] < 0 || !ensemble.is_active(i)) continue;
            const auto result =
                step_absorbing_cylinder(*rk4, ensemble, i, t, dt_per_ion[i], *force_registries_[0],
                                        config_.domains[0], native_geometry.get());
            dt_used_per_ion[i] = result.elapsed_s;
            dt_next_per_ion[i] = dt_per_ion[i];
            localized_absorption_[i] = result.absorbed;
            max_dt_used = std::max(max_dt_used, result.elapsed_s);
        }
        } catch (...) {
            for (size_t i = 0; i < ensemble.size(); ++i) {
                ensemble.set_pos(i, positions[i]);
                ensemble.set_vel(i, velocities[i]);
            }
            localized_absorption_.assign(ensemble.size(), 0);
            dt_used_per_ion = saved_dt_used;
            dt_next_per_ion = saved_dt_next;
            throw;
        }
        return max_dt_used;
    }

    // Only run batch if dt is uniform across active ions.
    bool uniform_dt = false;
    double dt_batch = 0.0;
    const bool absorb_field_boundary = std::any_of(config_.domains.begin(), config_.domains.end(), [](const auto& domain) {
        return std::any_of(domain.fields.field_array_terms.begin(), domain.fields.field_array_terms.end(), [](const auto& term) {
            return term.outside_grid_policy == config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Absorb;
        });
    });
    if (integrator_->supports_batch() && !absorb_field_boundary) {
        uniform_dt = true;
        for (size_t i = 0; i < domain_indices.size(); ++i) {
            if (domain_indices[i] < 0 || !ensemble.is_active(i)) continue;
            if (dt_batch == 0.0) {
                dt_batch = dt_per_ion[i];
            } else if (dt_per_ion[i] != dt_batch) {
                uniform_dt = false;
                break;
            }
        }
        if (uniform_dt && dt_batch > 0.0) {
            PROFILE_SCOPE_IF_ENABLED("Integrator Batch Step");
            if (integrator_->step_batch(ensemble, t, dt_batch, force_registries_, domain_indices)) {
                std::fill(dt_used_per_ion.begin(), dt_used_per_ion.end(), dt_batch);
                std::fill(dt_next_per_ion.begin(), dt_next_per_ion.end(), dt_batch);
                return dt_batch;
            }
        }
    }

    if (has_space_charge_model()) {
        if (std::none_of(domain_indices.begin(), domain_indices.end(),
                         [](int d) { return d >= 0; }))
            return 0.0;
        auto refresh_space_charge_stage = [&](double stage_time_s) {
            const double saved_time = current_time_;
            current_time_ = stage_time_s;
            try {
                update_space_charge_models(ensemble);
            } catch (...) {
                current_time_ = saved_time;
                throw;
            }
            current_time_ = saved_time;
        };

        if (auto* rk4 = dynamic_cast<RK4Strategy*>(integrator_.get())) {
            if (uniform_dt && dt_batch > 0.0) {
                PROFILE_SCOPE_IF_ENABLED("Integrator RK4 SC Batch");
                if (rk4->step_batch_with_stage_refresh(
                        ensemble, t, dt_batch, force_registries_, domain_indices,
                        refresh_space_charge_stage)) {
                    std::fill(dt_used_per_ion.begin(), dt_used_per_ion.end(), dt_batch);
                    std::fill(dt_next_per_ion.begin(), dt_next_per_ion.end(), dt_batch);
                    dt_per_ion_.assign(ensemble.size(), dt_batch);
                    return dt_batch;
                }
            }
            throw std::runtime_error("Space charge requires synchronized RK4 stages; nonuniform "
                                     "per-ion RK4 steps are unsupported");
        } else if (auto* rk45 = dynamic_cast<RK45Strategy*>(integrator_.get())) {
            double dt_seed = dt_batch;
            if (dt_seed <= 0.0) {
                for (size_t i = 0; i < ensemble.size(); ++i) {
                    if (domain_indices[i] < 0 || !ensemble.is_active(i)) continue;
                    dt_seed = dt_per_ion[i];
                    break;
                }
            }
            if (dt_seed <= 0.0) {
                dt_seed = config_.simulation.dt_s;
            }

            if (integrator_->is_adaptive()) {
                PROFILE_SCOPE_IF_ENABLED("Integrator RK45 SC Adaptive");
                const auto result = rk45->step_batch_adaptive(
                    ensemble, t, dt_seed, force_registries_, domain_indices,
                    refresh_space_charge_stage);
                if (result.accepted) {
                    for (size_t i = 0; i < ensemble.size(); ++i) {
                        if (domain_indices[i] < 0 || !ensemble.is_active(i)) continue;
                        dt_used_per_ion[i] = result.dt_used;
                        dt_next_per_ion[i] = result.dt_next;
                    }
                    dt_per_ion_.assign(ensemble.size(), result.dt_next);
                    return result.dt_used;
                }
            } else if (uniform_dt && dt_batch > 0.0) {
                PROFILE_SCOPE_IF_ENABLED("Integrator RK45 SC Batch");
                if (rk45->step_batch_fixed(
                        ensemble, t, dt_batch, force_registries_, domain_indices,
                        refresh_space_charge_stage)) {
                    std::fill(dt_used_per_ion.begin(), dt_used_per_ion.end(), dt_batch);
                    std::fill(dt_next_per_ion.begin(), dt_next_per_ion.end(), dt_batch);
                    dt_per_ion_.assign(ensemble.size(), dt_batch);
                    return dt_batch;
                }
            }
        }
    }

    if (has_space_charge_model()) {
        const bool any_active =
            std::any_of(domain_indices.begin(), domain_indices.end(), [](int d) { return d >= 0; });
        if (any_active)
            throw std::runtime_error("Space-charge integrator cannot provide synchronized field "
                                     "refresh; refusing stale-field fallback");
    }

    auto* rk45 = integrator_->is_adaptive()
        ? dynamic_cast<RK45Strategy*>(integrator_.get())
        : nullptr;

    const size_t n = ensemble.size();
    for (size_t i = 0; i < n; ++i) {
        if (domain_indices[i] < 0 || !ensemble.is_active(i)) {
            continue;
        }
        const int dom = domain_indices[i];
        if (dom < 0 || dom >= static_cast<int>(force_registries_.size())) {
            continue;
        }
        const auto& registry = force_registries_[static_cast<size_t>(dom)];
        if (!registry) {
            continue;
        }
        const double dt = dt_per_ion[i];
        PROFILE_SCOPE_IF_ENABLED("Integrator Step");
        try {
            if (absorb_field_boundary) {
                auto* rk4 = dynamic_cast<RK4Strategy*>(integrator_.get());
                const auto* field_model = registry->field_model();
                if (!rk4 || !field_model)
                    throw std::runtime_error("Absorbing field boundary requires CPU RK4 and a field model");
                rk4->step_checked(ensemble, i, t, dt, *registry, {}, {}, {},
                    [field_model, t, dt, i](const Vec3& endpoint) {
                        (void)field_model->E_for_trajectory(endpoint, t + dt, i);
                    });
            } else {
                integrator_->step(ensemble, i, t, dt, *registry);
            }
        } catch (const ICARION::FieldSampleAbsorption& event) {
            const auto accepted = ensemble.get_pos(i);
            if (event.ion_position().x == accepted.x &&
                event.ion_position().y == accepted.y &&
                event.ion_position().z == accepted.z)
                throw std::runtime_error("Ion starts an integration step outside numerical field support");
            ensemble.active_data()[i] = 0;
            ensemble.set_death_time(i, t);
            ensemble.set_field_boundary_status(
                i, event.status() == FieldSampleStatus::OutsideGrid
                       ? core::NumericalFieldBoundaryCode::OutsideGrid
                       : core::NumericalFieldBoundaryCode::MaskedStencil);
            dt_used_per_ion[i] = 0.0;
            dt_next_per_ion[i] = 0.0;
            continue;
        }

        if (rk45) {
            const double used = rk45->last_dt_used();
            const double next = rk45->last_dt_suggested();
            if (used > 0.0) {
                dt_used_per_ion[i] = used;
                max_dt_used = std::max(max_dt_used, used);
            }
            if (next > 0.0) {
                dt_next_per_ion[i] = next;
            }
        } else {
            dt_used_per_ion[i] = dt;
            dt_next_per_ion[i] = dt;
            max_dt_used = std::max(max_dt_used, dt);
        }
    }
    return max_dt_used;
}

} // namespace integrator
} // namespace ICARION
