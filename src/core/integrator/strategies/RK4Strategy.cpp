// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "RK4Strategy.h"
#include "core/config/types/IFieldModel.h"
#include "core/physics/forces/ForceContext.h"
#include "core/types/IonEnsemble.h"
#include <algorithm>
#include <atomic>
#include <exception>
#include <optional>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ICARION {
namespace integrator {

void RK4Strategy::ensure_scratch_size(size_t n) {
    base_px_.resize(n);
    base_py_.resize(n);
    base_pz_.resize(n);
    base_vx_.resize(n);
    base_vy_.resize(n);
    base_vz_.resize(n);

    const Vec3 zero{0.0, 0.0, 0.0};
    k1_v_.assign(n, zero);
    k2_v_.assign(n, zero);
    k3_v_.assign(n, zero);
    k4_v_.assign(n, zero);
    k1_a_.assign(n, zero);
    k2_a_.assign(n, zero);
    k3_a_.assign(n, zero);
    k4_a_.assign(n, zero);
}

namespace {
IonState make_state_from_ensemble(const core::IonEnsemble& ensemble, size_t i) {
    IonState s;
    s.pos = ensemble.get_pos(i);
    s.vel = ensemble.get_vel(i);
    s.mass_kg = ensemble.mass_data()[i];
    s.ion_charge_C = ensemble.charge_data()[i];
    s.active = ensemble.active_data()[i] != 0;
    s.born = ensemble.born_data()[i] != 0;
    s.birth_time_s = ensemble.birth_time(i);
    s.death_time_s = ensemble.death_time(i);
    s.t = ensemble.time(i);
    s.CCS_m2 = ensemble.CCS(i);
    s.reduced_mobility_cm2_Vs = ensemble.mobility(i);
    s.current_domain_index = ensemble.domain_index(i);
    s.species_id = ensemble.species_id(i);
    return s;
}

void write_state_to_scratch(const IonState& state,
                            double temperature,
                            double gas_density,
                            double neutral_mass,
                            core::IonEnsemble& scratch) {
    scratch.resize(1);
    scratch.set_pos(0, state.pos);
    scratch.set_vel(0, state.vel);
    scratch.mass_data()[0] = state.mass_kg;
    scratch.charge_data()[0] = state.ion_charge_C;
    scratch.active_data()[0] = state.active ? 1 : 0;
    scratch.born_data()[0] = state.born ? 1 : 0;
    scratch.birth_time_data()[0] = state.birth_time_s;
    scratch.death_time_data()[0] = state.death_time_s;
    scratch.time_data()[0] = state.t;
    scratch.CCS_data()[0] = state.CCS_m2;
    scratch.mobility_data()[0] = state.reduced_mobility_cm2_Vs;
    scratch.update_species(0, state.species_id, state.mass_kg, state.ion_charge_C,
                           state.CCS_m2, state.reduced_mobility_cm2_Vs);
    scratch.domain_index_data()[0] = state.current_domain_index;
    scratch.temperature_data()[0] = temperature;
    scratch.gas_density_data()[0] = gas_density;
    scratch.neutral_mass_data()[0] = neutral_mass;
}
}  // namespace

void RK4Strategy::step(core::IonEnsemble& ensemble,
                       size_t ion_idx,
                       double t,
                       double dt,
                       const physics::ForceRegistry& force_registry) {
    step_checked(ensemble, ion_idx, t, dt, force_registry, {});
}

bool RK4Strategy::step_checked(
    core::IonEnsemble& ensemble, size_t ion_idx, double t, double dt,
    const physics::ForceRegistry& force_registry, const std::function<bool(const Vec3&)>& supported,
    const std::function<bool(const Vec3&, const Vec3&)>& segment_supported,
    std::optional<double> exact_interval_end,
    const std::function<void(const Vec3&)>& validate_endpoint) {
    if(!exact_interval_end && force_registry.field_model()) {
        auto end=force_registry.field_model()->integration_interval_end();
        if(end && *end==t+dt)exact_interval_end=end;
    }
    // Get direct array pointers (cache-friendly)
    auto* pos_x = ensemble.pos_x_data();
    auto* pos_y = ensemble.pos_y_data();
    auto* pos_z = ensemble.pos_z_data();
    auto* vel_x = ensemble.vel_x_data();
    auto* vel_y = ensemble.vel_y_data();
    auto* vel_z = ensemble.vel_z_data();
    auto* mass = ensemble.mass_data();
    
    const size_t i = ion_idx;
    const double inv_mass = 1.0 / mass[i];

    IonState state = make_state_from_ensemble(ensemble, i);
    core::IonEnsemble scratch;
    scratch.reserve(1);
    const double temp = ensemble.temperature(i);
    const double gas_density = ensemble.gas_density(i);
    const double neutral_mass = ensemble.neutral_mass(i);
    
    // Create force context (domain from ForceRegistry)
    physics::ForceContext ctx;
    ctx.domain = force_registry.domain();
    ctx.all_ions = nullptr;
    ctx.field_provider = nullptr;  // No field provider hookup in RK4
    ctx.field_model = force_registry.field_model();
    ctx.ion_ensemble = &scratch;
    ctx.ion_index = 0;
    ctx.trajectory_index = ion_idx;

    const Vec3 accepted_start = ensemble.get_pos(i);
    auto eval_acc = [&](const Vec3& pos, const Vec3& vel, double t_eval) -> std::optional<Vec3> {
        if ((supported && !supported(pos)) ||
            (segment_supported && !segment_supported(accepted_start, pos))) {
            return std::nullopt;
        }
        state.pos = pos;
        state.vel = vel;
        write_state_to_scratch(state, temp, gas_density, neutral_mass, scratch);
        Vec3 F = force_registry.compute_total_force(scratch, 0, t_eval, ctx);
        return F * inv_mass;
    };

    // =========================================================================
    // STAGE 1: k1 = f(t, y)
    // =========================================================================
    Vec3 pos0{pos_x[i], pos_y[i], pos_z[i]};
    Vec3 vel0{vel_x[i], vel_y[i], vel_z[i]};

    Vec3 k1_vel = vel0;
    const auto k1_acc_trial = eval_acc(pos0, vel0, t);
    if (!k1_acc_trial) return false;
    const Vec3 k1_acc = *k1_acc_trial;
    
    // =========================================================================
    // STAGE 2: k2 = f(t + dt/2, y + k1*dt/2)
    // =========================================================================
    Vec3 pos_stage2 = pos0 + k1_vel * (dt * 0.5);
    Vec3 vel_stage2 = vel0 + k1_acc * (dt * 0.5);
    Vec3 k2_vel = vel_stage2;
    const auto k2_acc_trial = eval_acc(pos_stage2, vel_stage2, t + dt * 0.5);
    if (!k2_acc_trial) return false;
    const Vec3 k2_acc = *k2_acc_trial;
    
    // =========================================================================
    // STAGE 3: k3 = f(t + dt/2, y + k2*dt/2)
    // =========================================================================
    Vec3 pos_stage3 = pos0 + k2_vel * (dt * 0.5);
    Vec3 vel_stage3 = vel0 + k2_acc * (dt * 0.5);
    Vec3 k3_vel = vel_stage3;
    const auto k3_acc_trial = eval_acc(pos_stage3, vel_stage3, t + dt * 0.5);
    if (!k3_acc_trial) return false;
    const Vec3 k3_acc = *k3_acc_trial;
    
    // =========================================================================
    // STAGE 4: k4 = f(t + dt, y + k3*dt)
    // =========================================================================
    Vec3 pos_stage4 = pos0 + k3_vel * dt;
    Vec3 vel_stage4 = vel0 + k3_acc * dt;
    Vec3 k4_vel = vel_stage4;
    const auto k4_acc_trial = eval_acc(pos_stage4, vel_stage4, exact_interval_end.value_or(t + dt));
    if (!k4_acc_trial) return false;
    const Vec3 k4_acc = *k4_acc_trial;
    
    // =========================================================================
    // FINAL UPDATE: Direct array write (cache-friendly!)
    // =========================================================================
    Vec3 pos_new = Vec3(pos_x[i], pos_y[i], pos_z[i]) + 
                   (k1_vel + k2_vel * 2.0 + k3_vel * 2.0 + k4_vel) * (dt / 6.0);
    Vec3 vel_new = Vec3(vel_x[i], vel_y[i], vel_z[i]) + 
                   (k1_acc + k2_acc * 2.0 + k3_acc * 2.0 + k4_acc) * (dt / 6.0);

    if ((supported && !supported(pos_new)) ||
        (segment_supported && !segment_supported(accepted_start, pos_new)))
        return false;
    if (validate_endpoint) validate_endpoint(pos_new);

    // Write back to SoA arrays
    pos_x[i] = pos_new.x;
    pos_y[i] = pos_new.y;
    pos_z[i] = pos_new.z;
    vel_x[i] = vel_new.x;
    vel_y[i] = vel_new.y;
    vel_z[i] = vel_new.z;
    return true;
}

bool RK4Strategy::step_batch(
    core::IonEnsemble& ensemble,
    double t,
    double dt,
    const std::vector<std::shared_ptr<physics::ForceRegistry>>& registries,
    const std::vector<int>& domain_indices) {
    return step_batch_with_stage_refresh(ensemble, t, dt, registries, domain_indices, {});
}

bool RK4Strategy::step_batch_with_stage_refresh(
    core::IonEnsemble& ensemble,
    double t,
    double dt,
    const std::vector<std::shared_ptr<physics::ForceRegistry>>& registries,
    const std::vector<int>& domain_indices,
    const StageRefreshCallback& stage_refresh) {
    const size_t n = ensemble.size();
    if (n == 0 || domain_indices.size() != n) {
        return false;
    }

    for (const auto& reg : registries) {
        if (reg && reg->space_charge_model() && !stage_refresh) {
            return false;
        }
    }

    auto* pos_x = ensemble.pos_x_data();
    auto* pos_y = ensemble.pos_y_data();
    auto* pos_z = ensemble.pos_z_data();
    auto* vel_x = ensemble.vel_x_data();
    auto* vel_y = ensemble.vel_y_data();
    auto* vel_z = ensemble.vel_z_data();
    auto* mass = ensemble.mass_data();
    auto* active = ensemble.active_data();

    ensure_scratch_size(n);

    std::copy(pos_x, pos_x + n, base_px_.begin());
    std::copy(pos_y, pos_y + n, base_py_.begin());
    std::copy(pos_z, pos_z + n, base_pz_.begin());
    std::copy(vel_x, vel_x + n, base_vx_.begin());
    std::copy(vel_y, vel_y + n, base_vy_.begin());
    std::copy(vel_z, vel_z + n, base_vz_.begin());

    const bool use_omp = parallel_enabled_;
#ifndef _OPENMP
    (void)use_omp;
#endif

    const int n_int = static_cast<int>(n);
    const int reg_count = static_cast<int>(registries.size());
    const double half_dt = dt * 0.5;

    std::atomic<bool> failed{false};
    std::exception_ptr failure;
    auto capture_failure = [&]() {
        #pragma omp critical(rk4_batch_failure)
        {
            if (!failure) {
                failure = std::current_exception();
                failed.store(true, std::memory_order_relaxed);
            }
        }
    };
    auto refresh = [&](double time) {
        if (!stage_refresh || failed.load(std::memory_order_relaxed)) return;
        try {
            stage_refresh(time);
        } catch (...) {
            capture_failure();
        }
    };

    auto compute_accel = [&](int i, double t_stage, std::vector<Vec3>& acc_out) {
        const size_t idx = static_cast<size_t>(i);
        if (domain_indices[idx] < 0 || !active[idx]) {
            return;
        }
        const int dom = domain_indices[idx];
        if (dom < 0 || dom >= reg_count) {
            return;
        }
        const auto& reg = registries[static_cast<size_t>(dom)];
        if (!reg) {
            return;
        }
        physics::ForceContext ctx;
        ctx.domain = reg->domain();
        ctx.field_model = reg->field_model();
        ctx.ion_ensemble = &ensemble;
        ctx.ion_index = idx;
        if (failed.load(std::memory_order_relaxed)) return;
        try {
            Vec3 F = reg->compute_total_force(ensemble, idx, t_stage, ctx);
            acc_out[idx] = F * (1.0 / mass[idx]);
        } catch (...) {
            // OpenMP workers must not propagate exceptions across the region.
            capture_failure();
        }
    };

    #pragma omp parallel if(use_omp)
    {
        if (stage_refresh) {
            #pragma omp single
            refresh(t);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (failed.load(std::memory_order_relaxed) || domain_indices[idx] < 0 || !active[idx]) {
                continue;
            }
            k1_v_[idx] = Vec3{base_vx_[i], base_vy_[i], base_vz_[i]};
            compute_accel(i, t, k1_a_);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (failed.load(std::memory_order_relaxed) || domain_indices[idx] < 0 || !active[idx]) {
                continue;
            }
            pos_x[i] = base_px_[i] + k1_v_[idx].x * half_dt;
            pos_y[i] = base_py_[i] + k1_v_[idx].y * half_dt;
            pos_z[i] = base_pz_[i] + k1_v_[idx].z * half_dt;
            vel_x[i] = base_vx_[i] + k1_a_[idx].x * half_dt;
            vel_y[i] = base_vy_[i] + k1_a_[idx].y * half_dt;
            vel_z[i] = base_vz_[i] + k1_a_[idx].z * half_dt;
            k2_v_[idx] = Vec3{vel_x[i], vel_y[i], vel_z[i]};
        }

        if (stage_refresh) {
            #pragma omp single
            refresh(t + half_dt);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            compute_accel(i, t + half_dt, k2_a_);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (failed.load(std::memory_order_relaxed) || domain_indices[idx] < 0 || !active[idx]) {
                continue;
            }
            pos_x[i] = base_px_[i] + k2_v_[idx].x * half_dt;
            pos_y[i] = base_py_[i] + k2_v_[idx].y * half_dt;
            pos_z[i] = base_pz_[i] + k2_v_[idx].z * half_dt;
            vel_x[i] = base_vx_[i] + k2_a_[idx].x * half_dt;
            vel_y[i] = base_vy_[i] + k2_a_[idx].y * half_dt;
            vel_z[i] = base_vz_[i] + k2_a_[idx].z * half_dt;
            k3_v_[idx] = Vec3{vel_x[i], vel_y[i], vel_z[i]};
        }

        if (stage_refresh) {
            #pragma omp single
            refresh(t + half_dt);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            compute_accel(i, t + half_dt, k3_a_);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (failed.load(std::memory_order_relaxed) || domain_indices[idx] < 0 || !active[idx]) {
                continue;
            }
            pos_x[i] = base_px_[i] + k3_v_[idx].x * dt;
            pos_y[i] = base_py_[i] + k3_v_[idx].y * dt;
            pos_z[i] = base_pz_[i] + k3_v_[idx].z * dt;
            vel_x[i] = base_vx_[i] + k3_a_[idx].x * dt;
            vel_y[i] = base_vy_[i] + k3_a_[idx].y * dt;
            vel_z[i] = base_vz_[i] + k3_a_[idx].z * dt;
            k4_v_[idx] = Vec3{vel_x[i], vel_y[i], vel_z[i]};
        }

        if (stage_refresh) {
            #pragma omp single
            refresh(t + dt);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            compute_accel(i, t + dt, k4_a_);
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < n_int; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (failed.load(std::memory_order_relaxed) || domain_indices[idx] < 0 || !active[idx]) {
                continue;
            }
            Vec3 pos_new = Vec3{base_px_[i], base_py_[i], base_pz_[i]} +
                (k1_v_[idx] + k2_v_[idx] * 2.0 + k3_v_[idx] * 2.0 + k4_v_[idx]) * (dt / 6.0);
            Vec3 vel_new = Vec3{base_vx_[i], base_vy_[i], base_vz_[i]} +
                (k1_a_[idx] + k2_a_[idx] * 2.0 + k3_a_[idx] * 2.0 + k4_a_[idx]) * (dt / 6.0);

            pos_x[i] = pos_new.x;
            pos_y[i] = pos_new.y;
            pos_z[i] = pos_new.z;
            vel_x[i] = vel_new.x;
            vel_y[i] = vel_new.y;
            vel_z[i] = vel_new.z;
        }
    }

    if (failure) {
        // A rejected step must not expose intermediate RK positions/velocities.
        std::copy(base_px_.begin(), base_px_.end(), pos_x);
        std::copy(base_py_.begin(), base_py_.end(), pos_y);
        std::copy(base_pz_.begin(), base_pz_.end(), pos_z);
        std::copy(base_vx_.begin(), base_vx_.end(), vel_x);
        std::copy(base_vy_.begin(), base_vy_.end(), vel_y);
        std::copy(base_vz_.begin(), base_vz_.end(), vel_z);
        std::rethrow_exception(failure);
    }
    return true;
}

} // namespace integrator
} // namespace ICARION
