// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
// Offline diagnostic, not an acceptance policy. JSON points on stdin, artifact argv[1].
#include "core/config/types/FieldProviderModel.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "fieldsolver/utils/GridFieldProvider.h"
#include "fieldsolver/utils/NativeTetFieldProvider.h"
#include <chrono>
#include <iostream>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif
using namespace ICARION;
using namespace ICARION::fieldsolver;
namespace {
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}
Json::Value vec(Vec3 p) {
    Json::Value j(Json::arrayValue);
    j.append(p.x);
    j.append(p.y);
    j.append(p.z);
    return j;
}
} // namespace
int main(int argc, char** argv) {
    try {
        if (argc != 2)
            throw std::runtime_error("usage: native_fem_probe artifact.h5 < points.json");
        Json::Value request;
        std::cin >> request;
        if (!request["points_m"].isArray())
            throw std::runtime_error("points_m array required");
        auto provider = std::make_shared<NativeTetFieldProvider>(argv[1]);
        const auto& loaded = provider->loaded();
        Json::Value out;
        out["load_seconds"] = loaded.load_seconds;
        out["reconstruction_seconds"] = loaded.reconstruct_seconds;
        out["geometry_deviation_bound_m"] = loaded.geometry_deviation_bound_m;
        out["estimated_workspace_bytes"] = Json::UInt64(loaded.estimated_workspace_bytes);
        out["tetrahedra"] = Json::UInt64(loaded.field->native_mesh().tets.size());
        out["dofs"] = Json::UInt64(loaded.field->native_potential().size());
        std::vector<Vec3> valid;
        fem_tet::TetQueryCache cache;
        for (auto& q : request["points_m"]) {
            if (!q.isArray() || q.size() != 3)
                throw std::runtime_error("Expected 3-vector");
            Vec3 p{q[0].asDouble(), q[1].asDouble(), q[2].asDouble()};
            auto s = provider->sample_checked(p, cache);
            Json::Value j;
            j["position_m"] = vec(p);
            j["status"] = NativeTetFieldProvider::status_name(s.status);
            if (s.status == NativeFieldStatus::ValidVacuum) {
                j["phi_V"] = s.value.potential_V;
                j["E_V_per_m"] = vec(s.value.electric_field_V_per_m);
                valid.push_back(p);
            }
            out["samples"].append(j);
        }
        if (!valid.empty()) {
            constexpr int repeats = 100000;
            double checksum = 0.;
            auto start = Clock::now();
            for (int i = 0; i < repeats; ++i)
                checksum += provider->sample_checked(valid[i % valid.size()], cache)
                                .value.electric_field_V_per_m.x;
            out["shared_cache_scattered_query_ns"] = seconds(start) * 1e9 / repeats;
            start = Clock::now();
            for (int i = 0; i < repeats; ++i)
                checksum +=
                    provider->sample_checked(valid.front(), cache).value.electric_field_V_per_m.x;
            out["cached_query_ns"] = seconds(start) * 1e9 / repeats;
            start = Clock::now();
            for (int i = 0; i < repeats; ++i) {
                fem_tet::TetQueryCache fresh;
                checksum +=
                    provider->sample_checked(valid.front(), fresh).value.electric_field_V_per_m.x;
            }
            out["uncached_query_ns"] = seconds(start) * 1e9 / repeats;
            SolverGridSpec grid;
            const int grid_nodes = request.get("grid_nodes", 17).asInt();
            if (grid_nodes < 3 || grid_nodes > 65)
                throw std::runtime_error("Diagnostic grid_nodes must be in [3,65]");
            out["grid_nodes"] = grid_nodes;
            auto box = loaded.physical_geometry->description()["reference_box_m"];
            for (int axis = 0; axis < 3; ++axis) {
                std::vector<double>* a = axis == 0 ? &grid.x_m : axis == 1 ? &grid.y_m : &grid.z_m;
                for (int i = 0; i < grid_nodes; ++i)
                    a->push_back(box[0][axis].asDouble() +
                                 (box[1][axis].asDouble() - box[0][axis].asDouble()) * i /
                                     double(grid_nodes - 1));
            }
            auto array = loaded.field->sample_cartesian(grid);
            for (auto p : valid) {
                Json::Value j;
                j["position_m"] = vec(p);
                for (auto method : {FieldEvaluationMethod::StoredField,
                                    FieldEvaluationMethod::TrilinearPhiGradient}) {
                    const char* key =
                        method == FieldEvaluationMethod::StoredField ? "stored" : "phi_gradient";
                    auto sample = interpolate_field_checked(array, p, method);
                    j[key]["valid"] = sample.is_valid();
                    if (sample.is_valid()) {
                        j[key]["E_V_per_m"] = vec(sample.electric_field);
                        if (sample.potential)
                            j[key]["phi_V"] = *sample.potential;
                    }
                }
                out["cartesian_samples"].append(j);
            }
            std::vector<Vec3> common;
            for (auto p : valid) {
                auto g = interpolate_field_checked(array, p,
                                                   FieldEvaluationMethod::TrilinearPhiGradient);
                if (g.is_valid())
                    common.push_back(p);
            }
            out["grid_common_points"] = Json::UInt64(common.size());
            out["grid_points_rejected"] = Json::UInt64(valid.size() - common.size());
            if (!common.empty()) {
                auto grid_provider = std::make_shared<GridFieldProvider>(
                    &array, config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error,
                    FieldEvaluationMethod::TrilinearPhiGradient);
                start = Clock::now();
                for (int i = 0; i < repeats; ++i)
                    checksum += grid_provider->get_E(common[i % common.size()]).x;
                out["grid_query_ns"] = seconds(start) * 1e9 / repeats;
                start = Clock::now();
                for (int i = 0; i < repeats; ++i)
                    checksum +=
                        provider
                            ->get_E_for_trajectory(common[i % common.size()], 0, i % common.size())
                            .x;
                out["native_common_query_ns"] = seconds(start) * 1e9 / repeats;
                auto trajectory = [&](std::shared_ptr<IFieldProvider> field) {
                    config::DomainConfig domain;
                    domain.geometry.radius_m = 10.;
                    domain.geometry.length_m = 10.;
                    config::FieldProviderModel model(field);
                    physics::ForceRegistry registry(domain);
                    registry.set_field_model(&model);
                    registry.add_force(std::make_unique<physics::ElectricFieldForce>(field));
                    std::vector<IonState> states;
                    for (auto p : common) {
                        IonState i;
                        i.pos = p;
                        i.vel = {1e-3, 0, 0};
                        i.mass_kg = 1.;
                        i.ion_charge_C = 1.;
                        i.active = i.born = true;
                        states.push_back(i);
                    }
                    auto ions = core::IonEnsemble::from_legacy(states);
                    integrator::RK4Strategy rk;
                    auto t = Clock::now();
                    for (int step = 0; step < 1000; ++step)
                        for (std::size_t i = 0; i < ions.size(); ++i)
                            rk.step(ions, i, step * 1e-7, 1e-7, registry);
                    return seconds(t);
                };
                out["native_RK4_loop_seconds"] = trajectory(provider);
                out["grid_RK4_loop_seconds"] = trajectory(grid_provider);
                out["RK4_ions"] = Json::UInt64(common.size());
                out["RK4_steps"] = 1000;
            }
            out["benchmark_checksum"] = checksum;
        }
        if (request["trajectory_study"].asBool()) {
            config::DomainConfig domain;
            domain.geometry.origin_m = {0, 0, -.03};
            domain.geometry.radius_m = .03;
            domain.geometry.length_m = .06;
            config::FieldProviderModel model(provider);
            physics::ForceRegistry registry(domain);
            registry.set_field_model(&model);
            registry.add_force(std::make_unique<physics::ElectricFieldForce>(provider));
            constexpr double mass = 40. * 1.66053906660e-27, charge = 1.602176634e-19,
                             horizon = 3e-6;
            for (int id = 0; id < 6; ++id) {
                Vec3 direction{1., .27 + .03 * id, .39};
                direction = direction / norm(direction);
                IonState initial;
                initial.mass_kg = mass;
                initial.ion_charge_C = charge;
                initial.active = initial.born = true;
                initial.pos = direction * (id == 5 ? .019 : .015);
                initial.vel = direction * (id < 4 ? -2500. : id == 5 ? 1500. : 0.);
                if (id == 4) {
                    Vec3 tangent{-direction.y, direction.x, 0};
                    initial.vel = tangent * (500. / norm(tangent));
                }
                Json::Value record;
                record["id"] = id;
                record["initial_position_m"] = vec(initial.pos);
                record["initial_velocity_m_per_s"] = vec(initial.vel);
                record["mass_kg"] = mass;
                record["charge_C"] = charge;
                auto ions = core::IonEnsemble::from_legacy({initial});
                integrator::RK4Strategy rk;
                double t = 0.;
                const double dt = request.get("trajectory_dt_s", 2e-9).asDouble();
                if (!(dt > 0.) || dt > horizon)
                    throw std::runtime_error("Invalid diagnostic timestep");
                std::string classification = "Active";
                double initial_energy =
                    .5 * mass *
                        (initial.vel.x * initial.vel.x + initial.vel.y * initial.vel.y +
                         initial.vel.z * initial.vel.z) +
                    charge * provider->get_phi(initial.pos);
                auto trajectory_start = Clock::now();
                try {
                    while (t < horizon) {
                        auto step = integrator::step_absorbing_cylinder(
                            rk, ions, 0, t, std::min(dt, horizon - t), registry, domain,
                            &provider->physical_geometry());
                        t += step.elapsed_s;
                        if (step.absorbed) {
                            classification = "Contact";
                            break;
                        }
                    }
                } catch (const std::exception& e) {
                    classification = "FieldError";
                    record["error"] = e.what();
                }
                record["runtime_seconds"] = seconds(trajectory_start);
                record["classification"] = classification;
                record["time_s"] = t;
                record["position_m"] = vec(ions.get_pos(0));
                record["velocity_m_per_s"] = vec(ions.get_vel(0));
                fem_tet::TetQueryCache end_cache;
                auto endpoint = loaded.field->sample_point(ions.get_pos(0), end_cache);
                if (endpoint.valid) {
                    auto v = ions.get_vel(0);
                    record["relative_energy_drift"] =
                        std::abs((.5 * mass * (v.x * v.x + v.y * v.y + v.z * v.z) +
                                  charge * endpoint.potential_V - initial_energy) /
                                 initial_energy);
                }
                out["trajectories"].append(record);
            }
        }
#if defined(__unix__) || defined(__APPLE__)
        rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
        out["process_peak_rss_KiB"] = Json::Int64(usage.ru_maxrss / 1024);
#else
        out["process_peak_rss_KiB"] = Json::Int64(usage.ru_maxrss);
#endif
#else
        out["process_peak_rss_KiB"] = Json::nullValue;
#endif
        std::cout << out << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
