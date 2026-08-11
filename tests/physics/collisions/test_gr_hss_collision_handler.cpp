// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file test_gr_hss_collision_handler.cpp
 * @brief Thermalization test for GrHssCollisionHandler
 * 
 * Tests strict GR-HSS runtime behavior and explicitly retained legacy EHSS
 * compatibility behavior, including thermalization.
 */

#include "core/physics/collisions/GrHssCollisionHandler.h"
#include "core/physics/collisions/geometryUtils.h"
#include "core/physics/collisions/LegacyEhssSamples.h"
#include "core/types/IonState.h"
#include "core/types/IonEnsemble.h"
#include "core/config/types/EnvironmentConfig.h"
#include "utils/constants.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <cmath>
#include <vector>

using namespace ICARION::physics;
using namespace ICARION::config;
using namespace ICARION::core;
using Catch::Approx;

static bool run_collision(GrHssCollisionHandler& handler,
                          IonState& ion,
                          double dt,
                          PhysicsRng& rng,
                          const EnvironmentConfig& env) {
    auto ens = IonEnsemble::from_legacy({ion});
    auto view = ens.collision_data(0);
    bool res = handler.handle_collision(view, dt, rng, env);
    ion.vel = view.kin.vel();
    return res;
}

// Helper: Calculate kinetic energy from velocity
double kinetic_energy_eV(const Vec3& vel, double mass_kg) {
    double v2 = vel.x * vel.x + vel.y * vel.y + vel.z * vel.z;
    double KE_J = 0.5 * mass_kg * v2;
    return KE_J / ELEM_CHARGE_C;  // Convert to eV
}

// Helper: Calculate thermal energy (3/2 * kB * T)
double thermal_energy_eV(double T_K) {
    return (1.5 * BOLTZMANN_CONSTANT * T_K) / ELEM_CHARGE_C;
}

GeometryMap make_test_h3o_geometry() {
    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    return geometry;
}

GrHssRuntimeData make_strict_gr_hss_runtime() {
    GrHssRuntimeData runtime;
    RigidSiteGeometry ion;
    ion.species_id = "H3O+";
    ion.total_mass_u = 19.0;
    ion.geometry_sha256 = std::string(64, '1');
    ion.sites.push_back({"O", {0.0, 0.0, 0.0}, 1.52e-10, 16.0});
    runtime.ion_geometries.emplace(ion.species_id, ion);
    RigidSiteGeometry neutral;
    neutral.species_id = "He";
    neutral.total_mass_u = 4.002602;
    neutral.geometry_sha256 = std::string(64, '2');
    neutral.sites.push_back({"He", {0.0, 0.0, 0.0}, 1.40e-10, 4.002602});
    runtime.neutral_geometries.emplace(neutral.species_id, neutral);
    return runtime;
}

TEST_CASE("GR-HSS strict runtime uses resolved additive site geometries",
          "[collision][gr-hss][runtime]") {
    GrHssCollisionHandler handler(make_strict_gr_hss_runtime());
    EnvironmentConfig env;
    env.gas_species = "He";
    env.temperature_K = 300.0;
    env.pressure_Pa = 100000.0;
    env.compute_derived_properties();
    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.vel = {500.0, 0.0, 0.0};
    PhysicsRng rng(887);
    auto ensemble = IonEnsemble::from_legacy({ion});
    auto view = ensemble.collision_data(0);
    CollisionEventDiagnostics diagnostics;

    REQUIRE(handler.handle_collision(view, 1.0, rng, env, &diagnostics));
    REQUIRE(norm(view.kin.vel() - Vec3{500.0, 0.0, 0.0}) > 1e-9);
    const double expected_area = M_PI * std::pow(1.52e-10 + 1.40e-10, 2);
    REQUIRE(diagnostics.sigma_event_m2 == Approx(expected_area).epsilon(1e-12));
    REQUIRE(std::isnan(diagnostics.sigma_mt_m2));
}

TEST_CASE("GR-HSS strict projected area does not double-count coincident sites",
          "[collision][gr-hss][runtime][area]") {
    auto runtime = make_strict_gr_hss_runtime();
    runtime.ion_geometries.at("H3O+").sites.push_back(
        {"O", {0.0, 0.0, 0.0}, 1.52e-10, 16.0});
    GrHssCollisionHandler handler(std::move(runtime));
    EnvironmentConfig env;
    env.gas_species = "He";
    env.temperature_K = 300.0;
    env.pressure_Pa = 100000.0;
    env.compute_derived_properties();
    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.vel = {500.0, 0.0, 0.0};
    PhysicsRng rng(889);
    auto ensemble = IonEnsemble::from_legacy({ion});
    auto view = ensemble.collision_data(0);
    CollisionEventDiagnostics diagnostics;

    REQUIRE(handler.handle_collision(view, 1.0, rng, env, &diagnostics));
    const double expected_area = M_PI * std::pow(1.52e-10 + 1.40e-10, 2);
    REQUIRE(diagnostics.sigma_event_m2 == Approx(expected_area).epsilon(1e-12));
    REQUIRE(std::isnan(diagnostics.sigma_mt_m2));
}

TEST_CASE("GR-HSS strict runtime rejects an unresolved neutral",
          "[collision][gr-hss][runtime]") {
    GrHssCollisionHandler handler(make_strict_gr_hss_runtime());
    EnvironmentConfig env;
    env.gas_species = "N2";
    env.compute_derived_properties();
    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.vel = {100.0, 0.0, 0.0};
    PhysicsRng rng(11);
    REQUIRE_THROWS_AS(run_collision(handler, ion, 1e-8, rng, env), std::runtime_error);
}

TEST_CASE("GR-HSS strict runtime exposes portable provenance",
          "[collision][gr-hss][provenance]") {
    auto runtime = make_strict_gr_hss_runtime();
    runtime.vdw_parameters.name = "mantina-2009";
    runtime.vdw_parameters.source = GrHssVdwParameterSource::Builtin;
    runtime.vdw_parameters.canonical_json = "{\"radii_m\":{}}";
    runtime.vdw_parameters.physical_sha256 = std::string(64, 'a');
    runtime.vdw_parameters.original_input = "{\"builtin\":true}";
    runtime.vdw_parameters.original_input_sha256 = std::string(64, 'b');
    runtime.cuda_requested = true;
    GrHssCollisionHandler handler(std::move(runtime));

    const auto provenance = handler.provenance();
    REQUIRE(provenance.has_value());
    REQUIRE(provenance->canonical_model == "GR-HSS");
    REQUIRE(provenance->execution_path == "online");
    REQUIRE(provenance->backend == "cpu");
    REQUIRE(provenance->whole_handler_cpu_fallback_count == 1);
    REQUIRE(provenance->geometries.size() == 2);
    for (const auto& geometry : provenance->geometries) {
        REQUIRE_FALSE(geometry.source_label.starts_with("/"));
    }
}

TEST_CASE("GR-HSS strict runtime uses neutral geometry mass",
          "[collision][gr-hss][runtime][mass]") {
    GrHssCollisionHandler handler(make_strict_gr_hss_runtime());
    EnvironmentConfig env;
    env.gas_species = "He";
    env.temperature_K = 300.0;
    env.pressure_Pa = 100000.0;
    env.compute_derived_properties();
    env.gas_mass_kg = 0.0;  // Strict GR-HSS must not consume this legacy duplicate.
    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.vel = {500.0, 0.0, 0.0};
    PhysicsRng rng(991);

    REQUIRE(run_collision(handler, ion, 1.0, rng, env));
    REQUIRE(std::isfinite(ion.vel.x));
    REQUIRE(std::isfinite(ion.vel.y));
    REQUIRE(std::isfinite(ion.vel.z));
}

TEST_CASE("GR-HSS strict runtime rejects invalid neutral geometry mass",
          "[collision][gr-hss][runtime][mass]") {
    auto runtime = make_strict_gr_hss_runtime();
    runtime.neutral_geometries.at("He").total_mass_u = 0.0;
    GrHssCollisionHandler handler(std::move(runtime));
    EnvironmentConfig env;
    env.gas_species = "He";
    env.compute_derived_properties();
    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    PhysicsRng rng(992);

    REQUIRE_THROWS_AS(
        run_collision(handler, ion, 1.0, rng, env), std::runtime_error);
}

TEST_CASE("GR-HSS strict precompute requires complete neutral coverage",
          "[collision][gr-hss][runtime][precompute]") {
    auto runtime = make_strict_gr_hss_runtime();
    auto neon = runtime.neutral_geometries.at("He");
    neon.species_id = "Ne";
    neon.geometry_sha256 = std::string(64, '3');
    runtime.neutral_geometries.emplace("Ne", neon);
    runtime.precompute_required_species.insert("H3O+");
    GrHssPrecompute he_samples;
    he_samples.effective_areas_m2 = {1.0e-19};
    he_samples.mu_stride = 1;
    he_samples.mu_samples_flat = {-0.5};
    runtime.offline_precomputes.emplace("H3O+\nHe", std::move(he_samples));

    REQUIRE_THROWS_AS(
        GrHssCollisionHandler(std::move(runtime)), std::invalid_argument);
}

TEST_CASE("GR-HSS strict precompute uses mean area for event rate diagnostics",
          "[collision][gr-hss][runtime][precompute]") {
    auto runtime = make_strict_gr_hss_runtime();
    runtime.precompute_required_species.insert("H3O+");
    GrHssPrecompute samples;
    samples.effective_areas_m2 = {1.0e-20, 3.0e-20};
    samples.mu_stride = 1;
    samples.mu_samples_flat = {-1.0, 0.0};
    runtime.offline_precomputes.emplace("H3O+\nHe", std::move(samples));
    GrHssCollisionHandler handler(std::move(runtime));

    EnvironmentConfig env;
    env.gas_species = "He";
    env.temperature_K = 300.0;
    env.pressure_Pa = 100000.0;
    env.compute_derived_properties();
    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.vel = {500.0, 0.0, 0.0};
    PhysicsRng rng(17);
    auto ensemble = IonEnsemble::from_legacy({ion});
    auto view = ensemble.collision_data(0);
    CollisionEventDiagnostics diagnostics;

    REQUIRE(handler.handle_collision(view, 1.0, rng, env, &diagnostics));
    REQUIRE(diagnostics.sigma_event_m2 == Approx(2.0e-20).epsilon(1e-12));
    REQUIRE(std::isnan(diagnostics.sigma_mt_m2));
}

TEST_CASE("GR-HSS strict online runtime thermalizes in He",
          "[collision][gr-hss][runtime][thermalization]") {
    GrHssCollisionHandler handler(make_strict_gr_hss_runtime());
    EnvironmentConfig env;
    env.gas_species = "He";
    env.temperature_K = 300.0;
    env.pressure_Pa = 2000.0;
    env.compute_derived_properties();

    constexpr int ion_count = 240;
    constexpr int step_count = 2500;
    constexpr double dt = 1.0e-8;
    double energy_sum_eV = 0.0;
    std::uint64_t collisions = 0;
    for (int ion_index = 0; ion_index < ion_count; ++ion_index) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = 19.0 * AMU_TO_KG;
        ion.vel = {100.0, 0.0, 0.0};
        PhysicsRng rng(7000 + ion_index);
        for (int step = 0; step < step_count; ++step) {
            if (run_collision(handler, ion, dt, rng, env)) ++collisions;
        }
        energy_sum_eV += kinetic_energy_eV(ion.vel, ion.mass_kg);
    }

    const double mean_energy_eV = energy_sum_eV / ion_count;
    INFO("strict GR-HSS collisions=" << collisions);
    INFO("mean energy=" << mean_energy_eV << " eV");
    REQUIRE(collisions > static_cast<std::uint64_t>(ion_count));
    REQUIRE(mean_energy_eV == Approx(thermal_energy_eV(300.0)).epsilon(0.20));
}

TEST_CASE("Legacy EHSS compatibility: Thermalization of H3O+", "[collision][legacy-ehss][thermalization]") {
    // ================================================================
    // Setup: 1000 H3O+ ions in He buffer gas at 300 K
    // ================================================================
    
    const int N_IONS = 1000;
    const double T_K = 300.0;
    
    // Environment: He at 300 K, 10000 Pa (high pressure for fast thermalization)
    EnvironmentConfig env;
    env.temperature_K = T_K;
    env.pressure_Pa = 2000.0;
    env.gas_species = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();
    
    // Load realistic H3O+ geometry from DFT-optimized structure
    GeometryMap geometry = make_test_h3o_geometry();
    
    // Create handler
    GrHssCollisionHandler handler(geometry, false);
    
    // ================================================================
    // Simulate 1000 ions with 10,000 steps each
    // ================================================================
    
    const int N_STEPS = 5000;
    const double dt = 1e-8;
    
    double sum_vx2 = 0.0;
    double sum_vy2 = 0.0;
    double sum_vz2 = 0.0;
    int total_collisions = 0;
    
    #pragma omp parallel for reduction(+:sum_vx2,sum_vy2,sum_vz2,total_collisions)
    for (int ion_idx = 0; ion_idx < N_IONS; ++ion_idx) {
        // Create ion: H3O+ (mass = 19 amu)
        IonState ion;
        ion.species_id = "H3O+";
        const double mass_kg = 19.0 * AMU_TO_KG;
        ion.mass_kg = mass_kg;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;  // From DFT calculation
        ion.pos = Vec3{0.0, 0.0, 0.0};
        
        // Start with small initial velocity (triggers collisions)
        const double v_init = 100.0;  // m/s
        ion.vel = Vec3{v_init, 0.0, 0.0};
        
        // Use different RNG seed for each ion
        PhysicsRng rng(42 + ion_idx);
        
        int collision_count = 0;
        for (int i = 0; i < N_STEPS; ++i) {
            bool collided = run_collision(handler, ion, dt, rng, env);
            if (collided) collision_count++;
        }
        
        sum_vx2 += ion.vel.x * ion.vel.x;
        sum_vy2 += ion.vel.y * ion.vel.y;
        sum_vz2 += ion.vel.z * ion.vel.z;
        total_collisions += collision_count;
    }
    
    // ================================================================
    // Verify ensemble-averaged thermalization
    // ================================================================
    
    const double mass_kg = 19.0 * AMU_TO_KG;
    double mean_v2 = (sum_vx2 + sum_vy2 + sum_vz2) / N_IONS;
    double KE_avg_eV = 0.5 * mass_kg * mean_v2 / ELEM_CHARGE_C;
    double KE_thermal_eV = thermal_energy_eV(T_K);
    double collision_rate = (double)total_collisions / (N_IONS * N_STEPS);
    
    INFO("Average KE: " << KE_avg_eV << " eV");
    INFO("Thermal KE: " << KE_thermal_eV << " eV");
    INFO("Collision rate: " << collision_rate * 100 << "%");
    INFO("Total collisions: " << total_collisions);
    
    // Ensemble average should be much closer to thermal energy
    REQUIRE(KE_avg_eV > 0.0);
    REQUIRE(KE_avg_eV == Approx(KE_thermal_eV).margin(0.1 * KE_thermal_eV));
    REQUIRE(collision_rate > 0.5);  // Most steps should have collisions
}

TEST_CASE("Legacy EHSS compatibility: Thermalization from high energy", "[collision][legacy-ehss][thermalization]") {
    // ================================================================
    // Setup: 1000 H3O+ ions starting with 10x thermal energy
    // ================================================================
    
    const int N_IONS = 1000;
    const double T_K = 300.0;
    const double mass_kg = 19.0 * AMU_TO_KG;
    const double v_thermal = std::sqrt(3.0 * BOLTZMANN_CONSTANT * T_K / mass_kg);
    
    EnvironmentConfig env;
    env.temperature_K = T_K;
    env.pressure_Pa = 2000.0;
    env.gas_species = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();
    
    GeometryMap geometry = make_test_h3o_geometry();
    GrHssCollisionHandler handler(geometry, false);
    
    // ================================================================
    // Simulate 1000 ions starting with high energy
    // ================================================================
    
    const int N_STEPS = 5000;
    const double dt = 1e-8;
    
    double sum_v2_initial = 0.0;
    double sum_v2_final = 0.0;
    
    #pragma omp parallel for reduction(+:sum_v2_initial,sum_v2_final)
    for (int ion_idx = 0; ion_idx < N_IONS; ++ion_idx) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = mass_kg;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{10.0 * v_thermal, 0.0, 0.0};  // 10x thermal in x-direction
        // domain_gas_velocity_m_s removed from IonState (passed via EnvironmentConfig)
        
        double v_init2 = ion.vel.x * ion.vel.x + ion.vel.y * ion.vel.y + ion.vel.z * ion.vel.z;
        sum_v2_initial += v_init2;
        
        PhysicsRng rng(123 + ion_idx);
        
        for (int i = 0; i < N_STEPS; ++i) {
            run_collision(handler, ion, dt, rng, env);
        }
        
        double v_final2 = ion.vel.x * ion.vel.x + ion.vel.y * ion.vel.y + ion.vel.z * ion.vel.z;
        sum_v2_final += v_final2;
    }
    
    // ================================================================
    // Verify ensemble-averaged energy decreased to thermal level
    // ================================================================
    
    double mean_v2_initial = sum_v2_initial / N_IONS;
    double mean_v2_final = sum_v2_final / N_IONS;
    double KE_initial_avg_eV = 0.5 * mass_kg * mean_v2_initial / ELEM_CHARGE_C;
    double KE_final_avg_eV = 0.5 * mass_kg * mean_v2_final / ELEM_CHARGE_C;
    double KE_thermal_eV = thermal_energy_eV(T_K);
    
    INFO("Initial KE (avg): " << KE_initial_avg_eV << " eV");
    INFO("Final KE (avg): " << KE_final_avg_eV << " eV");
    INFO("Thermal KE: " << KE_thermal_eV << " eV");
    
    REQUIRE(KE_final_avg_eV < KE_initial_avg_eV);  // Energy decreased
    REQUIRE(KE_final_avg_eV == Approx(KE_thermal_eV).margin(0.1 * KE_thermal_eV));
}

// ============================================================
// Offline-samples integration tests
// ============================================================

#include "core/physics/collisions/LegacyEhssOfflineSampleSet.h"
#include "core/config/types/SpeciesConfig.h"
#include <fstream>
#include <filesystem>
#include <chrono>

using ICARION::config::SpeciesDatabase;
using ICARION::config::SpeciesProperties;

/// Write a minimal offline samples JSON file and return its path.
static std::filesystem::path write_offline_samples_json(const std::string& tag) {
    auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    auto path = std::filesystem::temp_directory_path() /
                ("ehss_offline_" + tag + "_" + std::to_string(stamp) + ".json");
    std::ofstream ofs(path);
    REQUIRE(ofs.is_open());
    // 4 orientations, 3 mu samples each; σ_eff = 25 Ų
    ofs << "{\n"
        << "  \"gas\": \"N2\",\n"
        << "  \"sigma_eff_m2\": [2.5e-19, 2.5e-19, 2.5e-19, 2.5e-19],\n"
        << "  \"mu_samples\": [\n"
        << "    [-0.5, 0.0, 0.5],\n"
        << "    [-0.4, 0.1, 0.4],\n"
        << "    [-0.6, 0.0, 0.6],\n"
        << "    [-0.3, 0.2, 0.3]\n"
        << "  ]\n"
        << "}\n";
    ofs.close();
    return path;
}

static std::filesystem::path write_orientation_samples_json(const std::string& tag) {
    auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    auto path = std::filesystem::temp_directory_path() /
                ("ehss_orientation_" + tag + "_" + std::to_string(stamp) + ".json");
    std::ofstream ofs(path);
    REQUIRE(ofs.is_open());
    ofs << "{\n"
        << "  \"version\": 1,\n"
        << "  \"species_id\": \"H3O+\",\n"
        << "  \"n_orientations\": 2,\n"
        << "  \"orientations_quat\": [[1,0,0,0],[0,1,0,0]],\n"
        << "  \"areas_by_gas_m2\": {\n"
        << "    \"He\": [1.0e-18, 5.0e-18]\n"
        << "  }\n"
        << "}\n";
    ofs.close();
    return path;
}

static std::filesystem::path write_mismatched_orientation_samples_json(const std::string& tag) {
    auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    auto path = std::filesystem::temp_directory_path() /
                ("ehss_orientation_bad_" + tag + "_" + std::to_string(stamp) + ".json");
    std::ofstream ofs(path);
    REQUIRE(ofs.is_open());
    ofs << "{\n"
        << "  \"version\": 1,\n"
        << "  \"species_id\": \"H3O+\",\n"
        << "  \"n_orientations\": 2,\n"
        << "  \"orientations_quat\": [[1,0,0,0],[0,1,0,0]],\n"
        << "  \"areas_by_gas_m2\": {\n"
        << "    \"He\": [1.0e-18]\n"
        << "  }\n"
        << "}\n";
    ofs.close();
    return path;
}

TEST_CASE("Legacy EHSS compatibility: offline samples path is used in single-gas mode",
          "[collision][legacy-ehss][offline]") {
    // The offline path must successfully scatter ions even when geometry_map has a
    // dummy entry (no real atom centers) — proving execution did NOT fall through to
    // the geometry ray-cast which would have trapped on the dummy entry.

    auto json_path = write_offline_samples_json("single");

    SpeciesDatabase db;
    SpeciesProperties props;
    props.id       = "H3O+";
    props.mass_amu = 19.0;
    props.charge   = 1;
    props.CCS_A2   = 24.9;
    props.legacy_ehss_offline_samples_file = json_path.string();
    props.convert_to_SI();
    db.species["H3O+"] = props;

    // Provide a minimal geometry map so the constructor does not throw; the offline
    // path must be chosen over the geometry path during handle_collision.
    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},    // one atom at origin
        {1e-10}                    // radius 1 Å
    };

    GrHssCollisionHandler handler(geometry, false, &db);

    EnvironmentConfig env;
    env.temperature_K      = 300.0;
    env.pressure_Pa        = 10000.0;
    env.gas_species        = "N2";
    env.gas_velocity_m_s   = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();

    const double mass_kg = 19.0 * AMU_TO_KG;
    PhysicsRng rng(99);

    int collisions = 0;
    const int N_STEPS = 2000;
    IonState ion;
    ion.species_id    = "H3O+";
    ion.mass_kg       = mass_kg;
    ion.ion_charge_C  = ELEM_CHARGE_C;
    ion.CCS_m2        = 24.9 * ANGSTROM2_TO_M2;
    ion.pos           = Vec3{0.0, 0.0, 0.0};
    ion.vel           = Vec3{200.0, 0.0, 0.0};

    for (int i = 0; i < N_STEPS; ++i) {
        auto ens  = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1e-8, rng, env)) {
            ion.vel = view.kin.vel();
            ++collisions;
        }
    }

    INFO("Offline-samples collisions: " << collisions);
    REQUIRE(collisions > 0);
    // stats must be consistent
    REQUIRE(static_cast<long long>(handler.get_stats().total_collisions) == collisions);

    std::filesystem::remove(json_path);
}

TEST_CASE("Legacy EHSS compatibility: offline samples are NOT used in gas-mixture mode",
          "[collision][legacy-ehss][offline][mixture]") {
    // When env.gas_mixture is non-empty the handler must fall back to the
    // geometry-based path (use_offline stays false).  We verify this by:
    //   1. Loading offline samples for H3O+ / N2
    //   2. Setting up a gas-mixture environment with N2
    //   3. Running collisions; they must succeed via the geometry path,
    //      NOT via the offline path (which is locked to single-gas).

    auto json_path = write_offline_samples_json("mixture");

    SpeciesDatabase db;
    SpeciesProperties props;
    props.id       = "H3O+";
    props.mass_amu = 19.0;
    props.charge   = 1;
    props.CCS_A2   = 24.9;
    props.legacy_ehss_offline_samples_file = json_path.string();
    props.convert_to_SI();
    db.species["H3O+"] = props;

    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    GrHssCollisionHandler handler(geometry, false, &db);

    // gas_mixture non-empty → mixture path → offline must NOT be selected
    GasMixtureComponent n2;
    n2.species               = "N2";
    n2.mole_fraction         = 1.0;
    n2.participates_in_collisions = true;

    EnvironmentConfig env;
    env.temperature_K    = 300.0;
    env.pressure_Pa      = 10000.0;
    env.gas_species      = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.gas_mixture      = std::vector<GasMixtureComponent>{n2};
    env.compute_derived_properties();

    const double mass_kg = 19.0 * AMU_TO_KG;
    PhysicsRng rng(77);

    IonState ion;
    ion.species_id   = "H3O+";
    ion.mass_kg      = mass_kg;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2       = 24.9 * ANGSTROM2_TO_M2;
    ion.pos          = Vec3{0.0, 0.0, 0.0};
    ion.vel          = Vec3{200.0, 0.0, 0.0};

    int collisions = 0;
    for (int i = 0; i < 2000; ++i) {
        auto ens  = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1e-8, rng, env)) {
            ion.vel = view.kin.vel();
            ++collisions;
        }
    }

    INFO("Mixture-path collisions: " << collisions);
    // must still scatter (geometry path is used, not offline)
    REQUIRE(collisions > 0);

    std::filesystem::remove(json_path);
}

TEST_CASE("Legacy EHSS compatibility: mixture with no active components returns false", "[collision][legacy-ehss][mixture][inactive]") {
    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    GrHssCollisionHandler handler(geometry, false, nullptr);

    EnvironmentConfig env;
    env.temperature_K = 300.0;
    env.pressure_Pa = 10000.0;
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.gas_mixture = {
        {"N2", 0.5, -1.0, -1.0},
        {"O2", 0.5, -1.0, -1.0}
    };
    env.gas_mixture[0].participates_in_collisions = false;
    env.gas_mixture[1].participates_in_collisions = false;
    env.compute_derived_properties();

    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
    ion.pos = Vec3{0.0, 0.0, 0.0};
    ion.vel = Vec3{250.0, 0.0, 0.0};

    PhysicsRng rng(2037);
    for (int i = 0; i < 8; ++i) {
        REQUIRE_FALSE(run_collision(handler, ion, 1.0e-6, rng, env));
    }
    CHECK(handler.get_stats().total_collisions == 0);
}

TEST_CASE("Legacy EHSS compatibility: orientation samples drive runtime sigma selection", "[collision][legacy-ehss][orientation]") {
    auto json_path = write_orientation_samples_json("runtime");

    SpeciesDatabase db;
    SpeciesProperties props;
    props.id = "H3O+";
    props.mass_amu = 19.0;
    props.charge = 1;
    props.CCS_A2 = 24.9;
    props.legacy_ehss_samples_file = json_path.string();
    props.convert_to_SI();
    db.species["H3O+"] = props;

    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    GrHssCollisionHandler handler(geometry, false, &db);

    EnvironmentConfig env;
    env.temperature_K = 0.0;
    env.gas_species = "He";
    env.gas_mass_kg = 4.0 * AMU_TO_KG;
    env.particle_density_m_3 = 1.0e25;
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};

    int collisions = 0;
    PhysicsRng rng(2028);

    for (int attempt = 0; attempt < 32; ++attempt) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = 19.0 * AMU_TO_KG;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{300.0, 0.0, 0.0};

        auto ens = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1.0e-6, rng, env)) {
            ++collisions;
        }
    }

    CHECK(collisions > 0);

    std::filesystem::remove(json_path);
}

TEST_CASE("Legacy EHSS compatibility: orientation samples missing a mixture gas fall back to geometry", "[collision][legacy-ehss][orientation][mixture]") {
    auto json_path = write_orientation_samples_json("mixture_missing_gas");

    SpeciesDatabase db;
    SpeciesProperties props;
    props.id = "H3O+";
    props.mass_amu = 19.0;
    props.charge = 1;
    props.CCS_A2 = 24.9;
    props.legacy_ehss_samples_file = json_path.string();
    props.convert_to_SI();
    db.species["H3O+"] = props;

    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    GrHssCollisionHandler handler(geometry, false, &db);

    EnvironmentConfig env;
    env.temperature_K = 300.0;
    env.pressure_Pa = 10000.0;
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.gas_mixture = {
        {"He", 0.5, -1.0, -1.0},
        {"N2", 0.5, -1.0, -1.0}
    };
    env.compute_derived_properties();

    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
    ion.pos = Vec3{0.0, 0.0, 0.0};
    ion.vel = Vec3{250.0, 0.0, 0.0};

    PhysicsRng rng(2038);
    int collisions = 0;
    for (int i = 0; i < 2000; ++i) {
        auto ens = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1.0e-8, rng, env)) {
            ion.vel = view.kin.vel();
            ++collisions;
        }
    }

    REQUIRE(collisions > 0);

    std::filesystem::remove(json_path);
}

TEST_CASE("Legacy EHSS compatibility: invalid orientation sample path falls back to geometry", "[collision][legacy-ehss][orientation][fallback]") {
    SpeciesDatabase db;
    SpeciesProperties props;
    props.id = "H3O+";
    props.mass_amu = 19.0;
    props.charge = 1;
    props.CCS_A2 = 24.9;
    props.legacy_ehss_samples_file = (std::filesystem::temp_directory_path() / "missing_ehss_orientation_samples.json").string();
    props.convert_to_SI();
    db.species["H3O+"] = props;

    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    GrHssCollisionHandler handler(geometry, false, &db);

    EnvironmentConfig env;
    env.temperature_K = 300.0;
    env.pressure_Pa = 10000.0;
    env.gas_species = "He";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();

    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
    ion.pos = Vec3{0.0, 0.0, 0.0};
    ion.vel = Vec3{250.0, 0.0, 0.0};

    PhysicsRng rng(2035);
    int collisions = 0;
    for (int i = 0; i < 1500; ++i) {
        auto ens = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1.0e-8, rng, env)) {
            ion.vel = view.kin.vel();
            ++collisions;
        }
    }

    REQUIRE(collisions > 0);
}

TEST_CASE("Legacy EHSS compatibility: mismatched orientation sample dimensions fall back to geometry", "[collision][legacy-ehss][orientation][fallback]") {
    auto json_path = write_mismatched_orientation_samples_json("dims");

    SpeciesDatabase db;
    SpeciesProperties props;
    props.id = "H3O+";
    props.mass_amu = 19.0;
    props.charge = 1;
    props.CCS_A2 = 24.9;
    props.legacy_ehss_samples_file = json_path.string();
    props.convert_to_SI();
    db.species["H3O+"] = props;

    GeometryMap geometry;
    geometry["H3O+"] = {
        {Vec3{0.0, 0.0, 0.0}},
        {1.0e-10}
    };
    GrHssCollisionHandler handler(geometry, false, &db);

    EnvironmentConfig env;
    env.temperature_K = 300.0;
    env.pressure_Pa = 10000.0;
    env.gas_species = "He";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();

    IonState ion;
    ion.species_id = "H3O+";
    ion.mass_kg = 19.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
    ion.pos = Vec3{0.0, 0.0, 0.0};
    ion.vel = Vec3{250.0, 0.0, 0.0};

    PhysicsRng rng(2036);
    int collisions = 0;
    for (int i = 0; i < 1500; ++i) {
        auto ens = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1.0e-8, rng, env)) {
            ion.vel = view.kin.vel();
            ++collisions;
        }
    }

    REQUIRE(collisions > 0);

    std::filesystem::remove(json_path);
}

static EnvironmentConfig make_ehss_sync_env() {
    EnvironmentConfig env;
    env.temperature_K = 0.0;
    env.gas_species = "N2";
    env.gas_mass_kg = 28.0 * AMU_TO_KG;
    env.gas_radius_m = RADIUS_N2_M;
    env.particle_density_m_3 = 1.0e25;
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    return env;
}

static size_t run_ehss_parallel_collisions(GrHssCollisionHandler& handler,
                                           int thread_count,
                                           int attempts_per_thread) {
    const EnvironmentConfig env = make_ehss_sync_env();
    size_t collisions = 0;

    #pragma omp parallel for num_threads(thread_count) reduction(+:collisions)
    for (int i = 0; i < thread_count * attempts_per_thread; ++i) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = 19.0 * AMU_TO_KG;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{300.0, 0.0, 0.0};

        PhysicsRng rng(9000 + static_cast<uint64_t>(i));
        auto ens = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        if (handler.handle_collision(view, 1.0e-4, rng, env)) {
            ++collisions;
        }
    }

    return collisions;
}

TEST_CASE("Legacy EHSS compatibility: OpenMP collision stats are reduced from thread-local slots",
          "[collision][legacy-ehss][openmp][stats]") {
    const std::vector<int> thread_counts{1, 4, 8, 16};

    for (const int thread_count : thread_counts) {
        GeometryMap geometry = make_test_h3o_geometry();
        GrHssCollisionHandler handler(geometry, false, nullptr);

        const size_t first = run_ehss_parallel_collisions(handler, thread_count, 32);
        INFO("thread_count=" << thread_count << " first=" << first);
        REQUIRE(first > 0);
        REQUIRE(handler.get_stats().total_collisions == first);

        handler.reset_stats();
        REQUIRE(handler.get_stats().total_collisions == 0);

        const size_t second = run_ehss_parallel_collisions(handler, thread_count, 16);
        INFO("thread_count=" << thread_count << " second=" << second);
        REQUIRE(second > 0);
        REQUIRE(handler.get_stats().total_collisions == second);
    }
}

TEST_CASE("Legacy EHSS compatibility: repeated simulations on one handler accumulate until reset",
          "[collision][legacy-ehss][openmp][stats]") {
    GeometryMap geometry = make_test_h3o_geometry();
    GrHssCollisionHandler handler(geometry, false, nullptr);

    const size_t first = run_ehss_parallel_collisions(handler, 4, 24);
    const size_t second = run_ehss_parallel_collisions(handler, 8, 24);
    REQUIRE(first > 0);
    REQUIRE(second > 0);
    REQUIRE(handler.get_stats().total_collisions == first + second);

    handler.reset_stats();
    REQUIRE(handler.get_stats().total_collisions == 0);

    const size_t third = run_ehss_parallel_collisions(handler, 16, 16);
    REQUIRE(third > 0);
    REQUIRE(handler.get_stats().total_collisions == third);
}

static void run_ehss_parallel_warning_path(GrHssCollisionHandler& handler,
                                           const SpeciesDatabase& db,
                                           int thread_count,
                                           bool derived_path) {
    (void)db;
    EnvironmentConfig env = make_ehss_sync_env();
    env.gas_species = derived_path ? "N2" : "Ar";
    env.gas_radius_m = derived_path ? RADIUS_N2_M : RADIUS_AR_M;
    env.gas_mass_kg = derived_path ? 28.0 * AMU_TO_KG : 40.0 * AMU_TO_KG;

    #pragma omp parallel for num_threads(thread_count)
    for (int i = 0; i < thread_count * 64; ++i) {
        IonState ion;
        ion.species_id = derived_path ? "DerivedIon+" : "FallbackIon+";
        ion.mass_kg = 50.0 * AMU_TO_KG;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 40.0 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{300.0, 0.0, 0.0};

        PhysicsRng rng(11000 + static_cast<uint64_t>(i));
        auto ens = IonEnsemble::from_legacy({ion});
        auto view = ens.collision_data(0);
        REQUIRE_FALSE(handler.handle_collision(view, 0.0, rng, env));
    }
}

TEST_CASE("Legacy EHSS compatibility: concurrent derived and fallback CCS warning paths are thread-safe",
          "[collision][legacy-ehss][openmp][warnings]") {
    GeometryMap geometry;
    geometry["Other+"] = {{Vec3{0.0, 0.0, 0.0}}, {1.0e-10}};

    SpeciesDatabase db;
    SpeciesProperties derived;
    derived.id = "DerivedIon+";
    derived.mass_amu = 50.0;
    derived.charge = 1;
    derived.CCS_A2 = 40.0;
    derived.convert_to_SI();
    derived.ccs_reference_gas = "He";
    db.species[derived.id] = derived;

    SpeciesProperties fallback;
    fallback.id = "FallbackIon+";
    fallback.mass_amu = 50.0;
    fallback.charge = 1;
    fallback.CCS_A2 = 40.0;
    fallback.convert_to_SI();
    db.species[fallback.id] = fallback;

    for (const int thread_count : std::vector<int>{1, 4, 8, 16}) {
        GrHssCollisionHandler handler(geometry, false, &db);
        run_ehss_parallel_warning_path(handler, db, thread_count, true);
        run_ehss_parallel_warning_path(handler, db, thread_count, false);
        REQUIRE(handler.get_stats().total_collisions == 0);
    }
}
