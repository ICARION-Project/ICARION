// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file benchmark_openmp_soa.cpp
 * @brief OpenMP timings for two input paths into the same SoA engine.
 * 
 * Compares conversion inside/outside the timed interval. Neither arm is an AoS
 * solver; these timings do not demonstrate elimination of false sharing.
 */

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <H5Cpp.h>
#include "core/integrator/SimulationEngine.h"
#include "core/types/IonState.h"
#include "core/types/IonEnsemble.h"
#include "core/config/types/FullConfig.h"
#include "core/physics/forces/ForceRegistry.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include <chrono>
#include <iostream>
#include <omp.h>
#include <unistd.h>
#include <sstream>
#include <filesystem>
#include <algorithm>
#include <array>
#include <iomanip>
#include <optional>

using namespace ICARION;
using namespace ICARION::integrator;
using namespace ICARION::core;
using namespace ICARION::config;

// Create test configuration with OpenMP enabled
static FullConfig create_openmp_config() {
    FullConfig cfg;
    
    // Simulation settings
    cfg.simulation.total_time_s = 5e-6;  // 5 μs; nominal 5000 steps plus the floating-point residual batch
    cfg.simulation.dt_s = 1e-9;          // 1 ns
    cfg.simulation.write_interval = 10000;  // First and final snapshots remain inside engine.run()
    cfg.simulation.enable_openmp = true;
    cfg.simulation.rng_seed = 42;
    cfg.simulation.enable_safety_logging = false;
    
    // Single domain
    DomainConfig domain;
    domain.instrument = Instrument::IMS;
    domain.geometry.length_m = 0.1;
    domain.geometry.radius_m = 0.01;
    
    domain.environment.temperature_K = 300.0;
    domain.environment.pressure_Pa = 101325.0;
    domain.environment.gas_species = "N2";
    domain.environment.compute_derived_properties();
    
    cfg.domains.push_back(domain);
    
    // Output settings
    std::ostringstream folder;
    folder << "/tmp/openmp_bench_" << getpid();
    cfg.output.folder = folder.str();
    std::filesystem::create_directories(cfg.output.folder);
    cfg.output.trajectory_file = "openmp_test.h5";
    cfg.output.print_progress = false;
    
    return cfg;
}

// Create test ions
static std::vector<IonState> create_test_ions(size_t n) {
    std::vector<IonState> ions;
    for (size_t i = 0; i < n; ++i) {
        IonState ion;
        ion.pos = {
            0.00004 * (static_cast<int>(i % 100) - 50),
            0.00004 * (static_cast<int>((i / 100) % 100) - 50),
            0.02 + 0.06 * static_cast<double>(i) / static_cast<double>(n)
        };
        ion.vel = {100.0, 0.0, 0.0};
        ion.mass_kg = 3.0e-26;
        ion.ion_charge_C = 1.6e-19;
        ion.CCS_m2 = 1.5e-18;
        ion.reduced_mobility_cm2_Vs = 2.0;
        ion.species_id = "H3O+";
        ion.birth_time_s = 0.0;
        ion.current_domain_index = 0;
        ion.history_index = static_cast<int>(i);
        ion.t = 0.0;
        ion.active = true;
        ion.born = true;
        ions.push_back(ion);
    }
    return ions;
}


// Both input paths use the same zero-force RK4 engine. Only the legacy path
// includes IonEnsemble::from_legacy in its elapsed interval.
static double benchmark_threads(size_t n_ions, int n_threads, bool legacy_input,
                                const std::string& sample,
                                std::optional<IonEnsemble>& serial_reference) {
    static_assert(std::chrono::steady_clock::is_steady);
    omp_set_num_threads(n_threads);

    auto config = create_openmp_config();
    // Preserve each measured arm's completion and trajectory evidence.
    config.output.folder += "/" + sample;
    std::filesystem::create_directories(config.output.folder);
    const auto ions = create_test_ions(n_ions);
    auto force_registry = std::make_shared<physics::ForceRegistry>(config.domains[0]);
    auto integrator = std::make_shared<RK4Strategy>();
    SimulationEngine engine(config, {force_registry}, integrator);

    // Membership belongs to DomainManager. Cached domain indices are not proof
    // that an initial position is supported.
    for (size_t i = 0; i < ions.size(); ++i) {
        CAPTURE(sample, i);
        REQUIRE(ions[i].born);
        REQUIRE(ions[i].active);
        REQUIRE(engine.get_domain_manager().find_domain_index(ions[i].pos) >= 0);
    }

    // Observe the actual team after engine construction, outside the timer.
    // Dynamic resizing would invalidate a requested-thread scaling comparison.
    REQUIRE(omp_get_dynamic() == 0);
    int actual_threads = 0;
    #pragma omp parallel
    {
        #pragma omp single
        actual_threads = omp_get_num_threads();
    }
    REQUIRE(actual_threads == n_threads);

    IonEnsemble ensemble;
    IonEnsemble result;
    std::chrono::steady_clock::time_point start, end;
    if (legacy_input) {
        start = std::chrono::steady_clock::now();
        ensemble = IonEnsemble::from_legacy(ions);
        result = engine.run(ensemble);
        end = std::chrono::steady_clock::now();
    } else {
        ensemble = IonEnsemble::from_legacy(ions);
        start = std::chrono::steady_clock::now();
        result = engine.run(ensemble);
        end = std::chrono::steady_clock::now();
    }
    const double duration_ms = std::chrono::duration<double, std::milli>(end - start).count();
    REQUIRE(duration_ms > 0.0);

    // Postconditions are deliberately outside the measured interval. The
    // position/velocity margin follows test_simulation_engine_soa.cpp.
    REQUIRE(result.size() == n_ions);
    REQUIRE(engine.steps_completed() == 5001); // Qualified floating-point residual batch.
    REQUIRE(engine.collision_events_total() == 0);
    for (size_t i = 0; i < result.size(); ++i) {
        CAPTURE(sample, i);
        REQUIRE(result.born_data()[i] != 0);
        REQUIRE(result.is_active(i));
        REQUIRE(result.death_time(i) == -1.0); // IonEnsemble's unterminated sentinel.
        REQUIRE(result.field_boundary_status(i) ==
                static_cast<std::uint8_t>(NumericalFieldBoundaryCode::None));
        REQUIRE(result.time(i) == Catch::Approx(config.simulation.total_time_s).epsilon(1e-12));
        const auto expected = ions[i].pos + ions[i].vel * config.simulation.total_time_s;
        const auto pos = result.get_pos(i);
        const auto vel = result.get_vel(i);
        REQUIRE(pos.x == Catch::Approx(expected.x).margin(1e-12));
        REQUIRE(pos.y == Catch::Approx(expected.y).margin(1e-12));
        REQUIRE(pos.z == Catch::Approx(expected.z).margin(1e-12));
        REQUIRE(vel.x == Catch::Approx(ions[i].vel.x).margin(1e-12));
        REQUIRE(vel.y == Catch::Approx(ions[i].vel.y).margin(1e-12));
        REQUIRE(vel.z == Catch::Approx(ions[i].vel.z).margin(1e-12));
        if (serial_reference) {
            // Identical per-ion arithmetic must give identical one-/multi-worker
            // states for this deterministic zero-force fixture.
            const auto reference_pos = serial_reference->get_pos(i);
            const auto reference_vel = serial_reference->get_vel(i);
            REQUIRE(pos.x == reference_pos.x);
            REQUIRE(pos.y == reference_pos.y);
            REQUIRE(pos.z == reference_pos.z);
            REQUIRE(vel.x == reference_vel.x);
            REQUIRE(vel.y == reference_vel.y);
            REQUIRE(vel.z == reference_vel.z);
            REQUIRE(result.time(i) == serial_reference->time(i));
            REQUIRE(result.domain_index(i) == serial_reference->domain_index(i));
        }
    }
    if (!serial_reference) {
        REQUIRE(n_threads == 1);
        serial_reference = result;
    }

    H5::H5File output(config.output.folder + "/" + config.output.trajectory_file,
                      H5F_ACC_RDONLY);
    int success = 0;
    unsigned long long active_ions = 0;
    double final_time = 0.0;
    output.openDataSet("/metadata/completion/success").read(&success, H5::PredType::NATIVE_INT);
    output.openDataSet("/metadata/completion/active_ions").read(
        &active_ions, H5::PredType::NATIVE_ULLONG);
    output.openDataSet("/metadata/completion/final_time_s").read(
        &final_time, H5::PredType::NATIVE_DOUBLE);
    REQUIRE(success == 1);
    REQUIRE(active_ions == n_ions);
    REQUIRE(final_time == Catch::Approx(config.simulation.total_time_s).epsilon(1e-12));

    std::cout << "SAMPLE " << sample << " requested=" << n_threads
              << " actual=" << actual_threads << " ms=" << std::setprecision(17)
              << duration_ms << " initial_supported=" << n_ions
              << " final_active=" << active_ions << " steps=" << engine.steps_completed()
              << " completion=" << success << " state_verified=1\n" << std::flush;
    return duration_ms;
}

TEST_CASE("OpenMP SoA Scaling", "[soa][openmp][.performance]") {
    const size_t N_IONS = 20000;
    const int max_threads = omp_get_max_threads();
    const std::array<std::array<int, 3>, 3> orders{{{{1, 2, 4}}, {{2, 4, 1}}, {{4, 1, 2}}}};
    std::array<std::array<double, 3>, 3> samples{};
    std::optional<IonEnsemble> serial_reference;

    std::cout << "\n=== Ballistic SoA engine scaling ===\n"
              << "Particles: " << N_IONS << "; initial maximum threads: " << max_threads
              << "\nSoA timer: engine.run, including initialization and HDF5 output.\n"
              << "Legacy timer: input conversion plus the same engine.run.\n" << std::flush;
    for (size_t round = 0; round < orders.size(); ++round) {
        for (const int threads : orders[round]) {
            const size_t column = threads == 1 ? 0 : (threads == 2 ? 1 : 2);
            const auto sample = "soa-round" + std::to_string(round + 1) + "-threads" +
                                std::to_string(threads);
            samples[column][round] = benchmark_threads(
                N_IONS, threads, false, sample, serial_reference);
        }
    }
    // Exactly three measured values per count; no discarded warmup or best-of.
    std::array<double, 3> medians{};
    for (size_t column = 0; column < samples.size(); ++column) {
        auto sorted = samples[column];
        std::sort(sorted.begin(), sorted.end());
        medians[column] = sorted[1];
        std::cout << "MEDIAN threads=" << orders[0][column] << " ms="
                  << std::setprecision(17) << medians[column] << '\n';
    }
    const double speedup_2 = medians[0] / medians[1];
    const double speedup_4 = medians[0] / medians[2];
    const double eff_2 = (speedup_2 / 2.0) * 100.0;
    const double eff_4 = (speedup_4 / 4.0) * 100.0;

    if (max_threads >= 8) {
        const double time_8 = benchmark_threads(
            N_IONS, 8, false, "soa-optional-threads8", serial_reference);
        std::cout << "Optional 8-thread speedup: " << medians[0] / time_8 << '\n';
    }
    const double legacy_1 = benchmark_threads(
        N_IONS, 1, true, "legacy-threads1", serial_reference);
    const double legacy_4 = benchmark_threads(
        N_IONS, 4, true, "legacy-threads4", serial_reference);
    std::cout << "RESULT speedup2=" << speedup_2 << " efficiency2_percent=" << eff_2
              << " speedup4=" << speedup_4 << " efficiency4_percent=" << eff_4
              << " legacy_speedup4=" << legacy_1 / legacy_4 << '\n' << std::flush;

    REQUIRE(speedup_4 > 0.8);
    REQUIRE(eff_4 > 20.0);
}
