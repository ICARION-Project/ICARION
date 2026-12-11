// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file benchmark_soa_performance.cpp
 * @brief Timing controls for legacy-to-SoA conversion versus an existing SoA input.
 * Both arms use the same production SoA SimulationEngine; no AoS solver speedup
 * or cache/bandwidth improvement is inferred from these measurements.
 */

#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>
#include "core/integrator/SimulationEngine.h"
#include "core/types/IonEnsemble.h"
#include "core/physics/forces/ForceRegistry.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/config/types/FullConfig.h"
#include <chrono>
#include <iostream>
#include <filesystem>
#include <atomic>
#include <stdexcept>

using namespace ICARION;
using namespace ICARION::integrator;
using namespace ICARION::core;
using namespace ICARION::config;
using namespace ICARION::physics;

namespace {
class BenchmarkDirectory {
public:
    BenchmarkDirectory() {
        static std::atomic<unsigned> sequence{0};
        for (unsigned attempt = 0; attempt < 128; ++attempt) {
            path_ = std::filesystem::temp_directory_path() /
                ("icarion_soa_bench_" + std::to_string(
                    std::chrono::steady_clock::now().time_since_epoch().count()) +
                 "_" + std::to_string(sequence.fetch_add(1)));
            if (std::filesystem::create_directory(path_)) return;
        }
        throw std::runtime_error("Cannot reserve private benchmark directory");
    }
    ~BenchmarkDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    BenchmarkDirectory(const BenchmarkDirectory&) = delete;
    BenchmarkDirectory& operator=(const BenchmarkDirectory&) = delete;
    const std::filesystem::path& path() const { return path_; }
private:
    std::filesystem::path path_;
};

// Each engine owns its DomainManager/model; a non-owning registry must never
// survive that engine and be reused by a later invocation.
std::vector<std::shared_ptr<ForceRegistry>> make_registries(const FullConfig& config) {
    return {std::make_shared<ForceRegistry>(config.domains[0])};
}
}

FullConfig create_benchmark_config(const std::filesystem::path& directory) {
    FullConfig cfg;
    
    cfg.simulation.total_time_s = 1e-5;   // 10 μs
    cfg.simulation.dt_s = 1e-9;           // 1 ns (10000 steps)
    cfg.simulation.write_interval = 1000;
    cfg.simulation.enable_openmp = false;  // Single-core test
    cfg.simulation.rng_seed = 42;
    cfg.simulation.enable_safety_logging = false;
    
    DomainConfig domain;
    domain.instrument = Instrument::IMS;
    domain.geometry.length_m = 0.1;
    domain.geometry.radius_m = 0.01;
    domain.environment.temperature_K = 300.0;
    domain.environment.pressure_Pa = 101325.0;
    domain.environment.gas_species = "N2";
    domain.environment.compute_derived_properties();
    cfg.domains.push_back(domain);
    
    cfg.output.folder = directory.string();
    std::filesystem::create_directories(cfg.output.folder);
    cfg.output.trajectory_file = "bench_trajectory.h5";
    cfg.output.print_progress = false;
    
    return cfg;
}

std::vector<IonState> create_benchmark_ions(size_t count) {
    std::vector<IonState> ions;
    ions.reserve(count);
    
    for (size_t i = 0; i < count; ++i) {
        IonState ion;
        ion.pos = Vec3{0.0, 0.0, 0.001 + 0.0001 * i};
        ion.vel = Vec3{10.0 * (i % 10), 10.0 * ((i / 10) % 10), 100.0};
        ion.mass_kg = 29.0 * 1.66054e-27;
        ion.ion_charge_C = 1.602e-19;
        ion.reduced_mobility_cm2_Vs = 2.0;
        ion.CCS_m2 = 1e-19;
        ion.species_id = "N2H+";
        ion.active = true;
        ion.born = true;
        ion.t = 0.0;
        ions.push_back(ion);
    }
    
    return ions;
}

TEST_CASE("SoA Performance Benchmark - 100 ions", "[.benchmark][soa]") {
    BenchmarkDirectory directory;
    auto config = create_benchmark_config(directory.path());
    auto integrator = std::make_shared<RK4Strategy>();
    
    const size_t n_ions = 100;
    auto ions_aos = create_benchmark_ions(n_ions);
    auto ions_soa_init = ions_aos;
    auto ensemble = IonEnsemble::from_legacy(ions_soa_init);
    
    BENCHMARK("legacy input conversion + SoA engine") {
        std::filesystem::remove(directory.path() / config.output.trajectory_file);
        auto registries = make_registries(config);
        SimulationEngine engine(config, registries, integrator);
        auto ions_copy = IonEnsemble::from_legacy(ions_aos);
        auto res = engine.run(ions_copy);
        return res.size();
    };
    
    BENCHMARK("SoA input copy + SoA engine") {
        std::filesystem::remove(directory.path() / config.output.trajectory_file);
        auto registries = make_registries(config);
        SimulationEngine engine(config, registries, integrator);
        auto ensemble_copy = ensemble;
        auto res = engine.run(ensemble_copy);
        return res.size();
    };
}

TEST_CASE("SoA Performance Benchmark - 1000 ions", "[.benchmark][soa]") {
    BenchmarkDirectory directory;
    auto config = create_benchmark_config(directory.path());
    auto integrator = std::make_shared<RK4Strategy>();
    
    const size_t n_ions = 1000;
    auto ions_aos = create_benchmark_ions(n_ions);
    auto ions_soa_init = ions_aos;
    auto ensemble = IonEnsemble::from_legacy(ions_soa_init);
    
    BENCHMARK("legacy input conversion + SoA engine") {
        std::filesystem::remove(directory.path() / config.output.trajectory_file);
        auto registries = make_registries(config);
        SimulationEngine engine(config, registries, integrator);
        auto ions_copy = IonEnsemble::from_legacy(ions_aos);
        auto res = engine.run(ions_copy);
        return res.size();
    };
    
    BENCHMARK("SoA input copy + SoA engine") {
        std::filesystem::remove(directory.path() / config.output.trajectory_file);
        auto registries = make_registries(config);
        SimulationEngine engine(config, registries, integrator);
        auto ensemble_copy = ensemble;
        auto res = engine.run(ensemble_copy);
        return res.size();
    };
}

TEST_CASE("Manual Performance Test", "[soa][performance]") {
    std::cout << "\n=== Production SoA input-path timings ===" << std::endl;
    
    BenchmarkDirectory directory;
    auto config = create_benchmark_config(directory.path());
    auto integrator = std::make_shared<RK4Strategy>();
    
    for (size_t n_ions : {100, 500, 1000}) {
        // fresh output file per run to avoid HDF5 append issues
        std::filesystem::remove(std::filesystem::path(config.output.folder) / config.output.trajectory_file);
        auto ions_aos = create_benchmark_ions(n_ions);
        auto ions_soa_init = ions_aos;
        auto ensemble = IonEnsemble::from_legacy(ions_soa_init);
        
        // Use a monotonic clock for CI stability; high_resolution_clock may alias
        // a non-steady wall clock on some platforms.
        std::weak_ptr<ForceRegistry> registry_lifetime;
        auto start_aos = std::chrono::steady_clock::now();
        {
            auto registries = make_registries(config);
            registry_lifetime = registries.front();
            SimulationEngine engine(config, registries, integrator);
            auto ions_copy = IonEnsemble::from_legacy(ions_aos);
            auto result = engine.run(ions_copy);
        }
        REQUIRE(registry_lifetime.expired());
        auto end_aos = std::chrono::steady_clock::now();
        auto duration_aos = std::chrono::duration<double, std::milli>(end_aos - start_aos);
        
        // SoA timing
        std::filesystem::remove(std::filesystem::path(config.output.folder) / config.output.trajectory_file);
        auto start_soa = std::chrono::steady_clock::now();
        {
            auto registries = make_registries(config);
            registry_lifetime = registries.front();
            SimulationEngine engine(config, registries, integrator);
            auto ensemble_copy = ensemble;
            auto result = engine.run(ensemble_copy);
        }
        REQUIRE(registry_lifetime.expired());
        auto end_soa = std::chrono::steady_clock::now();
        auto duration_soa = std::chrono::duration<double, std::milli>(end_soa - start_soa);
        
        REQUIRE(duration_aos.count() > 0.0);
        REQUIRE(duration_soa.count() > 0.0);

        double timing_ratio = duration_aos.count() / duration_soa.count();
        
        std::cout << "\n" << n_ions << " ions:" << std::endl;
        std::cout << "  legacy conversion + SoA engine: " << duration_aos.count() << " ms" << std::endl;
        std::cout << "  SoA copy + SoA engine: " << duration_soa.count() << " ms" << std::endl;
        std::cout << "  input-path timing ratio (same solver): " << timing_ratio << "x" << std::endl;
        
        REQUIRE(timing_ratio > 0.0);
    }
    
    std::cout << "\n===================================\n" << std::endl;
}
