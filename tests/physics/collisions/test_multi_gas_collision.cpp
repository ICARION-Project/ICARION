// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <atomic>
#include <thread>

#include "core/physics/collisions/HSSCollisionHandler.h"
#include "core/config/types/EnvironmentConfig.h"
#include "core/config/types/SpeciesConfig.h"
#include "core/physics/collisions/EHSSCollisionHandler.h"
#include "core/physics/collisions/geometryUtils.h"
#include "core/types/IonEnsemble.h"
#include "utils/constants.h"

using Catch::Approx;
using namespace ICARION;
using ICARION::physics::PhysicsRng;

namespace {

bool run_collision(physics::ICollisionHandler& handler,
                   IonState& ion,
                   double dt,
                   PhysicsRng& rng,
                   const config::EnvironmentConfig& env) {
    auto ensemble = core::IonEnsemble::from_legacy({ion});
    auto view = ensemble.collision_data(0);
    bool res = handler.handle_collision(view, dt, rng, env);
    ion.vel = view.kin.vel();
    return res;
}

size_t count_collisions(physics::HSSCollisionHandler& handler,
                        const config::EnvironmentConfig& env,
                        int trials,
                        uint64_t seed,
                        double dt) {
    PhysicsRng rng(seed);
    IonState ion;
    ion.species_id = "X+";
    ion.mass_kg = 28.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 1.0e-18;
    ion.vel = Vec3{200.0, 0.0, 0.0};

    size_t collisions = 0;
    for (int i = 0; i < trials; ++i) {
        IonState ion_copy = ion;
        if (run_collision(handler, ion_copy, dt, rng, env)) {
            collisions++;
        }
    }
    return collisions;
}

TEST_CASE("EHSS throws on missing geometry", "[collision][ehss][safety]") {
    physics::GeometryMap empty_geom;
    REQUIRE_THROWS(physics::EHSSCollisionHandler(empty_geom, false, nullptr));
}

TEST_CASE("EHSS v1.0.2 rejects gas mixtures", "[collision][ehss][safety]") {
    config::SpeciesDatabase db;
    config::SpeciesProperties sp;
    sp.id = "X+";
    sp.mass_amu = 28.0;
    sp.charge = 1;
    sp.CCS_m2 = 1.0e-18;
    sp.ccs_ehss_m2["N2"] = 1.0e-18;
    sp.ccs_ehss_m2["O2"] = 2.0e-18;
    db.species[sp.id] = sp;

    // Minimal geometry (unused because CCS_EHSS available)
    physics::GeometryMap geom;
    geom["X+"] = physics::GeometryData{{Vec3{0,0,0}}, {1e-10}};
    physics::EHSSCollisionHandler handler(geom, false, &db);
    PhysicsRng rng(123);

    IonState ion;
    ion.species_id = "X+";
    ion.mass_kg = sp.mass_amu * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = sp.CCS_m2;
    ion.vel = Vec3{500.0, 0.0, 0.0};

    config::EnvironmentConfig env;
    env.pressure_Pa = 100.0;
    env.temperature_K = 300.0;
    env.gas_mixture = {
        {"N2", 0.5, -1.0, -1.0},
        {"O2", 0.5, -1.0, -1.0}
    };
    env.compute_derived_properties();

    REQUIRE_THROWS_WITH(
        run_collision(handler, ion, 1e-7, rng, env),
        Catch::Matchers::ContainsSubstring("does not support gas mixtures")
    );
}

TEST_CASE("EHSS v1.0.2 rejects non-He buffer gas", "[collision][ehss][safety]") {
    physics::GeometryMap geom;
    physics::GeometryData gd;
    gd.first.push_back(Vec3{0, 0, 0});
    gd.second.push_back(1e-10);
    geom["Y+"] = gd;

    physics::EHSSCollisionHandler handler(geom, false, nullptr);
    PhysicsRng rng(7);

    IonState ion;
    ion.species_id = "Y+";
    ion.mass_kg = 28.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 1.0e-18;
    ion.vel = Vec3{500.0, 0.0, 0.0};

    config::EnvironmentConfig env;
    env.pressure_Pa = 100.0;
    env.temperature_K = 300.0;
    env.gas_species = "N2";
    env.compute_derived_properties();

    REQUIRE_THROWS_WITH(
        run_collision(handler, ion, 1e-7, rng, env),
        Catch::Matchers::ContainsSubstring("require a future rigid multi-site neutral geometry")
    );
}

TEST_CASE("EHSS runtime accepts supported monatomic gases", "[collision][ehss][ssot]") {
    physics::GeometryMap geom;
    geom["C+"] = physics::GeometryData{
        {Vec3{0, 0, 0}},
        {get_ehss_additive_vdw_ion_radius_m("C")}
    };
    physics::EHSSCollisionHandler handler(geom, false, nullptr);
    PhysicsRng rng(9);

    for (const auto gas : {"He", "Ne", "Ar", "Kr", "Xe"}) {
        IonState ion;
        ion.species_id = "C+";
        ion.mass_kg = 12.0 * AMU_TO_KG;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 1.0e-18;
        ion.vel = Vec3{500.0, 0.0, 0.0};

        config::EnvironmentConfig env;
        env.pressure_Pa = 100.0;
        env.temperature_K = 300.0;
        env.gas_species = gas;
        env.compute_derived_properties();
        REQUIRE_NOTHROW(run_collision(handler, ion, 0.0, rng, env));
    }
}

}  // namespace

TEST_CASE("HSS uses gas-specific CCS map in mixture", "[collision][multigas]") {
    config::SpeciesDatabase db;
    config::SpeciesProperties sp;
    sp.id = "X+";
    sp.mass_amu = 28.0;
    sp.charge = 1;
    sp.CCS_m2 = 1.0e-18;
    sp.ccs_hss_m2["N2"] = 1.0e-18;
    sp.ccs_hss_m2["O2"] = 2.0e-18;  // larger CCS in O2
    db.species[sp.id] = sp;

    physics::HSSCollisionHandler handler(false, &db);
    PhysicsRng rng(1234);

    IonState ion;
    ion.species_id = "X+";
    ion.mass_kg = sp.mass_amu * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = sp.CCS_m2;
    ion.vel = Vec3{1000.0, 0.0, 0.0};

    config::EnvironmentConfig env;
    env.pressure_Pa = 1000.0;  // lower pressure to keep rates reasonable
    env.temperature_K = 300.0;
    env.gas_mixture = {
        {"N2", 0.75, 1.0e-18, -1.0},
        {"O2", 0.25, 1.0e-18, -1.0}
    };
    env.compute_derived_properties();

    const int trials = 20000;
    int collisions = 0;
    for (int i = 0; i < trials; ++i) {
        IonState ion_copy = ion;
        bool occurred = run_collision(handler, ion_copy, 1e-7, rng, env);
        if (occurred) {
            collisions++;
        }
    }

    auto stats_map = handler.collisions_by_species();
    double n2 = static_cast<double>(stats_map["N2"]);
    double o2 = static_cast<double>(stats_map["O2"]);
    double total = n2 + o2;

    REQUIRE(collisions > 0);
    REQUIRE(total == Approx(collisions));

    double frac_o2 = (total > 0.0) ? o2 / total : 0.0;
    // Expect weighting ~ f_i * sigma_i: N2 0.75*1 vs O2 0.25*2 → O2 weight ~0.4
    REQUIRE(frac_o2 == Approx(0.4).margin(0.1));
}

TEST_CASE("HSS throws when mixture has no sigma", "[collision][multigas][safety]") {
    physics::HSSCollisionHandler handler(false, nullptr);
    PhysicsRng rng(42);

    IonState ion;
    ion.mass_kg = 28.0 * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 0.0;  // force missing sigma
    ion.vel = Vec3{1000.0, 0.0, 0.0};

    config::EnvironmentConfig env;
    env.pressure_Pa = 1000.0;
    env.temperature_K = 300.0;
    env.gas_mixture = {{"N2", 1.0, -1.0, -1.0}};
    env.compute_derived_properties();

    REQUIRE_THROWS(run_collision(handler, ion, 1e-7, rng, env));
}

TEST_CASE("HSS mixture thermalization proxy via collision counts", "[collision][multigas][thermalization]") {
    config::SpeciesDatabase db;
    config::SpeciesProperties sp;
    sp.id = "X+";
    sp.mass_amu = 28.0;
    sp.charge = 1;
    sp.CCS_m2 = 1.0e-18;
    db.species[sp.id] = sp;

    physics::HSSCollisionHandler handler(false, &db);

    config::EnvironmentConfig env_n2;
    env_n2.pressure_Pa = 100.0;
    env_n2.temperature_K = 300.0;
    env_n2.gas_mixture = {{"N2", 1.0, 1.0e-18, -1.0}};
    env_n2.compute_derived_properties();

    config::EnvironmentConfig env_o2 = env_n2;
    env_o2.gas_mixture = {{"O2", 1.0, 2.0e-18, -1.0}};
    env_o2.compute_derived_properties();

    config::EnvironmentConfig env_mix = env_n2;
    env_mix.gas_mixture = {{"N2", 0.5, 1.0e-18, -1.0}, {"O2", 0.5, 2.0e-18, -1.0}};
    env_mix.compute_derived_properties();

    const int trials = 20000;
    const double dt = 1e-8;
    size_t c_n2 = count_collisions(handler, env_n2, trials, 1, dt);
    size_t c_o2 = count_collisions(handler, env_o2, trials, 2, dt);

    handler.reset_stats();
    size_t c_mix = count_collisions(handler, env_mix, trials, 3, dt);
    auto stats_map = handler.collisions_by_species();
    const double mix_n2 = static_cast<double>(stats_map["N2"]);
    const double mix_o2 = static_cast<double>(stats_map["O2"]);
    const double mix_total = mix_n2 + mix_o2;

    INFO("c_n2=" << c_n2 << ", c_o2=" << c_o2 << ", c_mix=" << c_mix
                 << ", mix_N2=" << mix_n2 << ", mix_O2=" << mix_o2);

    REQUIRE(c_o2 > c_n2);
    REQUIRE(c_mix > 0);
    REQUIRE(mix_total == Approx(static_cast<double>(c_mix)).margin(0.1 * c_mix));
    REQUIRE(mix_o2 > mix_n2);
    const double frac_o2 = mix_o2 / mix_total;
    REQUIRE(frac_o2 == Approx(2.0 / 3.0).margin(0.15));
}

TEST_CASE("HSS ignores non-participating mixture components", "[collision][multigas][flags]") {
    config::SpeciesDatabase db;
    config::SpeciesProperties sp;
    sp.id = "X+";
    sp.mass_amu = 28.0;
    sp.charge = 1;
    sp.CCS_m2 = 1.0e-18;
    sp.ccs_hss_m2["N2"] = 1.0e-18;
    sp.ccs_hss_m2["O2"] = 8.0e-18;
    db.species[sp.id] = sp;

    physics::HSSCollisionHandler handler(false, &db);
    PhysicsRng rng(2026);

    IonState ion;
    ion.species_id = "X+";
    ion.mass_kg = sp.mass_amu * AMU_TO_KG;
    ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = sp.CCS_m2;
    ion.vel = Vec3{900.0, 0.0, 0.0};

    config::EnvironmentConfig env;
    env.pressure_Pa = 600.0;
    env.temperature_K = 300.0;
    env.gas_mixture = {
        {"N2", 0.5, -1.0, -1.0},
        {"O2", 0.5, -1.0, -1.0}
    };
    env.gas_mixture[0].participates_in_collisions = true;
    env.gas_mixture[1].participates_in_collisions = false;
    env.compute_derived_properties();

    int collisions = 0;
    const int trials = 12000;
    for (int i = 0; i < trials; ++i) {
        IonState ion_copy = ion;
        if (run_collision(handler, ion_copy, 1e-7, rng, env)) {
            collisions++;
        }
    }

    const auto by_species = handler.collisions_by_species();
    const double n2 = static_cast<double>(by_species.count("N2") ? by_species.at("N2") : 0UL);
    const double o2 = static_cast<double>(by_species.count("O2") ? by_species.at("O2") : 0UL);

    REQUIRE(collisions > 0);
    REQUIRE(n2 == Approx(static_cast<double>(collisions)));
    REQUIRE(o2 == Approx(0.0));
}

TEST_CASE("HSS missing-CCS warning cache is stable under concurrent access", "[collision][hss][threading]") {
    config::SpeciesDatabase db;
    config::SpeciesProperties sp;
    sp.id = "X+";
    sp.mass_amu = 28.0;
    sp.charge = 1;
    sp.CCS_m2 = 1.0e-18;  // fallback sigma path
    db.species[sp.id] = sp;

    physics::HSSCollisionHandler handler(false, &db);

    config::EnvironmentConfig env;
    env.pressure_Pa = 1000.0;
    env.temperature_K = 300.0;
    env.gas_mixture = {{"N2", 1.0, -1.0, -1.0}};  // no explicit sigma in mixture
    env.compute_derived_properties();

    const int n_threads = 8;
    const int calls_per_thread = 2000;
    std::atomic<int> call_count{0};
    std::atomic<int> collision_count{0};

    auto worker = [&](uint64_t seed) {
        PhysicsRng rng(seed);
        IonState ion;
        ion.species_id = "X+";
        ion.mass_kg = 28.0 * AMU_TO_KG;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 1.0e-18;
        ion.vel = Vec3{250.0, 0.0, 0.0};

        for (int i = 0; i < calls_per_thread; ++i) {
            IonState ion_copy = ion;
            const bool collided = run_collision(handler, ion_copy, 0.0, rng, env);
            call_count.fetch_add(1, std::memory_order_relaxed);
            if (collided) {
                collision_count.fetch_add(1, std::memory_order_relaxed);
            }
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t) {
        threads.emplace_back(worker, static_cast<uint64_t>(12345 + t));
    }
    for (auto& th : threads) {
        th.join();
    }

    REQUIRE(call_count.load(std::memory_order_relaxed) == n_threads * calls_per_thread);
    REQUIRE(collision_count.load(std::memory_order_relaxed) == 0);
    REQUIRE(handler.get_stats().total_collisions == 0);
    REQUIRE(handler.collisions_by_species().empty());
}
