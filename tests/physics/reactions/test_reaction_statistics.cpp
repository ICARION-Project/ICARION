// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_test_macros.hpp>
#include "core/physics/reactions/StochasticReactionHandler.h"
#include "core/physics/reactions/GPUReactionHandler.h"
#include "utils/constants.h"
#include <atomic>
#include <thread>
#ifdef HAVE_OPENMP
#include <omp.h>
#endif

using namespace ICARION;
namespace {
struct ReactionFixture {
    config::ReactionDatabase reactions;
    config::SpeciesDatabase species;
    config::EnvironmentConfig env;
    IonState ion;
    ReactionFixture() {
        config::Reaction r;
        r.id = "A_to_B"; r.reactant = "A+"; r.product = "B+";
        r.rate_constant = 1e9;
        reactions.reactions.push_back(r);
        config::SpeciesProperties a;
        a.mass_amu = 10; a.mass_kg = 10 * AMU_TO_KG;
        a.charge = 1; a.charge_C = ELEM_CHARGE_C;
        a.CCS_m2 = 10e-20; a.mobility_m2Vs = 2e-4;
        species.species["A+"] = a;
        auto b = a; b.mass_amu = 20; b.mass_kg = 20 * AMU_TO_KG;
        species.species["B+"] = b;
        env.temperature_K = 300; env.particle_density_m_3 = 1e25;
        ion.species_id = "A+"; ion.mass_kg = a.mass_kg;
        ion.ion_charge_C = a.charge_C; ion.CCS_m2 = a.CCS_m2;
        ion.reduced_mobility_cm2_Vs = 2;
        ion.pos = {0.001, 0.002, 0.003}; ion.vel = {1, 2, 3};
        ion.active = true; ion.born = true;
    }
    core::IonEnsemble ensemble(size_t n, bool product_slot, bool legacy) const {
        auto b = ion; b.species_id = "B+";
        if (legacy) {
            std::vector<IonState> ions(n, ion);
            if (product_slot) ions.push_back(b);
            return core::IonEnsemble::from_legacy(ions);
        }
        core::IonEnsemble result;
        result.resize(n + (product_slot ? 1 : 0));
        for (size_t i = 0; i < n; ++i) result.apply_ion_state(i, ion);
        if (product_slot) result.apply_ion_state(n, b);
        return result;
    }
};
size_t react(physics::IReactionHandler& handler, core::IonEnsemble& ensemble,
             size_t n, int threads, const ReactionFixture& f) {
    size_t accepted = 0;
#ifndef HAVE_OPENMP
    (void)threads;
#endif
    #pragma omp parallel num_threads(threads) reduction(+:accepted)
    {
        physics::PhysicsRng rng(123);
        #pragma omp for schedule(guided,64)
        for (size_t i = 0; i < n; ++i) {
            auto view = ensemble.reaction_data(i);
            accepted += handler.handle_reaction(view, 1e-6, rng, f.reactions, f.species, f.env);
        }
    }
    return accepted;
}
}

TEST_CASE("Reaction counters accumulate exactly across workers, state interfaces and reset",
          "[reaction][statistics][openmp]") {
    const ReactionFixture f;
    constexpr size_t n = 20000;
    for (bool legacy : {false, true}) {
        for (int threads : {1, 2, 4, 8}) {
            CAPTURE(legacy, threads);
            physics::StochasticReactionHandler handler;
            REQUIRE(handler.get_stats().total_reactions == 0);
            REQUIRE(handler.get_stats().failed_lookups == 0);
            for (size_t round = 1; round <= 2; ++round) {
                auto good = f.ensemble(n, true, legacy);
                REQUIRE(react(handler, good, n, threads, f) == n);
                auto bad = f.ensemble(n, false, legacy); // product absent from prepared pool
                REQUIRE(react(handler, bad, n, threads, f) == 0);
                const auto stats = handler.get_stats();
                REQUIRE(stats.total_reactions == n * round);
                REQUIRE(stats.failed_lookups == n * round);
                REQUIRE(stats.average_reaction_rate == 0.0); // existing uncomputed field
                REQUIRE(handler.get_stats().total_reactions == stats.total_reactions);
                for (size_t i = 0; i < n; ++i) {
                    const auto ion = good.ion_state(i);
                    REQUIRE(ion.species_id == "B+");
                    REQUIRE(ion.mass_kg == f.species.get("B+").mass_kg);
                    REQUIRE(ion.pos.x == f.ion.pos.x);
                    REQUIRE(ion.pos.y == f.ion.pos.y);
                    REQUIRE(ion.pos.z == f.ion.pos.z);
                    REQUIRE(ion.vel.x == f.ion.vel.x);
                    REQUIRE(ion.vel.y == f.ion.vel.y);
                    REQUIRE(ion.vel.z == f.ion.vel.z);
                    REQUIRE(bad.reaction_data(i).species_id() == "A+");
                }
            }
            handler.reset_stats();
            REQUIRE(handler.get_stats().total_reactions == 0);
            REQUIRE(handler.get_stats().failed_lookups == 0);
            auto next = f.ensemble(n, true, legacy);
            REQUIRE(react(handler, next, n, threads, f) == n);
            REQUIRE(handler.get_stats().total_reactions == n);
            REQUIRE(handler.get_stats().failed_lookups == 0);
        }
    }
}

TEST_CASE("Reaction statistics may be retrieved during updates", "[reaction][statistics][openmp]") {
    const ReactionFixture f;
    constexpr size_t n = 100000;
    auto ions = f.ensemble(n, true, false);
    physics::StochasticReactionHandler handler;
    std::atomic<bool> done{false};
    bool monotonic = true;
    std::thread observer([&] {
        size_t previous = 0;
        while (!done.load(std::memory_order_acquire)) {
            auto stats = handler.get_stats();
            monotonic = monotonic && stats.total_reactions >= previous && stats.total_reactions <= n;
            previous = stats.total_reactions;
        }
    });
    const auto accepted = react(handler, ions, n, 4, f);
    done.store(true, std::memory_order_release);
    observer.join();
    REQUIRE(accepted == n);
    REQUIRE(monotonic);
    REQUIRE(handler.get_stats().total_reactions == n);
}

#ifndef ICARION_USE_GPU
TEST_CASE("GPU-aware reaction wrapper reports and resets corrected CPU fallback statistics",
          "[reaction][statistics][fallback]") {
    const ReactionFixture f;
    constexpr size_t n = 20000;
    physics::GPUReactionHandler handler(std::make_unique<physics::StochasticReactionHandler>(),
                                        false, 42, 0);
    auto ions = f.ensemble(n, true, true);
    REQUIRE(react(handler, ions, n, 4, f) == n);
    REQUIRE(handler.get_stats().total_reactions == n);
    handler.reset_stats();
    REQUIRE(handler.get_stats().total_reactions == 0);
}
#endif

TEST_CASE("Failed reaction lookups are counted exactly across workers", "[reaction][statistics][openmp]") {
    const ReactionFixture f;
    constexpr size_t n = 200000;
    physics::StochasticReactionHandler handler;
    auto ions = f.ensemble(n, false, false);
    REQUIRE(react(handler, ions, n, 4, f) == 0);
    REQUIRE(handler.get_stats().failed_lookups == n);
    REQUIRE(handler.get_stats().total_reactions == 0);
}

TEST_CASE("Missing database entries retain existing diagnostic semantics without lost counts",
          "[reaction][statistics][openmp]") {
    ReactionFixture f;
    f.species.species.erase("B+");
    constexpr size_t n = 20000;
    physics::StochasticReactionHandler handler;
    auto ions = f.ensemble(n, true, true);
    // Existing direct-handler behavior accepts the call but retains A+ when lookup fails.
    // Production configuration validation requires products in the database.
    REQUIRE(react(handler, ions, n, 4, f) == n);
    REQUIRE(handler.get_stats().failed_lookups == n);
    REQUIRE(handler.get_stats().total_reactions == n);
    for (size_t i = 0; i < n; ++i) REQUIRE(ions.reaction_data(i).species_id() == "A+");
    handler.reset_stats();
    REQUIRE(handler.get_stats().failed_lookups == 0);
}
