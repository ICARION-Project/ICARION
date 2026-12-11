// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/config/loader/ConfigLoader.h"
#include "core/config/utils/ConfigOverride.h"
#include "core/physics/reactions/StochasticReactionHandler.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <chrono>
#include <fstream>
#include <limits>

using namespace ICARION::config;
namespace {
struct Inputs {
    std::filesystem::path dir = std::filesystem::temp_directory_path() /
        ("icarion_config_corrections_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Inputs() {
        std::filesystem::create_directories(dir);
        write("a.json", R"({"species":{"R+":{"mass_amu":10,"charge":1,"CCS_A2":20,"mobility_cm2Vs":2}}})");
        write("b.json", R"({"species":{"R+":{"mass_amu":30,"charge":2,"CCS_A2":40,"mobility_cm2Vs":4},"S+":{"mass_amu":50,"charge":1,"CCS_A2":60,"mobility_cm2Vs":6}}})");
        write("ra.json", R"({"reactions":[{"id":"a","reactant":"R+","product":"R+","rate_constant":1}]})");
        write("rb.json", R"({"reactions":[{"id":"b","reactant":"R+","product":"S+","rate_constant":2}]})");
        write("invalid.json", "{ invalid JSON");
        write("run.json", R"({"simulation":{"total_time_s":1e-6,"dt_s":1e-8},
            "physics":{"collision_model":"NoCollisions","enable_reactions":true},
            "output":{},"species_database":"a.json","reaction_database":"ra.json",
            "ions":{"species":[{"id":"R+","count":1,"position":{"type":"point","center":[0,0,0.001]},"velocity":{"type":"fixed","value":[0,0,0]}}]},
            "domains":[{"name":"cell","instrument":"IMS","geometry":{"origin_m":[0,0,0],"length_m":0.05,"radius_m":0.01},"env":{"gas_species":"He","temperature_K":300,"pressure_Pa":200}}]})");
    }
    void write(const char* name, const std::string& value) const { std::ofstream(dir/name) << value; }
    ~Inputs() { std::error_code ec; std::filesystem::remove_all(dir, ec); }
};
FullConfig load_effective(const Inputs& inputs, const std::map<std::string,std::string>& overrides) {
#ifdef ICARION_TEST_ORIGINAL_DATABASE_OVERRIDE
    auto config = ConfigLoader::load(inputs.dir/"run.json");
#else
    auto config = ConfigLoader::load(inputs.dir/"run.json", overrides);
#endif
    ConfigOverride::apply(config, overrides);
    config.finalize_all();
    config.validate();
    return config;
}
}

TEST_CASE("Effective database selections precede loading and preserve all properties",
          "[config][corrections][databases]") {
    Inputs f;
    auto cfg = load_effective(f, {{"species_database",(f.dir/"b.json").string()},
        {"reaction_database",(f.dir/"rb.json").string()}});
    const auto& r = cfg.species_db.get("R+");
    CHECK(r.mass_amu == 30);
    CHECK(r.charge == 2);
    CHECK(r.CCS_A2.value() == 40);
    CHECK(r.mobility_cm2Vs.value() == 4);
    CHECK(cfg.reaction_db.reactions.front().id == "b");
    CHECK(cfg.reaction_db.reactions.front().rate_constant == 2);
    CHECK(cfg.species_db.has("S+")); // absent from A; reaction B is valid only with selected species B
    std::mt19937 initial_rng(42);
    auto ensemble = ICARION::core::IonEnsemble::from_legacy(cfg.generate_ions(initial_rng));
    ensemble.prepopulate_species_pool({"R+", "S+"});
    auto view = ensemble.reaction_data(0);
    ICARION::physics::PhysicsRng reaction_rng(42);
    ICARION::physics::StochasticReactionHandler handler;
    REQUIRE(handler.handle_reaction(view, 100, reaction_rng, cfg.reaction_db, cfg.species_db, cfg.domains[0].environment));
    CHECK(view.species_id() == "S+");
    CHECK(view.kin.get_mass() == cfg.species_db.get("S+").mass_kg);
    CHECK(view.kin.get_charge() == cfg.species_db.get("S+").charge_C);
    CHECK(view.get_CCS() == cfg.species_db.get("S+").CCS_m2);
    CHECK(view.get_mobility() == 6);
    const auto before_mass = r.mass_kg;
    cfg.finalize_all();
    CHECK(cfg.species_db.get("R+").mass_kg == before_mass);
}

TEST_CASE("Database aliases preserve canonical-key precedence", "[config][corrections][databases]") {
    Inputs f;
    auto cfg = load_effective(f, {{"database.species",(f.dir/"a.json").string()},
        {"species_database",(f.dir/"b.json").string()},
        {"database.reactions",(f.dir/"rb.json").string()}});
    CHECK(cfg.species_db.get("R+").mass_amu == 30);
    CHECK(cfg.reaction_db.reactions.front().id == "b");
}

TEST_CASE("Missing and invalid selected databases reject before execution",
          "[config][corrections][databases]") {
    Inputs f;
    for (const auto& key : {"species_database", "reaction_database"}) {
        for (const auto& file : {"missing.json", "invalid.json"}) {
            CAPTURE(key, file);
            CHECK_THROWS(load_effective(f, {{key,(f.dir/file).string()}}));
        }
    }
}

TEST_CASE("Late database relabelling cannot detach physical data from provenance",
          "[config][corrections][databases]") {
    Inputs f;
    auto cfg = ConfigLoader::load(f.dir/"run.json");
    CHECK_THROWS(ConfigOverride::apply(cfg, {{"species_database",(f.dir/"b.json").string()}}));
    CHECK(cfg.species_db.get("R+").mass_amu == 10);
}

TEST_CASE("Output schedules preserve valid samples and repeated finalization",
          "[config][corrections][schedule]") {
    SimulationConfig cfg;
    cfg.total_time_s = 10; cfg.dt_s = 1; cfg.write_interval = 3;
    cfg.compute_derived();
    CHECK(cfg.t_eval == std::vector<double>{0,3,6,9,10});
    cfg.compute_derived();
    CHECK(cfg.t_eval == std::vector<double>{0,3,6,9,10});
    cfg.write_interval = 2; cfg.compute_derived();
    CHECK(cfg.t_eval == std::vector<double>{0,2,4,6,8,10});
    cfg.write_interval = std::numeric_limits<int>::max(); cfg.compute_derived();
    CHECK(cfg.t_eval == std::vector<double>{0,10});
}

TEST_CASE("Nonpositive intervals reject before schedule mutation or allocation",
          "[config][corrections][schedule]") {
    for (int interval : {0,-1}) {
        SimulationConfig cfg;
        cfg.t_eval = {123}; cfg.write_interval = interval;
        CHECK_FALSE(cfg.validate().valid);
        CHECK_THROWS_WITH(cfg.compute_derived(), Catch::Matchers::ContainsSubstring("write_interval must be positive"));
        CHECK(cfg.t_eval == std::vector<double>{123});
        FullConfig full;
        ConfigOverride::apply(full, {{"simulation.write_interval",std::to_string(interval)}});
        CHECK_THROWS_WITH(full.finalize_all(), Catch::Matchers::ContainsSubstring("write_interval must be positive"));
    }
}

TEST_CASE("Schedule arithmetic handles the int boundary and rejects unrepresentable counts",
          "[config][corrections][schedule]") {
    SimulationConfig cfg;
    cfg.dt_s = 1; cfg.total_time_s = std::numeric_limits<int>::max();
    cfg.write_interval = std::numeric_limits<int>::max();
    cfg.compute_derived();
    CHECK(cfg.t_eval == std::vector<double>{0,static_cast<double>(std::numeric_limits<int>::max())});
    cfg.total_time_s += 1;
    CHECK_THROWS_WITH(cfg.compute_derived(), Catch::Matchers::ContainsSubstring("supported step count"));
    cfg.dt_s = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS(cfg.compute_derived());
}
