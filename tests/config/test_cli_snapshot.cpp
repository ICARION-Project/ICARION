// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/config/utils/ConfigOverride.h"
#include "core/config/conversion/EnumMapper.h"
#include "core/config/loader/OutputConfigLoader.h"
#include <catch2/catch_test_macros.hpp>
#include <filesystem>
using namespace ICARION::config;

TEST_CASE("Every supported override records the value used by runtime", "[config][snapshot]") {
    SECTION("simulation.dt_s") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.dt_s", "2e-8"}}, &snapshot);
        CHECK(snapshot["simulation"]["dt_s"] == Json::Value(2e-08));
        CHECK(Json::Value(cfg.simulation.dt_s) == Json::Value(2e-08));
    }
    SECTION("simulation.timestep") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.timestep", "2e-8"}}, &snapshot);
        CHECK(snapshot["simulation"]["dt_s"] == Json::Value(2e-08));
        CHECK(Json::Value(cfg.simulation.dt_s) == Json::Value(2e-08));
    }
    SECTION("simulation.total_time_s") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.total_time_s", "2e-6"}}, &snapshot);
        CHECK(snapshot["simulation"]["total_time_s"] == Json::Value(2e-06));
        CHECK(Json::Value(cfg.simulation.total_time_s) == Json::Value(2e-06));
    }
    SECTION("simulation.total_time") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.total_time", "2e-6"}}, &snapshot);
        CHECK(snapshot["simulation"]["total_time_s"] == Json::Value(2e-06));
        CHECK(Json::Value(cfg.simulation.total_time_s) == Json::Value(2e-06));
    }
    SECTION("simulation.write_interval") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.write_interval", "7"}}, &snapshot);
        CHECK(snapshot["simulation"]["write_interval"] == Json::Value(7));
        CHECK(Json::Value(cfg.simulation.write_interval) == Json::Value(7));
    }
    SECTION("simulation.rng_seed") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.rng_seed", "19"}}, &snapshot);
        CHECK(snapshot["simulation"]["rng_seed"] == Json::Value(Json::UInt64(19)));
        CHECK(Json::Value(Json::UInt64(cfg.simulation.rng_seed)) == Json::Value(Json::UInt64(19)));
    }
    SECTION("simulation.seed") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.seed", "19"}}, &snapshot);
        CHECK(snapshot["simulation"]["rng_seed"] == Json::Value(Json::UInt64(19)));
        CHECK(Json::Value(Json::UInt64(cfg.simulation.rng_seed)) == Json::Value(Json::UInt64(19)));
    }
    SECTION("simulation.integrator") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.integrator", "RK45"}}, &snapshot);
        CHECK(snapshot["simulation"]["integrator"] == Json::Value("RK45"));
        CHECK(Json::Value(cfg.simulation.integrator) == Json::Value("RK45"));
    }
    SECTION("simulation.rk45_min_step_s") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.rk45_min_step_s", "1e-12"}}, &snapshot);
        CHECK(snapshot["simulation"]["rk45_min_step_s"] == Json::Value(1e-12));
        CHECK(Json::Value(cfg.simulation.rk45_min_step_s) == Json::Value(1e-12));
    }
    SECTION("simulation.enable_gpu") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.enable_gpu", "yes"}}, &snapshot);
        CHECK(snapshot["simulation"]["enable_gpu"] == Json::Value(true));
        CHECK(Json::Value(cfg.simulation.enable_gpu) == Json::Value(true));
    }
    SECTION("simulation.enable_openmp") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"simulation.enable_openmp", "yes"}}, &snapshot);
        CHECK(snapshot["simulation"]["enable_openmp"] == Json::Value(true));
        CHECK(Json::Value(cfg.simulation.enable_openmp) == Json::Value(true));
    }
    SECTION("physics.collision_model") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.collision_model", "HSS"}}, &snapshot);
        CHECK(snapshot["physics"]["collision_model"] == Json::Value("HSS"));
        CHECK(Json::Value(EnumMapper::collision_model_to_string(cfg.physics.collision_model)) == Json::Value("HSS"));
    }
    SECTION("physics.enable_reactions") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.enable_reactions", "true"}}, &snapshot);
        CHECK(snapshot["physics"]["enable_reactions"] == Json::Value(true));
        CHECK(Json::Value(cfg.physics.enable_reactions) == Json::Value(true));
    }
    SECTION("physics.enable_space_charge") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.enable_space_charge", "true"}}, &snapshot);
        CHECK(snapshot["physics"]["enable_space_charge"] == Json::Value(true));
        CHECK(Json::Value(cfg.physics.enable_space_charge) == Json::Value(true));
    }
    SECTION("physics.enable_space_charge_gpu") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.enable_space_charge_gpu", "true"}}, &snapshot);
        CHECK(snapshot["physics"]["enable_space_charge_gpu"] == Json::Value(true));
        CHECK(Json::Value(cfg.physics.enable_space_charge_gpu) == Json::Value(true));
    }
    SECTION("physics.enable_ou_thermalization") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.enable_ou_thermalization", "true"}}, &snapshot);
        CHECK(snapshot["physics"]["enable_ou_thermalization"] == Json::Value(true));
        CHECK(Json::Value(cfg.physics.enable_ou_thermalization) == Json::Value(true));
    }
    SECTION("physics.collision_multi_event_mode") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.collision_multi_event_mode", "true"}}, &snapshot);
        CHECK(snapshot["physics"]["collision_multi_event_mode"] == Json::Value(true));
        CHECK(Json::Value(cfg.physics.collision_multi_event_mode) == Json::Value(true));
    }
    SECTION("physics.space_charge_model") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.space_charge_model", "direct"}}, &snapshot);
        CHECK(snapshot["physics"]["space_charge_model"] == Json::Value("direct"));
        CHECK(Json::Value(cfg.physics.space_charge_model) == Json::Value("direct"));
    }
    SECTION("physics.collision_max_events_per_step") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.collision_max_events_per_step", "3"}}, &snapshot);
        CHECK(snapshot["physics"]["collision_max_events_per_step"] == Json::Value(3));
        CHECK(Json::Value(cfg.physics.collision_max_events_per_step) == Json::Value(3));
    }
    SECTION("physics.collision_subcycles_per_step") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.collision_subcycles_per_step", "3"}}, &snapshot);
        CHECK(snapshot["physics"]["collision_subcycles_per_step"] == Json::Value(3));
        CHECK(Json::Value(cfg.physics.collision_subcycles_per_step) == Json::Value(3));
    }
    SECTION("physics.ipm_orientation_mode") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.ipm_orientation_mode", "fixed"}}, &snapshot);
        CHECK(snapshot["physics"]["ipm_orientation_mode"] == Json::Value("fixed"));
        CHECK(Json::Value(cfg.physics.ipm_orientation_mode) == Json::Value("fixed"));
    }
    SECTION("physics.ipm_fixed_orientation_index") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.ipm_fixed_orientation_index", "2"}}, &snapshot);
        CHECK(snapshot["physics"]["ipm_fixed_orientation_index"] == Json::Value(2));
        CHECK(Json::Value(cfg.physics.ipm_fixed_orientation_index) == Json::Value(2));
    }
    SECTION("physics.ipm_vrel_log_prefix") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.ipm_vrel_log_prefix", "path with spaces"}}, &snapshot);
        CHECK(snapshot["physics"]["ipm_vrel_log_prefix"] == Json::Value("path with spaces"));
        CHECK(Json::Value(cfg.physics.ipm_vrel_log_prefix) == Json::Value("path with spaces"));
    }
    SECTION("physics.ipm_momentum_log_prefix") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"physics.ipm_momentum_log_prefix", "path with spaces"}}, &snapshot);
        CHECK(snapshot["physics"]["ipm_momentum_log_prefix"] == Json::Value("path with spaces"));
        CHECK(Json::Value(cfg.physics.ipm_momentum_log_prefix) == Json::Value("path with spaces"));
    }
    SECTION("output.folder") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.folder", "output folder"}}, &snapshot);
        CHECK(snapshot["output"]["folder"] == Json::Value("output folder"));
        CHECK(Json::Value(cfg.output.folder) == Json::Value("output folder"));
    }
    SECTION("output.trajectory_file") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.trajectory_file", "file.h5"}}, &snapshot);
        CHECK(snapshot["output"]["trajectory_file"] == Json::Value("file.h5"));
        CHECK(Json::Value(cfg.output.trajectory_file) == Json::Value("file.h5"));
    }
    SECTION("output.file") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.file", "file.h5"}}, &snapshot);
        CHECK(snapshot["output"]["trajectory_file"] == Json::Value("file.h5"));
        CHECK(Json::Value(cfg.output.trajectory_file) == Json::Value("file.h5"));
    }
    SECTION("output.trajectory_mode") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.trajectory_mode", "minimal"}}, &snapshot);
        CHECK(snapshot["output"]["trajectory_mode"] == Json::Value("minimal"));
        CHECK(Json::Value(cfg.output.trajectory_mode) == Json::Value("minimal"));
    }
    SECTION("output.print_progress") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.print_progress", "on"}}, &snapshot);
        CHECK(snapshot["output"]["print_progress"] == Json::Value(true));
        CHECK(Json::Value(cfg.output.print_progress) == Json::Value(true));
    }
    SECTION("output.space_charge_energy") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.space_charge_energy", "on"}}, &snapshot);
        CHECK(snapshot["output"]["space_charge_energy"] == Json::Value(true));
        CHECK(Json::Value(cfg.output.space_charge_energy) == Json::Value(true));
    }
    SECTION("output.buffer_byte_cap") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.buffer_byte_cap", "4096"}}, &snapshot);
        CHECK(snapshot["output"]["buffer_byte_cap"] == Json::Value(Json::UInt64(4096)));
        CHECK(Json::Value(Json::UInt64(cfg.output.buffer_byte_cap)) == Json::Value(Json::UInt64(4096)));
    }
    SECTION("output.deep_analysis.mode") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.deep_analysis.mode", "summary"}}, &snapshot);
        CHECK(snapshot["output"]["deep_analysis"]["mode"] == Json::Value("summary"));
        CHECK(Json::Value(cfg.output.deep_analysis.mode) == Json::Value("summary"));
    }
    SECTION("output.deep_analysis_mode") {
        FullConfig cfg;
        Json::Value snapshot;
        ConfigOverride::apply(cfg, {{"output.deep_analysis_mode", "summary"}}, &snapshot);
        CHECK(snapshot["output"]["deep_analysis"]["mode"] == Json::Value("summary"));
        CHECK(Json::Value(cfg.output.deep_analysis.mode) == Json::Value("summary"));
    }
    SECTION("species_database") {
        FullConfig cfg;
        Json::Value snapshot;
        const auto absolute_database_path = std::filesystem::absolute("input database.json").lexically_normal().string();
        cfg.species_database_path = absolute_database_path;
        ConfigOverride::apply(cfg, {{"species_database", "input database.json"}}, &snapshot);
        CHECK(snapshot["species_database"] == Json::Value(absolute_database_path));
        CHECK(Json::Value(cfg.species_database_path) == Json::Value(absolute_database_path));
    }
    SECTION("database.species") {
        FullConfig cfg;
        Json::Value snapshot;
        const auto absolute_database_path = std::filesystem::absolute("input database.json").lexically_normal().string();
        cfg.species_database_path = absolute_database_path;
        ConfigOverride::apply(cfg, {{"database.species", "input database.json"}}, &snapshot);
        CHECK(snapshot["species_database"] == Json::Value(absolute_database_path));
        CHECK(Json::Value(cfg.species_database_path) == Json::Value(absolute_database_path));
    }
    SECTION("reaction_database") {
        FullConfig cfg;
        Json::Value snapshot;
        const auto absolute_database_path = std::filesystem::absolute("input database.json").lexically_normal().string();
        cfg.reaction_database_path = absolute_database_path;
        ConfigOverride::apply(cfg, {{"reaction_database", "input database.json"}}, &snapshot);
        CHECK(snapshot["reaction_database"] == Json::Value(absolute_database_path));
        CHECK(Json::Value(cfg.reaction_database_path) == Json::Value(absolute_database_path));
    }
    SECTION("database.reactions") {
        FullConfig cfg;
        Json::Value snapshot;
        const auto absolute_database_path = std::filesystem::absolute("input database.json").lexically_normal().string();
        cfg.reaction_database_path = absolute_database_path;
        ConfigOverride::apply(cfg, {{"database.reactions", "input database.json"}}, &snapshot);
        CHECK(snapshot["reaction_database"] == Json::Value(absolute_database_path));
        CHECK(Json::Value(cfg.reaction_database_path) == Json::Value(absolute_database_path));
    }
}
TEST_CASE("Override snapshot respects alias ordering and does not invent unknown keys", "[config][snapshot]") {
    FullConfig cfg;
    Json::Value snapshot;
    snapshot["preserved_input"] = 17;
    ConfigOverride::apply(cfg, {{"simulation.seed", "5"}, {"simulation.rng_seed", "3"},
                               {"output.deep_analysis_mode", "summary"}, {"unknown", "1"}}, &snapshot);
    CHECK(cfg.simulation.rng_seed == 5);
    CHECK(snapshot["simulation"]["rng_seed"].asUInt() == 5);
    CHECK(snapshot["output"]["deep_analysis"]["mode"].asString() == "summary");
    CHECK(snapshot["preserved_input"].asInt() == 17);
    CHECK_FALSE(snapshot.isMember("unknown"));
    CHECK_THROWS(ConfigOverride::apply(cfg, {{"physics.collision_time_centered", "true"}}, &snapshot));
}

TEST_CASE("Applied deep-analysis override replaces a conflicting legacy snapshot key", "[config][snapshot]") {
    FullConfig cfg;
    Json::Value snapshot;
    snapshot["output"]["deep_analysis_mode"] = "off";
    ConfigOverride::apply(cfg, {{"output.deep_analysis.mode", "summary"}}, &snapshot);
    CHECK(OutputConfigLoader::load(snapshot["output"]).deep_analysis.mode == cfg.output.deep_analysis.mode);
}
