// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include "core/config/types/FullConfig.h"
#include "core/config/utils/ConfigOverride.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

using namespace ICARION::config;

TEST_CASE("ConfigOverride handles opt-in SC energy output", "[config][override][output]") {
    FullConfig cfg;
    CHECK_FALSE(cfg.output.space_charge_energy);
    ConfigOverride::apply(cfg, {{"output.space_charge_energy", "true"}});
    CHECK(cfg.output.space_charge_energy);
    ConfigOverride::apply(cfg, {{"output.space_charge_energy", "false"}});
    CHECK_FALSE(cfg.output.space_charge_energy);
    REQUIRE_THROWS(ConfigOverride::apply(cfg, {{"output.space_charge_energy", "invalid"}}));
}

TEST_CASE("ConfigOverride applies collision subcycle and IPM controls", "[config][override][physics]") {
    FullConfig cfg;

    ConfigOverride::apply(cfg, {
        {"physics.collision_multi_event_mode", "true"},
        {"physics.collision_max_events_per_step", "8"},
        {"physics.collision_subcycles_per_step", "4"},
        {"physics.ipm_orientation_mode", "fixed"},
        {"physics.ipm_fixed_orientation_index", "3"},
        {"physics.ipm_vrel_log_prefix", "vrel"},
        {"physics.ipm_momentum_log_prefix", "momentum"}
    });

    REQUIRE(cfg.physics.collision_multi_event_mode);
    REQUIRE(cfg.physics.collision_max_events_per_step == 8);
    REQUIRE(cfg.physics.collision_subcycles_per_step == 4);
    REQUIRE(cfg.physics.ipm_orientation_mode_type == IPMOrientationMode::Fixed);
    REQUIRE(cfg.physics.ipm_orientation_mode == "fixed");
    REQUIRE(cfg.physics.ipm_fixed_orientation_index == 3);
    REQUIRE(cfg.physics.ipm_vrel_log_prefix == "vrel");
    REQUIRE(cfg.physics.ipm_momentum_log_prefix == "momentum");
}

TEST_CASE("ConfigOverride rejects removed collision timing split controls", "[config][override][physics]") {
    FullConfig cfg;

    REQUIRE_THROWS_WITH(
        ConfigOverride::apply(cfg, {{"physics.collision_time_centered", "true"}}),
        Catch::Matchers::ContainsSubstring("removed before v1.1.0"));

    REQUIRE_THROWS_WITH(
        ConfigOverride::apply(cfg, {{"physics.collision_time_randomized", "true"}}),
        Catch::Matchers::ContainsSubstring("removed before v1.1.0"));
}

TEST_CASE("ConfigOverride records canonical and legacy GR-HSS tokens", "[config][override][physics]") {
    FullConfig cfg;
    ConfigOverride::apply(cfg, {{"physics.collision_model", "EHSS"}});
    REQUIRE(cfg.physics.collision_model == CollisionModel::GRHSS);
    REQUIRE(cfg.physics.collision_model_input_token == "EHSS");
    REQUIRE(cfg.physics.collision_model_used_legacy_alias);

    ConfigOverride::apply(cfg, {{"physics.collision_model", "GR-HSS"}});
    REQUIRE(cfg.physics.collision_model == CollisionModel::GRHSS);
    REQUIRE(cfg.physics.collision_model_input_token == "GR-HSS");
    REQUIRE_FALSE(cfg.physics.collision_model_used_legacy_alias);
}

TEST_CASE("ConfigOverride applies space-charge model enum", "[config][override][physics]") {
    FullConfig cfg;

    ConfigOverride::apply(cfg, {{"physics.space_charge_model", "Grid"}});

    REQUIRE(cfg.physics.space_charge_model_type == SpaceChargeModel::Grid);
    REQUIRE(cfg.physics.space_charge_model == "grid");
}

TEST_CASE("ConfigOverride rejects unknown space-charge model", "[config][override][physics]") {
    FullConfig cfg;

    REQUIRE_THROWS_WITH(
        ConfigOverride::apply(cfg, {{"physics.space_charge_model", "fmm"}}),
        Catch::Matchers::ContainsSubstring("Unknown space_charge_model"));
}

TEST_CASE("ConfigOverride rejects unknown IPM orientation mode", "[config][override][physics]") {
    FullConfig cfg;

    REQUIRE_THROWS_WITH(
        ConfigOverride::apply(cfg, {{"physics.ipm_orientation_mode", "uniform"}}),
        Catch::Matchers::ContainsSubstring("Unknown ipm_orientation_mode"));
}

TEST_CASE("ConfigOverride applies deep collision analysis mode", "[config][override][output]") {
    FullConfig cfg;

    ConfigOverride::apply(cfg, {{"output.deep_analysis.mode", "sampled_events"}});

    REQUIRE(cfg.output.deep_analysis.mode_type == DeepAnalysisMode::SampledEvents);
    REQUIRE(cfg.output.deep_analysis.mode == "sampled_events");
}

TEST_CASE("ConfigOverride rejects unknown deep collision analysis mode", "[config][override][output]") {
    FullConfig cfg;

    REQUIRE_THROWS_WITH(
        ConfigOverride::apply(cfg, {{"output.deep_analysis.mode", "verbose"}}),
        Catch::Matchers::ContainsSubstring("Unknown deep_analysis.mode"));
}
