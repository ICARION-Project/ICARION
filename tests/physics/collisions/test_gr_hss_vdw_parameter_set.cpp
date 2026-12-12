// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "core/config/loader/PhysicsConfigLoader.h"
#include "core/physics/collisions/GrHssVdwParameterSet.h"
#include "utils/constants.h"

#include <filesystem>
#include <fstream>
#include <set>

using Catch::Approx;
using namespace ICARION;

namespace {

Json::Value custom_document(
    const std::string& name = "custom",
    bool reverse_insertion = false
) {
    Json::Value document(Json::objectValue);
    document["format"] = physics::GR_HSS_VDW_PARAMETER_SET_FORMAT;
    document["version"] = physics::GR_HSS_VDW_PARAMETER_SET_VERSION;
    document["name"] = name;
    document["citation"] = "test source";
    Json::Value radii(Json::objectValue);
    if (reverse_insertion) {
        radii["He"] = 1.4;
        radii["C"] = 1.7;
        radii["H"] = 1.1;
    } else {
        radii["H"] = 1.1;
        radii["C"] = 1.7;
        radii["He"] = 1.4;
    }
    document["radii_A"] = std::move(radii);
    return document;
}

physics::GrHssVdwParameterSet resolve_inline(const Json::Value& document) {
    physics::GrHssVdwParameterSetSpec spec;
    spec.source = physics::GrHssVdwParameterSource::Inline;
    spec.inline_document = document;
    return physics::resolve_gr_hss_vdw_parameter_set(spec);
}

} // namespace

TEST_CASE("Mantina 2009 is the default complete built-in GR-HSS set", "[gr-hss][vdw]") {
    physics::GrHssVdwParameterSetSpec spec;
    const auto resolved = physics::resolve_gr_hss_vdw_parameter_set(spec);

    REQUIRE(resolved.name == "mantina-2009");
    REQUIRE(resolved.source == physics::GrHssVdwParameterSource::Builtin);
    REQUIRE(resolved.radii_m.size() == 44);
    REQUIRE(resolved.radius_m("H") == Approx(1.10e-10));
    REQUIRE(resolved.radius_m("He") == Approx(1.40e-10));
    REQUIRE(resolved.radius_m("Br") == Approx(1.83e-10));
    REQUIRE(resolved.radius_m("Rn") == Approx(2.20e-10));
    REQUIRE(RADIUS_HE_M == resolved.radius_m("He"));
    REQUIRE(RADIUS_NE_M == resolved.radius_m("Ne"));
    REQUIRE(RADIUS_AR_M == resolved.radius_m("Ar"));
    REQUIRE(resolved.physical_sha256.size() == 64);
    REQUIRE_THROWS_WITH(
        resolved.radius_m("Fe"),
        Catch::Matchers::ContainsSubstring("no fallback"));
}

TEST_CASE("Physical GR-HSS parameter hash ignores JSON order and description", "[gr-hss][vdw][hash]") {
    const auto first = resolve_inline(custom_document("first", false));
    const auto second = resolve_inline(custom_document("second", true));

    REQUIRE(first.radii_m == second.radii_m);
    REQUIRE(first.canonical_json == second.canonical_json);
    REQUIRE(first.physical_sha256 == second.physical_sha256);
    REQUIRE(first.original_input_sha256 != second.original_input_sha256);
}

TEST_CASE("Custom GR-HSS sets never fall back for missing active elements", "[gr-hss][vdw]") {
    const auto resolved = resolve_inline(custom_document());

    REQUIRE_NOTHROW(resolved.require_elements({"H", "C", "He"}));
    REQUIRE_THROWS_WITH(
        resolved.require_elements({"H", "O", "He"}),
        Catch::Matchers::ContainsSubstring("missing: O"));
    REQUIRE_THROWS_WITH(
        resolved.radius_m("O"),
        Catch::Matchers::ContainsSubstring("no fallback"));
}

TEST_CASE("GR-HSS parameter documents are strict", "[gr-hss][vdw][validation]") {
    SECTION("unknown property") {
        auto document = custom_document();
        document["fallback"] = "mantina-2009";
        REQUIRE_THROWS_WITH(
            resolve_inline(document),
            Catch::Matchers::ContainsSubstring("unknown property 'fallback'"));
    }
    SECTION("non-positive radius") {
        auto document = custom_document();
        document["radii_A"]["O"] = 0.0;
        REQUIRE_THROWS_WITH(
            resolve_inline(document),
            Catch::Matchers::ContainsSubstring("finite and positive"));
    }
    SECTION("canonical symbols") {
        auto document = custom_document();
        document["radii_A"]["he"] = 1.4;
        REQUIRE_THROWS_WITH(
            resolve_inline(document),
            Catch::Matchers::ContainsSubstring("canonical capitalization"));
    }
    SECTION("unknown builtin") {
        physics::GrHssVdwParameterSetSpec spec;
        spec.builtin_id = "other";
        REQUIRE_THROWS_WITH(
            physics::resolve_gr_hss_vdw_parameter_set(spec),
            Catch::Matchers::ContainsSubstring("Unknown built-in"));
    }
}

TEST_CASE("File and inline GR-HSS sets resolve to identical physical content", "[gr-hss][vdw][file]") {
    const auto directory = std::filesystem::temp_directory_path();
    const auto path = directory / "icarion_gr_hss_vdw_parameter_test.json";
    const auto document = custom_document("file set", true);
    Json::StreamWriterBuilder writer;
    writer["indentation"] = "  ";
    {
        std::ofstream output(path, std::ios::binary);
        REQUIRE(output.good());
        output << Json::writeString(writer, document);
    }

    physics::GrHssVdwParameterSetSpec file_spec;
    file_spec.source = physics::GrHssVdwParameterSource::File;
    file_spec.file = path;
    const auto from_file = physics::resolve_gr_hss_vdw_parameter_set(file_spec);
    const auto from_inline = resolve_inline(document);
    std::filesystem::remove(path);

    REQUIRE(from_file.physical_sha256 == from_inline.physical_sha256);
    REQUIRE(from_file.source_label == path.filename().string());
    REQUIRE(from_file.source == physics::GrHssVdwParameterSource::File);
}

TEST_CASE("Physics loader accepts exactly one GR-HSS parameter source", "[gr-hss][config]") {
    Json::Value physics_json(Json::objectValue);
    physics_json["collision_model"] = "GR-HSS";
    physics_json["gr_hss"]["vdw_parameter_set"]["file"] = "params.json";
    physics_json["gr_hss"]["neutral_geometries_file"] = "neutrals.json";

    const auto loaded = config::PhysicsConfigLoader::load(
        physics_json, "/publication/config");
    REQUIRE(loaded.gr_hss_vdw_parameter_set.source ==
            physics::GrHssVdwParameterSource::File);
    REQUIRE(loaded.gr_hss_vdw_parameter_set.file ==
            std::filesystem::path("/publication/config/params.json"));
    REQUIRE(std::filesystem::path(loaded.gr_hss_neutral_geometries_file) ==
            std::filesystem::path("/publication/config/neutrals.json"));
    REQUIRE(loaded.collision_model == config::CollisionModel::GRHSS);
    REQUIRE(loaded.collision_model_input_token == "GR-HSS");
    REQUIRE_FALSE(loaded.collision_model_used_legacy_alias);

    physics_json["gr_hss"]["vdw_parameter_set"]["builtin"] = "mantina-2009";
    REQUIRE_THROWS_WITH(
        config::PhysicsConfigLoader::load(physics_json),
        Catch::Matchers::ContainsSubstring("exactly one"));
}

TEST_CASE("EHSS parses only as a legacy alias for canonical GR-HSS", "[gr-hss][config][legacy]") {
    for (const std::string token : {"GR-HSS", "grhss", "gr_hss"}) {
        Json::Value input(Json::objectValue);
        input["collision_model"] = token;
        const auto loaded = config::PhysicsConfigLoader::load(input);
        REQUIRE(loaded.collision_model == config::CollisionModel::GRHSS);
        REQUIRE_FALSE(loaded.collision_model_used_legacy_alias);
        REQUIRE(config::EnumMapper::collision_model_to_string(
                    loaded.collision_model) == "GR-HSS");
    }

    Json::Value legacy(Json::objectValue);
    legacy["collision_model"] = "eHsS";
    const auto loaded = config::PhysicsConfigLoader::load(legacy);
    REQUIRE(loaded.collision_model == config::CollisionModel::GRHSS);
    REQUIRE(loaded.collision_model_input_token == "eHsS");
    REQUIRE(loaded.collision_model_used_legacy_alias);
    REQUIRE(config::EnumMapper::collision_model_to_string(
                loaded.collision_model) == "GR-HSS");
}
