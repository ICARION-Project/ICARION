// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "core/physics/collisions/RigidSiteGeometry.h"

#include <filesystem>
#include <fstream>

using Catch::Approx;
using namespace ICARION;

namespace {

physics::GrHssVdwParameterSet builtin_parameters() {
    return physics::resolve_gr_hss_vdw_parameter_set({});
}

io::Molecule make_ho_geometry(double shift_A = 0.0) {
    io::Molecule molecule;
    molecule.name = "HO+";
    molecule.atoms = {
        io::Atom{"H", Vec3{shift_A * 1e-10, 0.0, 0.0},
                 1.0, 0.0, 9.9e-10, 99.0},
        io::Atom{"O", Vec3{(shift_A + 2.0) * 1e-10, 0.0, 0.0},
                 16.0, 0.0, 0.1e-10, 0.001}
    };
    molecule.calculate_properties();
    return molecule;
}

std::filesystem::path write_neutral_manifest(const std::string& content) {
    const auto path = std::filesystem::temp_directory_path() /
        "icarion_gr_hss_neutral_geometry_test.json";
    std::ofstream output(path, std::ios::binary);
    output << content;
    output.close();
    return path;
}

} // namespace

TEST_CASE("Rigid-site ion geometry uses vdW radii and COM centering", "[gr-hss][geometry]") {
    const auto parameters = builtin_parameters();
    const auto geometry = physics::resolve_rigid_site_geometry(
        "HO+", make_ho_geometry(), parameters);

    REQUIRE(geometry.valid());
    REQUIRE(geometry.sites.size() == 2);
    REQUIRE(geometry.total_mass_u == Approx(17.0));
    REQUIRE(geometry.sites[0].radius_m == Approx(1.10e-10));
    REQUIRE(geometry.sites[1].radius_m == Approx(1.52e-10));
    REQUIRE(geometry.sites[0].position_m.x == Approx(-32.0e-10 / 17.0));
    REQUIRE(geometry.sites[1].position_m.x == Approx(2.0e-10 / 17.0));

    const double weighted_x =
        geometry.sites[0].position_m.x * geometry.sites[0].mass_u +
        geometry.sites[1].position_m.x * geometry.sites[1].mass_u;
    REQUIRE(weighted_x == Approx(0.0).margin(2e-19));

    // Deliberately extreme LJ inputs above must not influence GR-HSS radii.
    auto changed_lj = make_ho_geometry();
    changed_lj.atoms[0].LJ_sigma_m = 1e-6;
    changed_lj.atoms[1].LJ_sigma_m = 1e-15;
    const auto same_geometry = physics::resolve_rigid_site_geometry(
        "HO+", changed_lj, parameters);
    REQUIRE(same_geometry.geometry_sha256 == geometry.geometry_sha256);
}

TEST_CASE("Rigid-site geometry identity is translation invariant after COM centering", "[gr-hss][geometry][hash]") {
    const auto parameters = builtin_parameters();
    const auto origin = physics::resolve_rigid_site_geometry(
        "HO+", make_ho_geometry(0.0), parameters);
    const auto translated = physics::resolve_rigid_site_geometry(
        "HO+", make_ho_geometry(8.0), parameters);

    REQUIRE(translated.canonical_json == origin.canonical_json);
    REQUIRE(translated.geometry_sha256 == origin.geometry_sha256);
}

TEST_CASE("Ion geometry species identity is strict", "[gr-hss][geometry][validation]") {
    REQUIRE_THROWS_WITH(
        physics::resolve_rigid_site_geometry(
            "different", make_ho_geometry(), builtin_parameters()),
        Catch::Matchers::ContainsSubstring("species mismatch"));
}

TEST_CASE("Monatomic neutral geometry is generated from the selected set", "[gr-hss][geometry][neutral]") {
    const auto parameters = builtin_parameters();
    const auto helium = physics::resolve_monatomic_neutral_geometry(
        "He", parameters);

    REQUIRE(helium.valid());
    REQUIRE(helium.sites.size() == 1);
    REQUIRE(helium.sites[0].element == "He");
    REQUIRE(helium.sites[0].position_m.x == 0.0);
    REQUIRE(helium.sites[0].radius_m == Approx(1.40e-10));
    REQUIRE(helium.total_mass_u == Approx(4.002602));
    REQUIRE(helium.source_label == "generated-monatomic");
    REQUIRE(helium.original_input == helium.canonical_json);
    REQUIRE(helium.original_input_sha256.size() == 64);

    REQUIRE_THROWS_WITH(
        physics::resolve_monatomic_neutral_geometry("N2", parameters),
        Catch::Matchers::ContainsSubstring("provide it in neutral_geometries_file"));
}

TEST_CASE("Molecular neutral manifest resolves rigid multi-site geometries", "[gr-hss][geometry][neutral]") {
    const auto path = write_neutral_manifest(R"({
      "format": "icarion-gr-hss-neutral-geometries",
      "version": 1,
      "geometries": {
        "N2": {
          "sites": [
            {"element": "N", "position_A": [-0.55, 0, 0], "mass_u": 14.0067},
            {"element": "N", "position_A": [ 0.55, 0, 0], "mass_u": 14.0067}
          ]
        },
        "H2O": {
          "sites": [
            {"element": "O", "position_A": [0, 0, 0], "mass_u": 15.999},
            {"element": "H", "position_A": [0.958, 0, 0], "mass_u": 1.008},
            {"element": "H", "position_A": [-0.240, 0.927, 0], "mass_u": 1.008}
          ]
        }
      }
    })");

    const auto geometries = physics::load_neutral_rigid_site_geometries(
        path, builtin_parameters());
    std::filesystem::remove(path);

    REQUIRE(geometries.size() == 2);
    REQUIRE(geometries.at("N2").sites.size() == 2);
    REQUIRE(geometries.at("N2").sites[0].radius_m == Approx(1.55e-10));
    REQUIRE(geometries.at("H2O").sites.size() == 3);
    REQUIRE(geometries.at("H2O").source_label.find("H2O") != std::string::npos);
}

TEST_CASE("Neutral geometry rejects incomplete custom sets and duplicate sites", "[gr-hss][geometry][validation]") {
    Json::Value custom(Json::objectValue);
    custom["format"] = physics::GR_HSS_VDW_PARAMETER_SET_FORMAT;
    custom["version"] = physics::GR_HSS_VDW_PARAMETER_SET_VERSION;
    custom["name"] = "nitrogen-only";
    custom["radii_A"]["N"] = 1.55;
    physics::GrHssVdwParameterSetSpec spec;
    spec.source = physics::GrHssVdwParameterSource::Inline;
    spec.inline_document = custom;
    const auto parameters = physics::resolve_gr_hss_vdw_parameter_set(spec);

    const auto missing_path = write_neutral_manifest(R"({
      "format": "icarion-gr-hss-neutral-geometries", "version": 1,
      "geometries": {"H2O": {"sites": [
        {"element": "O", "position_A": [0, 0, 0], "mass_u": 16},
        {"element": "H", "position_A": [1, 0, 0], "mass_u": 1}
      ]}}
    })");
    REQUIRE_THROWS_WITH(
        physics::load_neutral_rigid_site_geometries(missing_path, parameters),
        Catch::Matchers::ContainsSubstring("missing: H O"));
    std::filesystem::remove(missing_path);

    const auto duplicate_path = write_neutral_manifest(R"({
      "format": "icarion-gr-hss-neutral-geometries", "version": 1,
      "geometries": {"N2": {"sites": [
        {"element": "N", "position_A": [0, 0, 0], "mass_u": 14},
        {"element": "N", "position_A": [0, 0, 0], "mass_u": 14}
      ]}}
    })");
    REQUIRE_THROWS_WITH(
        physics::load_neutral_rigid_site_geometries(duplicate_path, parameters),
        Catch::Matchers::ContainsSubstring("duplicate site coordinates"));
    std::filesystem::remove(duplicate_path);
}
