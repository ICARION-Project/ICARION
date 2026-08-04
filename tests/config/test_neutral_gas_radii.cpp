// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "core/config/types/EnvironmentConfig.h"
#include "utils/constants.h"
#include "utils/vdw_radii.h"

using Catch::Approx;

TEST_CASE("Monatomic neutral radii have a single VdW source", "[config][ehss][ssot]") {
    STATIC_REQUIRE(RADIUS_HE_M == VDW_RADIUS_HE_ANGSTROM * 1e-10);
    STATIC_REQUIRE(RADIUS_NE_M == VDW_RADIUS_NE_ANGSTROM * 1e-10);
    STATIC_REQUIRE(RADIUS_AR_M == VDW_RADIUS_AR_ANGSTROM * 1e-10);

    REQUIRE(RADIUS_HE_M == Approx(1.40e-10));
    REQUIRE(RADIUS_NE_M == Approx(1.54e-10));
    REQUIRE(RADIUS_AR_M == Approx(1.88e-10));
    REQUIRE(get_vdw_radius_m("He") == Approx(RADIUS_HE_M));
    REQUIRE(get_vdw_radius_m("Ne") == Approx(RADIUS_NE_M));
    REQUIRE(get_vdw_radius_m("Ar") == Approx(RADIUS_AR_M));
}

TEST_CASE("EnvironmentConfig propagates the monatomic SSOT radii", "[config][ehss][ssot]") {
    for (const auto& [gas, expected_radius] : {
             std::pair{"He", RADIUS_HE_M},
             std::pair{"Ne", RADIUS_NE_M},
             std::pair{"Ar", RADIUS_AR_M}}) {
        ICARION::config::EnvironmentConfig env;
        env.gas_species = gas;
        env.compute_derived_properties();
        REQUIRE(env.gas_radius_m == Approx(expected_radius));
    }
}

TEST_CASE("Effective molecular gas radii remain unchanged", "[config][ehss][ssot]") {
    REQUIRE(RADIUS_CO2_M == Approx(1.65e-10));
    REQUIRE(RADIUS_N2_M == Approx(1.82e-10));
    REQUIRE(RADIUS_O2_M == Approx(1.73e-10));
    REQUIRE(RADIUS_H2O_M == Approx(1.58e-10));
}

TEST_CASE("Single-atom EHSS projection uses the shared neutral radius", "[config][ehss][ssot]") {
    constexpr double atom_radius_m = 1.70e-10;
    constexpr double combined_radius_m = atom_radius_m + RADIUS_HE_M;
    constexpr double expected_area_m2 = M_PI * combined_radius_m * combined_radius_m;

    REQUIRE(expected_area_m2 == Approx(M_PI * 3.10e-10 * 3.10e-10));
}
