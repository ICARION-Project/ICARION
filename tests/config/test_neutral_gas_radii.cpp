// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "core/config/types/EnvironmentConfig.h"
#include "utils/constants.h"
#include "utils/vdw_radii.h"

#include <unordered_map>

using Catch::Approx;

TEST_CASE("Mantina 2009 Table 12 is complete and exact", "[config][ehss][ssot]") {
    const std::unordered_map<std::string_view, double> expected{
        {"H",1.10},{"He",1.40},{"Li",1.81},{"Be",1.53},{"B",1.92},{"C",1.70},
        {"N",1.55},{"O",1.52},{"F",1.47},{"Ne",1.54},{"Na",2.27},{"Mg",1.73},
        {"Al",1.84},{"Si",2.10},{"P",1.80},{"S",1.80},{"Cl",1.75},{"Ar",1.88},
        {"K",2.75},{"Ca",2.31},{"Ga",1.87},{"Ge",2.11},{"As",1.85},{"Se",1.90},
        {"Br",1.83},{"Kr",2.02},{"Rb",3.03},{"Sr",2.49},{"In",1.93},{"Sn",2.17},
        {"Sb",2.06},{"Te",2.06},{"I",1.98},{"Xe",2.16},{"Cs",3.43},{"Ba",2.68},
        {"Tl",1.96},{"Pb",2.02},{"Bi",2.07},{"Po",1.97},{"At",2.02},{"Rn",2.20},
        {"Fr",3.48},{"Ra",2.83},
    };

    REQUIRE(MANTINA2009_VDW_RADII_ANGSTROM.size() == 44);
    REQUIRE(expected.size() == MANTINA2009_VDW_RADII_ANGSTROM.size());
    for (const auto& [symbol, actual] : MANTINA2009_VDW_RADII_ANGSTROM) {
        REQUIRE(expected.count(symbol) == 1);
        REQUIRE(actual == Approx(expected.at(symbol)).margin(1e-12));
    }

    REQUIRE(get_mantina2009_vdw_radius_angstrom("H") == Approx(1.10));
    REQUIRE(get_mantina2009_vdw_radius_angstrom("Li") == Approx(1.81));
    REQUIRE(get_mantina2009_vdw_radius_angstrom("Br") == Approx(1.83));
    for (const auto symbol : {"Tl", "Po", "At", "Rn", "Fr", "Ra"}) {
        REQUIRE_NOTHROW(get_mantina2009_vdw_radius_m(symbol));
    }
    for (const auto symbol : {"Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn"}) {
        REQUIRE_THROWS_AS(get_mantina2009_vdw_radius_m(symbol), UnsupportedEhssParameterError);
    }
}

TEST_CASE("EHSS supports the five Mantina monatomic buffer gases", "[config][ehss][ssot]") {
    const std::unordered_map<std::string, double> expected{
        {"He",1.40},{"Ne",1.54},{"Ar",1.88},{"Kr",2.02},{"Xe",2.16},
    };
    for (const auto& [gas, radius_angstrom] : expected) {
        REQUIRE(get_ehss_additive_vdw_buffer_gas_radius_m(gas) ==
                Approx(radius_angstrom * 1e-10));
    }
    REQUIRE_THROWS_AS(
        get_ehss_additive_vdw_buffer_gas_radius_m("Rn"),
        UnsupportedEhssParameterError
    );
}

TEST_CASE("EHSS rejects molecular buffer gases with an actionable error", "[config][ehss][ssot]") {
    for (const auto gas : {"N2", "O2", "CO2", "H2O"}) {
        REQUIRE_THROWS_WITH(
            get_ehss_additive_vdw_buffer_gas_radius_m(gas),
            Catch::Matchers::ContainsSubstring("require a future rigid multi-site neutral geometry")
        );
    }
}

TEST_CASE("EHSS ion lookup has no fallback outside Mantina main group", "[config][ehss][ssot]") {
    REQUIRE_THROWS_WITH(
        get_ehss_additive_vdw_ion_radius_m("Fe"),
        Catch::Matchers::ContainsSubstring("no fallback radius")
    );
}

TEST_CASE("EnvironmentConfig monatomic aliases use the Mantina SSOT", "[config][ehss][ssot]") {
    STATIC_REQUIRE(RADIUS_HE_M == get_mantina2009_vdw_radius_m("He"));
    STATIC_REQUIRE(RADIUS_NE_M == get_mantina2009_vdw_radius_m("Ne"));
    STATIC_REQUIRE(RADIUS_AR_M == get_mantina2009_vdw_radius_m("Ar"));
    STATIC_REQUIRE(RADIUS_KR_M == get_mantina2009_vdw_radius_m("Kr"));
    STATIC_REQUIRE(RADIUS_XE_M == get_mantina2009_vdw_radius_m("Xe"));
    for (const auto gas : {"He", "Ne", "Ar", "Kr", "Xe"}) {
        ICARION::config::EnvironmentConfig env;
        env.gas_species = gas;
        env.compute_derived_properties();
        REQUIRE(env.gas_radius_m ==
                Approx(get_ehss_additive_vdw_buffer_gas_radius_m(gas)));
        REQUIRE(env.gas_mass_kg > 0.0);
    }
}

TEST_CASE("Effective molecular gas radii remain separate and unchanged", "[config][ehss][ssot]") {
    REQUIRE(RADIUS_CO2_M == Approx(1.65e-10));
    REQUIRE(RADIUS_N2_M == Approx(1.82e-10));
    REQUIRE(RADIUS_O2_M == Approx(1.73e-10));
    REQUIRE(RADIUS_H2O_M == Approx(1.58e-10));
}

TEST_CASE("EHSS additive contact distances use one radius provider", "[config][ehss][ssot]") {
    auto contact = [](const std::string& ion, const std::string& gas) {
        return get_ehss_additive_vdw_ion_radius_m(ion) +
               get_ehss_additive_vdw_buffer_gas_radius_m(gas);
    };
    REQUIRE(contact("H", "He") == Approx(2.50e-10));
    REQUIRE(contact("C", "He") == Approx(3.10e-10));
    REQUIRE(contact("N", "He") == Approx(2.95e-10));
    REQUIRE(contact("O", "He") == Approx(2.92e-10));
    REQUIRE(contact("C", "Ne") == Approx(3.24e-10));
    REQUIRE(contact("C", "Ar") == Approx(3.58e-10));
    REQUIRE(contact("C", "Kr") == Approx(3.72e-10));
    REQUIRE(contact("C", "Xe") == Approx(3.86e-10));
}
