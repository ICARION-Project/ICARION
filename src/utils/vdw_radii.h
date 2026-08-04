// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <array>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

/**
 * Complete main-group van der Waals radius set from Table 12 of:
 * Mantina et al., J. Phys. Chem. A 2009, 113, 5806-5812.
 * DOI: 10.1021/jp8111556.
 *
 * The set combines established Bondi radii, the Rowland-Taylor value for
 * hydrogen, and Bondi-compatible values derived by Mantina et al. for
 * previously missing main-group elements. It contains no transition metals.
 *
 * ICARION v1.0.2 EHSS constructs gas-atom contact distances additively from
 * two radii in this same table. This transparent geometric hard-sphere model
 * is not fitted to MobCal collision integrals, ion-mobility data, or an
 * explicit interaction potential. Molecular Lennard-Jones parameters do not
 * define EHSS geometry.
 */
inline constexpr std::string_view EHSS_VDW_PARAMETER_SET_ID =
    "additive_mantina2009_vdw_v1";

inline constexpr std::array<std::pair<std::string_view, double>, 44>
MANTINA2009_VDW_RADII_ANGSTROM{{
    {"H", 1.10}, {"He", 1.40},
    {"Li", 1.81}, {"Be", 1.53}, {"B", 1.92}, {"C", 1.70},
    {"N", 1.55}, {"O", 1.52}, {"F", 1.47}, {"Ne", 1.54},
    {"Na", 2.27}, {"Mg", 1.73}, {"Al", 1.84}, {"Si", 2.10},
    {"P", 1.80}, {"S", 1.80}, {"Cl", 1.75}, {"Ar", 1.88},
    {"K", 2.75}, {"Ca", 2.31}, {"Ga", 1.87}, {"Ge", 2.11},
    {"As", 1.85}, {"Se", 1.90}, {"Br", 1.83}, {"Kr", 2.02},
    {"Rb", 3.03}, {"Sr", 2.49}, {"In", 1.93}, {"Sn", 2.17},
    {"Sb", 2.06}, {"Te", 2.06}, {"I", 1.98}, {"Xe", 2.16},
    {"Cs", 3.43}, {"Ba", 2.68}, {"Tl", 1.96}, {"Pb", 2.02},
    {"Bi", 2.07}, {"Po", 1.97}, {"At", 2.02}, {"Rn", 2.20},
    {"Fr", 3.48}, {"Ra", 2.83},
}};

inline constexpr std::array<std::string_view, 5>
EHSS_SUPPORTED_MONATOMIC_BUFFER_GASES{{"He", "Ne", "Ar", "Kr", "Xe"}};

class UnsupportedEhssParameterError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

constexpr double get_mantina2009_vdw_radius_angstrom(std::string_view element_symbol) {
    for (const auto& [symbol, radius] : MANTINA2009_VDW_RADII_ANGSTROM) {
        if (symbol == element_symbol) {
            return radius;
        }
    }
    throw UnsupportedEhssParameterError(
        "Element '" + std::string(element_symbol) +
        "' is outside the 44-element Mantina 2009 Table 12 main-group set; "
        "EHSS has no fallback radius"
    );
}

constexpr double get_mantina2009_vdw_radius_m(std::string_view element_symbol) {
    return get_mantina2009_vdw_radius_angstrom(element_symbol) * 1e-10;
}

// Backward-compatible generic lookup, now explicitly backed only by the
// complete Mantina 2009 main-group set.
inline double get_vdw_radius_m(const std::string& element_symbol) {
    return get_mantina2009_vdw_radius_m(element_symbol);
}

inline double get_ehss_additive_vdw_ion_radius_m(const std::string& element_symbol) {
    return get_mantina2009_vdw_radius_m(element_symbol);
}

inline double get_ehss_additive_vdw_buffer_gas_radius_m(const std::string& gas_species) {
    for (const auto supported : EHSS_SUPPORTED_MONATOMIC_BUFFER_GASES) {
        if (supported == gas_species) {
            return get_mantina2009_vdw_radius_m(gas_species);
        }
    }

    if (gas_species == "N2" || gas_species == "O2" ||
        gas_species == "CO2" || gas_species == "H2O") {
        throw UnsupportedEhssParameterError(
            "EHSS v1.0.2 additive Mantina geometry does not support molecular "
            "buffer gas '" + gas_species +
            "'; molecular gases require a future rigid multi-site neutral geometry"
        );
    }

    throw UnsupportedEhssParameterError(
        "EHSS v1.0.2 additive Mantina geometry supports monatomic buffer gases "
        "He, Ne, Ar, Kr, and Xe; got '" + gas_species + "' (no fallback radius)"
    );
}

/**
 * Historical LJ helper retained for interaction-potential callers only.
 * It is deliberately not used by EHSS geometry.
 */
inline double get_vdw_radius_m_with_fallback(const std::string&, double lj_sigma_m) {
    return 0.5 * lj_sigma_m;
}
