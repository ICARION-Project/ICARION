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
 * This is the single built-in atomic-radius source for GR-HSS. The table has
 * no transition-metal values and GR-HSS must not supplement it implicitly.
 */
inline constexpr std::string_view GR_HSS_MANTINA2009_PARAMETER_SET_ID =
    "mantina-2009";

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

class UnsupportedVdwParameterError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

constexpr double get_mantina2009_vdw_radius_angstrom(
    std::string_view element_symbol
) {
    for (const auto& [symbol, radius] : MANTINA2009_VDW_RADII_ANGSTROM) {
        if (symbol == element_symbol) {
            return radius;
        }
    }
    throw UnsupportedVdwParameterError(
        "Element '" + std::string(element_symbol) +
        "' is outside the 44-element Mantina 2009 Table 12 main-group set; "
        "GR-HSS has no fallback radius"
    );
}

constexpr double get_mantina2009_vdw_radius_m(std::string_view element_symbol) {
    return get_mantina2009_vdw_radius_angstrom(element_symbol) * 1e-10;
}

// Compatibility lookup. New GR-HSS code resolves a named parameter set rather
// than calling this global helper directly.
inline double get_vdw_radius_m(const std::string& element_symbol) {
    return get_mantina2009_vdw_radius_m(element_symbol);
}

/**
 * Historical LJ helper retained for non-GR-HSS callers only.
 * GR-HSS code must never use this fallback.
 */
inline double get_vdw_radius_m_with_fallback(const std::string&, double lj_sigma_m) {
    return 0.5 * lj_sigma_m;
}
