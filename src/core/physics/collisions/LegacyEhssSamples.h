// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <array>
#include <filesystem>
#include <string>
#include <unordered_map>
#include <vector>

namespace ICARION::physics {

struct LegacyEhssOrientationSamples {
    std::vector<std::array<double, 4>> orientations_quat;  // [w, x, y, z]
    std::unordered_map<std::string, std::vector<double>> areas_by_gas_m2;
};

bool load_legacy_ehss_samples_file(
    const std::filesystem::path& path,
    LegacyEhssOrientationSamples& out,
    std::string* error_msg = nullptr
);

} // namespace ICARION::physics
