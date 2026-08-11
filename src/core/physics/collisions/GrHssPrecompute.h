// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/types/Vec3.h"

#include <array>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace ICARION::physics {

inline constexpr const char* GR_HSS_PRECOMPUTE_FORMAT =
    "icarion-gr-hss-offline-samples";
inline constexpr int GR_HSS_PRECOMPUTE_VERSION = 2;
inline constexpr const char* GR_HSS_CONTACT_RULE =
    "additive-vdw-earliest-single-contact-v1";
inline constexpr const char* GR_HSS_ORIENTATION_SAMPLER =
    "uniform-s2-shoemake-so3-v1";
inline constexpr const char* GR_HSS_CENTERING = "center_of_mass";
inline constexpr const char* GR_HSS_LENGTH_UNITS = "m";
inline constexpr const char* GR_HSS_AREA_UNITS = "m2";

struct GrHssPrecompute {
    std::string icarion_version;
    std::string git_commit;
    std::string generator_options;
    std::string rng_algorithm;
    std::uint64_t rng_seed = 0;
    bool complete = false;

    std::string ion_species;
    double ion_mass_u = 0.0;
    std::string ion_geometry_canonical_json;
    std::string ion_geometry_sha256;
    std::string ion_geometry_original_input;
    std::string ion_geometry_original_input_sha256;
    std::string neutral_species;
    double neutral_mass_u = 0.0;
    std::string neutral_geometry_canonical_json;
    std::string neutral_geometry_sha256;
    std::string neutral_geometry_original_input;
    std::string neutral_geometry_original_input_sha256;
    std::string vdw_parameter_set_canonical_json;
    std::string vdw_parameter_set_sha256;
    std::string vdw_parameter_set_original_input;
    std::string vdw_parameter_set_original_input_sha256;

    std::string contact_rule = GR_HSS_CONTACT_RULE;
    std::string orientation_sampler = GR_HSS_ORIENTATION_SAMPLER;
    std::vector<Vec3> incident_directions_ion_frame;
    std::vector<std::array<double, 4>> neutral_orientations_quat;
    std::vector<double> effective_areas_m2;
    std::vector<double> mu_samples_flat;
    std::size_t mu_stride = 0;
    std::string incident_directions_sha256;
    std::string neutral_orientations_sha256;
    std::string effective_areas_sha256;
    std::string mu_samples_sha256;
    std::string scientific_content_sha256;

    bool valid() const;
};

struct GrHssPrecomputeCompatibility {
    std::string ion_species;
    std::string ion_geometry_sha256;
    std::string neutral_species;
    std::string neutral_geometry_sha256;
    std::string vdw_parameter_set_sha256;
    std::string contact_rule = GR_HSS_CONTACT_RULE;
};

std::string gr_hss_precompute_canonical_content(const GrHssPrecompute& data);
void write_gr_hss_precompute_file(
    const std::filesystem::path& path,
    GrHssPrecompute data
);
GrHssPrecompute load_gr_hss_precompute_file(
    const std::filesystem::path& path,
    const GrHssPrecomputeCompatibility& expected
);

} // namespace ICARION::physics
