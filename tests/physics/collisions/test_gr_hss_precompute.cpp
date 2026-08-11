// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_test_macros.hpp>

#include "core/physics/collisions/GrHssPrecompute.h"
#include "core/utils/hash.h"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <sstream>

using namespace ICARION::physics;

namespace {

GrHssPrecompute example_precompute() {
    GrHssPrecompute data;
    data.icarion_version = "1.1.3";
    data.git_commit = "0123456789abcdef";
    data.generator_options = "{\"mu_samples\":2,\"orientations\":2}";
    data.rng_algorithm = "pcg64";
    data.rng_seed = 1234567;
    data.complete = true;
    data.ion_species = "PentanalH+";
    data.ion_mass_u = 87.139;
    data.ion_geometry_canonical_json = "{\"geometry\":\"ion\"}";
    data.ion_geometry_sha256 = ICARION::utils::sha256_bytes(data.ion_geometry_canonical_json);
    data.ion_geometry_original_input = "{\"raw\":\"ion\"}";
    data.neutral_species = "He";
    data.neutral_mass_u = 4.002602;
    data.neutral_geometry_canonical_json = "{\"geometry\":\"He\"}";
    data.neutral_geometry_sha256 = ICARION::utils::sha256_bytes(data.neutral_geometry_canonical_json);
    data.neutral_geometry_original_input = "{\"raw\":\"He\"}";
    data.vdw_parameter_set_canonical_json = "{\"set\":\"mantina-2009\"}";
    data.vdw_parameter_set_sha256 = ICARION::utils::sha256_bytes(data.vdw_parameter_set_canonical_json);
    data.vdw_parameter_set_original_input = "{\"builtin\":\"mantina-2009\"}";
    data.incident_directions_ion_frame = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    data.neutral_orientations_quat = {{1.0, 0.0, 0.0, 0.0}, {0.5, 0.5, 0.5, 0.5}};
    data.effective_areas_m2 = {1.2e-18, 1.3e-18};
    data.mu_stride = 2;
    data.mu_samples_flat = {-1.0, 0.25, 0.5, 1.0};
    return data;
}

GrHssPrecomputeCompatibility expected_for(const GrHssPrecompute& data) {
    return {data.ion_species, data.ion_geometry_sha256,
            data.neutral_species, data.neutral_geometry_sha256,
            data.vdw_parameter_set_sha256, data.contact_rule};
}

std::filesystem::path temporary_file(const std::string& suffix) {
    const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    return std::filesystem::temp_directory_path() /
        ("icarion_gr_hss_precompute_" + std::to_string(stamp) + suffix);
}

std::string file_bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    std::ostringstream bytes;
    bytes << input.rdbuf();
    return bytes.str();
}

} // namespace

TEST_CASE("GR-HSS precompute writer is deterministic", "[collision][gr-hss][precompute]") {
    const auto first = temporary_file("_a.json");
    const auto second = temporary_file("_b.json");
    const auto data = example_precompute();
    write_gr_hss_precompute_file(first, data);
    write_gr_hss_precompute_file(second, data);

    REQUIRE(file_bytes(first) == file_bytes(second));
    const auto loaded = load_gr_hss_precompute_file(first, expected_for(data));
    REQUIRE(loaded.valid());
    REQUIRE(loaded.scientific_content_sha256.size() == 64);
    REQUIRE(loaded.scientific_content_sha256 ==
            ICARION::utils::sha256_bytes(gr_hss_precompute_canonical_content(loaded)));
    REQUIRE(loaded.mu_samples_flat == data.mu_samples_flat);

    std::filesystem::remove(first);
    std::filesystem::remove(second);
}

TEST_CASE("GR-HSS precompute rejects incompatible runtime geometry", "[collision][gr-hss][precompute]") {
    const auto path = temporary_file("_mismatch.json");
    const auto data = example_precompute();
    write_gr_hss_precompute_file(path, data);
    auto expected = expected_for(data);
    expected.neutral_geometry_sha256 = std::string(64, '4');
    REQUIRE_THROWS_AS(
        load_gr_hss_precompute_file(path, expected),
        std::runtime_error);
    std::filesystem::remove(path);
}

TEST_CASE("GR-HSS precompute detects scientific payload tampering", "[collision][gr-hss][precompute]") {
    const auto path = temporary_file("_tampered.json");
    const auto data = example_precompute();
    write_gr_hss_precompute_file(path, data);
    std::string bytes = file_bytes(path);
    const auto position = bytes.find("1.2e-18");
    REQUIRE(position != std::string::npos);
    bytes.replace(position, 7, "1.4e-18");
    {
        std::ofstream output(path, std::ios::binary | std::ios::trunc);
        output << bytes;
    }
    REQUIRE_THROWS_AS(
        load_gr_hss_precompute_file(path, expected_for(data)),
        std::runtime_error);
    std::filesystem::remove(path);
}
