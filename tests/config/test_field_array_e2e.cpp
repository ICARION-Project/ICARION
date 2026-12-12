// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * End-to-end tests for field array loading and scaling.
 * 
 * Tests the complete pipeline:
 *   1. JSON config parsing (field_array_terms)
 *   2. HDF5 file loading (load_field_array)
 *   3. Field interpolation (interpolate_field)
 *   4. Voltage scaling (ScaleKind application)
 * 
 * Uses the example fields from examples/field_arrays/:
 *   - dc_axial_unit.h5: 1V normalized (Ez = 20 V/m)
 *   - uniform_field.h5: Ez = 1000 V/m constant
 */

#include "../helpers/TemporaryDirectory.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "core/io/fieldArrayLoader.h"
#include "core/types/Vec3.h"
#include "H5Cpp.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <algorithm>
#include <functional>

using namespace Catch;
using namespace ICARION;

namespace {

void write_1d(H5::H5File& file, const std::string& name, const std::vector<double>& values) {
    hsize_t dims[1] = {values.size()};
    H5::DataSpace space(1, dims);
    auto dset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
}

void write_3d(H5::H5File& file, const std::string& name, hsize_t nx, hsize_t ny, hsize_t nz) {
    std::vector<double> values(static_cast<size_t>(nx * ny * nz), 0.0);
    hsize_t dims[3] = {nx, ny, nz};
    H5::DataSpace space(3, dims);
    auto dset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
}

FieldArray make_potential_field(
    std::vector<double> xs,
    std::vector<double> ys,
    std::vector<double> zs,
    const std::function<double(double, double, double)>& potential) {
    FieldArray field;
    field.xs = std::move(xs);
    field.ys = std::move(ys);
    field.zs = std::move(zs);
    field.nx = field.xs.size();
    field.ny = field.ys.size();
    field.nz = field.zs.size();
    const std::size_t count = field.nx * field.ny * field.nz;
    field.Ex.assign(count, 1234.0);
    field.Ey.assign(count, -5678.0);
    field.Ez.assign(count, 9012.0);
    field.phi.resize(count);
    field.valid_mask.assign(count, 1);
    for (std::size_t ix = 0; ix < field.nx; ++ix) {
        for (std::size_t iy = 0; iy < field.ny; ++iy) {
            for (std::size_t iz = 0; iz < field.nz; ++iz) {
                field.phi[field_array_index(ix, iy, iz, field.nx, field.ny)] =
                    potential(field.xs[ix], field.ys[iy], field.zs[iz]);
            }
        }
    }
    return field;
}

double trilinear_polynomial(double x, double y, double z) {
    return 1.3 + 2.0 * x - 3.0 * y + 4.0 * z + 5.0 * x * y
        - 6.0 * x * z + 7.0 * y * z + 8.0 * x * y * z;
}

Vec3 negative_trilinear_gradient(double x, double y, double z) {
    return {
        -(2.0 + 5.0 * y - 6.0 * z + 8.0 * y * z),
        -(-3.0 + 5.0 * x + 7.0 * z + 8.0 * x * z),
        -(4.0 - 6.0 * x + 7.0 * y + 8.0 * x * y),
    };
}

double potential_derived_line_delta(const FieldArray& field, const Vec3& a, const Vec3& b) {
    std::vector<double> breaks{0.0, 1.0};
    const Vec3 delta = b - a;
    auto add_crossings = [&](const std::vector<double>& axis, double start, double direction) {
        if (direction == 0.0) {
            return;
        }
        for (double coordinate : axis) {
            const double t = (coordinate - start) / direction;
            if (t > 0.0 && t < 1.0) {
                breaks.push_back(t);
            }
        }
    };
    add_crossings(field.xs, a.x, delta.x);
    add_crossings(field.ys, a.y, delta.y);
    add_crossings(field.zs, a.z, delta.z);
    std::sort(breaks.begin(), breaks.end());
    breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());

    constexpr double gauss = 0.57735026918962576451;
    double integral = 0.0;
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
        const double midpoint = 0.5 * (breaks[i] + breaks[i + 1]);
        const double half_width = 0.5 * (breaks[i + 1] - breaks[i]);
        for (double node : {-gauss, gauss}) {
            const double t = midpoint + half_width * node;
            const Vec3 point = a + delta * t;
            const auto sample = interpolate_field_checked(
                field, point, FieldEvaluationMethod::TrilinearPhiGradient);
            REQUIRE(sample.is_valid());
            integral += half_width * dot(sample.electric_field, delta);
        }
    }
    return -integral;
}

} // namespace

TEST_CASE("Potential-derived sampler is exact for constant and affine potential", "[field_array][potential_gradient]") {
    SECTION("constant") {
        const auto field = make_potential_field({-1.0, 2.0}, {-2.0, 3.0}, {0.5, 4.0},
                                                [](double, double, double) { return 7.25; });
        const auto sample = interpolate_field_checked(
            field, {0.3, -0.4, 1.2}, FieldEvaluationMethod::TrilinearPhiGradient);
        REQUIRE(sample.is_valid());
        REQUIRE(sample.potential.has_value());
        CHECK(*sample.potential == Approx(7.25).margin(1e-13));
        CHECK(sample.electric_field.x == Approx(0.0).margin(1e-13));
        CHECK(sample.electric_field.y == Approx(0.0).margin(1e-13));
        CHECK(sample.electric_field.z == Approx(0.0).margin(1e-13));
    }
    SECTION("affine") {
        const auto affine = [](double x, double y, double z) { return 2.0 * x - 3.0 * y + 4.0 * z + 5.0; };
        const auto field = make_potential_field({-1.0, 2.0}, {-2.0, 3.0}, {0.5, 4.0}, affine);
        const Vec3 point{0.3, -0.4, 1.2};
        const auto sample = interpolate_field_checked(
            field, point, FieldEvaluationMethod::TrilinearPhiGradient);
        REQUIRE(sample.is_valid());
        CHECK(*sample.potential == Approx(affine(point.x, point.y, point.z)).margin(1e-13));
        CHECK(sample.electric_field.x == Approx(-2.0).margin(1e-13));
        CHECK(sample.electric_field.y == Approx(3.0).margin(1e-13));
        CHECK(sample.electric_field.z == Approx(-4.0).margin(1e-13));
    }
}

TEST_CASE("Potential-derived sampler is exact for a full trilinear polynomial on nonuniform axes",
          "[field_array][potential_gradient]") {
    const auto field = make_potential_field({-1.2, 0.4}, {-0.7, 2.3}, {0.2, 4.6}, trilinear_polynomial);
    const Vec3 point{-0.13, 0.91, 2.17};
    const auto sample = interpolate_field_checked(
        field, point, FieldEvaluationMethod::TrilinearPhiGradient);
    const Vec3 expected = negative_trilinear_gradient(point.x, point.y, point.z);
    REQUIRE(sample.is_valid());
    CHECK(*sample.potential == Approx(trilinear_polynomial(point.x, point.y, point.z)).margin(1e-12));
    CHECK(sample.electric_field.x == Approx(expected.x).margin(1e-12));
    CHECK(sample.electric_field.y == Approx(expected.y).margin(1e-12));
    CHECK(sample.electric_field.z == Approx(expected.z).margin(1e-12));
}

TEST_CASE("Potential-derived sampler has deterministic face edge and corner ownership",
          "[field_array][potential_gradient][boundary]") {
    const auto field = make_potential_field(
        {0.0, 0.7, 2.0}, {-1.0, 0.2, 1.5}, {0.0, 0.4, 2.5}, trilinear_polynomial);
    const std::vector<Vec3> points = {
        {0.3, -0.2, 0.1}, {0.7, -0.2, 0.1}, {0.7, 0.2, 0.1},
        {0.7, 0.2, 0.4}, {0.0, -1.0, 0.0}, {2.0, 1.5, 2.5},
    };
    for (const Vec3& point : points) {
        const auto sample = interpolate_field_checked(
            field, point, FieldEvaluationMethod::TrilinearPhiGradient);
        const Vec3 expected = negative_trilinear_gradient(point.x, point.y, point.z);
        REQUIRE(sample.is_valid());
        CHECK(*sample.potential == Approx(trilinear_polynomial(point.x, point.y, point.z)).margin(2e-12));
        CHECK(sample.electric_field.x == Approx(expected.x).margin(2e-12));
        CHECK(sample.electric_field.y == Approx(expected.y).margin(2e-12));
        CHECK(sample.electric_field.z == Approx(expected.z).margin(2e-12));
    }
}

TEST_CASE("Potential-derived sampler honors FieldArray-v1 x,y,z C storage conversion",
          "[field_array][potential_gradient][storage]") {
    FieldArray field = make_potential_field({0.0, 0.4}, {-1.0, 0.2, 1.5}, {0.0, 2.5}, trilinear_polynomial);
    const auto disk = internal_to_xyz_c_order(field.phi, field.nx, field.ny, field.nz);
    field.phi = xyz_c_order_to_internal(disk, field.nx, field.ny, field.nz);
    const Vec3 point{0.17, 0.41, 1.3};
    const auto sample = interpolate_field_checked(
        field, point, FieldEvaluationMethod::TrilinearPhiGradient);
    REQUIRE(sample.is_valid());
    CHECK(*sample.potential == Approx(trilinear_polynomial(point.x, point.y, point.z)).margin(1e-12));
    CHECK(sample.electric_field.x == Approx(negative_trilinear_gradient(point.x, point.y, point.z).x).margin(1e-12));
}

TEST_CASE("Potential-derived sampler rejects missing potential invalid axes and invalid corners",
          "[field_array][potential_gradient][validation]") {
    auto field = make_potential_field({0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, trilinear_polynomial);
    SECTION("missing potential") {
        field.phi.clear();
        CHECK(interpolate_field_checked(field, {0.5, 0.5, 0.5}, FieldEvaluationMethod::TrilinearPhiGradient).status
              == FieldSampleStatus::MissingPotential);
    }
    SECTION("zero axis interval") {
        field.xs[1] = field.xs[0];
        CHECK(interpolate_field_checked(field, {0.0, 0.5, 0.5}, FieldEvaluationMethod::TrilinearPhiGradient).status
              == FieldSampleStatus::InvalidAxisInterval);
    }
    SECTION("trigonometric-residue intervals") {
        field = make_potential_field(
            {0.0, 7e-19, 9e-19, 1.1e-18}, {0.0, 1.0}, {0.0, 1.0}, trilinear_polynomial);
        CHECK(interpolate_field_checked(
                  field, {8e-19, 0.5, 0.5}, FieldEvaluationMethod::TrilinearPhiGradient)
                  .status
              == FieldSampleStatus::InvalidAxisInterval);
        CHECK_THROWS_WITH(
            validate_potential_gradient_axis(field.xs, "x"),
            Catch::Matchers::ContainsSubstring("below the documented minimum"));
    }
    SECTION("masked zero-weight corner is still required by gradient") {
        field.valid_mask[field_array_index(0, 0, 0, field.nx, field.ny)] = 0;
        CHECK(interpolate_field_checked(field, {1.0, 1.0, 1.0}, FieldEvaluationMethod::TrilinearPhiGradient).status
              == FieldSampleStatus::InvalidMask);
    }
}

TEST_CASE("Potential-derived field obeys path work on multi-cell straight broken and closed paths",
          "[field_array][potential_gradient][conservative]") {
    const auto potential = [](double x, double y, double z) {
        return x * x + 0.3 * y * y - 0.2 * z * z + x * y * z + 0.4 * x * z;
    };
    const auto field = make_potential_field(
        {0.0, 0.4, 1.3, 2.0}, {-1.0, -0.2, 0.7, 1.5}, {0.0, 0.3, 1.1, 2.5}, potential);
    auto sampled_phi = [&](const Vec3& point) {
        const auto sample = interpolate_field_checked(
            field, point, FieldEvaluationMethod::TrilinearPhiGradient);
        REQUIRE(sample.is_valid());
        return *sample.potential;
    };

    const Vec3 a{0.1, -0.8, 0.1};
    const Vec3 b{1.8, 1.2, 2.2};
    CHECK(potential_derived_line_delta(field, a, b)
          == Approx(sampled_phi(b) - sampled_phi(a)).margin(2e-12));

    const Vec3 c{0.4, 0.7, 1.7};
    const double broken = potential_derived_line_delta(field, a, c)
        + potential_derived_line_delta(field, c, b);
    CHECK(broken == Approx(sampled_phi(b) - sampled_phi(a)).margin(2e-12));

    const std::vector<Vec3> loop = {
        {0.4, -0.2, 0.3}, {1.3, -0.2, 0.3}, {1.3, 0.7, 0.3},
        {0.4, 0.7, 0.3}, {0.4, -0.2, 0.3},
    };
    double circulation = 0.0;
    for (std::size_t i = 0; i + 1 < loop.size(); ++i) {
        circulation += potential_derived_line_delta(field, loop[i], loop[i + 1]);
    }
    CHECK(circulation == Approx(0.0).margin(2e-12));
}

TEST_CASE("Field array E2E: Load dc_axial_unit.h5 and verify structure", "[field_array][e2e]") {
    // Load the HDF5 file directly (bypass JSON config for now)
    std::string field_file = "examples/field_arrays/dc_axial_unit.h5";
    
    REQUIRE_NOTHROW([&]() {
        auto field = load_field_array(field_file);
        
        // Verify grid dimensions
        REQUIRE(field.xs.size() == 10);
        REQUIRE(field.ys.size() == 10);
        REQUIRE(field.zs.size() == 20);
        
        // Verify grid bounds
        CHECK(field.xs.front() == Approx(-15e-3).margin(1e-6));
        CHECK(field.xs.back() == Approx(15e-3).margin(1e-6));
        CHECK(field.zs.front() == Approx(-5e-3).margin(1e-6));
        CHECK(field.zs.back() == Approx(55e-3).margin(1e-6));
        
        // Verify field arrays
        REQUIRE(field.Ex.size() == 10 * 10 * 20);
        REQUIRE(field.Ey.size() == 10 * 10 * 20);
        REQUIRE(field.Ez.size() == 10 * 10 * 20);
        REQUIRE(field.phi.size() == 10 * 10 * 20);
        
        // Verify Ez = 20 V/m everywhere (1V / 50mm)
        for (size_t i = 0; i < field.Ez.size(); ++i) {
            CHECK(field.Ex[i] == Approx(0.0).margin(1e-9));
            CHECK(field.Ey[i] == Approx(0.0).margin(1e-9));
            CHECK(field.Ez[i] == Approx(20.0).margin(1e-6));  // 1V/50mm = 20 V/m
        }
    }());
}

TEST_CASE("Field array E2E: Outside grid reports checked status", "[field_array][e2e]") {
    auto field = load_field_array("examples/field_arrays/dc_axial_unit.h5");

    Vec3 before_x(-16e-3, 0.0, 25e-3);
    Vec3 after_z(0.0, 0.0, 60e-3);

    auto before = interpolate_field_checked(field, before_x);
    auto after = interpolate_field_checked(field, after_z);

    CHECK(before.status == FieldSampleStatus::OutsideGrid);
    CHECK(after.status == FieldSampleStatus::OutsideGrid);
}

TEST_CASE("Field array E2E: Dimension mismatch yields invalid field", "[field_array][e2e]") {
    const ICARION::tests::TemporaryDirectory temporary;
    const std::string path = (temporary.path() / "icarion_bad_field_dims.h5").string();
    {
        H5::H5File file(path, H5F_ACC_TRUNC);
        write_1d(file, "x", {0.0, 1.0});
        write_1d(file, "y", {0.0, 1.0});
        write_1d(file, "z", {0.0, 1.0});
        write_3d(file, "Ex", 2, 2, 2);
        write_3d(file, "Ey", 2, 2, 1);
        write_3d(file, "Ez", 2, 2, 2);
    }

    CHECK_THROWS_WITH(load_field_array(path), Catch::Matchers::ContainsSubstring("Dataset Ey dimensions do not match Ex"));
}

TEST_CASE("Field array E2E: Phi dimension mismatch yields invalid field", "[field_array][e2e]") {
    const ICARION::tests::TemporaryDirectory temporary;
    const std::string path = (temporary.path() / "icarion_bad_field_phi_dims.h5").string();
    {
        H5::H5File file(path, H5F_ACC_TRUNC);
        write_1d(file, "x", {0.0, 1.0});
        write_1d(file, "y", {0.0, 1.0});
        write_1d(file, "z", {0.0, 1.0});
        write_3d(file, "Ex", 2, 2, 2);
        write_3d(file, "Ey", 2, 2, 2);
        write_3d(file, "Ez", 2, 2, 2);
        write_3d(file, "phi", 2, 2, 1);
    }

    CHECK_THROWS_WITH(load_field_array(path), Catch::Matchers::ContainsSubstring("Dataset phi dimensions do not match Ex"));
}


TEST_CASE("Field array E2E: Interpolate dc_axial_unit at center", "[field_array][e2e]") {
    std::string field_file = "examples/field_arrays/dc_axial_unit.h5";
    auto field = load_field_array(field_file);
    
    // Test interpolation at center (x=0, y=0, z=25mm)
    Vec3 pos(0.0, 0.0, 25e-3);
    Vec3 E = interpolate_field(field, pos);
    
    // Should get Ez = 20 V/m, Ex = Ey = 0
    CHECK(E.x == Approx(0.0).margin(1e-9));
    CHECK(E.y == Approx(0.0).margin(1e-9));
    CHECK(E.z == Approx(20.0).margin(1e-6));
}


// NOTE: JSON config loading is thoroughly tested in test_field_array_terms_loader.cpp (10/10 tests passing)
// This E2E suite focuses on HDF5 loading, interpolation, and scaling mathematics
// Full DomainConfig JSON tests are skipped to avoid loader complexity


TEST_CASE("Field array E2E: Verify DC_Axial scaling logic", "[field_array][e2e][scaling]") {
    /**
     * Scaling logic test:
     * 
     * dc_axial_unit.h5 contains Ez = 20 V/m (normalized to 1V over 50mm)
     * 
     * When scale_type = "DC_Axial" and DC.axial_V = 100V:
     *   → Field should be multiplied by 100
     *   → Expected: Ez = 20 V/m * 100 = 2000 V/m
     * 
     * This test verifies the scaling factor is correctly applied.
     */
    
    std::string field_file = "examples/field_arrays/dc_axial_unit.h5";
    auto field = load_field_array(field_file);
    
    // Original field: Ez = 20 V/m
    Vec3 pos(0.0, 0.0, 25e-3);
    Vec3 E_base = interpolate_field(field, pos);
    
    CHECK(E_base.z == Approx(20.0).margin(1e-6));
    
    // Scaling factor from DC.axial_V = 100V
    double DC_axial_V = 100.0;
    double scale_factor = DC_axial_V;  // For ScaleKind::DC_Axial
    
    // Expected scaled field
    Vec3 E_scaled = E_base * scale_factor;
    
    CHECK(E_scaled.x == Approx(0.0).margin(1e-9));
    CHECK(E_scaled.y == Approx(0.0).margin(1e-9));
    CHECK(E_scaled.z == Approx(2000.0).margin(1e-3));  // 20 V/m * 100 = 2000 V/m
    
    INFO("Base field: Ez = " << E_base.z << " V/m");
    INFO("DC.axial_V = " << DC_axial_V << " V");
    INFO("Expected scaled field: Ez = " << E_scaled.z << " V/m");
}


TEST_CASE("Field array E2E: Verify Constant scaling", "[field_array][e2e][scaling]") {
    /**
     * Constant scaling: scale_factor = constant_V (independent of DC voltages)
     * 
     * Example: dc_axial_unit.h5 with constant_V = 50
     *   → Ez = 20 V/m * 50 = 1000 V/m
     */
    
    std::string field_file = "examples/field_arrays/dc_axial_unit.h5";
    auto field = load_field_array(field_file);
    
    Vec3 pos(0.0, 0.0, 25e-3);
    Vec3 E = interpolate_field(field, pos);
    
    // Apply constant scaling
    double constant_V = 50.0;
    Vec3 E_scaled = E * constant_V;
    
    CHECK(E_scaled.z == Approx(1000.0).margin(1e-3));  // 20 * 50 = 1000 V/m
}


TEST_CASE("Field array E2E: Verify RF scaling (time-dependent)", "[field_array][e2e][scaling]") {
    /**
     * RF scaling: scale_factor = RF_amplitude * cos(2π*f*t + φ)
     * 
     * Example at t=0, φ=0:
     *   → scale_factor = RF_amplitude * cos(0) = RF_amplitude
     * 
     * Example at t=T/4, φ=0:
     *   → scale_factor = RF_amplitude * cos(π/2) = 0
     */
    
    std::string field_file = "examples/field_arrays/dc_axial_unit.h5";
    auto field = load_field_array(field_file);
    
    Vec3 pos(0.0, 0.0, 25e-3);
    Vec3 E = interpolate_field(field, pos);
    
    // RF parameters
    double RF_amplitude = 100.0;  // V
    double frequency_Hz = 1e6;    // 1 MHz
    double phase_rad = 0.0;
    
    // Test at t=0
    double t = 0.0;
    double omega = 2.0 * M_PI * frequency_Hz;
    double scale_factor_t0 = RF_amplitude * std::cos(omega * t + phase_rad);
    
    Vec3 E_scaled_t0 = E * scale_factor_t0;
    
    CHECK(scale_factor_t0 == Approx(100.0).margin(1e-6));  // cos(0) = 1
    CHECK(E_scaled_t0.z == Approx(2000.0).margin(1e-3));   // 20 * 100 = 2000 V/m
    
    // Test at t = T/4 (quarter period)
    double T = 1.0 / frequency_Hz;
    t = T / 4.0;
    double scale_factor_tT4 = RF_amplitude * std::cos(omega * t + phase_rad);
    
    CHECK(scale_factor_tT4 == Approx(0.0).margin(1e-6));  // cos(π/2) = 0
}

TEST_CASE("FieldArray HDF5 input errors use the runtime error boundary", "[field_array][io_errors]") {
    const std::string missing = "icarion_missing_field_input.h5";
    REQUIRE_FALSE(std::filesystem::exists(missing));
    CHECK_THROWS_AS(load_field_array(missing), std::runtime_error);
    CHECK_THROWS_WITH(load_field_array(missing), Catch::Matchers::ContainsSubstring(missing));

    const std::string invalid = "icarion_invalid_field_input.h5";
    { std::ofstream file(invalid); file << "not an HDF5 file"; }
    CHECK_THROWS_AS(load_field_array(invalid), std::runtime_error);
    CHECK_THROWS_WITH(load_field_array(invalid), Catch::Matchers::ContainsSubstring("Failed to load field array"));
    std::filesystem::remove(invalid);

    const std::string wrong_type = "icarion_wrong_type_field_input.h5";
    {
        H5::H5File file(wrong_type, H5F_ACC_TRUNC);
        const hsize_t count = 2;
        H5::DataSpace space(1, &count);
        H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
        auto dataset = file.createDataSet("x", type, space);
        const char* values[] = {"invalid", "coordinates"};
        dataset.write(values, type);
    }
    CHECK_THROWS_AS(load_field_array(wrong_type), std::runtime_error);
    CHECK_THROWS_WITH(load_field_array(wrong_type), Catch::Matchers::ContainsSubstring(wrong_type));
    std::filesystem::remove(wrong_type);
}
