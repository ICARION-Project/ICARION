// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include "../helpers/TemporaryDirectory.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "core/io/fieldArrayLoader.h"
#include "fieldsolver/io/RotationalSymmetricRZWriter.h"
#include "fieldsolver/io/fieldWriter.h"

#include "H5Cpp.h"

#include <cmath>
#include <filesystem>
#include <limits>
#include <vector>

using namespace Catch;
using ICARION::fieldsolver::RotationalSymmetricFieldMap;
using ICARION::fieldsolver::write_rotational_symmetric_rz_hdf5;

namespace {

FieldArray make_test_field(bool include_phi) {
    FieldArray field;
    field.nx = 2;
    field.ny = 2;
    field.nz = 2;
    field.xs = {0.0, 1.0};
    field.ys = {0.0, 1.0};
    field.zs = {0.0, 1.0};
    field.Ex.assign(8, 1.0);
    field.Ey.assign(8, 2.0);
    field.Ez.assign(8, 3.0);
    if (include_phi) {
        field.phi.assign(8, 4.0);
    }
    return field;
}

FieldArray make_sentinel_field() {
    FieldArray field;
    field.nx = 2;
    field.ny = 3;
    field.nz = 4;
    field.xs = {0.0, 1.0};
    field.ys = {0.0, 2.0, 4.0};
    field.zs = {0.0, 3.0, 6.0, 9.0};
    const std::size_t n = field.nx * field.ny * field.nz;
    field.Ex.resize(n);
    field.Ey.resize(n);
    field.Ez.resize(n);
    field.phi.resize(n);
    for (std::size_t ix = 0; ix < field.nx; ++ix) {
        for (std::size_t iy = 0; iy < field.ny; ++iy) {
            for (std::size_t iz = 0; iz < field.nz; ++iz) {
                const auto idx = field_array_index(ix, iy, iz, field.nx, field.ny);
                const double value = 100.0 * ix + 10.0 * iy + iz;
                field.Ex[idx] = value;
                field.Ey[idx] = value + 1000.0;
                field.Ez[idx] = value + 2000.0;
                field.phi[idx] = value + 3000.0;
            }
        }
    }
    return field;
}

RotationalSymmetricFieldMap make_test_rz_field() {
    RotationalSymmetricFieldMap field;
    field.nr = 3;
    field.nz = 4;
    field.r_m = {0.0, 1.0, 2.0};
    field.z_m = {-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0};
    const std::size_t size = static_cast<std::size_t>(field.nr * field.nz);
    for (std::size_t idx = 0; idx < size; ++idx) {
        field.potential_V.push_back(static_cast<double>(idx));
        field.electric_r_V_per_m.push_back(10.0 + static_cast<double>(idx));
        field.electric_z_V_per_m.push_back(20.0 + static_cast<double>(idx));
    }
    return field;
}

std::vector<hsize_t> dataset_dims(const std::string& path, const std::string& name) {
    H5::H5File file(path, H5F_ACC_RDONLY);
    auto dset = file.openDataSet(name);
    auto space = dset.getSpace();
    const int ndims = space.getSimpleExtentNdims();
    std::vector<hsize_t> dims(static_cast<std::size_t>(ndims));
    space.getSimpleExtentDims(dims.data(), nullptr);
    return dims;
}

std::string read_string_attr(H5::H5Object& object, const std::string& name) {
    auto attr = object.openAttribute(name);
    H5::StrType type = attr.getStrType();
    std::string value;
    attr.read(type, value);
    return value;
}

void write_string_attr(H5::H5Object& object, const std::string& name, const std::string& value) {
    auto attr = object.openAttribute(name);
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    attr.write(type, value);
}

void create_string_attr(H5::H5Object& object, const std::string& name, const std::string& value) {
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    auto attr = object.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, value);
}

template <typename T>
void create_scalar_attr(H5::H5Object& object, const std::string& name, const H5::PredType& type,
                        const T& value) {
    auto attr = object.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, &value);
}

} // namespace

TEST_CASE("Field writer round-trips runtime field array contract", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_roundtrip.h5");
    auto original = make_test_field(true);

    write_fieldarray_hdf5(path, original);
    auto loaded = load_field_array(path);

    REQUIRE(loaded.is_valid());
    REQUIRE(loaded.Ex.size() == original.Ex.size());
    REQUIRE(loaded.phi.size() == original.phi.size());
    CHECK(loaded.Ex.front() == Approx(1.0));
    CHECK(loaded.Ey.front() == Approx(2.0));
    CHECK(loaded.Ez.front() == Approx(3.0));
    CHECK(loaded.phi.front() == Approx(4.0));
}

TEST_CASE("Field loader ignores historical optional recovery attributes", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_historical_attributes.h5");
    auto original = make_test_field(true);
    write_fieldarray_hdf5(path, original);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        create_string_attr(file, "field_gradient_method", "historical-experimental");
        create_string_attr(file, "field_gradient_weighting", "historical");
        create_scalar_attr(file, "field_gradient_recovery_version", H5::PredType::NATIVE_INT, 1);
        create_scalar_attr(file, "recovered_node_association_count", H5::PredType::NATIVE_INT, 8);
        create_scalar_attr(file, "recovery_build_seconds", H5::PredType::NATIVE_DOUBLE, 0.1);
        create_scalar_attr(file, "recovery_memory_bytes", H5::PredType::NATIVE_DOUBLE, 1024.0);
        create_scalar_attr(file, "recovery_energy_relative_change", H5::PredType::NATIVE_DOUBLE,
                           0.01);
    }

    const auto loaded = load_field_array(path);
    REQUIRE(loaded.is_valid());
    CHECK(loaded.Ex == original.Ex);
    CHECK(loaded.phi == original.phi);
}

TEST_CASE("Field writer allows optional phi to be omitted", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_without_phi.h5");
    auto original = make_test_field(false);

    write_fieldarray_hdf5(path, original);
    auto loaded = load_field_array(path);

    REQUIRE(loaded.is_valid());
    CHECK(loaded.phi.empty());
    CHECK(loaded.Ex.front() == Approx(1.0));
    CHECK(loaded.Ey.front() == Approx(2.0));
    CHECK(loaded.Ez.front() == Approx(3.0));
}

TEST_CASE("Field writer stores v1 metadata, mask, and direct xyz C-order layout", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_v1_sentinel.h5");
    auto original = make_sentinel_field();
    original.metadata.source_backend = "sentinel";

    write_fieldarray_hdf5(path, original);

    H5::H5File file(path, H5F_ACC_RDONLY);
    CHECK(read_string_attr(file, "icarion_artifact_type") == "field_array");
    CHECK(read_string_attr(file, "field_array_format_version") == "1.0.0");
    CHECK(read_string_attr(file, "storage_order") == "C");
    CHECK(read_string_attr(file, "indexing_semantics") == "field[ix,iy,iz]");
    CHECK(read_string_attr(file, "source_backend") == "sentinel");
    {
        auto x = file.openDataSet("x");
        auto ex = file.openDataSet("Ex");
        CHECK(read_string_attr(x, "units") == "m");
        CHECK(read_string_attr(ex, "units") == "V/m");
        CHECK(read_string_attr(ex, "component") == "x");
    }
    CHECK(dataset_dims(path, "Ex") == std::vector<hsize_t>{2, 3, 4});
    CHECK(dataset_dims(path, "valid_mask") == std::vector<hsize_t>{2, 3, 4});

    std::vector<double> ex_disk(2 * 3 * 4, 0.0);
    file.openDataSet("Ex").read(ex_disk.data(), H5::PredType::NATIVE_DOUBLE);
    CHECK(ex_disk[field_array_disk_index(1, 2, 3, 3, 4)] == Approx(123.0));

    std::vector<std::uint8_t> mask_disk(2 * 3 * 4, 0);
    file.openDataSet("valid_mask").read(mask_disk.data(), H5::PredType::NATIVE_UINT8);
    CHECK(mask_disk[field_array_disk_index(1, 2, 3, 3, 4)] == 1);

    auto loaded = load_field_array(path);
    REQUIRE(loaded.is_valid());
    CHECK(loaded.metadata.format_version == "1.0.0");
    CHECK(loaded.Ex[field_array_index(1, 2, 3, 2, 3)] == Approx(123.0));
    const auto sample = interpolate_field_checked(loaded, Vec3{1.0, 4.0, 9.0});
    REQUIRE(sample.status == FieldSampleStatus::Valid);
    CHECK(sample.electric_field.x == Approx(123.0));
}

TEST_CASE("Field writer stores invalid nodes as NaN and loader accepts mask-zero NaNs", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_mask_nan.h5");
    auto field = make_test_field(true);
    field.valid_mask.assign(field.nx * field.ny * field.nz, 1);
    field.valid_mask[3] = 0;

    write_fieldarray_hdf5(path, field);

    H5::H5File file(path, H5F_ACC_RDONLY);
    std::vector<double> ex_disk(8, 0.0);
    file.openDataSet("Ex").read(ex_disk.data(), H5::PredType::NATIVE_DOUBLE);
    CHECK(std::isnan(ex_disk[field_array_disk_index(1, 1, 0, 2, 2)]));

    auto loaded = load_field_array(path);
    REQUIRE(loaded.is_valid());
    CHECK_FALSE(loaded.node_is_valid(3));
    CHECK(interpolate_field_checked(loaded, Vec3{0.5, 0.5, 0.5}).status == FieldSampleStatus::InvalidMask);
}

TEST_CASE("Field interpolation checks only contributing trilinear nodes", "[fieldsolver][io]") {
    auto field = make_test_field(true);
    field.nx = 4;
    field.ny = 4;
    field.nz = 4;
    field.xs = {0.0, 1.0, 2.0, 3.0};
    field.ys = {0.0, 1.0, 2.0, 3.0};
    field.zs = {0.0, 1.0, 2.0, 3.0};
    field.Ex.assign(64, 1.0);
    field.Ey.assign(64, 2.0);
    field.Ez.assign(64, 3.0);
    field.phi.assign(64, 4.0);
    const auto far_idx = field_array_index(3, 3, 3, field.nx, field.ny);
    field.Ex[far_idx] = std::numeric_limits<double>::quiet_NaN();

    for (int i = 0; i < 100; ++i) {
        const auto sample = interpolate_field_checked(field, Vec3{0.25, 0.25, 0.25});
        REQUIRE(sample.status == FieldSampleStatus::Valid);
        CHECK(sample.electric_field.x == Approx(1.0));
        REQUIRE(sample.potential.has_value());
        CHECK(*sample.potential == Approx(4.0));
    }
}

TEST_CASE("Field interpolation ignores zero-weight masked boundary nodes", "[fieldsolver][io]") {
    auto field = make_test_field(true);
    field.nx = 3;
    field.ny = 3;
    field.nz = 3;
    field.xs = {0.0, 1.0, 2.0};
    field.ys = {0.0, 1.0, 2.0};
    field.zs = {0.0, 1.0, 2.0};
    field.Ex.assign(27, 1.0);
    field.Ey.assign(27, 2.0);
    field.Ez.assign(27, 3.0);
    field.phi.assign(27, 4.0);
    field.valid_mask.assign(27, 1);

    auto mask_node = [&](std::size_t ix, std::size_t iy, std::size_t iz) {
        const auto idx = field_array_index(ix, iy, iz, field.nx, field.ny);
        field.valid_mask[idx] = 0;
        field.Ex[idx] = std::numeric_limits<double>::quiet_NaN();
        field.Ey[idx] = std::numeric_limits<double>::quiet_NaN();
        field.Ez[idx] = std::numeric_limits<double>::quiet_NaN();
        field.phi[idx] = std::numeric_limits<double>::quiet_NaN();
    };

    for (std::size_t iy = 0; iy < field.ny; ++iy) {
        for (std::size_t iz = 0; iz < field.nz; ++iz) {
            mask_node(1, iy, iz);
        }
    }
    CHECK(interpolate_field_checked(field, Vec3{2.0, 1.0, 1.0}).status == FieldSampleStatus::Valid);
    REQUIRE(interpolate_field_checked(field, Vec3{2.0, 1.0, 1.0}).potential.has_value());

    auto first_x = field;
    first_x.valid_mask.assign(27, 1);
    first_x.Ex.assign(27, 1.0);
    first_x.Ey.assign(27, 2.0);
    first_x.Ez.assign(27, 3.0);
    first_x.phi.assign(27, 4.0);
    for (std::size_t iy = 0; iy < first_x.ny; ++iy) {
        for (std::size_t iz = 0; iz < first_x.nz; ++iz) {
            const auto idx = field_array_index(1, iy, iz, first_x.nx, first_x.ny);
            first_x.valid_mask[idx] = 0;
            first_x.Ex[idx] = std::numeric_limits<double>::quiet_NaN();
            first_x.Ey[idx] = std::numeric_limits<double>::quiet_NaN();
            first_x.Ez[idx] = std::numeric_limits<double>::quiet_NaN();
            first_x.phi[idx] = std::numeric_limits<double>::quiet_NaN();
        }
    }
    CHECK(interpolate_field_checked(first_x, Vec3{0.0, 1.0, 1.0}).status == FieldSampleStatus::Valid);

    auto final_y = make_test_field(true);
    final_y.nx = 3;
    final_y.ny = 3;
    final_y.nz = 3;
    final_y.xs = {0.0, 1.0, 2.0};
    final_y.ys = {0.0, 1.0, 2.0};
    final_y.zs = {0.0, 1.0, 2.0};
    final_y.Ex.assign(27, 1.0);
    final_y.Ey.assign(27, 2.0);
    final_y.Ez.assign(27, 3.0);
    final_y.phi.assign(27, 4.0);
    final_y.valid_mask.assign(27, 1);
    for (std::size_t ix = 0; ix < final_y.nx; ++ix) {
        for (std::size_t iz = 0; iz < final_y.nz; ++iz) {
            final_y.valid_mask[field_array_index(ix, 1, iz, final_y.nx, final_y.ny)] = 0;
        }
    }
    CHECK(interpolate_field_checked(final_y, Vec3{1.0, 2.0, 1.0}).status == FieldSampleStatus::Valid);

    auto final_z = final_y;
    final_z.valid_mask.assign(27, 1);
    for (std::size_t ix = 0; ix < final_z.nx; ++ix) {
        for (std::size_t iy = 0; iy < final_z.ny; ++iy) {
            final_z.valid_mask[field_array_index(ix, iy, 1, final_z.nx, final_z.ny)] = 0;
        }
    }
    CHECK(interpolate_field_checked(final_z, Vec3{1.0, 1.0, 2.0}).status == FieldSampleStatus::Valid);
}

TEST_CASE("Field loader rejects malformed v1 files", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_bad_v1.h5");
    auto field = make_test_field(true);
    write_fieldarray_hdf5(path, field);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto ex = file.openDataSet("Ex");
        std::vector<double> values(8, 1.0);
        values[0] = std::numeric_limits<double>::quiet_NaN();
        ex.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    }
    CHECK_THROWS_WITH(load_field_array(path), Catch::Matchers::ContainsSubstring("non-finite values at a valid node"));
}

TEST_CASE("Field loader rejects wrong v1 validity semantics", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_bad_mask_semantics.h5");
    auto field = make_test_field(true);
    write_fieldarray_hdf5(path, field);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        write_string_attr(file, "validity_semantics", "valid_mask=0:usable;1:invalid");
    }

    CHECK_THROWS_WITH(load_field_array(path),
                      Catch::Matchers::ContainsSubstring("validity_semantics"));
}

TEST_CASE("Field loader rejects finite invalid v1 nodes", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_field_writer_finite_invalid_nodes.h5");
    auto field = make_test_field(true);
    field.valid_mask.assign(field.nx * field.ny * field.nz, 1);
    field.valid_mask[0] = 0;
    write_fieldarray_hdf5(path, field);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        for (const std::string name : {"Ex", "Ey", "Ez", "phi"}) {
            std::vector<double> values(8, 0.0);
            file.openDataSet(name).read(values.data(), H5::PredType::NATIVE_DOUBLE);
            values[field_array_disk_index(0, 0, 0, 2, 2)] = 1.0;
            file.openDataSet(name).write(values.data(), H5::PredType::NATIVE_DOUBLE);
        }
    }

    CHECK_THROWS_WITH(load_field_array(path),
                      Catch::Matchers::ContainsSubstring("invalid nodes must contain NaN"));
}

TEST_CASE("Strict FieldArray validation rejects malformed axes", "[fieldsolver][io]") {
    auto duplicate_axis = make_test_field(true);
    duplicate_axis.xs = {0.0, 0.0};
    CHECK_THROWS_WITH(validate_field_array_strict(duplicate_axis),
                      Catch::Matchers::ContainsSubstring("strictly increasing"));

    auto descending_axis = make_test_field(true);
    descending_axis.ys = {1.0, 0.0};
    CHECK_THROWS_WITH(validate_field_array_strict(descending_axis),
                      Catch::Matchers::ContainsSubstring("strictly increasing"));
}

TEST_CASE("GPU-compatible FieldArray validation rejects masks, non-finite data, and nonuniform axes", "[fieldsolver][io]") {
    FieldArrayValidationOptions gpu_options;
    gpu_options.require_uniform_spacing = true;
    gpu_options.require_all_nodes_valid = true;

    auto all_valid_uniform = make_test_field(true);
    CHECK_NOTHROW(validate_field_array_strict(all_valid_uniform, gpu_options));

    auto masked = make_test_field(true);
    masked.valid_mask.assign(masked.nx * masked.ny * masked.nz, 1);
    masked.valid_mask[0] = 0;
    CHECK_THROWS(validate_field_array_strict(masked, gpu_options));

    auto non_finite = make_test_field(true);
    non_finite.Ex[0] = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_WITH(validate_field_array_strict(non_finite, gpu_options),
                      Catch::Matchers::ContainsSubstring("non-finite"));

    auto nonuniform = make_test_field(true);
    nonuniform.nx = 3;
    nonuniform.xs = {0.0, 1.0, 3.0};
    nonuniform.Ex.assign(12, 1.0);
    nonuniform.Ey.assign(12, 2.0);
    nonuniform.Ez.assign(12, 3.0);
    nonuniform.phi.assign(12, 4.0);
    CHECK_THROWS_WITH(validate_field_array_strict(nonuniform, gpu_options),
                      Catch::Matchers::ContainsSubstring("not uniformly spaced"));
}

TEST_CASE("Field writer rejects valid-node NaN", "[fieldsolver][io]") {
    auto field = make_test_field(true);
    field.Ex[0] = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_WITH(write_fieldarray_hdf5(ICARION::tests::temporary_path("icarion_field_writer_valid_nan.h5"), field),
                      Catch::Matchers::ContainsSubstring("non-finite values at a valid node"));
}

TEST_CASE("Field writer rejects inconsistent optional phi", "[fieldsolver][io]") {
    auto original = make_test_field(true);
    original.phi.pop_back();

    CHECK_THROWS_AS(write_fieldarray_hdf5(ICARION::tests::temporary_path("icarion_bad_phi_write.h5"), original), std::runtime_error);
}

TEST_CASE("RZ diagnostic writer stores native rotationally symmetric grid", "[fieldsolver][io]") {
    const std::string path = ICARION::tests::temporary_path("icarion_rz_diagnostic_writer.h5");
    auto field = make_test_rz_field();

    write_rotational_symmetric_rz_hdf5(path, field);

    const std::vector<hsize_t> r_dims{3};
    const std::vector<hsize_t> z_dims{4};
    const std::vector<hsize_t> rz_dims{3, 4};
    CHECK(dataset_dims(path, "r") == r_dims);
    CHECK(dataset_dims(path, "z") == z_dims);
    CHECK(dataset_dims(path, "phi") == rz_dims);
    CHECK(dataset_dims(path, "Er") == rz_dims);
    CHECK(dataset_dims(path, "Ez") == rz_dims);

    H5::H5File file(path, H5F_ACC_RDONLY);
    auto r = file.openDataSet("r");
    auto z = file.openDataSet("z");
    auto phi = file.openDataSet("phi");
    auto er = file.openDataSet("Er");
    auto ez = file.openDataSet("Ez");
    auto mask = file.openDataSet("valid_mask");
    CHECK(read_string_attr(r, "units") == "m");
    CHECK(read_string_attr(z, "units") == "m");
    CHECK(read_string_attr(phi, "units") == "V");
    CHECK(read_string_attr(er, "units") == "V/m");
    CHECK(read_string_attr(er, "component") == "r");
    CHECK(read_string_attr(ez, "units") == "V/m");
    CHECK(read_string_attr(ez, "component") == "z");
    CHECK(read_string_attr(mask, "validity_semantics") == "valid_mask=1:usable;0:invalid");
    std::vector<double> values(field.potential_V.size(), 0.0);
    phi.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    CHECK(values.front() == Approx(0.0));
    CHECK(values.back() == Approx(static_cast<double>(field.potential_V.size() - 1)));
    CHECK(values[static_cast<std::size_t>(1 * field.nz + 2)]
          == Approx(field.potential_V[static_cast<std::size_t>(1 + field.nr * 2)]));
}

TEST_CASE("RZ diagnostic writer rejects inconsistent grid arrays", "[fieldsolver][io]") {
    auto field = make_test_rz_field();
    field.electric_r_V_per_m.pop_back();

    CHECK_THROWS_AS(
        write_rotational_symmetric_rz_hdf5(ICARION::tests::temporary_path("icarion_bad_rz_writer.h5"), field),
        std::runtime_error);
}

TEST_CASE("RZ diagnostic writer rejects non-finite and non-monotonic data", "[fieldsolver][io]") {
    auto nonfinite = make_test_rz_field();
    nonfinite.electric_z_V_per_m[0] = std::numeric_limits<double>::infinity();
    CHECK_THROWS_WITH(
        write_rotational_symmetric_rz_hdf5(ICARION::tests::temporary_path("icarion_bad_rz_writer_nonfinite.h5"), nonfinite),
        Catch::Matchers::ContainsSubstring("finite"));

    auto bad_axis = make_test_rz_field();
    bad_axis.r_m[1] = bad_axis.r_m[0];
    CHECK_THROWS_WITH(
        write_rotational_symmetric_rz_hdf5(ICARION::tests::temporary_path("icarion_bad_rz_writer_axis.h5"), bad_axis),
        Catch::Matchers::ContainsSubstring("strictly increasing"));
}

TEST_CASE("Optional solver metadata round-trips without changing FieldArray v1", "[fieldsolver][io]") {
    const auto path = (std::filesystem::temp_directory_path() / "icarion_solver_metadata_roundtrip.h5").string();
    auto original = make_test_field(true);
    SECTION("Converged") {
        original.metadata.solver_converged = 1;
    }
    SECTION("Explicitly not converged") {
        original.metadata.solver_converged = 0;
    }
    SECTION("Legacy v1 without optional metadata") {
        // Leave all four attributes absent, as in older FieldArray-v1 files.
    }
    if (original.metadata.solver_converged.has_value()) {
        original.metadata.solver_algorithm = "conjugate_gradient";
        original.metadata.solver_preconditioner = "none";
        original.metadata.solver_stopping_measure = "recursive_residual_l2_scaled_by_max_1_rhs_l2";
    }
    write_fieldarray_hdf5(path, original);
    const auto loaded = load_field_array(path);
    CHECK(loaded.metadata.format_version == "1.0.0");
    CHECK(loaded.metadata.solver_algorithm == original.metadata.solver_algorithm);
    CHECK(loaded.metadata.solver_preconditioner == original.metadata.solver_preconditioner);
    CHECK(loaded.metadata.solver_stopping_measure == original.metadata.solver_stopping_measure);
    CHECK(loaded.metadata.solver_converged == original.metadata.solver_converged);
    CHECK(loaded.metadata.solver_converged.has_value() == original.metadata.solver_converged.has_value());
}

TEST_CASE("Solver metadata distinguishes measured zero and unavailable statistics", "[fieldsolver][io]") {
    const auto path = (std::filesystem::temp_directory_path() / "icarion_solver_diagnostics.h5").string();
    FieldArrayMetadata metadata;
    metadata.solver_algorithm = "conjugate_gradient";
    metadata.solver_preconditioner = "none";
    metadata.solver_stopping_measure = "recursive_residual_l2_relative_to_rhs";
    metadata.solver_converged = 1;
    metadata.solver_iterations = 0; // A genuinely zero-RHS system.
    metadata.solver_relative_residual = 0.0;
    write_fieldarray_hdf5(path, make_test_field(true), &metadata);
    H5::H5File file(path, H5F_ACC_RDONLY);
    CHECK(read_string_attr(file, "solver_algorithm") == "conjugate_gradient");
    CHECK(read_string_attr(file, "solver_preconditioner") == "none");
    CHECK(file.attrExists("solver_converged"));
    CHECK(file.attrExists("solver_iterations"));
    CHECK(file.attrExists("solver_relative_residual"));
    CHECK_FALSE(file.attrExists("solver_relaxation"));
    CHECK_FALSE(file.attrExists("fem_matrix_nonzeros"));
    CHECK_FALSE(file.attrExists("peak_rss_mib"));
}
