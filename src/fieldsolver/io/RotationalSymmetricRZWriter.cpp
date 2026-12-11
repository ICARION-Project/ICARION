// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/io/RotationalSymmetricRZWriter.h"

#include <H5Cpp.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#ifndef ICARION_VERSION
#define ICARION_VERSION "unknown"
#endif

#ifndef GIT_HASH
#define GIT_HASH "unknown"
#endif

namespace ICARION::fieldsolver {
namespace {

void validate_rz_field(const RotationalSymmetricFieldMap& field) {
    if (!field.is_valid()) {
        throw std::runtime_error("Invalid rotationally symmetric field map: inconsistent dimensions");
    }
    auto check_axis = [](const std::vector<double>& axis, const std::string& name) {
        if (axis.size() < 2) {
            throw std::runtime_error("Invalid rotationally symmetric field map: " + name + " requires at least two nodes");
        }
        for (std::size_t i = 0; i < axis.size(); ++i) {
            if (!std::isfinite(axis[i])) {
                throw std::runtime_error("Invalid rotationally symmetric field map: " + name + " contains non-finite values");
            }
            if (i > 0 && !(axis[i] > axis[i - 1])) {
                throw std::runtime_error("Invalid rotationally symmetric field map: " + name + " must be strictly increasing");
            }
        }
    };
    check_axis(field.r_m, "r");
    check_axis(field.z_m, "z");
    for (const auto valid : field.valid_mask) {
        if (valid > 1) throw std::runtime_error("Rotational field valid_mask must contain only 0 or 1");
    }
    for (const auto* values : {&field.potential_V, &field.electric_r_V_per_m, &field.electric_z_V_per_m}) {
        for (const double value : *values) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("Invalid rotationally symmetric field map: datasets must contain finite values");
            }
        }
    }
}

void write_string_attr(H5::H5Object& object, const std::string& name, const std::string& value) {
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    auto attr = object.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, value);
}

void write_1d(H5::H5File& file, const std::string& name, const std::vector<double>& values, const std::string& units) {
    hsize_t dims[1] = {values.size()};
    H5::DataSpace space(1, dims);
    auto dset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    write_string_attr(dset, "units", units);
}

void write_2d(H5::H5File& file,
              const std::string& name,
              const std::vector<double>& values,
              int nr,
              int nz,
              const std::string& units,
              const std::string& component = "",
              const std::vector<std::uint8_t>& mask = {}) {
    hsize_t dims[2] = {static_cast<hsize_t>(nr), static_cast<hsize_t>(nz)};
    H5::DataSpace space(2, dims);
    auto dset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);

    // GridRZ stores r-fast data as i + Nr*j; write HDF5 as dataset[r,z].
    std::vector<double> rz_layout(static_cast<std::size_t>(nr * nz), 0.0);
    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nz; ++j) {
            rz_layout[static_cast<std::size_t>(i * nz + j)] =
                mask.empty() || mask[static_cast<std::size_t>(i + nr * j)]
                    ? values[static_cast<std::size_t>(i + nr * j)]
                    : std::numeric_limits<double>::quiet_NaN();
        }
    }
    dset.write(rz_layout.data(), H5::PredType::NATIVE_DOUBLE);
    write_string_attr(dset, "units", units);
    if (!component.empty()) {
        write_string_attr(dset, "component", component);
    }
}

void write_ulong_attr(H5::H5File& file, const std::string& name, unsigned long value) {
    auto attr = file.createAttribute(name, H5::PredType::NATIVE_ULONG, H5::DataSpace(H5S_SCALAR));
    attr.write(H5::PredType::NATIVE_ULONG, &value);
}

void write_mask(H5::H5File& file, int nr, int nz, const std::vector<std::uint8_t>& internal) {
    std::vector<std::uint8_t> mask(static_cast<std::size_t>(nr * nz), 1);
    if (!internal.empty())
        for (int i = 0; i < nr; ++i)
            for (int j = 0; j < nz; ++j) mask[i * nz + j] = internal[i + nr * j];
    hsize_t dims[2] = {static_cast<hsize_t>(nr), static_cast<hsize_t>(nz)};
    H5::DataSpace space(2, dims);
    auto dset = file.createDataSet("valid_mask", H5::PredType::NATIVE_UINT8, space);
    dset.write(mask.data(), H5::PredType::NATIVE_UINT8);
    write_string_attr(dset, "validity_semantics", "valid_mask=1:usable;0:invalid");
}

} // namespace

void write_rotational_symmetric_rz_hdf5(
    const std::string& path,
    const RotationalSymmetricFieldMap& field,
    const FieldMapMetadata* metadata) {
    validate_rz_field(field);

    H5::H5File file(path, H5F_ACC_TRUNC);

    write_string_attr(file, "icarion_artifact_type", "rotational_symmetric_field");
    write_string_attr(file, "rotational_field_format_version", "1.0.0");
    write_string_attr(file, "coordinate_system", "cylindrical_rz");
    write_string_attr(file, "axis_order", "r,z");
    write_string_attr(file, "storage_order", "C");
    write_string_attr(file, "indexing_semantics", "field[ir,iz]");
    write_string_attr(file, "electric_field_convention", "E=-grad(phi)");
    write_string_attr(file, "validity_semantics", "valid_mask=1:usable;0:invalid");
    write_string_attr(file, "invalid_value_semantics", "NaN where valid_mask=0");
    write_string_attr(file, "units_coordinates", "m");
    write_string_attr(file, "units_field", "V/m");
    write_string_attr(file, "units_potential", "V");
    write_string_attr(file, "icarion_version", std::string(ICARION_VERSION));
    write_string_attr(file, "git_hash", std::string(GIT_HASH));
    if (metadata) {
        if (!metadata->solver_algorithm.empty()) write_string_attr(file, "solver_algorithm", metadata->solver_algorithm);
        if (!metadata->solver_preconditioner.empty()) write_string_attr(file, "solver_preconditioner", metadata->solver_preconditioner);
        if (!metadata->solver_stopping_measure.empty()) write_string_attr(file, "solver_stopping_measure", metadata->solver_stopping_measure);
        if (metadata->solver_converged) {
            auto attr = file.createAttribute("solver_converged", H5::PredType::NATIVE_INT, H5::DataSpace(H5S_SCALAR));
            attr.write(H5::PredType::NATIVE_INT, &*metadata->solver_converged);
        }
        if (!metadata->source_backend.empty()) {
            write_string_attr(file, "source_backend", metadata->source_backend);
        }
        if (!metadata->geometry_kind.empty()) {
            write_string_attr(file, "geometry_kind", metadata->geometry_kind);
        }
        if (!metadata->source_mesh_file.empty()) {
            write_string_attr(file, "source_mesh_file", metadata->source_mesh_file);
        }
        if (metadata->solver_tolerance.has_value()) {
            auto attr = file.createAttribute("solver_tolerance", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
            const double value = *metadata->solver_tolerance;
            attr.write(H5::PredType::NATIVE_DOUBLE, &value);
        }
        if (metadata->solver_mean_potential_update_V) {
            write_string_attr(file, "solver_stopping_measure", "mean_absolute_potential_update_V");
            auto attr = file.createAttribute("solver_mean_potential_update_V", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
            attr.write(H5::PredType::NATIVE_DOUBLE, &*metadata->solver_mean_potential_update_V);
        }
        if (metadata->solver_maximum_pde_residual_V_per_m2) {
            auto attr = file.createAttribute("solver_maximum_pde_residual_V_per_m2", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
            attr.write(H5::PredType::NATIVE_DOUBLE, &*metadata->solver_maximum_pde_residual_V_per_m2);
        }
        if (metadata->solver_iterations) {
            auto attr = file.createAttribute("solver_iterations", H5::PredType::NATIVE_INT, H5::DataSpace(H5S_SCALAR));
            attr.write(H5::PredType::NATIVE_INT, &*metadata->solver_iterations);
        }
        if (metadata->solver_max_iterations.has_value()) {
            auto attr = file.createAttribute("solver_max_iterations", H5::PredType::NATIVE_INT, H5::DataSpace(H5S_SCALAR));
            const int value = *metadata->solver_max_iterations;
            attr.write(H5::PredType::NATIVE_INT, &value);
        }
        if (metadata->solver_relaxation.has_value()) {
            auto attr = file.createAttribute("solver_relaxation", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
            const double value = *metadata->solver_relaxation;
            attr.write(H5::PredType::NATIVE_DOUBLE, &value);
        }
    }

    // Native diagnostic output: solved cylindrical grid, not the Cartesian runtime FieldArray.
    write_1d(file, "r", field.r_m, "m");
    write_1d(file, "z", field.z_m, "m");
    write_2d(file, "phi", field.potential_V, field.nr, field.nz, "V", "", field.valid_mask);
    // Retain solved Dirichlet values for aligned vacuum cells adjacent to metal.
    // This is internal solver state, not permission to sample inside conductors.
    write_2d(file, "solver_phi", field.potential_V, field.nr, field.nz, "V", "", {});
    write_2d(file, "Er", field.electric_r_V_per_m, field.nr, field.nz, "V/m", "r", field.valid_mask);
    write_2d(file, "Ez", field.electric_z_V_per_m, field.nr, field.nz, "V/m", "z", field.valid_mask);
    write_mask(file, field.nr, field.nz, field.valid_mask);

    write_ulong_attr(file, "Nr", static_cast<unsigned long>(field.nr));
    write_ulong_attr(file, "Nz", static_cast<unsigned long>(field.nz));
}

} // namespace ICARION::fieldsolver
