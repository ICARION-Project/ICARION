// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/io/fieldWriter.h"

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

namespace {

void write_string_attr(H5::H5Object& object, const std::string& name, const std::string& value) {
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    auto attr = object.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, value);
}

void write_double_attr(H5::H5Object& object, const std::string& name, double value) {
    auto attr = object.createAttribute(name, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
    attr.write(H5::PredType::NATIVE_DOUBLE, &value);
}

void write_int_attr(H5::H5Object& object, const std::string& name, int value) {
    auto attr = object.createAttribute(name, H5::PredType::NATIVE_INT, H5::DataSpace(H5S_SCALAR));
    attr.write(H5::PredType::NATIVE_INT, &value);
}

void write_size_attr(H5::H5Object& object, const std::string& name, std::size_t value) {
    const std::uint64_t stored = static_cast<std::uint64_t>(value);
    auto attr = object.createAttribute(
        name, H5::PredType::NATIVE_UINT64, H5::DataSpace(H5S_SCALAR));
    attr.write(H5::PredType::NATIVE_UINT64, &stored);
}

void write_1d(H5::H5File& file, const std::string& name, const std::vector<double>& v) {
    hsize_t dims[1] = {v.size()};
    H5::DataSpace space(1, dims);
    H5::DataSet dset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dset.write(v.data(), H5::PredType::NATIVE_DOUBLE);
    write_string_attr(dset, "units", "m");
}

void write_3d_double(
    H5::H5File& file,
    const std::string& name,
    const std::vector<double>& v,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz,
    const std::string& units,
    const std::string& component = "") {
    hsize_t dims[3] = {nx, ny, nz};
    H5::DataSpace space(3, dims);
    H5::DataSet dset = file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dset.write(v.data(), H5::PredType::NATIVE_DOUBLE);
    write_string_attr(dset, "units", units);
    if (!component.empty()) {
        write_string_attr(dset, "component", component);
    }
}

void write_3d_mask(
    H5::H5File& file,
    const std::vector<std::uint8_t>& v,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz) {
    hsize_t dims[3] = {nx, ny, nz};
    H5::DataSpace space(3, dims);
    H5::DataSet dset = file.createDataSet("valid_mask", H5::PredType::NATIVE_UINT8, space);
    dset.write(v.data(), H5::PredType::NATIVE_UINT8);
}

void validate_field_for_v1(const FieldArray& fld) {
    validate_field_array_strict(fld);
}

std::vector<std::uint8_t> full_internal_mask(const FieldArray& fld) {
    const std::size_t n = fld.nx * fld.ny * fld.nz;
    if (fld.valid_mask.empty()) {
        return std::vector<std::uint8_t>(n, 1);
    }
    return fld.valid_mask;
}

std::vector<double> values_with_invalid_nan(const std::vector<double>& values, const std::vector<std::uint8_t>& mask) {
    auto out = values;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t idx = 0; idx < out.size(); ++idx) {
        if (mask[idx] == 0) {
            out[idx] = nan;
        }
    }
    return out;
}

void write_root_metadata(H5::H5File& file, const FieldArrayMetadata& metadata) {
    if (!metadata.solver_algorithm.empty()) write_string_attr(file, "solver_algorithm", metadata.solver_algorithm);
    if (!metadata.solver_preconditioner.empty()) write_string_attr(file, "solver_preconditioner", metadata.solver_preconditioner);
    if (!metadata.solver_stopping_measure.empty()) write_string_attr(file, "solver_stopping_measure", metadata.solver_stopping_measure);
    if (metadata.solver_converged) write_int_attr(file, "solver_converged", *metadata.solver_converged);
    write_string_attr(file, "icarion_artifact_type", "field_array");
    write_string_attr(file, "field_array_format_version", "1.0.0");
    write_string_attr(file, "coordinate_system", "cartesian");
    write_string_attr(file, "axis_order", "x,y,z");
    write_string_attr(file, "storage_order", "C");
    write_string_attr(file, "indexing_semantics", "field[ix,iy,iz]");
    write_string_attr(file, "electric_field_convention", "E=-grad(phi)");
    write_string_attr(file, "validity_semantics", "valid_mask=1:usable;0:invalid");
    write_string_attr(file, "invalid_value_semantics", "NaN where valid_mask=0");
    write_string_attr(file, "units_coordinates", "m");
    write_string_attr(file, "units_field", "V/m");
    write_string_attr(file, "units_potential", "V");
    write_string_attr(file, "icarion_version", std::string(ICARION_VERSION));
    write_string_attr(file, "git_hash", std::string(GIT_HASH));

    if (!metadata.source_backend.empty()) {
        write_string_attr(file, "source_backend", metadata.source_backend);
    }
    if (!metadata.geometry_kind.empty()) {
        write_string_attr(file, "geometry_kind", metadata.geometry_kind);
    }
    if (!metadata.source_mesh_file.empty()) {
        write_string_attr(file, "source_mesh_file", metadata.source_mesh_file);
    }
    if (metadata.solver_tolerance.has_value()) {
        write_double_attr(file, "solver_tolerance", *metadata.solver_tolerance);
    }
    if (metadata.solver_mean_potential_update_V) {
        write_string_attr(file, "solver_stopping_measure", "mean_absolute_potential_update_V");
        write_double_attr(file, "solver_mean_potential_update_V", *metadata.solver_mean_potential_update_V);
    }
    if (metadata.solver_maximum_pde_residual_V_per_m2)
        write_double_attr(file, "solver_maximum_pde_residual_V_per_m2", *metadata.solver_maximum_pde_residual_V_per_m2);
    if (metadata.solver_max_iterations.has_value()) {
        write_int_attr(file, "solver_max_iterations", *metadata.solver_max_iterations);
    }
    if (metadata.solver_relaxation.has_value()) {
        write_double_attr(file, "solver_relaxation", *metadata.solver_relaxation);
    }
    if (metadata.field_solve_seconds.has_value()) {
        write_double_attr(file, "field_solve_seconds", *metadata.field_solve_seconds);
    }
    if (metadata.field_sampling_seconds.has_value()) {
        write_double_attr(file, "field_sampling_seconds", *metadata.field_sampling_seconds);
    }
    if (metadata.fem_element_order.has_value()) {
        write_int_attr(file, "fem_element_order", *metadata.fem_element_order);
    }
    if (metadata.geometric_element_order.has_value()) {
        write_int_attr(file, "geometric_element_order", *metadata.geometric_element_order);
    }
    if (!metadata.potential_basis.empty()) {
        write_string_attr(file, "potential_basis", metadata.potential_basis);
    }
    if (!metadata.field_source.empty()) {
        write_string_attr(file, "field_source", metadata.field_source);
    }
    if (metadata.fem_vertex_dofs.has_value()) {
        write_size_attr(file, "fem_vertex_dofs", *metadata.fem_vertex_dofs);
    }
    if (metadata.fem_edge_dofs.has_value()) {
        write_size_attr(file, "fem_edge_dofs", *metadata.fem_edge_dofs);
    }
    if (metadata.fem_total_dofs.has_value()) {
        write_size_attr(file, "fem_total_dofs", *metadata.fem_total_dofs);
    }
    if (metadata.fem_matrix_nonzeros.has_value()) {
        write_size_attr(file, "fem_matrix_nonzeros", *metadata.fem_matrix_nonzeros);
    }
    if (metadata.solver_iterations.has_value()) {
        write_int_attr(file, "solver_iterations", *metadata.solver_iterations);
    }
    if (metadata.solver_relative_residual.has_value()) {
        write_double_attr(
            file, "solver_relative_residual", *metadata.solver_relative_residual);
    }
    if (metadata.solver_absolute_residual.has_value()) {
        write_double_attr(
            file, "solver_absolute_residual", *metadata.solver_absolute_residual);
    }
    if (metadata.assembly_seconds.has_value()) {
        write_double_attr(file, "assembly_seconds", *metadata.assembly_seconds);
    }
    if (metadata.solve_seconds.has_value()) {
        write_double_attr(file, "solve_seconds", *metadata.solve_seconds);
    }
    if (metadata.peak_rss_mib.has_value()) {
        write_double_attr(file, "peak_rss_mib", *metadata.peak_rss_mib);
    }
    if (metadata.estimated_matrix_storage_bytes.has_value()) {
        write_double_attr(
            file,
            "estimated_matrix_storage_bytes",
            *metadata.estimated_matrix_storage_bytes);
    }
}

} // namespace

void write_fieldarray_hdf5(
    const std::string& path,
    const FieldArray& fld,
    const FieldArrayMetadata* metadata) {
    validate_field_for_v1(fld);

    H5::H5File file(path, H5F_ACC_TRUNC);
    write_root_metadata(file, metadata ? *metadata : fld.metadata);

    write_1d(file, "x", fld.xs);
    write_1d(file, "y", fld.ys);
    write_1d(file, "z", fld.zs);

    const auto mask_internal = full_internal_mask(fld);
    const auto mask_disk = internal_to_xyz_c_order_mask(mask_internal, fld.nx, fld.ny, fld.nz);
    const auto ex_disk = internal_to_xyz_c_order(values_with_invalid_nan(fld.Ex, mask_internal), fld.nx, fld.ny, fld.nz);
    const auto ey_disk = internal_to_xyz_c_order(values_with_invalid_nan(fld.Ey, mask_internal), fld.nx, fld.ny, fld.nz);
    const auto ez_disk = internal_to_xyz_c_order(values_with_invalid_nan(fld.Ez, mask_internal), fld.nx, fld.ny, fld.nz);

    write_3d_double(file, "Ex", ex_disk, fld.nx, fld.ny, fld.nz, "V/m", "x");
    write_3d_double(file, "Ey", ey_disk, fld.nx, fld.ny, fld.nz, "V/m", "y");
    write_3d_double(file, "Ez", ez_disk, fld.nx, fld.ny, fld.nz, "V/m", "z");
    if (!fld.phi.empty()) {
        const auto phi_disk = internal_to_xyz_c_order(values_with_invalid_nan(fld.phi, mask_internal), fld.nx, fld.ny, fld.nz);
        write_3d_double(file, "phi", phi_disk, fld.nx, fld.ny, fld.nz, "V");
    }
    write_3d_mask(file, mask_disk, fld.nx, fld.ny, fld.nz);
}
