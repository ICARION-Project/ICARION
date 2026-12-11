// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldArrayLoader.h"

#include <H5Cpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {

bool dataset_exists(hid_t file_id, const char* dset_name) {
    return H5Lexists(file_id, dset_name, H5P_DEFAULT) > 0;
}

bool attr_exists(hid_t obj_id, const char* attr_name) {
    return H5Aexists(obj_id, attr_name) > 0;
}

std::string read_string_attr(H5::H5Object& object, const std::string& name) {
    if (!object.attrExists(name)) {
        throw std::runtime_error("Missing required attribute '" + name + "'");
    }
    auto attr = object.openAttribute(name);
    H5::StrType type = attr.getStrType();
    std::string value;
    attr.read(type, value);
    return value;
}

std::optional<std::string> read_optional_string_attr(H5::H5Object& object, const std::string& name) {
    if (!object.attrExists(name)) {
        return std::nullopt;
    }
    auto attr = object.openAttribute(name);
    H5::StrType type = attr.getStrType();
    std::string value;
    attr.read(type, value);
    return value;
}

std::optional<double> read_optional_double_attr(H5::H5Object& object, const std::string& name) {
    if (!object.attrExists(name)) {
        return std::nullopt;
    }
    auto attr = object.openAttribute(name);
    double value = 0.0;
    attr.read(H5::PredType::NATIVE_DOUBLE, &value);
    return value;
}

std::optional<int> read_optional_int_attr(H5::H5Object& object, const std::string& name) {
    if (!object.attrExists(name)) {
        return std::nullopt;
    }
    auto attr = object.openAttribute(name);
    int value = 0;
    attr.read(H5::PredType::NATIVE_INT, &value);
    return value;
}

std::optional<std::size_t> read_optional_size_attr(
    H5::H5Object& object, const std::string& name) {
    if (!object.attrExists(name)) {
        return std::nullopt;
    }
    auto attr = object.openAttribute(name);
    std::uint64_t value = 0;
    attr.read(H5::PredType::NATIVE_UINT64, &value);
    if (value > std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error("FieldArray size metadata overflows size_t: " + name);
    }
    return static_cast<std::size_t>(value);
}

std::vector<double> load_1d(H5::H5File& file, const std::string& name) {
    auto dset = file.openDataSet(name);
    auto space = dset.getSpace();
    if (space.getSimpleExtentNdims() != 1) {
        throw std::runtime_error("Dataset " + name + " is not 1D");
    }
    hsize_t dims[1]{};
    space.getSimpleExtentDims(dims, nullptr);
    std::vector<double> values(static_cast<std::size_t>(dims[0]));
    dset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

std::vector<double> load_3d(
    H5::H5File& file,
    const std::string& name,
    std::size_t& nx,
    std::size_t& ny,
    std::size_t& nz) {
    auto dset = file.openDataSet(name);
    auto space = dset.getSpace();
    if (space.getSimpleExtentNdims() != 3) {
        throw std::runtime_error("Dataset " + name + " is not 3D");
    }
    hsize_t dims[3]{};
    space.getSimpleExtentDims(dims, nullptr);
    nx = static_cast<std::size_t>(dims[0]);
    ny = static_cast<std::size_t>(dims[1]);
    nz = static_cast<std::size_t>(dims[2]);
    std::vector<double> values(nx * ny * nz);
    dset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

std::vector<std::uint8_t> load_3d_mask(
    H5::H5File& file,
    const std::string& name,
    std::size_t& nx,
    std::size_t& ny,
    std::size_t& nz) {
    auto dset = file.openDataSet(name);
    auto space = dset.getSpace();
    if (space.getSimpleExtentNdims() != 3) {
        throw std::runtime_error("Dataset " + name + " is not 3D");
    }
    hsize_t dims[3]{};
    space.getSimpleExtentDims(dims, nullptr);
    nx = static_cast<std::size_t>(dims[0]);
    ny = static_cast<std::size_t>(dims[1]);
    nz = static_cast<std::size_t>(dims[2]);
    std::vector<std::uint8_t> values(nx * ny * nz);
    dset.read(values.data(), H5::PredType::NATIVE_UINT8);
    return values;
}

void require_dims(
    const std::string& name,
    std::size_t ax,
    std::size_t ay,
    std::size_t az,
    std::size_t bx,
    std::size_t by,
    std::size_t bz) {
    if (ax != bx || ay != by || az != bz) {
        throw std::runtime_error("Dataset " + name + " dimensions do not match Ex");
    }
}

void require_axis(const std::vector<double>& axis, const std::string& name) {
    if (axis.size() < 2) {
        throw std::runtime_error("Axis " + name + " requires at least two grid points");
    }
    for (std::size_t i = 0; i < axis.size(); ++i) {
        if (!std::isfinite(axis[i])) {
            throw std::runtime_error("Axis " + name + " contains non-finite values");
        }
        if (i > 0 && !(axis[i] > axis[i - 1])) {
            throw std::runtime_error("Axis " + name + " must be strictly increasing");
        }
    }
}

void require_attr_value(H5::H5File& file, const std::string& name, const std::string& expected) {
    const auto actual = read_string_attr(file, name);
    if (actual != expected) {
        throw std::runtime_error(
            "Unsupported FieldArray attribute '" + name + "': expected '" + expected + "', got '" + actual + "'");
    }
}

FieldArrayMetadata load_v1_metadata(H5::H5File& file) {
    FieldArrayMetadata metadata;
    metadata.artifact_type = read_string_attr(file, "icarion_artifact_type");
    metadata.format_version = read_string_attr(file, "field_array_format_version");
    metadata.legacy_unversioned = false;

    require_attr_value(file, "icarion_artifact_type", "field_array");
    require_attr_value(file, "field_array_format_version", "1.0.0");
    require_attr_value(file, "coordinate_system", "cartesian");
    require_attr_value(file, "axis_order", "x,y,z");
    require_attr_value(file, "storage_order", "C");
    require_attr_value(file, "indexing_semantics", "field[ix,iy,iz]");
    require_attr_value(file, "electric_field_convention", "E=-grad(phi)");
    require_attr_value(file, "validity_semantics", "valid_mask=1:usable;0:invalid");
    require_attr_value(file, "invalid_value_semantics", "NaN where valid_mask=0");
    require_attr_value(file, "units_coordinates", "m");
    require_attr_value(file, "units_field", "V/m");
    require_attr_value(file, "units_potential", "V");

    metadata.coordinate_system = "cartesian";
    metadata.axis_order = "x,y,z";
    metadata.storage_order = "C";
    metadata.indexing_semantics = "field[ix,iy,iz]";
    metadata.electric_field_convention = "E=-grad(phi)";
    metadata.validity_semantics = read_string_attr(file, "validity_semantics");
    metadata.invalid_value_semantics = read_string_attr(file, "invalid_value_semantics");
    metadata.units_coordinates = "m";
    metadata.units_field = "V/m";
    metadata.units_potential = "V";
    metadata.icarion_version = read_string_attr(file, "icarion_version");
    metadata.git_hash = read_string_attr(file, "git_hash");
    metadata.source_backend = read_optional_string_attr(file, "source_backend").value_or("");
    metadata.geometry_kind = read_optional_string_attr(file, "geometry_kind").value_or("");
    metadata.source_mesh_file = read_optional_string_attr(file, "source_mesh_file").value_or("");
    metadata.solver_tolerance = read_optional_double_attr(file, "solver_tolerance");
    metadata.solver_max_iterations = read_optional_int_attr(file, "solver_max_iterations");
    metadata.solver_relaxation = read_optional_double_attr(file, "solver_relaxation");
    metadata.solver_algorithm = read_optional_string_attr(file, "solver_algorithm").value_or("");
    metadata.solver_preconditioner = read_optional_string_attr(file, "solver_preconditioner").value_or("");
    metadata.solver_stopping_measure = read_optional_string_attr(file, "solver_stopping_measure").value_or("");
    metadata.solver_converged = read_optional_int_attr(file, "solver_converged");
    metadata.solver_mean_potential_update_V = read_optional_double_attr(file, "solver_mean_potential_update_V");
    metadata.solver_maximum_pde_residual_V_per_m2 = read_optional_double_attr(file, "solver_maximum_pde_residual_V_per_m2");
    metadata.field_solve_seconds = read_optional_double_attr(file, "field_solve_seconds");
    metadata.field_sampling_seconds = read_optional_double_attr(file, "field_sampling_seconds");
    metadata.fem_element_order = read_optional_int_attr(file, "fem_element_order");
    metadata.geometric_element_order =
        read_optional_int_attr(file, "geometric_element_order");
    metadata.potential_basis =
        read_optional_string_attr(file, "potential_basis").value_or("");
    metadata.field_source =
        read_optional_string_attr(file, "field_source").value_or("");
    metadata.fem_vertex_dofs = read_optional_size_attr(file, "fem_vertex_dofs");
    metadata.fem_edge_dofs = read_optional_size_attr(file, "fem_edge_dofs");
    metadata.fem_total_dofs = read_optional_size_attr(file, "fem_total_dofs");
    metadata.fem_matrix_nonzeros =
        read_optional_size_attr(file, "fem_matrix_nonzeros");
    metadata.solver_iterations = read_optional_int_attr(file, "solver_iterations");
    metadata.solver_relative_residual =
        read_optional_double_attr(file, "solver_relative_residual");
    metadata.solver_absolute_residual =
        read_optional_double_attr(file, "solver_absolute_residual");
    metadata.assembly_seconds = read_optional_double_attr(file, "assembly_seconds");
    metadata.solve_seconds = read_optional_double_attr(file, "solve_seconds");
    metadata.peak_rss_mib = read_optional_double_attr(file, "peak_rss_mib");
    metadata.estimated_matrix_storage_bytes =
        read_optional_double_attr(file, "estimated_matrix_storage_bytes");
    return metadata;
}

void require_dataset_string_attr(
    H5::H5File& file,
    const std::string& dataset,
    const std::string& attr_name,
    const std::string& expected) {
    auto dset = file.openDataSet(dataset);
    if (!dset.attrExists(attr_name)) {
        throw std::runtime_error("Dataset " + dataset + " missing required attribute " + attr_name);
    }
    auto attr = dset.openAttribute(attr_name);
    H5::StrType type = attr.getStrType();
    std::string actual;
    attr.read(type, actual);
    if (actual != expected) {
        throw std::runtime_error(
            "Dataset " + dataset + " attribute " + attr_name + " expected '" + expected + "', got '" + actual + "'");
    }
}

FieldArray load_common(H5::H5File& file, bool versioned_v1) {
    FieldArray field;
    field.xs = load_1d(file, "x");
    field.ys = load_1d(file, "y");
    field.zs = load_1d(file, "z");
    require_axis(field.xs, "x");
    require_axis(field.ys, "y");
    require_axis(field.zs, "z");

    std::size_t nx = 0;
    std::size_t ny = 0;
    std::size_t nz = 0;
    auto ex_disk = load_3d(file, "Ex", nx, ny, nz);
    field.nx = nx;
    field.ny = ny;
    field.nz = nz;
    if (field.xs.size() != field.nx || field.ys.size() != field.ny || field.zs.size() != field.nz) {
        throw std::runtime_error("Coordinate axis lengths do not match field dimensions");
    }

    std::size_t nx2 = 0;
    std::size_t ny2 = 0;
    std::size_t nz2 = 0;
    auto ey_disk = load_3d(file, "Ey", nx2, ny2, nz2);
    require_dims("Ey", field.nx, field.ny, field.nz, nx2, ny2, nz2);
    auto ez_disk = load_3d(file, "Ez", nx2, ny2, nz2);
    require_dims("Ez", field.nx, field.ny, field.nz, nx2, ny2, nz2);

    if (versioned_v1) {
        require_dataset_string_attr(file, "x", "units", "m");
        require_dataset_string_attr(file, "y", "units", "m");
        require_dataset_string_attr(file, "z", "units", "m");
        require_dataset_string_attr(file, "Ex", "units", "V/m");
        require_dataset_string_attr(file, "Ey", "units", "V/m");
        require_dataset_string_attr(file, "Ez", "units", "V/m");
        require_dataset_string_attr(file, "Ex", "component", "x");
        require_dataset_string_attr(file, "Ey", "component", "y");
        require_dataset_string_attr(file, "Ez", "component", "z");
        field.Ex = xyz_c_order_to_internal(ex_disk, field.nx, field.ny, field.nz);
        field.Ey = xyz_c_order_to_internal(ey_disk, field.nx, field.ny, field.nz);
        field.Ez = xyz_c_order_to_internal(ez_disk, field.nx, field.ny, field.nz);
    } else {
        field.Ex = std::move(ex_disk);
        field.Ey = std::move(ey_disk);
        field.Ez = std::move(ez_disk);
    }

    if (dataset_exists(file.getId(), "phi")) {
        if (versioned_v1) {
            require_dataset_string_attr(file, "phi", "units", "V");
        }
        auto phi_disk = load_3d(file, "phi", nx2, ny2, nz2);
        require_dims("phi", field.nx, field.ny, field.nz, nx2, ny2, nz2);
        field.phi = versioned_v1 ? xyz_c_order_to_internal(phi_disk, field.nx, field.ny, field.nz)
                                 : std::move(phi_disk);
    }

    if (versioned_v1) {
        if (!dataset_exists(file.getId(), "valid_mask")) {
            throw std::runtime_error("Versioned FieldArray v1 file is missing required valid_mask dataset");
        }
        auto mask_disk = load_3d_mask(file, "valid_mask", nx2, ny2, nz2);
        require_dims("valid_mask", field.nx, field.ny, field.nz, nx2, ny2, nz2);
        field.valid_mask = xyz_c_order_to_internal_mask(mask_disk, field.nx, field.ny, field.nz);
    }
    return field;
}

std::string status_name(FieldSampleStatus status) {
    switch (status) {
        case FieldSampleStatus::Valid:
            return "Valid";
        case FieldSampleStatus::InvalidField:
            return "InvalidField";
        case FieldSampleStatus::InvalidPosition:
            return "InvalidPosition";
        case FieldSampleStatus::OutsideGrid:
            return "OutsideGrid";
        case FieldSampleStatus::InvalidMask:
            return "InvalidMask";
        case FieldSampleStatus::NonFiniteData:
            return "NonFiniteData";
        case FieldSampleStatus::MissingPotential:
            return "MissingPotential";
        case FieldSampleStatus::InvalidAxisInterval:
            return "InvalidAxisInterval";
    }
    return "Unknown";
}

} // namespace

std::size_t field_array_index(std::size_t ix, std::size_t iy, std::size_t iz, std::size_t nx, std::size_t ny) {
    return ix + nx * (iy + ny * iz);
}

std::size_t field_array_disk_index(std::size_t ix, std::size_t iy, std::size_t iz, std::size_t ny, std::size_t nz) {
    return ((ix * ny) + iy) * nz + iz;
}

std::vector<double> internal_to_xyz_c_order(
    const std::vector<double>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz) {
    std::vector<double> out(values.size());
    for (std::size_t ix = 0; ix < nx; ++ix) {
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t iz = 0; iz < nz; ++iz) {
                out[field_array_disk_index(ix, iy, iz, ny, nz)] =
                    values[field_array_index(ix, iy, iz, nx, ny)];
            }
        }
    }
    return out;
}

std::vector<double> xyz_c_order_to_internal(
    const std::vector<double>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz) {
    std::vector<double> out(values.size());
    for (std::size_t ix = 0; ix < nx; ++ix) {
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t iz = 0; iz < nz; ++iz) {
                out[field_array_index(ix, iy, iz, nx, ny)] =
                    values[field_array_disk_index(ix, iy, iz, ny, nz)];
            }
        }
    }
    return out;
}

std::vector<std::uint8_t> internal_to_xyz_c_order_mask(
    const std::vector<std::uint8_t>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz) {
    std::vector<std::uint8_t> out(values.size());
    for (std::size_t ix = 0; ix < nx; ++ix) {
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t iz = 0; iz < nz; ++iz) {
                out[field_array_disk_index(ix, iy, iz, ny, nz)] =
                    values[field_array_index(ix, iy, iz, nx, ny)];
            }
        }
    }
    return out;
}

std::vector<std::uint8_t> xyz_c_order_to_internal_mask(
    const std::vector<std::uint8_t>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz) {
    std::vector<std::uint8_t> out(values.size());
    for (std::size_t ix = 0; ix < nx; ++ix) {
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t iz = 0; iz < nz; ++iz) {
                out[field_array_index(ix, iy, iz, nx, ny)] =
                    values[field_array_disk_index(ix, iy, iz, ny, nz)];
            }
        }
    }
    return out;
}

void validate_field_array_strict(
    const FieldArray& field,
    const FieldArrayValidationOptions& options) {
    if (!field.is_valid()) {
        throw std::runtime_error("FieldArray has inconsistent dimensions");
    }
    auto check_axis = [&](const std::vector<double>& axis, const std::string& name) {
        require_axis(axis, name);
        if (options.require_uniform_spacing && axis.size() > 2) {
            const double step = axis[1] - axis[0];
            if (!(step > 0.0) || !std::isfinite(step)) {
                throw std::runtime_error("Axis " + name + " has invalid spacing");
            }
            const double tol = std::max(1e-14, std::abs(step) * 1e-9);
            for (std::size_t i = 2; i < axis.size(); ++i) {
                if (std::abs((axis[i] - axis[i - 1]) - step) > tol) {
                    throw std::runtime_error("Axis " + name + " is not uniformly spaced");
                }
            }
        }
    };
    check_axis(field.xs, "x");
    check_axis(field.ys, "y");
    check_axis(field.zs, "z");

    const std::size_t n = field.nx * field.ny * field.nz;
    if (!field.valid_mask.empty() && field.valid_mask.size() != n) {
        throw std::runtime_error("FieldArray valid_mask size does not match dimensions");
    }
    for (std::size_t i = 0; i < n; ++i) {
        const std::uint8_t mask = field.valid_mask.empty() ? 1 : field.valid_mask[i];
        if (mask != 0 && mask != 1) {
            throw std::runtime_error("FieldArray valid_mask contains values other than 0 or 1");
        }
        if (options.require_all_nodes_valid && mask == 0) {
            throw std::runtime_error("FieldArray validation requires all nodes to be valid");
        }
        const bool finite =
            std::isfinite(field.Ex[i]) && std::isfinite(field.Ey[i]) && std::isfinite(field.Ez[i])
            && (field.phi.empty() || std::isfinite(field.phi[i]));
        if (mask == 1 && !finite) {
            throw std::runtime_error("FieldArray contains non-finite values at a valid node");
        }
        if (mask == 0 && options.require_invalid_nodes_nan) {
            const bool invalid_nan =
                std::isnan(field.Ex[i]) && std::isnan(field.Ey[i]) && std::isnan(field.Ez[i])
                && (field.phi.empty() || std::isnan(field.phi[i]));
            if (!invalid_nan) {
                throw std::runtime_error("FieldArray invalid nodes must contain NaN field values");
            }
        }
    }
}

FieldArrayAxisConditioning validate_potential_gradient_axis(
    const std::vector<double>& axis,
    const std::string& name,
    double maximum_spacing_ratio) {
    if (axis.size() < 2) {
        throw std::runtime_error("Potential-gradient axis " + name + " requires at least two coordinates");
    }
    if (!std::isfinite(maximum_spacing_ratio) || maximum_spacing_ratio < 1.0) {
        throw std::invalid_argument("Potential-gradient maximum spacing ratio must be finite and at least one");
    }
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0.0;
    for (std::size_t i = 0; i < axis.size(); ++i) {
        if (!std::isfinite(axis[i])) {
            throw std::runtime_error("Potential-gradient axis " + name + " contains non-finite coordinates");
        }
        if (i == 0) {
            continue;
        }
        const double interval = axis[i] - axis[i - 1];
        if (!std::isfinite(interval) || !(interval > 0.0)) {
            throw std::runtime_error("Potential-gradient axis " + name + " is not strictly increasing");
        }
        if (interval < POTENTIAL_GRADIENT_MIN_AXIS_INTERVAL_M) {
            std::ostringstream message;
            message << "Potential-gradient axis " << name << " interval " << interval
                    << " m is below the documented minimum " << POTENTIAL_GRADIENT_MIN_AXIS_INTERVAL_M << " m";
            throw std::runtime_error(message.str());
        }
        minimum = std::min(minimum, interval);
        maximum = std::max(maximum, interval);
    }
    const double ratio = maximum / minimum;
    if (!std::isfinite(ratio) || ratio > maximum_spacing_ratio) {
        std::ostringstream message;
        message << "Potential-gradient axis " << name << " spacing ratio " << ratio
                << " exceeds " << maximum_spacing_ratio;
        throw std::runtime_error(message.str());
    }
    return {minimum, maximum, ratio};
}

void validate_potential_gradient_grid(const FieldArray& field, double maximum_spacing_ratio) {
    if (field.phi.empty()) {
        throw std::runtime_error("trilinear_phi_gradient requires a potential dataset");
    }
    validate_potential_gradient_axis(field.xs, "x", maximum_spacing_ratio);
    validate_potential_gradient_axis(field.ys, "y", maximum_spacing_ratio);
    validate_potential_gradient_axis(field.zs, "z", maximum_spacing_ratio);
}

FieldArray load_field_array(const std::string& path) {
    try {
        H5::Exception::dontPrint();
        H5::H5File file(path, H5F_ACC_RDONLY);

        const bool has_version = attr_exists(file.getId(), "field_array_format_version");
        FieldArray field;
        if (has_version) {
            field.metadata = load_v1_metadata(file);
            field = load_common(file, true);
            field.metadata = load_v1_metadata(file);
        } else {
            field = load_common(file, false);
            field.metadata.artifact_type = "field_array";
            field.metadata.legacy_unversioned = true;
            field.metadata.format_version = "";
            field.metadata.storage_order = "legacy_internal";
            field.metadata.indexing_semantics = "legacy internal ix + nx*(iy + ny*iz)";
            field.metadata.source_backend = "legacy_conversion";
            field.valid_mask.clear();
        }

        FieldArrayValidationOptions options;
        options.require_invalid_nodes_nan = has_version;
        validate_field_array_strict(field, options);
        return field;
    } catch (const H5::Exception& error) {
        throw std::runtime_error("Failed to load field array '" + path + "': " + error.getDetailMsg());
    }
}

FieldSampleResult interpolate_field_checked(
    const FieldArray& fld,
    const Vec3& pos,
    FieldEvaluationMethod method) {
    if (!fld.is_valid()) {
        return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::InvalidField};
    }
    if (!std::isfinite(pos.x) || !std::isfinite(pos.y) || !std::isfinite(pos.z)) {
        return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::InvalidPosition};
    }

    if (method == FieldEvaluationMethod::TrilinearPhiGradient && fld.phi.empty()) {
        return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::MissingPotential};
    }
    if (method == FieldEvaluationMethod::TrilinearPhiGradient) {
        try {
            validate_potential_gradient_grid(fld);
        } catch (const std::exception&) {
            return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::InvalidAxisInterval};
        }
    }

    auto locate = [](const std::vector<double>& arr, double v, size_t& i0, size_t& i1, double& alpha) {
        const size_t n = arr.size();
        if (n < 2 || v < arr.front() || v > arr.back()) {
            return false;
        }
        if (v == arr.front()) {
            i0 = 0;
            i1 = 1;
            alpha = 0.0;
            return true;
        }
        if (v == arr.back()) {
            i0 = n - 2;
            i1 = n - 1;
            alpha = 1.0;
            return true;
        }
        auto upper = std::upper_bound(arr.begin(), arr.end(), v);
        if (upper == arr.begin() || upper == arr.end()) {
            return false;
        }
        i1 = static_cast<std::size_t>(std::distance(arr.begin(), upper));
        i0 = i1 - 1;
        const double dv = arr[i1] - arr[i0];
        if (!(dv > 0.0)) {
            return false;
        }
        alpha = (v - arr[i0]) / dv;
        return true;
    };

    size_t ix0 = 0;
    size_t ix1 = 0;
    size_t iy0 = 0;
    size_t iy1 = 0;
    size_t iz0 = 0;
    size_t iz1 = 0;
    double ax = 0.0;
    double ay = 0.0;
    double az = 0.0;
    if (!locate(fld.xs, pos.x, ix0, ix1, ax) || !locate(fld.ys, pos.y, iy0, iy1, ay)
        || !locate(fld.zs, pos.z, iz0, iz1, az)) {
        return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::OutsideGrid};
    }

    const double hx = fld.xs[ix1] - fld.xs[ix0];
    const double hy = fld.ys[iy1] - fld.ys[iy0];
    const double hz = fld.zs[iz1] - fld.zs[iz0];
    if (!(hx > 0.0) || !(hy > 0.0) || !(hz > 0.0)
        || !std::isfinite(hx) || !std::isfinite(hy) || !std::isfinite(hz)) {
        return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::InvalidAxisInterval};
    }

    Vec3 result{0.0, 0.0, 0.0};
    double phi = 0.0;
    for (size_t dx = 0; dx <= 1; ++dx) {
        const double wx = dx == 0 ? (1.0 - ax) : ax;
        const size_t ix = dx == 0 ? ix0 : ix1;
        for (size_t dy = 0; dy <= 1; ++dy) {
            const double wy = dy == 0 ? (1.0 - ay) : ay;
            const size_t iy = dy == 0 ? iy0 : iy1;
            for (size_t dz = 0; dz <= 1; ++dz) {
                const double wz = dz == 0 ? (1.0 - az) : az;
                const size_t iz = dz == 0 ? iz0 : iz1;
                const double w = wx * wy * wz;
                if (method == FieldEvaluationMethod::StoredField && w == 0.0) {
                    continue;
                }
                const size_t idx = field_array_index(ix, iy, iz, fld.nx, fld.ny);
                if (!fld.valid_mask.empty() && fld.valid_mask[idx] != 0 && fld.valid_mask[idx] != 1) {
                    return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::InvalidMask};
                }
                if (!fld.node_is_valid(idx)) {
                    return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::InvalidMask};
                }
                const bool finite = method == FieldEvaluationMethod::TrilinearPhiGradient
                    ? std::isfinite(fld.phi[idx])
                    : (std::isfinite(fld.Ex[idx]) && std::isfinite(fld.Ey[idx])
                       && std::isfinite(fld.Ez[idx])
                       && (fld.phi.empty() || std::isfinite(fld.phi[idx])));
                if (!finite) {
                    return FieldSampleResult{{0.0, 0.0, 0.0}, std::nullopt, FieldSampleStatus::NonFiniteData};
                }
                if (method == FieldEvaluationMethod::TrilinearPhiGradient) {
                    const double corner_phi = fld.phi[idx];
                    const double dwx = dx == 0 ? -1.0 / hx : 1.0 / hx;
                    const double dwy = dy == 0 ? -1.0 / hy : 1.0 / hy;
                    const double dwz = dz == 0 ? -1.0 / hz : 1.0 / hz;
                    result.x -= dwx * wy * wz * corner_phi;
                    result.y -= wx * dwy * wz * corner_phi;
                    result.z -= wx * wy * dwz * corner_phi;
                    phi += w * corner_phi;
                } else {
                    result.x += w * fld.Ex[idx];
                    result.y += w * fld.Ey[idx];
                    result.z += w * fld.Ez[idx];
                    if (!fld.phi.empty()) {
                        phi += w * fld.phi[idx];
                    }
                }
            }
        }
    }

    return FieldSampleResult{
        result,
        fld.phi.empty() ? std::optional<double>{} : std::optional<double>{phi},
        FieldSampleStatus::Valid,
    };
}

FieldSampleResult interpolate_field_checked(const FieldArray& fld, const Vec3& pos) {
    return interpolate_field_checked(fld, pos, FieldEvaluationMethod::StoredField);
}

Vec3 interpolate_field(const FieldArray& fld, const Vec3& pos) {
    const auto result = interpolate_field_checked(fld, pos);
    if (!result.is_valid()) {
        std::ostringstream message;
        message << "FieldArray interpolation failed with status " << status_name(result.status) << " at position ("
                << pos.x << ", " << pos.y << ", " << pos.z << ")";
        throw std::runtime_error(message.str());
    }
    return result.electric_field;
}

FieldArray grid_to_fieldarray(const Grid3D& grid) {
    FieldArray fld;
    fld.nx = grid.Nx;
    fld.ny = grid.Ny;
    fld.nz = grid.Nz;

    fld.xs.resize(grid.Nx);
    fld.ys.resize(grid.Ny);
    fld.zs.resize(grid.Nz);
    for (int i = 0; i < grid.Nx; ++i) {
        fld.xs[static_cast<std::size_t>(i)] = grid.origin_m.x + i * grid.dx;
    }
    for (int j = 0; j < grid.Ny; ++j) {
        fld.ys[static_cast<std::size_t>(j)] = grid.origin_m.y + j * grid.dy;
    }
    for (int k = 0; k < grid.Nz; ++k) {
        fld.zs[static_cast<std::size_t>(k)] = grid.origin_m.z + k * grid.dz;
    }

    const size_t n = grid.size();
    fld.Ex.resize(n);
    fld.Ey.resize(n);
    fld.Ez.resize(n);
    fld.phi.resize(n);

    for (int i = 0; i < grid.Nx; ++i) {
        for (int j = 0; j < grid.Ny; ++j) {
            for (int k = 0; k < grid.Nz; ++k) {
                const size_t grid_idx = grid.index(i, j, k);
                const size_t field_idx = field_array_index(
                    static_cast<std::size_t>(i),
                    static_cast<std::size_t>(j),
                    static_cast<std::size_t>(k),
                    static_cast<std::size_t>(grid.Nx),
                    static_cast<std::size_t>(grid.Ny));

                fld.Ex[field_idx] = grid.E[grid_idx].x;
                fld.Ey[field_idx] = grid.E[grid_idx].y;
                fld.Ez[field_idx] = grid.E[grid_idx].z;
                fld.phi[field_idx] = grid.phi[grid_idx];
            }
        }
    }

    return fld;
}
