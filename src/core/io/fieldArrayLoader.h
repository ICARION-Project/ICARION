// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>
#include "core/utils/mathUtils.h"  
#include "H5Cpp.h"
#include "core/types/Grid3D.h"

struct FieldArrayMetadata {
    std::string solver_algorithm;
    std::string solver_preconditioner;
    std::string solver_stopping_measure;
    std::optional<int> solver_converged;
    std::string artifact_type;
    std::string format_version;
    bool legacy_unversioned = false;
    std::string coordinate_system = "cartesian";
    std::string axis_order = "x,y,z";
    std::string storage_order = "C";
    std::string indexing_semantics = "field[ix,iy,iz]";
    std::string units_coordinates = "m";
    std::string units_field = "V/m";
    std::string units_potential = "V";
    std::string electric_field_convention = "E=-grad(phi)";
    std::string validity_semantics = "valid_mask=1:usable;0:invalid";
    std::string invalid_value_semantics = "NaN where valid_mask=0";
    std::string source_backend;
    std::string icarion_version = "unknown";
    std::string git_hash = "unknown";
    std::string geometry_kind;
    std::string source_mesh_file;
    std::optional<double> solver_tolerance;
    std::optional<int> solver_max_iterations;
    std::optional<double> solver_relaxation;
    std::optional<double> solver_mean_potential_update_V;
    std::optional<double> solver_maximum_pde_residual_V_per_m2;
    std::optional<double> field_solve_seconds;
    std::optional<double> field_sampling_seconds;
    std::optional<int> fem_element_order;
    std::optional<int> geometric_element_order;
    std::string potential_basis;
    std::string field_source;
    std::optional<std::size_t> fem_vertex_dofs;
    std::optional<std::size_t> fem_edge_dofs;
    std::optional<std::size_t> fem_total_dofs;
    std::optional<std::size_t> fem_matrix_nonzeros;
    std::optional<int> solver_iterations;
    std::optional<double> solver_relative_residual;
    std::optional<double> solver_absolute_residual;
    std::optional<double> assembly_seconds;
    std::optional<double> solve_seconds;
    std::optional<double> peak_rss_mib;
    std::optional<double> estimated_matrix_storage_bytes;
};

enum class FieldSampleStatus {
    Valid,
    InvalidField,
    InvalidPosition,
    OutsideGrid,
    InvalidMask,
    NonFiniteData,
    MissingPotential,
    InvalidAxisInterval
};

enum class FieldEvaluationMethod {
    StoredField,
    TrilinearPhiGradient
};

struct FieldSampleResult {
    Vec3 electric_field{0.0, 0.0, 0.0};
    std::optional<double> potential;
    FieldSampleStatus status = FieldSampleStatus::InvalidField;

    bool is_valid() const {
        return status == FieldSampleStatus::Valid;
    }
};

struct FieldArrayValidationOptions {
    bool require_invalid_nodes_nan = false;
    bool require_uniform_spacing = false;
    bool require_all_nodes_valid = false;
};

struct FieldArrayAxisConditioning {
    double minimum_spacing_m = 0.0;
    double maximum_spacing_m = 0.0;
    double spacing_ratio = 0.0;
};

inline constexpr double POTENTIAL_GRADIENT_MIN_AXIS_INTERVAL_M = 1e-12;
inline constexpr double POTENTIAL_GRADIENT_MAX_AXIS_SPACING_RATIO = 1e9;
/**
 * @brief Container for a static 3D electric field on a regular grid
 * 
 * Stores precomputed electric field data from BEM/FEM solvers or analytical solutions.
 * Field components (Ex, Ey, Ez) and potential (phi) are stored in row-major order.
 * Grid axes (xs, ys, zs) define the spatial sampling points.
 * 
 * Typical usage:
 * 1. Load from HDF5 file using load_field_array()
 * 2. Validate with is_valid()
 * 3. Interpolate at ion positions with interpolate_field()
 */
struct FieldArray {
    std::vector<double> xs, ys, zs;  ///< Grid axes [m] (1D coordinate arrays)
    std::vector<double> Ex, Ey, Ez;  ///< Field components [V/m] (flattened 3D arrays)
    std::vector<double> phi;         ///< Electric potential [V] at grid points
    std::vector<std::uint8_t> valid_mask; ///< 1=usable solved node, 0=invalid/outside solved geometry
    size_t nx = 0, ny = 0, nz = 0;   ///< Number of grid points per axis
    FieldArrayMetadata metadata;

    /** @brief Check if field array is properly initialized and consistent */
    bool is_valid() const {
        return (nx >= 2 && ny >= 2 && nz >= 2
                && xs.size() == nx
                && ys.size() == ny
                && zs.size() == nz
                && Ex.size() == nx * ny * nz
                && Ey.size() == nx * ny * nz
                && Ez.size() == nx * ny * nz
                && (phi.empty() || phi.size() == nx * ny * nz)
                && (valid_mask.empty() || valid_mask.size() == nx * ny * nz));
    }

    bool node_is_valid(std::size_t index) const {
        return valid_mask.empty() || valid_mask.at(index) == 1;
    }

    bool all_nodes_valid() const {
        if (valid_mask.empty()) {
            return true;
        }
        for (const auto value : valid_mask) {
            if (value != 1) {
                return false;
            }
        }
        return true;
    }
};

void validate_field_array_strict(
    const FieldArray& field,
    const FieldArrayValidationOptions& options = {});

FieldArrayAxisConditioning validate_potential_gradient_axis(
    const std::vector<double>& axis,
    const std::string& name,
    double maximum_spacing_ratio = POTENTIAL_GRADIENT_MAX_AXIS_SPACING_RATIO);

void validate_potential_gradient_grid(
    const FieldArray& field,
    double maximum_spacing_ratio = POTENTIAL_GRADIENT_MAX_AXIS_SPACING_RATIO);

std::size_t field_array_index(std::size_t ix, std::size_t iy, std::size_t iz, std::size_t nx, std::size_t ny);

std::size_t field_array_disk_index(std::size_t ix, std::size_t iy, std::size_t iz, std::size_t ny, std::size_t nz);

std::vector<double> internal_to_xyz_c_order(
    const std::vector<double>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz);

std::vector<double> xyz_c_order_to_internal(
    const std::vector<double>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz);

std::vector<std::uint8_t> internal_to_xyz_c_order_mask(
    const std::vector<std::uint8_t>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz);

std::vector<std::uint8_t> xyz_c_order_to_internal_mask(
    const std::vector<std::uint8_t>& values,
    std::size_t nx,
    std::size_t ny,
    std::size_t nz);

/**
 * @brief Load 3D field array from HDF5 file
 * 
 * @param path Path to HDF5 file containing field data
 * 
 * @return Populated FieldArray
 * 
 * Expected HDF5 structure:
 * - Datasets: "x", "y", "z" (1D coordinate arrays)
 * - Datasets: "Ex", "Ey", "Ez" (3D field component arrays)
 * - Dataset: "phi" (3D potential array, optional)
 * 
 * Field data typically comes from:
 * - BEM solver (Boundary Element Method)
 * - FEM solver (Finite Element Method)
 * - Analytical field calculations exported to HDF5
 * 
 * Units must be SI: coordinates in meters, fields in V/m, potential in V.
 */
FieldArray load_field_array(const std::string& path);

/**
 * @brief Interpolate electric field at arbitrary position using trilinear interpolation
 * 
 * @param field Loaded field array
 * @param pos Position (x,y,z) [m] in same coordinate system as field grid
 * 
 * @return Checked interpolation result with status.
 */
FieldSampleResult interpolate_field_checked(const FieldArray& field, const Vec3& pos);

/**
 * @brief Sample using the selected FieldArray evaluation contract.
 *
 * Interior grid-plane points belong to the cell on their positive-axis side;
 * points on the maximum grid boundary belong to the final cell.
 */
FieldSampleResult interpolate_field_checked(
    const FieldArray& field,
    const Vec3& pos,
    FieldEvaluationMethod method);

/**
 * @brief Strict wrapper returning electric field or throwing on invalid sampling.
 * 
 * Uses trilinear interpolation on the 3D grid. Invalid field data, masked nodes,
 * non-finite data, or positions outside the rectangular grid raise exceptions.
 */
Vec3 interpolate_field(const FieldArray& field, const Vec3& pos);

/**
 * @brief Convert Grid3D structure to FieldArray format
 * 
 * @param grid Grid3D object (alternative grid representation)
 * 
 * @return FieldArray with copied data
 * 
 * Utility function for compatibility between different grid representations
 * used in fieldsolver and trajectory simulation modules.
 */
FieldArray grid_to_fieldarray(const Grid3D& grid);
