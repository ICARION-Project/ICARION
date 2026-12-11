// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/app/FieldSolverRunner.h"

#include "fieldsolver/backends/fem_tet/FemTetBackend.h"
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFiniteDifferenceBackend.h"
#include "fieldsolver/backends/rotational_symmetric_fem/RotationalSymmetricFemBackend.h"
#include "fieldsolver/config/FieldSolverConfigBridge.h"
#include "fieldsolver/core/FieldSolverPipeline.h"
#include "fieldsolver/io/FieldSolverProvenance.h"
#include "fieldsolver/io/NativeTetFieldArtifact.h"
#include "fieldsolver/io/RotationalSymmetricRZWriter.h"
#include "fieldsolver/io/fieldWriter.h"

#include <algorithm>
#include <chrono>
#include <memory>
#include <set>
#include <stdexcept>

namespace ICARION::fieldsolver {
namespace {

std::unique_ptr<IFieldSolverBackend> make_backend(PublicFieldSolverBackend backend) {
    // Backend selection remains centralized at the application boundary.
    if (backend == PublicFieldSolverBackend::RotationalSymmetricFD) {
        return std::make_unique<
            rotational_symmetric_fd::RotationalSymmetricFiniteDifferenceBackend>();
    }
    if (backend == PublicFieldSolverBackend::RotationalSymmetricFem) {
        return std::make_unique<
            rotational_symmetric_fem::RotationalSymmetricFemBackend>();
    }
    if (backend == PublicFieldSolverBackend::FemTet) {
        return std::make_unique<fem_tet::FemTetBackend>();
    }
    throw std::runtime_error("Requested standalone FieldSolver backend is not implemented");
}

void ensure_parent_directory(const std::filesystem::path& path) {
    // Output paths may point into a not-yet-created run directory.
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
}

FieldArrayMetadata to_field_array_metadata(const FieldMapMetadata& metadata) {
    FieldArrayMetadata out;
    out.source_backend = metadata.source_backend;
    out.units_coordinates = metadata.units_coordinates;
    out.units_field = metadata.units_field;
    out.units_potential = metadata.units_potential;
    out.geometry_kind = metadata.geometry_kind;
    out.source_mesh_file = metadata.source_mesh_file;
    out.solver_tolerance = metadata.solver_tolerance;
    out.solver_max_iterations = metadata.solver_max_iterations;
    out.solver_relaxation = metadata.solver_relaxation;
    out.solver_mean_potential_update_V = metadata.solver_mean_potential_update_V;
    out.solver_maximum_pde_residual_V_per_m2 = metadata.solver_maximum_pde_residual_V_per_m2;
    out.fem_element_order = metadata.fem_element_order;
    out.geometric_element_order = metadata.geometric_element_order;
    out.potential_basis = metadata.potential_basis;
    out.field_source = metadata.field_source;
    out.fem_vertex_dofs = metadata.fem_vertex_dofs;
    out.fem_edge_dofs = metadata.fem_edge_dofs;
    out.fem_total_dofs = metadata.fem_total_dofs;
    out.solver_algorithm = metadata.solver_algorithm;
    out.solver_preconditioner = metadata.solver_preconditioner;
    out.solver_stopping_measure = metadata.solver_stopping_measure;
    out.solver_converged = metadata.solver_converged;
    out.fem_matrix_nonzeros = metadata.fem_matrix_nonzeros;
    out.solver_iterations = metadata.solver_iterations;
    out.solver_relative_residual = metadata.solver_relative_residual;
    out.solver_absolute_residual = metadata.solver_absolute_residual;
    out.assembly_seconds = metadata.assembly_seconds;
    out.solve_seconds = metadata.solve_seconds;
    out.peak_rss_mib = metadata.peak_rss_mib;
    out.estimated_matrix_storage_bytes = metadata.estimated_matrix_storage_bytes;
    return out;
}

void copy_sampling_provenance(FieldArrayMetadata& target, const FieldArrayMetadata& sampled) {
    target.field_sampling_seconds = sampled.field_sampling_seconds;
}

void validate_outputs(const PublicFieldSolverConfig& config) {
    if (config.outputs.empty()) {
        throw std::runtime_error("FieldSolver config must request at least one output");
    }
    std::set<std::string> ids;
    std::set<std::string> paths;
    for (const auto& output : config.outputs) {
        if (output.id.empty()) {
            throw std::runtime_error("FieldSolver output id must not be empty");
        }
        if (!ids.insert(output.id).second) {
            throw std::runtime_error("Duplicate FieldSolver output id: " + output.id);
        }
        if (output.path.empty()) {
            throw std::runtime_error("FieldSolver output path must not be empty: " + output.id);
        }
        if (!paths.insert(output.path).second) {
            throw std::runtime_error("Duplicate FieldSolver output path: " + output.path);
        }
        if (output.kind == PublicOutputKind::CartesianFieldArray && !output.grid.has_value()) {
            throw std::runtime_error("Cartesian FieldSolver output requires a grid: " + output.id);
        }
    }
}

bool backend_can_write_native_rz(PublicFieldSolverBackend backend) {
    return backend == PublicFieldSolverBackend::RotationalSymmetricFD
           || backend == PublicFieldSolverBackend::RotationalSymmetricFem;
}

} // namespace

FieldSolverRunResult run_fieldsolver(const PublicFieldSolverConfig& config) {
    auto backend = make_backend(config.backend);
    return run_fieldsolver_with_backend(config, *backend);
}

FieldSolverRunResult run_fieldsolver_with_backend(
    const PublicFieldSolverConfig& config,
    IFieldSolverBackend& backend) {
    validate_outputs(config);
    const bool legacy_output =
        std::any_of(config.outputs.begin(), config.outputs.end(),
                    [](const auto& o) { return o.kind != PublicOutputKind::NativeTet; });
    const bool native_tet =
        std::any_of(config.outputs.begin(), config.outputs.end(),
                    [](const auto& o) { return o.kind == PublicOutputKind::NativeTet; });
    if (native_tet && config.backend != PublicFieldSolverBackend::FemTet)
        throw std::runtime_error("native_tetrahedral requires fem_tet");
    for (const auto& o : config.outputs)
        if (o.kind == PublicOutputKind::NativeTet) {
            NativePhysicalGeometry syntax(o.geometry_contract_json);
        }
    const auto inputs = legacy_output ? snapshot_fieldsolver_inputs(config)
                                      : std::vector<FieldSolverInputSnapshot>{};
    const auto mesh_identity =
        native_tet ? native_file_sha256(config.geometry.mesh_file) : std::string{};
    FieldSolverPipeline pipeline(backend);
    FieldSolverRunResult result;
    const bool needs_native_output = std::any_of(
        config.outputs.begin(), config.outputs.end(), [](const auto& output) {
            return output.kind == PublicOutputKind::RotationalSymmetricRZ;
        });
    if (needs_native_output && !backend_can_write_native_rz(config.backend)) {
        throw std::runtime_error("Selected FieldSolver backend cannot provide native rotational RZ output");
    }

    const auto internal_config = make_internal_fieldsolver_problem_config(config);
    const auto solve_start = std::chrono::steady_clock::now();
    auto solved = pipeline.solve_prepared(prepare_field_problem(internal_config));
    const auto solve_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - solve_start).count();

    if (native_tet) {
        auto* tet = dynamic_cast<fem_tet::ISolvedTetField*>(solved.get());
        if (!tet || native_file_sha256(config.geometry.mesh_file) != mesh_identity)
            throw std::runtime_error("Native source mesh identity changed during solve");
        const auto provenance = native_build_provenance(config, solved->metadata());
        for (const auto& o : config.outputs)
            if (o.kind == PublicOutputKind::NativeTet) {
                ensure_parent_directory(o.path);
                write_native_tet_field(o.path, *tet, NativePhysicalGeometry(o.geometry_contract_json).description(), provenance);
                result.written_outputs.emplace_back(o.path);
            }
    }
    for (const auto& output : config.outputs) {
        if (output.kind != PublicOutputKind::CartesianFieldArray) {
            continue;
        }
        ensure_parent_directory(output.path);
        const auto grid = make_internal_solver_grid(*output.grid);
        const auto sampling_start = std::chrono::steady_clock::now();
        auto field = solved->sample_cartesian(grid);
        field.metadata.field_sampling_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - sampling_start).count();
        auto metadata = to_field_array_metadata(solved->metadata());
        copy_sampling_provenance(metadata, field.metadata);
        metadata.field_solve_seconds = solve_seconds;
        write_fieldarray_hdf5(output.path, field, &metadata);
        append_fieldsolver_provenance(output.path, inputs);
        result.written_outputs.emplace_back(output.path);
    }

    for (const auto& output : config.outputs) {
        if (output.kind != PublicOutputKind::RotationalSymmetricRZ) {
            continue;
        }
        auto native_field = solved->native_rotational_field();
        if (!native_field.has_value() || !native_field->is_valid()) {
            throw std::runtime_error("FieldSolver backend did not provide a native RZ field");
        }
        ensure_parent_directory(output.path);
        write_rotational_symmetric_rz_hdf5(output.path, *native_field, &solved->metadata());
        append_fieldsolver_provenance(output.path, inputs);
        result.written_outputs.emplace_back(output.path);
    }
    return result;
}

} // namespace ICARION::fieldsolver
