// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "fieldsolver/backends/fem_tet/FemTetBackend.h"
#include "fieldsolver/config/FieldSolverPublicConfig.h"
#include "fieldsolver/geometry/NativePhysicalGeometry.h"
#include <filesystem>

namespace ICARION::fieldsolver {
struct NativeTetLoadLimits {
    std::size_t maximum_spatial_index_entries = 64000000;
    std::size_t maximum_tetrahedra = 10000000;
    std::size_t maximum_vertices = 5000000;
    std::size_t maximum_dofs = 40000000;
    std::size_t maximum_payload_bytes = std::size_t{4} << 30;
    std::size_t maximum_estimated_workspace_bytes = std::size_t{16} << 30;
};
struct LoadedNativeTetField {
    std::unique_ptr<fem_tet::ISolvedTetField> field;
    std::shared_ptr<const NativePhysicalGeometry> physical_geometry;
    Json::Value provenance;
    double geometry_deviation_bound_m = 0.;
    double load_seconds = 0.;
    double reconstruct_seconds = 0.;
    std::size_t estimated_workspace_bytes = 0;
};
// Distinct native artifact; no Cartesian payload or raw ASCII mesh duplication.
void write_native_tet_field(const std::filesystem::path& path,
                            const fem_tet::ISolvedTetField& field,
                            const Json::Value& geometry_contract, const Json::Value& provenance);
LoadedNativeTetField load_native_tet_field(const std::filesystem::path& path,
                                           const NativeTetLoadLimits& limits = {});
Json::Value native_build_provenance(const PublicFieldSolverConfig& config,
                                    const FieldMapMetadata& metadata);
} // namespace ICARION::fieldsolver
