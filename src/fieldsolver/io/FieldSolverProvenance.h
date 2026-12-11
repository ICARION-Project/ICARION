// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "fieldsolver/config/FieldSolverPublicConfig.h"
#include <string>
#include <vector>

namespace H5 { class H5File; }

namespace ICARION::fieldsolver {
struct FieldSolverInputSnapshot {
    std::string role;
    std::string path;
    std::string bytes;
};
std::string resolved_fieldsolver_json(const PublicFieldSolverConfig& config);
std::vector<FieldSolverInputSnapshot> snapshot_fieldsolver_inputs(const PublicFieldSolverConfig& config);
void append_fieldsolver_provenance(const std::string& output,
    const std::vector<FieldSolverInputSnapshot>& inputs);
void write_fieldsolver_provenance(H5::H5File& file,
    const std::vector<FieldSolverInputSnapshot>& inputs, const std::string& group_path,
    const std::string& runtime_interpolation =
        "selected by runtime field_evaluation_method; stored-field interpolation is not guaranteed conservative");
// Same mesh bytes and fixed-electrode geometry; basis amplitudes may differ.
// The returned digest identifies this physical coupling contract, not field data.
std::string fieldsolver_coupling_signature(const std::vector<FieldSolverInputSnapshot>& inputs);
void verify_fieldsolver_coupling(const std::string& field_array,
    const std::vector<FieldSolverInputSnapshot>& expected);
} // namespace ICARION::fieldsolver
