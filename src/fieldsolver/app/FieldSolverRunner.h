// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/config/FieldSolverPublicConfig.h"
#include "fieldsolver/core/IFieldSolverBackend.h"

#include <filesystem>
#include <vector>

namespace ICARION::fieldsolver {

struct FieldSolverRunResult {
    std::vector<std::filesystem::path> written_outputs;
};

FieldSolverRunResult run_fieldsolver(const PublicFieldSolverConfig& config);
FieldSolverRunResult run_fieldsolver_with_backend(
    const PublicFieldSolverConfig& config,
    IFieldSolverBackend& backend);

} // namespace ICARION::fieldsolver
