// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/config/FieldSolverPublicConfig.h"
#include "fieldsolver/core/FieldSolverTypes.h"

#include <string>

namespace ICARION::fieldsolver {

FieldSolverConfig make_internal_fieldsolver_config(
    const PublicFieldSolverConfig& public_config,
    const std::string& cartesian_output_id = {});

FieldSolverConfig make_internal_fieldsolver_problem_config(
    const PublicFieldSolverConfig& public_config);

SolverGridSpec make_internal_solver_grid(const PublicOutputGrid& public_grid);

} // namespace ICARION::fieldsolver
