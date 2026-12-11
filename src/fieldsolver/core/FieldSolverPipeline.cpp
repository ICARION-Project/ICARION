// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/core/FieldSolverPipeline.h"

#include <stdexcept>

namespace ICARION::fieldsolver {

FieldSolverPipeline::FieldSolverPipeline(IFieldSolverBackend& backend)
    : backend_(backend)
{
}

FieldSolution FieldSolverPipeline::run(const FieldSolverConfig& config) const {
    // Convert public config into a backend-ready problem once, then dispatch.
    return run_prepared(prepare_field_problem(config), config.output_grid);
}

FieldSolution FieldSolverPipeline::run_prepared(const PreparedFieldProblem& problem) const {
    (void)problem;
    throw std::invalid_argument("FieldSolverPipeline::run_prepared requires an output grid");
}

FieldSolution FieldSolverPipeline::run_prepared(const PreparedFieldProblem& problem, const SolverGridSpec& grid) const {
    auto solved = solve_prepared(problem);
    if (!grid.is_valid()) {
        throw std::invalid_argument("Invalid FieldSolver output grid");
    }
    FieldSolution solution;
    solution.metadata = solved->metadata();
    solution.field = solved->sample_cartesian(grid);
    solution.rotational_symmetric_field = solved->native_rotational_field();
    if (!solution.is_valid()) {
        throw std::runtime_error("FieldSolver backend returned an invalid sampled field solution");
    }
    return solution;
}

std::unique_ptr<ISolvedField> FieldSolverPipeline::solve_prepared(const PreparedFieldProblem& problem) const {
    // Keep the pipeline responsible for validation and backend compatibility checks.
    if (!problem.is_valid()) {
        throw std::invalid_argument("Invalid prepared FieldSolver problem");
    }
    if (!backend_.supports(problem)) {
        throw std::invalid_argument("FieldSolver backend does not support the requested config");
    }

    // Backends solve the physical problem once; output grids are sampled separately.
    auto solution = backend_.solve(problem);
    if (!solution) {
        throw std::runtime_error("FieldSolver backend returned no solved field");
    }
    return solution;
}

} // namespace ICARION::fieldsolver
